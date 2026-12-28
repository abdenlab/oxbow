//! bigWig and bigBed (the UCSC "bbi" container) as mappings onto the
//! signal schema and the interval type. A bigWig's base level
//! is run form with one `value` column; a zoom level is run form
//! whose value columns are the base statistics.
//!
//! The reader is written for the plan/fetch/scan cycle: parsing never
//! blocks on IO. [`BbiFile::open`] takes the bytes before the data section
//! (header, zoom headers, total summary, chromosome tree). [`BbiFile::plan`]
//! walks the R-tree from a [`SparseBuffer`] and either names the node bytes
//! it still needs or returns the data blocks to fetch; [`BbiFile::scan`]
//! decodes fetched blocks into batches.

use std::io::Read;
use std::sync::Arc;

use arrow_array::builder::{Float32Builder, Float64Builder, Int64Builder, StringDictionaryBuilder};
use arrow_array::types::Int32Type;
use arrow_array::{ArrayRef, RecordBatch, StringArray};
use arrow_schema::{DataType, Field, Schema, SchemaRef};

use crate::bed::{BedBuilder, BedLayout, bed_schema};
use crate::source::{ByteRange, SparseBuffer};
use crate::adapt::{maybe_project, project_schema};
use crate::declare::BedSchema;
use crate::options::{Coords, Region, Table};
use crate::scan::{Buffer, ChunkScan, ChunkScanner, Scan, ScanOptions, ScanStatus, Step};
use crate::{Error, Result};

const BIGWIG_MAGIC: u32 = 0x888F_FC26;
const BIGBED_MAGIC: u32 = 0x8789_F2EB;
const CHROM_TREE_MAGIC: u32 = 0x78CA_8C91;
const RTREE_MAGIC: u32 = 0x2468_ACE0;
const HEADER_LEN: usize = 64;
const RTREE_HEADER_LEN: u64 = 48;
/// Where the header holds the offset of the base data's index.
const INDEX_OFFSET_AT: usize = 24;
/// What follows the data offset in a file libBigWig wrote with no records:
/// a count of 8 bytes, then the magic number again, which ends the file.
const EMPTY_DATA_LEN: u64 = 12;
/// An R-tree index at most this long is fetched whole the first time it is
/// needed, so that a cold query walks it without a round trip per level.
/// Measured on UCSC hg38 bigWigs (phyloP100way, gc5Base), the coarse and
/// middle zoom levels' indexes are 6 to 52 KB, and the base and fine levels'
/// 0.07 to 89 MB.
const WARM_INDEX_BYTES: u64 = 64 * 1024;

/// Little-endian field reads over a byte slice, failing on short input.
struct Cursor<'a> {
    buf: &'a [u8],
    pos: usize,
}

impl<'a> Cursor<'a> {
    fn new(buf: &'a [u8]) -> Self {
        Self { buf, pos: 0 }
    }
    fn at(buf: &'a [u8], pos: usize) -> Self {
        Self { buf, pos }
    }
    fn take(&mut self, n: usize) -> Result<&'a [u8]> {
        let end = self.pos.checked_add(n).ok_or_else(|| short("overflow"))?;
        let s = self.buf.get(self.pos..end).ok_or_else(|| short("bbi structure"))?;
        self.pos = end;
        Ok(s)
    }
    fn u8(&mut self) -> Result<u8> {
        Ok(self.take(1)?[0])
    }
    fn u16(&mut self) -> Result<u16> {
        Ok(u16::from_le_bytes(self.take(2)?.try_into().unwrap()))
    }
    fn u32(&mut self) -> Result<u32> {
        Ok(u32::from_le_bytes(self.take(4)?.try_into().unwrap()))
    }
    fn u64(&mut self) -> Result<u64> {
        Ok(u64::from_le_bytes(self.take(8)?.try_into().unwrap()))
    }
    fn f32(&mut self) -> Result<f32> {
        Ok(f32::from_le_bytes(self.take(4)?.try_into().unwrap()))
    }
    fn f64(&mut self) -> Result<f64> {
        Ok(f64::from_le_bytes(self.take(8)?.try_into().unwrap()))
    }
}

fn short(what: &str) -> Error {
    Error::Io(std::io::Error::new(std::io::ErrorKind::UnexpectedEof, format!("not enough bytes for {what}")))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    BigWig,
    BigBed,
}

#[derive(Debug, Clone, serde::Serialize)]
pub struct ZoomLevel {
    /// Bases per summary record, as the file declares it.
    pub reduction: u32,
    pub data_offset: u64,
    pub index_offset: u64,
}

#[derive(Debug, Clone, Copy, serde::Serialize)]
pub struct TotalSummary {
    pub bases_covered: u64,
    pub min: f64,
    pub max: f64,
    pub sum: f64,
    pub sum_squares: f64,
}

/// An opened bbi file: everything before the data section, parsed.
#[derive(Debug)]
pub struct BbiFile {
    pub kind: Kind,
    pub version: u16,
    pub field_count: u16,
    pub defined_field_count: u16,
    pub full_data_offset: u64,
    pub full_index_offset: u64,
    pub uncompress_buf_size: u32,
    pub auto_sql: Option<String>,
    pub zoom_levels: Vec<ZoomLevel>,
    pub total_summary: Option<TotalSummary>,
    /// Where each R-tree index ends, base first, then each zoom level: the
    /// next structure the header places after it, or `None` when none does.
    index_ends: Vec<Option<u64>>,
    /// `(name, length)` by chromosome id.
    contigs: Vec<(String, u64)>,
    schema: SchemaRef,
    summary_schema: SchemaRef,
}

/// [`BbiFile::choose_zoom`] over a list of reductions.
fn choose_zoom(reductions: &[u32], bp_per_pixel: f64, pixels_per_record: f64) -> Option<usize> {
    let limit = bp_per_pixel / pixels_per_record;
    let mut best: Option<usize> = None;
    for (i, &r) in reductions.iter().enumerate() {
        if r > 0 && f64::from(r) <= limit && best.is_none_or(|b| r > reductions[b]) {
            best = Some(i);
        }
    }
    best
}

/// Where the data section starts: the bytes an [`BbiFile::open`] needs.
/// Takes the first 64 bytes of the file.
pub fn data_offset(head: &[u8]) -> Result<u64> {
    let mut c = Cursor::new(head);
    let magic = c.u32()?;
    if magic != BIGWIG_MAGIC && magic != BIGBED_MAGIC {
        return Err(Error::InvalidData(if magic.swap_bytes() == BIGWIG_MAGIC || magic.swap_bytes() == BIGBED_MAGIC {
            "big-endian bbi files are not supported".into()
        } else {
            "not a bigWig or bigBed file".into()
        }));
    }
    c.pos = 16;
    c.u64()
}

/// The record count of a zoom level, from the bytes that
/// [`BbiFile::zoom_count_ranges`] names for it.
pub fn zoom_record_count(bytes: &[u8]) -> Result<u32> {
    Cursor::new(bytes).u32()
}

/// The byte ranges a host fetches to open a bbi file, from its first 64
/// bytes: the prefix `[0, data_offset)`, which holds every structure in a
/// UCSC-written file, and, for any of the chromosome tree, the autoSql and
/// the total summary that lies past the data offset (pybigtools writes the
/// tree after the data), that structure's own range, bounded by the next
/// offset the header names. When the header names no index, also the first
/// bytes of the data section, which tell an empty file from one whose
/// writer stopped early.
pub fn header_ranges(head: &[u8]) -> Result<Vec<(u64, u64)>> {
    let data = data_offset(head)?;
    let mut c = Cursor::at(head, 8);
    let chrom_tree = c.u64()?;
    let _data = c.u64()?;
    let index = c.u64()?;
    let _fields = c.u32()?;
    let auto_sql = c.u64()?;
    let total_summary = c.u64()?;
    let _buf = c.u32()?;
    let extension = c.u64()?;
    let known = [chrom_tree, data, index, auto_sql, total_summary, extension];
    let mut out = vec![(0, data)];
    for off in [chrom_tree, auto_sql, total_summary] {
        if off > 0 && off >= data {
            // A structure that is last in the file has no next offset: read
            // a generous bound, which a source cuts at the end of the file.
            let end = known.iter().copied().filter(|&o| o > off).min().unwrap_or(off + (16 << 20));
            out.push((off, end));
        }
    }
    if index == 0 {
        out.push((data, data + EMPTY_DATA_LEN + 1));
    }
    Ok(out)
}

impl BbiFile {
    /// Parses the file's prefix: `bytes` must run from offset 0 to at least
    /// [`data_offset`], and hold every header structure (a UCSC-written
    /// file). [`BbiFile::open_sparse`] takes any layout.
    pub fn open(bytes: &[u8]) -> Result<Self> {
        Self::open_pieces(&[(0, bytes)])
    }

    /// Parses the ranges [`header_ranges`] names, fetched into `buf`.
    pub fn open_sparse(buf: &crate::source::SparseBuffer) -> Result<Self> {
        let head = buf.slice_up_to(0, HEADER_LEN as u64).ok_or_else(|| short("header"))?;
        let mut ranges = header_ranges(head)?;
        // libBigWig writes the header first, with no index offset, and fills
        // it in last. An empty file keeps the zero; so does an unfinished one.
        if Cursor::at(head, INDEX_OFFSET_AT).u64()? == 0
            && let Some((s, e)) = ranges.pop()
            && buf.slice_up_to(s, e).is_some_and(|b| b.len() as u64 > EMPTY_DATA_LEN)
        {
            return Err(Error::InvalidData("the file has data but no index: it was not written to the end".into()));
        }
        let pieces = ranges
            .into_iter()
            .map(|(s, e)| buf.slice_up_to(s, e).map(|b| (s, b)).ok_or_else(|| short("header structure")))
            .collect::<Result<Vec<_>>>()?;
        Self::open_pieces(&pieces)
    }

    /// Parses from pieces of the file, each `(offset, bytes)`; the first
    /// starts at 0.
    fn open_pieces(pieces: &[(u64, &[u8])]) -> Result<Self> {
        // The piece holding `off`, and `off`'s position within it.
        let at = |off: u64, what: &str| -> Result<(&[u8], usize, usize)> {
            pieces
                .iter()
                .find(|(base, b)| off >= *base && off < base + b.len() as u64)
                .map(|(base, b)| (*b, (off - base) as usize, *base as usize))
                .ok_or_else(|| short(what))
        };
        let bytes = pieces.iter().find(|(b, _)| *b == 0).map(|(_, b)| *b).ok_or_else(|| short("header"))?;
        let mut c = Cursor::new(bytes);
        let kind = match c.u32()? {
            BIGWIG_MAGIC => Kind::BigWig,
            BIGBED_MAGIC => Kind::BigBed,
            _ => return Err(Error::InvalidData("not a bigWig or bigBed file".into())),
        };
        let version = c.u16()?;
        let zoom_count = c.u16()?;
        let chrom_tree_offset = c.u64()?;
        let full_data_offset = c.u64()?;
        let full_index_offset = c.u64()?;
        let field_count = c.u16()?;
        let defined_field_count = c.u16()?;
        let auto_sql_offset = c.u64()?;
        let total_summary_offset = c.u64()?;
        let uncompress_buf_size = c.u32()?;
        let extension_offset = c.u64()?;
        debug_assert_eq!(c.pos, HEADER_LEN);

        let mut zoom_levels = Vec::with_capacity(zoom_count as usize);
        for _ in 0..zoom_count {
            let reduction = c.u32()?;
            let _reserved = c.u32()?;
            let data_offset = c.u64()?;
            let index_offset = c.u64()?;
            zoom_levels.push(ZoomLevel { reduction, data_offset, index_offset });
        }

        let mut known = vec![chrom_tree_offset, full_data_offset, full_index_offset, auto_sql_offset, total_summary_offset, extension_offset];
        known.extend(zoom_levels.iter().flat_map(|z| [z.data_offset, z.index_offset]));
        let next_after = |off: u64| known.iter().copied().filter(|&k| k > off).min();
        let index_ends = std::iter::once(full_index_offset).chain(zoom_levels.iter().map(|z| z.index_offset)).map(next_after).collect();

        let total_summary = if total_summary_offset > 0 {
            let (b, i, _) = at(total_summary_offset, "total summary")?;
            let mut c = Cursor::at(b, i);
            Some(TotalSummary { bases_covered: c.u64()?, min: c.f64()?, max: c.f64()?, sum: c.f64()?, sum_squares: c.f64()? })
        } else {
            None
        };

        let auto_sql = if auto_sql_offset > 0 {
            let (b, i, _) = at(auto_sql_offset, "autoSql")?;
            let s = &b[i..];
            let end = s.iter().position(|&b| b == 0).ok_or_else(|| short("autoSql"))?;
            Some(String::from_utf8_lossy(&s[..end]).into_owned())
        } else {
            None
        };

        let (tree, tree_at, tree_base) = at(chrom_tree_offset, "chromosome tree")?;
        let contigs = parse_chrom_tree(tree, tree_at, tree_base)?;
        let names: Vec<&str> = contigs.iter().map(|(n, _)| n.as_str()).collect();
        let schema = Arc::new(match kind {
            Kind::BigWig => signal_schema(),
            Kind::BigBed => bed_schema(&BedLayout::from_autosql(auto_sql.as_deref(), usize::from(defined_field_count))?)?,
        });
        let _ = names;
        Ok(Self {
            kind,
            version,
            field_count,
            defined_field_count,
            full_data_offset,
            full_index_offset,
            uncompress_buf_size,
            auto_sql,
            zoom_levels,
            total_summary,
            index_ends,
            contigs,
            schema,
            summary_schema: Arc::new(summary_schema()),
        })
    }

    /// `(name, length)` in chromosome-id order.
    pub fn contigs(&self) -> &[(String, u64)] {
        &self.contigs
    }

    /// Schema of base-resolution output: `signal-runs/0.1` for bigWig, the
    /// interval type for bigBed.
    pub fn schema(&self) -> &SchemaRef {
        &self.schema
    }

    /// Schema of zoom-level output (`signal-runs/0.1`).
    pub fn summary_schema(&self) -> &SchemaRef {
        &self.summary_schema
    }

    pub fn schema_name(&self, level: Option<usize>) -> &'static str {
        match (self.kind, level) {
            (Kind::BigWig, None) | (_, Some(_)) => "signal-runs/0.1",
            (Kind::BigBed, None) => "interval/0.1",
        }
    }

    fn chrom_id(&self, chrom: &str) -> Result<u32> {
        self.contigs
            .iter()
            .position(|(n, _)| n == chrom)
            .map(|i| i as u32)
            .ok_or_else(|| Error::InvalidInput(format!("unknown chromosome {chrom:?}")))
    }

    /// The zoom level best matching `bp_per_pixel`: the coarsest whose
    /// records are at least `pixels_per_record` pixels wide, i.e. the
    /// largest reduction `<= bp_per_pixel / pixels_per_record`. Of equal
    /// reductions the first is chosen, and a reduction of 0 is skipped.
    /// `None` means base resolution, as it does when the limit is NaN.
    ///
    /// It is also the rule for bins: read `bp_per_pixel` as bases per bin and
    /// `pixels_per_record` as the minimum records per bin, and it gives the
    /// coarsest level whose reduction is at most `bin_size /
    /// min_records_per_bin`. Python's `level_for` and JS's `levelFor` call it.
    pub fn choose_zoom(&self, bp_per_pixel: f64, pixels_per_record: f64) -> Option<usize> {
        let reductions: Vec<u32> = self.zoom_levels.iter().map(|z| z.reduction).collect();
        choose_zoom(&reductions, bp_per_pixel, pixels_per_record)
    }

    /// The four bytes at the start of each zoom level's data section, in
    /// file order. They hold the level's record count, which
    /// [`zoom_record_count`] reads.
    pub fn zoom_count_ranges(&self) -> Vec<ByteRange> {
        self.zoom_levels.iter().map(|z| (z.data_offset, z.data_offset + 4)).collect()
    }

    /// The byte range of each R-tree's header plus root node, assuming the
    /// file's usual block size of 256 items, or of the whole index when it is
    /// small enough to warm; a larger root is re-fetched by [`Self::plan`].
    pub fn index_roots(&self) -> Vec<ByteRange> {
        std::iter::once(self.full_index_offset)
            .chain(self.zoom_levels.iter().map(|z| z.index_offset))
            .enumerate()
            .map(|(i, off)| self.warm_range(i, off).unwrap_or((off, off + RTREE_HEADER_LEN + 4 + 256 * 32)))
            .collect()
    }

    /// The whole index at position `i` of `index_ends` (base first), when
    /// its end is known and it is at most [`WARM_INDEX_BYTES`] long.
    fn warm_range(&self, i: usize, off: u64) -> Option<ByteRange> {
        let end = self.index_ends.get(i).copied().flatten()?;
        (end - off <= WARM_INDEX_BYTES).then_some((off, end))
    }

    /// Whether the header names no index for the base data, as libBigWig
    /// writes a file with no records. [`Self::open_sparse`] has checked that
    /// there are none.
    fn is_empty(&self, level: Option<usize>) -> bool {
        level.is_none() && self.full_index_offset == 0
    }

    fn index_offset(&self, level: Option<usize>) -> Result<u64> {
        match level {
            None => Ok(self.full_index_offset),
            Some(i) => self.zoom_levels.get(i).map(|z| z.index_offset).ok_or_else(|| Error::InvalidInput(format!("no zoom level {i}"))),
        }
    }

    /// The spans of sorted, disjoint intervals of one contig.
    fn spans(&self, chrom: &str, intervals: &[(u64, u64)]) -> Result<Spans> {
        let id = self.chrom_id(chrom)?;
        Ok(Spans(intervals.iter().map(|&(start, end)| Span { lo: (id, start), hi: (id, end) }).collect()))
    }

    /// The span of every contig, for a scan of the whole file.
    fn whole(&self) -> Spans {
        Spans(Arc::new([Span { lo: (0, 0), hi: (self.contigs.len() as u32, 0) }]))
    }

    /// A scan of the region at `level` (`None` = base data): the R-tree
    /// walk, then the data blocks, under the plan-and-step protocol of
    /// [`crate::scan`].
    pub fn scan_region(self: &Arc<Self>, level: Option<usize>, chrom: &str, start: u64, end: u64, opts: ScanOptions) -> Result<Box<dyn Scan>> {
        self.scan_region_with(level, chrom, start, end, opts, None)
    }

    /// `scan_region` with a bigBed declaration (`standard` columns, `rest`)
    /// for base data; `None` means the file's own `definedFieldCount`.
    pub fn scan_region_with(self: &Arc<Self>, level: Option<usize>, chrom: &str, start: u64, end: u64, opts: ScanOptions, bed: Option<BedLayout>) -> Result<Box<dyn Scan>> {
        let spans = self.spans(chrom, &[(start, end)])?;
        Ok(self.scan_spans(level, spans, opts, bed))
    }

    /// A scan of every record at `level` (`None` = base data), in file
    /// order. It walks the whole R-tree once, so it costs about as many
    /// round trips as one region, however many contigs the file has.
    pub fn scan_all(self: &Arc<Self>, level: Option<usize>, opts: ScanOptions) -> Box<dyn Scan> {
        self.scan_spans(level, self.whole(), opts, None)
    }

    fn scan_spans(self: &Arc<Self>, level: Option<usize>, spans: Spans, opts: ScanOptions, bed: Option<BedLayout>) -> Box<dyn Scan> {
        let schema = if level.is_some() { self.summary_schema().clone() } else { self.schema().clone() };
        Box::new(SpanScan { file: self.clone(), level, spans, bed, schema, opts, walk: Buffer::default(), asked: false, blocks: None })
    }

    /// Walk the R-tree of `level` (`None` = base data) for a region. Returns
    /// the node byte ranges still to fetch, or the data blocks to fetch once
    /// every node on the path is in `source`.
    pub fn plan(&self, source: &SparseBuffer, level: Option<usize>, chrom: &str, start: u64, end: u64) -> Result<Plan> {
        self.plan_spans(source, level, &self.spans(chrom, &[(start, end)])?)
    }

    fn plan_spans(&self, source: &SparseBuffer, level: Option<usize>, spans: &Spans) -> Result<Plan> {
        if self.is_empty(level) {
            return Ok(Plan::Blocks(Vec::new()));
        }
        let root = self.index_offset(level)?;
        let header_range = (root, root + RTREE_HEADER_LEN);
        let Some(header) = source.slice(header_range.0, header_range.1) else {
            // A small index comes whole, so the walk needs no further trips.
            let i = level.map_or(0, |l| l + 1);
            return Ok(Plan::Need(vec![self.warm_range(i, root).unwrap_or(header_range)]));
        };
        let mut c = Cursor::new(header);
        if c.u32()? != RTREE_MAGIC {
            return Err(Error::InvalidData("bad R-tree magic".into()));
        }
        let block_size = c.u32()? as u64;
        let node_len = 4 + block_size * 32;

        let mut need = Vec::new();
        let mut leaves: Vec<ByteRange> = Vec::new();
        let mut todo = vec![root + RTREE_HEADER_LEN];
        while let Some(off) = todo.pop() {
            // A node is at most 4 + block_size * 32 bytes. Read its header
            // first to learn its exact length, so that a node straddling a
            // fetched block's end is asked for in full rather than misread.
            let Some(head) = source.slice(off, off + 4) else {
                need.push((off, off + node_len));
                continue;
            };
            let is_leaf = head[0] != 0;
            let count = u16::from_le_bytes([head[2], head[3]]);
            let exact = 4 + u64::from(count) * if is_leaf { 32 } else { 24 };
            let Some(bytes) = source.slice(off, off + exact) else {
                need.push((off, off + exact));
                continue;
            };
            let mut c = Cursor::new(bytes);
            let _is_leaf = c.u8()?;
            let _reserved = c.u8()?;
            let count = c.u16()?;
            for _ in 0..count {
                let start_chrom = c.u32()?;
                let start_base = c.u32()?;
                let end_chrom = c.u32()?;
                let end_base = c.u32()?;
                let overlaps = spans.overlaps(start_chrom, start_base, end_chrom, end_base);
                if is_leaf {
                    let data_offset = c.u64()?;
                    let data_size = c.u64()?;
                    if overlaps {
                        leaves.push((data_offset, data_offset + data_size));
                    }
                } else {
                    let child = c.u64()?;
                    if overlaps {
                        todo.push(child);
                    }
                }
            }
        }
        if !need.is_empty() {
            need.sort_unstable();
            need.dedup();
            return Ok(Plan::Need(need));
        }
        leaves.sort_unstable();
        leaves.dedup();
        Ok(Plan::Blocks(leaves))
    }

    /// The data bytes of `level` (`None` = base data): from its data offset
    /// to its index, which follows the data in the files UCSC and
    /// pybigtools write. 0 when the index does not follow the data.
    fn data_bytes(&self, level: Option<usize>) -> u64 {
        let (data, index) = match level {
            None => (self.full_data_offset, self.full_index_offset),
            Some(i) => self.zoom_levels.get(i).map_or((0, 0), |z| (z.data_offset, z.index_offset)),
        };
        index.saturating_sub(data)
    }

    /// Split the records of `level` (`None` = base data) into at most `n`
    /// partitions of similar size, under the plan-and-fetch protocol of
    /// [`Table::plan_partitions`].
    ///
    /// The R-tree is read from the root down, one level at a time, until a
    /// level has at least four entries per partition or is the leaves. For
    /// one partition the root is enough.
    /// Each entry covers a span of the genome. A leaf names the bytes of
    /// its data block. A node above the leaves is given an equal share of
    /// its parent's estimate, starting from the level's whole data section
    /// at the root, which suits trees that UCSC builds bottom up with full
    /// nodes. The cuts fall at the start of an entry, so a large file is
    /// split after reading the root and perhaps one level below it, a few
    /// kilobytes to a few hundred, never the leaves of the whole index.
    ///
    /// With `within`, only entries that overlap its loci are followed, and
    /// each counts for the share of its span that the loci cover.
    pub fn plan_partitions(&self, source: &SparseBuffer, level: Option<usize>, n: usize, within: Option<&crate::locus::LocusSet>) -> Result<crate::partition::PartitionPlan> {
        use crate::partition::PartitionPlan;
        let n = n.max(1);
        if self.is_empty(level) {
            return Ok(PartitionPlan::Done(Some(Vec::new())));
        }
        let root = self.index_offset(level)?;
        let header_range = (root, root + RTREE_HEADER_LEN);
        let Some(header) = source.slice(header_range.0, header_range.1) else {
            let i = level.map_or(0, |l| l + 1);
            return Ok(PartitionPlan::Need(vec![self.warm_range(i, root).unwrap_or(header_range)]));
        };
        let mut c = Cursor::new(header);
        if c.u32()? != RTREE_MAGIC {
            return Err(Error::InvalidData("bad R-tree magic".into()));
        }
        let block_size = c.u32()? as u64;
        let node_len = 4 + block_size * 32;

        // The loci of contig `id`, 0-based and clipped to its length.
        let loci = |id: u32| -> Vec<(i64, i64)> {
            let Some((name, length)) = self.contigs.get(id as usize) else { return vec![] };
            let length = *length as i64;
            match within {
                None => vec![(0, length)],
                Some(set) => set.intervals(name).iter().map(|&(s, e)| (s, e.min(length))).filter(|(s, e)| s < e).collect(),
            }
        };
        // The bases of an entry's span, and those its loci cover.
        let coverage = |e: &SpanEntry| -> (u64, u64) {
            let (mut span, mut covered) = (0u64, 0u64);
            for id in e.start_chrom..=e.end_chrom {
                let length = self.contigs.get(id as usize).map_or(0, |(_, l)| *l as i64);
                let lo = if id == e.start_chrom { e.start_base } else { 0 };
                let hi = if id == e.end_chrom { e.end_base } else { length };
                // An empty span still holds the records that start at it.
                let hi = hi.max(lo + 1);
                span += (hi - lo) as u64;
                covered += loci(id).iter().map(|&(s, t)| (t.min(hi) - s.max(lo)).max(0) as u64).sum::<u64>();
            }
            (span, covered)
        };

        let mut nodes: Vec<(u64, f64)> = vec![(root + RTREE_HEADER_LEN, self.data_bytes(level) as f64)];
        loop {
            let mut need = Vec::new();
            let mut entries: Vec<SpanEntry> = Vec::new();
            let mut leaves = false;
            for &(off, estimate) in &nodes {
                let Some(head) = source.slice(off, off + 4) else {
                    need.push((off, off + node_len));
                    continue;
                };
                let is_leaf = head[0] != 0;
                let count = u16::from_le_bytes([head[2], head[3]]);
                let exact = 4 + u64::from(count) * if is_leaf { 32 } else { 24 };
                let Some(bytes) = source.slice(off, off + exact) else {
                    need.push((off, off + exact));
                    continue;
                };
                leaves |= is_leaf;
                let mut c = Cursor::at(bytes, 4);
                for _ in 0..count {
                    let (start_chrom, start_base, end_chrom, end_base) = (c.u32()?, c.u32()?, c.u32()?, c.u32()?);
                    let mut e = SpanEntry { start_chrom, start_base: i64::from(start_base), end_chrom, end_base: i64::from(end_base), child: 0, bytes: 0.0 };
                    if is_leaf {
                        let _offset = c.u64()?;
                        e.bytes = c.u64()? as f64;
                    } else {
                        e.child = c.u64()?;
                        e.bytes = estimate / f64::from(count);
                    }
                    let (span, covered) = coverage(&e);
                    if covered > 0 {
                        e.bytes *= covered as f64 / span as f64;
                        entries.push(e);
                    }
                }
            }
            if !need.is_empty() {
                need.sort_unstable();
                need.dedup();
                return Ok(PartitionPlan::Need(need));
            }
            // One partition needs no cuts, and so nothing below the root.
            if n == 1 || leaves || entries.len() >= 4 * n {
                return Ok(PartitionPlan::Done(Some(self.cut(entries, n, &loci))));
            }
            nodes = entries.iter().map(|e| (e.child, e.bytes)).collect();
        }
    }

    /// Group the entries, in genome order, into at most `n` runs of similar
    /// size, and turn each run into the loci between its cuts.
    fn cut(&self, mut entries: Vec<SpanEntry>, n: usize, loci: &dyn Fn(u32) -> Vec<(i64, i64)>) -> Vec<crate::partition::Partition> {
        use crate::partition::{Part, Partition};
        entries.sort_by_key(|e| (e.start_chrom, e.start_base));
        let total: f64 = entries.iter().map(|e| e.bytes).sum();
        let target = total / n as f64;
        // Partition k holds the positions from cuts[k - 1] up to cuts[k].
        let mut cuts: Vec<(u32, i64)> = Vec::new();
        let mut bytes = vec![0.0f64];
        for (i, e) in entries.iter().enumerate() {
            *bytes.last_mut().unwrap() += e.bytes;
            let Some(next) = entries.get(i + 1) else { break };
            let at = (next.start_chrom, next.start_base);
            if *bytes.last().unwrap() >= target && cuts.len() + 1 < n && cuts.last().is_none_or(|&c| at > c) {
                cuts.push(at);
                bytes.push(0.0);
            }
        }
        let mut out: Vec<Partition> = bytes.iter().map(|&b| Partition { parts: Vec::new(), bytes: b.round() as u64 }).collect();
        let mut ids: Vec<u32> = entries.iter().flat_map(|e| e.start_chrom..=e.end_chrom).collect();
        ids.sort_unstable();
        ids.dedup();
        for id in ids {
            let Some((name, _)) = self.contigs.get(id as usize) else { continue };
            let mut min_start = i64::MIN;
            for (s, e) in loci(id) {
                let inside = cuts.iter().filter(|&&(c, p)| c == id && s < p && p < e).map(|&(_, p)| p);
                let mut lo = s;
                for hi in inside.chain(std::iter::once(e)) {
                    let k = cuts.partition_point(|&c| c <= (id, lo));
                    out[k].parts.push(Part::Locus { chrom: name.clone(), start: lo, end: hi, min_start });
                    (min_start, lo) = (hi, hi);
                }
            }
        }
        out.retain(|p| !p.parts.is_empty());
        out
    }

    /// Decode fetched data blocks of `level` into batches of rows
    /// overlapping the region.
    pub fn scan(
        &self,
        source: &SparseBuffer,
        level: Option<usize>,
        chrom: &str,
        start: u64,
        end: u64,
        blocks: &[ByteRange],
        batch_size: usize,
    ) -> Result<Vec<RecordBatch>> {
        self.scan_with(source, level, &self.spans(chrom, &[(start, end)])?, blocks, batch_size, None)
    }

    /// The bigBed declaration the file itself makes: its `definedFieldCount`
    /// standard columns, remainder in `rest`.
    pub fn own_bed_declaration(&self) -> Result<BedLayout> {
        BedLayout::from_autosql(self.auto_sql.as_deref(), usize::from(self.defined_field_count))
    }

    /// Decode `blocks` into batches of the records in `spans`, each of at
    /// most `batch_size` rows. Gives at least one batch, empty when no
    /// record is in `spans`.
    fn scan_with(&self, source: &SparseBuffer, level: Option<usize>, spans: &Spans, blocks: &[ByteRange], batch_size: usize, bed: Option<BedLayout>) -> Result<Vec<RecordBatch>> {
        let mut out = Vec::new();
        if self.kind == Kind::BigBed && level.is_none() {
            let names: Vec<String> = self.contigs.iter().map(|(n, _)| n.clone()).collect();
            let layout = match bed {
                Some(l) => l,
                None => self.own_bed_declaration()?,
            };
            let mut bed = BedBuilder::new(&names, &layout, batch_size)?;
            for &(s, e) in blocks {
                let raw = source.slice(s, e).ok_or_else(|| short("data block"))?;
                let data = self.inflate(raw)?;
                decode_bed_block(&data, spans, &names, &mut bed)?;
                if bed.len() >= batch_size {
                    push_sliced(&mut out, bed.finish()?, batch_size);
                }
            }
            if !bed.is_empty() || out.is_empty() {
                push_sliced(&mut out, bed.finish()?, batch_size);
            }
            return Ok(out);
        }
        let mut builder = RowBuilder::new(self, level.is_some(), batch_size);
        for &(s, e) in blocks {
            let raw = source.slice(s, e).ok_or_else(|| short("data block"))?;
            let data = self.inflate(raw)?;
            match level {
                Some(_) => decode_zoom(&data, spans, &mut builder)?,
                None => decode_wig_section(&data, spans, &mut builder)?,
            }
            if builder.rows >= batch_size {
                push_sliced(&mut out, builder.finish()?, batch_size);
            }
        }
        if builder.rows > 0 || out.is_empty() {
            push_sliced(&mut out, builder.finish()?, batch_size);
        }
        Ok(out)
    }

    fn inflate(&self, raw: &[u8]) -> Result<Vec<u8>> {
        if self.uncompress_buf_size == 0 {
            return Ok(raw.to_vec());
        }
        let mut out = Vec::with_capacity(self.uncompress_buf_size as usize);
        flate2::read::ZlibDecoder::new(raw).read_to_end(&mut out)?;
        Ok(out)
    }
}

/// One entry of an R-tree node: the span it covers, its child node when
/// it is not a leaf, and its data bytes, exact for a leaf and estimated
/// above.
struct SpanEntry {
    start_chrom: u32,
    start_base: i64,
    end_chrom: u32,
    end_base: i64,
    child: u64,
    bytes: f64,
}

/// What [`BbiFile::plan`] found.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Plan {
    /// Index node bytes to fetch before planning can continue.
    Need(Vec<ByteRange>),
    /// Data blocks to fetch, then [`BbiFile::scan`].
    Blocks(Vec<ByteRange>),
}

/// A scan of [`Spans`] in two phases. First it walks the R-tree, one round
/// trip per level of the tree. Then it reads the data blocks the walk found
/// through a [`ChunkScan`], at most about `window` bytes per step in file
/// order, so that a scan of a whole file holds one step's bytes and not
/// every block.
struct SpanScan {
    file: Arc<BbiFile>,
    level: Option<usize>,
    spans: Spans,
    bed: Option<BedLayout>,
    schema: SchemaRef,
    opts: ScanOptions,
    /// The index bytes of the walk, dropped when the walk ends.
    walk: Buffer,
    asked: bool,
    blocks: Option<ChunkScan<SpanBlocks>>,
}

impl Scan for SpanScan {
    fn schema(&self) -> &SchemaRef {
        &self.schema
    }

    fn step(&mut self) -> Result<Step> {
        if let Some(blocks) = &mut self.blocks {
            return blocks.step();
        }
        if std::mem::take(&mut self.asked) {
            self.walk.answered()?;
        }
        match self.file.plan_spans(self.walk.source(), self.level, &self.spans)? {
            Plan::Need(ranges) => {
                self.asked = true;
                self.walk.ask_needed(ranges, &self.opts)
            }
            Plan::Blocks(leaves) => {
                self.walk = Buffer::default();
                let runs = runs(&leaves, &self.opts);
                let scanner = SpanBlocks {
                    file: self.file.clone(),
                    level: self.level,
                    spans: self.spans.clone(),
                    bed: self.bed.clone(),
                    schema: self.schema.clone(),
                    ranges: runs.iter().map(|&(a, b)| (leaves[a].0, leaves[b - 1].1)).collect(),
                    leaves,
                    runs,
                };
                self.blocks.insert(ChunkScan::new(scanner, self.opts.clone())).step()
            }
        }
    }

    fn add(&mut self, offset: u64, bytes: Vec<u8>) {
        match &mut self.blocks {
            Some(blocks) => blocks.add(offset, bytes),
            None => self.walk.add(offset, bytes),
        }
    }

    fn take(&mut self) -> Vec<RecordBatch> {
        self.blocks.as_mut().map(|b| b.take()).unwrap_or_default()
    }
}

/// Split the data blocks found by a walk, in file order, into runs to
/// fetch, each in one piece. A run ends before a block that would take it past
/// `window` bytes, or that lies more than `merge_gap` bytes after it, so
/// that the bytes between its blocks are worth fetching. Each run is given
/// as the indexes of its blocks, `[first, end)`.
fn runs(leaves: &[ByteRange], opts: &ScanOptions) -> Vec<(usize, usize)> {
    let mut out: Vec<(usize, usize)> = Vec::new();
    for (i, &(s, e)) in leaves.iter().enumerate() {
        match out.last_mut() {
            Some((first, end)) if e - leaves[*first].0 <= opts.window && s <= leaves[i - 1].1 + opts.merge_gap => *end = i + 1,
            _ => out.push((i, i + 1)),
        }
    }
    out
}

/// The data phase of a [`SpanScan`]: each chunk of the [`ChunkScan`] is a
/// run of data blocks.
struct SpanBlocks {
    file: Arc<BbiFile>,
    level: Option<usize>,
    spans: Spans,
    bed: Option<BedLayout>,
    schema: SchemaRef,
    leaves: Vec<ByteRange>,
    runs: Vec<(usize, usize)>,
    ranges: Vec<ByteRange>,
}

impl ChunkScanner for SpanBlocks {
    fn schema(&self) -> &SchemaRef {
        &self.schema
    }

    fn ranges(&self) -> &[ByteRange] {
        &self.ranges
    }

    /// As many runs as `window` holds: one, when it is long, and many of the
    /// short runs of scattered loci. A run counts for the bytes that
    /// [`shape_ranges`](crate::scan::shape_ranges) asks for: whole blocks,
    /// and the gap before it when that is fetched too.
    fn group(&self, first: usize, opts: &ScanOptions) -> usize {
        let block = opts.block_size.max(1);
        let (mut asked, mut last) = (0, None);
        for (n, &(s, e)) in self.ranges[first..].iter().enumerate() {
            let (s, e) = (s - s % block, e.next_multiple_of(block));
            asked += match last {
                Some(last) if s <= last + opts.merge_gap => e.saturating_sub(last),
                _ => e - s,
            };
            if n > 0 && asked > opts.window {
                return n;
            }
            last = Some(e);
        }
        self.ranges.len() - first
    }

    fn scan_group(&mut self, source: &SparseBuffer, first: usize, count: usize, batch_size: usize, batches: &mut Vec<RecordBatch>) -> Result<ScanStatus> {
        let leaves = &self.leaves[self.runs[first].0..self.runs[first + count - 1].1];
        let out = self.file.scan_with(source, self.level, &self.spans, leaves, batch_size, self.bed.clone())?;
        batches.extend(out.into_iter().filter(|batch| batch.num_rows() > 0));
        Ok(ScanStatus { scanned: count, done: false })
    }
}

/// The chromosome tree at `offset` in `bytes`, which start at file offset
/// `base`; child nodes are found by their file offsets.
fn parse_chrom_tree(bytes: &[u8], offset: usize, base: usize) -> Result<Vec<(String, u64)>> {
    let mut c = Cursor::at(bytes, offset);
    if c.u32()? != CHROM_TREE_MAGIC {
        return Err(Error::InvalidData("bad chromosome tree magic".into()));
    }
    let _block_size = c.u32()?;
    let key_size = c.u32()? as usize;
    let val_size = c.u32()?;
    if val_size != 8 {
        return Err(Error::InvalidData("chromosome tree value size is not 8".into()));
    }
    let item_count = c.u64()? as usize;
    let _reserved = c.u64()?;
    let mut items: Vec<(u32, String, u64)> = Vec::with_capacity(item_count);
    let mut todo = vec![c.pos];
    while let Some(pos) = todo.pop() {
        let mut c = Cursor::at(bytes, pos);
        let is_leaf = c.u8()? != 0;
        let _reserved = c.u8()?;
        let count = c.u16()?;
        for _ in 0..count {
            let key = c.take(key_size)?;
            if is_leaf {
                let id = c.u32()?;
                let size = c.u32()?;
                let name = String::from_utf8_lossy(key.split(|&b| b == 0).next().unwrap_or(key)).into_owned();
                items.push((id, name, u64::from(size)));
            } else {
                let child = (c.u64()? as usize).checked_sub(base).ok_or_else(|| short("chromosome tree node"))?;
                todo.push(child);
            }
        }
    }
    items.sort_by_key(|(id, _, _)| *id);
    if items.iter().enumerate().any(|(i, (id, _, _))| *id as usize != i) {
        return Err(Error::InvalidData("chromosome ids are not contiguous".into()));
    }
    Ok(items.into_iter().map(|(_, n, s)| (n, s)).collect())
}

fn chrom_type() -> DataType {
    DataType::Dictionary(Box::new(DataType::Int32), Box::new(DataType::Utf8))
}

fn signal_schema() -> Schema {
    let schema = Schema::new(vec![
        Field::new("chrom", chrom_type(), false),
        Field::new("start", DataType::Int64, false),
        Field::new("end", DataType::Int64, false),
        Field::new("value", DataType::Float32, false),
    ]);
    crate::options::schema_id(schema, "signal-runs/0.1")
}

/// A zoom level is run-form signal whose value columns are the base
/// statistics.
fn summary_schema() -> Schema {
    let schema = Schema::new(vec![
        Field::new("chrom", chrom_type(), false),
        Field::new("start", DataType::Int64, false),
        Field::new("end", DataType::Int64, false),
        Field::new("bases_covered", DataType::Int64, false),
        // The record does not count its NaN bases.
        Field::new("nan_count", DataType::Int64, true),
        Field::new("min", DataType::Float64, true),
        Field::new("max", DataType::Float64, true),
        Field::new("sum", DataType::Float64, false),
        Field::new("sum_squares", DataType::Float64, false),
    ]);
    crate::options::schema_id(schema, "signal-runs/0.1")
}

struct RowBuilder<'a> {
    file: &'a BbiFile,
    summary: bool,
    chrom: StringDictionaryBuilder<Int32Type>,
    start: Int64Builder,
    end: Int64Builder,
    value: Float32Builder,
    bases_covered: Int64Builder,
    min: Float64Builder,
    max: Float64Builder,
    sum: Float64Builder,
    sum_squares: Float64Builder,
    rows: usize,
}

impl<'a> RowBuilder<'a> {
    fn new(file: &'a BbiFile, summary: bool, capacity: usize) -> Self {
        let names = StringArray::from(file.contigs.iter().map(|(n, _)| n.as_str()).collect::<Vec<_>>());
        Self {
            file,
            summary,
            chrom: StringDictionaryBuilder::<Int32Type>::new_with_dictionary(capacity, &names).expect("unique names"),
            start: Int64Builder::with_capacity(capacity),
            end: Int64Builder::with_capacity(capacity),
            value: Float32Builder::with_capacity(capacity),
            bases_covered: Int64Builder::new(),
            min: Float64Builder::new(),
            max: Float64Builder::new(),
            sum: Float64Builder::new(),
            sum_squares: Float64Builder::new(),
            rows: 0,
        }
    }

    fn locus(&mut self, chrom_id: u32, start: u32, end: u32) {
        self.chrom.append_value(&self.file.contigs[chrom_id as usize].0);
        self.start.append_value(i64::from(start));
        self.end.append_value(i64::from(end));
        self.rows += 1;
    }

    fn finish(&mut self) -> Result<RecordBatch> {
        let mut columns: Vec<ArrayRef> = vec![Arc::new(self.chrom.finish()), Arc::new(self.start.finish()), Arc::new(self.end.finish())];
        let schema = if self.summary {
            let covered = self.bases_covered.finish();
            let rows = covered.len();
            columns.extend([
                Arc::new(covered) as ArrayRef,
                arrow_array::new_null_array(&DataType::Int64, rows),
                Arc::new(self.min.finish()),
                Arc::new(self.max.finish()),
                Arc::new(self.sum.finish()),
                Arc::new(self.sum_squares.finish()),
            ]);
            self.file.summary_schema.clone()
        } else {
            columns.push(Arc::new(self.value.finish()));
            self.file.schema.clone()
        };
        self.rows = 0;
        Ok(RecordBatch::try_new(schema, columns)?)
    }
}

/// A half-open range of R-tree keys, each a (chrom id, base) pair. One
/// region is a span within one contig; a scan of the whole file is the span
/// from the first contig's start to past the last contig.
#[derive(Debug, Clone, Copy)]
struct Span {
    lo: (u32, u64),
    hi: (u32, u64),
}

/// Sorted, disjoint spans. What lies in several of them is found once.
#[derive(Debug, Clone)]
struct Spans(Arc<[Span]>);

impl Spans {
    /// The first span that ends after `at`: of those that do, the one that
    /// starts first.
    fn ending_after(&self, at: (u32, u64)) -> Option<&Span> {
        self.0.get(self.0.partition_point(|span| span.hi <= at))
    }

    /// Whether an R-tree entry, from `(start_chrom, start_base)` to
    /// `(end_chrom, end_base)`, overlaps any of the spans.
    fn overlaps(&self, start_chrom: u32, start_base: u32, end_chrom: u32, end_base: u32) -> bool {
        self.ending_after((start_chrom, u64::from(start_base))).is_some_and(|span| (end_chrom, u64::from(end_base)) > span.lo)
    }

    /// Whether the record `[s, e)` on contig `chrom` is in any of the
    /// spans. A zero-length record is in one when it lies at or after its
    /// start.
    fn holds(&self, chrom: u32, s: u32, e: u32) -> bool {
        let (s, e) = ((chrom, u64::from(s)), (chrom, u64::from(e)));
        self.ending_after(s).is_some_and(|span| e > span.lo || (s == e && s >= span.lo))
    }
}

fn decode_wig_section(data: &[u8], spans: &Spans, b: &mut RowBuilder) -> Result<()> {
    let mut c = Cursor::new(data);
    while c.pos < data.len() {
        let chrom = c.u32()?;
        let section_start = c.u32()?;
        let _section_end = c.u32()?;
        let step = c.u32()?;
        let width = c.u32()?;
        let kind = c.u8()?;
        let _reserved = c.u8()?;
        let count = c.u16()?;
        for i in 0..u32::from(count) {
            let (s, e, v) = match kind {
                1 => {
                    let s = c.u32()?;
                    let e = c.u32()?;
                    (s, e, c.f32()?)
                }
                2 => {
                    let s = c.u32()?;
                    (s, s + width, c.f32()?)
                }
                3 => {
                    let s = section_start + i * step;
                    (s, s + width, c.f32()?)
                }
                k => return Err(Error::InvalidData(format!("unknown bigWig section type {k}"))),
            };
            if spans.holds(chrom, s, e) {
                b.locus(chrom, s, e);
                b.value.append_value(v);
            }
        }
    }
    Ok(())
}

fn decode_zoom(data: &[u8], spans: &Spans, b: &mut RowBuilder) -> Result<()> {
    let mut c = Cursor::new(data);
    while c.pos + 32 <= data.len() {
        let chrom = c.u32()?;
        let s = c.u32()?;
        let e = c.u32()?;
        let valid = c.u32()?;
        let min = c.f32()?;
        let max = c.f32()?;
        let sum = c.f32()?;
        let sum_squares = c.f32()?;
        if spans.holds(chrom, s, e) {
            b.locus(chrom, s, e);
            b.bases_covered.append_value(i64::from(valid));
            if valid == 0 {
                b.min.append_null();
                b.max.append_null();
            } else {
                b.min.append_value(f64::from(min));
                b.max.append_value(f64::from(max));
            }
            b.sum.append_value(f64::from(sum));
            b.sum_squares.append_value(f64::from(sum_squares));
        }
    }
    Ok(())
}

fn decode_bed_block(data: &[u8], spans: &Spans, names: &[String], b: &mut BedBuilder) -> Result<()> {
    let mut c = Cursor::new(data);
    while c.pos + 12 <= data.len() {
        let chrom = c.u32()?;
        let s = c.u32()?;
        let e = c.u32()?;
        let rest = &data[c.pos..];
        let len = rest.iter().position(|&x| x == 0).ok_or_else(|| short("bigBed record"))?;
        let text = &rest[..len];
        c.pos += len + 1;
        if spans.holds(chrom, s, e) {
            let fields: Vec<&[u8]> = if text.is_empty() { vec![] } else { text.split(|&x| x == b'\t').collect() };
            b.push(&names[chrom as usize], u64::from(s), u64::from(e), &fields)?;
        }
    }
    Ok(())
}

/// How a bbi file's table is opened (the Python names): for a bigBed, its
/// declaration (`"autosql"`, the file's own field count, or `"bedN"`), the
/// projection and the coordinate label; or `zoom`, a zoom level from 0,
/// the finest, whose table of statistics has its own fixed schema, so that
/// it takes neither `schema` nor `coords`.
#[derive(Debug, Clone, Default, serde::Deserialize)]
#[serde(default)]
pub struct BbiOptions {
    pub zoom: Option<usize>,
    pub schema: Option<BedSchema>,
    pub coords: Coords,
}

/// A bbi file at one level: its base table, or one zoom level's table of
/// statistics, which has a different schema and so is a
/// different table.
#[derive(Clone)]
pub struct BbiTable {
    file: Arc<BbiFile>,
    level: Option<usize>,
    bed: Option<BedLayout>,
    schema: SchemaRef,
    /// `schema` projected to `columns`: what every batch has.
    view: SchemaRef,
    columns: Option<Vec<String>>,
    coords: Coords,
}

impl BbiFile {
    /// The base table, or with `zoom` the table of that zoom level.
    pub fn table(self: &Arc<Self>, opts: BbiOptions) -> Result<BbiTable> {
        if let Some(level) = opts.zoom {
            if opts.schema.is_some() || opts.coords != Coords::ZeroBased {
                return Err(Error::InvalidInput("a zoom level's table has its own fixed schema: zoom takes neither schema nor coords".into()));
            }
            return self.zoom(level, None);
        }
        let bed = match (self.kind, opts.schema) {
            (Kind::BigWig, Some(_)) => return Err(Error::InvalidInput("a bigWig has no BED declaration".into())),
            (Kind::BigWig, None) | (Kind::BigBed, None) | (Kind::BigBed, Some(BedSchema::AutoSql)) => None,
            (Kind::BigBed, Some(BedSchema::Layout(l))) => Some(l),
        };
        let schema = match (self.kind, &bed) {
            (Kind::BigWig, _) => self.schema.clone(),
            (Kind::BigBed, None) => self.schema.clone(),
            (Kind::BigBed, Some(layout)) => Arc::new(crate::bed::bed_schema(layout)?),
        };
        let view = match &None::<Vec<String>> {
            Some(c) => project_schema(&schema, c)?.0,
            None => schema.clone(),
        };
        let view = opts.coords.label(&view, crate::bed::POSITIONS);
        Ok(BbiTable { file: self.clone(), level: None, bed, schema, view, columns: None, coords: opts.coords })
    }

    /// The summary table of zoom level `level` (the index into `zoom_levels`).
    pub fn zoom(self: &Arc<Self>, level: usize, columns: Option<Vec<String>>) -> Result<BbiTable> {
        if level >= self.zoom_levels.len() {
            return Err(Error::InvalidInput(format!("the file has {} zoom levels; there is no level {level}", self.zoom_levels.len())));
        }
        let schema = self.summary_schema.clone();
        let view = match &columns {
            Some(c) => project_schema(&schema, c)?.0,
            None => schema.clone(),
        };
        Ok(BbiTable { file: self.clone(), level: Some(level), bed: None, schema, view, columns, coords: Coords::ZeroBased })
    }
}

impl BbiTable {
    pub fn file(&self) -> &Arc<BbiFile> {
        &self.file
    }

    /// `None` for base data, `Some(k)` for zoom level `k`.
    pub fn level(&self) -> Option<usize> {
        self.level
    }

    fn scan_spans(&self, spans: Spans, opts: &ScanOptions) -> Result<Box<dyn Scan>> {
        let scan = self.file.scan_spans(self.level, spans, opts.clone(), self.bed.clone());
        let full = if self.level.is_some() { self.file.summary_schema.clone() } else { self.schema.clone() };
        Ok(self.coords.apply(maybe_project(scan, &full, opts.selection(&self.columns))?, crate::bed::POSITIONS))
    }
}

impl Table for BbiTable {
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn schema(&self) -> &SchemaRef {
        &self.view
    }

    fn contigs(&self) -> Vec<(String, Option<u64>)> {
        self.file.contigs.iter().map(|(n, l)| (n.clone(), Some(*l))).collect()
    }

    /// Each record names its contig by an ID into the file's chromosome tree.
    fn contigs_complete(&self) -> bool {
        true
    }

    fn scan(&self, region: &Region, opts: &ScanOptions) -> Result<Box<dyn Scan>> {
        match region {
            Region::All => self.scan_spans(self.file.whole(), opts),
            _ => {
                let (chrom, start, end) = region.indexed()?;
                self.scan_spans(self.file.spans(chrom, &[(start, end)])?, opts)
            }
        }
    }

    fn scan_union(&self, chrom: &str, intervals: &[(i64, i64)], opts: &ScanOptions) -> Result<Box<dyn Scan>> {
        self.scan_spans(self.file.spans(chrom, &crate::options::indexed_union(chrom, intervals)?)?, opts)
    }

    fn plan_partitions(&self, n: usize, within: Option<&crate::locus::LocusSet>, source: &SparseBuffer) -> Result<crate::partition::PartitionPlan> {
        self.file.plan_partitions(source, self.level, n, within)
    }
}

// ------------------------------------------------------------ opening

/// bigWig and bigBed through the open protocol: the first 64 bytes, then
/// the header structures they point to ([`header_ranges`]), in a second
/// round. `bigwig` and `bigbed` check the kind when a table is made;
/// `bbi` accepts either.
pub struct BbiFormat {
    name: &'static str,
    kind: Option<Kind>,
}

pub static BIGWIG: BbiFormat = BbiFormat { name: "bigwig", kind: Some(Kind::BigWig) };
pub static BIGBED: BbiFormat = BbiFormat { name: "bigbed", kind: Some(Kind::BigBed) };
pub static BBI: BbiFormat = BbiFormat { name: "bbi", kind: None };

impl crate::open::Format for BbiFormat {
    fn capabilities(&self) -> crate::open::Capabilities {
        crate::open::Capabilities::LOCI
    }

    fn name(&self) -> &'static str {
        self.name
    }
    fn open(&self, size: Option<u64>) -> Result<crate::open::Opening<Arc<dyn crate::open::Opened>>> {
        Ok(crate::open::Opening::new(Box::new(BbiOpening { name: self.name, kind: self.kind, round: 0 }), size))
    }
}

struct BbiOpening {
    name: &'static str,
    kind: Option<Kind>,
    round: usize,
}

impl crate::open::OpenState<Arc<dyn crate::open::Opened>> for BbiOpening {
    fn step(&mut self, fetched: &crate::open::Fetched) -> Result<crate::open::Step<Arc<dyn crate::open::Opened>>> {
        use crate::open::{Object, Request, Step};
        self.round += 1;
        if self.round == 1 {
            return Ok(Step::Need(vec![Request::span(Object::Main, 0, HEADER_LEN as u64)]));
        }
        let head = fetched.slice(&Object::Main, 0, HEADER_LEN as u64).ok_or_else(|| short("header"))?;
        if self.round == 2 {
            return Ok(Step::Need(header_ranges(head)?.into_iter().map(|(s, e)| Request::span(Object::Main, s, e)).collect()));
        }
        let buf = fetched.buffer(&Object::Main).ok_or_else(|| short("header"))?;
        let file = Arc::new(BbiFile::open_sparse(buf)?);
        let info = serde_json::json!({
            "format": self.name,
            "kind": match file.kind { Kind::BigWig => "bigwig", Kind::BigBed => "bigbed" },
            "contigs": file.contigs(),
            "zoom_levels": file.zoom_levels.iter().map(|z| z.reduction).collect::<Vec<_>>(),
        });
        Ok(Step::Done(Arc::new(BbiOpened { name: self.name, kind: self.kind, file, size: fetched.end(&Object::Main), info })))
    }
}

/// An opened bigWig or bigBed: its parsed header, shared by its tables,
/// one per zoom level and declaration.
pub struct BbiOpened {
    name: &'static str,
    kind: Option<Kind>,
    file: Arc<BbiFile>,
    size: Option<u64>,
    info: serde_json::Value,
}

impl BbiOpened {
    pub fn file(&self) -> &Arc<BbiFile> {
        &self.file
    }

    /// The record count of each zoom level, as a follow-up opening: four
    /// bytes per level, in one round.
    pub fn zoom_counts(&self) -> crate::open::Opening<Vec<u32>> {
        crate::open::Opening::new(Box::new(ZoomCounts { ranges: self.file.zoom_count_ranges(), asked: false }), self.size)
    }
}

struct ZoomCounts {
    ranges: Vec<ByteRange>,
    asked: bool,
}

impl crate::open::OpenState<Vec<u32>> for ZoomCounts {
    fn step(&mut self, fetched: &crate::open::Fetched) -> Result<crate::open::Step<Vec<u32>>> {
        use crate::open::{Object, Request, Step};
        if self.ranges.is_empty() {
            return Ok(Step::Done(Vec::new()));
        }
        if !std::mem::replace(&mut self.asked, true) {
            return Ok(Step::Need(self.ranges.iter().map(|&(s, e)| Request::span(Object::Main, s, e)).collect()));
        }
        let counts = self
            .ranges
            .iter()
            .map(|&(s, e)| fetched.slice(&Object::Main, s, e).ok_or_else(|| short("zoom level")).and_then(zoom_record_count))
            .collect::<Result<Vec<_>>>()?;
        Ok(Step::Done(counts))
    }
}

impl crate::open::Opened for BbiOpened {
    fn format(&self) -> &'static str {
        self.name
    }
    fn size(&self) -> Option<u64> {
        self.size
    }
    fn info(&self) -> &serde_json::Value {
        &self.info
    }
    fn table(&self, options: &str) -> Result<Arc<dyn Table>> {
        if let Some(want) = self.kind {
            if want != self.file.kind {
                let (asked, is) = match want { Kind::BigWig => ("bigWig", "bigBed"), Kind::BigBed => ("bigBed", "bigWig") };
                return Err(Error::InvalidInput(format!("the file was opened as a {asked} but is a {is}; open it as {} or as bbi", if is == "bigWig" { "bigwig" } else { "bigbed" })));
            }
        }
        Ok(Arc::new(self.file.table(crate::open::parse_options(options, "bbi")?)?))
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

/// Push `batch` onto `out` as zero-copy slices of at most `size` rows. A
/// data block decodes whole, so one block can give more rows than `size`.
fn push_sliced(out: &mut Vec<RecordBatch>, batch: RecordBatch, size: usize) {
    let size = size.max(1);
    let n = batch.num_rows();
    if n <= size {
        out.push(batch);
        return;
    }
    out.extend((0..n).step_by(size).map(|o| batch.slice(o, size.min(n - o))));
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn choose_zoom_picks_the_coarsest_level_within_the_limit() {
        let r = [10, 40, 160];
        // Bases per bin, two records per bin: the limit is half the bin.
        assert_eq!(choose_zoom(&r, 80.0, 2.0), Some(1));
        assert_eq!(choose_zoom(&r, 79.0, 2.0), Some(0));
        assert_eq!(choose_zoom(&r, 20.0, 2.0), Some(0));
        assert_eq!(choose_zoom(&r, 19.0, 2.0), None);
        assert_eq!(choose_zoom(&r, 333.3, 2.0), Some(2));
        assert_eq!(choose_zoom(&r, 1e12, 2.0), Some(2));
        assert_eq!(choose_zoom(&r, 80.0, 1.0), Some(1));
        assert_eq!(choose_zoom(&r, 160.0, 1.0), Some(2));
        // A limit that is not a positive number gives base resolution.
        assert_eq!(choose_zoom(&r, 0.0, 2.0), None);
        assert_eq!(choose_zoom(&r, -80.0, 2.0), None);
        assert_eq!(choose_zoom(&r, f64::NAN, 2.0), None);
        assert_eq!(choose_zoom(&r, 80.0, f64::NAN), None);
        // Of equal reductions, the first.
        assert_eq!(choose_zoom(&[40, 40], 80.0, 2.0), Some(0));
        assert_eq!(choose_zoom(&[10, 40, 40], 1000.0, 2.0), Some(1));
        // A reduction of 0 is skipped.
        assert_eq!(choose_zoom(&[0], 80.0, 2.0), None);
        assert_eq!(choose_zoom(&[0, 10], 0.0, 2.0), None);
        assert_eq!(choose_zoom(&[0, 10], 80.0, 2.0), Some(1));
        assert_eq!(choose_zoom(&[], 80.0, 2.0), None);
    }
}
