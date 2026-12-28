//! Tabix-indexed text (bgzip BED, GFF3, GTF, SAM, VCF, generic): region
//! reads of lines, using the index's own column conventions, in file order
//! with the same early stop as BAM, and whole reads of the lines in order.
//! The container knows no format: each line format implements
//! [`LineFormat`] in its own module (`bed`, `generic`, `gxf`, `sam`), and
//! VCF reads its lines itself.

use std::io::BufRead;

use noodles::csi::binning_index::index::header::format::{CoordinateSystem, Format};
use noodles::csi::binning_index::index::Header;
use noodles::csi::BinningIndex;

use std::sync::Arc;

use arrow_array::RecordBatch;
use arrow_schema::SchemaRef;

use crate::index::{BgzfChunkReader, IndexType, Placed, UnionPlan, VirtualRange, chunk_byte_ranges};
use crate::options::Region;
use crate::scan::{ChunkScan, ChunkScanner, Scan, ScanOptions, StreamReader, line_at};
use crate::source::{ByteRange, SparseBuffer};
use crate::{Error, Result};

/// The index names every tabix-indexed text format tries, in order: the
/// main name with `.tbi`, then with `.csi`.
pub static TABIX_COMPANIONS: &[crate::open::CompanionSpec] = &[crate::open::CompanionSpec {
    role: crate::open::Role::Index,
    names: &[crate::open::Name::Append(".tbi"), crate::open::Name::Append(".csi")],
}];

/// A tabix (or CSI with tabix header) index and the column conventions it
/// declares.
pub struct TabixTable {
    index: IndexType,
    header: Header,
    names: Vec<String>,
}

/// A tabix header's fields: the format (`generic`, `sam`, `vcf`), whether
/// positions in the file are 0-based, the column numbers as the header
/// stores them (1-based), the comment prefix and the lines skipped.
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize)]
pub struct TabixHeader {
    pub format: &'static str,
    pub zero_based: bool,
    pub chrom_column: usize,
    pub start_column: usize,
    pub end_column: Option<usize>,
    pub comment_prefix: char,
    pub skip_lines: u32,
}

/// A line's locus as the index sees it: 0-based half-open.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct LineLocus {
    pub start: u64,
    pub end: u64,
}

impl TabixTable {
    pub fn from_index_bytes(bytes: &[u8]) -> Result<Self> {
        let index = IndexType::from_csi_or_tbi(bytes)?;
        let header = match &index {
            IndexType::Linear(ix) => ix.header().cloned(),
            IndexType::Binned(ix) => ix.header().cloned(),
        }
        .ok_or_else(|| Error::InvalidData("index has no tabix header".into()))?;
        let names = header.reference_sequence_names().iter().map(|n| String::from_utf8_lossy(n).into_owned()).collect();
        Ok(Self { index, header, names })
    }

    /// Reference sequence names in index order (the index has no lengths).
    pub fn contigs(&self) -> &[String] {
        &self.names
    }

    pub fn header(&self) -> &Header {
        &self.header
    }

    /// The header's fields, for introspection.
    pub fn tabix_header(&self) -> TabixHeader {
        let (format, zero_based) = match self.header.format() {
            Format::Generic(cs) => ("generic", cs == CoordinateSystem::Bed),
            Format::Sam => ("sam", false),
            Format::Vcf => ("vcf", false),
        };
        TabixHeader {
            format,
            zero_based,
            chrom_column: self.header.reference_sequence_name_index() + 1,
            start_column: self.header.start_position_index() + 1,
            end_column: self.header.end_position_index().map(|i| i + 1),
            comment_prefix: char::from(self.header.line_comment_prefix()),
            skip_lines: self.header.line_skip_count(),
        }
    }

    /// The index's count of unplaced unmapped records, when it keeps one.
    pub fn unplaced_unmapped_record_count(&self) -> Option<u64> {
        self.index.unplaced_unmapped_record_count()
    }

    /// One past the largest position the index can address (2^29 for
    /// tabix); the end of a whole-contig query when the length is unknown.
    pub fn max_position(&self) -> u64 {
        self.index.max_position()
    }

    fn reference_sequence_id(&self, chrom: &str) -> Result<usize> {
        self.names
            .iter()
            .position(|n| n == chrom)
            .ok_or_else(|| Error::InvalidInput(format!("unknown reference sequence {chrom:?}")))
    }

    pub fn chunks(&self, chrom: &str, start: u64, end: u64) -> Result<Vec<VirtualRange>> {
        let id = self.reference_sequence_id(chrom)?;
        self.index.query(id, start, end)
    }

    /// The compressed bytes a region's chunks span ([`Table::estimate_bytes`]).
    pub fn estimate_bytes(&self, region: &Region) -> Result<Option<u64>> {
        if !matches!(region, Region::Locus { .. }) {
            return Ok(None);
        }
        let (chrom, start, end) = region.indexed()?;
        Ok(Some(crate::index::union_size(self.plan(chrom, start, end)?)))
    }

    /// The table split along its index ([`Table::partitions`]); `lengths`
    /// gives each contig's length where the caller knows it.
    pub fn partitions(&self, lengths: &[(String, Option<u64>)], n: usize, within: Option<&crate::locus::LocusSet>) -> Vec<crate::partition::Partition> {
        let length = |name: &str| lengths.iter().find(|(c, _)| c == name).and_then(|(_, l)| *l);
        let contigs: Vec<_> = self.names.iter().enumerate().map(|(id, name)| crate::partition::IndexedContig { name, length: length(name), id }).collect();
        crate::partition::split_by_index(&self.index, &contigs, n, within)
    }

    /// The byte range of each index chunk, in file order.
    pub fn plan(&self, chrom: &str, start: u64, end: u64) -> Result<Vec<ByteRange>> {
        let chunks = self.chunks(chrom, start, end)?;
        Ok(self.ranges_of(chrom, &chunks)?)
    }

    fn ranges_of(&self, chrom: &str, chunks: &[VirtualRange]) -> Result<Vec<ByteRange>> {
        Ok(chunk_byte_ranges(chunks, &self.index.block_starts(self.reference_sequence_id(chrom)?)))
    }

    /// The plan of a scan of sorted, disjoint intervals of `chrom`.
    pub fn plan_union(&self, chrom: &str, intervals: Vec<(u64, u64)>, opts: &ScanOptions) -> Result<UnionPlan> {
        self.index.plan_union(self.reference_sequence_id(chrom)?, intervals, opts)
    }

    /// A scan of the lines that overlap any of the sorted, disjoint
    /// `intervals` of `chrom`, parsed by `format` into batches of `schema`.
    pub fn scan_lines_of(self: &Arc<Self>, format: Box<dyn LineFormat>, schema: SchemaRef, chrom: &str, intervals: Vec<(u64, u64)>, opts: ScanOptions) -> Result<Box<dyn Scan>> {
        let plan = self.plan_union(chrom, intervals, &opts)?;
        let scanner = TextScanner { table: self.clone(), format, schema, chrom: chrom.to_string(), plan };
        Ok(Box::new(ChunkScan::new(scanner, opts)))
    }

    /// The 0-based half-open locus of a line, from the columns the index
    /// names, with the contig name as written. `None` for a comment line.
    pub fn line_locus<'a>(&self, line: &'a [u8]) -> Result<Option<(&'a [u8], LineLocus)>> {
        if line.first() == Some(&self.header.line_comment_prefix()) {
            return Ok(None);
        }
        // Columns are found by walking the line, which is cheap for the
        // leading columns an index names and saves collecting every column.
        let field = |i: usize| line.split(|&b| b == b'\t').nth(i);
        let col = |i: usize| field(i).ok_or_else(|| Error::InvalidData(format!("line has no column {}", i + 1)));
        let num = |i: usize| -> Result<u64> {
            std::str::from_utf8(col(i)?)
                .ok()
                .and_then(|s| s.trim().parse::<u64>().ok())
                .ok_or_else(|| Error::InvalidData(format!("column {} is not a position", i + 1)))
        };
        let name = col(self.header.reference_sequence_name_index())?;
        let start = num(self.header.start_position_index())?;
        let locus = match self.header.format() {
            Format::Vcf => {
                let start = start.saturating_sub(1);
                LineLocus { start, end: vcf_line_end(line, start) }
            }
            Format::Sam => {
                // POS is 1-based; the record spans what its CIGAR consumes of the
                // reference, at least one base (as tabix's preset has it).
                let span = cigar_text_span(col(5)?)?.max(1);
                LineLocus { start: start.saturating_sub(1), end: start.saturating_sub(1) + span }
            }
            Format::Generic(cs) => {
                let end = match self.header.end_position_index() {
                    Some(i) => num(i)?,
                    None => start,
                };
                match cs {
                    CoordinateSystem::Gff => LineLocus { start: start.saturating_sub(1), end },
                    CoordinateSystem::Bed => LineLocus { start, end: end.max(start) },
                }
            }
        };
        Ok(Some((name, locus)))
    }

    /// Scan plan chunks `[first, first + count)` from `source`, calling
    /// `visit` for each line overlapping the region, in file order, and
    /// stopping once a line starts at or past `end`. Returns the number of
    /// chunks consumed and whether the region is complete.
    pub fn scan_lines(
        &self,
        source: &SparseBuffer,
        chrom: &str,
        start: u64,
        end: u64,
        first: usize,
        count: usize,
        visit: impl FnMut(&[u8], LineLocus) -> Result<()>,
    ) -> Result<crate::scan::ScanStatus> {
        let chunks = self.chunks(chrom, start, end)?;
        self.scan_lines_in(&UnionPlan::of_chunks(start, end, &chunks), source, chrom, first, count, visit)
    }

    /// `scan_lines` over a plan, for the lines that overlap any of its
    /// intervals.
    pub fn scan_lines_in(
        &self,
        plan: &UnionPlan,
        source: &SparseBuffer,
        chrom: &str,
        first: usize,
        count: usize,
        mut visit: impl FnMut(&[u8], LineLocus) -> Result<()>,
    ) -> Result<crate::scan::ScanStatus> {
        let chunks = &plan.chunks;
        let last = chunks.len().min(first + count);
        let mut scanned = 0;
        let mut done = last >= chunks.len();
        let mut line = Vec::new();
        'chunks: for chunk in &chunks[first..last] {
            scanned += 1;
            let bgzf = noodles::bgzf::io::Reader::new(source.reader());
            let mut reader = BgzfChunkReader::new(bgzf, vec![chunk.range]);
            loop {
                line.clear();
                if reader.read_until(b'\n', &mut line)? == 0 {
                    break;
                }
                while matches!(line.last(), Some(b'\n' | b'\r')) {
                    line.pop();
                }
                if line.is_empty() {
                    continue;
                }
                let Some((name, locus)) = self.line_locus(&line)? else { continue };
                if name != chrom.as_bytes() {
                    continue;
                }
                match plan.place(chunk, locus.start, || Ok(locus.end))? {
                    Placed::Keep => visit(&line, locus)?,
                    Placed::Skip => {}
                    Placed::ChunkDone => break,
                    Placed::Done => {
                        done = true;
                        break 'chunks;
                    }
                }
            }
        }
        Ok(crate::scan::ScanStatus { scanned, done })
    }
}

/// The exclusive 0-based end of a VCF line whose 0-based start is `start`:
/// the same end as the VCF `end` column (`record_end` in the VCF format
/// module). It is the largest of [`vcf_info_end`] and `start + LEN` over
/// every sample for a `<*>` or `<NON_REF>` block. Values that do not parse
/// are left out here; decoding the record reports them.
///
/// An index built by a tool that takes a record's extent from REF and
/// `END` alone, as older htslib does, may have binned a record by a
/// shorter end than this one. Such a record is still found when that
/// shorter end reaches into the index window (16 kb in a `.tbi`) where the
/// region starts, since the index then lists it for that window. A record
/// whose shorter end stops in an earlier window, and whose SVLEN or LEN
/// alone reaches the region, may be missed: only a read without the index
/// is sure to see it. htslib 1.24 counts SVLEN and LEN when it builds an
/// index, so its indexes do not have this limit.
fn vcf_line_end(line: &[u8], start: u64) -> u64 {
    let fields: Vec<&[u8]> = line.split(|&b| b == b'\t').collect();
    let field = |i: usize| fields.get(i).copied().unwrap_or_default();
    let alts: Vec<&[u8]> = field(4).split(|&b| b == b',').collect();
    let ref_len = (field(3).len() as i64).max(1);
    let mut end = vcf_info_end(field(7), &alts, start as i64, ref_len).max(0) as u64;
    if alts.iter().any(|a| *a == b"<*>" || *a == b"<NON_REF>")
        && let Some(at) = field(8).split(|&b| b == b':').position(|k| k == b"LEN")
    {
        for sample in fields.iter().skip(9) {
            if let Some(l) = sample.split(|&b| b == b':').nth(at).and_then(vcf_int) {
                end = end.max(start.saturating_add_signed(l));
            }
        }
    }
    end
}

/// The end of a VCF record that its REF and the text of its INFO column
/// give: the largest of the REF end (`start + ref_len`), `END`, and the REF
/// end plus `|SVLEN|` for each deletion-like symbolic allele in `alts`.
/// `END` and SVLEN are read as integers whatever type the header declares
/// for them, and a value that is not an integer is left out. The tabix
/// line extent and the VCF `end` column both use this rule.
pub fn vcf_info_end(info: &[u8], alts: &[&[u8]], start: i64, ref_len: i64) -> i64 {
    let ref_end = start + ref_len;
    let mut end = ref_end;
    for item in info.split(|&b| b == b';') {
        if let Some(e) = item.strip_prefix(b"END=").and_then(vcf_int) {
            end = end.max(e);
        } else if let Some(v) = item.strip_prefix(b"SVLEN=") {
            for (alt, l) in alts.iter().zip(v.split(|&b| b == b',')) {
                if let (true, Some(l)) = (vcf_spans_reference(alt), vcf_int(l)) {
                    end = end.max(ref_end + l.abs());
                }
            }
        }
    }
    end
}

fn vcf_int(v: &[u8]) -> Option<i64> {
    std::str::from_utf8(v).ok().and_then(|s| s.parse::<i64>().ok())
}

/// Whether a symbolic ALT allele describes a segment of the reference, so
/// that its SVLEN is a span: `<DEL>`, `<DUP>`, `<INV>`, `<CNV>` and their
/// subtypes.
pub fn vcf_spans_reference(alt: &[u8]) -> bool {
    alt.strip_prefix(b"<")
        .and_then(|s| s.strip_suffix(b">"))
        .map(|id| matches!(id.split(|&b| b == b':').next(), Some(b"DEL" | b"DUP" | b"INV" | b"CNV")))
        .unwrap_or(false)
}

/// The reference span of a SAM CIGAR string (`*` is none): what the SAM
/// preset of a tabix index takes as a line's extent.
fn cigar_text_span(cigar: &[u8]) -> Result<u64> {
    if cigar == b"*" {
        return Ok(0);
    }
    let mut span = 0u64;
    let mut len = 0u64;
    for &c in cigar {
        if c.is_ascii_digit() {
            len = len * 10 + u64::from(c - b'0');
        } else {
            if matches!(c, b'M' | b'D' | b'N' | b'=' | b'X') {
                span += len;
            } else if !matches!(c, b'I' | b'S' | b'H' | b'P') {
                return Err(Error::InvalidData(format!("bad CIGAR operation {:?}", c as char)));
            }
            len = 0;
        }
    }
    Ok(span)
}

/// A text format whose lines a tabix index can address: how its lines
/// become batches, and which lines a whole read skips.
pub trait LineFormat: Send + Sync {
    /// A builder of this format's batches, fed one line at a time. `names`
    /// are the index's contig names, for dictionary columns.
    fn builder<'a>(&'a self, names: &[String], batch_size: usize) -> Result<Box<dyn LineBuilder + 'a>>;

    /// What a line means to a whole read: a record, a comment or header
    /// line to skip, or the end of the records. An indexed read never sees
    /// header lines, since the index points past them.
    fn role(&self, line: &[u8]) -> LineRole;
}

/// What a line of a whole read means to its format.
pub enum LineRole {
    Record,
    Skip,
    /// No more records follow, as `##FASTA` or a `>` line in a GFF3.
    End,
}

/// A batch builder that takes the lines of a text format.
pub trait LineBuilder {
    fn push_line(&mut self, line: &[u8]) -> Result<()>;
    fn len(&self) -> usize;
    fn finish(&mut self) -> Result<RecordBatch>;

    /// Push a line, and move the batch to `batches` when it is full.
    fn push_into(&mut self, line: &[u8], batch_size: usize, batches: &mut Vec<RecordBatch>) -> Result<()> {
        self.push_line(line)?;
        if self.len() >= batch_size {
            batches.push(self.finish()?);
        }
        Ok(())
    }

    /// Move what is left to `batches`.
    fn flush_into(&mut self, batches: &mut Vec<RecordBatch>) -> Result<()> {
        if self.len() > 0 {
            batches.push(self.finish()?);
        }
        Ok(())
    }
}

/// The chunk scanner behind [`TabixTable::scan_lines_of`]: one builder per
/// group of chunks.
pub struct TextScanner {
    table: Arc<TabixTable>,
    format: Box<dyn LineFormat>,
    schema: SchemaRef,
    chrom: String,
    plan: UnionPlan,
}

impl ChunkScanner for TextScanner {
    fn schema(&self) -> &SchemaRef {
        &self.schema
    }

    fn ranges(&self) -> &[ByteRange] {
        &self.plan.ranges
    }

    fn scan_group(&mut self, source: &SparseBuffer, first: usize, count: usize, batch_size: usize, batches: &mut Vec<RecordBatch>) -> Result<crate::scan::ScanStatus> {
        let mut b = self.format.builder(&self.table.names, batch_size)?;
        let status = self.table.scan_lines_in(&self.plan, source, &self.chrom, first, count, |line, _| b.push_into(line, batch_size, batches))?;
        b.flush_into(batches)?;
        Ok(status)
    }
}

/// A tabix index names contigs but stores no lengths; no contigs without
/// an index.
pub fn index_contigs(table: Option<&TabixTable>) -> Vec<(String, Option<u64>)> {
    table.map(|t| t.names.iter().map(|n| (n.clone(), None)).collect()).unwrap_or_default()
}

/// The index a region query needs, or the error that says so.
pub fn index_required(table: Option<&Arc<TabixTable>>) -> Result<&Arc<TabixTable>> {
    table.ok_or_else(|| Error::InvalidInput("a region query needs the tabix or CSI index; without one the file can only be scanned whole".into()))
}

/// The sequential shape over the lines of a text format: the lines its
/// [`LineFormat::role`] skips are skipped, and a line that ends the records
/// ends the read.
pub struct TextLinesReader {
    format: Box<dyn LineFormat>,
    names: Vec<String>,
    schema: SchemaRef,
    ended: bool,
    /// Lines still to skip at the start of the file, whatever they hold.
    skip: u32,
}

impl TextLinesReader {
    /// `names` are the contig names for dictionary columns (the index's,
    /// or none); `schema` is what `format`'s builders produce.
    pub fn new(format: Box<dyn LineFormat>, names: Vec<String>, schema: SchemaRef) -> Self {
        Self { format, names, schema, ended: false, skip: 0 }
    }

    /// Skip the first `n` lines of the file, as a tabix header's
    /// `skip_lines` asks, before asking the format what each line is.
    pub fn skipping(mut self, n: u32) -> Self {
        self.skip = n;
        self
    }
}

impl StreamReader for TextLinesReader {
    fn schema(&self) -> &SchemaRef {
        &self.schema
    }

    fn consume(&mut self, bytes: &[u8], eof: bool, batch_size: usize, batches: &mut Vec<RecordBatch>) -> Result<usize> {
        if self.ended {
            return Ok(bytes.len());
        }
        let mut i = 0;
        let mut b = self.format.builder(&self.names, batch_size)?;
        while let Some((line, n)) = line_at(bytes, i, eof) {
            i += n;
            if self.skip > 0 {
                self.skip -= 1;
                continue;
            }
            match self.format.role(line) {
                LineRole::Record => b.push_into(line, batch_size, batches)?,
                LineRole::Skip => {}
                LineRole::End => {
                    self.ended = true;
                    i = bytes.len();
                    break;
                }
            }
        }
        b.flush_into(batches)?;
        Ok(i)
    }

    fn finish(&mut self, _batches: &mut Vec<RecordBatch>) -> Result<()> {
        Ok(())
    }
}
