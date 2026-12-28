//! CRAM as a mapping onto the alignment record type, through the
//! batch builder BAM and SAM text share.
//!
//! noodles decodes a slice through `slice.records(repository, ...)`, which
//! asks a `fasta::Repository` for the slice's whole reference contig before
//! it reads any record. oxbow's core does no I/O, so the reference
//! arrives as bytes fetched beforehand, in three steps: the core names the
//! windows a query needs ([`CramTable::reference_windows`], from the
//! `.crai`), the host fetches them from the FASTA, and the scan takes them
//! as a [`Reference`]. An adapter serves them to noodles as buffers of the
//! contig's length, zero outside the windows; records never read outside
//! their slice's span, which the windows cover.

use std::collections::HashMap;
use std::io::{self, Cursor};
use std::sync::Arc;

use arrow_array::RecordBatch;
use arrow_schema::SchemaRef;
use noodles::sam::alignment::Record as _;

use crate::bam::{BamInner, BamOptions, BatchBuilder};
use crate::locus::{LocusSet, any_overlap};
use crate::open::{CompanionSpec, Fetched, Format, Header, Name, Object, OpenState, Opened, Opening, Role, Step as OpenStep, companion_outcome, first_round, parse_options, read_header, FIRST_READ};
use crate::options::{Coords, Region, Select, Table};
use crate::scan::{Scan, ScanOptions, Walk, WalkScan};
use crate::source::{ByteRange, SparseBuffer};
use crate::{Error, Result};

/// What reading CRAM through this decoder gives that a BAM read would not,
/// stated beside the records, not in them. Serialized in this field order:
///
/// - `decoder`: the decoder and its version;
/// - `names`: `"generated"`: a read whose name the file does not store gets
///   one, the record's counter as text;
/// - `md_nm`: `"as stored"`: `MD` and `NM` are not recomputed;
/// - `cigar`: `"M"`: `=` and `X` operations come back as `M`, since CRAM
///   keeps the mismatches as read features, not the CIGAR's style;
/// - `unmapped_mapping_quality`: `0`: CRAM stores none for an unmapped read,
///   and it reads as 0, as htslib gives it.
pub const DECODING: Decoding = Decoding {
    decoder: "noodles-cram 0.103",
    names: "generated",
    md_nm: "as stored",
    cigar: "M",
    unmapped_mapping_quality: 0,
};

/// The facts of [`DECODING`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize)]
pub struct Decoding {
    pub decoder: &'static str,
    pub names: &'static str,
    pub md_nm: &'static str,
    pub cigar: &'static str,
    pub unmapped_mapping_quality: u8,
}

/// How many bytes to ask for when a container's length is not known yet.
const PROBE: u64 = 64 * 1024;

/// The longest container header to look for the end of. A header is a few
/// dozen bytes and up to five for each slice; bytes that are not a header,
/// where a wrong index points, can claim millions of slices.
const LONGEST_HEADER: usize = 1 << 20;

/// A CRAM opened with its index and declaration (`BamOptions`, as for BAM).
#[derive(Clone)]
pub struct CramTable {
    /// Every declared column, for a scan that selects its own.
    full: Arc<BamInner>,
    /// The table's default selection.
    inner: Arc<BamInner>,
    index: Option<Arc<Vec<noodles::cram::crai::Record>>>,
    /// Where the first data container starts.
    data_start: u64,
    coords: Coords,
    schema: SchemaRef,
}

/// Reference bases for a scan: windows of contigs, each a 0-based start and
/// the bases from there.
#[derive(Debug, Clone, Default)]
pub struct Reference {
    windows: HashMap<String, Vec<(u64, Vec<u8>)>>,
}

impl Reference {
    pub fn new() -> Self {
        Self::default()
    }

    /// Add the bases of `contig` starting at 0-based `start`.
    pub fn insert(&mut self, contig: &str, start: u64, bases: Vec<u8>) {
        self.windows.entry(contig.to_string()).or_default().push((start, bases));
    }

    pub fn is_empty(&self) -> bool {
        self.windows.is_empty()
    }
}

impl CramTable {
    /// `header_bytes` is the start of the file through the header container
    /// (an `UnexpectedEof` error means fetch more); `index_bytes` the
    /// `.crai`, or None: then only a whole scan is possible.
    pub fn open(header_bytes: &[u8], index_bytes: Option<&[u8]>, opts: BamOptions) -> Result<Self> {
        let index = index_bytes.map(parse_index).transpose()?.map(Arc::new);
        Self::open_with_index(header_bytes, index, opts)
    }

    /// Open over an index already parsed, shared with other handles on the
    /// file, or over none.
    pub fn open_with_index(header_bytes: &[u8], index: Option<Arc<Vec<noodles::cram::crai::Record>>>, opts: BamOptions) -> Result<Self> {
        let (base, data_start) = Self::parse_header(header_bytes)?;
        Self::from_parsed(&base, index, data_start, opts)
    }

    /// A table over a file already parsed: `base`'s header, the `.crai` and
    /// where the first data container starts, with the declaration in
    /// `opts`.
    pub fn from_parsed(base: &BamInner, index: Option<Arc<Vec<noodles::cram::crai::Record>>>, data_start: u64, opts: BamOptions) -> Result<Self> {
        let full = base.declare(crate::bam::declared_tags(opts.tags)?, opts.tags_other)?;
        let (full, inner) = full.with_default(&None)?;
        let schema = opts.coords.label(inner.schema(), crate::bam::POSITIONS);
        Ok(Self { full, inner, index, data_start, coords: opts.coords, schema })
    }

    /// The header from the file's start, with no tags declared, and where
    /// the first data container starts. An `UnexpectedEof` error means
    /// `header_bytes` ends inside the header container.
    pub fn parse_header(header_bytes: &[u8]) -> Result<(BamInner, u64)> {
        let mut reader = noodles::cram::io::Reader::new(Cursor::new(header_bytes));
        let header = reader.read_header()?;
        let data_start = reader.get_ref().position();
        let header_text = {
            let mut w = noodles::sam::io::Writer::new(Vec::new());
            w.write_header(&header)?;
            String::from_utf8_lossy(&w.into_inner()).into_owned()
        };
        Ok((BamInner::with_text(header, header_text, Vec::new(), Select::Omit)?, data_start))
    }

    /// True when `header_bytes` ends before the header container does.
    pub fn header_needs_more(header_bytes: &[u8]) -> bool {
        matches!(noodles::cram::io::Reader::new(Cursor::new(header_bytes)).read_header(), Err(e) if e.kind() == io::ErrorKind::UnexpectedEof)
    }

    pub fn header(&self) -> &noodles::sam::Header {
        self.inner.header()
    }

    pub fn header_text(&self) -> &str {
        self.inner.header_text()
    }

    pub fn has_index(&self) -> bool {
        self.index.is_some()
    }

    /// The parsed index, to share with another handle on the file.
    pub fn index(&self) -> Option<&Arc<Vec<noodles::cram::crai::Record>>> {
        self.index.as_ref()
    }

    /// The reference windows a scan of `region` needs, as 0-based half-open
    /// `(contig, start, end)`, merged per contig: the spans of every slice
    /// the scan decodes. A slice that spans several contigs has one index
    /// line per contig, and all of them are needed, since noodles decodes
    /// the whole slice. Unplaced records need none. Without an index the
    /// windows are not known: None.
    pub fn reference_windows(&self, region: &Region) -> Result<Option<Vec<(String, u64, u64)>>> {
        self.windows(&self.filter_of(region)?)
    }

    /// The reference windows a scan of the union `set` needs, as
    /// [`reference_windows`](Self::reference_windows) gives them. The set
    /// names one contig: see [`scan_union_with_reference`](Self::scan_union_with_reference).
    pub fn reference_windows_of_union(&self, set: &LocusSet) -> Result<Option<Vec<(String, u64, u64)>>> {
        self.windows(&self.filter_of_union(set)?)
    }

    fn windows(&self, filter: &Filter) -> Result<Option<Vec<(String, u64, u64)>>> {
        let Some(index) = &self.index else { return Ok(None) };
        let slices = self.slices_for(index, filter);
        let mut per: HashMap<usize, Vec<(u64, u64)>> = HashMap::new();
        for r in index.iter() {
            if !slices.contains(&(r.offset(), r.landmark())) {
                continue;
            }
            let (Some(id), Some(start)) = (r.reference_sequence_id(), r.alignment_start()) else { continue };
            let s = start.get() as u64 - 1;
            per.entry(id).or_default().push((s, s + r.alignment_span() as u64));
        }
        let names = self.inner.contigs();
        let spans: Vec<(usize, u64, u64)> = per.into_iter().flat_map(|(id, v)| v.into_iter().map(move |(s, e)| (id, s, e))).collect();
        merge_spans(spans)
            .into_iter()
            .map(|(id, s, e)| {
                let name = &names.get(id).ok_or_else(|| Error::InvalidData(format!("index names reference sequence {id}, which the header lacks")))?.0;
                Ok((name.clone(), s, e))
            })
            .collect::<Result<Vec<_>>>()
            .map(Some)
    }

    /// What a scan of `region` keeps.
    fn filter_of(&self, region: &Region) -> Result<Filter> {
        Ok(match region {
            Region::Locus { .. } => {
                let (chrom, start, end) = region.indexed()?;
                Filter::Loci(self.inner.reference_sequence_id(chrom)?, Arc::from([(start, end)]))
            }
            Region::Unplaced => Filter::Unplaced,
            Region::All => Filter::All,
        })
    }

    /// What a scan of the union `set` keeps: the records of its one contig
    /// that overlap any of its intervals. An empty set keeps none. A set on
    /// several contigs is an error, so that a scan holds the reference of
    /// one contig.
    fn filter_of_union(&self, set: &LocusSet) -> Result<Filter> {
        let mut contigs = set.contigs();
        let (chrom, None) = (contigs.next(), contigs.next()) else {
            return Err(Error::InvalidInput("a CRAM scan reads the intervals of one contig of a union at a time".into()));
        };
        let Some(chrom) = chrom else { return Ok(Filter::Loci(0, Arc::from([]))) };
        let intervals: Vec<(u64, u64)> = set.intervals(chrom).iter().map(|&(s, e)| (s.max(0) as u64, e.max(0) as u64)).collect();
        Ok(Filter::Loci(self.inner.reference_sequence_id(chrom)?, intervals.into()))
    }

    /// The slices a scan with `filter` decodes, as `(container offset, slice
    /// landmark)`.
    fn slices_for(&self, index: &[noodles::cram::crai::Record], filter: &Filter) -> Vec<(u64, u64)> {
        let mut out: Vec<(u64, u64)> = match filter {
            Filter::All => index.iter().map(|r| (r.offset(), r.landmark())).collect(),
            Filter::Unplaced => index.iter().filter(|r| r.reference_sequence_id().is_none()).map(|r| (r.offset(), r.landmark())).collect(),
            Filter::Loci(id, intervals) => index
                .iter()
                .filter(|r| r.reference_sequence_id() == Some(*id))
                .filter(|r| match r.alignment_start() {
                    Some(s) => {
                        let s = s.get() as u64 - 1;
                        any_overlap(intervals, s, s + (r.alignment_span() as u64).max(1))
                    }
                    None => false,
                })
                .map(|r| (r.offset(), r.landmark()))
                .collect(),
        };
        out.sort_unstable();
        out.dedup();
        out
    }

    /// The reference windows of a whole file, found without an index: a scan
    /// over every container that reads each slice's contig, start and span
    /// from its header. A slice that spans several contigs states no span,
    /// so its records are decoded with no reference bases (noodles reads
    /// them only for `sequence()`, which this pass never calls) to find
    /// theirs. The scan yields one batch of `(contig, start, end)` rows,
    /// 0-based half-open, merged per contig: what `reference_windows` gives
    /// for a whole scan of an indexed file.
    pub fn scan_file_windows(&self, opts: &ScanOptions) -> Result<Box<dyn Scan>> {
        let schema = Arc::new(arrow_schema::Schema::new(vec![
            arrow_schema::Field::new("contig", arrow_schema::DataType::Utf8, false),
            arrow_schema::Field::new("start", arrow_schema::DataType::UInt64, false),
            arrow_schema::Field::new("end", arrow_schema::DataType::UInt64, false),
        ]));
        let (inner, out_schema) = (self.inner.clone(), schema.clone());
        let mut walk = Walker::new(None, self.data_start);
        let plan = move |source: &SparseBuffer| walk.plan(source);
        let produce = move |source: &SparseBuffer, data: &[ByteRange]| -> Result<Vec<RecordBatch>> {
            let spans = with_stack(|| file_spans(&inner, source, data))?;
            let names = inner.contigs();
            let windows = merge_spans(spans);
            let contig = arrow_array::StringArray::from_iter_values(windows.iter().map(|(id, _, _)| names[*id].0.as_str()));
            let start = arrow_array::UInt64Array::from_iter_values(windows.iter().map(|w| w.1));
            let end = arrow_array::UInt64Array::from_iter_values(windows.iter().map(|w| w.2));
            Ok(vec![RecordBatch::try_new(out_schema.clone(), vec![Arc::new(contig), Arc::new(start), Arc::new(end)])?])
        };
        Ok(Box::new(WalkScan::new(schema, opts.clone(), plan, produce)))
    }

    /// A scan of `region` with the reference bases in `reference`. A slice
    /// that needs bases `reference` lacks is an error that names the contig.
    pub fn scan_with_reference(&self, region: &Region, opts: &ScanOptions, reference: Reference) -> Result<Box<dyn Scan>> {
        let scan = self.scan_canonical(self.filter_of(region)?, opts, reference)?;
        Ok(self.coords.apply(scan, crate::bam::POSITIONS))
    }

    /// A scan of the union `set`, with the reference bases in `reference`:
    /// each record of the set's one contig that overlaps any interval,
    /// once and in file order. Each slice is decoded once, however many
    /// intervals it holds, and a CRAM record lies in one slice. A set on
    /// several contigs is an error: a union is read one contig at a time,
    /// so that the reference is held one contig at a time.
    pub fn scan_union_with_reference(&self, set: &LocusSet, opts: &ScanOptions, reference: Reference) -> Result<Box<dyn Scan>> {
        let scan = self.scan_canonical(self.filter_of_union(set)?, opts, reference)?;
        Ok(self.coords.apply(scan, crate::bam::POSITIONS))
    }

    /// The bytes of the slices each of the sorted, disjoint `intervals`
    /// needs, with a slice that several need counted for the first.
    fn slice_bytes(&self, id: usize, intervals: &[(u64, u64)]) -> Vec<u64> {
        let mut out = vec![0; intervals.len()];
        for r in self.index.iter().flat_map(|index| index.iter()).filter(|r| r.reference_sequence_id() == Some(id)) {
            let Some(start) = r.alignment_start() else { continue };
            let start = start.get() as u64 - 1;
            let first = intervals.partition_point(|&(_, end)| end <= start);
            if intervals.get(first).is_some_and(|&(s, _)| s < start + (r.alignment_span() as u64).max(1)) {
                out[first] += r.slice_length();
            }
        }
        out
    }

    fn scan_canonical(&self, filter: Filter, opts: &ScanOptions, reference: Reference) -> Result<Box<dyn Scan>> {
        // The containers to read: those holding the region's slices through
        // the index, or every container from the first without one. Through
        // the index, only the chosen slices are decoded: they are the ones
        // `reference_windows` covered, and a container can hold others.
        let mut chosen: Option<std::collections::HashSet<(u64, u64)>> = None;
        let containers: Option<Vec<(u64, Option<u64>)>> = match &self.index {
            Some(index) => {
                let mut offsets: Vec<u64> = index.iter().map(|r| r.offset()).collect();
                offsets.sort_unstable();
                offsets.dedup();
                let slices = self.slices_for(index, &filter);
                let wanted: Vec<u64> = {
                    let mut w: Vec<u64> = slices.iter().map(|&(o, _)| o).collect();
                    w.dedup();
                    w
                };
                chosen = Some(slices.into_iter().collect());
                // A container ends where the next one starts; the last one
                // ends at the end-of-file container, found by reading.
                Some(wanted.into_iter().map(|o| (o, offsets.iter().copied().find(|&n| n > o))).collect())
            }
            None if matches!(filter, Filter::Loci(..)) => {
                return Err(Error::InvalidInput("a region query needs the CRAM index (.crai); without one the file can only be scanned whole".into()));
            }
            None => None,
        };
        let inner = BamInner::for_scan(&self.full, &self.inner, opts)?;
        let (schema, batch_size, data_start) = (inner.schema().clone(), opts.batch_size, self.data_start);
        let mut walk = Walker::new(containers, data_start);
        let plan = move |source: &SparseBuffer| walk.plan(source);
        let produce = move |source: &SparseBuffer, data: &[ByteRange]| with_stack(|| decode(&inner, source, data, chosen.as_ref(), &filter, reference, batch_size));
        Ok(Box::new(WalkScan::new(schema, opts.clone(), plan, produce)))
    }
}

impl Table for CramTable {
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn schema(&self) -> &SchemaRef {
        &self.schema
    }

    fn contigs(&self) -> Vec<(String, Option<u64>)> {
        self.inner.contigs().into_iter().map(|(n, l)| (n, Some(l))).collect()
    }

    /// Each record names its contig by an ID into the header's dictionary.
    fn contigs_complete(&self) -> bool {
        true
    }

    /// A scan without reference bases: enough for unplaced records and for
    /// files that store their reference or need none.
    fn scan(&self, region: &Region, opts: &ScanOptions) -> Result<Box<dyn Scan>> {
        self.scan_with_reference(region, opts, Reference::default())
    }

    /// The intervals are read in groups whose slices hold about
    /// `opts.window` bytes, since a scan holds all of its slices at once. A
    /// slice that two groups share is decoded for each.
    fn scan_union(&self, chrom: &str, intervals: &[(i64, i64)], opts: &ScanOptions) -> Result<Box<dyn Scan>> {
        let id = self.inner.reference_sequence_id(chrom)?;
        let indexed = crate::options::indexed_union(chrom, intervals)?;
        let mut groups: Vec<&[(i64, i64)]> = Vec::new();
        let (mut first, mut held) = (0, 0);
        for (i, bytes) in self.slice_bytes(id, &indexed).into_iter().enumerate() {
            if i > first && held + bytes > opts.window {
                groups.push(&intervals[first..i]);
                (first, held) = (i, 0);
            }
            held += bytes;
        }
        groups.push(&intervals[first..]);
        crate::partition::scan_groups(groups.into_iter(), opts, |group, opts| {
            let filter = Filter::Loci(id, crate::options::indexed_union(chrom, group)?.into());
            Ok(self.coords.apply(self.scan_canonical(filter, opts, Reference::default())?, crate::bam::POSITIONS))
        })
    }

    /// The bytes of the slices the `.crai` names for the region. A slice
    /// that spans several contigs has a line per contig and is counted once;
    /// container headers, a few dozen bytes each, are not counted.
    fn estimate_bytes(&self, region: &Region) -> Result<Option<u64>> {
        let (Region::Locus { .. }, Some(index)) = (region, self.index.as_ref()) else { return Ok(None) };
        let chosen: std::collections::HashSet<(u64, u64)> = self.slices_for(index, &self.filter_of(region)?).into_iter().collect();
        let mut seen = std::collections::HashSet::new();
        Ok(Some(
            index
                .iter()
                .filter(|r| chosen.contains(&(r.offset(), r.landmark())) && seen.insert((r.offset(), r.landmark())))
                .map(|r| r.slice_length())
                .sum(),
        ))
    }
}

/// The records a scan keeps: every one, the unplaced ones, or those of
/// one contig that overlap any of its sorted, disjoint intervals.
#[derive(Debug, Clone)]
enum Filter {
    All,
    Unplaced,
    Loci(usize, Arc<[(u64, u64)]>),
}

/// Which containers a scan reads and how far each extends. With an index
/// the containers are listed; without one they are walked from the first,
/// each container's length read from its header.
struct Walker {
    listed: Option<Vec<(u64, Option<u64>)>>,
    data_start: u64,
}

impl Walker {
    fn new(listed: Option<Vec<(u64, Option<u64>)>>, data_start: u64) -> Self {
        Self { listed, data_start }
    }

    fn plan(&mut self, source: &SparseBuffer) -> Result<Walk> {
        let mut need = Vec::new();
        let mut data = Vec::new();
        match &self.listed {
            Some(list) => {
                for &(start, end) in list {
                    match end {
                        Some(end) => match source.slice(start, end) {
                            Some(_) => data.push((start, end)),
                            None => need.push((start, end)),
                        },
                        None => match container_extent(source, start)? {
                            Extent::Known(end) => match source.slice(start, end) {
                                Some(_) => data.push((start, end)),
                                None => need.push((start, end)),
                            },
                            Extent::Need(range) => need.push(range),
                            Extent::Eof => {}
                        },
                    }
                }
            }
            None => {
                // Walk every container from the first to the end-of-file one.
                let mut at = self.data_start;
                loop {
                    match container_extent(source, at)? {
                        Extent::Known(end) => {
                            data.push((at, end));
                            if source.slice(at, end).is_none() {
                                need.push((at, end));
                                break;
                            }
                            at = end;
                        }
                        Extent::Need(range) => {
                            need.push(range);
                            break;
                        }
                        Extent::Eof => break,
                    }
                }
            }
        }
        Ok(if need.is_empty() { Walk::Data(data) } else { Walk::Need(need) })
    }
}

enum Extent {
    /// The container ends here (exclusive).
    Known(u64),
    /// More bytes are needed to read the container's header.
    Need(ByteRange),
    /// The end-of-file container: nothing to decode.
    Eof,
}

/// How far the container at `start` extends, from its header in `source`.
fn container_extent(source: &SparseBuffer, start: u64) -> Result<Extent> {
    // Every byte held from `start` on; `u32::MAX` fits a `usize` everywhere.
    let head = source.slice_up_to(start, start + u64::from(u32::MAX)).unwrap_or_default();
    match container_header(head)? {
        Some((_, 0)) => Ok(Extent::Eof),
        Some((header, data)) => Ok(Extent::Known(start + header as u64 + data)),
        None if head.len() >= LONGEST_HEADER => Err(Error::InvalidData(format!("no CRAM container header at byte {start}: the file is damaged, or its index is of another file"))),
        // Ask for twice what is held, for a header that names many slices.
        None => Ok(Extent::Need((start, start + (head.len() as u64 * 2).max(PROBE)))),
    }
}

/// The length of the container header at the front of `bytes` and of the
/// data after it (CRAM §7), with no data for the end-of-file container;
/// `None` when `bytes` end inside the header. The header's checksum is
/// checked here, so that a damaged length is never fetched; the other fields
/// are checked when the container is decoded.
fn container_header(bytes: &[u8]) -> Result<Option<(usize, u64)>> {
    // One ITF8 or LTF8 integer: the leading ones of its first byte say how
    // many bytes follow, at most `most`.
    fn skip(b: &[u8], i: &mut usize, most: u32) -> Option<()> {
        *i += 1 + b.get(*i)?.leading_ones().min(most) as usize;
        (*i <= b.len()).then_some(())
    }
    let parse = || {
        let length = i32::from_le_bytes(bytes.get(..4)?.try_into().ok()?);
        let mut i = 4;
        let (id, start) = (itf8(bytes, &mut i).ok()?, itf8(bytes, &mut i).ok()?);
        skip(bytes, &mut i, 4)?; // span
        skip(bytes, &mut i, 4)?; // records
        skip(bytes, &mut i, 8)?; // record counter
        skip(bytes, &mut i, 8)?; // bases
        let blocks = itf8(bytes, &mut i).ok()?;
        for _ in 0..itf8(bytes, &mut i).ok()? {
            skip(bytes, &mut i, 4)?; // a slice's position
        }
        let expected = u32::from_le_bytes(bytes.get(i..i + 4)?.try_into().ok()?);
        let mut crc = flate2::Crc::new();
        crc.update(&bytes[..i]);
        let eof = (length, id, start, blocks) == (15, -1, 4_542_278, 1);
        Some((i + 4, if eof { 0 } else { length }, expected, crc.sum()))
    };
    let Some((header, length, expected, actual)) = parse() else { return Ok(None) };
    if actual != expected {
        return Err(Error::InvalidData(format!("a CRAM container header is damaged: its checksum is {expected:08x}, but its bytes give {actual:08x}")));
    }
    let length = u64::try_from(length).map_err(|_| Error::InvalidData(format!("a CRAM container gives its length as {length}")))?;
    Ok(Some((header, length)))
}

/// Run `decode` with room on the stack for noodles' CRAM 3.1 codecs, which
/// take more than the 2 MB that threads get by default.
#[cfg(not(target_family = "wasm"))]
fn with_stack<T: Send>(decode: impl FnOnce() -> Result<T> + Send) -> Result<T> {
    std::thread::scope(|scope| {
        let thread = std::thread::Builder::new().name("oxbow-cram".into()).stack_size(8 << 20).spawn_scoped(scope, decode)?;
        thread.join().unwrap_or_else(|panic| std::panic::resume_unwind(panic))
    })
}

/// WebAssembly has no threads here; `.cargo/config.toml` sets its stack.
#[cfg(target_family = "wasm")]
fn with_stack<T>(decode: impl FnOnce() -> Result<T>) -> Result<T> {
    decode()
}

/// Decode the containers in `data` into batches of the records `filter`
/// admits, decoding only the slices in `chosen` when it is given (as
/// `(container offset, slice landmark)`, the `.crai`'s keys).
fn decode(
    inner: &Arc<BamInner>,
    source: &SparseBuffer,
    data: &[ByteRange],
    chosen: Option<&std::collections::HashSet<(u64, u64)>>,
    filter: &Filter,
    reference: Reference,
    batch_size: usize,
) -> Result<Vec<RecordBatch>> {
    let header = inner.header();
    let lengths: HashMap<String, u64> = inner.contigs().into_iter().collect();
    let repository = noodles::fasta::Repository::new(WindowAdapter { reference, lengths });
    let mut builder = BatchBuilder::new(inner, batch_size).cram();
    let mut batches = Vec::new();
    let mut container = noodles::cram::io::reader::Container::default();
    let mut last_contig: Option<usize> = None;
    // In a coordinate-sorted file each contig's reads come together, so the
    // repository can drop a contig's buffer when the next contig starts. In
    // any other order the contigs alternate, and dropping would make noodles
    // build a contig-length buffer again for nearly every read; there, each
    // contig is built once and kept.
    let sorted = {
        use noodles::sam::header::record::value::map::header::tag::SORT_ORDER;
        header.header().and_then(|h| h.other_fields().get(&SORT_ORDER)).is_some_and(|v| v.as_slice() == b"coordinate")
    };
    for &(start, end) in data {
        let bytes = source.slice(start, end).ok_or_else(|| Error::InvalidData("container bytes missing".into()))?;
        let mut reader = noodles::cram::io::Reader::new(Cursor::new(bytes));
        if reader.read_container(&mut container)? == 0 {
            continue;
        }
        let compression_header = container.compression_header()?;
        let landmarks = container.header().landmarks().to_vec();
        for (slice, landmark) in container.slices().zip(landmarks) {
            if chosen.is_some_and(|c| !c.contains(&(start, landmark as u64))) {
                continue;
            }
            let slice = slice?;
            let (core, external) = slice.decode_blocks()?;
            let records = slice.records(repository.clone(), header, &compression_header, &core, &external)?;
            for record in &records {
                let id = record.reference_sequence_id(header).transpose()?;
                if sorted && id.is_some() && id != last_contig {
                    if last_contig.is_some() {
                        repository.clear();
                    }
                    last_contig = id;
                }
                let keep = match filter {
                    Filter::All => true,
                    Filter::Unplaced => id.is_none(),
                    Filter::Loci(want, intervals) => id == Some(*want) && overlaps(record, intervals)?,
                };
                if keep {
                    builder.push_record(record)?;
                    if builder.len() >= batch_size {
                        batches.push(builder.finish()?);
                    }
                }
            }
        }
    }
    if builder.len() > 0 || batches.is_empty() {
        batches.push(builder.finish()?);
    }
    Ok(batches)
}

/// Whether a placed record overlaps any of `intervals`; a record with no
/// span (unmapped, or a CIGAR consuming no reference) is a point at its
/// start.
fn overlaps(record: &noodles::cram::Record<'_>, intervals: &[(u64, u64)]) -> Result<bool> {
    let Some(pos) = record.alignment_start().transpose()? else { return Ok(false) };
    let s = pos.get() as u64 - 1;
    let span = if record.flags()?.is_unmapped() { 0 } else { record.cigar().alignment_span()? as u64 };
    Ok(any_overlap(intervals, s, s + span.max(1)))
}

/// Serves reference windows to noodles as whole-contig buffers, zero outside
/// the windows. A contig with no window is an error that names it.
struct WindowAdapter {
    reference: Reference,
    lengths: HashMap<String, u64>,
}

impl noodles::fasta::repository::Adapter for WindowAdapter {
    fn get(&mut self, name: &[u8]) -> Option<io::Result<noodles::fasta::Record>> {
        let name = String::from_utf8_lossy(name).into_owned();
        let Some(windows) = self.reference.windows.get(&name) else {
            return Some(Err(io::Error::new(io::ErrorKind::NotFound, format!("no reference bases for contig {name:?}: pass the reference FASTA"))));
        };
        let len = self.lengths.get(&name).copied().unwrap_or(0) as usize;
        let mut buf = vec![0u8; len];
        for (start, bases) in windows {
            let s = *start as usize;
            if s + bases.len() > len {
                return Some(Err(io::Error::new(io::ErrorKind::InvalidData, format!("reference window {name}:{s}+{} runs past the contig's length {len}", bases.len()))));
            }
            buf[s..s + bases.len()].copy_from_slice(bases);
        }
        let definition = noodles::fasta::record::Definition::new(name, None);
        Some(Ok(noodles::fasta::Record::new(definition, noodles::fasta::record::Sequence::from(buf))))
    }
}

/// Spans merged per contig, in contig order, then by start.
fn merge_spans(mut spans: Vec<(usize, u64, u64)>) -> Vec<(usize, u64, u64)> {
    spans.sort_unstable();
    let mut merged: Vec<(usize, u64, u64)> = Vec::new();
    for (id, s, e) in spans {
        match merged.last_mut() {
            Some(last) if last.0 == id && s <= last.2 => last.2 = last.2.max(e),
            _ => merged.push((id, s, e)),
        }
    }
    merged
}

/// The reference spans of every slice in the containers `data`, as
/// `(contig, start, end)`, 0-based half-open.
fn file_spans(inner: &Arc<BamInner>, source: &SparseBuffer, data: &[ByteRange]) -> Result<Vec<(usize, u64, u64)>> {
    let header = inner.header();
    // For slices that span several contigs: no bases at all. noodles asks
    // for each mapped record's contig there but checks no MD5, and reads
    // the bases only in `sequence()`, which this pass does not call.
    let empty = noodles::fasta::Repository::new(EmptyAdapter);
    let mut out = Vec::new();
    let mut container = noodles::cram::io::reader::Container::default();
    for &(start, end) in data {
        let bytes = source.slice(start, end).ok_or_else(|| Error::InvalidData("container bytes missing".into()))?;
        let mut reader = noodles::cram::io::Reader::new(Cursor::new(bytes));
        if reader.read_container(&mut container)? == 0 {
            continue;
        }
        // The container's data follows its header; its length is the
        // header's first field.
        let data_len = i32::from_le_bytes(bytes[..4].try_into().unwrap()) as usize;
        let body = &bytes[bytes.len() - data_len..];
        let landmarks = container.header().landmarks().to_vec();
        let compression_header = container.compression_header()?;
        for (slice, landmark) in container.slices().zip(landmarks) {
            let slice = slice?;
            let (id, s, span) = slice_context(&body[landmark..])?;
            match id {
                -1 => {}
                -2 => {
                    let (core, external) = slice.decode_blocks()?;
                    for record in slice.records(empty.clone(), header, &compression_header, &core, &external)? {
                        if record.flags()?.is_unmapped() {
                            continue;
                        }
                        let (Some(rid), Some(pos)) = (record.reference_sequence_id(header).transpose()?, record.alignment_start().transpose()?) else { continue };
                        let s = pos.get() as u64 - 1;
                        out.push((rid, s, s + (record.cigar().alignment_span()? as u64).max(1)));
                    }
                }
                id if id >= 0 => {
                    let s = (s.max(1) - 1) as u64;
                    out.push((id as usize, s, s + span.max(0) as u64));
                }
                other => return Err(Error::InvalidData(format!("slice names reference sequence {other}"))),
            }
        }
    }
    Ok(out)
}

/// The first fields of a slice header: reference sequence id (-1 for
/// unmapped reads, -2 for several contigs), 1-based alignment start, and
/// span. `bytes` start at the slice, whose first block is the header,
/// stored raw.
fn slice_context(bytes: &[u8]) -> Result<(i32, i32, i32)> {
    let bad = || Error::InvalidData("malformed slice header block".into());
    let mut i = 0;
    let method = *bytes.first().ok_or_else(bad)?;
    if method != 0 {
        return Err(Error::InvalidData("slice header block is compressed".into()));
    }
    i += 2; // compression method, content type
    itf8(bytes, &mut i)?; // content id
    itf8(bytes, &mut i)?; // compressed size
    itf8(bytes, &mut i)?; // uncompressed size
    let id = itf8(bytes, &mut i)?;
    let start = itf8(bytes, &mut i)?;
    let span = itf8(bytes, &mut i)?;
    Ok((id, start, span))
}

/// One ITF8 integer (CRAM §2.3): one to five bytes, the leading bits of
/// the first saying how many follow.
fn itf8(b: &[u8], i: &mut usize) -> Result<i32> {
    let byte = |k: usize| b.get(*i + k).copied().map(u32::from).ok_or_else(|| Error::InvalidData("ITF8 integer ends early".into()));
    let b0 = byte(0)?;
    let (value, n) = if b0 & 0x80 == 0 {
        (b0, 1)
    } else if b0 & 0x40 == 0 {
        (((b0 & 0x7f) << 8) | byte(1)?, 2)
    } else if b0 & 0x20 == 0 {
        (((b0 & 0x3f) << 16) | (byte(1)? << 8) | byte(2)?, 3)
    } else if b0 & 0x10 == 0 {
        (((b0 & 0x1f) << 24) | (byte(1)? << 16) | (byte(2)? << 8) | byte(3)?, 4)
    } else {
        (((b0 & 0x0f) << 28) | (byte(1)? << 20) | (byte(2)? << 12) | (byte(3)? << 4) | (byte(4)? & 0x0f), 5)
    };
    *i += n;
    Ok(value as i32)
}

/// Serves an empty sequence for every contig (see [`file_spans`]).
struct EmptyAdapter;

impl noodles::fasta::repository::Adapter for EmptyAdapter {
    fn get(&mut self, name: &[u8]) -> Option<io::Result<noodles::fasta::Record>> {
        let definition = noodles::fasta::record::Definition::new(name.to_vec(), None);
        Some(Ok(noodles::fasta::Record::new(definition, noodles::fasta::record::Sequence::default())))
    }
}

fn parse_index(bytes: &[u8]) -> Result<Vec<noodles::cram::crai::Record>> {
    Ok(noodles::cram::crai::io::Reader::new(bytes).read_index()?.into_iter().collect())
}

// ------------------------------------------------------------ opening

/// CRAM through the open protocol: the file definition and header
/// container from the file's start, and the `.crai` beside it, in one
/// round. The reference stays with the host (see `reference_windows`).
pub struct CramFormat;

static CRAM_COMPANIONS: &[CompanionSpec] = &[CompanionSpec { role: Role::Index, names: &[Name::Append(".crai"), Name::Replace { extension: ".cram", with: ".crai" }] }];

impl Format for CramFormat {
    fn capabilities(&self) -> crate::open::Capabilities {
        crate::open::Capabilities::ALIGNMENTS
    }

    fn name(&self) -> &'static str {
        "cram"
    }
    fn companions(&self) -> &'static [CompanionSpec] {
        CRAM_COMPANIONS
    }
    fn open(&self, size: Option<u64>) -> Result<Opening<Arc<dyn Opened>>> {
        Ok(Opening::new(Box::new(CramOpening { have: FIRST_READ, asked: false }), size))
    }
}

struct CramOpening {
    have: u64,
    asked: bool,
}

impl OpenState<Arc<dyn Opened>> for CramOpening {
    fn step(&mut self, fetched: &Fetched) -> Result<OpenStep<Arc<dyn Opened>>> {
        if !std::mem::replace(&mut self.asked, true) {
            return Ok(first_round(&[Role::Index]));
        }
        let (base, data_start) = match read_header(fetched, &mut self.have, |b, _| CramTable::parse_header(b))? {
            Header::Need(r) => return Ok(OpenStep::Need(vec![r])),
            Header::Parsed(p) => p,
        };
        let index = fetched.whole(&Object::Companion(Role::Index)).map(parse_index).transpose()?.map(Arc::new);
        let info = serde_json::json!({
            "format": "cram",
            "contigs": base.contigs(),
            "companions": { "index": companion_outcome(fetched, Role::Index) },
        });
        Ok(OpenStep::Done(Arc::new(CramOpened { base, index, data_start, size: fetched.end(&Object::Main), info })))
    }
}

/// An opened CRAM: its parsed header and `.crai`, shared by its tables.
pub struct CramOpened {
    base: BamInner,
    index: Option<Arc<Vec<noodles::cram::crai::Record>>>,
    data_start: u64,
    size: Option<u64>,
    info: serde_json::Value,
}

impl CramOpened {
    pub fn base(&self) -> &BamInner {
        &self.base
    }

    /// A table with the declaration in `opts`.
    pub fn cram_table(&self, opts: BamOptions) -> Result<CramTable> {
        CramTable::from_parsed(&self.base, self.index.clone(), self.data_start, opts)
    }
}

impl Opened for CramOpened {
    fn format(&self) -> &'static str {
        "cram"
    }
    fn size(&self) -> Option<u64> {
        self.size
    }
    fn info(&self) -> &serde_json::Value {
        &self.info
    }
    fn table(&self, options: &str) -> Result<Arc<dyn Table>> {
        Ok(Arc::new(self.cram_table(parse_options(options, "CRAM")?)?))
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}
