//! Indexed FASTA: records and slices, using
//! the `.fai` index to plan exact byte ranges. A slice is a zone-form row
//! whose `sequence` is a string of the same type as a record's, one character
//! per base, padded with `N` where the zone extends past its contig and, when asked, oriented: a `-` zone is read from the `-` track, which for a
//! sequence is the complement, so it comes out reverse complemented.
//!
//! A bgzipped FASTA (`bgzip`, with `samtools faidx`'s `.gzi` beside its
//! `.fai`) is sliced the same way: the `.fai` gives offsets in the
//! decompressed text, and the `.gzi` maps them to the BGZF blocks that hold
//! them, which are fetched and inflated.

use std::borrow::Cow;
use std::io::Read;
use std::sync::Arc;

use arrow_array::builder::{BooleanBuilder, LargeStringBuilder, StringDictionaryBuilder};
use arrow_array::types::Int32Type;
use arrow_array::{ArrayRef, Int64Array, RecordBatch, StringArray};
use arrow_schema::{DataType, Field, Schema, SchemaRef};

use crate::options::{Region, Table};
use crate::scan::{Scan, ScanOptions, Step};
use crate::source::{ByteRange, SparseBuffer};
use crate::{Error, Result};

#[derive(Debug, Clone, serde::Serialize)]
pub struct FaiRecord {
    pub name: String,
    pub length: u64,
    pub offset: u64,
    pub line_bases: u64,
    pub line_width: u64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Strand {
    Forward,
    Reverse,
}

impl Strand {
    /// `-` is the reverse strand; `+`, `.`, `?` and the empty string are
    /// the forward strand (as for a zone whose strand is null).
    pub fn parse(s: &str) -> Result<Self> {
        match s {
            "-" => Ok(Self::Reverse),
            "+" | "." | "?" | "" => Ok(Self::Forward),
            _ => Err(Error::InvalidInput(format!("strand must be +, -, . or ?, not {s:?}"))),
        }
    }
}

/// The complement of one byte: the four bases and the IUPAC
/// ambiguity codes swap, in either case; everything else, `U` included,
/// maps to itself.
pub fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T', b'T' => b'A', b'C' => b'G', b'G' => b'C',
        b'a' => b't', b't' => b'a', b'c' => b'g', b'g' => b'c',
        b'R' => b'Y', b'Y' => b'R', b'K' => b'M', b'M' => b'K',
        b'r' => b'y', b'y' => b'r', b'k' => b'm', b'm' => b'k',
        b'B' => b'V', b'V' => b'B', b'D' => b'H', b'H' => b'D',
        b'b' => b'v', b'v' => b'b', b'd' => b'h', b'h' => b'd',
        other => other,
    }
}

impl<'de> serde::Deserialize<'de> for Strand {
    fn deserialize<D: serde::Deserializer<'de>>(d: D) -> std::result::Result<Self, D::Error> {
        Strand::parse(&String::deserialize(d)?).map_err(serde::de::Error::custom)
    }
}

impl Default for Strand {
    fn default() -> Self {
        Self::Forward
    }
}

/// How a slice is taken: the strand. Past its contig, a
/// slice is padded with `N`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SliceOptions {
    #[serde(default)]
    pub strand: Strand,
}

/// How a FASTA's records are read: whether an all-null
/// `quality_scores` column is emitted, and the projection.
#[derive(Debug, Clone, Default, serde::Deserialize)]
#[serde(default)]
pub struct FastaOptions {
    #[serde(alias = "qualityScores")]
    pub quality_scores: bool,
}

/// A FASTA: its records sequentially, and, with a `.fai`, slices
/// by region. A cheap handle over the parsed index.
#[derive(Debug, Clone)]
pub struct FastaTable {
    inner: Arc<FastaInner>,
    /// The sequence schema, and its projection to the options' columns.
    full: SchemaRef,
    view: SchemaRef,
}

impl FastaTable {
    /// The `.fai` rows, in file order; none without an index.
    pub fn records(&self) -> &[FaiRecord] {
        self.inner.records()
    }

    pub fn open(fai_bytes: &[u8]) -> Result<Self> {
        Self::open_with(Some(fai_bytes), FastaOptions::default())
    }

    /// With or without the `.fai` (slices and contigs need it; records do not).
    pub fn open_with(fai_bytes: Option<&[u8]>, options: FastaOptions) -> Result<Self> {
        Self::open_with_gzi(fai_bytes, None, options)
    }

    /// As [`Self::open_with`], for a bgzipped FASTA with its `.gzi`.
    pub fn open_with_gzi(fai_bytes: Option<&[u8]>, gzi_bytes: Option<&[u8]>, options: FastaOptions) -> Result<Self> {
        let mut inner = match fai_bytes {
            Some(b) => FastaInner::from_fai_bytes(b)?,
            None => FastaInner::empty(),
        };
        if let Some(g) = gzi_bytes {
            inner.gzi = Some(parse_gzi(g)?);
        }
        Self::from_parsed(Arc::new(inner), options)
    }

    /// A table over a `.fai` and `.gzi` already parsed, shared with other
    /// tables of the file.
    pub fn from_parsed(inner: Arc<FastaInner>, options: FastaOptions) -> Result<Self> {
        let full = Arc::new(crate::seq::seq_schema(true, options.quality_scores.then_some(true)));
        let view = match &None::<Vec<String>> {
            Some(c) => crate::adapt::project_schema(&full, c)?.0,
            None => full.clone(),
        };
        Ok(Self { inner, full, view })
    }

    /// The parsed `.fai` and `.gzi`.
    pub fn inner(&self) -> &Arc<FastaInner> {
        &self.inner
    }

    /// Whether a `.fai` was given.
    pub fn has_index(&self) -> bool {
        !self.inner.records.is_empty()
    }

    /// The byte range holding the in-contig part of `[start, end)`.
    pub fn plan(&self, chrom: &str, start: i64, end: i64) -> Result<ByteRange> {
        self.inner.plan(chrom, start, end)
    }

    /// The slice from a source holding its bytes, as one batch of zero or
    /// one row.
    pub fn scan_source(&self, source: &SparseBuffer, chrom: &str, start: i64, end: i64, strand: Strand) -> Result<RecordBatch> {
        let mut scan = self.slice(&Region::locus(chrom, start, end), &SliceOptions { strand }, &ScanOptions::default())?;
        let batches = crate::scan::drive(scan.as_mut(), |(s, e)| Ok(source.slice_up_to(s, e).unwrap_or_default().to_vec()))?;
        Ok(arrow_select::concat::concat_batches(scan.schema(), &batches)?)
    }

    /// A slice of a region: one row on the strand asked,
    /// with columns `chrom`, `start`, `end` (the region as given),
    /// `reversed` and `sequence`, padded with `N` past the contig. It is a
    /// one-zone [`Self::slice_batch`].
    pub fn slice(&self, region: &Region, slice: &SliceOptions, opts: &ScanOptions) -> Result<Box<dyn Scan>> {
        let Region::Locus { chrom, start, end: asked } = region else {
            return Err(Error::InvalidInput("a slice needs a locus".into()));
        };
        if !self.has_index() {
            return Err(Error::InvalidInput("slices need the .fai index".into()));
        }
        // Before the contig, so that a file that cannot be sliced says so
        // whatever the region.
        if let Some(why) = self.inner.unsliceable {
            return Err(Error::InvalidInput(why.into()));
        }
        let contigs = Table::contigs(self);
        if !contigs.iter().any(|(name, _)| name == chrom) {
            return Err(Error::InvalidInput(format!("unknown contig {chrom:?}")));
        }
        // An open end runs to the end of the contig; a start past the end gives an empty zone there. An explicit end is
        // kept, so a reversed range is refused by `slice_batch`.
        let end = &if *asked == crate::options::OPEN_END {
            let Region::Locus { end, .. } = region.clone().resolved(&contigs) else { unreachable!() };
            end.max(*start)
        } else {
            *asked
        };
        let strand = if slice.strand == Strand::Reverse { "-" } else { "+" };
        let zone = RecordBatch::try_from_iter([
            ("chrom", Arc::new(StringArray::from(vec![chrom.as_str()])) as ArrayRef),
            ("start", Arc::new(Int64Array::from(vec![*start])) as ArrayRef),
            ("end", Arc::new(Int64Array::from(vec![*end])) as ArrayRef),
            ("strand", Arc::new(StringArray::from(vec![strand])) as ArrayRef),
        ])?;
        let opts_batch = BatchSliceOptions { orient: Some("strand".into()) };
        let scan = self.slice_batch(&zone, &opts_batch, opts)?;
        let columns: Vec<String> = ["chrom", "start", "end", "reversed", "sequence"].map(String::from).into();
        let full = scan.schema().clone();
        crate::adapt::maybe_project(scan, &full, &Some(columns))
    }

    /// Slices of a zone table: one zone-form row per zone, in
    /// zone order: the zone's `chrom`, `start` and `end`, `reversed` when
    /// orientation was asked for, and `sequence`, padded
    /// with `N` past the contig. `batch_size` zones are fetched per step.
    pub fn slice_batch(&self, zones: &RecordBatch, opts: &BatchSliceOptions, scan_opts: &ScanOptions) -> Result<Box<dyn Scan>> {
        use oxbow_kernels::columns::{ints, require_canonical, strings};
        if !self.has_index() {
            return Err(Error::InvalidInput("slices need the .fai index".into()));
        }
        if let Some(why) = self.inner.unsliceable {
            return Err(Error::InvalidInput(why.into()));
        }
        require_canonical(zones, "zone table").map_err(crate::kernel_error)?;
        // The zones are checked as a one-base grid's zones are, and their
        // contigs against the index, so both slicers refuse a bad zone with
        // the same message.
        {
            use oxbow_kernels::raster::{Grid, GridParams, GridSpec};
            let fai: Vec<(String, Option<u64>)> = self.inner.records.iter().map(|r| (r.name.clone(), Some(r.length))).collect();
            let params = GridParams { grid: GridSpec::BinSize(1), contigs: None, orient: opts.orient.clone() };
            Grid::new(Some(zones), &params).and_then(|g| g.check_contigs(&fai)).map_err(crate::kernel_error)?;
        }
        let column = |name: &str| zones.column_by_name(name).ok_or_else(|| Error::InvalidInput(format!("the zone table has no `{name}` column")));
        let chroms = strings(column("chrom")?, "chrom").map_err(crate::kernel_error)?;
        let starts = ints(column("start")?, "start").map_err(crate::kernel_error)?;
        let ends = ints(column("end")?, "end").map_err(crate::kernel_error)?;
        let n = zones.num_rows();
        let reverse: Vec<bool> = match &opts.orient {
            Some(name) => strings(column(name)?, name).map_err(crate::kernel_error)?.into_iter().map(|s| s.as_deref() == Some("-")).collect(),
            None => vec![false; n],
        };
        let by_name: std::collections::HashMap<&str, usize> = self.inner.records.iter().enumerate().map(|(i, r)| (r.name.as_str(), i)).collect();
        let mut resolved = Vec::with_capacity(n);
        for i in 0..n {
            let chrom = chroms[i].as_deref().ok_or_else(|| Error::InvalidInput(format!("zone {i}: chrom is null")))?;
            let start = starts[i].ok_or_else(|| Error::InvalidInput(format!("zone {i}: start is null")))?;
            let end = ends[i].ok_or_else(|| Error::InvalidInput(format!("zone {i}: end is null")))?;
            if end < start {
                return Err(Error::InvalidInput(format!("zone {i}: end {end} is before start {start}")));
            }
            let record = *by_name.get(chrom).ok_or_else(|| Error::InvalidInput(format!("zone {i}: unknown contig {chrom:?}")))?;
            let r = &self.inner.records[record];
            let (s, e) = FastaInner::inside(r, start, end);
            resolved.push(Resolved { record, start, end, reverse: reverse[i], bytes: self.inner.bytes_for(r, s, e) });
        }
        let dict = DataType::Dictionary(Box::new(DataType::Int32), Box::new(DataType::Utf8));
        let mut fields = vec![
            Field::new("chrom", dict, false),
            Field::new("start", DataType::Int64, false),
            Field::new("end", DataType::Int64, false),
        ];
        if opts.orient.is_some() {
            fields.push(Field::new("reversed", DataType::Boolean, false));
        }
        fields.push(Field::new("sequence", DataType::LargeUtf8, false));
        Ok(Box::new(BatchSliceScan {
            inner: self.inner.clone(),
            oriented: opts.orient.is_some(),
            resolved,
            schema: Arc::new(Schema::new(fields)),
            group: scan_opts.batch_size.max(1),
            opts: scan_opts.clone(),
            next: 0,
            asked: None,
            buffer: crate::scan::Buffer::default(),
            batches: Vec::new(),
        }))
    }
}

/// How slices of a zone table are taken: the zone
/// table's strand column, when the caller asks for orientation.
#[derive(Debug, Clone, Default, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BatchSliceOptions {
    #[serde(default)]
    pub orient: Option<String>,
}

/// A zone resolved against the `.fai`: its contig, window (the zone
/// as given), whether it is read reversed, and the bytes of its in-contig
/// part.
#[derive(Debug, Clone, Copy)]
struct Resolved {
    record: usize,
    start: i64,
    end: i64,
    reverse: bool,
    bytes: ByteRange,
}

/// Slices in progress: one group of zones per step.
struct BatchSliceScan {
    inner: Arc<FastaInner>,
    oriented: bool,
    resolved: Vec<Resolved>,
    schema: SchemaRef,
    group: usize,
    opts: ScanOptions,
    next: usize,
    asked: Option<(usize, usize)>,
    buffer: crate::scan::Buffer,
    batches: Vec<RecordBatch>,
}

impl BatchSliceScan {
    fn produce(&mut self, from: usize, to: usize) -> Result<RecordBatch> {
        let source = self.buffer.source();
        let kept = &self.resolved[from..to];
        let names = StringArray::from(self.inner.records.iter().map(|r| r.name.as_str()).collect::<Vec<_>>());
        let mut chrom = StringDictionaryBuilder::<Int32Type>::new_with_dictionary(kept.len(), &names).map_err(Error::Arrow)?;
        let mut sequence = LargeStringBuilder::new();
        let mut reversed = BooleanBuilder::new();
        for q in kept {
            chrom.append_value(&self.inner.records[q.record].name);
            sequence.append_value(self.inner.slice_string(source, &self.inner.records[q.record], q.start, q.end, q.reverse)?);
            reversed.append_value(q.reverse);
        }
        let mut columns: Vec<ArrayRef> = vec![
            Arc::new(chrom.finish()),
            Arc::new(Int64Array::from(kept.iter().map(|q| q.start).collect::<Vec<_>>())),
            Arc::new(Int64Array::from(kept.iter().map(|q| q.end).collect::<Vec<_>>())),
        ];
        if self.oriented {
            columns.push(Arc::new(reversed.finish()));
        }
        columns.push(Arc::new(sequence.finish()));
        Ok(RecordBatch::try_new(self.schema.clone(), columns)?)
    }
}

impl Scan for BatchSliceScan {
    fn schema(&self) -> &SchemaRef {
        &self.schema
    }

    fn step(&mut self) -> Result<Step> {
        if let Some((from, to)) = self.asked.take() {
            self.buffer.answered()?;
            let batch = self.produce(from, to)?;
            self.batches.push(batch);
            self.next = to;
            self.buffer = crate::scan::Buffer::default();
        }
        loop {
            if self.next >= self.resolved.len() {
                return Ok(Step::Done);
            }
            let from = self.next;
            let to = (from + self.group).min(self.resolved.len());
            let ranges: Vec<ByteRange> = self.resolved[from..to].iter().filter(|q| q.bytes.0 < q.bytes.1).map(|q| q.bytes).collect();
            if ranges.is_empty() {
                // Nothing to fetch: every query empty, or all padding.
                let batch = self.produce(from, to)?;
                self.batches.push(batch);
                self.next = to;
                continue;
            }
            self.asked = Some((from, to));
            return Ok(self.buffer.ask(crate::scan::shape_ranges(ranges, &self.opts)));
        }
    }

    fn add(&mut self, offset: u64, bytes: Vec<u8>) {
        self.buffer.add(offset, bytes);
    }

    fn take(&mut self) -> Vec<RecordBatch> {
        std::mem::take(&mut self.batches)
    }
}

impl Table for FastaTable {
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    /// The records' schema; a slice has its own.
    fn schema(&self) -> &SchemaRef {
        &self.view
    }

    fn contigs(&self) -> Vec<(String, Option<u64>)> {
        self.inner.contigs().into_iter().map(|(n, l)| (n, Some(l))).collect()
    }

    /// Every record, plain or gzip; a region of a FASTA is a slice,
    /// which `slice` takes with its policy.
    fn scan(&self, region: &Region, opts: &ScanOptions) -> Result<Box<dyn Scan>> {
        match region {
            Region::All => {
                let reader = crate::seq::FastaRecordsReader::new(self.full.clone());
                let scan: Box<dyn Scan> = Box::new(crate::scan::SequentialScan::new(Box::new(reader), crate::scan::Compression::Auto, 0, 0, opts));
                crate::adapt::maybe_project(scan, &self.full, &opts.columns)
            }
            Region::Locus { .. } => Err(Error::InvalidInput("a FASTA region is a slice: use slice() with an out-of-bounds policy".into())),
            Region::Unplaced => Err(Error::InvalidInput("a FASTA has no unplaced records".into())),
        }
    }

    /// Runs of whole records of similar size, cut where the `.fai` says a
    /// record's text ends. `None` without a `.fai`, and with `within`,
    /// since the records have no loci to narrow.
    fn partitions(&self, n: usize, within: Option<&crate::locus::LocusSet>) -> Result<Option<Vec<crate::partition::Partition>>> {
        if within.is_some() || !self.has_index() || self.inner.unsliceable.is_some() {
            return Ok(None);
        }
        Ok(Some(self.inner.record_runs(n)))
    }

    fn scan_part(&self, part: &crate::partition::Part, opts: &ScanOptions) -> Result<Box<dyn Scan>> {
        let crate::partition::Part::Records { start, end } = *part else {
            return crate::partition::scan_part(self, part, opts);
        };
        let reader = crate::seq::FastaRecordsReader::new(self.full.clone());
        let scan = match &self.inner.gzi {
            None => crate::scan::SequentialScan::new(Box::new(reader), crate::scan::Compression::None, start, 0, opts).with_bounds(end, end.saturating_sub(start)),
            Some(blocks) => {
                let first = blocks[blocks.partition_point(|&(_, u)| u <= start) - 1];
                let to = if end == u64::MAX { u64::MAX } else { FastaInner::blocks_for(blocks, start, end).1 };
                let skip = (start - first.1) as usize;
                crate::scan::SequentialScan::new(Box::new(reader), crate::scan::Compression::Gzip, first.0, skip, opts).with_bounds(to, end.saturating_sub(start))
            }
        };
        crate::adapt::maybe_project(Box::new(scan), &self.full, &opts.columns)
    }
}

/// A `.fai` index, and the `.gzi` of a bgzipped FASTA.
#[derive(Debug)]
pub struct FastaInner {
    records: Vec<FaiRecord>,
    /// `(compressed, decompressed)` offsets of the BGZF blocks, from the
    /// `.gzi`, starting with the first block at `(0, 0)`.
    gzi: Option<Vec<(u64, u64)>>,
    /// Why slices are refused although a `.fai` is held: the file is
    /// compressed and its offsets cannot be found. Set by the opening.
    unsliceable: Option<&'static str>,
}

/// A `.gzi`: a little-endian count, then `(compressed, decompressed)` offset
/// pairs for every block after the first.
fn parse_gzi(bytes: &[u8]) -> Result<Vec<(u64, u64)>> {
    let u64_at = |i: usize| -> Result<u64> {
        bytes.get(i..i + 8).map(|b| u64::from_le_bytes(b.try_into().unwrap())).ok_or_else(|| Error::InvalidData("gzi ends early".into()))
    };
    let n = u64_at(0)? as usize;
    let mut out = Vec::with_capacity(n + 1);
    out.push((0, 0));
    for k in 0..n {
        out.push((u64_at(8 + 16 * k)?, u64_at(16 + 16 * k)?));
    }
    if out.windows(2).any(|w| w[1].1 < w[0].1) {
        return Err(Error::InvalidData("gzi offsets are not in order".into()));
    }
    Ok(out)
}

/// The largest BGZF block, compressed: the end of the last block when no
/// later block bounds it.
const MAX_BGZF_BLOCK: u64 = 64 * 1024;

impl FastaInner {
    /// No `.fai`: no contigs, no slices.
    pub fn empty() -> Self {
        Self { records: Vec::new(), gzi: None, unsliceable: None }
    }

    pub fn from_fai_bytes(bytes: &[u8]) -> Result<Self> {
        let text = std::str::from_utf8(bytes).map_err(|_| Error::InvalidData("fai is not UTF-8".into()))?;
        let mut records = Vec::new();
        for line in text.lines() {
            if line.trim().is_empty() {
                continue;
            }
            let f: Vec<&str> = line.split('\t').collect();
            if f.len() < 5 {
                return Err(Error::InvalidData(format!("fai line has {} columns, not 5", f.len())));
            }
            let n = |i: usize| f[i].parse::<u64>().map_err(|_| Error::InvalidData(format!("fai column {} is not a number", i + 1)));
            records.push(FaiRecord { name: f[0].to_string(), length: n(1)?, offset: n(2)?, line_bases: n(3)?, line_width: n(4)? });
        }
        Ok(Self { records, gzi: None, unsliceable: None })
    }

    pub fn contigs(&self) -> Vec<(String, u64)> {
        self.records.iter().map(|r| (r.name.clone(), r.length)).collect()
    }

    /// The `.fai` rows, in file order.
    pub fn records(&self) -> &[FaiRecord] {
        &self.records
    }

    fn record(&self, chrom: &str) -> Result<&FaiRecord> {
        self.records.iter().find(|r| r.name == chrom).ok_or_else(|| Error::InvalidInput(format!("unknown sequence {chrom:?}")))
    }

    /// Where the text of `r` ends: past its last base and that line's
    /// terminator. The next record's header starts here.
    fn text_end(r: &FaiRecord) -> u64 {
        if r.line_bases == 0 {
            return r.offset;
        }
        let rem = r.length % r.line_bases;
        Self::byte_of(r, r.length) + if rem > 0 { r.line_width - r.line_bases } else { 0 }
    }

    /// At most `n` runs of whole records of similar size, each a
    /// [`Part::Records`](crate::partition::Part::Records) of the
    /// decompressed text. The size of a run is its compressed bytes: the
    /// text itself, or the BGZF blocks that hold it. The last run goes to
    /// the end of the file.
    fn record_runs(&self, n: usize) -> Vec<crate::partition::Partition> {
        use crate::partition::{Part, Partition};
        // Record i's text is [bounds[i], bounds[i + 1]).
        let mut bounds = vec![0];
        bounds.extend(self.records.iter().map(Self::text_end));
        let size = |s: u64, e: u64| match &self.gzi {
            Some(blocks) if s < e => {
                let (from, to) = Self::blocks_for(blocks, s, e);
                to - from
            }
            _ => e - s,
        };
        let last = *bounds.last().unwrap();
        let target = size(0, last).div_ceil(n.max(1) as u64).max(1);
        let mut out = Vec::new();
        let mut start = 0;
        for i in 1..self.records.len() {
            let cut = bounds[i];
            if size(start, cut) >= target && out.len() + 1 < n {
                out.push(Partition { parts: vec![Part::Records { start, end: cut }], bytes: size(start, cut) });
                start = cut;
            }
        }
        out.push(Partition { parts: vec![Part::Records { start, end: u64::MAX }], bytes: size(start, last) });
        out
    }

    fn byte_of(r: &FaiRecord, base: u64) -> u64 {
        r.offset + (base / r.line_bases) * r.line_width + base % r.line_bases
    }

    /// The part of `[start, end)` inside the contig.
    fn inside(r: &FaiRecord, start: i64, end: i64) -> (u64, u64) {
        let s = start.clamp(0, r.length as i64) as u64;
        let e = (end.clamp(0, r.length as i64) as u64).max(s);
        (s, e)
    }

    /// The slice: the in-contig part with line
    /// endings removed, padded with `N` in reference coordinates (the
    /// zone's bases before the contig, then the bytes, then its bases past
    /// it), then, when read reversed, reverse complemented as a whole,
    /// character by character, so that the padding past the end comes
    /// first.
    fn slice_string(&self, source: &SparseBuffer, r: &FaiRecord, start: i64, end: i64, reverse: bool) -> Result<String> {
        let (s, e) = Self::inside(r, start, end);
        let (bs, be) = (Self::byte_of(r, s), Self::byte_of(r, e));
        let bytes: Cow<'_, [u8]> = if bs < be { self.read(source, bs, be)? } else { Cow::Borrowed(&[]) };
        let (s, e) = (s as i64, e as i64);
        let mut slice: Vec<u8> = Vec::with_capacity((end - start).max(0) as usize);
        slice.resize((s.min(end) - start).max(0) as usize, b'N');
        slice.extend(bytes.iter().copied().filter(|&b| b != b'\n' && b != b'\r'));
        let right = (end - e.max(start)).max(0) as usize;
        slice.resize(slice.len() + right, b'N');
        let text = String::from_utf8(slice).map_err(|_| Error::InvalidData(format!("the sequence of {} is not UTF-8", r.name)))?;
        if !reverse {
            return Ok(text);
        }
        Ok(if text.is_ascii() {
            text.bytes().rev().map(|b| complement(b) as char).collect()
        } else {
            text.chars().rev().map(|c| if c.is_ascii() { complement(c as u8) as char } else { c }).collect()
        })
    }

    /// The byte range holding the in-contig part of `[start, end)`: what a
    /// scan needs. Empty when nothing is inside. For a
    /// bgzipped FASTA, the compressed range of the blocks that hold it.
    pub fn plan(&self, chrom: &str, start: i64, end: i64) -> Result<ByteRange> {
        if end < start {
            return Err(Error::InvalidInput(format!("query end {end} is before start {start}")));
        }
        let r = self.record(chrom)?;
        let (s, e) = Self::inside(r, start, end);
        Ok(self.bytes_for(r, s, e))
    }

    /// The byte range to fetch for bases `[s, e)` of `r`, both inside the
    /// contig: the decompressed range, or for a bgzipped FASTA the
    /// compressed range of the blocks that hold it.
    fn bytes_for(&self, r: &FaiRecord, s: u64, e: u64) -> ByteRange {
        let (bs, be) = (Self::byte_of(r, s), Self::byte_of(r, e));
        match &self.gzi {
            Some(blocks) if bs < be => Self::blocks_for(blocks, bs, be),
            _ => (bs, be),
        }
    }

    /// The compressed range of the BGZF blocks holding decompressed bytes
    /// `[start, end)`: from the block holding `start` to the first block
    /// that starts at or after `end`.
    fn blocks_for(blocks: &[(u64, u64)], start: u64, end: u64) -> ByteRange {
        let first = blocks.partition_point(|&(_, u)| u <= start) - 1;
        let from = blocks[first].0;
        let to = match blocks.iter().find(|&&(_, u)| u >= end) {
            Some(&(c, _)) => c,
            None => blocks.last().unwrap().0 + MAX_BGZF_BLOCK,
        };
        (from, to)
    }

    /// Decompressed bytes `[start, end)`: from the source as they are, or
    /// inflated from the BGZF blocks that hold them.
    fn read<'s>(&self, source: &'s SparseBuffer, start: u64, end: u64) -> Result<Cow<'s, [u8]>> {
        let missing = || Error::Io(std::io::Error::new(std::io::ErrorKind::UnexpectedEof, "sequence bytes were not fetched"));
        let Some(blocks) = &self.gzi else { return source.slice(start, end).map(Cow::Borrowed).ok_or_else(missing) };
        let (from, to) = Self::blocks_for(blocks, start, end);
        let first = blocks[blocks.partition_point(|&(_, u)| u <= start) - 1];
        // The blocks can arrive as several adjacent fetched ranges, so read
        // across them rather than from one contiguous slice.
        let mut reader = source.reader();
        std::io::Seek::seek(&mut reader, std::io::SeekFrom::Start(from))?;
        let mut out = vec![0u8; (end - first.1) as usize];
        noodles::bgzf::io::Reader::new(reader.take(to - from)).read_exact(&mut out)?;
        out.drain(..(start - first.1) as usize);
        Ok(Cow::Owned(out))
    }
}

// ------------------------------------------------------------ opening

/// FASTA through the open protocol: the file's first bytes, for the
/// encoding, and the `.fai`, in one round; then the `.gzi`, only when the
/// file is BGZF and has a `.fai`. A compressed file whose offsets cannot
/// be found (BGZF without a `.gzi`, or plain gzip) is still read whole;
/// slicing it is an error that says why.
pub struct FastaFormat;

static FASTA_COMPANIONS: &[crate::open::CompanionSpec] = &[
    crate::open::CompanionSpec { role: crate::open::Role::Fai, names: &[crate::open::Name::Append(".fai")] },
    crate::open::CompanionSpec { role: crate::open::Role::Gzi, names: &[crate::open::Name::Append(".gzi")] },
];

impl crate::open::Format for FastaFormat {
    fn capabilities(&self) -> crate::open::Capabilities {
        crate::open::Capabilities::RECORDS
    }

    fn name(&self) -> &'static str {
        "fasta"
    }
    fn companions(&self) -> &'static [crate::open::CompanionSpec] {
        FASTA_COMPANIONS
    }
    fn open(&self, size: Option<u64>) -> Result<crate::open::Opening<Arc<dyn crate::open::Opened>>> {
        Ok(crate::open::Opening::new(Box::new(FastaOpening { round: 0 }), size))
    }
}

struct FastaOpening {
    round: usize,
}

impl crate::open::OpenState<Arc<dyn crate::open::Opened>> for FastaOpening {
    fn step(&mut self, fetched: &crate::open::Fetched) -> Result<crate::open::Step<Arc<dyn crate::open::Opened>>> {
        use crate::open::{Object, Request, Role, Step, companion_outcome};
        use crate::text::{Encoding, encoding};
        self.round += 1;
        let (fai, gzi) = (Object::Companion(Role::Fai), Object::Companion(Role::Gzi));
        if self.round == 1 {
            return Ok(Step::Need(vec![Request::span(Object::Main, 0, 64), Request::whole(fai)]));
        }
        if let Some(why) = fetched.absence(&Object::Main) {
            return Err(Error::InvalidInput(format!("the file to open is {}", why.as_str())));
        }
        let (head, complete) = fetched.prefix(&Object::Main);
        let enc = encoding(head, complete)?;
        let fai_bytes = fetched.whole(&fai);
        if self.round == 2 && enc == Encoding::Bgzf && fai_bytes.is_some() {
            return Ok(Step::Need(vec![Request::whole(gzi)]));
        }
        let mut inner = match fai_bytes {
            Some(b) => FastaInner::from_fai_bytes(b)?,
            None => FastaInner::empty(),
        };
        if enc == Encoding::Bgzf {
            inner.gzi = fetched.whole(&gzi).map(parse_gzi).transpose()?;
        }
        if fai_bytes.is_some() {
            inner.unsliceable = match (enc, &inner.gzi) {
                (Encoding::Bgzf, None) => Some("this FASTA is bgzipped: slicing it needs its .gzi (samtools faidx writes one); pass it as gzi"),
                (Encoding::Gzip, _) => Some("this FASTA is gzip, not BGZF, so it can only be read whole: recompress it with bgzip and index it with samtools faidx"),
                _ => None,
            };
        }
        let info = serde_json::json!({
            "format": "fasta",
            "contigs": inner.contigs(),
            "encoding": match enc { Encoding::Plain => "plain", Encoding::Gzip => "gzip", Encoding::Bgzf => "bgzf" },
            "companions": { "fai": companion_outcome(fetched, Role::Fai), "gzi": companion_outcome(fetched, Role::Gzi) },
        });
        Ok(Step::Done(Arc::new(FastaOpened { inner: Arc::new(inner), size: fetched.end(&Object::Main), info })))
    }
}

/// An opened FASTA: its `.fai` and `.gzi`, parsed once and shared by its
/// tables.
pub struct FastaOpened {
    inner: Arc<FastaInner>,
    size: Option<u64>,
    info: serde_json::Value,
}

impl FastaOpened {
    pub fn inner(&self) -> &Arc<FastaInner> {
        &self.inner
    }

    /// A table with `options`.
    pub fn fasta_table(&self, options: FastaOptions) -> Result<FastaTable> {
        FastaTable::from_parsed(self.inner.clone(), options)
    }
}

impl crate::open::Opened for FastaOpened {
    fn format(&self) -> &'static str {
        "fasta"
    }
    fn size(&self) -> Option<u64> {
        self.size
    }
    fn info(&self) -> &serde_json::Value {
        &self.info
    }
    fn table(&self, options: &str) -> Result<Arc<dyn Table>> {
        Ok(Arc::new(self.fasta_table(crate::open::parse_options(options, "FASTA")?)?))
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}
