//! The plan-and-step protocol. A [`Scan`] is the state of one region query:
//! it says which byte ranges it needs next, is given the bytes, and yields
//! batches, until it says it is done. Tables are shared and immutable; every
//! query has its own scan, so queries never see each other's batches.
//!
//! The host loop is the same for every format:
//!
//! ```text
//! loop {
//!     match scan.step()? {
//!         Step::Need(ranges) => for (offset, bytes) in fetch(ranges) { scan.add(offset, bytes) },
//!         Step::Done => break,
//!     }
//! }
//! let batches = scan.take();
//! ```
//!
//! Ranges handed to the host are aligned to `block_size` and merged across
//! gaps under `merge_gap`, so a host that fetches exactly what it is told
//! gets the same request pattern as any other.
//!
//! A host answers each range in full, except at the end of the file, where
//! it gives the bytes up to the end. Without [`ScanOptions::file_size`] that
//! short answer is how a scan learns where the file ends. A scan that still
//! needs bytes at or past the end shown by a short answer fails rather than
//! asking for them again: a host that answers short before the end of the
//! file gets an error, never a loop.

use std::collections::BTreeMap;
use std::sync::Arc;

use arrow_array::RecordBatch;
use arrow_schema::SchemaRef;

use crate::source::{ByteRange, SparseBuffer, coalesce};
use crate::{Error, Result};

/// What a scan builds, how it asks for bytes, and how it sizes its
/// batches. Deserializes from `{"columns", "batch_size", "group",
/// "block_size", "merge_gap", ...}` (camelCase too), each defaulted when
/// absent.
#[derive(Debug, Clone, PartialEq, Eq, serde::Deserialize)]
#[serde(default)]
pub struct ScanOptions {
    /// The top-level columns to build, in this order, from those the table
    /// declares; `None` for every declared column. Selecting a column that
    /// is not declared is an error.
    pub columns: Option<Vec<String>>,
    /// Rows per batch.
    #[serde(alias = "batchSize")]
    pub batch_size: usize,
    /// Index chunks fetched and scanned per step, for chunk-indexed formats.
    pub group: usize,
    /// Requested ranges are aligned to multiples of this many bytes.
    #[serde(alias = "blockSize")]
    pub block_size: u64,
    /// Requested ranges closer than this are merged into one.
    #[serde(alias = "mergeGap")]
    pub merge_gap: u64,
    /// Bytes per step of a sequential scan.
    pub window: u64,
    /// The file's length, when the source knows it. Without it a short
    /// answer marks the end, which a source that refuses a range past the
    /// end (HTTP) cannot give.
    #[serde(alias = "fileSize")]
    pub file_size: Option<u64>,
    /// The physical type of position columns: `Int64` (the default) or
    /// `Int32`, which halves their bytes over IPC. A
    /// position that does not fit `Int32` is an error, never wrapped.
    pub positions: PositionType,
    /// The most rows to produce, for an engine that pushes a limit down
    /// (Polars' `n_rows`, DataFusion's `limit`). A scan made through
    /// [`crate::adapt::scan_table`] stops once it has produced them.
    pub limit: Option<usize>,
}

/// The physical type of a scan's position columns.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, serde::Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum PositionType {
    #[default]
    Int64,
    Int32,
}

impl ScanOptions {
    /// The columns a scan builds: its own selection, or else the table's
    /// default (`table_columns`: GFF leaves out an undeclared catch-all).
    pub fn selection<'a>(&'a self, table_columns: &'a Option<Vec<String>>) -> &'a Option<Vec<String>> {
        if self.columns.is_some() { &self.columns } else { table_columns }
    }

    /// The options to build a scan with, given its `limit`. Without a limit
    /// they are unchanged. With one, a batch holds no more than the limit,
    /// and a limit smaller than a batch also makes each step small: one
    /// index chunk at a time, and a sequential window of about 1 KiB per
    /// row still wanted (at least 64 KiB, at most the window asked for).
    /// A scan decodes everything it fetches in a step, so without this a
    /// `head(5)` would fetch and decode a whole default step.
    pub fn limited(&self) -> ScanOptions {
        let mut opts = self.clone();
        if let Some(limit) = self.limit {
            if limit < opts.batch_size {
                opts.group = 1;
                opts.window = opts.window.min(((limit as u64) << 10).max(64 << 10));
            }
            opts.batch_size = opts.batch_size.min(limit.max(1));
        }
        opts
    }
}

impl Default for ScanOptions {
    fn default() -> Self {
        Self { columns: None, batch_size: 4096, group: 6, block_size: 16 * 1024, merge_gap: 128 * 1024, window: 4 << 20, file_size: None, positions: PositionType::Int64, limit: None }
    }
}

/// What a scan wants next.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Step {
    /// Fetch these ranges, `add` them, and call `step` again.
    Need(Vec<ByteRange>),
    /// Every batch has been produced.
    Done,
}

/// One region query in progress. `Send`, so a host can run it off the
/// thread that made it.
pub trait Scan: Send {
    fn schema(&self) -> &SchemaRef;
    fn step(&mut self) -> Result<Step>;
    /// Give the scan bytes `[offset, offset + bytes.len())` of the file.
    fn add(&mut self, offset: u64, bytes: Vec<u8>);
    /// The batches produced so far, leaving none behind.
    fn take(&mut self) -> Vec<RecordBatch>;
}

/// Align ranges to blocks and merge those closer than `merge_gap`. When the
/// file's size is known, the ranges are cut at the end of the file. A range
/// that the alignment carried past the end would otherwise leave bytes that
/// can never be fetched, and a later step would ask for them again.
pub fn shape_ranges(ranges: Vec<ByteRange>, opts: &ScanOptions) -> Vec<ByteRange> {
    let mut out: Vec<ByteRange> = Vec::new();
    for mut r in coalesce(ranges, opts.block_size) {
        if let Some(size) = opts.file_size {
            r.1 = r.1.min(size);
            if r.0 >= r.1 {
                continue;
            }
        }
        match out.last_mut() {
            Some(last) if r.0 <= last.1 + opts.merge_gap => last.1 = last.1.max(r.1),
            _ => out.push(r),
        }
    }
    out
}

/// Run a scan to completion with a function that supplies the bytes of a
/// range: a local file, a memory map, a test buffer.
pub fn drive<S: Scan + ?Sized>(scan: &mut S, mut fetch: impl FnMut(ByteRange) -> Result<Vec<u8>>) -> Result<Vec<RecordBatch>> {
    loop {
        match scan.step()? {
            Step::Need(ranges) => {
                for r in ranges {
                    scan.add(r.0, fetch(r)?);
                }
            }
            Step::Done => return Ok(scan.take()),
        }
    }
}

/// The bytes a scan has been given, merged lazily.
#[derive(Default)]
pub struct Buffer {
    buf: SparseBuffer,
    dirty: bool,
    /// Set by `add`, cleared by `step`: whether anything arrived since the
    /// last request, so a host that never delivers is an error, not a loop.
    added: bool,
    /// The last request made, to check that it was answered.
    asked: Vec<ByteRange>,
    /// The end of the file, once a short answer has shown it.
    end: Option<u64>,
}

impl Buffer {
    pub fn add(&mut self, offset: u64, bytes: Vec<u8>) {
        if bytes.is_empty() {
            return;
        }
        self.buf.insert(offset, bytes);
        self.dirty = true;
        self.added = true;
    }

    pub fn source(&mut self) -> &SparseBuffer {
        if self.dirty {
            self.buf.merge_adjacent();
            self.dirty = false;
        }
        &self.buf
    }

    /// Record a request, returning it for the host.
    pub fn ask(&mut self, ranges: Vec<ByteRange>) -> Step {
        self.asked = ranges.clone();
        self.added = false;
        Step::Need(ranges)
    }

    /// As [`Self::ask`], without the bytes already held; `None` when every
    /// byte is held, and the caller goes on without asking the host.
    /// Bytes at or past the end of the file, once known, are not asked for.
    pub fn ask_missing(&mut self, ranges: Vec<ByteRange>) -> Option<Step> {
        self.source();
        let end = self.end.unwrap_or(u64::MAX);
        let missing: Vec<ByteRange> = ranges.iter().flat_map(|&r| self.buf.missing(r)).filter_map(|(s, e)| (s < end).then_some((s, e.min(end)))).collect();
        if missing.is_empty() {
            self.asked.clear();
            self.added = true;
            return None;
        }
        Some(self.ask(missing))
    }

    /// Ask for the ranges a walk needs, shaped by `opts`. A walk asks again
    /// for a range until it holds all of it, so once the end of the file is
    /// known, from [`ScanOptions::file_size`] or a short answer, each range
    /// is cut at that end, and a
    /// range whose missing bytes all lie at or past the end is an error
    /// rather than a request that would be asked again without end. A range
    /// that merely runs past the end (a guess at a node's largest length)
    /// is cut and asked for.
    pub fn ask_needed(&mut self, needed: Vec<ByteRange>, opts: &ScanOptions) -> Result<Step> {
        // With `file_size`, requests are cut before the host sees them, so
        // no answer is ever short: the size itself has to be checked.
        let Some(end) = self.end.into_iter().chain(opts.file_size).min() else { return Ok(self.ask(shape_ranges(needed, opts))) };
        self.source();
        let mut ranges = Vec::with_capacity(needed.len());
        for (s, e) in needed {
            if let Some(&(m, _)) = self.buf.missing((s, e)).first()
                && m >= end
            {
                return Err(Error::InvalidData(format!("the file ends at byte {end}, but the scan needs the bytes [{s}, {e})")));
            }
            if s < end {
                ranges.push((s, e.min(end)));
            }
        }
        Ok(self.ask(shape_ranges(ranges, opts)))
    }

    /// Drop the bytes that lie wholly before `offset`.
    pub fn release_before(&mut self, offset: u64) {
        self.buf.release_before(offset);
    }

    /// Whether the last request was answered: bytes arrived since, or every
    /// range asked for already begins inside fetched bytes (the host's
    /// block alignment can deliver a later request with an earlier one).
    ///
    /// A range that was answered from its start but not to its end ran
    /// past the end of the file, and the first byte not given is the end.
    pub fn answered(&mut self) -> Result<()> {
        self.source();
        for &(s, e) in &self.asked {
            if self.buf.contains(s)
                && let Some(&(m, _)) = self.buf.missing((s, e)).first()
            {
                self.end = Some(self.end.map_or(m, |end| end.min(m)));
            }
        }
        let ok = std::mem::replace(&mut self.added, false) || self.asked.iter().all(|&(s, _)| self.buf.contains(s));
        self.asked.clear();
        if ok { Ok(()) } else { Err(nothing_added()) }
    }
}

fn nothing_added() -> Error {
    Error::InvalidInput("the scan asked for byte ranges and none were added before the next step".into())
}

/// What one call that scans a run of index chunks consumed: how many
/// chunks it scanned, and whether the region is complete.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ScanStatus {
    pub scanned: usize,
    pub done: bool,
}

/// The format-specific part of a scan over index chunks: given the chunks of
/// a region, scan a run of them from a buffer and report how many were
/// consumed and whether the region is complete.
pub trait ChunkScanner {
    fn schema(&self) -> &SchemaRef;
    /// The byte range of each chunk of the region, in file order.
    fn ranges(&self) -> &[ByteRange];
    /// How many chunks, from chunk `first`, the next step reads: at least
    /// one, and at most those left.
    fn group(&self, first: usize, opts: &ScanOptions) -> usize {
        opts.group.max(1).min(self.ranges().len() - first)
    }
    /// Scan chunks `[first, first + count)` from `source`, appending batches
    /// to `batches`.
    fn scan_group(&mut self, source: &SparseBuffer, first: usize, count: usize, batch_size: usize, batches: &mut Vec<RecordBatch>) -> Result<ScanStatus>;
}

/// A scan over index chunks, fetched and scanned a group at a time
/// ([`ChunkScanner::group`]) in file order, stopping early when the scanner says the rest lies past the region.
/// Bytes before the next chunk are released after each step, so a long scan
/// holds about one step's bytes.
pub struct ChunkScan<S: ChunkScanner> {
    scanner: S,
    opts: ScanOptions,
    buffer: Buffer,
    batches: Vec<RecordBatch>,
    next: usize,
    asked: Option<usize>,
    done: bool,
}

impl<S: ChunkScanner> ChunkScan<S> {
    pub fn new(scanner: S, opts: ScanOptions) -> Self {
        let done = scanner.ranges().is_empty();
        Self { scanner, opts, buffer: Buffer::default(), batches: Vec::new(), next: 0, asked: None, done }
    }
}

impl<S: ChunkScanner> ChunkScan<S> {
    /// One move of the scan: scan the chunks asked for last, if any, then
    /// ask for the next ones. `None` when the bytes of the next chunks are
    /// already held, so that the scan goes on without asking the host.
    fn advance(&mut self) -> Result<Option<Step>> {
        if let Some(count) = self.asked.take() {
            self.buffer.answered()?;
            let status = self.scanner.scan_group(self.buffer.source(), self.next, count, self.opts.batch_size, &mut self.batches)?;
            self.next += status.scanned.max(1);
            if status.done || self.next >= self.scanner.ranges().len() {
                self.done = true;
            }
        }
        if self.done {
            return Ok(Some(Step::Done));
        }
        let ranges = self.scanner.ranges();
        let count = self.scanner.group(self.next, &self.opts);
        self.asked = Some(count);
        let wanted = shape_ranges(ranges[self.next..self.next + count].to_vec(), &self.opts);
        // Bytes before this step's request are not needed again: chunks
        // are in file order, and the request starts at or before the next
        // one (alignment moves it earlier, never later).
        if let Some(&(start, _)) = wanted.first() {
            self.buffer.release_before(start);
        }
        Ok(self.buffer.ask_missing(wanted))
    }
}

impl<S: ChunkScanner + Send> Scan for ChunkScan<S> {
    fn schema(&self) -> &SchemaRef {
        self.scanner.schema()
    }

    fn step(&mut self) -> Result<Step> {
        loop {
            if let Some(step) = self.advance()? {
                return Ok(step);
            }
        }
    }

    fn add(&mut self, offset: u64, bytes: Vec<u8>) {
        self.buffer.add(offset, bytes);
    }

    fn take(&mut self) -> Vec<RecordBatch> {
        std::mem::take(&mut self.batches)
    }
}

/// A scan with two phases: ask for one set of ranges, then produce every
/// batch from them (indexed FASTA; the data phase of bbi).
pub struct OneShotScan<F> {
    schema: SchemaRef,
    ranges: Vec<ByteRange>,
    opts: ScanOptions,
    buffer: Buffer,
    batches: Vec<RecordBatch>,
    produce: Option<F>,
    asked: bool,
}

impl<F: FnOnce(&SparseBuffer) -> Result<Vec<RecordBatch>>> OneShotScan<F> {
    pub fn new(schema: SchemaRef, ranges: Vec<ByteRange>, opts: ScanOptions, produce: F) -> Self {
        Self { schema, ranges, opts, buffer: Buffer::default(), batches: Vec::new(), produce: Some(produce), asked: false }
    }
}

impl<F: FnOnce(&SparseBuffer) -> Result<Vec<RecordBatch>> + Send> Scan for OneShotScan<F> {
    fn schema(&self) -> &SchemaRef {
        &self.schema
    }

    fn step(&mut self) -> Result<Step> {
        let Some(produce) = self.produce.take() else { return Ok(Step::Done) };
        let ranges: Vec<ByteRange> = self.ranges.iter().copied().filter(|(s, e)| e > s).collect();
        if !self.asked && !ranges.is_empty() {
            self.asked = true;
            self.produce = Some(produce);
            return Ok(self.buffer.ask(shape_ranges(ranges, &self.opts)));
        }
        if self.asked {
            self.buffer.answered()?;
        }
        self.batches = produce(self.buffer.source())?;
        Ok(Step::Done)
    }

    fn add(&mut self, offset: u64, bytes: Vec<u8>) {
        self.buffer.add(offset, bytes);
    }

    fn take(&mut self) -> Vec<RecordBatch> {
        std::mem::take(&mut self.batches)
    }
}

/// A scan whose plan needs bytes of its own before it can name the data to
/// read: the bbi R-tree walk. `plan` is called with the buffer until it
/// returns data ranges; then `produce` runs over the buffer holding them.
pub struct WalkScan<P, F> {
    schema: SchemaRef,
    opts: ScanOptions,
    buffer: Buffer,
    batches: Vec<RecordBatch>,
    plan: P,
    produce: Option<F>,
    data: Option<Vec<ByteRange>>,
    asked: bool,
}

/// What a walk's planner found with the bytes so far.
pub enum Walk {
    Need(Vec<ByteRange>),
    Data(Vec<ByteRange>),
}

impl<P, F> WalkScan<P, F>
where
    P: FnMut(&SparseBuffer) -> Result<Walk>,
    F: FnOnce(&SparseBuffer, &[ByteRange]) -> Result<Vec<RecordBatch>>,
{
    pub fn new(schema: SchemaRef, opts: ScanOptions, plan: P, produce: F) -> Self {
        Self { schema, opts, buffer: Buffer::default(), batches: Vec::new(), plan, produce: Some(produce), data: None, asked: false }
    }
}

impl<P, F> Scan for WalkScan<P, F>
where
    P: FnMut(&SparseBuffer) -> Result<Walk> + Send,
    F: FnOnce(&SparseBuffer, &[ByteRange]) -> Result<Vec<RecordBatch>> + Send,
{
    fn schema(&self) -> &SchemaRef {
        &self.schema
    }

    fn step(&mut self) -> Result<Step> {
        let Some(produce) = self.produce.take() else { return Ok(Step::Done) };
        if self.asked {
            self.asked = false;
            self.buffer.answered()?;
        }
        if let Some(data) = self.data.take() {
            self.batches = produce(self.buffer.source(), &data)?;
            return Ok(Step::Done);
        }
        self.produce = Some(produce);
        match (self.plan)(self.buffer.source())? {
            Walk::Need(ranges) => {
                self.asked = true;
                self.buffer.ask_needed(ranges, &self.opts)
            }
            Walk::Data(ranges) => {
                // A walk that looks for its data in the buffer already holds it.
                let source = self.buffer.source();
                let needed: Vec<ByteRange> = ranges.iter().copied().filter(|&r| !source.missing(r).is_empty()).collect();
                self.data = Some(ranges);
                if needed.is_empty() {
                    self.asked = false;
                    return self.step();
                }
                self.asked = true;
                self.buffer.ask_needed(needed, &self.opts)
            }
        }
    }

    fn add(&mut self, offset: u64, bytes: Vec<u8>) {
        self.buffer.add(offset, bytes);
    }

    fn take(&mut self) -> Vec<RecordBatch> {
        std::mem::take(&mut self.batches)
    }
}

/// A scan behind a pointer, for hosts that keep scans of every format in
/// one slot.
pub type BoxedScan = Box<dyn Scan>;

/// Helper for tables that are shared across scans.
pub type Shared<T> = Arc<T>;

// ------------------------------------------------------------ the sequential shape

/// The format-specific half of a sequential scan: records taken from the
/// front of a decoded byte stream, fed window by window.
pub trait StreamReader: Send {
    fn schema(&self) -> &SchemaRef;
    /// Take the complete records at the front of `bytes`, appending batches
    /// to `batches`, and return how many bytes were consumed. With `eof`
    /// these are the last bytes: a final record without its terminator is
    /// complete, and what cannot be consumed is an error.
    fn consume(&mut self, bytes: &[u8], eof: bool, batch_size: usize, batches: &mut Vec<RecordBatch>) -> Result<usize>;
    /// Rows still held back, at the end.
    fn finish(&mut self, batches: &mut Vec<RecordBatch>) -> Result<()>;
}

/// How the bytes of a sequential scan are encoded.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Compression {
    /// Decided from the first bytes: gzip's magic, or not.
    Auto,
    None,
    /// gzip members back to back: plain gzip, pigz's blocks, bgzip, BGZF.
    Gzip,
}

/// The sequential shape: the file from an offset to its end, in windows,
/// with no index and no early stop. Batches stream as windows decode.
pub struct SequentialScan {
    reader: Box<dyn StreamReader>,
    compression: Compression,
    inflater: Option<GzipStream>,
    /// Decoded bytes not yet consumed by the reader.
    decoded: Vec<u8>,
    /// Decoded bytes still to drop at the start: the tail of a header that
    /// shares its last block with the first record.
    skip: usize,
    next: u64,
    end: Option<u64>,
    /// Decoded bytes still to pass to the reader, after `skip`, when the
    /// scan stops before the end of the file.
    remaining: Option<u64>,
    window: u64,
    batch_size: usize,
    batches: Vec<RecordBatch>,
    asked: Option<u64>,
    got: u64,
    /// Pieces the host added and `step` has not consumed yet, by offset.
    /// A host may add a window in pieces and in any order; `step` takes
    /// them from `next` on while they run on without a gap.
    pending: BTreeMap<u64, Vec<u8>>,
    eof: bool,
    done: bool,
}

impl SequentialScan {
    /// From byte `start` of the file, dropping `skip` decoded bytes first.
    pub fn new(reader: Box<dyn StreamReader>, compression: Compression, start: u64, skip: usize, opts: &ScanOptions) -> Self {
        Self {
            reader,
            compression,
            inflater: None,
            decoded: Vec::new(),
            skip,
            next: start,
            end: opts.file_size,
            remaining: None,
            window: opts.window.max(1),
            batch_size: opts.batch_size.max(1),
            batches: Vec::new(),
            asked: None,
            got: 0,
            pending: BTreeMap::new(),
            eof: false,
            done: false,
        }
    }

    /// Stop after `decoded` bytes of decompressed text past `skip`, and
    /// fetch nothing at or past byte `end` of the file. `end` must lie at
    /// or past the end of the gzip member that holds the last byte kept,
    /// and may lie past the end of the file: a short read ends the scan.
    pub fn with_bounds(mut self, end: u64, decoded: u64) -> Self {
        self.end = Some(self.end.map_or(end, |e| e.min(end)));
        self.remaining = Some(decoded);
        self
    }

    fn ingest(&mut self, chunk: &[u8]) -> Result<()> {
        if self.remaining == Some(0) {
            return Ok(());
        }
        let before = self.decoded.len();
        if self.inflater.is_none() && self.compression != Compression::None {
            let gzip = match self.compression {
                Compression::Gzip => true,
                Compression::Auto => chunk.len() >= 2 && chunk[0] == 0x1f && chunk[1] == 0x8b,
                Compression::None => false,
            };
            self.compression = if gzip { Compression::Gzip } else { Compression::None };
            if gzip {
                self.inflater = Some(GzipStream::new());
            }
        }
        match &mut self.inflater {
            Some(g) => g.feed(chunk, &mut self.decoded)?,
            None => self.decoded.extend_from_slice(chunk),
        }
        if self.skip > 0 {
            let n = self.skip.min(self.decoded.len() - before);
            self.decoded.drain(before..before + n);
            self.skip -= n;
        }
        if let Some(remaining) = &mut self.remaining {
            let fresh = (self.decoded.len() - before) as u64;
            let keep = fresh.min(*remaining);
            self.decoded.truncate(before + keep as usize);
            *remaining -= keep;
        }
        Ok(())
    }

    /// Decode the pending pieces that run on from `next` without a gap, in
    /// order, and drop the ones wholly before it (delivered again, or
    /// covered by a larger piece).
    fn take_pending(&mut self) -> Result<()> {
        while let Some((&offset, _)) = self.pending.first_key_value() {
            if offset > self.next {
                break;
            }
            let bytes = self.pending.pop_first().expect("a first entry").1;
            let end = offset + bytes.len() as u64;
            if end <= self.next {
                continue;
            }
            let chunk = &bytes[(self.next - offset) as usize..];
            self.next = end;
            self.got += chunk.len() as u64;
            self.ingest(chunk)?;
        }
        Ok(())
    }
}

impl Scan for SequentialScan {
    fn schema(&self) -> &SchemaRef {
        self.reader.schema()
    }

    fn step(&mut self) -> Result<Step> {
        if let Some(asked) = self.asked.take() {
            self.take_pending()?;
            // Without a file size, a short read is the end of the file. A
            // bounded scan's end may lie past the file's end (the last
            // BGZF block's end is a bound, not known), so the same holds.
            let open_ended = self.end.is_none() || self.remaining.is_some();
            if asked > 0 && self.got == 0 && !self.eof {
                if !open_ended {
                    return Err(nothing_added());
                }
                self.eof = true;
            }
            if self.got < asked && open_ended {
                // A short read ends the file only if nothing lies past it.
                if let Some((&offset, _)) = self.pending.last_key_value().filter(|(o, _)| **o > self.next) {
                    return Err(Error::InvalidInput(format!(
                        "bytes from {offset} were added, but not byte {} before them; a scan's pieces must cover its request",
                        self.next
                    )));
                }
                self.eof = true;
            }
            if self.end.is_some_and(|end| self.next >= end) {
                self.eof = true;
            }
            // A bounded scan that has its bytes stops, whatever the
            // inflater still holds of the member past them.
            let bounded = self.remaining == Some(0);
            if bounded {
                self.eof = true;
            }
            if self.eof && !bounded {
                if let Some(g) = &self.inflater {
                    g.finish()?;
                }
            }
            let used = self.reader.consume(&self.decoded, self.eof, self.batch_size, &mut self.batches)?;
            self.decoded.drain(..used);
            if self.eof {
                if !self.decoded.is_empty() {
                    return Err(Error::InvalidData(format!("{} bytes after the last record", self.decoded.len())));
                }
                self.reader.finish(&mut self.batches)?;
                self.done = true;
            }
        }
        if self.done {
            return Ok(Step::Done);
        }
        let start = self.next;
        let end = match self.end {
            Some(e) => (start + self.window).min(e),
            None => start + self.window,
        };
        self.asked = Some(end - start);
        self.got = 0;
        // At the known end of the file, as when the body after a header is
        // empty, there is nothing to ask for: finish without the host.
        if end == start {
            return self.step();
        }
        Ok(Step::Need(vec![(start, end)]))
    }

    /// Store a piece; `step` decodes it. Pieces may come in any order and
    /// in any number; bytes before the next unread offset are ignored.
    fn add(&mut self, offset: u64, bytes: Vec<u8>) {
        if bytes.is_empty() || offset + bytes.len() as u64 <= self.next {
            return;
        }
        // Of two pieces at one offset, keep the longer.
        match self.pending.get(&offset) {
            Some(held) if held.len() >= bytes.len() => {}
            _ => {
                self.pending.insert(offset, bytes);
            }
        }
    }

    fn take(&mut self) -> Vec<RecordBatch> {
        std::mem::take(&mut self.batches)
    }
}

/// gzip members inflated as their bytes arrive: the member framing by hand
/// over raw deflate, so that BGZF (a member per block), bgzip, pigz and a
/// single-member gzip all go through one stream.
pub struct GzipStream {
    inflater: flate2::Decompress,
    state: GzState,
    /// Input not yet consumed: a partial header or trailer, or the bytes of
    /// a block the inflater has not taken.
    pending: Vec<u8>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum GzState {
    Header,
    Body,
    Trailer,
}

impl Default for GzipStream {
    fn default() -> Self {
        Self::new()
    }
}

impl GzipStream {
    pub fn new() -> Self {
        Self { inflater: flate2::Decompress::new(false), state: GzState::Header, pending: Vec::new() }
    }

    /// Inflate what `input` completes, appending to `out`.
    pub fn feed(&mut self, input: &[u8], out: &mut Vec<u8>) -> Result<()> {
        use flate2::{FlushDecompress, Status};
        let buf: std::borrow::Cow<[u8]> = if self.pending.is_empty() {
            std::borrow::Cow::Borrowed(input)
        } else {
            let mut b = std::mem::take(&mut self.pending);
            b.extend_from_slice(input);
            std::borrow::Cow::Owned(b)
        };
        let mut i = 0;
        loop {
            match self.state {
                GzState::Header => match gzip_header_len(&buf[i..])? {
                    Some(n) => {
                        i += n;
                        self.inflater.reset(false);
                        self.state = GzState::Body;
                    }
                    None => break,
                },
                GzState::Body => {
                    if i >= buf.len() {
                        break;
                    }
                    if out.capacity() - out.len() < 64 * 1024 {
                        out.reserve(256 * 1024);
                    }
                    let (in0, out0) = (self.inflater.total_in(), self.inflater.total_out());
                    let status = self.inflater.decompress_vec(&buf[i..], out, FlushDecompress::None).map_err(|e| Error::InvalidData(format!("gzip: {e}")))?;
                    let used = (self.inflater.total_in() - in0) as usize;
                    let made = self.inflater.total_out() - out0;
                    i += used;
                    match status {
                        Status::StreamEnd => self.state = GzState::Trailer,
                        Status::Ok | Status::BufError => {
                            if used == 0 && made == 0 {
                                // No progress: the output was full, or the input
                                // ends inside the block and more must arrive.
                                if out.capacity() - out.len() < 1 << 20 {
                                    out.reserve(1 << 20);
                                    continue;
                                }
                                break;
                            }
                        }
                    }
                }
                GzState::Trailer => {
                    if buf.len() - i >= 8 {
                        i += 8;
                        self.state = GzState::Header;
                    } else {
                        break;
                    }
                }
            }
        }
        self.pending = buf[i..].to_vec();
        Ok(())
    }

    /// At the end of the input: the stream must end on a member boundary.
    pub fn finish(&self) -> Result<()> {
        if self.state == GzState::Header && self.pending.is_empty() {
            Ok(())
        } else {
            Err(Error::InvalidData("the gzip stream ends inside a member".into()))
        }
    }
}

/// The length of the gzip member header at the start of `b`, or None when
/// `b` ends inside it.
fn gzip_header_len(b: &[u8]) -> Result<Option<usize>> {
    if b.len() < 10 {
        return Ok(None);
    }
    if b[0] != 0x1f || b[1] != 0x8b || b[2] != 8 {
        return Err(Error::InvalidData("not a gzip member".into()));
    }
    let flags = b[3];
    let mut i = 10;
    if flags & 4 != 0 {
        if b.len() < i + 2 {
            return Ok(None);
        }
        i += 2 + u16::from_le_bytes([b[i], b[i + 1]]) as usize;
        if b.len() < i {
            return Ok(None);
        }
    }
    for bit in [8u8, 16] {
        if flags & bit != 0 {
            match b[i..].iter().position(|&c| c == 0) {
                Some(p) => i += p + 1,
                None => return Ok(None),
            }
        }
    }
    if flags & 2 != 0 {
        i += 2;
        if b.len() < i {
            return Ok(None);
        }
    }
    Ok(Some(i))
}

/// The line starting at `i`, without its `\n` and a `\r` before it, and the
/// bytes it occupies with the terminator. None when the line is not complete,
/// unless `eof` makes the rest of the bytes its own line.
pub fn line_at(bytes: &[u8], i: usize, eof: bool) -> Option<(&[u8], usize)> {
    if i >= bytes.len() {
        return None;
    }
    let rest = &bytes[i..];
    match rest.iter().position(|&b| b == b'\n') {
        Some(p) => Some((rest[..p].strip_suffix(b"\r").unwrap_or(&rest[..p]), p + 1)),
        None if eof => Some((rest.strip_suffix(b"\r").unwrap_or(rest), rest.len())),
        None => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use arrow_schema::Schema;

    /// Chunks of 1,000 bytes, every other one sharing a 100-byte tail with
    /// the next, that records the most bytes the buffer held while scanning.
    struct Chunks {
        schema: SchemaRef,
        ranges: Vec<ByteRange>,
        held: usize,
    }

    impl ChunkScanner for Chunks {
        fn schema(&self) -> &SchemaRef {
            &self.schema
        }
        fn ranges(&self) -> &[ByteRange] {
            &self.ranges
        }
        fn scan_group(&mut self, source: &SparseBuffer, first: usize, count: usize, _: usize, _: &mut Vec<RecordBatch>) -> Result<ScanStatus> {
            for &(s, e) in &self.ranges[first..first + count] {
                assert!(source.slice(s, e).is_some(), "chunk {s}..{e} is held");
            }
            self.held = self.held.max(source.len());
            Ok(ScanStatus { scanned: count, done: false })
        }
    }

    #[test]
    fn a_long_chunk_scan_holds_about_one_step() {
        let ranges: Vec<ByteRange> = (0..200u64).map(|i| (i * 900, i * 900 + 1_000)).collect();
        let scanner = Chunks { schema: Arc::new(Schema::empty()), ranges, held: 0 };
        let opts = ScanOptions { group: 4, block_size: 512, merge_gap: 0, ..ScanOptions::default() };
        let mut scan = ChunkScan::new(scanner, opts);
        let mut asked: Vec<ByteRange> = Vec::new();
        loop {
            match scan.step().unwrap() {
                Step::Done => break,
                Step::Need(ranges) => {
                    for (s, e) in ranges {
                        asked.push((s, e));
                        scan.add(s, vec![0; (e - s) as usize]);
                    }
                }
            }
        }
        asked.sort_unstable();
        assert!(asked.windows(2).all(|w| w[0].1 <= w[1].0), "no byte is asked for twice: {asked:?}");
        assert_eq!(asked.last().unwrap().1, (199 * 900 + 1_000u64).div_ceil(512) * 512, "every chunk, aligned to 512");
        assert!(scan.scanner.held <= 8 * 1_000, "held {} bytes", scan.scanner.held);
    }

    /// A reader that counts the bytes it is given and whether it finished.
    struct Count {
        schema: SchemaRef,
        bytes: Arc<std::sync::Mutex<(usize, bool)>>,
    }

    impl StreamReader for Count {
        fn schema(&self) -> &SchemaRef {
            &self.schema
        }
        fn consume(&mut self, bytes: &[u8], _: bool, _: usize, _: &mut Vec<RecordBatch>) -> Result<usize> {
            self.bytes.lock().unwrap().0 += bytes.len();
            Ok(bytes.len())
        }
        fn finish(&mut self, _: &mut Vec<RecordBatch>) -> Result<()> {
            self.bytes.lock().unwrap().1 = true;
            Ok(())
        }
    }

    /// A body that starts at the end of the file, as in an empty file or a
    /// file with only a header, finishes without asking for bytes.
    #[test]
    fn a_sequential_scan_of_an_empty_body_asks_for_nothing() {
        for (start, size) in [(0, 0), (45, 45)] {
            let seen = Arc::new(std::sync::Mutex::new((0, false)));
            let reader = Count { schema: Arc::new(Schema::empty()), bytes: seen.clone() };
            let opts = ScanOptions { file_size: Some(size), ..ScanOptions::default() };
            let mut scan = SequentialScan::new(Box::new(reader), Compression::None, start, 0, &opts);
            assert!(matches!(scan.step().unwrap(), Step::Done), "no request at byte {start} of {size}");
            assert_eq!(*seen.lock().unwrap(), (0, true), "the reader finished with no bytes");
        }
    }

    /// A walk that needs `(0, 100)` until it holds it, then reads nothing.
    fn needs_0_100() -> impl Scan {
        let plan = |source: &SparseBuffer| Ok(if source.slice(0, 100).is_some() { Walk::Data(vec![]) } else { Walk::Need(vec![(0, 100)]) });
        let opts = ScanOptions { block_size: 1, merge_gap: 0, ..ScanOptions::default() };
        WalkScan::new(Arc::new(Schema::empty()), opts, plan, |_: &SparseBuffer, _: &[ByteRange]| Ok(Vec::new()))
    }

    /// A host that answers half of each range fails the walk at its second
    /// step, rather than being asked for the same range without end;
    /// one that answers in full reads.
    #[test]
    fn a_walk_given_half_of_a_range_fails_rather_than_asking_again() {
        let mut scan = needs_0_100();
        let mut steps = 0;
        let err = loop {
            steps += 1;
            assert!(steps <= 3, "the walk asked again after a short answer");
            match scan.step() {
                Ok(Step::Need(ranges)) => ranges.into_iter().for_each(|(s, e)| scan.add(s, vec![0; ((e - s) / 2) as usize])),
                Ok(Step::Done) => panic!("a half answer read"),
                Err(e) => break e,
            }
        };
        assert_eq!(steps, 2);
        assert!(err.to_string().contains("the file ends at byte 50, but the scan needs the bytes [0, 100)"), "{err}");

        let mut scan = needs_0_100();
        let batches = drive(&mut scan, |(s, e)| Ok(vec![0; (e - s) as usize])).unwrap();
        assert!(batches.is_empty());
    }

    /// A walk that needs bytes past a known file size fails: the request is
    /// cut at the size, so its answer is never short, and without a check
    /// the walk would ask again without end.
    #[test]
    fn a_walk_past_a_known_file_size_fails_rather_than_asking_again() {
        // The needed range crosses the end, or lies wholly past it, and the
        // block it is rounded to starts before the end, or past it.
        for (needed, block_size, asks) in [((0, 100), 1, 1), ((0, 100), 64, 1), ((60, 100), 64, 0), ((60, 100), 1, 0)] {
            let plan = move |source: &SparseBuffer| Ok(if source.slice(needed.0, needed.1).is_some() { Walk::Data(vec![]) } else { Walk::Need(vec![needed]) });
            let opts = ScanOptions { block_size, merge_gap: 0, file_size: Some(50), ..ScanOptions::default() };
            let mut scan = WalkScan::new(Arc::new(Schema::empty()), opts, plan, |_: &SparseBuffer, _: &[ByteRange]| Ok(Vec::new()));
            let mut asked = 0;
            let err = loop {
                match scan.step() {
                    Ok(Step::Need(ranges)) => ranges.into_iter().for_each(|(s, e)| scan.add(s, vec![0; (e - s) as usize])),
                    Ok(Step::Done) => panic!("a file that ends early read"),
                    Err(e) => break e,
                }
                asked += 1;
                assert!(asked <= 3, "the walk asked again for bytes past the end");
            };
            assert_eq!(asked, asks, "{needed:?} in blocks of {block_size}");
            assert!(err.to_string().contains("the file ends at byte 50, but the scan needs the bytes"), "{err}");
        }
    }

    /// A needed range that runs past the end shown by a short answer, but
    /// still misses bytes before it, is cut at the end and asked for: a
    /// walk guesses a node's largest length before it reads the node.
    #[test]
    fn a_walk_asks_for_the_bytes_before_the_end_of_a_range_past_it() {
        let mut round = 0;
        let plan = move |_: &SparseBuffer| {
            round += 1;
            Ok(match round {
                1 => Walk::Need(vec![(0, 100), (140, 200)]),
                2 => Walk::Need(vec![(120, 200)]),
                _ => Walk::Data(vec![]),
            })
        };
        let opts = ScanOptions { block_size: 1, merge_gap: 0, ..ScanOptions::default() };
        let mut scan = WalkScan::new(Arc::new(Schema::empty()), opts, plan, |_: &SparseBuffer, _: &[ByteRange]| Ok(Vec::new()));
        assert_eq!(scan.step().unwrap(), Step::Need(vec![(0, 100), (140, 200)]));
        scan.add(0, vec![0; 100]);
        scan.add(140, vec![0; 10]);
        assert_eq!(scan.step().unwrap(), Step::Need(vec![(120, 150)]), "cut at the end, byte 150");
        scan.add(120, vec![0; 30]);
        assert_eq!(scan.step().unwrap(), Step::Done);
    }

    /// Without a short answer, nothing is cut: a range is asked for as the
    /// walk names it, shaped as before.
    #[test]
    fn a_walk_without_a_known_end_asks_as_before() {
        let mut buffer = Buffer::default();
        let opts = ScanOptions { block_size: 64, merge_gap: 0, ..ScanOptions::default() };
        assert_eq!(buffer.ask_needed(vec![(10, 100)], &opts).unwrap(), Step::Need(vec![(0, 128)]));
    }
}
