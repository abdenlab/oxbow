//! Binning indexes (BAI, CSI, TBI) loaded from bytes, and the plan step that
//! turns an index query into byte ranges to fetch.
//!
//! Vendored from oxbow `util/index.rs` and `util/query.rs` (0fa0cc1), minus
//! the path-based loaders.

use std::io::{self, BufRead, Read, Seek, SeekFrom};
use std::vec;

use noodles::bgzf::VirtualPosition;
use noodles::core::Position;
use noodles::core::region::Interval;
use noodles::csi::BinningIndex;
use noodles::csi::binning_index::ReferenceSequence as _;
use noodles::csi::binning_index::index::Index;
use noodles::csi::binning_index::index::reference_sequence::index::{
    BinnedIndex as BinnedRefIndex, LinearIndex as LinearRefIndex,
};
use noodles::{csi, tabix};

use crate::locus::any_overlap;
use crate::scan::ScanOptions;
use crate::source::ByteRange;
use crate::{Error, Result};

/// A 0-based half-open `[start, end)` as the 1-based closed interval that
/// noodles' index queries take. An empty range becomes the one position at
/// `start`. A position that does not fit a `usize` (past 2^32 on wasm32) is
/// an error rather than a silent truncation.
fn interval_1based(start: u64, end: u64) -> Result<Interval> {
    let position = |p: u64| {
        usize::try_from(p)
            .ok()
            .and_then(|p| Position::try_from(p).ok())
            .ok_or_else(|| Error::InvalidInput(format!("position {p} is out of range for an index query")))
    };
    let s = position(start + 1)?;
    let e = position(end.max(start + 1))?;
    Ok(Interval::from(s..=e))
}

/// A virtual position range in a BGZF-encoded file.
pub type VirtualRange = (VirtualPosition, VirtualPosition);

/// A BGZF block is at most 64 KiB compressed; a chunk whose end points into
/// a block needs the whole block.
pub const BGZF_MAX_BLOCK: u64 = 64 * 1024;

/// A binning index of either layout.
pub enum IndexType {
    Linear(Index<LinearRefIndex>),
    Binned(Index<BinnedRefIndex>),
}

impl std::fmt::Debug for IndexType {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Linear(i) => write!(f, "IndexType::Linear({} reference sequences)", i.reference_sequences().len()),
            Self::Binned(i) => write!(f, "IndexType::Binned({} reference sequences)", i.reference_sequences().len()),
        }
    }
}

impl IndexType {
    /// Loads a CSI or TBI index from its bytes, sniffing the format. A BAI
    /// is an error here: reading one needs noodles' BAM support, which
    /// `oxbow-formats` carries (`bai::read_index`, or `oxbow::index::from_bytes`).
    pub fn from_csi_or_tbi(bytes: &[u8]) -> Result<Self> {
        let mut read = io::Cursor::new(bytes);
        let mut magic = [0; 4];
        read.read_exact(&mut magic)?;
        read.seek(SeekFrom::Start(0))?;

        if magic == *b"BAI\x01" {
            return Err(Error::InvalidInput("a BAI index is read by oxbow-formats (bai::read_index), not by the core".into()));
        }
        let mut csi_reader = csi::io::Reader::new(read);
        if let Ok(index) = csi_reader.read_index() {
            return Ok(IndexType::Binned(index));
        }
        let mut read = csi_reader.into_inner().into_inner();
        read.seek(SeekFrom::Start(0))?;
        let mut tabix_reader = tabix::io::Reader::new(read);
        tabix_reader
            .read_index()
            .map(IndexType::Linear)
            .map_err(|_| Error::InvalidData("not a CSI or TBI index".into()))
    }

    /// One past the largest 0-based position the index can address,
    /// `1 << (min_shift + 3 * depth)`: 2^29 for BAI and tabix. This is the
    /// largest 0-based half-open end that noodles accepts in a query, and
    /// no record of an indexed file starts at or past it. A query on a
    /// contig of unknown length ends here. Saturates at `u64::MAX` for a
    /// CSI whose `min_shift + 3 * depth` is 64 or more.
    pub fn max_position(&self) -> u64 {
        let (min_shift, depth) = match self {
            IndexType::Linear(i) => (i.min_shift(), i.depth()),
            IndexType::Binned(i) => (i.min_shift(), i.depth()),
        };
        1u64.checked_shl(u32::from(min_shift) + 3 * u32::from(depth)).unwrap_or(u64::MAX)
    }

    /// Where the unplaced unmapped records begin: the end of the last
    /// placed record, from the metadata pseudo-bins where the index keeps
    /// them, else from the chunks. None for an index of no placed records.
    pub fn unplaced_start(&self) -> Option<VirtualPosition> {
        let mut ends: Vec<VirtualPosition> = Vec::new();
        macro_rules! collect {
            ($ix:expr) => {
                for r in $ix.reference_sequences() {
                    if let Some(m) = r.metadata() {
                        ends.push(m.end_position());
                    }
                    for b in r.bins().values() {
                        ends.extend(b.chunks().iter().map(|c| c.end()));
                    }
                }
            };
        }
        match self {
            IndexType::Linear(ix) => collect!(ix),
            IndexType::Binned(ix) => collect!(ix),
        }
        ends.into_iter().max_by_key(|p| u64::from(*p))
    }

    /// The index's count of unplaced unmapped records, when it keeps one.
    pub fn unplaced_unmapped_record_count(&self) -> Option<u64> {
        match self {
            IndexType::Linear(ix) => ix.unplaced_unmapped_record_count(),
            IndexType::Binned(ix) => ix.unplaced_unmapped_record_count(),
        }
    }

    /// Chunks of the file that may hold records overlapping the 0-based
    /// half-open `[start, end)` on reference sequence
    /// `reference_sequence_id`.
    ///
    /// The end is clamped to [`Self::max_position`] (2^29 for BAI and tabix), so
    /// an open end (`OPEN_END`, on a contig of unknown length) or any end
    /// past the limit reads to the end of the contig. A start at or past
    /// the limit gives no chunks.
    ///
    /// Each chunk starts no earlier than the index's minimum offset for the
    /// interval's start: the offset of the first record that can overlap
    /// the window holding it (the linear index for BAI and tabix, the bins'
    /// `loffset` for CSI). No record before that offset overlaps the
    /// interval. noodles drops the chunks that end before it but keeps the
    /// starts of the others, and a chunk of a parent bin, which holds the
    /// records that cross a window boundary, can start far before the
    /// interval, even at the start of the contig.
    pub fn query(&self, reference_sequence_id: usize, start: u64, end: u64) -> Result<Vec<VirtualRange>> {
        if end < start {
            return Err(Error::InvalidInput(format!("end {end} < start {start}")));
        }
        let limit = self.max_position();
        if start >= limit {
            return Ok(Vec::new());
        }
        let interval = interval_1based(start, end.min(limit))?;
        macro_rules! query {
            ($ix:expr) => {{
                let ix = $ix;
                let chunks = ix.query(reference_sequence_id, interval)?;
                let start = interval.start().unwrap_or(Position::MIN);
                let min = ix.reference_sequences().get(reference_sequence_id).map(|r| r.min_offset(ix.min_shift(), ix.depth(), start));
                chunks
                    .into_iter()
                    .filter_map(|c| {
                        let s = min.map_or(c.start(), |m| c.start().max(m));
                        (s < c.end()).then_some((s, c.end()))
                    })
                    .collect()
            }};
        }
        Ok(match self {
            IndexType::Linear(ix) => query!(ix),
            IndexType::Binned(ix) => query!(ix),
        })
    }

    /// Every block start the index records for a reference sequence (the
    /// compressed part of each chunk boundary and linear-index entry),
    /// sorted. Blocks are contiguous, so the smallest of these after a
    /// block's start bounds where that block ends.
    pub fn block_starts(&self, reference_sequence_id: usize) -> Vec<u64> {
        let mut starts: Vec<u64> = match self {
            IndexType::Linear(index) => index.reference_sequences().get(reference_sequence_id).map(|r| {
                r.bins().values().flat_map(|b| b.chunks().iter().flat_map(|c| [c.start().compressed(), c.end().compressed()]))
                    .chain(r.index().iter().map(|p| p.compressed()))
                    .collect()
            }),
            IndexType::Binned(index) => index.reference_sequences().get(reference_sequence_id).map(|r| {
                r.bins().values().flat_map(|b| b.chunks().iter().flat_map(|c| [c.start().compressed(), c.end().compressed()]))
                    .chain(r.index().values().map(|p| p.compressed()))
                    .collect()
            }),
        }
        .unwrap_or_default();
        starts.sort_unstable();
        starts.dedup();
        starts
    }

    /// Where the records of each window of a reference sequence begin in
    /// the compressed file, for splitting it into parts of similar size
    /// without reading it. Windows are `1 << min_shift` bases long (16 kb
    /// for BAI and tabix). The list runs to the last window that holds
    /// records, or to the end of a contig of length `length`, whichever
    /// comes first. `None` when the index holds no records for it.
    pub fn window_offsets(&self, reference_sequence_id: usize, length: Option<u64>) -> Option<WindowOffsets> {
        macro_rules! windows {
            ($ix:expr) => {{
                let (min_shift, depth) = ($ix.min_shift(), $ix.depth());
                let r = $ix.reference_sequences().get(reference_sequence_id)?;
                let depth32 = u32::from(depth);
                // Bin ids at or past the first id below the leaves are the
                // metadata pseudo-bin.
                let pseudo = ((1usize << (3 * (depth32 + 1))) - 1) / 7;
                let mut windows = 0u64;
                let mut end = 0u64;
                for (&id, bin) in r.bins() {
                    if id >= pseudo {
                        continue;
                    }
                    let level = (0..=depth32).rev().find(|&l| id >= ((1usize << (3 * l)) - 1) / 7).unwrap_or(0);
                    let first = ((1usize << (3 * level)) - 1) / 7;
                    let span = 1u64 << (3 * (depth32 - level));
                    windows = windows.max((id - first) as u64 * span + span);
                    for c in bin.chunks() {
                        end = end.max(c.end().compressed());
                    }
                }
                if let Some(m) = r.metadata() {
                    end = end.max(m.end_position().compressed());
                }
                if windows == 0 {
                    return None;
                }
                let size = 1u64 << min_shift;
                if let Some(len) = length {
                    windows = windows.min(len.div_ceil(size).max(1));
                }
                let mut starts = Vec::with_capacity(windows as usize);
                let mut run = 0u64;
                for w in 0..windows {
                    let at = noodles::core::Position::try_from((w * size + 1) as usize).ok()?;
                    let o = r.min_offset(min_shift, depth, at).compressed();
                    run = run.max(o);
                    starts.push(run);
                }
                // Windows before the first record have no offset of their
                // own; they start where the first record does.
                let first = starts.iter().copied().find(|&o| o > 0).unwrap_or(0);
                for o in starts.iter_mut().take_while(|o| **o == 0) {
                    *o = first;
                }
                let end = end.max(run);
                Some(WindowOffsets { size, starts, end })
            }};
        }
        match self {
            IndexType::Linear(ix) => windows!(ix),
            IndexType::Binned(ix) => windows!(ix),
        }
    }

    /// Number of reference sequences the index covers.
    pub fn reference_sequence_count(&self) -> usize {
        match self {
            IndexType::Linear(index) => index.reference_sequences().len(),
            IndexType::Binned(index) => index.reference_sequences().len(),
        }
    }
}

/// The compressed offsets where the records of each window of one
/// reference sequence begin, never decreasing, and the offset where its last
/// record ends.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct WindowOffsets {
    /// Bases per window.
    pub size: u64,
    pub starts: Vec<u64>,
    pub end: u64,
}

impl WindowOffsets {
    /// The compressed bytes of window `w`, estimated as the distance to the
    /// next window's offset.
    pub fn bytes(&self, w: usize) -> u64 {
        let next = self.starts.get(w + 1).copied().unwrap_or(self.end);
        next.saturating_sub(self.starts[w])
    }
}

/// The number of bytes in the union of `ranges`.
pub fn union_size(mut ranges: Vec<ByteRange>) -> u64 {
    ranges.sort_unstable();
    let mut total = 0;
    let mut open: Option<ByteRange> = None;
    for (s, e) in ranges {
        match &mut open {
            Some((_, oe)) if s <= *oe => *oe = (*oe).max(e),
            _ => {
                if let Some((os, oe)) = open.replace((s, e)) {
                    total += oe - os;
                }
            }
        }
    }
    total + open.map_or(0, |(s, e)| e - s)
}

/// A chunk of a scan of several intervals, and the end of the last
/// interval it can hold records of. Records are sorted by position, so
/// once one starts at or past `stop`, the rest of the chunk is not needed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct UnionChunk {
    pub range: VirtualRange,
    pub stop: u64,
}

/// What a scan of several intervals of one contig reads: the intervals,
/// sorted and disjoint, and the chunks that hold their records, in file
/// order, with the bytes to fetch for each.
#[derive(Debug, Clone, Default)]
pub struct UnionPlan {
    intervals: Vec<(u64, u64)>,
    pub chunks: Vec<UnionChunk>,
    pub ranges: Vec<ByteRange>,
}

/// What a scan of a [`UnionPlan`] does with a record of its contig.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Placed {
    Keep,
    Skip,
    /// No later record of the chunk is wanted.
    ChunkDone,
    /// No later record of the contig is wanted.
    Done,
}

impl UnionPlan {
    /// One interval, with chunks already found for it.
    pub fn of_chunks(start: u64, end: u64, chunks: &[VirtualRange]) -> Self {
        let chunks = chunks.iter().map(|&range| UnionChunk { range, stop: end }).collect();
        Self { intervals: vec![(start, end)], chunks, ranges: Vec::new() }
    }

    /// Where a record that starts at `start` leaves the scan of `chunk`.
    /// `end` gives the record's end, and is only called for one that may be
    /// kept. A record of no length is kept when its position is inside an
    /// interval.
    pub fn place(&self, chunk: &UnionChunk, start: u64, end: impl FnOnce() -> Result<u64>) -> Result<Placed> {
        if self.intervals.last().is_none_or(|&(_, last)| start >= last) {
            return Ok(Placed::Done);
        }
        if start >= chunk.stop {
            return Ok(Placed::ChunkDone);
        }
        let end = end()?;
        let end = if end == start { start + 1 } else { end };
        Ok(if any_overlap(&self.intervals, start, end) { Placed::Keep } else { Placed::Skip })
    }
}

impl IndexType {
    /// The plan of a scan of sorted, disjoint `intervals`. Its chunks are
    /// disjoint, so that no record is in two of them. Chunks that share a
    /// compressed block are joined, so that it is decoded once, as long as
    /// the chunks of one step stay near `opts.window` bytes.
    pub fn plan_union(&self, reference_sequence_id: usize, intervals: Vec<(u64, u64)>, opts: &ScanOptions) -> Result<UnionPlan> {
        let mut found: Vec<UnionChunk> = Vec::new();
        for &(start, end) in &intervals {
            found.extend(self.query(reference_sequence_id, start, end)?.into_iter().map(|range| UnionChunk { range, stop: end }));
        }
        found.sort_unstable_by_key(|c| c.range);
        let chunks = join_chunks(&found, opts.window / opts.group.max(1) as u64);
        let ranges: Vec<_> = chunks.iter().map(|c| c.range).collect();
        let ranges = chunk_byte_ranges(&ranges, &self.block_starts(reference_sequence_id));
        Ok(UnionPlan { intervals, chunks, ranges })
    }
}

/// The chunks of a [`UnionPlan`] from those found for each interval,
/// sorted by range. A chunk holds at most `most` compressed bytes, unless
/// it was found so.
fn join_chunks(found: &[UnionChunk], most: u64) -> Vec<UnionChunk> {
    let mut out: Vec<UnionChunk> = Vec::new();
    for c in found {
        let (mut start, end) = c.range;
        if let Some(UnionChunk { range: last, .. }) = out.last_mut()
            && start.compressed() <= last.1.compressed()
        {
            if end <= last.1 {
                continue;
            }
            if end.compressed() - last.0.compressed() <= most {
                last.1 = end;
                continue;
            }
            // Too long to join: go on from where the last one ends.
            start = start.max(last.1);
        }
        out.push(UnionChunk { range: (start, end), stop: 0 });
    }
    // A chunk found may now lie in several, each of which holds records of
    // its interval.
    for c in found {
        let first = out.partition_point(|o| o.range.1 <= c.range.0);
        for o in out[first..].iter_mut().take_while(|o| o.range.0 < c.range.1) {
            o.stop = o.stop.max(c.stop);
        }
    }
    out
}

/// The compressed byte ranges a set of chunks touches. A chunk that ends
/// inside a block (uncompressed offset > 0) needs that whole block, whose
/// size the index does not record; the range runs to the next block start
/// the index knows (`block_starts`), or by the maximum block size when
/// none follows.
pub fn chunk_byte_ranges(chunks: &[VirtualRange], block_starts: &[u64]) -> Vec<ByteRange> {
    chunks
        .iter()
        .map(|(start, end)| {
            let s = start.compressed();
            let e = if end.uncompressed() > 0 {
                let b = end.compressed();
                let next = block_starts.get(block_starts.partition_point(|&x| x <= b));
                next.map_or(b + BGZF_MAX_BLOCK, |&x| x.min(b + BGZF_MAX_BLOCK))
            } else {
                end.compressed()
            };
            (s, e)
        })
        .collect()
}

/// A reader that decodes a sequence of virtual position ranges of a BGZF
/// file, in order, as one stream.
pub struct BgzfChunkReader<R> {
    reader: R,
    chunks: vec::IntoIter<VirtualRange>,
    state: State,
}

enum State {
    Seek,
    Read(VirtualPosition),
    Done,
}

impl<R> BgzfChunkReader<R>
where
    R: noodles::bgzf::io::BufRead + noodles::bgzf::io::Seek,
{
    pub fn new(reader: R, chunks: Vec<VirtualRange>) -> Self {
        Self { reader, chunks: chunks.into_iter(), state: State::Seek }
    }
}

impl<R> Read for BgzfChunkReader<R>
where
    R: noodles::bgzf::io::BufRead + noodles::bgzf::io::Seek,
{
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let mut src = self.fill_buf()?;
        let amt = src.read(buf)?;
        self.consume(amt);
        Ok(amt)
    }
}

impl<R> BufRead for BgzfChunkReader<R>
where
    R: noodles::bgzf::io::BufRead + noodles::bgzf::io::Seek,
{
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        loop {
            match self.state {
                State::Seek => {
                    self.state = match self.chunks.next() {
                        Some((start, end)) => {
                            self.reader.seek_to_virtual_position(start)?;
                            State::Read(end)
                        }
                        None => State::Done,
                    }
                }
                State::Read(chunk_end) => {
                    if self.reader.virtual_position() < chunk_end {
                        return self.reader.fill_buf();
                    } else {
                        self.state = State::Seek;
                    }
                }
                State::Done => return Ok(&[]),
            }
        }
    }

    fn consume(&mut self, amt: usize) {
        self.reader.consume(amt);
    }
}
