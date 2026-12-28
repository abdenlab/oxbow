//! Byte sources for the plan/fetch/scan cycle.
//!
//! The scanners are synchronous `Read + Seek` consumers; the browser fetches
//! asynchronously. A [`SparseBuffer`] holds exactly the byte ranges a plan
//! asked for and serves them as if they were the whole file. Reading a byte
//! that was not fetched is a planning error and fails the read.

use std::io::{self, Read, Seek, SeekFrom};

/// A byte range `[start, end)` of the underlying file.
pub type ByteRange = (u64, u64);

/// A set of fetched byte ranges presented as a seekable file.
#[derive(Debug, Default, Clone)]
pub struct SparseBuffer {
    /// Sorted by offset, non-overlapping.
    blocks: Vec<(u64, Vec<u8>)>,
}

/// A read position over a [`SparseBuffer`]; several can read one buffer.
#[derive(Debug, Clone)]
pub struct SparseReader<'a> {
    buf: &'a SparseBuffer,
    pos: u64,
}

impl SparseBuffer {
    pub fn new() -> Self {
        Self::default()
    }

    /// Adds a fetched range. Blocks may arrive in any order and may
    /// overlap; [`Self::merge_adjacent`] joins them, keeping the earlier
    /// block's bytes where two overlap.
    pub fn insert(&mut self, offset: u64, bytes: Vec<u8>) {
        let i = self.blocks.partition_point(|(o, _)| *o < offset);
        self.blocks.insert(i, (offset, bytes));
    }

    /// Total bytes held.
    pub fn len(&self) -> usize {
        self.blocks.iter().map(|(_, b)| b.len()).sum()
    }

    /// One past the last byte held.
    pub fn last_end(&self) -> Option<u64> {
        self.blocks.iter().map(|(o, b)| o + b.len() as u64).max()
    }

    pub fn is_empty(&self) -> bool {
        self.blocks.is_empty()
    }

    /// The pieces held, as `(offset, bytes)`, sorted by offset.
    pub fn blocks(&self) -> impl Iterator<Item = (u64, &[u8])> {
        self.blocks.iter().map(|(o, b)| (*o, b.as_slice()))
    }

    fn block_at(&self, pos: u64) -> Option<(usize, usize)> {
        let i = self.blocks.partition_point(|(o, _)| *o <= pos);
        if i == 0 {
            return None;
        }
        let (offset, bytes) = &self.blocks[i - 1];
        let within = (pos - offset) as usize;
        (within < bytes.len()).then_some((i - 1, within))
    }

    /// Whether the byte at `pos` has been fetched.
    pub fn contains(&self, pos: u64) -> bool {
        self.block_at(pos).is_some()
    }

    pub fn reader(&self) -> SparseReader<'_> {
        SparseReader { buf: self, pos: 0 }
    }

    /// The bytes `[start, end)` if one fetched block holds all of them.
    pub fn slice(&self, start: u64, end: u64) -> Option<&[u8]> {
        let (i, within) = self.block_at(start)?;
        let bytes = &self.blocks[i].1;
        let n = (end - start) as usize;
        bytes.get(within..within + n)
    }

    /// The bytes from `start` to `end`, or to the end of the block holding
    /// `start` if that comes first (for structures whose true length is
    /// shorter than the bound asked for).
    pub fn slice_up_to(&self, start: u64, end: u64) -> Option<&[u8]> {
        let (i, within) = self.block_at(start)?;
        let bytes = &self.blocks[i].1;
        let n = ((end - start) as usize).min(bytes.len() - within);
        Some(&bytes[within..within + n])
    }

    /// The parts of `[start, end)` not held, in order. The blocks must be
    /// merged ([`Self::merge_adjacent`]).
    pub fn missing(&self, (start, end): ByteRange) -> Vec<ByteRange> {
        let mut out = Vec::new();
        let mut at = start;
        let first = self.blocks.partition_point(|(o, b)| o + b.len() as u64 <= start);
        for (o, b) in &self.blocks[first..] {
            if at >= end || *o >= end {
                break;
            }
            if *o > at {
                out.push((at, *o));
            }
            at = at.max(o + b.len() as u64);
        }
        if at < end {
            out.push((at, end));
        }
        out
    }

    /// Drop the bytes before `offset`: the blocks that end at or before it,
    /// and the front of a block that holds it. Fetched ranges are merged
    /// into one block when they touch, so a scan of contiguous ranges holds
    /// a single block, and trimming its front is what frees memory.
    pub fn release_before(&mut self, offset: u64) {
        self.blocks.retain(|(o, b)| o + b.len() as u64 > offset);
        if let Some((o, b)) = self.blocks.first_mut()
            && *o < offset
        {
            b.drain(..(offset - *o) as usize);
            *o = offset;
        }
    }

    /// Merge adjacent or overlapping blocks so that a structure spanning two
    /// fetched ranges is reachable through [`Self::slice`].
    pub fn merge_adjacent(&mut self) {
        let mut merged: Vec<(u64, Vec<u8>)> = Vec::with_capacity(self.blocks.len());
        for (offset, bytes) in self.blocks.drain(..) {
            match merged.last_mut() {
                Some((o, b)) if offset <= *o + b.len() as u64 => {
                    let skip = (*o + b.len() as u64 - offset) as usize;
                    if skip < bytes.len() {
                        b.extend_from_slice(&bytes[skip..]);
                    }
                }
                _ => merged.push((offset, bytes)),
            }
        }
        self.blocks = merged;
    }
}

impl Read for SparseReader<'_> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        let Some((i, within)) = self.buf.block_at(self.pos) else {
            // Past the last fetched byte, or in a hole. Past the end of the
            // last block we report EOF so that readers that look for a
            // trailing EOF marker terminate; a hole is an error.
            let at_or_past_end = self
                .buf
                .blocks
                .last()
                .map(|(o, b)| self.pos >= o + b.len() as u64)
                .unwrap_or(true);
            return if at_or_past_end {
                Ok(0)
            } else {
                Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    format!("byte {} was not fetched", self.pos),
                ))
            };
        };
        let src = &self.buf.blocks[i].1[within..];
        let n = src.len().min(buf.len());
        buf[..n].copy_from_slice(&src[..n]);
        self.pos += n as u64;
        Ok(n)
    }
}

impl Seek for SparseReader<'_> {
    fn seek(&mut self, pos: SeekFrom) -> io::Result<u64> {
        let end = self
            .buf
            .blocks
            .last()
            .map(|(o, b)| o + b.len() as u64)
            .unwrap_or(0);
        let new = match pos {
            SeekFrom::Start(p) => p as i128,
            SeekFrom::End(d) => end as i128 + d as i128,
            SeekFrom::Current(d) => self.pos as i128 + d as i128,
        };
        if new < 0 {
            return Err(io::Error::new(io::ErrorKind::InvalidInput, "seek before start"));
        }
        self.pos = new as u64;
        Ok(self.pos)
    }
}

/// Merges ranges, aligning each to `block` bytes, so that one fetch per
/// aligned block serves every range that touches it. `block == 0` means no
/// alignment.
pub fn coalesce(mut ranges: Vec<ByteRange>, block: u64) -> Vec<ByteRange> {
    if block > 0 {
        for r in ranges.iter_mut() {
            r.0 -= r.0 % block;
            r.1 = r.1.div_ceil(block) * block;
        }
    }
    ranges.retain(|r| r.1 > r.0);
    ranges.sort_unstable();
    let mut out: Vec<ByteRange> = Vec::with_capacity(ranges.len());
    for r in ranges {
        match out.last_mut() {
            Some(last) if r.0 <= last.1 => last.1 = last.1.max(r.1),
            _ => out.push(r),
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reads_across_blocks_and_fails_in_holes() {
        let mut b = SparseBuffer::new();
        b.insert(10, b"0123456789".to_vec());
        b.insert(0, b"abcdefghij".to_vec());
        b.insert(30, b"xyz".to_vec());
        let mut s = b.reader();
        let mut buf = [0u8; 15];
        s.seek(SeekFrom::Start(5)).unwrap();
        s.read_exact(&mut buf).unwrap();
        assert_eq!(&buf, b"fghij0123456789");
        assert!(s.read(&mut buf).is_err(), "hole at 20..30");
        s.seek(SeekFrom::Start(31)).unwrap();
        assert_eq!(s.read(&mut buf).unwrap(), 2);
        assert_eq!(s.read(&mut buf).unwrap(), 0, "eof past last block");
    }

    #[test]
    fn coalesce_aligns_and_merges() {
        assert_eq!(coalesce(vec![(5, 10), (12, 20), (100, 101)], 16), vec![(0, 32), (96, 112)]);
        assert_eq!(coalesce(vec![(5, 10), (10, 20)], 0), vec![(5, 20)]);
        assert_eq!(coalesce(vec![(5, 5)], 0), vec![]);
    }
}
