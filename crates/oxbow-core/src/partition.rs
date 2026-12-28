//! Splitting a table into partitions that hosts can scan in parallel.
//!
//! A partition is a list of parts. A part is a locus of one contig, the
//! unplaced records of an alignment file, or, for a table of records
//! without loci, a byte range of whole records. The loci of a contig are
//! disjoint, but a record may overlap several of them, so each record
//! belongs to the first locus it overlaps: the scan of a locus keeps only
//! the records whose `start` is at or past the end of the contig's previous
//! locus. For adjacent windows this is the window that holds the record's
//! `start`. The split is computed from the index alone, before any record
//! is read, and aims at partitions of similar compressed size.
//!
//! The cuts can only be as fine as the index. BAI and tabix keep an offset
//! for every 16 kb window. A CSI written by htslib folds each bin of less
//! than 64 KiB of compressed records into its parent, so its windows are
//! cut at about that size, and a smaller contig is not cut at all.

use arrow_array::cast::AsArray;
use arrow_array::types::{Int32Type, Int64Type};
use arrow_array::{BooleanArray, RecordBatch};
use arrow_schema::{DataType, SchemaRef};

use crate::index::IndexType;
use crate::locus::LocusSet;
use crate::options::Region;
use crate::scan::{Scan, Step};
use crate::{Error, Result};

/// One share of a partition. Serializes as `{"locus": {...}}`,
/// `"unplaced"`, `"all"` or `{"records": {...}}`, so that a host can hand
/// partitions to other processes as plain data.
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Part {
    /// The records of `chrom` that overlap `[start, end)` and whose `start`
    /// is at least `min_start`, all 0-based. `min_start` is the end of the
    /// contig's previous locus, or `i64::MIN` for its first.
    Locus { chrom: String, start: i64, end: i64, min_start: i64 },
    /// The unplaced unmapped records of an alignment file.
    Unplaced,
    /// Every record, in file order: the whole-file scan of a table that
    /// cannot split itself.
    All,
    /// The records whose text lies in `[start, end)` of the decompressed
    /// file, for a table of records without loci (FASTA). Both ends fall
    /// at the start of a record, or `end` is `u64::MAX` for the end of the
    /// file.
    Records { start: u64, end: u64 },
}

/// Parts that one host task scans in order, with their compressed size as
/// the index estimates it. The size of the unplaced records is not known
/// and counts as 0.
#[derive(Debug, Clone, PartialEq, Eq, Default, serde::Serialize, serde::Deserialize)]
pub struct Partition {
    pub parts: Vec<Part>,
    pub bytes: u64,
}

/// The answer to [`crate::options::Table::plan_partitions`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum PartitionPlan {
    /// Index bytes the host must fetch before asking again.
    Need(Vec<crate::source::ByteRange>),
    /// The partitions, or `None` when the table cannot split itself.
    Done(Option<Vec<Partition>>),
}

/// A contig to split: its name, its length when known, and its reference
/// sequence id in the index.
pub struct IndexedContig<'a> {
    pub name: &'a str,
    pub length: Option<u64>,
    pub id: usize,
}

/// Split the indexed contigs into at most `n` partitions of similar
/// compressed size, cutting only at window boundaries. Small contigs share
/// a partition, and a large one is cut into several. A contig with no
/// records in the index gets no part. With `n` of 0 or 1 everything goes
/// into one partition.
///
/// With `within`, only its loci are split, and each window counts for the
/// share of its bytes that the loci cover. A contig that `within` does not
/// touch gets no part.
pub fn split_by_index(index: &IndexType, contigs: &[IndexedContig<'_>], n: usize, within: Option<&LocusSet>) -> Vec<Partition> {
    // A contig of unknown length ends where the index stops addressing
    // positions, which is the end that `IndexType::query` clamps to.
    let max_end = i64::try_from(index.max_position()).unwrap_or(i64::MAX);
    let whole = |c: &IndexedContig<'_>| vec![(0, c.length.map_or(max_end, |l| l as i64))];
    let covered: Vec<_> = contigs
        .iter()
        .filter_map(|c| {
            let loci = match within {
                None => whole(c),
                Some(set) => set.intervals(c.name).iter().map(|&(s, e)| (s, e.min(max_end))).filter(|(s, e)| s < e).collect(),
            };
            if loci.is_empty() {
                return None;
            }
            index.window_offsets(c.id, c.length).map(|w| (c, w, loci))
        })
        .collect();
    // The bytes of window i that the loci cover, in proportion to the bases.
    let weight = |w: &crate::index::WindowOffsets, loci: &[(i64, i64)], i: usize| -> u64 {
        let (ws, we) = ((i as u64 * w.size) as i64, ((i as u64 + 1) * w.size) as i64);
        let bases: i64 = loci.iter().map(|&(s, e)| (e.min(we) - s.max(ws)).max(0)).sum();
        (w.bytes(i) as u128 * bases as u128 / w.size as u128) as u64
    };
    let total: u64 = covered.iter().map(|(_, w, loci)| (0..w.starts.len()).map(|i| weight(w, loci, i)).sum::<u64>()).sum();
    let target = total.div_ceil(n.max(1) as u64).max(1);

    let mut out: Vec<Partition> = Vec::new();
    let mut current = Partition::default();
    for (contig, w, loci) in &covered {
        let mut cut = i64::MIN;
        let mut min_start = i64::MIN;
        // The loci between the last cut and `to`, added to the partition.
        let emit = |current: &mut Partition, from: i64, to: i64, min_start: &mut i64| {
            for &(s, e) in loci.iter() {
                let (s, e) = (s.max(from), e.min(to));
                if s < e {
                    current.parts.push(Part::Locus { chrom: contig.name.to_string(), start: s, end: e, min_start: *min_start });
                    *min_start = e;
                }
            }
        };
        for i in 0..w.starts.len() {
            current.bytes += weight(w, loci, i);
            let boundary = ((i as u64 + 1) * w.size) as i64;
            if i + 1 < w.starts.len() && current.bytes >= target && out.len() + 1 < n {
                emit(&mut current, cut, boundary, &mut min_start);
                cut = boundary;
                if !current.parts.is_empty() {
                    out.push(std::mem::take(&mut current));
                }
            }
        }
        emit(&mut current, cut, i64::MAX, &mut min_start);
        if current.bytes >= target && out.len() + 1 < n && !current.parts.is_empty() {
            out.push(std::mem::take(&mut current));
        }
    }
    if !current.parts.is_empty() {
        out.push(current);
    }
    out
}

/// The scan of one part: a region scan keeping only the records that
/// belong to the part, or the scan of the unplaced records.
pub fn scan_part(table: &(impl crate::options::Table + ?Sized), part: &Part, opts: &crate::scan::ScanOptions) -> Result<Box<dyn Scan>> {
    match part {
        Part::Locus { chrom, start, end, min_start } => {
            let scan = table.scan(&Region::locus(chrom, *start, *end), opts)?;
            if *min_start == i64::MIN { Ok(scan) } else { claim(scan, *min_start) }
        }
        Part::Unplaced => table.scan(&Region::Unplaced, opts),
        Part::All => table.scan(&Region::All, opts),
        Part::Records { .. } => Err(Error::InvalidInput("this table does not read ranges of records".into())),
    }
}

/// The scans of `intervals` one after another, each record given to the
/// first interval it overlaps: what [`crate::options::Table::scan_union`]
/// does for a format that does not read them together.
pub fn scan_each(table: &(impl crate::options::Table + ?Sized), chrom: &str, intervals: &[(i64, i64)], opts: &crate::scan::ScanOptions) -> Result<Box<dyn Scan>> {
    scan_groups(intervals.chunks(1), opts, |one, opts| table.scan(&Region::locus(chrom, one[0].0, one[0].1), opts))
}

/// The scans that `build` makes for groups of one contig's sorted, disjoint
/// intervals, one after another, as one stream. Each record is given to the
/// first group it overlaps.
pub fn scan_groups<'a>(groups: impl Iterator<Item = &'a [(i64, i64)]>, opts: &crate::scan::ScanOptions, build: impl Fn(&[(i64, i64)], &crate::scan::ScanOptions) -> Result<Box<dyn Scan>>) -> Result<Box<dyn Scan>> {
    let mut min_start = i64::MIN;
    let mut scans = Vec::new();
    for group in groups {
        scans.push(claiming(min_start, opts, |opts| {
            let scan = build(group, opts)?;
            if min_start == i64::MIN { Ok(scan) } else { claim(scan, min_start) }
        })?);
        min_start = group.last().map_or(min_start, |&(_, end)| end);
    }
    let Some(first) = scans.first() else { return Err(Error::InvalidInput("a union scan needs an interval".into())) };
    let schema = first.schema().clone();
    Ok(crate::plan::chain(scans, schema))
}

/// The scan that `build` makes for a part with the claim `min_start`. The
/// claim reads `start`, so when the selection leaves it out, the scan
/// builds it and drops it afterward.
pub(crate) fn claiming(min_start: i64, opts: &crate::scan::ScanOptions, build: impl FnOnce(&crate::scan::ScanOptions) -> Result<Box<dyn Scan>>) -> Result<Box<dyn Scan>> {
    match &opts.columns {
        Some(columns) if min_start != i64::MIN && !columns.iter().any(|c| c == "start") => {
            let mut with_start = columns.clone();
            with_start.push("start".into());
            let scan = build(&crate::scan::ScanOptions { columns: Some(with_start), ..opts.clone() })?;
            let full = scan.schema().clone();
            crate::adapt::maybe_project(scan, &full, &opts.columns)
        }
        _ => build(opts),
    }
}

/// Keep only the rows whose `start` is at least `min_start`, given 0-based.
/// A `start` column labeled 1-based is compared one
/// greater. The scan must have a `start` column.
pub fn claim(scan: Box<dyn Scan>, min_start: i64) -> Result<Box<dyn Scan>> {
    let schema = scan.schema().clone();
    let column = schema.index_of("start").map_err(|_| Error::InvalidInput("a part's scan needs the start column to claim its records; project it".into()))?;
    let field = schema.field(column);
    if !matches!(field.data_type(), DataType::Int64 | DataType::Int32) {
        return Err(Error::InvalidInput(format!("the start column has type {}, not an integer", field.data_type())));
    }
    let shift = i64::from(field.metadata().get("composeq:base").is_some_and(|b| b == "1"));
    Ok(Box::new(Claim { inner: scan, schema, column, min_start: min_start.saturating_add(shift) }))
}

struct Claim {
    inner: Box<dyn Scan>,
    schema: SchemaRef,
    column: usize,
    min_start: i64,
}

impl Scan for Claim {
    fn schema(&self) -> &SchemaRef {
        &self.schema
    }
    fn step(&mut self) -> Result<Step> {
        self.inner.step()
    }
    fn add(&mut self, offset: u64, bytes: Vec<u8>) {
        self.inner.add(offset, bytes)
    }
    fn take(&mut self) -> Vec<RecordBatch> {
        let m = self.min_start;
        self.inner
            .take()
            .into_iter()
            .filter_map(|b| {
                let a = b.column(self.column);
                let keep: BooleanArray = match a.data_type() {
                    DataType::Int64 => a.as_primitive::<Int64Type>().iter().map(|v| Some(v.is_some_and(|v| v >= m))).collect(),
                    _ => a.as_primitive::<Int32Type>().iter().map(|v| Some(v.is_some_and(|v| i64::from(v) >= m))).collect(),
                };
                if keep.true_count() == b.num_rows() {
                    return Some(b);
                }
                let b = arrow_select::filter::filter_record_batch(&b, &keep).expect("a mask of the batch's length");
                (b.num_rows() > 0).then_some(b)
            })
            .collect()
    }
}

