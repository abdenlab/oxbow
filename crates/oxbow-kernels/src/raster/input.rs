//! Decoding the input: column readers, and the members on each contig.

use super::*;

pub(super) fn column<'a>(batch: &'a RecordBatch, name: &str, what: &str) -> Result<&'a ArrayRef> {
    batch.column_by_name(name).ok_or_else(|| Error::InvalidInput(format!("the {what} has no column {name:?}")))
}

pub(super) fn ints(a: &ArrayRef, what: &str) -> Result<Vec<Option<i64>>> {
    crate::columns::ints(a, what)
}

pub(super) fn floats(a: &ArrayRef, what: &str) -> Result<Vec<Option<f64>>> {
    Ok(match a.data_type() {
        DataType::Float64 => a.as_primitive::<Float64Type>().iter().collect(),
        DataType::Float32 => a.as_primitive::<Float32Type>().iter().map(|x| x.map(f64::from)).collect(),
        DataType::Int64 => a.as_primitive::<Int64Type>().iter().map(|x| x.map(|x| x as f64)).collect(),
        DataType::UInt64 => a.as_primitive::<UInt64Type>().iter().map(|x| x.map(|x| x as f64)).collect(),
        DataType::Int8 => a.as_primitive::<Int8Type>().iter().map(|x| x.map(f64::from)).collect(),
        DataType::Int16 => a.as_primitive::<Int16Type>().iter().map(|x| x.map(f64::from)).collect(),
        DataType::UInt16 => a.as_primitive::<UInt16Type>().iter().map(|x| x.map(f64::from)).collect(),
        DataType::Int32 => a.as_primitive::<Int32Type>().iter().map(|x| x.map(f64::from)).collect(),
        DataType::UInt32 => a.as_primitive::<UInt32Type>().iter().map(|x| x.map(f64::from)).collect(),
        DataType::UInt8 => a.as_primitive::<UInt8Type>().iter().map(|x| x.map(f64::from)).collect(),
        DataType::Null => vec![None; a.len()],
        other => return Err(Error::InvalidInput(format!("{what} has type {other}, not a number"))),
    })
}

pub(super) fn strings(a: &ArrayRef, what: &str) -> Result<Vec<Option<String>>> {
    crate::columns::strings(a, what)
}

pub(super) fn int_lists(a: &ArrayRef, what: &str) -> Result<Vec<Option<Vec<i64>>>> {
    let one = |v: ArrayRef| -> Result<Vec<i64>> {
        ints(&v, what)?.into_iter().map(|x| x.ok_or_else(|| Error::InvalidInput(format!("{what} has a null element")))).collect()
    };
    let n = a.len();
    Ok(match a.data_type() {
        DataType::List(_) => {
            let l = a.as_list::<i32>();
            (0..n).map(|i| if l.is_null(i) { Ok(None) } else { one(l.value(i)).map(Some) }).collect::<Result<_>>()?
        }
        DataType::LargeList(_) => {
            let l = a.as_list::<i64>();
            (0..n).map(|i| if l.is_null(i) { Ok(None) } else { one(l.value(i)).map(Some) }).collect::<Result<_>>()?
        }
        DataType::FixedSizeList(_, _) => {
            let l = a.as_fixed_size_list();
            (0..n).map(|i| if l.is_null(i) { Ok(None) } else { one(l.value(i)).map(Some) }).collect::<Result<_>>()?
        }
        other => return Err(Error::InvalidInput(format!("{what} has type {other}, not a list of integers"))),
    })
}

#[derive(Debug, Clone, Copy)]
pub(super) struct Member {
    pub(super) start: i64,
    pub(super) end: i64,
    pub(super) row: usize,
}

/// The members on one contig, sorted by start, with running maximum
/// ends for the overlap query.
#[derive(Default)]
pub(super) struct Members {
    pub(super) members: Vec<Member>,
    pub(super) max_end: Vec<i64>,
}

impl Members {
    pub(super) fn new(mut members: Vec<Member>) -> Self {
        members.sort_by_key(|m| (m.start, m.end));
        let mut max_end = Vec::with_capacity(members.len());
        let mut run = i64::MIN;
        for m in &members {
            run = run.max(m.end);
            max_end.push(run);
        }
        Self { members, max_end }
    }

    /// Two members whose shared bases include one of `regions` (sorted
    /// and merged), the earlier first. An overlap outside every
    /// region is not reported.
    pub(super) fn overlap_in(&self, regions: &[(i64, i64)]) -> Option<(Member, Member)> {
        if regions.is_empty() {
            return None;
        }
        for i in 1..self.members.len() {
            let b = self.members[i];
            // The bases that `b` shares with any earlier member.
            let (lo, hi) = (b.start, b.end.min(self.max_end[i - 1]));
            if lo >= hi {
                continue;
            }
            // The first region that ends after `lo`; it holds a shared base
            // when it starts before `hi`.
            let k = regions.partition_point(|r| r.1 <= lo);
            let Some(&(rs, _)) = regions.get(k) else { continue };
            if rs >= hi {
                continue;
            }
            let x = lo.max(rs);
            let prev = self.members[..i].iter().rev().find(|m| m.end > x).copied().expect("an earlier member reaches past x");
            return Some((prev, b));
        }
        None
    }

    /// Members sharing a base with `[a, b)`, appended to `out` in start order.
    pub(super) fn overlapping_into(&self, a: i64, b: i64, out: &mut Vec<Member>) {
        let first = out.len();
        let hi = self.members.partition_point(|m| m.start < b);
        let mut i = hi;
        while i > 0 {
            i -= 1;
            if self.max_end[i] <= a {
                break;
            }
            let m = self.members[i];
            if m.end > a && m.start < b {
                out.push(m);
            }
        }
        out[first..].reverse();
    }
}

pub(super) struct Input {
    /// The members on each contig, by contig index.
    pub(super) contigs: Vec<Members>,
    pub(super) report: Report,
}

/// Each row's contig: `Some(Some(i))` for a known contig, `Some(None)` for
/// one not in `contigs`, `None` for a null. Dictionary values are looked up
/// once, and string rows without allocating.
pub(super) fn contig_ids(a: &ArrayRef, by_name: &HashMap<&str, usize>) -> Result<Vec<Option<Option<usize>>>> {
    let n = a.len();
    Ok(match a.data_type() {
        DataType::Dictionary(_, _) if n > 0 => {
            let d = a.as_any_dictionary();
            let values = strings(d.values(), "chrom")?;
            let map: Vec<Option<usize>> = values.iter().map(|v| v.as_deref().and_then(|v| by_name.get(v).copied())).collect();
            let keys = crate::columns::dict_keys(d);
            (0..n).map(|i| if d.is_null(i) { None } else { Some(map[keys[i]]) }).collect()
        }
        DataType::Utf8 => {
            let s = a.as_string::<i32>();
            (0..n).map(|i| if s.is_null(i) { None } else { Some(by_name.get(s.value(i)).copied()) }).collect()
        }
        DataType::LargeUtf8 => {
            let s = a.as_string::<i64>();
            (0..n).map(|i| if s.is_null(i) { None } else { Some(by_name.get(s.value(i)).copied()) }).collect()
        }
        _ => strings(a, "chrom")?.into_iter().map(|v| v.map(|v| by_name.get(v.as_str()).copied())).collect(),
    })
}

/// The members of `batch` on each of `contigs`. A row on another contig is
/// counted as `unknown_contig` when the list was `given`; otherwise it lies
/// in no zone, and the caller gave no list for it to be missing from.
pub(super) fn decode_input(batch: &RecordBatch, contigs: &[(String, Option<u64>)], given: bool) -> Result<Input> {
    let n = batch.num_rows();
    let by_name: HashMap<&str, usize> = contigs.iter().enumerate().map(|(i, (c, _))| (c.as_str(), i)).collect();
    let chroms = contig_ids(column(batch, "chrom", "input")?, &by_name)?;
    let starts = ints(column(batch, "start", "input")?, "start")?;
    let ends = ints(column(batch, "end", "input")?, "end")?;
    let mut report = Report::default();
    let mut per_contig: Vec<Vec<Member>> = vec![Vec::new(); contigs.len()];
    for i in 0..n {
        let (Some(c), Some(s), Some(e)) = (chroms[i], starts[i], ends[i]) else {
            report.null_locus += 1;
            continue;
        };
        if e < s {
            return Err(Error::InvalidInput(format!("input row {i}: end {e} is before start {s}")));
        }
        let Some(contig) = c else {
            if given {
                report.unknown_contig += 1;
            }
            continue;
        };
        let length = contig_end(&contigs[contig]);
        let (cs, ce) = (s.max(0), e.min(length));
        if cs != s || ce != e {
            report.clipped += 1;
        }
        // Empty members, and members entirely outside, belong to no cell.
        if cs < ce {
            per_contig[contig].push(Member { start: cs, end: ce, row: i });
        }
    }
    Ok(Input { contigs: per_contig.into_iter().map(Members::new).collect(), report })
}
