//! Planning a query as partitions, for every host: what Python's
//! `partitions()` and region scans, DataFusion's provider and DuckDB's
//! table function share.
//!
//! A query is every record, the unplaced records, or one region. A region
//! is one interval or a union of intervals ([`LocusSet`]); its records
//! come out once each, in file order, however many of its intervals they
//! intersect.
//!
//! [`Query`] is also the one query grammar of every host: its JSON form is
//! what a host sends to [`plan`] and to [`scan_query`].
//!
//! The planner does no IO. Like [`Table::plan_partitions`], which it
//! builds on, it either names the bytes it needs (a bigWig's R-tree) or
//! returns the partitions. The host fetches the bytes into `source` and
//! asks again.
//!
//! Each part's claim (`min_start`) gives a record to one part of a region:
//! the part under which its start falls. Claims are set within a region
//! and reset at the first part on each contig (see [`crate::partition`]).

use std::collections::VecDeque;

use arrow_array::RecordBatch;
use arrow_schema::SchemaRef;

use crate::locus::LocusSet;
use crate::options::{Region, Table};
use crate::partition::{Part, Partition, PartitionPlan, claim, claiming};
use crate::restrict::{Declared, Restricted};
use crate::scan::{Scan, ScanOptions, Step};
use crate::source::{ByteRange, SparseBuffer};
use crate::{Error, Result};

/// What a plan or a scan covers. A region's open ends are resolved
/// against the table's contigs by [`plan`] and [`scan_query`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Query {
    /// Every record, in file order, the unplaced ones included.
    All,
    /// The unplaced records of an alignment file.
    Unplaced,
    /// The records that intersect the region, each once, in file order.
    Region(LocusSet),
    /// Every record of a declaration, read through a restricted table
    /// ([`Restricted`]).
    Declared(Declared),
    /// One partition of a plan, of the table restricted to `declared` when
    /// it is given. A partition is scanned, not planned.
    Partition { declared: Option<Declared>, partition: Partition },
}

/// The forms of a query, for the error on any other shape.
const QUERY_FORMS: &str = r#"a query is null, "*", {"union": [[chrom, start, end], ...]}, {"declared": ...} or {"partition": ..., "declared"?: ...}"#;

/// The JSON form of a query, as every host writes it: `null` for
/// [`Query::All`], `"*"` for [`Query::Unplaced`], `{"union": [[chrom,
/// start, end], ...]}` for a region, `{"declared": D}` for a
/// declaration (as [`Declared`] reads it), and `{"partition": P}`,
/// optionally with `"declared": D`, for one partition. Each interval is
/// 0-based and half-open, with a null end for the end of the contig, and
/// is checked by [`crate::options::Region::interval`]. Any other shape,
/// and an unknown key, is an error that lists the forms.
impl<'de> serde::Deserialize<'de> for Query {
    fn deserialize<D: serde::Deserializer<'de>>(d: D) -> std::result::Result<Self, D::Error> {
        use serde::de::{Error as _, MapAccess, Visitor};
        type Intervals = Vec<(String, i64, Option<i64>)>;
        fn set<E: serde::de::Error>(v: Intervals) -> std::result::Result<LocusSet, E> {
            LocusSet::from_open_intervals(v).map_err(|e| E::custom(e.message()))
        }
        struct V;
        impl<'de> Visitor<'de> for V {
            type Value = Query;
            fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
                f.write_str(QUERY_FORMS)
            }
            fn visit_unit<E: serde::de::Error>(self) -> std::result::Result<Query, E> {
                Ok(Query::All)
            }
            fn visit_none<E: serde::de::Error>(self) -> std::result::Result<Query, E> {
                Ok(Query::All)
            }
            fn visit_str<E: serde::de::Error>(self, v: &str) -> std::result::Result<Query, E> {
                if v == "*" { Ok(Query::Unplaced) } else { Err(E::custom(QUERY_FORMS)) }
            }
            fn visit_map<A: MapAccess<'de>>(self, mut map: A) -> std::result::Result<Query, A::Error> {
                let (mut one, mut declared, mut partition) = (None, None, None);
                while let Some(key) = map.next_key::<String>()? {
                    let query = match key.as_str() {
                        "union" if one.is_none() => Query::Region(set(map.next_value()?)?),
                        "declared" if declared.is_none() => {
                            declared = Some(map.next_value::<Declared>()?);
                            continue;
                        }
                        "partition" if partition.is_none() => {
                            partition = Some(map.next_value::<Partition>()?);
                            continue;
                        }
                        _ => return Err(A::Error::custom(QUERY_FORMS)),
                    };
                    one = Some(query);
                }
                match (one, declared, partition) {
                    (Some(q), None, None) => Ok(q),
                    (None, Some(d), None) => Ok(Query::Declared(d)),
                    (None, declared, Some(partition)) => Ok(Query::Partition { declared, partition }),
                    _ => Err(A::Error::custom(QUERY_FORMS)),
                }
            }
        }
        d.deserialize_any(V)
    }
}

/// How to plan.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PlanOptions {
    /// The most partitions to make.
    pub n: usize,
    /// When above 0, fewer partitions are made, so that each covers at
    /// least this many compressed bytes as the index estimates them.
    pub min_partition_bytes: u64,
    /// When true, a region the table cannot read by locus (no index) is an
    /// error, as is a contig the table does not have. When false, as for a
    /// SQL host that applies its own filter afterward, such a region falls
    /// back to reading the whole file.
    pub exact: bool,
}

impl Default for PlanOptions {
    fn default() -> Self {
        Self { n: 1, min_partition_bytes: 0, exact: true }
    }
}

/// The answer to [`plan`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Plan {
    /// Index bytes the host must fetch into `source` before asking again.
    Need(Vec<ByteRange>),
    /// The partitions.
    Done(Vec<Partition>),
}

/// Plan `query` on `table` as partitions. `source` holds the bytes the
/// host has fetched for earlier answers.
///
/// [`Query::Declared`] plans the declaration on `table` restricted to it.
/// The unplaced records are one partition. A [`Query::Partition`] is an
/// error: a partition is scanned, not planned. A restricted table
/// ([`Restricted`]) plans its declaration, and any other `query` is not
/// used.
pub fn plan(table: &dyn Table, query: &Query, opts: &PlanOptions, source: &SparseBuffer) -> Result<Plan> {
    match query {
        // What `plan` of the table restricted to `d` does.
        Query::Declared(d) => return crate::restrict::plan(table, &d.resolved(&table.contigs()), opts, source),
        Query::Partition { .. } => return Err(Error::InvalidInput("a partition is scanned, not planned".into())),
        _ => {}
    }
    if let Some((inner, declared)) = table.restriction() {
        return crate::restrict::plan(inner, declared, opts, source);
    }
    let contigs = table.contigs();
    match query {
        Query::All => plan_one(table, None, opts, source, &contigs),
        Query::Unplaced => Ok(Plan::Done(vec![Partition { parts: vec![Part::Unplaced], bytes: 0 }])),
        Query::Region(set) => {
            let set = &set.resolved(&contigs);
            if set.is_empty() {
                return Ok(Plan::Done(Vec::new()));
            }
            if opts.exact {
                known_contigs(set, &contigs)?;
            }
            plan_one(table, Some(set), opts, source, &contigs)
        }
        Query::Declared(_) | Query::Partition { .. } => unreachable!("answered above"),
    }
}

/// The scan of `query` on `table`, shaped as `opts` asks (see
/// [`crate::adapt::shape`]): what every host calls to read a query. It
/// does no IO: a region is read as the matching declaration is, through
/// a restricted table, so that nothing is planned while the scan is
/// built.
pub fn scan_query(table: &(dyn Table + 'static), query: &Query, opts: &ScanOptions) -> Result<Box<dyn Scan>> {
    let restricted = |d: Declared| Restricted::new(table, d);
    let opts = opts.limited();
    let scan = match query {
        Query::All => table.scan(&Region::All, &opts)?,
        Query::Unplaced => table.scan(&Region::Unplaced, &opts)?,
        Query::Region(set) => restricted(Declared(set.clone())).scan(&Region::All, &opts)?,
        Query::Declared(d) => restricted(d.clone()).scan(&Region::All, &opts)?,
        Query::Partition { declared: None, partition } => scan_partition(table, partition, &opts)?,
        Query::Partition { declared: Some(d), partition } => scan_partition(&restricted(d.clone()), partition, &opts)?,
    };
    Ok(crate::adapt::shape(scan, &opts))
}

/// Every record, or one region, split by the index when the table can
/// split itself, and by the fallbacks when it cannot.
fn plan_one(table: &dyn Table, within: Option<&LocusSet>, opts: &PlanOptions, source: &SparseBuffer, contigs: &[(String, Option<u64>)]) -> Result<Plan> {
    let mut n = opts.n.max(1);
    if opts.min_partition_bytes > 0 && n > 1 {
        match table.plan_partitions(1, within, source)? {
            PartitionPlan::Need(r) => return Ok(Plan::Need(r)),
            PartitionPlan::Done(Some(one)) => {
                let total: u64 = one.iter().map(|p| p.bytes).sum();
                n = n.min(total.div_ceil(opts.min_partition_bytes).max(1) as usize);
            }
            PartitionPlan::Done(None) => {}
        }
    }
    match table.plan_partitions(n, within, source)? {
        PartitionPlan::Need(r) => Ok(Plan::Need(r)),
        PartitionPlan::Done(Some(parts)) => Ok(Plan::Done(parts)),
        PartitionPlan::Done(None) => fallback(table, within, n, opts.exact, contigs).map(Plan::Done),
    }
}

/// The partitions of a table that cannot split itself. Building a scan
/// does no IO, so a failed one says what the table cannot read. A region
/// it can read by locus is spread over the partitions, part by part.
/// Otherwise the whole file is one partition, or, for a table that reads
/// only loci, every contig is a part.
fn fallback(table: &dyn Table, within: Option<&LocusSet>, n: usize, exact: bool, contigs: &[(String, Option<u64>)]) -> Result<Vec<Partition>> {
    let opts = ScanOptions::default();
    if let Some(set) = within {
        let parts = parts_of(set, contigs);
        let Some(first) = parts.first() else { return Ok(Vec::new()) };
        match table.scan_part(first, &opts) {
            Ok(_) => return Ok(spread(table, parts, n)),
            Err(e) if exact => return Err(e),
            Err(_) => {}
        }
    }
    if table.scan(&Region::All, &opts).is_ok() {
        return Ok(vec![Partition { parts: vec![Part::All], bytes: 0 }]);
    }
    Ok(whole_contigs(contigs, n))
}

/// The parts of one region, in the table's contig order, each claiming
/// the records that start at or past the end of the previous part on its
/// contig. The first part on each contig makes no claim. Contigs the
/// table does not have are left out.
pub fn parts_of(set: &LocusSet, contigs: &[(String, Option<u64>)]) -> Vec<Part> {
    let mut out = Vec::new();
    for (chrom, _) in contigs {
        let mut min_start = i64::MIN;
        for &(start, end) in set.intervals(chrom) {
            out.push(Part::Locus { chrom: chrom.clone(), start, end, min_start });
            min_start = end;
        }
    }
    out
}

/// An error for a contig the region names and the table does not have.
pub(crate) fn known_contigs(set: &LocusSet, contigs: &[(String, Option<u64>)]) -> Result<()> {
    match set.contigs().find(|c| !contigs.iter().any(|(name, _)| name == c)) {
        Some(c) => Err(Error::InvalidInput(format!("unknown contig {c:?}"))),
        None => Ok(()),
    }
}

/// The compressed bytes the index estimates for `parts`, or, when it
/// cannot tell, their bases.
fn estimate(table: &dyn Table, parts: &[Part]) -> u64 {
    parts
        .iter()
        .map(|p| match p {
            Part::Locus { chrom, start, end, .. } => match table.estimate_bytes(&Region::locus(chrom, *start, *end)) {
                Ok(Some(b)) => b,
                _ => end.saturating_sub(*start).max(0) as u64,
            },
            _ => 0,
        })
        .sum()
}

/// `parts` in at most `n` partitions of consecutive parts, cut where the
/// estimated bytes reach an even share.
fn spread(table: &dyn Table, parts: Vec<Part>, n: usize) -> Vec<Partition> {
    let sizes: Vec<u64> = parts.iter().map(|p| estimate(table, std::slice::from_ref(p)).max(1)).collect();
    let target = sizes.iter().sum::<u64>().div_ceil(n.max(1) as u64);
    let mut out: Vec<Partition> = Vec::new();
    let mut current = Partition::default();
    let count = parts.len();
    for (i, (part, size)) in parts.into_iter().zip(sizes).enumerate() {
        current.parts.push(part);
        current.bytes += size;
        if i + 1 < count && current.bytes >= target && out.len() + 1 < n {
            out.push(std::mem::take(&mut current));
        }
    }
    if !current.parts.is_empty() {
        out.push(current);
    }
    out
}

/// Every contig as one part, the longest first, each given to the
/// partition with the fewest bases so far. A contig of unknown length
/// counts as one base and is read to its end.
fn whole_contigs(contigs: &[(String, Option<u64>)], n: usize) -> Vec<Partition> {
    let mut sorted: Vec<_> = contigs.iter().collect();
    sorted.sort_by_key(|(_, l)| std::cmp::Reverse(l.unwrap_or(1)));
    let mut out: Vec<(u64, Partition)> = vec![(0, Partition::default()); n.max(1).min(contigs.len().max(1))];
    for (chrom, length) in sorted {
        let (bases, partition) = out.iter_mut().min_by_key(|(b, _)| *b).unwrap();
        *bases += length.unwrap_or(1);
        let end = length.map_or(i64::MAX, |l| l as i64);
        partition.parts.push(Part::Locus { chrom: chrom.clone(), start: 0, end, min_start: i64::MIN });
    }
    out.into_iter().map(|(_, p)| p).filter(|p| !p.parts.is_empty()).collect()
}

/// `parts` narrowed to `set`: each locus part cut to the intervals of the
/// set that it overlaps, keeping the claims correct. A record that a part
/// claimed is claimed by the first piece it overlaps. The unplaced reads
/// lie in no locus and are dropped; a whole-file part and a range of
/// records cannot be narrowed and are kept.
///
/// This is the hook for a filter that arrives after planning, such as a
/// SQL join's dynamic filter (see the design).
pub fn narrow(parts: &[Part], set: &LocusSet) -> Vec<Part> {
    let mut out = Vec::new();
    for part in parts {
        match part {
            Part::Locus { chrom, start, end, min_start } => {
                let mut claim = *min_start;
                for &(s, e) in set.intervals(chrom) {
                    let (s, e) = (s.max(*start), e.min(*end));
                    if s < e {
                        out.push(Part::Locus { chrom: chrom.clone(), start: s, end: e, min_start: claim });
                        claim = claim.max(e);
                    }
                }
            }
            Part::Unplaced => {}
            Part::All | Part::Records { .. } => out.push(part.clone()),
        }
    }
    out
}

/// The scan of a partition: its parts scanned in order, as one stream.
/// Neighbouring loci of one contig are read together, through
/// [`Table::scan_union`]. The scans are built at once, which does no IO. A
/// partition with no parts gives no rows, with the table's schema narrowed
/// to the selected columns.
pub fn scan_partition(table: &dyn Table, partition: &Partition, opts: &ScanOptions) -> Result<Box<dyn Scan>> {
    let mut scans = Vec::new();
    let mut parts = partition.parts.as_slice();
    while let Some(part) = parts.first() {
        let (chrom, intervals, min_start) = union_of(parts);
        if intervals.len() < 2 {
            scans.push(claiming(min_start, opts, |opts| table.scan_part(part, opts))?);
            parts = &parts[1..];
            continue;
        }
        scans.push(claiming(min_start, opts, |opts| {
            let scan = table.scan_union(chrom, &intervals, opts)?;
            if min_start == i64::MIN { Ok(scan) } else { claim(scan, min_start) }
        })?);
        parts = &parts[intervals.len()..];
    }
    let schema = match scans.first() {
        Some(s) => s.schema().clone(),
        None => match &opts.columns {
            Some(c) => crate::adapt::project_schema(table.schema(), c)?.0,
            None => table.schema().clone(),
        },
    };
    Ok(chain(scans, schema))
}

/// The loci that lead `parts` and that one scan can read together: on one
/// contig, each past the one before and claiming from its end. Gives their
/// contig, their intervals and the claim of the first, or no interval when
/// the first part is not a locus.
fn union_of(parts: &[Part]) -> (&str, Vec<(i64, i64)>, i64) {
    let (mut on, mut intervals, mut claim) = ("", Vec::<(i64, i64)>::new(), i64::MIN);
    for part in parts {
        let Part::Locus { chrom, start, end, min_start } = part else { break };
        match intervals.last() {
            None => (on, claim) = (chrom, *min_start),
            Some(&(_, last)) if chrom == on && *min_start == last && *start >= last => {}
            Some(_) => break,
        }
        intervals.push((*start, *end));
    }
    (on, intervals, claim)
}

/// Scans read one after another, as one stream with `schema`.
pub(crate) fn chain(scans: Vec<Box<dyn Scan>>, schema: SchemaRef) -> Box<dyn Scan> {
    Box::new(Chain { scans: scans.into(), schema, ready: Vec::new() })
}

/// Scans read one after another. The first is in progress; each is dropped
/// when it is done, with the bytes it holds.
struct Chain {
    scans: VecDeque<Box<dyn Scan>>,
    schema: SchemaRef,
    ready: Vec<RecordBatch>,
}

impl Scan for Chain {
    fn schema(&self) -> &SchemaRef {
        &self.schema
    }
    fn step(&mut self) -> Result<Step> {
        while let Some(scan) = self.scans.front_mut() {
            let step = scan.step()?;
            self.ready.extend(scan.take());
            match step {
                Step::Need(r) => return Ok(Step::Need(r)),
                Step::Done => drop(self.scans.pop_front()),
            }
        }
        Ok(Step::Done)
    }
    fn add(&mut self, offset: u64, bytes: Vec<u8>) {
        if let Some(scan) = self.scans.front_mut() {
            scan.add(offset, bytes)
        }
    }
    fn take(&mut self) -> Vec<RecordBatch> {
        std::mem::take(&mut self.ready)
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use super::*;
    use crate::options::OPEN_END;

    fn query(json: &str) -> Result<Query> {
        serde_json::from_str(json).map_err(|e| Error::InvalidInput(e.to_string()))
    }

    fn set(intervals: &[(&str, i64, i64)]) -> LocusSet {
        LocusSet::from_intervals(intervals.iter().map(|&(c, s, e)| (c.to_string(), s, e)))
    }

    /// A scan of one step that holds what it is given, as a CRAM scan does.
    struct Holds(SchemaRef, Vec<Arc<()>>);

    impl Scan for Holds {
        fn schema(&self) -> &SchemaRef {
            &self.0
        }
        fn step(&mut self) -> Result<Step> {
            Ok(if self.1.len() == 1 { Step::Need(vec![(0, 1)]) } else { Step::Done })
        }
        fn add(&mut self, _: u64, _: Vec<u8>) {
            let held = self.1[0].clone();
            self.1.push(held);
        }
        fn take(&mut self) -> Vec<RecordBatch> {
            Vec::new()
        }
    }

    #[test]
    fn a_chain_drops_each_scan_when_it_is_done() {
        let schema: SchemaRef = Arc::new(arrow_schema::Schema::empty());
        let held = Arc::new(());
        let scans = (0..5).map(|_| Box::new(Holds(schema.clone(), vec![held.clone()])) as Box<dyn Scan>).collect();
        let mut scan = chain(scans, schema);
        for left in (1..=5).rev() {
            assert!(matches!(scan.step().unwrap(), Step::Need(_)));
            assert_eq!(Arc::strong_count(&held), 1 + left, "one for each scan not done, which holds no bytes yet");
            scan.add(0, vec![0]);
        }
        assert!(matches!(scan.step().unwrap(), Step::Done));
        assert_eq!(Arc::strong_count(&held), 1);
    }

    #[test]
    fn each_form_of_a_query_reads() {
        assert_eq!(query("null").unwrap(), Query::All);
        assert_eq!(query(r#""*""#).unwrap(), Query::Unplaced);
        assert_eq!(query(r#"{"union": [["c", 5, null], ["d", 0, 10]]}"#).unwrap(), Query::Region(set(&[("c", 5, OPEN_END), ("d", 0, 10)])));
        let declared = Declared(set(&[("c", 0, 10)]));
        assert_eq!(query(r#"{"declared": {"union": [["c", 0, 10]]}}"#).unwrap(), Query::Declared(declared.clone()));
        let partition = Partition { parts: vec![Part::Unplaced], bytes: 3 };
        assert_eq!(query(r#"{"partition": {"parts": ["unplaced"], "bytes": 3}}"#).unwrap(), Query::Partition { declared: None, partition: partition.clone() });
        assert_eq!(
            query(r#"{"partition": {"parts": ["unplaced"], "bytes": 3}, "declared": {"union": [["c", 0, 10]]}}"#).unwrap(),
            Query::Partition { declared: Some(declared), partition }
        );
    }

    #[test]
    fn any_other_shape_lists_the_forms() {
        for bad in ["5", r#""all""#, r#"["c", 0, 10]"#, "{}", r#"{"regions": [[["c", 0, 10]]]}"#, r#"{"union": [], "regions": []}"#, r#"{"union": [], "declared": {"union": []}}"#, r#"{"where": 1}"#, r#"{"declared": {"union": []}, "declared": {"union": []}}"#] {
            let e = query(bad).unwrap_err().to_string();
            assert!(e.contains(QUERY_FORMS), "{bad}: {e}");
        }
        let e = query(r#"{"union": [["c", 9, 5]]}"#).unwrap_err().to_string();
        assert!(e.contains("the end must be at least the start"), "{e}");
    }
}
