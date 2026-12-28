//! A table limited to declared regions: the core of a data source's
//! `with_regions` declaration, for every host.
//!
//! A [`Restricted`] table wraps any format's table with a declaration: a
//! union of intervals ([`LocusSet`]). The records that overlap the union
//! are read once each, in file order, however many of its intervals they
//! overlap.
//!
//! Reading every record of a restricted table reads the declaration.
//! Planning a restricted table plans the declaration, whatever query the
//! host passes: an engine's own filters on the locus do not narrow the
//! plan, and the engine applies them to the rows afterward.
//!
//! A table with an index reads the declared ranges through the index, and
//! returns exactly the overlapping records. A table without one is read
//! whole, once, and its rows are checked for overlap with the union. That
//! is correct, but it can be much slower.

use std::ops::Deref;
use std::sync::Arc;

use arrow_array::cast::AsArray;
use arrow_array::types::{Int32Type, Int64Type};
use arrow_array::{Array, ArrayRef, BooleanArray, RecordBatch};
use arrow_schema::{DataType, SchemaRef};

use crate::locus::LocusSet;
use crate::options::{Region, Table};
use crate::partition::{Part, Partition};
use crate::plan::{Plan, PlanOptions, Query};
use crate::scan::{Scan, ScanOptions, Step};
use crate::source::SparseBuffer;
use crate::{Error, Result};

/// What a restricted table reads: every record that overlaps the union,
/// once, in file order.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Declared(pub LocusSet);

impl Declared {
    /// The query that reads the declaration.
    pub fn query(&self) -> Query {
        Query::Region(self.0.clone())
    }

    /// The declaration with each open end replaced by its contig's length,
    /// where `contigs` gives one (see [`LocusSet::resolved`]).
    pub fn resolved(&self, contigs: &[(String, Option<u64>)]) -> Self {
        Self(self.0.resolved(contigs))
    }

    /// An error for a contig that the declaration names and `contigs`
    /// does not list, when the list is `complete`: no record can lie on
    /// it. When the list is not complete, any contig is accepted, since a
    /// record may name a contig that the list leaves out.
    pub fn check_contigs(&self, contigs: &[(String, Option<u64>)], complete: bool) -> Result<()> {
        if !complete {
            return Ok(());
        }
        crate::plan::known_contigs(&self.0, contigs)
    }
}

/// `{"union": [[chrom, start, end], ...]}`, as the hosts write a query.
/// Each interval is 0-based and half-open, and is checked by
/// [`Region::interval`]. A null `end` runs to the end of the contig.
/// Intervals that overlap or repeat are merged.
impl<'de> serde::Deserialize<'de> for Declared {
    fn deserialize<D: serde::Deserializer<'de>>(d: D) -> std::result::Result<Self, D::Error> {
        #[derive(serde::Deserialize)]
        #[serde(deny_unknown_fields)]
        struct Raw {
            union: Vec<(String, i64, Option<i64>)>,
        }
        let raw = Raw::deserialize(d)?;
        LocusSet::from_open_intervals(raw.union).map(Declared).map_err(serde::de::Error::custom)
    }
}

/// A table limited to a declared union of intervals. `P` holds the inner
/// table: an `Arc` for a host that keeps the restricted table, or a
/// reference for one that wraps a table for one call.
pub struct Restricted<P = Arc<dyn Table>> {
    inner: P,
    declared: Declared,
}

impl<P: Deref<Target = dyn Table>> Restricted<P> {
    /// `inner` limited to `declared`, with each open end resolved against
    /// the contigs of `inner` (see [`Declared::resolved`]).
    pub fn new(inner: P, declared: Declared) -> Self {
        let declared = declared.resolved(&inner.contigs());
        Self { inner, declared }
    }

    pub fn inner(&self) -> &P {
        &self.inner
    }

    pub fn declared(&self) -> &Declared {
        &self.declared
    }

    /// Whether the table reads the declaration through its index. When it
    /// does not, it reads the whole file once and checks the rows, which a
    /// host may want to warn about.
    pub fn indexed(&self) -> bool {
        indexed(&*self.inner, &self.declared)
    }
}

/// Whether `inner` reads `declared` through its index. A declaration with
/// no part on a listed contig is read through the index only when the list
/// is complete: then it selects nothing. When the list is not complete, no
/// index is in use, and the rows are checked.
fn indexed(inner: &dyn Table, declared: &Declared) -> bool {
    let contigs = inner.contigs();
    match crate::plan::parts_of(&declared.0, &contigs).into_iter().next() {
        Some(part) => inner.scan_part(&part, &ScanOptions::default()).is_ok(),
        None => inner.contigs_complete(),
    }
}

/// The plan of `declared` on `inner`. A contig the declaration names and
/// the table does not list is an error when the list is complete
/// ([`Declared::check_contigs`]). A table without an index reads the whole
/// declaration in one partition, [`Part::All`].
pub fn plan(inner: &dyn Table, declared: &Declared, opts: &PlanOptions, source: &SparseBuffer) -> Result<Plan> {
    declared.check_contigs(&inner.contigs(), inner.contigs_complete())?;
    if declared.0.is_empty() {
        return Ok(Plan::Done(Vec::new()));
    }
    if !indexed(inner, declared) {
        return Ok(Plan::Done(vec![Partition { parts: vec![Part::All], bytes: 0 }]));
    }
    crate::plan::plan(inner, &declared.query(), &PlanOptions { exact: true, ..*opts }, source)
}

/// The whole declaration, serially. A contig the declaration names and
/// the table does not list is an error when the list is complete.
fn scan_all(inner: &dyn Table, declared: &Declared, opts: &ScanOptions) -> Result<Box<dyn Scan>> {
    let contigs = inner.contigs();
    declared.check_contigs(&contigs, inner.contigs_complete())?;
    if indexed(inner, declared) {
        let parts = crate::plan::parts_of(&declared.0, &contigs);
        return crate::plan::scan_partition(inner, &Partition { parts, bytes: 0 }, opts);
    }
    row_checked(inner, &Region::All, declared.0.clone(), opts)
}

impl<P: Deref<Target = dyn Table> + Send + Sync> Table for Restricted<P> {
    fn schema(&self) -> &SchemaRef {
        self.inner.schema()
    }

    fn contigs(&self) -> Vec<(String, Option<u64>)> {
        self.inner.contigs()
    }

    fn contigs_complete(&self) -> bool {
        self.inner.contigs_complete()
    }

    /// Every record of the declaration for [`Region::All`]. A locus reads
    /// the records of the declaration that overlap it. The unplaced
    /// records lie in no declared region.
    fn scan(&self, region: &Region, opts: &ScanOptions) -> Result<Box<dyn Scan>> {
        match region {
            Region::All => scan_all(&*self.inner, &self.declared, opts),
            Region::Locus { .. } => row_checked(&*self.inner, region, self.declared.0.clone(), opts),
            Region::Unplaced => Err(Error::InvalidInput("the unplaced records lie in no declared region".into())),
        }
    }

    /// The format's own table, so that a host can reach what depends on
    /// the format's options.
    fn as_any(&self) -> &dyn std::any::Any {
        self.inner.as_any()
    }

    fn estimate_bytes(&self, region: &Region) -> Result<Option<u64>> {
        self.inner.estimate_bytes(region)
    }

    /// A part planned from the declaration: a locus of the inner table, or
    /// [`Part::All`], the whole declaration of a table without an index.
    fn scan_part(&self, part: &Part, opts: &ScanOptions) -> Result<Box<dyn Scan>> {
        match part {
            Part::All => scan_all(&*self.inner, &self.declared, opts),
            _ => self.inner.scan_part(part, opts),
        }
    }

    /// As for [`Table::scan_part`], the intervals were planned from the
    /// declaration.
    fn scan_union(&self, chrom: &str, intervals: &[(i64, i64)], opts: &ScanOptions) -> Result<Box<dyn Scan>> {
        self.inner.scan_union(chrom, intervals, opts)
    }

    fn restriction(&self) -> Option<(&dyn Table, &Declared)> {
        Some((&*self.inner, &self.declared))
    }
}

/// The scan of `region` on `table`, keeping only the rows that overlap
/// `set`. The check reads `chrom`, `start` and `end` (when the table has
/// it), so the scan builds them when the selection leaves them out, and
/// drops them afterward. The scan is built without a limit, since the
/// limit counts the rows kept.
fn row_checked(table: &dyn Table, region: &Region, set: LocusSet, opts: &ScanOptions) -> Result<Box<dyn Scan>> {
    let full = table.schema();
    for c in ["chrom", "start"] {
        if full.field_with_name(c).is_err() {
            return Err(Error::InvalidInput(format!("a table without an index and without a {c} column cannot read declared regions")));
        }
    }
    let has_end = full.field_with_name("end").is_ok();
    let mut built = ScanOptions { limit: None, ..opts.clone() };
    let mut extended = false;
    if let Some(columns) = &opts.columns {
        let mut with = columns.clone();
        for c in ["chrom", "start", "end"] {
            if (c != "end" || has_end) && !with.iter().any(|x| x == c) {
                with.push(c.into());
                extended = true;
            }
        }
        built.columns = Some(with);
    }
    let scan = table.scan(region, &built)?;
    let schema = scan.schema().clone();
    // Check the types now, so that reading a batch cannot fail.
    strings(&arrow_array::new_empty_array(schema.field_with_name("chrom")?.data_type()))?;
    for c in ["start", "end"] {
        if let Ok(f) = schema.field_with_name(c) {
            integers(&arrow_array::new_empty_array(f.data_type()))?;
        }
    }
    let start = schema.index_of("start")?;
    let shift = i64::from(schema.field(start).metadata().get("composeq:base").is_some_and(|b| b == "1"));
    let checked = Box::new(RowCheck { inner: scan, chrom: schema.index_of("chrom")?, start, end: schema.index_of("end").ok(), shift, set, schema: schema.clone() });
    if extended { crate::adapt::maybe_project(checked, &schema, &opts.columns) } else { Ok(checked) }
}

struct RowCheck {
    inner: Box<dyn Scan>,
    schema: SchemaRef,
    chrom: usize,
    start: usize,
    end: Option<usize>,
    /// 1 when `start` is labeled 1-based, to compare it 0-based.
    shift: i64,
    set: LocusSet,
}

impl RowCheck {
    fn keep(&self, b: &RecordBatch) -> Result<BooleanArray> {
        overlap_mask(b, self.chrom, self.start, self.end, self.shift, &self.set)
    }
}

/// Which rows overlap `set`, given the columns' positions and what to take
/// from `start` to have it 0-based. A row without a locus does not.
fn overlap_mask(b: &RecordBatch, chrom: usize, start: usize, end: Option<usize>, shift: i64, set: &LocusSet) -> Result<BooleanArray> {
    let chrom = strings(b.column(chrom))?;
    let start = integers(b.column(start))?;
    let end = end.map(|i| integers(b.column(i))).transpose()?;
    Ok((0..b.num_rows())
        .map(|i| {
            let (Some(c), Some(s)) = (chrom[i], start[i]) else { return Some(false) };
            let s = s - shift;
            let e = end.as_ref().and_then(|e| e[i]).unwrap_or(s + 1);
            Some(set.overlaps(c, s, e))
        })
        .collect())
}

/// The rows of `batch` that overlap `set`, by the rule of a declared read.
/// The batch has `chrom`, `start` and `end` columns, 0-based.
pub fn overlapping(batch: &RecordBatch, set: &LocusSet) -> Result<RecordBatch> {
    let schema = batch.schema();
    let keep = overlap_mask(batch, schema.index_of("chrom")?, schema.index_of("start")?, Some(schema.index_of("end")?), 0, set)?;
    Ok(arrow_select::filter::filter_record_batch(batch, &keep)?)
}

impl Scan for RowCheck {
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
        self.inner
            .take()
            .into_iter()
            .filter_map(|b| {
                // The columns were checked when the scan was built.
                let keep = self.keep(&b).expect("chrom, start and end of the checked types");
                if keep.true_count() == b.num_rows() {
                    return Some(b);
                }
                let b = arrow_select::filter::filter_record_batch(&b, &keep).expect("a mask of the batch's length");
                (b.num_rows() > 0).then_some(b)
            })
            .collect()
    }
}

/// The values of a string column, plain or dictionary-encoded.
fn strings(a: &ArrayRef) -> Result<Vec<Option<&str>>> {
    if let Some(d) = a.as_any_dictionary_opt() {
        let values = strings(d.values())?;
        if values.is_empty() {
            // No values: every key is null. `normalized_keys` needs a value.
            return Ok(vec![None; a.len()]);
        }
        let keys = d.normalized_keys();
        return Ok((0..a.len()).map(|i| if d.keys().is_null(i) { None } else { values[keys[i]] }).collect());
    }
    match a.data_type() {
        DataType::Utf8 => Ok(a.as_string::<i32>().iter().collect()),
        DataType::LargeUtf8 => Ok(a.as_string::<i64>().iter().collect()),
        DataType::Utf8View => Ok(a.as_string_view().iter().collect()),
        t => Err(Error::InvalidInput(format!("the chrom column has type {t}, not a string"))),
    }
}

/// The values of an integer position column.
fn integers(a: &ArrayRef) -> Result<Vec<Option<i64>>> {
    match a.data_type() {
        DataType::Int64 => Ok(a.as_primitive::<Int64Type>().iter().collect()),
        DataType::Int32 => Ok(a.as_primitive::<Int32Type>().iter().map(|v| v.map(i64::from)).collect()),
        t => Err(Error::InvalidInput(format!("a position column has type {t}, not an integer"))),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::options::OPEN_END;

    #[test]
    fn a_declaration_takes_a_null_end() {
        let d: Declared = serde_json::from_str(r#"{"union": [["c", 5, null], ["d", 0, 10]]}"#).unwrap();
        assert_eq!(d.0.intervals("c"), &[(5, OPEN_END)]);
        let contigs = vec![("c".to_string(), Some(100))];
        let Declared(set) = d.resolved(&contigs);
        assert_eq!(set.intervals("c"), &[(5, 100)]);
        assert_eq!(set.intervals("d"), &[(0, 10)]);
    }

    #[test]
    fn a_bad_interval_in_a_declaration_is_an_error() {
        let e = serde_json::from_str::<Declared>(r#"{"union": [["c", 9, 5]]}"#).unwrap_err().to_string();
        assert!(e.contains("the end must be at least the start"), "{e}");
        assert!(serde_json::from_str::<Declared>(r#"{"union": [["c", -1, 5]]}"#).is_err());
    }

    #[test]
    fn a_declaration_is_one_union() {
        let d: Declared = serde_json::from_str(r#"{"union": [["c", 0, 10], ["c", 5, 20], ["c", 0, 10]]}"#).unwrap();
        assert_eq!(d.0.intervals("c"), &[(0, 20)]);
        for bad in [r#"{"regions": [[["c", 0, 10]]]}"#, r#"{"union": [], "regions": []}"#, r#"{}"#] {
            assert!(serde_json::from_str::<Declared>(bad).is_err(), "{bad}");
        }
    }
}
