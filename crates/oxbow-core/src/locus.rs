//! What a query predicate says about where its rows lie, as a set of loci
//! that a region scan can read.
//!
//! A host translates its own predicate (a DataFusion or Polars expression)
//! into a [`LocusPredicate`] over `chrom`, `start` and `end`, keeping only
//! the comparisons it understands and putting [`LocusPredicate::Any`] in place
//! of the rest. [`LocusPredicate::loci`] turns that into the loci whose
//! overlapping records include every row the predicate can keep. The set
//! may hold rows that the predicate rejects, so the host still applies the
//! predicate to what the scans return.

use std::collections::{BTreeMap, BTreeSet};

use crate::options::{Region, Table};

/// A comparison of a position column with a number. Deserializes from
/// `"lt"`, `"le"`, `"gt"`, `"ge"` or `"eq"`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Cmp {
    Lt,
    Le,
    Gt,
    Ge,
    Eq,
}

/// A predicate on a row's locus, in the coordinates of the table's output.
/// Deserializes from `"any"`, `"never"`, `{"chrom": ["chr1", ...]}`,
/// `{"start": ["lt", 1000]}`, `{"end": ["gt", 500]}`, `{"and": [...]}` or
/// `{"or": [...]}`, so that a host without Rust expressions (Python's
/// Polars plugin) can say what its filter allows.
#[derive(Debug, Clone, PartialEq, Eq, serde::Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum LocusPredicate {
    /// Says nothing about the locus: any row may pass.
    Any,
    /// No row passes.
    Never,
    /// `chrom` is one of these.
    Chrom(Vec<String>),
    /// `start` compared with a number.
    Start(Cmp, i64),
    /// `end` compared with a number.
    End(Cmp, i64),
    And(Vec<LocusPredicate>),
    Or(Vec<LocusPredicate>),
}

/// Disjoint, sorted, 0-based half-open intervals per contig.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct LocusSet {
    by_chrom: BTreeMap<String, Vec<(i64, i64)>>,
}

/// One conjunction of the predicate's disjunctive form: the contigs it
/// allows (`None` for any) and the bounds it puts on `start` and on `end`,
/// each half-open and 0-based.
#[derive(Debug, Clone)]
struct Term {
    chroms: Option<BTreeSet<String>>,
    start: (i64, i64),
    end: (i64, i64),
}

impl Term {
    fn any() -> Self {
        Self { chroms: None, start: (0, i64::MAX), end: (i64::MIN, i64::MAX) }
    }
    fn start(lo: i64, hi: i64) -> Self {
        Self { start: (lo.max(0), hi), ..Self::any() }
    }
    fn end(lo: i64, hi: i64) -> Self {
        Self { end: (lo, hi), ..Self::any() }
    }
    fn is_empty(&self) -> bool {
        self.region().is_none() || self.chroms.as_ref().is_some_and(|c| c.is_empty())
    }
    fn and(&self, other: &Term) -> Term {
        let chroms = match (&self.chroms, &other.chroms) {
            (None, c) | (c, None) => c.clone(),
            (Some(a), Some(b)) => Some(a.intersection(b).cloned().collect()),
        };
        let meet = |a: (i64, i64), b: (i64, i64)| (a.0.max(b.0), a.1.min(b.1));
        Term { chroms, start: meet(self.start, other.start), end: meet(self.end, other.end) }
    }

    /// A region that every record within the bounds overlaps, or `None`
    /// when no record can be within them. A record `[s, e)` overlaps
    /// `[lo, hi)` when `s < hi` and `e > lo`, where a record of no length
    /// counts as the base at `s`. Since `s <= e`, the upper edge of the end
    /// bound is also one for the start. The record's end, or `s + 1` for a
    /// record of no length, is greater than both `end.0 - 1` and `start.0`.
    fn region(&self) -> Option<(i64, i64)> {
        let (s_lo, s_hi) = self.start;
        let (e_lo, e_hi) = self.end;
        let hi = s_hi.min(e_hi);
        if s_lo >= hi || e_lo >= e_hi {
            return None;
        }
        let lo = s_lo.max(e_lo.saturating_sub(1));
        // When `lo >= hi`, a record starts before `hi` and ends past `lo`,
        // so it holds the base at `hi - 1`.
        Some(if lo < hi { (lo, hi) } else { (hi - 1, hi) })
    }
}

/// More terms than this and the predicate is treated as saying nothing.
const MAX_TERMS: usize = 256;

impl LocusPredicate {
    /// The disjunctive form, or `None` when it grows past [`MAX_TERMS`].
    /// `shift` is 1 when `start` is labeled 1-based, so that a bound on it
    /// is moved to 0-based. `end` is the same number in both conventions.
    fn terms(&self, shift: i64) -> Option<Vec<Term>> {
        let start = |lo: i64, hi: i64| Some(vec![Term::start(lo, hi)]);
        let end = |lo: i64, hi: i64| Some(vec![Term::end(lo, hi)]);
        match self {
            Self::Any => Some(vec![Term::any()]),
            Self::Never => Some(vec![]),
            Self::Chrom(names) => Some(vec![Term { chroms: Some(names.iter().cloned().collect()), ..Term::any() }]),
            Self::Start(op, v) => {
                let v = v.saturating_sub(shift);
                match op {
                    Cmp::Lt => start(0, v),
                    Cmp::Le => start(0, v.saturating_add(1)),
                    Cmp::Gt => start(v.saturating_add(1), i64::MAX),
                    Cmp::Ge => start(v, i64::MAX),
                    Cmp::Eq => start(v, v.saturating_add(1)),
                }
            }
            Self::End(op, v) => match op {
                Cmp::Lt => end(i64::MIN, *v),
                Cmp::Le => end(i64::MIN, v.saturating_add(1)),
                Cmp::Gt => end(v.saturating_add(1), i64::MAX),
                Cmp::Ge => end(*v, i64::MAX),
                Cmp::Eq => end(*v, v.saturating_add(1)),
            },
            Self::Or(ps) => {
                let mut out = Vec::new();
                for p in ps {
                    out.extend(p.terms(shift)?);
                    if out.len() > MAX_TERMS {
                        return None;
                    }
                }
                Some(out)
            }
            Self::And(ps) => {
                let mut out = vec![Term::any()];
                for p in ps {
                    let next = p.terms(shift)?;
                    out = out.iter().flat_map(|a| next.iter().map(move |b| a.and(b))).filter(|t| !t.is_empty()).collect();
                    if out.len() > MAX_TERMS {
                        return None;
                    }
                }
                Some(out)
            }
        }
    }

    /// The loci whose overlapping records include every row the predicate
    /// can keep, over `contigs` (name and length, when known). A contig the
    /// predicate names but `contigs` lacks holds no rows. `contigs` is
    /// `None` when the table cannot list every contig its records name
    /// ([`Table::contigs_complete`]); then only a predicate that keeps no
    /// row narrows the scan. `None` when the predicate does not narrow the
    /// scan: no bound on any of the three columns, or one too complex to
    /// follow. `one_based` says whether the output's `start` is labeled
    /// 1-based.
    pub fn loci(&self, contigs: Option<&[(String, Option<u64>)]>, one_based: bool) -> Option<LocusSet> {
        let terms: Vec<_> = self.terms(i64::from(one_based))?.into_iter().filter(|t| !t.is_empty()).collect();
        if terms.iter().any(|t| t.chroms.is_none() && t.region().is_some_and(|(lo, hi)| lo <= 0 && hi == i64::MAX)) {
            return None;
        }
        let Some(contigs) = contigs else {
            return terms.is_empty().then(LocusSet::default);
        };
        let mut by_chrom: BTreeMap<String, Vec<(i64, i64)>> = BTreeMap::new();
        for t in &terms {
            for (name, length) in contigs {
                if t.chroms.as_ref().is_some_and(|c| !c.contains(name)) {
                    continue;
                }
                // A record starts within its contig, but may end past the
                // length the header gives.
                let within = length.map_or_else(|| t.clone(), |l| t.and(&Term::start(0, l as i64)));
                if let Some(region) = within.region() {
                    by_chrom.entry(name.clone()).or_default().push(region);
                }
            }
        }
        Some(LocusSet::merged(by_chrom))
    }

    /// [`LocusPredicate::loci`] over the contigs of `table`, for the
    /// `start` its schema has: 1-based when the field is labeled
    /// `composeq:base = "1"`.
    pub fn loci_in(&self, table: &dyn Table) -> Option<LocusSet> {
        let one_based = table.schema().field_with_name("start").is_ok_and(|f| f.metadata().get("composeq:base").is_some_and(|b| b == "1"));
        let contigs = table.contigs();
        self.loci(table.contigs_complete().then_some(contigs.as_slice()), one_based)
    }
}

/// Whether `[start, end)` overlaps any of the sorted, disjoint `intervals`.
pub fn any_overlap(intervals: &[(u64, u64)], start: u64, end: u64) -> bool {
    // The first interval that ends after `start`.
    let i = intervals.partition_point(|&(_, e)| e <= start);
    intervals.get(i).is_some_and(|&(s, _)| s < end)
}

impl LocusSet {
    /// The union of `intervals`, each `(chrom, start, end)`, 0-based and
    /// half-open. Overlapping and adjacent intervals merge; empty ones are
    /// dropped.
    pub fn from_intervals(intervals: impl IntoIterator<Item = (String, i64, i64)>) -> Self {
        let mut by_chrom: BTreeMap<String, Vec<(i64, i64)>> = BTreeMap::new();
        for (chrom, start, end) in intervals {
            if start < end {
                by_chrom.entry(chrom).or_default().push((start, end));
            }
        }
        Self::merged(by_chrom)
    }

    /// The union of intervals as a host gives them, each `(chrom, start,
    /// end)` with `end` `None` for the end of the contig, checked by
    /// [`Region::interval`].
    pub fn from_open_intervals(intervals: impl IntoIterator<Item = (String, i64, Option<i64>)>) -> crate::Result<Self> {
        let mut out = Vec::new();
        for (chrom, start, end) in intervals {
            if let Region::Locus { chrom, start, end } = Region::interval(&chrom, start, end)? {
                out.push((chrom, start, end));
            }
        }
        Ok(Self::from_intervals(out))
    }

    /// The set with each open end ([`crate::options::OPEN_END`]) replaced
    /// by its contig's length, where `contigs` gives one. An interval that
    /// starts at or past that length is dropped, since it holds no base.
    pub fn resolved(&self, contigs: &[(String, Option<u64>)]) -> Self {
        let mut by_chrom = self.by_chrom.clone();
        for (chrom, intervals) in by_chrom.iter_mut() {
            let Some(length) = crate::options::contig_length(contigs, chrom) else { continue };
            for iv in intervals.iter_mut() {
                if iv.1 == crate::options::OPEN_END {
                    iv.1 = length;
                }
            }
            intervals.retain(|&(s, e)| s < e);
        }
        by_chrom.retain(|_, v| !v.is_empty());
        LocusSet { by_chrom }
    }

    /// Sort each contig's intervals and merge those that overlap or touch.
    fn merged(mut by_chrom: BTreeMap<String, Vec<(i64, i64)>>) -> Self {
        for intervals in by_chrom.values_mut() {
            intervals.sort_unstable();
            let mut merged: Vec<(i64, i64)> = Vec::with_capacity(intervals.len());
            for &(lo, hi) in intervals.iter() {
                match merged.last_mut() {
                    Some(last) if lo <= last.1 => last.1 = last.1.max(hi),
                    _ => merged.push((lo, hi)),
                }
            }
            *intervals = merged;
        }
        by_chrom.retain(|_, v| !v.is_empty());
        LocusSet { by_chrom }
    }

    /// The contigs the set names, by name.
    pub fn contigs(&self) -> impl Iterator<Item = &str> {
        self.by_chrom.keys().map(String::as_str)
    }

    /// Whether the set holds no locus: the predicate keeps no row.
    pub fn is_empty(&self) -> bool {
        self.by_chrom.is_empty()
    }

    /// The intervals of one contig, sorted and disjoint; empty when the set
    /// has none on it.
    pub fn intervals(&self, chrom: &str) -> &[(i64, i64)] {
        self.by_chrom.get(chrom).map_or(&[], |v| v.as_slice())
    }

    /// Whether `[start, end)` of `chrom` overlaps the set. A record of no
    /// length (`end <= start`) counts as the base at `start`.
    pub fn overlaps(&self, chrom: &str, start: i64, end: i64) -> bool {
        let end = end.max(start.saturating_add(1));
        let v = self.intervals(chrom);
        // The first interval that ends after `start`.
        let i = v.partition_point(|&(_, e)| e <= start);
        v.get(i).is_some_and(|&(s, _)| s < end)
    }

    /// Every locus, by contig name and then position. An interval that runs
    /// to the end of a contig of unknown length ends at `i64::MAX`.
    pub fn regions(&self) -> Vec<Region> {
        self.by_chrom.iter().flat_map(|(c, v)| v.iter().map(move |&(s, e)| Region::locus(c, s, e))).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use Cmp::*;
    use LocusPredicate::*;

    fn contigs() -> Vec<(String, Option<u64>)> {
        vec![("chr1".into(), Some(1000)), ("chr2".into(), Some(500)), ("chrU".into(), None)]
    }

    fn loci(p: &LocusPredicate) -> Option<Vec<Region>> {
        p.loci(Some(&contigs()[..]), false).map(|s| s.regions())
    }

    #[test]
    fn no_bound_does_not_narrow() {
        assert_eq!(loci(&Any), None);
        assert_eq!(loci(&Or(vec![Chrom(vec!["chr1".into()]), Any])), None);
    }

    #[test]
    fn a_contradiction_keeps_nothing() {
        assert_eq!(loci(&Never), Some(vec![]));
        assert_eq!(loci(&And(vec![Start(Ge, 100), Start(Lt, 50)])), Some(vec![]));
        assert_eq!(loci(&And(vec![Chrom(vec!["chr1".into()]), Chrom(vec!["chr2".into()])])), Some(vec![]));
    }

    #[test]
    fn chrom_and_bounds_make_a_region() {
        let p = And(vec![Chrom(vec!["chr1".into()]), Start(Lt, 600), End(Gt, 200)]);
        assert_eq!(loci(&p), Some(vec![Region::locus("chr1", 200, 600)]));
    }

    #[test]
    fn a_bound_without_a_contig_applies_to_every_contig() {
        let p = Start(Ge, 800);
        assert_eq!(loci(&p), Some(vec![Region::locus("chr1", 800, 1000), Region::locus("chrU", 800, i64::MAX)]));
    }

    #[test]
    fn inclusive_bounds_and_equality() {
        let c1 = || Chrom(vec!["chr1".into()]);
        assert_eq!(loci(&And(vec![c1(), Start(Le, 10)])), Some(vec![Region::locus("chr1", 0, 11)]));
        assert_eq!(loci(&And(vec![c1(), Start(Eq, 10)])), Some(vec![Region::locus("chr1", 10, 11)]));
        assert_eq!(loci(&And(vec![c1(), End(Ge, 10)])), Some(vec![Region::locus("chr1", 9, 1000)]));
        assert_eq!(loci(&And(vec![c1(), End(Le, 10)])), Some(vec![Region::locus("chr1", 0, 11)]));
    }

    #[test]
    fn bounds_on_start_and_end_that_do_not_meet() {
        // A record with start <= 100 and end >= 200 spans [100, 200), so it
        // holds the base at 100.
        let p = And(vec![Chrom(vec!["chr1".into()]), Start(Le, 100), End(Ge, 200)]);
        assert_eq!(loci(&p), Some(vec![Region::locus("chr1", 100, 101)]));
        let p = And(vec![Start(Lt, 300), End(Gt, 400)]);
        assert_eq!(loci(&p), Some(vec![Region::locus("chr1", 299, 300), Region::locus("chr2", 299, 300), Region::locus("chrU", 299, 300)]));
        // Bounds that meet give the region between them.
        let p = And(vec![Chrom(vec!["chr1".into()]), Start(Le, 100), End(Ge, 50)]);
        assert_eq!(loci(&p), Some(vec![Region::locus("chr1", 49, 101)]));
        // A start past the end is still a contradiction.
        assert_eq!(loci(&And(vec![Start(Ge, 300), End(Lt, 200)])), Some(vec![]));
    }

    #[test]
    fn a_record_may_end_past_its_contig_length() {
        let c2 = || Chrom(vec!["chr2".into()]);
        assert_eq!(loci(&And(vec![c2(), End(Gt, 700)])), Some(vec![Region::locus("chr2", 499, 500)]));
        assert_eq!(loci(&And(vec![c2(), End(Ge, 300), End(Lt, 900)])), Some(vec![Region::locus("chr2", 299, 500)]));
        // No record starts past the contig length.
        assert_eq!(loci(&And(vec![c2(), Start(Ge, 500)])), Some(vec![]));
    }

    #[test]
    fn an_incomplete_contig_list_narrows_only_to_nothing() {
        let p = And(vec![Chrom(vec!["chrZ".into()]), Start(Lt, 100)]);
        assert_eq!(p.loci(None, false), None);
        assert_eq!(Start(Ge, 800).loci(None, false), None);
        assert_eq!(Never.loci(None, false), Some(LocusSet::default()));
        assert_eq!(And(vec![Start(Ge, 100), Start(Lt, 50)]).loci(None, false), Some(LocusSet::default()));
    }

    #[test]
    fn a_one_based_start_is_moved_to_zero_based() {
        let p = And(vec![Chrom(vec!["chr1".into()]), Start(Ge, 101), Start(Le, 200)]);
        assert_eq!(p.loci(Some(&contigs()[..]), true).unwrap().regions(), vec![Region::locus("chr1", 100, 200)]);
    }

    #[test]
    fn or_merges_overlapping_intervals() {
        let c1 = || Chrom(vec!["chr1".into()]);
        let p = Or(vec![And(vec![c1(), Start(Lt, 100)]), And(vec![c1(), Start(Ge, 50), Start(Lt, 200)]), And(vec![c1(), Start(Ge, 500), Start(Lt, 600)])]);
        assert_eq!(loci(&p), Some(vec![Region::locus("chr1", 0, 200), Region::locus("chr1", 500, 600)]));
    }

    #[test]
    fn an_unknown_contig_holds_nothing() {
        assert_eq!(loci(&Chrom(vec!["chrZ".into()])), Some(vec![]));
    }

    #[test]
    fn too_many_terms_do_not_narrow() {
        let chroms = Or((0..20).map(|i| Chrom(vec![format!("c{i}")])).collect());
        let starts = Or((0..20).map(|i| Start(Eq, i)).collect());
        let p = And(vec![chroms, starts]);
        assert_eq!(loci(&p), None);
    }

    #[test]
    fn resolved_replaces_an_open_end_by_a_known_length() {
        use crate::options::OPEN_END;
        let set = LocusSet::from_open_intervals([("chr1".into(), 10, None), ("chrU".into(), 0, None), ("chrZ".into(), 5, None), ("chr2".into(), 600, None), ("chr2".into(), 0, Some(10))]).unwrap();
        let r = set.resolved(&contigs());
        assert_eq!(r.intervals("chr1"), &[(10, 1000)]);
        assert_eq!(r.intervals("chrU"), &[(0, OPEN_END)]);
        assert_eq!(r.intervals("chrZ"), &[(5, OPEN_END)]);
        // A start past the contig's length holds no base.
        assert_eq!(r.intervals("chr2"), &[(0, 10)]);
    }

    #[test]
    fn open_intervals_are_checked() {
        assert!(LocusSet::from_open_intervals([("c".into(), -1, Some(5))]).is_err());
        assert!(LocusSet::from_open_intervals([("c".into(), 9, Some(5))]).is_err());
        assert!(LocusSet::from_open_intervals([("c".into(), 5, Some(5))]).unwrap().is_empty());
    }

    #[test]
    fn overlap() {
        let a = LocusSet::from_intervals([("c1".into(), 10, 20), ("c1".into(), 30, 40)]);
        assert!(a.overlaps("c1", 5, 11) && a.overlaps("c1", 19, 31) && a.overlaps("c1", 35, 35));
        assert!(!a.overlaps("c1", 20, 30) && !a.overlaps("c1", 0, 10) && !a.overlaps("c2", 10, 20));
    }
}
