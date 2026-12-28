//! The vocabulary every table speaks, in one place, so that hosts
//! deserialize it rather than translate it: what to select (`Select`), how
//! to label positions (`Coords`), where to read (`Region`), and the
//! `Table` trait that gives every format one `scan` signature. The field
//! names are the Python names; JavaScript sees them in camelCase. What a
//! format's declarations hold (`KeySpec`, `FieldSpec`, `BedSchema`, ...)
//! lives with the formats, in `declare`.

use std::sync::Arc;

use arrow_schema::{Schema, SchemaRef};
use serde::de::{self, Deserializer};
use serde::Deserialize;

use crate::scan::{Scan, ScanOptions};
use crate::{Error, Result};

/// `"*"` (everything that applies), `null` (nothing), these, or
/// `{"exclude": [...]}` (everything that applies but these). `true` and
/// `false` are aliases for `"*"` and `null`. For declared fields "everything
/// that applies" is what the source declares; for a catch-all it is every key
/// not declared.
///
/// For a keyed column (SAM tags, VCF INFO and genotypes, GFF attributes),
/// `null` or `false` leaves the column out, and an empty list keeps it as
/// a struct with no keys.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Select<T> {
    All,
    Omit,
    Some(Vec<T>),
    Except(Vec<String>),
}

impl<T> Default for Select<T> {
    fn default() -> Self {
        Self::Omit
    }
}

impl<T> Select<T> {
    pub fn is_omit(&self) -> bool {
        matches!(self, Self::Omit)
    }

    /// Whether anything is selected: a catch-all is offered.
    pub fn is_on(&self) -> bool {
        !self.is_omit()
    }
}

impl Select<String> {
    /// Whether a catch-all under this selection gathers `key`.
    /// The keys left out are dropped.
    pub fn admits(&self, key: &str) -> bool {
        match self {
            Self::All => true,
            Self::Omit => false,
            Self::Some(keys) => keys.iter().any(|k| k == key),
            Self::Except(keys) => !keys.iter().any(|k| k == key),
        }
    }
}

impl<'de, T: serde::de::DeserializeOwned> Deserialize<'de> for Select<T> {
    /// Read with a visitor, not an untagged enum, so that an error in one
    /// entry (a type a format cannot hold, say) is reported as itself, at
    /// its place in the list.
    fn deserialize<D: Deserializer<'de>>(d: D) -> std::result::Result<Self, D::Error> {
        struct V<T>(std::marker::PhantomData<T>);
        impl<'de, T: serde::de::DeserializeOwned> de::Visitor<'de> for V<T> {
            type Value = Select<T>;
            fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
                f.write_str("\"*\", null, true, false, a list or {\"exclude\": [...]}")
            }
            fn visit_unit<E: de::Error>(self) -> std::result::Result<Self::Value, E> {
                Ok(Select::Omit)
            }
            fn visit_none<E: de::Error>(self) -> std::result::Result<Self::Value, E> {
                Ok(Select::Omit)
            }
            fn visit_bool<E: de::Error>(self, v: bool) -> std::result::Result<Self::Value, E> {
                Ok(if v { Select::All } else { Select::Omit })
            }
            fn visit_str<E: de::Error>(self, v: &str) -> std::result::Result<Self::Value, E> {
                if v == "*" { Ok(Select::All) } else { Err(E::invalid_value(de::Unexpected::Str(v), &self)) }
            }
            fn visit_seq<A: de::SeqAccess<'de>>(self, mut seq: A) -> std::result::Result<Self::Value, A::Error> {
                let mut items = Vec::new();
                while let Some(item) = seq.next_element::<T>()? {
                    items.push(item);
                }
                Ok(Select::Some(items))
            }
            fn visit_map<A: de::MapAccess<'de>>(self, mut map: A) -> std::result::Result<Self::Value, A::Error> {
                let mut names = None;
                while let Some(key) = map.next_key::<String>()? {
                    if key != "exclude" || names.is_some() {
                        return Err(de::Error::custom(format!("expected {{\"exclude\": [...]}}, got the key {key:?}")));
                    }
                    names = Some(map.next_value::<Vec<String>>()?);
                }
                names.map(Select::Except).ok_or_else(|| de::Error::custom("expected {\"exclude\": [...]}, got {}"))
            }
        }
        d.deserialize_any(V(std::marker::PhantomData))
    }
}


/// The coordinate convention of the output.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Coords {
    /// 0-based half-open, the canonical form; unlabeled.
    #[default]
    ZeroBased,
    /// 1-based output, labeled `composeq:base = "1"` on `start` and `pos`.
    OneBased,
}

impl<'de> Deserialize<'de> for Coords {
    fn deserialize<D: Deserializer<'de>>(d: D) -> std::result::Result<Self, D::Error> {
        match String::deserialize(d)?.as_str() {
            "01" => Ok(Self::ZeroBased),
            "11" => Ok(Self::OneBased),
            other => Err(de::Error::custom(format!("coords must be \"01\" or \"11\", not {other:?}"))),
        }
    }
}

/// The position columns of a schema whose only start is the locus
/// `start`: GFF, VCF and the generic text table. Their other columns are
/// never shifted, whatever their names.
pub const LOCUS_START: &[&str] = &["start"];

impl Coords {
    /// The schema as this convention emits it: under 1-based output, the
    /// named columns labeled `composeq:base = "1"`. The
    /// caller names the columns its schema defines as a start or a
    /// single position. No other column is labeled, whatever its name.
    pub fn label(self, schema: &SchemaRef, positions: &[&str]) -> SchemaRef {
        match self {
            Self::ZeroBased => schema.clone(),
            Self::OneBased => Arc::new(crate::adapt::one_based_schema(schema, positions)),
        }
    }

    /// The scan in this convention: under 1-based output, its batches with
    /// the named columns one greater and labeled. An `end` is the same
    /// number in both conventions and is never named.
    pub fn apply(self, scan: Box<dyn Scan>, positions: &[&str]) -> Box<dyn Scan> {
        match self {
            Self::ZeroBased => scan,
            Self::OneBased => crate::adapt::one_based(scan, positions),
        }
    }
}


/// Where a scan reads.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Region {
    /// The records overlapping `[start, end)` of `chrom`, 0-based half-open.
    Locus { chrom: String, start: i64, end: i64 },
    /// The unplaced unmapped records of an alignment file.
    Unplaced,
    /// Every record, in file order.
    All,
}

/// The end of a locus that runs to the end of its contig. A table reads
/// it as the contig's end; [`Region::resolved`] replaces it by the
/// contig's length where the table knows it.
pub const OPEN_END: i64 = i64::MAX;

const REGION_FORMS: &str = "expected \"chrom\", \"chrom:start\" or \"chrom:start-end\"";

impl Region {
    pub fn locus(chrom: &str, start: i64, end: i64) -> Self {
        Self::Locus { chrom: chrom.to_string(), start, end }
    }

    /// A region string: `"chrom"`, `"chrom:start"` or `"chrom:start-end"`,
    /// 1-based and closed as samtools reads it, with commas allowed in the
    /// numbers. The start is at least 1, and the end is at least the start.
    /// Without an end, the locus runs to the end of the contig
    /// ([`OPEN_END`]). The text is split at its first `:`, and is never
    /// checked against a header: a contig name that contains `:` must be
    /// given as a `(chrom, start, end)` interval.
    pub fn parse(text: &str) -> Result<Region> {
        let not_a_region = |why: &str| Error::InvalidInput(format!("not a region: {text:?}; {why}"));
        let bad = |why: &str| Error::InvalidInput(format!("bad region {text:?}: {why}"));
        let (chrom, rest) = match text.split_once(':') {
            Some((c, r)) => (c, Some(r)),
            None => (text, None),
        };
        if chrom.is_empty() || chrom == "*" {
            return Err(not_a_region(REGION_FORMS));
        }
        let Some(rest) = rest else {
            return Ok(Region::locus(chrom, 0, OPEN_END));
        };
        if rest.contains(':') {
            return Err(not_a_region("a contig name that contains \":\" must be given as a (chrom, start, end) tuple"));
        }
        let number = |s: &str| -> Result<i64> {
            let digits: String = s.chars().filter(|&c| c != ',').collect();
            if digits.is_empty() || !s.chars().all(|c| c.is_ascii_digit() || c == ',') {
                return Err(not_a_region(REGION_FORMS));
            }
            digits.parse::<i64>().map_err(|_| bad("a position does not fit in a 64-bit integer"))
        };
        let (start, end) = match rest.split_once('-') {
            Some((s, e)) => (number(s)?, Some(number(e)?)),
            None => (number(rest)?, None),
        };
        if start < 1 {
            return Err(bad("the start is 1-based and must be at least 1"));
        }
        match end {
            Some(e) if e < start => Err(bad("the end must be at least the start")),
            Some(e) => Ok(Region::locus(chrom, start - 1, e)),
            None => Ok(Region::locus(chrom, start - 1, OPEN_END)),
        }
    }

    /// An interval: 0-based and half-open. The start is at least 0, and the
    /// end is at least the start, or `None` for the end of the contig
    /// ([`OPEN_END`]).
    pub fn interval(chrom: &str, start: i64, end: Option<i64>) -> Result<Region> {
        let bad = |why: &str| {
            let end = end.map_or_else(|| "None".to_string(), |e| e.to_string());
            Error::InvalidInput(format!("bad region ({chrom:?}, {start}, {end}): {why}"))
        };
        if start < 0 {
            return Err(bad("the start must be at least 0"));
        }
        match end {
            Some(e) if e < start => Err(bad("the end must be at least the start, or None")),
            Some(e) => Ok(Region::locus(chrom, start, e)),
            None => Ok(Region::locus(chrom, start, OPEN_END)),
        }
    }

    /// The region with an open end ([`OPEN_END`]) replaced by its contig's
    /// length, where `contigs` gives one. Any other region is unchanged.
    pub fn resolved(self, contigs: &[(String, Option<u64>)]) -> Region {
        match self {
            Region::Locus { chrom, start, end: OPEN_END } => {
                let end = contig_length(contigs, &chrom).unwrap_or(OPEN_END);
                Region::Locus { chrom, start, end }
            }
            other => other,
        }
    }

    /// The locus of a region, with a negative start clamped to zero, for
    /// the index-backed tables. `Unplaced` and `All` are an error here; a
    /// table that reads them does so before asking for the locus.
    pub fn indexed(&self) -> Result<(&str, u64, u64)> {
        match self {
            Self::Locus { chrom, start, end } => {
                if end < start {
                    return Err(Error::InvalidInput(format!("region end {end} is before start {start}")));
                }
                Ok((chrom, (*start).max(0) as u64, (*end).max(0) as u64))
            }
            Self::Unplaced => Err(Error::InvalidInput("this table cannot read the unplaced unmapped records".into())),
            Self::All => Err(Error::InvalidInput("this table cannot scan the whole file".into())),
        }
    }
}

/// [`Region::indexed`] of each interval of a [`Table::scan_union`].
pub fn indexed_union(chrom: &str, intervals: &[(i64, i64)]) -> Result<Vec<(u64, u64)>> {
    intervals.iter().map(|&(start, end)| Region::locus(chrom, start, end).indexed().map(|(_, start, end)| (start, end))).collect()
}

/// A source opened with its declaration: one `scan` signature for every
/// format. Tables are immutable and shared; every scan is its own state.
pub trait Table: Send + Sync {
    fn schema(&self) -> &SchemaRef;
    /// Every contig the table can name, with its length when the source
    /// gives one; `None` when it does not, never 0.
    fn contigs(&self) -> Vec<(String, Option<u64>)>;
    /// Whether every record lies on a contig that [`Table::contigs`]
    /// names. True only where the file guarantees it: the format stores
    /// each record's contig as an ID into a dictionary in the file, or an
    /// index, which is built from the records, is in use. A text header
    /// is not trusted. A table that cannot tell keeps this default, so a
    /// pushed-down filter reads the whole table rather than drop rows.
    fn contigs_complete(&self) -> bool {
        false
    }
    fn scan(&self, region: &Region, opts: &ScanOptions) -> Result<Box<dyn Scan>>;

    /// The format's own table type, for what depends on its options and
    /// has no place in this trait: a VCF table's samples, a CRAM table's
    /// reference windows.
    fn as_any(&self) -> &dyn std::any::Any;

    /// The compressed bytes a scan of `region` would read, estimated from
    /// the index alone, before anything is fetched: the size of the union
    /// of the byte ranges the index names for it. A host compares it with a
    /// budget to decide whether a region is worth reading. `None` when the
    /// table cannot tell without reading the file: a table without an
    /// index, a region other than a locus, or a format whose index is not
    /// held in memory (bbi, whose R-tree lives in the file) or whose cost
    /// is the region's length (FASTA).
    fn estimate_bytes(&self, region: &Region) -> Result<Option<u64>> {
        let _ = region;
        Ok(None)
    }

    /// At most `n` partitions of similar compressed size that together
    /// hold every record once, computed from the index alone (see
    /// [`crate::partition`]). With `within`, they hold every record that
    /// overlaps its loci, once. `None` when the table cannot split itself:
    /// a table without an index, a format not split yet, or a table whose
    /// index lives in the file (bbi), which splits through
    /// [`Table::plan_partitions`].
    fn partitions(&self, n: usize, within: Option<&crate::locus::LocusSet>) -> Result<Option<Vec<crate::partition::Partition>>> {
        let _ = (n, within);
        Ok(None)
    }

    /// [`Table::partitions`] for any table, including one whose index must
    /// be read from the file first. `source` holds the bytes the host has
    /// fetched for earlier answers. The answer is either the byte ranges to
    /// fetch before asking again, or the partitions. A table whose index is
    /// held in memory answers with its partitions at once.
    fn plan_partitions(&self, n: usize, within: Option<&crate::locus::LocusSet>, source: &crate::source::SparseBuffer) -> Result<crate::partition::PartitionPlan> {
        let _ = source;
        Ok(crate::partition::PartitionPlan::Done(self.partitions(n, within)?))
    }

    /// The scan of one part of a partition.
    fn scan_part(&self, part: &crate::partition::Part, opts: &ScanOptions) -> Result<Box<dyn Scan>> {
        crate::partition::scan_part(self, part, opts)
    }

    /// The scan of the records of `chrom` that overlap any of `intervals`,
    /// each once and in file order. The intervals are 0-based, half-open,
    /// sorted, disjoint and not empty.
    ///
    /// By default each interval is scanned on its own, one after another,
    /// so what two of them share is fetched and decoded twice. A format
    /// that can read them together overrides this.
    fn scan_union(&self, chrom: &str, intervals: &[(i64, i64)], opts: &ScanOptions) -> Result<Box<dyn Scan>> {
        crate::partition::scan_each(self, chrom, intervals, opts)
    }

    /// For a restricted table ([`crate::restrict::Restricted`]), the table
    /// it wraps and its declaration, so that planning reads the
    /// declaration.
    fn restriction(&self) -> Option<(&dyn Table, &crate::restrict::Declared)> {
        None
    }
}

/// A schema labeled with its `composeq:schema` identity.
pub fn schema_id(schema: Schema, id: &str) -> Schema {
    let mut metadata = schema.metadata().clone();
    metadata.insert("composeq:schema".to_string(), id.to_string());
    schema.with_metadata(metadata)
}


/// The length of `chrom` in `contigs`, as an `i64`, when it is known.
pub(crate) fn contig_length(contigs: &[(String, Option<u64>)], chrom: &str) -> Option<i64> {
    contigs.iter().find(|(name, _)| name == chrom).and_then(|(_, l)| *l).map(|l| i64::try_from(l).unwrap_or(OPEN_END))
}

/// `null` or `"all"` is every record; `"*"` the unplaced ones; a locus is
/// `[chrom, start, end]` or `{"chrom", "start", "end"}`, where a null end
/// runs to the end of the contig ([`OPEN_END`]). A region string such as
/// `chr1:1-100` is read by [`Region::parse`], not here.
impl<'de> serde::Deserialize<'de> for Region {
    fn deserialize<D: serde::Deserializer<'de>>(d: D) -> std::result::Result<Self, D::Error> {
        #[derive(serde::Deserialize)]
        #[serde(untagged)]
        enum Raw {
            Tuple(String, i64, Option<i64>),
            Object { chrom: String, start: i64, end: Option<i64> },
            Text(String),
        }
        Ok(match Option::<Raw>::deserialize(d)? {
            None => Region::All,
            Some(Raw::Text(s)) if s == "*" => Region::Unplaced,
            Some(Raw::Text(s)) if s == "all" => Region::All,
            Some(Raw::Text(s)) => return Err(serde::de::Error::custom(format!("a region is [chrom, start, end], \"*\" or null, not {s:?}"))),
            Some(Raw::Tuple(chrom, start, end)) | Some(Raw::Object { chrom, start, end }) => Region::Locus { chrom, start, end: end.unwrap_or(OPEN_END) },
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn parse(text: &str) -> Region {
        Region::parse(text).unwrap()
    }

    fn parse_err(text: &str) -> String {
        Region::parse(text).unwrap_err().to_string()
    }

    #[test]
    fn parse_reads_the_three_forms() {
        assert_eq!(parse("chr1"), Region::locus("chr1", 0, OPEN_END));
        assert_eq!(parse("chr1:10,001"), Region::locus("chr1", 10_000, OPEN_END));
        assert_eq!(parse("chr1:10,001-11,000"), Region::locus("chr1", 10_000, 11_000));
        assert_eq!(parse("chr1:1-1"), Region::locus("chr1", 0, 1));
        assert_eq!(parse("chr1:5-5"), Region::locus("chr1", 4, 5));
        assert_eq!(parse("HLA-A*01:01"), Region::locus("HLA-A*01", 0, OPEN_END));
    }

    #[test]
    fn parse_checks_the_positions() {
        assert!(parse_err("chr1:0-100").contains("at least 1"));
        assert!(parse_err("chr1:0").contains("at least 1"));
        assert!(parse_err("chr1:200-100").contains("the end must be at least the start"));
        assert!(parse_err("chr1:1-9223372036854775808").contains("64-bit"));
    }

    #[test]
    fn parse_refuses_what_is_not_a_region() {
        for text in ["", "*", ":1-5", "chr1:", "chr1:a-b", "chr1:1-", "chr1:-5", "chr1:1-2-3", "chr1:1 -2"] {
            assert!(parse_err(text).contains("not a region"), "{text:?}");
        }
        assert!(parse_err("HLA-A*01:01:01:01").contains("tuple"));
    }

    #[test]
    fn interval_checks_the_positions() {
        assert_eq!(Region::interval("c", 0, Some(10)).unwrap(), Region::locus("c", 0, 10));
        assert_eq!(Region::interval("c", 5, Some(5)).unwrap(), Region::locus("c", 5, 5));
        assert_eq!(Region::interval("c", 5, None).unwrap(), Region::locus("c", 5, OPEN_END));
        let e = Region::interval("c", -5, Some(10)).unwrap_err().to_string();
        assert!(e.contains(r#"("c", -5, 10)"#) && e.contains("at least 0"), "{e}");
        let e = Region::interval("c", 20, Some(10)).unwrap_err().to_string();
        assert!(e.contains("at least the start, or None"), "{e}");
    }

    #[test]
    fn resolved_uses_a_known_length() {
        let contigs = vec![("a".to_string(), Some(100)), ("b".to_string(), None)];
        assert_eq!(Region::locus("a", 5, OPEN_END).resolved(&contigs), Region::locus("a", 5, 100));
        assert_eq!(Region::locus("b", 5, OPEN_END).resolved(&contigs), Region::locus("b", 5, OPEN_END));
        assert_eq!(Region::locus("z", 5, OPEN_END).resolved(&contigs), Region::locus("z", 5, OPEN_END));
        assert_eq!(Region::locus("a", 5, 10).resolved(&contigs), Region::locus("a", 5, 10));
    }

    #[test]
    fn a_null_end_is_open() {
        let r: Region = serde_json::from_str(r#"["c", 5, null]"#).unwrap();
        assert_eq!(r, Region::locus("c", 5, OPEN_END));
        let r: Region = serde_json::from_str(r#"{"chrom": "c", "start": 5, "end": null}"#).unwrap();
        assert_eq!(r, Region::locus("c", 5, OPEN_END));
        let r: Region = serde_json::from_str(r#"["c", 5, 9]"#).unwrap();
        assert_eq!(r, Region::locus("c", 5, 9));
    }
}
