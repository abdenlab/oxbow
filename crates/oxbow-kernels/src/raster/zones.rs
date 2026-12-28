//! Zones: the rows of a zone table, checked once
//! when a grid is made.

use super::*;

/// `(name, length)` of each contig; a null length is unknown.
pub(super) type ContigList = Vec<(String, Option<u64>)>;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum ZoneStrand {
    Plus,
    Minus,
    Unknown,
}

#[derive(Debug, Clone)]
pub(super) struct Zone {
    /// The output's `zone_id`: the zone table's row, or the contig's
    /// position on a grid of the contigs.
    pub(super) id: usize,
    /// Into the grid's contig list.
    pub(super) contig: usize,
    pub(super) start: i64,
    pub(super) end: i64,
    pub(super) strand: ZoneStrand,
    /// Every edge, outer ones included, on an `edges` or disjoin grid.
    pub(super) edges: Option<Vec<i64>>,
}

/// The zones of a zone table, with the contig list they name: the zones'
/// `chrom` values in order of first appearance, each of unknown length.
/// Each error names the zone's row in the table.
pub(super) fn resolve_zones(t: &RecordBatch, cut: &Cut, orient: Option<&str>) -> Result<(Vec<Zone>, ContigList)> {
    let n = t.num_rows();
    let chroms = strings(column(t, "chrom", "zone table")?, "chrom")?;
    let edges = match cut {
        Cut::Edges(name) => Some(int_lists(column(t, name, "zone table")?, name)?),
        _ => None,
    };
    let starts = match t.column_by_name("start") {
        Some(a) => Some(ints(a, "start")?),
        None if edges.is_some() => None,
        None => return Err(Error::InvalidInput("the zone table has no column \"start\"".into())),
    };
    let ends = match t.column_by_name("end") {
        Some(a) => Some(ints(a, "end")?),
        None if edges.is_some() => None,
        None => return Err(Error::InvalidInput("the zone table has no column \"end\"".into())),
    };
    let strands = match orient {
        Some(name) => Some(strings(column(t, name, "zone table")?, name)?),
        None => None,
    };
    let mut contigs: Vec<(String, Option<u64>)> = Vec::new();
    let mut by_name: HashMap<String, usize> = HashMap::new();
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let chrom = chroms[i].as_deref().ok_or_else(|| Error::InvalidInput(format!("zone {i}: chrom is null")))?;
        let contig = match by_name.get(chrom) {
            Some(&c) => c,
            None => {
                by_name.insert(chrom.to_string(), contigs.len());
                contigs.push((chrom.to_string(), None));
                contigs.len() - 1
            }
        };
        let e = match &edges {
            Some(e) => {
                let e = e[i].clone().ok_or_else(|| Error::InvalidInput(format!("zone {i}: its edges are null")))?;
                if e.len() < 2 {
                    return Err(Error::InvalidInput(format!("zone {i}: explicit edges need at least two positions")));
                }
                if e.windows(2).any(|p| p[0] >= p[1]) {
                    return Err(Error::InvalidInput(format!("zone {i}: edges must be strictly increasing")));
                }
                Some(e)
            }
            None => None,
        };
        let start = match (starts.as_ref().map(|s| s[i]), &e) {
            (Some(Some(s)), Some(e)) if s != e[0] => return Err(Error::InvalidInput(format!("zone {i}: start {s} disagrees with the first edge {}", e[0]))),
            (Some(Some(s)), _) => s,
            (_, Some(e)) => e[0],
            _ => return Err(Error::InvalidInput(format!("zone {i}: start is null"))),
        };
        let end = match (ends.as_ref().map(|s| s[i]), &e) {
            (Some(Some(s)), Some(e)) if s != *e.last().unwrap() => return Err(Error::InvalidInput(format!("zone {i}: end {s} disagrees with the last edge {}", e.last().unwrap()))),
            (Some(Some(s)), _) => s,
            (_, Some(e)) => *e.last().unwrap(),
            _ => return Err(Error::InvalidInput(format!("zone {i}: end is null"))),
        };
        if end < start {
            return Err(Error::InvalidInput(format!("zone {i}: end {end} is before start {start}")));
        }
        // `+`, `-`, `?` or null. `.` is read as null, as
        // BED and GFF write it.
        let strand = match strands.as_ref().map(|s| s[i].as_deref()) {
            Some(Some("+")) => ZoneStrand::Plus,
            Some(Some("-")) => ZoneStrand::Minus,
            None | Some(None | Some("?" | ".")) => ZoneStrand::Unknown,
            Some(Some(other)) => return Err(Error::InvalidInput(format!("zone {i}: strand must be +, -, ?, . or null, not {other:?}"))),
        };
        // A zone is laid as given, whatever its contig's length: its bins
        // outside the contig are empty.
        out.push(Zone { id: i, contig, start, end, strand, edges: e });
    }
    Ok((out, contigs))
}

/// The contigs as zones, each `[0, length)`; every length must be known.
pub(super) fn contig_zones(contigs: &[(String, Option<u64>)]) -> Result<Vec<Zone>> {
    contigs
        .iter()
        .enumerate()
        .map(|(i, (name, len))| {
            let len = len.ok_or_else(|| Error::InvalidInput(format!("contig {name:?} has no known length, so it cannot be a zone; give its length, or a zone table")))?;
            Ok(Zone { id: i, contig: i, start: 0, end: len as i64, strand: ZoneStrand::Unknown, edges: None })
        })
        .collect()
}
