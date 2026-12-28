//! The driver shared by every operation: the plan, the output schema, and
//! the loop over zones and bins.

use super::*;

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Mode {
    Rasterize,
    Resample,
    Summaries,
}

/// One track of a resample: its output name and the value column it reads.
pub(super) struct Track {
    pub(super) name: String,
    pub(super) col: usize,
}

pub(super) struct Plan {
    /// Rasterize: (output name, aggregate, target column index).
    pub(super) aggregates: Vec<(String, MemberAgg, Option<usize>)>,
    /// Resample and merge: statistics and tracks.
    pub(super) stats: Vec<Stat>,
    pub(super) tracks: Vec<Track>,
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum MemberAgg {
    Count,
    BasesCovered,
    Sum,
}

pub(super) struct SummaryCols {
    pub(super) bases_covered: Vec<Option<i64>>,
    pub(super) nan_count: Option<Vec<Option<i64>>>,
    pub(super) sum: Vec<Option<f64>>,
    pub(super) sum_squares: Vec<Option<f64>>,
    pub(super) min: Vec<Option<f64>>,
    pub(super) max: Vec<Option<f64>>,
}

/// The plan of a call, from the request and the input's schema alone.
pub(super) fn plan(input: &Schema, req: &Request, mode: Mode) -> Result<Plan> {
    let idx = |name: &str| input.index_of(name).map_err(|_| Error::InvalidInput(format!("the input has no column {name:?}")));
    let mut p = Plan { aggregates: Vec::new(), stats: Vec::new(), tracks: Vec::new() };
    if mode != Mode::Summaries && req.exact.is_some() {
        let op = if mode == Mode::Rasterize { "rasterize" } else { "resample" };
        return Err(Error::InvalidInput(format!("{op} takes no exact; it is resample_summaries's")));
    }
    match mode {
        Mode::Rasterize => {
            if req.signal.is_some() || req.statistics.is_some() {
                return Err(Error::InvalidInput("rasterize takes aggregates; signal and statistics are resample's".into()));
            }
            let aggs = req.aggregates.as_ref().filter(|a| !a.is_empty()).ok_or_else(|| Error::InvalidInput("no aggregates requested".into()))?;
            for (i, a) in aggs.iter().enumerate() {
                let (name, column, alias) = match a {
                    AggSpec::Name(n) => (n.as_str(), None, None),
                    AggSpec::Full { name, column, alias } => (name.as_str(), column.as_deref(), alias.as_deref()),
                };
                let agg = match name {
                    "count" => MemberAgg::Count,
                    "bases_covered" => MemberAgg::BasesCovered,
                    "sum" => MemberAgg::Sum,
                    other => return Err(Error::InvalidInput(format!("aggregates[{i}]: unknown aggregate {other:?}; the aggregates are count, bases_covered and sum"))),
                };
                let target = match (agg, column) {
                    (MemberAgg::Sum, Some(c)) => Some(idx(c)?),
                    (MemberAgg::Sum, None) => return Err(Error::InvalidInput(format!("aggregates[{i}]: sum needs a column to sum"))),
                    (_, Some(_)) => return Err(Error::InvalidInput(format!("aggregates[{i}]: {name} takes no column"))),
                    (_, None) => None,
                };
                let out = alias.unwrap_or(name).to_string();
                if p.aggregates.iter().any(|(n, _, _)| *n == out) {
                    return Err(Error::InvalidInput(format!("aggregates[{i}]: two aggregates are named {out:?}; give one an `as`")));
                }
                p.aggregates.push((out, agg, target));
            }
        }
        Mode::Resample | Mode::Summaries => {
            if req.aggregates.is_some() {
                return Err(Error::InvalidInput("aggregates are rasterize's; resample takes signal and statistics".into()));
            }
            p.stats = parse_stats(req.statistics.as_deref().ok_or_else(|| Error::InvalidInput("no statistics requested".into()))?)?;
            if mode == Mode::Summaries {
                if req.signal.is_some() || p.stats.contains(&Stat::Value) {
                    return Err(Error::InvalidInput("resample_summaries reads the summary columns; it takes no signal and offers no `value`".into()));
                }
                for n in SUMMARY_COLUMNS {
                    if input.index_of(n).is_err() {
                        return Err(Error::InvalidInput(format!("the summary table has no column {n:?}")));
                    }
                }
                p.tracks.push(Track { name: String::new(), col: 0 });
            } else {
                let values = req.signal.clone().unwrap_or_default();
                if values.is_empty() {
                    return Err(Error::InvalidInput("resample needs the value columns named: give signal".into()));
                }
                for v in &values {
                    let i = idx(v)?;
                    p.tracks.push(Track { name: v.clone(), col: i });
                }
                let mut seen = std::collections::HashSet::new();
                for t in &p.tracks {
                    if !seen.insert(t.name.clone()) {
                        return Err(Error::InvalidInput(format!("two tracks are named {:?}", t.name)));
                    }
                }
            }
        }
    }
    Ok(p)
}

/// The columns a summary table must have; `nan_count` may be absent.
const SUMMARY_COLUMNS: [&str; 5] = ["bases_covered", "sum", "sum_squares", "min", "max"];

fn summary_cols(input: &RecordBatch) -> Result<SummaryCols> {
    let need = |n: &str| column(input, n, "summary table");
    Ok(SummaryCols {
        bases_covered: ints(need("bases_covered")?, "bases_covered")?,
        nan_count: input.column_by_name("nan_count").map(|a| ints(a, "nan_count")).transpose()?,
        sum: floats(need("sum")?, "sum")?,
        sum_squares: floats(need("sum_squares")?, "sum_squares")?,
        min: floats(need("min")?, "min")?,
        max: floats(need("max")?, "max")?,
    })
}

/// The output's statistic columns, empty.
fn new_tops(p: &Plan, mode: Mode) -> Result<Vec<OutTop>> {
    let multi_track = p.tracks.len() > 1;
    let mut tops: Vec<OutTop> = Vec::new();
    match mode {
        Mode::Rasterize => {
            for (name, agg, _) in &p.aggregates {
                tops.push(OutTop::Leaf(match agg {
                    MemberAgg::Count | MemberAgg::BasesCovered => OutColumn::new_ints(name),
                    MemberAgg::Sum => OutColumn::new_floats(name),
                }));
            }
        }
        Mode::Resample | Mode::Summaries => {
            for t in &p.tracks {
                let leaves: Vec<OutColumn> = p
                    .stats
                    .iter()
                    .map(|s| match s {
                        Stat::Value => OutColumn { name: if multi_track { "value".into() } else { t.name.clone() }, leaf: Leaf::Gather(Vec::new()), source: Some(t.col) },
                        s if s.integer() => OutColumn::new_int(s.name()),
                        s => OutColumn::new_float(s.name()),
                    })
                    .collect();
                if multi_track {
                    tops.push(OutTop::Struct { name: t.name.clone(), fields: leaves });
                } else {
                    tops.extend(leaves.into_iter().map(OutTop::Leaf));
                }
            }
        }
    }
    let names: Vec<&str> = tops.iter().map(|t| match t { OutTop::Leaf(c) => c.name.as_str(), OutTop::Struct { name, .. } => name.as_str() }).collect();
    for (i, n) in names.iter().enumerate() {
        if names[..i].contains(n) {
            return Err(Error::InvalidInput(format!("two output columns are named {n:?}")));
        }
    }
    Ok(tops)
}

/// The schema of every output of `mode` over `grid` on an input of schema
/// `input`. It reads no row, so an empty input has the same output schema
/// as any other input of its schema. `run` builds every output on it.
pub(super) fn output_schema(input: &Schema, grid: &Grid, req: &Request, mode: Mode) -> Result<SchemaRef> {
    let p = plan(input, req, mode)?;
    schema_of(input, grid, &new_tops(&p, mode)?)
}

/// A row the output emits: a zone and the number of its cells.
pub(super) struct OutRow {
    pub(super) zone: usize,
    /// The row's cells are computed in genomic order, then reversed.
    pub(super) reversed: bool,
    pub(super) n_cells: usize,
}

/// One row per zone, in zone order. A `-` zone of an oriented grid is
/// reversed in either layout.
pub(super) fn out_rows(core: &GridCore) -> Vec<OutRow> {
    core.zones.iter().enumerate().map(|(z, zone)| OutRow { zone: z, reversed: core.reversed(zone), n_cells: core.n_bins(zone) }).collect()
}

pub(super) fn run(input: &RecordBatch, grid: &Grid, req: &Request, mode: Mode) -> Result<(RecordBatch, Report)> {
    crate::columns::require_canonical(input, "input")?;
    let core = &*grid.core;
    let contigs = &core.contigs;
    let input_schema = input.schema();
    let p = plan(&input_schema, req, mode)?;
    let mut tops = new_tops(&p, mode)?;
    let schema = schema_of(&input_schema, grid, &tops)?;
    let summary = if mode == Mode::Summaries { Some(summary_cols(input)?) } else { None };
    let inp = decode_input(input, contigs, core.contigs_given)?;
    if mode == Mode::Resample {
        // Only an overlap that the grid's bins read is an error, so
        // every split of the grid into groups finds the same overlaps.
        let regions = core.regions_of(0..core.zones.len());
        for (c, m) in inp.contigs.iter().enumerate() {
            if let Some((a, b)) = m.overlap_in(&regions[c]) {
                return Err(Error::InvalidInput(format!("the input is not a raster: rows {} and {} overlap on {}; rasterize it first", a.row, b.row, contigs[c].0)));
            }
        }
    }

    let rows = out_rows(core);

    // Each value or target column decoded once.
    let mut decoded: HashMap<usize, Vec<Option<f64>>> = HashMap::new();
    for (_, _, t) in &p.aggregates {
        if let Some(t) = t {
            decoded.entry(*t).or_insert(floats(input.column(*t), "sum's column")?);
        }
    }
    if mode == Mode::Resample {
        for t in &p.tracks {
            if let std::collections::hash_map::Entry::Vacant(e) = decoded.entry(t.col) {
                e.insert(floats(input.column(t.col), "value column")?);
            }
        }
    }

    // Compute every kept cell. The output leaves, the tracks' value
    // columns and the scratch buffers are resolved once, outside the loop.
    let n_stats = p.stats.len();
    let wants_value = p.stats.contains(&Stat::Value);
    let track_cols: Vec<&[Option<f64>]> = p.tracks.iter().map(|t| match mode {
        Mode::Resample => decoded[&t.col].as_slice(),
        _ => &[][..],
    }).collect();
    let sum_cols: Vec<Option<&[Option<f64>]>> = p.aggregates.iter().map(|(_, _, t)| t.map(|t| decoded[&t].as_slice())).collect();
    let mut leaves: Vec<&mut OutColumn> = leaves_mut_all(&mut tops);
    let mut over: Vec<Member> = Vec::new();
    let mut active: Vec<Member> = Vec::new();
    let mut per_track: Vec<(Summary, Option<(usize, u64)>)> = Vec::with_capacity(p.tracks.len());
    // A slice (only `value`, one base per cell, every cell kept) needs no
    // per-cell work: each run fills the cells it covers.
    let exact = req.exact.unwrap_or(false);
    let fast_slice = mode == Mode::Resample && core.cut == Cut::BinSize(1) && p.stats == [Stat::Value];
    let mut fill: Vec<Option<(usize, u64)>> = Vec::new();
    for row in &rows {
        let zone = &core.zones[row.zone];
        let members = &inp.contigs[zone.contig];
        if mode == Mode::Rasterize {
            let row_start = leaves.first().map_or(0, |c| c.len());
            rasterize_zone(core, zone, members, &p.aggregates, &sum_cols, &mut leaves, &mut over);
            if row.reversed {
                for c in leaves.iter_mut() {
                    c.reverse_from(row_start);
                }
            }
            continue;
        }
        if fast_slice {
            let n = (zone.end - zone.start).max(0) as usize;
            over.clear();
            if n > 0 {
                members.overlapping_into(zone.start, zone.end, &mut over);
            }
            for (ti, (t, vals)) in p.tracks.iter().zip(&track_cols).enumerate() {
                let source = t.col;
                fill.clear();
                fill.resize(n, None);
                for m in &over {
                    if vals[m.row].is_none() {
                        continue;
                    }
                    let (lo, hi) = (m.start.max(zone.start) - zone.start, m.end.min(zone.end) - zone.start);
                    for x in &mut fill[lo as usize..hi as usize] {
                        *x = Some((source, m.row as u64));
                    }
                }
                if row.reversed {
                    fill.reverse();
                }
                for &f in &fill {
                    leaves[ti].push_row(f);
                }
            }
            continue;
        }
        let row_start = leaves.first().map_or(0, |c| c.len());
        // A zero-width cell is read as its first base, but the
        // cells of an empty zone are empty.
        let empty_zone = zone.start == zone.end;
        // The members overlapping each cell, by a sweep over the row's
        // cells in genomic order: one lookup seeds it, then members enter
        // as cells pass their starts and leave as cells pass their ends.
        let mut seeded = false;
        let mut next = 0usize;
        active.clear();
        // A bin outside the contig, wholly or in part, is computed like any
        // other: members are cut to the contig, so its outside bases are
        // uncovered.
        for (a, b) in core.bins_of(zone) {
            let (ra, rb) = if a == b && !empty_zone { (a, a + 1) } else { (a, b) };
            // The bins of an empty zone have no width; they are read as
            // width 1, so that they are ordinary empty bins.
            let width = (rb - ra).max(1);
            over.clear();
            if ra < rb {
                if !seeded {
                    members.overlapping_into(ra, rb, &mut active);
                    next = members.members.partition_point(|m| m.start < rb);
                    seeded = true;
                } else {
                    while next < members.members.len() && members.members[next].start < rb {
                        active.push(members.members[next]);
                        next += 1;
                    }
                    active.retain(|m| m.end > ra);
                }
                over.extend(active.iter().filter(|m| m.start < rb));
            }
            match mode {
                Mode::Rasterize => unreachable!("rasterized above"),
                Mode::Summaries => {
                    let cols = summary.as_ref().unwrap();
                    let mut s = Summary::new();
                    // The weighted parts of the input cells that cross this
                    // cell: bases covered, NaN bases, sum and sum of squares.
                    let mut split: Option<(f64, f64, f64, f64)> = None;
                    for m in &over {
                        let rec = Summary {
                            bases_covered: cols.bases_covered[m.row].unwrap_or(0),
                            nan_count: cols.nan_count.as_ref().and_then(|v| v[m.row]),
                            sum: cols.sum[m.row].unwrap_or(0.0),
                            sum_squares: cols.sum_squares[m.row].unwrap_or(0.0),
                            min: cols.min[m.row],
                            max: cols.max[m.row],
                        };
                        if m.start < ra || m.end > rb {
                            if exact {
                                return Err(Error::Misaligned(format!("the input bin [{}, {}) crosses the edge of an output bin; use a grid whose bin edges fall on the input's bin edges, or leave exact false for the overlap-weighted merge", m.start, m.end)));
                            }
                            // A crossing cell overlaps [ra, rb) and reaches
                            // past it, so its width is at least 2.
                            let f = (m.end.min(rb) - m.start.max(ra)) as f64 / (m.end - m.start) as f64;
                            let w = split.get_or_insert((0.0, 0.0, 0.0, 0.0));
                            w.0 += rec.bases_covered as f64 * f;
                            w.1 += rec.nan_count.unwrap_or(0) as f64 * f;
                            w.2 += rec.sum * f;
                            w.3 += rec.sum_squares * f;
                            // Merging the record with its counts at 0 takes
                            // its min and max whole, and makes the cell's
                            // nan_count null if the record's is.
                            s.merge(&Summary { bases_covered: 0, nan_count: rec.nan_count.map(|_| 0), sum: 0.0, sum_squares: 0.0, ..rec });
                        } else {
                            s.merge(&rec);
                        }
                    }
                    if let Some((c, k, sum, sum_squares)) = split {
                        s.add_weighted(c, k, sum, sum_squares);
                    }
                    for (stat, c) in p.stats.iter().zip(leaves.iter_mut()) {
                        c.push(s.stat(*stat, width));
                    }
                }
                Mode::Resample => {
                    // A cell is empty when no run with a value covers any of it.
                    per_track.clear();
                    for (t, vals) in p.tracks.iter().zip(&track_cols) {
                        let source = t.col;
                        let mut s = Summary::new();
                        let mut covering: Option<(usize, u64)> = None;
                        let mut edge_inside = false;
                        for m in &over {
                            let Some(v) = vals[m.row] else { continue };
                            let len = m.end.min(rb) - m.start.max(ra);
                            s.add_run(v, len);
                            if m.start > ra || m.end < rb {
                                edge_inside = true;
                            } else {
                                covering = Some((source, m.row as u64));
                            }
                        }
                        if wants_value && edge_inside {
                            return Err(Error::InvalidInput(format!(
                                "`value` is undefined for the bin [{a}, {b}) of {}, because a run starts or ends inside it; use bins whose edges fall on the runs' edges",
                                contigs[zone.contig].0
                            )));
                        }
                        per_track.push((s, covering));
                    }
                    // Leaves are track-major: track `ti`'s statistic `si` is leaf `ti * n_stats + si`.
                    for (ti, (s, covering)) in per_track.iter().enumerate() {
                        for (si, stat) in p.stats.iter().enumerate() {
                            let c = &mut leaves[ti * n_stats + si];
                            if *stat == Stat::Value {
                                c.push_row(*covering);
                            } else {
                                c.push(s.stat(*stat, width));
                            }
                        }
                    }
                }
            }
        }
        if row.reversed {
            for c in leaves.iter_mut() {
                c.reverse_from(row_start);
            }
        }
    }
    drop(leaves);
    let report = inp.report;
    let batch = assemble(input, grid, schema, rows, tops)?;
    Ok((batch, report))
}

pub(super) fn leaves_mut(t: &mut OutTop) -> Vec<&mut OutColumn> {
    match t {
        OutTop::Leaf(c) => vec![c],
        OutTop::Struct { fields, .. } => fields.iter_mut().collect(),
    }
}

pub(super) fn leaves_mut_all(tops: &mut [OutTop]) -> Vec<&mut OutColumn> {
    tops.iter_mut().flat_map(leaves_mut).collect()
}
