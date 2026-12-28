//! Member aggregates over one zone.
//!
//! The work is by member, not by bin. Each member is placed on the bins it
//! overlaps, a run of bins found from its ends alone, so an empty bin costs
//! no more than its place in the output:
//!
//! - `count` adds 1 at the first bin of the run and takes 1 away after the
//!   last; a running sum gives every bin. Its cost does not grow with depth.
//! - `sum` does the same with the member's value when that is exact, which
//!   is when every value is an integer and their magnitudes add up to
//!   less than 2^53. Otherwise subtracting a value would leave a rounding residue
//!   (or `inf - inf`), so each value is added to each bin of its run, in
//!   member order.
//! - `bases_covered` joins the members into their union first. Its runs are
//!   disjoint, so they visit a bin more than once only where they share it.

use super::*;

/// Beyond this magnitude, not every integer is an `f64`. A total that reaches
/// it does so after rounding too, so `total < EXACT` is a safe test.
const EXACT: f64 = (1u64 << 53) as f64;

/// Append the aggregates of `zone`'s bins, in genomic order, to `leaves`.
/// `sum_cols` has the column that each `sum` reduces. `over` is scratch.
pub(super) fn rasterize_zone(
    core: &GridCore,
    zone: &Zone,
    members: &Members,
    aggregates: &[(String, MemberAgg, Option<usize>)],
    sum_cols: &[Option<&[Option<f64>]>],
    leaves: &mut [&mut OutColumn],
    over: &mut Vec<Member>,
) {
    let n = core.n_bins(zone);
    over.clear();
    // The bins of an empty zone are empty.
    if n > 0 && zone.start < zone.end {
        members.overlapping_into(zone.start, zone.end, over);
    }
    for m in over.iter_mut() {
        (m.start, m.end) = (m.start.max(zone.start), m.end.min(zone.end));
    }
    // The run of bins that each member overlaps.
    let mut spans: Vec<(usize, usize)> = Vec::new();
    if aggregates.iter().any(|(_, a, _)| *a != MemberAgg::BasesCovered) {
        spans.extend(over.iter().map(|m| core.bins_overlapping(zone, m.start, m.end)));
    }
    for (((_, agg, _), col), leaf) in aggregates.iter().zip(sum_cols).zip(leaves.iter_mut()) {
        match agg {
            MemberAgg::Count => deltas(leaf.grow_ints(n), spans.iter().map(|&s| (s, 1))),
            MemberAgg::BasesCovered => cover(core, zone, over, leaf.grow_ints(n)),
            MemberAgg::Sum => sum(col.expect("sum has a column"), over, &spans, leaf.grow_floats(n)),
        }
    }
}

/// Add each value to every bin of its span, by a running sum of its changes.
/// `out` starts at 0.
fn deltas<T: Copy + Default + std::ops::AddAssign + std::ops::SubAssign>(out: &mut [T], spans: impl Iterator<Item = ((usize, usize), T)>) {
    for ((first, end), v) in spans {
        out[first] += v;
        if let Some(x) = out.get_mut(end) {
            *x -= v;
        }
    }
    let mut run = T::default();
    for x in out {
        run += *x;
        *x = run;
    }
}

/// The bases of each bin that some member covers. `over` is in start order.
fn cover(core: &GridCore, zone: &Zone, over: &[Member], out: &mut [i64]) {
    let mut i = 0;
    while i < over.len() {
        let (start, mut end) = (over[i].start, over[i].end);
        i += 1;
        while i < over.len() && over[i].start <= end {
            end = end.max(over[i].end);
            i += 1;
        }
        let (first, stop) = core.bins_overlapping(zone, start, end);
        if core.cut == Cut::BinSize(1) {
            out[first..stop].fill(1);
            continue;
        }
        for (k, x) in (first..stop).zip(&mut out[first..stop]) {
            let (a, b) = core.bin(zone, k);
            // A zero-width bin is read as its first base.
            *x += end.min(b.max(a + 1)) - start.max(a);
        }
    }
}

/// `sum`: null and NaN skipped; NaN when every member is NaN.
fn sum(vals: &[Option<f64>], over: &[Member], spans: &[(usize, usize)], out: &mut [f64]) {
    let values = || over.iter().zip(spans).filter_map(|(m, &s)| vals[m.row].map(|v| (s, v)));
    let numbers = || values().filter(|(_, v)| !v.is_nan());
    let (mut total, mut whole, mut any_nan) = (0.0, true, false);
    for (_, v) in values() {
        if v.is_nan() {
            any_nan = true;
        } else {
            total += v.abs();
            // False for an infinity, whose fraction is NaN.
            whole &= v.fract() == 0.0;
        }
    }
    if whole && total < EXACT {
        deltas(out, numbers());
    } else {
        for ((first, end), v) in numbers() {
            for x in &mut out[first..end] {
                *x += v;
            }
        }
    }
    if any_nan {
        let (mut nans, mut others) = (vec![0i64; out.len()], vec![0i64; out.len()]);
        deltas(&mut nans, values().filter(|(_, v)| v.is_nan()).map(|(s, _)| (s, 1)));
        deltas(&mut others, numbers().map(|(s, _)| (s, 1)));
        for ((x, nan), other) in out.iter_mut().zip(nans).zip(others) {
            if nan > 0 && other == 0 {
                *x = f64::NAN;
            }
        }
    }
}
