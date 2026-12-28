//! `rasterize` against its definition, computed one bin at a time, from every member.

use super::*;

/// A small generator (splitmix64), so that a failure names its seed.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
    /// In `[lo, hi)`.
    fn range(&mut self, lo: i64, hi: i64) -> i64 {
        lo + (self.next() % (hi - lo) as u64) as i64
    }
    fn pick<T: Copy>(&mut self, of: &[T]) -> T {
        of[self.range(0, of.len() as i64) as usize]
    }
}

const LENGTH: i64 = 60;

/// `count`, `bases_covered` and `sum` of the bin `[a, b)`, by their
/// definitions. `members` are in the kernel's order, by start, then end.
fn by_definition(members: &[(i64, i64, Option<f64>)], a: i64, b: i64, empty_zone: bool) -> (i64, i64, f64) {
    let b = if a == b && !empty_zone { a + 1 } else { b };
    // The bins of an empty zone have no base to share.
    let over: Vec<_> = members.iter().filter(|m| a < b && m.0 < b && m.1 > a).collect();
    let covered = (a..b).filter(|x| over.iter().any(|m| m.0 <= *x && *x < m.1)).count();
    let values: Vec<f64> = over.iter().filter_map(|m| m.2).collect();
    let numbers: Vec<f64> = values.iter().copied().filter(|v| !v.is_nan()).collect();
    let sum = if numbers.is_empty() && !values.is_empty() { f64::NAN } else { numbers.iter().fold(0.0, |s, v| s + v) };
    (over.len() as i64, covered as i64, sum)
}

/// The bits of a value, with one NaN.
fn bits(v: f64) -> u64 {
    if v.is_nan() { f64::NAN.to_bits() } else { v.to_bits() }
}

fn check(seed: u64) {
    let rng = &mut Rng(seed);
    let contigs = ["c", "d"];
    // Sums that subtract exactly, and ones that do not.
    let kind = rng.range(0, 4);
    let n = rng.pick(&[0, 1, 4, 12, 40]);
    let mut rows: Vec<(&str, i64, i64, Option<f64>)> = Vec::new();
    for _ in 0..n {
        let start = rng.range(-5, LENGTH + 5);
        let width = rng.pick(&[0, 1, 1, 3, 10, 50]);
        let v = match (kind, rng.range(0, 8)) {
            (_, 0) => None,
            (1.., 1) => Some(f64::NAN),
            (0 | 1, _) => Some(rng.range(-4, 5) as f64),
            (2, 2) => Some(rng.pick(&[f64::INFINITY, f64::NEG_INFINITY, 1e300, 9007199254740993.0])),
            (2, _) => Some(rng.range(-4, 5) as f64),
            _ => Some(rng.range(-1000, 1000) as f64 / 7.0),
        };
        rows.push((rng.pick(&contigs), start, start + width, v));
    }
    let input = RecordBatch::try_from_iter(vec![
        ("chrom", Arc::new(StringArray::from(rows.iter().map(|r| r.0).collect::<Vec<_>>())) as ArrayRef),
        ("start", Arc::new(Int64Array::from(rows.iter().map(|r| r.1).collect::<Vec<_>>())) as ArrayRef),
        ("end", Arc::new(Int64Array::from(rows.iter().map(|r| r.2).collect::<Vec<_>>())) as ArrayRef),
        ("v", Arc::new(Float64Array::from(rows.iter().map(|r| r.3).collect::<Vec<_>>())) as ArrayRef),
    ])
    .unwrap();

    // Zones that overlap, repeat, are empty, or pass either end of the contig.
    let mut zones: Vec<(&str, i64, i64, &str)> = Vec::new();
    for _ in 0..rng.range(1, 6) {
        let start = rng.range(-12, LENGTH + 12);
        zones.push((rng.pick(&contigs), start, start + rng.pick(&[0, 1, 2, 7, 24, 60, 90]), rng.pick(&["+", "-", "."])));
    }
    zones.push(zones[0]);
    let mut table: Vec<(&str, ArrayRef)> = vec![("chrom", Arc::new(StringArray::from(zones.iter().map(|z| z.0).collect::<Vec<_>>())))];
    let cut = rng.range(0, 4);
    if cut == 2 {
        // Edges need a base, so an empty zone gains one.
        let edges = zones.iter_mut().map(|z| {
            z.2 = z.2.max(z.1 + 1);
            let mut e: Vec<i64> = (0..rng.range(0, 6)).map(|_| rng.range(z.1, z.2)).chain([z.1, z.2]).collect();
            e.sort_unstable();
            e.dedup();
            Some(e.into_iter().map(Some).collect::<Vec<_>>())
        });
        table.push(("edges", Arc::new(LargeListArray::from_iter_primitive::<Int64Type, _, _>(edges.collect::<Vec<_>>()))));
    }
    table.push(("start", Arc::new(Int64Array::from(zones.iter().map(|z| z.1).collect::<Vec<_>>()))));
    table.push(("end", Arc::new(Int64Array::from(zones.iter().map(|z| z.2).collect::<Vec<_>>()))));
    table.push(("strand", Arc::new(StringArray::from(zones.iter().map(|z| z.3).collect::<Vec<_>>()))));
    let zone_table = RecordBatch::try_from_iter(table).unwrap();
    let mut spec = match cut {
        0 => serde_json::json!({"bin_size": rng.pick(&[1, 1, 2, 7, 24, 100])}),
        1 => serde_json::json!({"bins": rng.pick(&[1, 2, 5, 7, 24, 60, 100])}),
        2 => serde_json::json!({"edges": "edges"}),
        _ => serde_json::json!({"disjoin": true}),
    };
    let oriented = rng.range(0, 2) == 1;
    if oriented {
        spec["orient"] = "strand".into();
    }
    let known: Vec<(String, Option<u64>)> = contigs.iter().map(|c| (c.to_string(), Some(LENGTH as u64))).collect();
    if cut == 3 {
        spec["contigs"] = serde_json::to_value(&known).unwrap();
    }
    let about = format!("seed {seed}, {spec}");
    let grid = serde_json::from_value::<GridJson>(spec).unwrap().build(Some(&zone_table), Some(&input)).unwrap();
    let grid = if cut == 3 { grid } else { grid.check_contigs(&known).unwrap() };
    let req: Request = serde_json::from_str(r#"{"aggregates": ["count", "bases_covered", ["sum", "v"]]}"#).unwrap();
    let out = rasterize(&input, &grid.with_zone_id(), &req).unwrap().0;

    let ints = |n: &str| out.column_by_name(n).unwrap().as_primitive::<Int64Type>().clone();
    let (ids, starts, ends, counts, covered) = (ints("zone_id"), ints("start"), ints("end"), ints("count"), ints("bases_covered"));
    let sums = out.column_by_name("sum").unwrap().as_primitive::<Float64Type>().clone();
    assert_eq!(counts.null_count() + covered.null_count() + sums.null_count(), 0, "{about}");
    let mut seen = 0;
    for (z, &(chrom, zs, ze, strand)) in zones.iter().enumerate() {
        let mut members: Vec<_> = rows
            .iter()
            .filter(|r| r.0 == chrom)
            .map(|r| (r.1.max(0), r.2.min(LENGTH), r.3))
            .filter(|m| m.0 < m.1)
            .collect();
        members.sort_by_key(|m| (m.0, m.1));
        // The zone's bins tile it, from its far end if it is reversed.
        let reversed = oriented && strand == "-";
        let mut at = if reversed { ze } else { zs };
        while seen < ids.len() && ids.value(seen) == z as i64 {
            let (a, b) = (starts.value(seen), ends.value(seen));
            assert_eq!(if reversed { b } else { a }, at, "{about}, zone {z}");
            at = if reversed { a } else { b };
            let (count, cover, sum) = by_definition(&members, a, b, zs == ze);
            let got = (counts.value(seen), covered.value(seen), bits(sums.value(seen)));
            assert_eq!(got, (count, cover, bits(sum)), "{about}, zone {z}, bin [{a}, {b}): sum {} for {sum}", sums.value(seen));
            seen += 1;
        }
        assert_eq!(at, if reversed { zs } else { ze }, "{about}, zone {z}");
    }
    assert_eq!(seen, out.num_rows(), "{about}");
}

#[test]
fn every_bin_agrees_with_the_definitions() {
    for seed in 0..4_000 {
        check(seed);
    }
}

#[test]
fn bins_whose_products_pass_i64() {
    // `n * width` passes i64::MAX, so bins are placed in i128.
    let w = i64::MAX / 4;
    let one = |s: i64, e: i64| {
        let col = |x: i64| Arc::new(Int64Array::from(vec![x])) as ArrayRef;
        RecordBatch::try_from_iter(vec![("chrom", Arc::new(StringArray::from(vec!["c"])) as ArrayRef), ("start", col(s)), ("end", col(e))]).unwrap()
    };
    let grid = serde_json::from_str::<GridJson>(r#"{"bins": 7}"#).unwrap().build(Some(&one(0, w)), None).unwrap();
    let zone = &grid.core.zones[0];
    let req: Request = serde_json::from_str(r#"{"aggregates": ["count", "bases_covered"]}"#).unwrap();
    for k in 0..7 {
        // The last base of bin `k`, and the base after it if there is one.
        let edge = grid.core.bin(zone, k).1;
        let out = rasterize(&one(edge - 1, (edge + 1).min(w)), &grid, &req).unwrap().0;
        let want: Vec<i64> = (0..7).map(|i| (i == k || i == k + 1) as i64).collect();
        for n in ["count", "bases_covered"] {
            assert_eq!(out.column_by_name(n).unwrap().as_primitive::<Int64Type>().values().to_vec(), want, "{n}, bin {k}");
        }
    }
}
