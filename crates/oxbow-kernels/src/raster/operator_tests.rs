//! The operator contract: states, zone groups, regions and the
//! overlap rule.

use super::*;

fn runs(rows: &[(&str, i64, i64, f64)]) -> RecordBatch {
    RecordBatch::try_from_iter(vec![
        ("chrom", Arc::new(StringArray::from(rows.iter().map(|r| r.0).collect::<Vec<_>>())) as ArrayRef),
        ("start", Arc::new(Int64Array::from(rows.iter().map(|r| r.1).collect::<Vec<_>>())) as ArrayRef),
        ("end", Arc::new(Int64Array::from(rows.iter().map(|r| r.2).collect::<Vec<_>>())) as ArrayRef),
        ("value", Arc::new(Float64Array::from(rows.iter().map(|r| r.3).collect::<Vec<_>>())) as ArrayRef),
    ])
    .unwrap()
}

fn zones(rows: &[(&str, i64, i64)]) -> RecordBatch {
    RecordBatch::try_from_iter(vec![
        ("chrom", Arc::new(StringArray::from(rows.iter().map(|r| r.0).collect::<Vec<_>>())) as ArrayRef),
        ("start", Arc::new(Int64Array::from(rows.iter().map(|r| r.1).collect::<Vec<_>>())) as ArrayRef),
        ("end", Arc::new(Int64Array::from(rows.iter().map(|r| r.2).collect::<Vec<_>>())) as ArrayRef),
    ])
    .unwrap()
}

fn grid(zones: &RecordBatch, spec: GridSpec) -> Grid {
    Grid::new(Some(zones), &GridParams::new(spec)).unwrap()
}

fn req(json: &str) -> Request {
    serde_json::from_str(json).unwrap()
}

fn mean() -> Request {
    req(r#"{"signal": ["value"], "statistics": ["mean", "bases_covered"]}"#)
}

/// A signal on two contigs, and zones in an order that is not genomic.
fn fixture() -> (RecordBatch, RecordBatch) {
    let signal = runs(&[("a", 0, 10, 1.0), ("a", 10, 30, 2.0), ("a", 40, 45, 3.0), ("b", 5, 25, 4.0), ("b", 30, 60, 5.0)]);
    let z = zones(&[("b", 0, 40), ("a", 20, 50), ("a", 0, 20), ("b", 30, 70), ("a", -10, 5)]);
    (signal, z)
}

/// The output of every group of `groups`, from one push each.
fn by_groups(op: &Operator, input: &RecordBatch, groups: &[ZoneGroup]) -> (Vec<RecordBatch>, Report) {
    let mut total = Report::default();
    let mut out = Vec::new();
    for g in groups {
        let mut s = op.state(g, InputOrder::Unknown);
        s.push(input).unwrap();
        assert!(s.poll().is_none(), "the unordered mode emits at finish");
        s.finish().unwrap();
        while let Some(b) = s.poll() {
            out.push(b);
        }
        total += s.report();
    }
    (out, total)
}

fn concat(schema: &SchemaRef, batches: &[RecordBatch]) -> RecordBatch {
    arrow_select::concat::concat_batches(schema, batches).unwrap()
}

/// The rows of a run-form `mean` and `bases_covered` result with
/// `zone_id` and `bin`, decoded and sorted by (zone_id, bin).
type Row = (i64, i64, String, i64, i64, Option<f64>, i64);

fn keyed(b: &RecordBatch) -> Vec<Row> {
    let i = |n: &str| b.column_by_name(n).unwrap().as_primitive::<Int64Type>().clone();
    let (z, bin, s, e, n) = (i("zone_id"), i("bin"), i("start"), i("end"), i("bases_covered"));
    let chrom = b.column_by_name("chrom").unwrap().as_dictionary::<arrow_array::types::Int32Type>().clone();
    let names = chrom.values().as_string::<i32>().clone();
    let mean = b.column_by_name("mean").unwrap().as_primitive::<arrow_array::types::Float64Type>().clone();
    let mut rows: Vec<_> = (0..b.num_rows())
        .map(|r| (z.value(r), bin.value(r), names.value(chrom.keys().value(r) as usize).to_string(), s.value(r), e.value(r), mean.is_valid(r).then(|| mean.value(r)), n.value(r)))
        .collect();
    rows.sort_by_key(|r| (r.0, r.1));
    rows
}

#[test]
fn any_batch_split_gives_the_same_output() {
    let (signal, z) = fixture();
    let g = grid(&z, GridSpec::BinSize(7)).with_zone_id().with_bin();
    let op = Operator::new(Op::Resample, &g, &mean(), signal.schema()).unwrap();
    let (whole, _) = op.run(&signal).unwrap();
    for size in 1..=signal.num_rows() {
        let mut s = op.state(&g.all_zones(), InputOrder::Unknown);
        let mut at = 0;
        while at < signal.num_rows() {
            let len = size.min(signal.num_rows() - at);
            s.push(&signal.slice(at, len)).unwrap();
            at += len;
        }
        s.finish().unwrap();
        assert_eq!(s.poll().unwrap(), whole, "batches of {size}");
        assert!(s.poll().is_none());
    }
}

#[test]
fn zone_order_groups_in_order_are_the_whole_result() {
    let (signal, z) = fixture();
    for g in [grid(&z, GridSpec::Bins(3)), grid(&z, GridSpec::BinSize(7)).with_zone_id()] {
        for g in [g.as_runs(), g.as_zones(false), g.as_zones(true)] {
            let op = Operator::new(Op::Resample, &g, &mean(), signal.schema()).unwrap();
            let (whole, report) = op.run(&signal).unwrap();
            for n in 1..=6 {
                let groups = g.groups(n, GroupBy::ZoneOrder);
                assert_eq!(groups.len(), n.min(5));
                assert_eq!(groups.iter().map(|x| x.len()).sum::<usize>(), 5);
                let (parts, sum) = by_groups(&op, &signal, &groups);
                assert_eq!(concat(&op.output_schema(), &parts), whole, "{g} in {n} groups");
                // Every group was pushed the whole input, so each row is
                // counted once per group.
                assert_eq!(sum.null_locus, report.null_locus * n.min(5) as u64);
            }
        }
    }
}

#[test]
fn genomic_groups_cover_the_same_bins() {
    let (signal, z) = fixture();
    let g = grid(&z, GridSpec::BinSize(7)).with_zone_id().with_bin();
    let op = Operator::new(Op::Resample, &g, &mean(), signal.schema()).unwrap();
    let (whole, _) = op.run(&signal).unwrap();
    for n in 1..=5 {
        let groups = g.groups(n, GroupBy::Genomic);
        // Each group's zones lie together: sorted by contig, in the grid's
        // contig list (b, then a, in order of first appearance), then start.
        let flat: Vec<usize> = groups.iter().flat_map(|x| x.zones.clone()).collect();
        assert_eq!(flat, [0, 3, 4, 2, 1]);
        let (parts, _) = by_groups(&op, &signal, &groups);
        assert_eq!(keyed(&concat(&op.output_schema(), &parts)), keyed(&whole), "{n} groups");
    }
}

#[test]
fn each_group_reads_only_its_regions() {
    let (signal, z) = fixture();
    let g = grid(&z, GridSpec::BinSize(7));
    let op = Operator::new(Op::Resample, &g, &mean(), signal.schema()).unwrap();
    for group in g.groups(3, GroupBy::Genomic) {
        let regions = op.regions(&group);
        // Only the rows that overlap the group's regions.
        let keep: Vec<u32> = (0..signal.num_rows() as u32)
            .filter(|&i| {
                let c = signal.column(0).as_string::<i32>().value(i as usize);
                let (s, e) = (signal.column(1).as_primitive::<Int64Type>().value(i as usize), signal.column(2).as_primitive::<Int64Type>().value(i as usize));
                regions.iter().any(|r| r.chrom == c && r.start < e && s < r.end)
            })
            .collect();
        let part = arrow_select::take::take_record_batch(&signal, &arrow_array::UInt32Array::from(keep)).unwrap();
        let (all, _) = by_groups(&op, &signal, std::slice::from_ref(&group));
        let (some, _) = by_groups(&op, &part, std::slice::from_ref(&group));
        assert_eq!(some, all);
    }
}

#[test]
fn regions_are_the_zones_from_0_sorted_and_merged() {
    let (signal, z) = fixture();
    let g = grid(&z, GridSpec::BinSize(7));
    let op = Operator::new(Op::Resample, &g, &mean(), signal.schema()).unwrap();
    let r = |c: &str, s, e| Region { chrom: c.into(), start: s, end: e };
    // a: [-10, 5) loses its part before 0 and merges with [0, 20) and [20, 50).
    assert_eq!(op.regions(&g.all_zones()), [r("a", 0, 50), r("b", 0, 70)]);
    assert_eq!(op.regions(&ZoneGroup { zones: vec![3, 4] }), [r("a", 0, 5), r("b", 30, 70)]);
    // A zone wholly before 0 reads nothing; a zone past its contig's end
    // gives its whole interval.
    let g = Grid::new(Some(&zones(&[("a", -20, -10), ("a", 90, 200)])), &GridParams { contigs: None, ..GridParams::new(GridSpec::Bins(2)) }).unwrap();
    let op = Operator::new(Op::Resample, &g, &mean(), signal.schema()).unwrap();
    assert_eq!(op.regions(&g.all_zones()), [r("a", 90, 200)]);
    // A zero-width zone with bins reads its first base; a
    // bin_size grid lays no bin on it.
    let z0 = zones(&[("a", 30, 30)]);
    let op = |g: &Grid| Operator::new(Op::Resample, g, &mean(), signal.schema()).unwrap();
    let g = grid(&z0, GridSpec::Bins(3));
    assert_eq!(op(&g).regions(&g.all_zones()), [r("a", 30, 31)]);
    let g = grid(&z0, GridSpec::BinSize(3));
    assert_eq!(op(&g).regions(&g.all_zones()), []);
}

#[test]
fn an_overlap_is_an_error_only_inside_the_regions() {
    let z = zones(&[("a", 0, 20), ("a", 100, 120)]);
    let g = grid(&z, GridSpec::BinSize(5));
    // Two rows that share [50, 60), outside every zone.
    let outside = runs(&[("a", 0, 10, 1.0), ("a", 45, 60, 2.0), ("a", 50, 70, 3.0), ("a", 100, 110, 4.0)]);
    let (out, _) = resample(&outside, &g, &mean()).unwrap();
    assert_eq!(out.num_rows(), 8);
    // Two rows that share [15, 18), inside the first zone.
    let inside = runs(&[("a", 0, 18, 1.0), ("a", 15, 30, 2.0), ("a", 100, 110, 4.0)]);
    let e = resample(&inside, &g, &mean()).unwrap_err().to_string();
    assert!(e.contains("rows 0 and 1 overlap on a"), "{e}");
    // Rows that share only bases past a zone's end are accepted: [20, 25).
    let past = runs(&[("a", 0, 25, 1.0), ("a", 20, 40, 2.0)]);
    assert!(resample(&past, &g, &mean()).is_ok());
    // Per group: the overlap in the first zone is an error for its group
    // only, so every split finds the same overlaps.
    let op = Operator::new(Op::Resample, &g, &mean(), inside.schema()).unwrap();
    let groups = g.groups(2, GroupBy::ZoneOrder);
    let run = |gr: &ZoneGroup| {
        let mut s = op.state(gr, InputOrder::Unknown);
        s.push(&inside).unwrap();
        s.finish()
    };
    assert!(run(&groups[0]).is_err());
    assert!(run(&groups[1]).is_ok());
}

#[test]
fn a_state_refuses_other_columns_and_late_batches() {
    let (signal, z) = fixture();
    let g = grid(&z, GridSpec::Bins(2));
    let op = Operator::new(Op::Resample, &g, &mean(), signal.schema()).unwrap();
    let mut s = op.state(&g.all_zones(), InputOrder::Unknown);
    let other = zones(&[("a", 0, 1)]);
    assert!(s.push(&other).unwrap_err().to_string().contains("differ from the operator's input schema"));
    s.finish().unwrap();
    assert!(s.push(&signal).unwrap_err().to_string().contains("after finish"));
    // A state given no input gives every bin, empty.
    let out = s.poll().unwrap();
    assert_eq!(out.num_rows(), 10);
    assert_eq!(out.schema(), op.output_schema());
}

#[test]
fn the_schema_is_known_before_any_data() {
    let (signal, z) = fixture();
    let g = grid(&z, GridSpec::Bins(2)).as_zones(true).with_zone_id();
    let op = Operator::new(Op::Resample, &g, &mean(), signal.schema()).unwrap();
    let (out, _) = op.run(&signal).unwrap();
    assert_eq!(op.output_schema(), out.schema());
    // A bad request fails at setup.
    assert!(Operator::new(Op::Resample, &g, &req(r#"{"statistics": ["mean"]}"#), signal.schema()).is_err());
    assert!(Operator::new(Op::Resample, &g, &req(r#"{"signal": ["nope"], "statistics": ["mean"]}"#), signal.schema()).is_err());
}

#[test]
fn a_grid_without_zones_gives_one_empty_group() {
    let g = grid(&zones(&[]), GridSpec::Bins(2));
    let groups = g.groups(4, GroupBy::Genomic);
    assert_eq!(groups.len(), 1);
    assert!(groups[0].is_empty());
    let signal = runs(&[("a", 0, 10, 1.0)]);
    let op = Operator::new(Op::Resample, &g, &mean(), signal.schema()).unwrap();
    let (parts, _) = by_groups(&op, &signal, &groups);
    assert_eq!(parts.len(), 1);
    assert_eq!(parts[0].num_rows(), 0);
    assert!(op.regions(&groups[0]).is_empty());
}

#[test]
fn operators_and_grids_are_shared_across_threads() {
    fn shared<T: Send + Sync>() {}
    shared::<Operator>();
    shared::<Grid>();
    fn sent<T: Send>() {}
    sent::<State>();
    let (signal, z) = fixture();
    let g = grid(&z, GridSpec::BinSize(7)).with_zone_id().with_bin();
    let op = Operator::new(Op::Resample, &g, &mean(), signal.schema()).unwrap();
    let (whole, _) = op.run(&signal).unwrap();
    let groups = g.groups(3, GroupBy::ZoneOrder);
    let parts: Vec<RecordBatch> = std::thread::scope(|s| {
        let hs: Vec<_> = groups.iter().map(|gr| s.spawn(|| by_groups(&op, &signal, std::slice::from_ref(gr)).0)).collect();
        hs.into_iter().flat_map(|h| h.join().unwrap()).collect()
    });
    assert_eq!(concat(&op.output_schema(), &parts), whole);
}

fn stranded(rows: &[(&str, i64, i64, &str)]) -> RecordBatch {
    RecordBatch::try_from_iter(vec![
        ("chrom", Arc::new(StringArray::from(rows.iter().map(|r| r.0).collect::<Vec<_>>())) as ArrayRef),
        ("start", Arc::new(Int64Array::from(rows.iter().map(|r| r.1).collect::<Vec<_>>())) as ArrayRef),
        ("end", Arc::new(Int64Array::from(rows.iter().map(|r| r.2).collect::<Vec<_>>())) as ArrayRef),
        ("strand", Arc::new(StringArray::from(rows.iter().map(|r| r.3).collect::<Vec<_>>())) as ArrayRef),
    ])
    .unwrap()
}

fn oriented(z: &RecordBatch, spec: GridSpec) -> Grid {
    Grid::new(Some(z), &GridParams { orient: Some("strand".into()), ..GridParams::new(spec) }).unwrap()
}

#[test]
fn a_strand_pair_reads_each_input_on_its_zones() {
    let z = stranded(&[("a", 0, 20, "+"), ("a", 10, 30, "-"), ("b", 0, 10, "-"), ("a", 40, 50, "+")]);
    let plus = runs(&[("a", 0, 15, 1.0), ("a", 15, 50, 2.0), ("b", 0, 10, 3.0)]);
    let minus = runs(&[("a", 0, 25, 7.0), ("a", 25, 50, 8.0), ("b", 0, 5, 9.0)]);
    for g in [oriented(&z, GridSpec::BinSize(4)).with_zone_id().with_bin(), oriented(&z, GridSpec::Bins(3)).as_zones(true).with_zone_id()] {
        let p = Operator::for_strand(Op::Resample, &g, &mean(), plus.schema(), Strand::Plus).unwrap();
        let m = Operator::for_strand(Op::Resample, &g, &mean(), minus.schema(), Strand::Minus).unwrap();
        check_strand_pair(&p, &m).unwrap();
        // Each half reads only its zones' regions: a's + zones, b's - zones.
        let r = |c: &str, s, e| Region { chrom: c.into(), start: s, end: e };
        assert_eq!(p.regions(&g.all_zones()), [r("a", 0, 20), r("a", 40, 50)]);
        assert_eq!(m.regions(&g.all_zones()), [r("a", 10, 30), r("b", 0, 10)]);
        // The pair equals, zone by zone, the whole result over the input
        // of the zone's strand.
        let (all_plus, _) = resample(&plus, &g, &mean()).unwrap();
        let (all_minus, _) = resample(&minus, &g, &mean()).unwrap();
        let per_zone = |b: &RecordBatch| -> Vec<RecordBatch> {
            let mut out = Vec::new();
            let mut at = 0;
            for zz in &g.core.zones {
                let n = match g.form { Form::Runs => g.core.n_bins(zz), Form::Zones { .. } => 1 };
                out.push(b.slice(at, n));
                at += n;
            }
            out
        };
        let (pz, mz) = (per_zone(&all_plus), per_zone(&all_minus));
        let want: Vec<RecordBatch> = g.core.zones.iter().enumerate().map(|(i, zz)| if zz.strand == ZoneStrand::Plus { pz[i].clone() } else { mz[i].clone() }).collect();
        let want = concat(&p.output_schema(), &want);
        for n in [1, 2, 4] {
            let mut parts = Vec::new();
            for group in g.groups(n, GroupBy::ZoneOrder) {
                let (po, _) = by_groups(&p, &plus, std::slice::from_ref(&group));
                let (mo, _) = by_groups(&m, &minus, std::slice::from_ref(&group));
                parts.push(interleave_strands(&p, &group, &po[0], &mo[0]).unwrap());
            }
            let got = concat(&p.output_schema(), &parts);
            assert_eq!(keyed_any(&got), keyed_any(&want), "{g} in {n} groups");
        }
    }
}

/// Rows as debug strings, with the dictionary decoded, in order.
fn keyed_any(b: &RecordBatch) -> Vec<String> {
    let chrom = b.column_by_name("chrom").unwrap().as_dictionary::<arrow_array::types::Int32Type>().clone();
    let names = chrom.values().as_string::<i32>().clone();
    (0..b.num_rows())
        .map(|r| {
            let mut parts = vec![names.value(chrom.keys().value(r) as usize).to_string()];
            for (f, c) in b.schema().fields().iter().zip(b.columns()) {
                if f.name() != "chrom" {
                    parts.push(format!("{:?}", c.slice(r, 1)));
                }
            }
            parts.join("|")
        })
        .collect()
}

#[test]
fn a_strand_dict_needs_an_oriented_grid_of_plus_and_minus_zones() {
    let signal = runs(&[("a", 0, 10, 1.0)]);
    let z = stranded(&[("a", 0, 20, "+"), ("a", 10, 30, "?")]);
    let e = |g: &Grid| Operator::for_strand(Op::Resample, g, &mean(), signal.schema(), Strand::Plus).err().unwrap().to_string();
    assert!(e(&grid(&zones(&[("a", 0, 1)]), GridSpec::Bins(1))).contains("needs an oriented grid"));
    assert!(e(&oriented(&z, GridSpec::Bins(1))).contains("zone 1: a strand dict needs every zone on + or -"));
    // The two halves must give the same columns.
    let z = stranded(&[("a", 0, 20, "+")]);
    let g = oriented(&z, GridSpec::Bins(1));
    let other = RecordBatch::try_from_iter(vec![
        ("chrom", Arc::new(StringArray::from(vec!["a"])) as ArrayRef),
        ("start", Arc::new(Int64Array::from(vec![0])) as ArrayRef),
        ("end", Arc::new(Int64Array::from(vec![10])) as ArrayRef),
        ("value", Arc::new(arrow_array::Float32Array::from(vec![1.0])) as ArrayRef),
    ])
    .unwrap();
    let p = Operator::for_strand(Op::Resample, &g, &req(r#"{"signal": ["value"], "statistics": ["value"]}"#), signal.schema(), Strand::Plus).unwrap();
    let m = Operator::for_strand(Op::Resample, &g, &req(r#"{"signal": ["value"], "statistics": ["value"]}"#), other.schema(), Strand::Minus).unwrap();
    assert!(check_strand_pair(&p, &m).unwrap_err().to_string().contains("different output columns"));
    assert!(check_strand_pair(&m, &p).is_err());
}
