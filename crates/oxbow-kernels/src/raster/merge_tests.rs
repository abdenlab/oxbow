//! Merging bins into runs.

use super::*;

fn members(rows: &[(&str, i64, i64)]) -> RecordBatch {
    RecordBatch::try_from_iter(vec![
        ("chrom", Arc::new(StringArray::from(rows.iter().map(|r| r.0).collect::<Vec<_>>())) as ArrayRef),
        ("start", Arc::new(Int64Array::from(rows.iter().map(|r| r.1).collect::<Vec<_>>())) as ArrayRef),
        ("end", Arc::new(Int64Array::from(rows.iter().map(|r| r.2).collect::<Vec<_>>())) as ArrayRef),
    ])
    .unwrap()
}

fn req(json: &str) -> Request {
    serde_json::from_str(json).unwrap()
}

/// The merge of `input` pushed in batches of `size` rows.
fn merge(input: &RecordBatch, drop_gaps: bool, size: usize) -> RecordBatch {
    let mut m = Merge::new(input.schema(), drop_gaps).unwrap();
    let mut out = Vec::new();
    let mut at = 0;
    while at < input.num_rows() {
        let n = size.min(input.num_rows() - at);
        m.push(&input.slice(at, n)).unwrap();
        at += n;
        while let Some(b) = m.poll() {
            out.push(b);
        }
    }
    m.finish().unwrap();
    while let Some(b) = m.poll() {
        out.push(b);
    }
    arrow_select::concat::concat_batches(&m.output_schema(), &out).unwrap()
}

/// `(chrom, start, end)` of each row, with `chrom` decoded.
fn spans(b: &RecordBatch) -> Vec<(String, i64, i64)> {
    let chrom = b.column_by_name("chrom").unwrap();
    let names: Vec<String> = match chrom.data_type() {
        DataType::Dictionary(_, _) => {
            let d = chrom.as_dictionary::<Int32Type>();
            let v = d.values().as_string::<i32>();
            (0..b.num_rows()).map(|i| v.value(d.keys().value(i) as usize).to_string()).collect()
        }
        _ => (0..b.num_rows()).map(|i| chrom.as_string::<i32>().value(i).to_string()).collect(),
    };
    let s = b.column_by_name("start").unwrap().as_primitive::<Int64Type>();
    let e = b.column_by_name("end").unwrap().as_primitive::<Int64Type>();
    (0..b.num_rows()).map(|i| (names[i].clone(), s.value(i), e.value(i))).collect()
}

fn ints(b: &RecordBatch, name: &str) -> Vec<Option<i64>> {
    b.column_by_name(name).unwrap().as_primitive::<Int64Type>().iter().collect()
}

fn floats(b: &RecordBatch, name: &str) -> Vec<Option<f64>> {
    b.column_by_name(name).unwrap().as_primitive::<Float64Type>().iter().collect()
}

#[test]
fn a_disjoin_count_merged_without_gaps_is_bedgraph_bg() {
    let t = members(&[("a", 0, 10), ("a", 5, 15), ("a", 20, 30), ("a", 30, 35), ("b", 3, 4), ("a", 40, 40)]);
    let mut b = GridBuilder::new(None, Some(&[("a".into(), Some(50)), ("b".into(), Some(10))]), None).unwrap();
    b.push(&t).unwrap();
    let g = b.build().unwrap();
    let (out, _) = rasterize(&t, &g, &req(r#"{"aggregates": ["count"]}"#)).unwrap();
    // Runs of equal depth, without the uncovered bins: bedtools -bg.
    let bg = [("a", 0, 5), ("a", 5, 10), ("a", 10, 15), ("a", 20, 35), ("b", 3, 4)].map(|(c, s, e)| (c.to_string(), s, e));
    for size in [1, 2, 3, 100] {
        let m = merge(&out, true, size);
        assert_eq!(spans(&m), bg, "batches of {size}");
        assert_eq!(ints(&m, "count"), [Some(1), Some(2), Some(1), Some(1), Some(1)]);
    }
    // The runs, joined where they touch, cover the union of the members.
    let mut joined: Vec<(String, i64, i64)> = Vec::new();
    for (c, s, e) in spans(&merge(&out, true, 1)) {
        match joined.last_mut() {
            Some(l) if l.0 == c && l.2 == s => l.2 = e,
            _ => joined.push((c, s, e)),
        }
    }
    assert_eq!(joined, [("a", 0, 15), ("a", 20, 35), ("b", 3, 4)].map(|(c, s, e)| (c.to_string(), s, e)));
    // Without dropping gaps, the count-0 runs stay: a bedGraph with -bga.
    let all = merge(&out, false, 2);
    assert_eq!(ints(&all, "count"), [Some(1), Some(2), Some(1), Some(0), Some(1), Some(0), Some(0), Some(1), Some(0)]);
    assert_eq!(spans(&all)[..4], [("a".into(), 0, 5), ("a".into(), 5, 10), ("a".into(), 10, 15), ("a".into(), 15, 20)]);
}

#[test]
fn touching_equal_bins_join_and_others_do_not() {
    let runs = RecordBatch::try_from_iter(vec![
        ("chrom", Arc::new(StringArray::from(vec!["a"; 6])) as ArrayRef),
        ("start", Arc::new(Int64Array::from(vec![0, 1, 2, 3, 5, 6])) as ArrayRef),
        ("end", Arc::new(Int64Array::from(vec![1, 2, 3, 4, 6, 7])) as ArrayRef),
        ("value", Arc::new(Float64Array::from(vec![Some(f64::NAN), Some(f64::NAN), None, None, Some(1.0), Some(1.0)])) as ArrayRef),
    ])
    .unwrap();
    // NaN equals NaN and null equals null; [4, 5) is missing, so
    // [3, 4) and [5, 6) do not touch, and the last two join.
    let out = merge(&runs, false, 1);
    assert_eq!(spans(&out).iter().map(|s| (s.1, s.2)).collect::<Vec<_>>(), [(0, 2), (2, 4), (5, 7)]);
    // A NaN is not a gap; a null is.
    let out = merge(&runs, true, 4);
    assert_eq!(spans(&out).iter().map(|s| (s.1, s.2)).collect::<Vec<_>>(), [(0, 2), (5, 7)]);
}

#[test]
fn merge_does_not_join_across_a_change_of_zone_id() {
    let z = members(&[("a", 0, 10), ("a", 10, 20)]);
    let g = Grid::new(Some(&z), &GridParams::new(GridSpec::Bins(2))).unwrap();
    let t = members(&[("a", 0, 20)]);
    let r = req(r#"{"aggregates": ["count"]}"#);
    let (with, _) = rasterize(&t, &g.with_zone_id().with_bin(), &r).unwrap();
    let out = merge(&with, false, 3);
    assert_eq!(spans(&out).iter().map(|s| (s.1, s.2)).collect::<Vec<_>>(), [(0, 10), (10, 20)]);
    assert_eq!(ints(&out, "zone_id"), [Some(0), Some(1)]);
    // bin is left out: a merged row spans bins.
    assert!(out.column_by_name("bin").is_none());
    assert_eq!(out.schema().fields().iter().map(|f| f.name().as_str()).collect::<Vec<_>>(), ["zone_id", "chrom", "start", "end", "count"]);
    assert!(out.schema().metadata().is_empty());
    // Without zone_id, zones that touch end to end merge.
    let (without, _) = rasterize(&t, &g, &r).unwrap();
    assert_eq!(spans(&merge(&without, false, 1)).iter().map(|s| (s.1, s.2)).collect::<Vec<_>>(), [(0, 20)]);
}

#[test]
fn a_gap_is_a_bin_whose_statistics_are_all_0_or_null() {
    let t = RecordBatch::try_from_iter(vec![
        ("chrom", Arc::new(StringArray::from(vec!["a", "a"])) as ArrayRef),
        ("start", Arc::new(Int64Array::from(vec![0, 10])) as ArrayRef),
        ("end", Arc::new(Int64Array::from(vec![5, 15])) as ArrayRef),
        ("w", Arc::new(Float64Array::from(vec![0.0, 2.0])) as ArrayRef),
    ])
    .unwrap();
    let g = Grid::new(None, &GridParams { contigs: Some(vec![("a".into(), Some(20))]), ..GridParams::new(GridSpec::BinSize(5)) }).unwrap();
    // A bin with sum 0 and count 1 is not a gap.
    let (both, _) = rasterize(&t, &g, &req(r#"{"aggregates": ["count", ["sum", "w"]]}"#)).unwrap();
    let out = merge(&both, true, 10);
    assert_eq!(spans(&out).iter().map(|s| (s.1, s.2)).collect::<Vec<_>>(), [(0, 5), (10, 15)]);
    assert_eq!(floats(&out, "sum"), [Some(0.0), Some(2.0)]);
    // A sum-only bin with sum 0 is a gap, as documented.
    let (sum, _) = rasterize(&t, &g, &req(r#"{"aggregates": [["sum", "w"]]}"#)).unwrap();
    assert_eq!(spans(&merge(&sum, true, 10)).iter().map(|s| (s.1, s.2)).collect::<Vec<_>>(), [(10, 15)]);
}

#[test]
fn bins_past_the_contig_end_are_gaps() {
    let signal = RecordBatch::try_from_iter(vec![
        ("chrom", Arc::new(StringArray::from(vec!["a"])) as ArrayRef),
        ("start", Arc::new(Int64Array::from(vec![0])) as ArrayRef),
        ("end", Arc::new(Int64Array::from(vec![12])) as ArrayRef),
        ("value", Arc::new(Float64Array::from(vec![2.0])) as ArrayRef),
    ])
    .unwrap();
    let z = members(&[("a", 0, 20)]);
    let g = Grid::new(Some(&z), &GridParams::new(GridSpec::Bins(4))).unwrap().check_contigs(&[("a".into(), Some(12))]).unwrap();
    let (out, _) = resample(&signal, &g, &req(r#"{"signal": ["value"], "statistics": ["mean", "bases_covered"]}"#)).unwrap();
    let m = merge(&out, true, 10);
    // [0, 10) joins; [10, 15) holds two covered bases; the rest is past the end.
    assert_eq!(spans(&m).iter().map(|s| (s.1, s.2)).collect::<Vec<_>>(), [(0, 10), (10, 15)]);
    assert_eq!(ints(&m, "bases_covered"), [Some(5), Some(2)]);
}

#[test]
fn struct_statistics_join_and_gap_by_every_field() {
    let signal = RecordBatch::try_from_iter(vec![
        ("chrom", Arc::new(StringArray::from(vec!["a", "a"])) as ArrayRef),
        ("start", Arc::new(Int64Array::from(vec![0, 4])) as ArrayRef),
        ("end", Arc::new(Int64Array::from(vec![4, 8])) as ArrayRef),
        ("x", Arc::new(Float64Array::from(vec![1.0, 1.0])) as ArrayRef),
        ("y", Arc::new(Float64Array::from(vec![1.0, 3.0])) as ArrayRef),
    ])
    .unwrap();
    let z = members(&[("a", 0, 12)]);
    let g = Grid::new(Some(&z), &GridParams::new(GridSpec::BinSize(2))).unwrap();
    let (out, _) = resample(&signal, &g, &req(r#"{"signal": ["x", "y"], "statistics": ["mean"]}"#)).unwrap();
    // x is 1 throughout, y changes at 4: two runs, then the gap [8, 12).
    assert_eq!(spans(&merge(&out, false, 1)).iter().map(|s| (s.1, s.2)).collect::<Vec<_>>(), [(0, 4), (4, 8), (8, 12)]);
    assert_eq!(spans(&merge(&out, true, 1)).iter().map(|s| (s.1, s.2)).collect::<Vec<_>>(), [(0, 4), (4, 8)]);
}

#[test]
fn merge_takes_run_form_only() {
    let z = members(&[("a", 0, 10)]);
    let g = Grid::new(Some(&z), &GridParams::new(GridSpec::Bins(2))).unwrap();
    let (zf, _) = rasterize(&members(&[("a", 0, 5)]), &g.as_zones(false), &req(r#"{"aggregates": ["count"]}"#)).unwrap();
    let e = Merge::new(zf.schema(), false).err().unwrap().to_string();
    assert!(e.contains("merge takes a run-form result"), "{e}");
    let e = Merge::new(Arc::new(Schema::new(vec![Field::new("x", DataType::Int64, false)])), false).err().unwrap().to_string();
    assert!(e.contains("no column \"chrom\""), "{e}");
}
