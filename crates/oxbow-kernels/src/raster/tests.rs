//! Tests of the kernel.

use super::*;
use arrow_array::Float64Array;

fn runs(rows: &[(&str, i64, i64, Option<f64>)]) -> RecordBatch {
    RecordBatch::try_from_iter(vec![
        ("chrom", Arc::new(StringArray::from(rows.iter().map(|r| r.0).collect::<Vec<_>>())) as ArrayRef),
        ("start", Arc::new(Int64Array::from(rows.iter().map(|r| r.1).collect::<Vec<_>>())) as ArrayRef),
        ("end", Arc::new(Int64Array::from(rows.iter().map(|r| r.2).collect::<Vec<_>>())) as ArrayRef),
        ("value", Arc::new(Float64Array::from(rows.iter().map(|r| r.3).collect::<Vec<_>>())) as ArrayRef),
    ])
    .unwrap()
}

fn zones(rows: &[(&str, i64, i64, &str)]) -> RecordBatch {
    RecordBatch::try_from_iter(vec![
        ("chrom", Arc::new(StringArray::from(rows.iter().map(|r| r.0).collect::<Vec<_>>())) as ArrayRef),
        ("start", Arc::new(Int64Array::from(rows.iter().map(|r| r.1).collect::<Vec<_>>())) as ArrayRef),
        ("end", Arc::new(Int64Array::from(rows.iter().map(|r| r.2).collect::<Vec<_>>())) as ArrayRef),
        ("strand", Arc::new(StringArray::from(rows.iter().map(|r| r.3).collect::<Vec<_>>())) as ArrayRef),
    ])
    .unwrap()
}

fn req(json: &str) -> String {
    json.to_string()
}

type Op = fn(&RecordBatch, &Grid, &Request) -> Result<(RecordBatch, Report)>;

/// A call as the wasm binding makes it, from `{grid, contigs, ...request}`:
/// the grid's `layout` and `orient` may also sit beside it. A grid without
/// zones is laid on `contigs`, a disjoin is cut at the input, and a zone
/// grid's zones are checked against `contigs`.
fn call(f: Op, input: &RecordBatch, zones: Option<&RecordBatch>, json: &str) -> Result<(RecordBatch, Report)> {
    let mut v: serde_json::Value = serde_json::from_str(json).unwrap();
    let m = v.as_object_mut().unwrap();
    let mut g = m.remove("grid").unwrap();
    if g == serde_json::json!("disjoin") {
        g = serde_json::json!({"disjoin": true});
    }
    for k in ["layout", "orient"] {
        if let Some(x) = m.remove(k) {
            g[k] = x;
        }
    }
    let contigs = m.remove("contigs");
    let disjoin = g.get("disjoin").is_some();
    if let Some(c) = &contigs
        && (zones.is_none() || disjoin)
    {
        g["contigs"] = c.clone();
    }
    let request: Request = serde_json::from_value(v).unwrap();
    let mut grid = serde_json::from_value::<GridJson>(g).unwrap().build(zones, Some(input))?;
    if let (Some(_), Some(c), false) = (zones, &contigs, disjoin) {
        grid = grid.check_contigs(&serde_json::from_value::<Vec<(String, Option<u64>)>>(c.clone()).unwrap())?;
    }
    f(input, &grid, &request)
}

/// A slice: `resample` under `value` on a one-base zone-form grid.
fn slice(input: &RecordBatch, zones: &RecordBatch, json: &str) -> Result<(RecordBatch, Report)> {
    let mut v: serde_json::Value = serde_json::from_str(json).unwrap();
    v["grid"] = serde_json::json!({"bin_size": 1});
    v["statistics"] = serde_json::json!(["value"]);
    v["layout"] = serde_json::json!("zones");
    call(resample, input, Some(zones), &v.to_string())
}

/// A grid from its JSON, on `zones` or, with `contigs` in the JSON, on the contigs.
fn grid(zones: Option<&RecordBatch>, json: &str) -> Grid {
    serde_json::from_str::<GridJson>(json).unwrap().build(zones, None).unwrap()
}

fn col_i(b: &RecordBatch, name: &str) -> Vec<Option<i64>> {
    b.column_by_name(name).unwrap().as_primitive::<Int64Type>().iter().collect()
}
fn col_f(b: &RecordBatch, name: &str) -> Vec<Option<f64>> {
    b.column_by_name(name).unwrap().as_primitive::<Float64Type>().iter().collect()
}
/// One row of a list column, in either form.
fn list_row(b: &RecordBatch, name: &str, row: usize) -> ArrayRef {
    let a = b.column_by_name(name).unwrap();
    match a.data_type() {
        DataType::FixedSizeList(_, _) => a.as_fixed_size_list().value(row),
        _ => a.as_list::<i64>().value(row),
    }
}
fn list_f(b: &RecordBatch, name: &str, row: usize) -> Vec<Option<f64>> {
    list_row(b, name, row).as_primitive::<Float64Type>().iter().collect()
}

#[test]
fn disjoin_count_is_coverage() {
    let b = runs(&[("c", 0, 10, None), ("c", 5, 15, None), ("c", 20, 25, None)]);
    // The gaps are cells of count 0, and the disjoin covers the contig.
    let (out, _) = call(rasterize, &b, None, &req(r#"{"contigs": [["c", 30]], "grid": {"disjoin": true}, "aggregates": ["count"]}"#)).unwrap();
    assert_eq!(col_i(&out, "start"), [Some(0), Some(5), Some(10), Some(15), Some(20), Some(25)]);
    assert_eq!(col_i(&out, "count"), [Some(1), Some(2), Some(1), Some(0), Some(1), Some(0)]);
}

#[test]
fn count_versus_depth_versus_means() {
    let b = runs(&[("c", 100, 150, None), ("c", 140, 190, None)]);
    let r = r#"{"contigs": [["c", 200]], "grid": {"bin_size": 100}, "aggregates": ["count", "bases_covered"]}"#;
    let (out, _) = call(rasterize, &b, None, &req(r)).unwrap();
    assert_eq!(col_i(&out, "count"), [Some(0), Some(2)]);
    assert_eq!(col_i(&out, "bases_covered"), [Some(0), Some(90)]);
    // The depth's gap runs have count 0; a run of count 0 is covered, so
    // they are filtered out before the means.
    let (depth, _) = call(rasterize, &b, None, &req(r#"{"contigs": [["c", 200]], "grid": {"disjoin": true}, "aggregates": ["count"]}"#)).unwrap();
    let depth = crate::expr::filter_batch(&depth, "count > 0").unwrap();
    let (out, _) = call(resample, &depth, None, &req(r#"{"contigs": [["c", 200]], "grid": {"bin_size": 100}, "signal": ["count"], "statistics": ["bases_covered", "sum", "mean0", "mean"]}"#)).unwrap();
    assert_eq!(col_i(&out, "bases_covered"), [Some(0), Some(90)]);
    assert_eq!(col_f(&out, "sum"), [Some(0.0), Some(100.0)]);
    assert_eq!(col_f(&out, "mean0"), [Some(0.0), Some(1.0)]);
    assert_eq!(col_f(&out, "mean"), [None, Some(100.0 / 90.0)]);
}

#[test]
fn sum_skips_null_and_nan() {
    let b = RecordBatch::try_from_iter(vec![
        ("chrom", Arc::new(StringArray::from(vec!["c"; 6])) as ArrayRef),
        ("start", Arc::new(Int64Array::from(vec![0, 0, 10, 10, 20, 20])) as ArrayRef),
        ("end", Arc::new(Int64Array::from(vec![5, 5, 15, 15, 25, 25])) as ArrayRef),
        ("v", Arc::new(Float64Array::from(vec![Some(2.0), Some(f64::NAN), Some(2.0), None, Some(f64::NAN), Some(f64::NAN)])) as ArrayRef),
    ])
    .unwrap();
    let (out, _) = call(rasterize, &b, None, &req(r#"{"contigs": [["c", 30]], "grid": {"bin_size": 10}, "aggregates": [{"name": "sum", "column": "v"}]}"#)).unwrap();
    let s = col_f(&out, "sum");
    assert_eq!(s[0], Some(2.0));
    assert_eq!(s[1], Some(2.0));
    assert!(s[2].unwrap().is_nan());
    assert!(call(rasterize, &b, None, &req(r#"{"contigs": [["c", 30]], "grid": {"bin_size": 10}, "aggregates": ["sum"]}"#)).is_err(), "sum needs a column");
}

#[test]
fn statistics_with_nan_and_gaps() {
    let b = runs(&[("c", 0, 4, Some(1.0)), ("c", 4, 6, Some(f64::NAN)), ("c", 8, 10, Some(3.0))]);
    let (out, _) = call(resample, &b, None, &req(r#"{"contigs": [["c", 10]], "grid": {"bins": 1}, "signal": ["value"], "statistics": ["summary", "mean", "mean0", "coverage_frac"]}"#)).unwrap();
    assert_eq!(col_i(&out, "bases_covered"), [Some(8)]);
    assert_eq!(col_i(&out, "nan_count"), [Some(2)]);
    assert_eq!(col_f(&out, "min"), [Some(1.0)]);
    assert_eq!(col_f(&out, "max"), [Some(3.0)]);
    assert_eq!(col_f(&out, "sum"), [Some(10.0)]);
    assert_eq!(col_f(&out, "sum_squares"), [Some(22.0)]);
    assert_eq!(col_f(&out, "mean"), [Some(10.0 / 6.0)]);
    assert_eq!(col_f(&out, "mean0"), [Some(10.0 / 8.0)]);
    assert_eq!(col_f(&out, "coverage_frac"), [Some(0.8)]);
    // An all-NaN cell takes the merge identities.
    let (out, _) = call(resample, &b, None, &req(r#"{"contigs": [["c", 10]], "grid": {"bin_size": 2}, "signal": ["value"], "statistics": ["sum", "min"]}"#)).unwrap();
    assert_eq!(col_f(&out, "sum")[2], Some(0.0));
    assert_eq!(col_f(&out, "min")[2], None);
}

#[test]
fn resample_refuses_overlap_and_value_across_an_edge() {
    let b = runs(&[("c", 0, 10, Some(1.0)), ("c", 5, 15, Some(2.0))]);
    let err = call(resample, &b, None, &req(r#"{"contigs": [["c", 20]], "grid": {"bins": 1}, "signal": ["value"], "statistics": ["sum"]}"#)).unwrap_err();
    assert!(err.to_string().contains("not a raster"), "{err}");
    let b = runs(&[("c", 0, 10, Some(1.0)), ("c", 10, 20, Some(2.0))]);
    let (out, _) = call(resample, &b, None, &req(r#"{"contigs": [["c", 20]], "grid": {"bin_size": 5}, "signal": ["value"], "statistics": ["value"]}"#)).unwrap();
    assert_eq!(col_f(&out, "value"), [Some(1.0), Some(1.0), Some(2.0), Some(2.0)]);
    assert!(call(resample, &b, None, &req(r#"{"contigs": [["c", 20]], "grid": {"bin_size": 8}, "signal": ["value"], "statistics": ["value"]}"#)).is_err());
    // A run and a gap in one cell is also an edge inside it.
    let b = runs(&[("c", 0, 6, Some(1.0))]);
    assert!(call(resample, &b, None, &req(r#"{"contigs": [["c", 20]], "grid": {"bin_size": 10}, "signal": ["value"], "statistics": ["value"]}"#)).is_err());
}

#[test]
fn more_cells_than_bases() {
    let b = runs(&[("c", 10, 11, Some(10.0)), ("c", 11, 12, Some(11.0)), ("c", 12, 13, Some(12.0))]);
    let z = zones(&[("c", 10, 13, "+")]);
    let (out, _) = call(resample, &b, Some(&z), &req(r#"{"contigs": [["c", 20]], "grid": {"bins": 10}, "signal": ["value"], "statistics": ["value"], "layout": "zones"}"#)).unwrap();
    assert_eq!(list_f(&out, "value", 0), [10.0, 10.0, 10.0, 10.0, 11.0, 11.0, 11.0, 12.0, 12.0, 12.0].map(Some));
}

#[test]
fn zones_past_the_contig() {
    // Zones overhanging the start, the end, and wholly
    // outside, each laid as given.
    let b = runs(&[("c", 0, 100, Some(5.0))]);
    let z = zones(&[("c", -20, 20, "+"), ("c", 80, 120, "+"), ("c", 200, 240, "+")]);
    let r = req(r#"{"contigs": [["c", 100]], "grid": {"bins": 4}, "signal": ["value"], "statistics": ["bases_covered", "mean", "mean0", "coverage_frac"], "layout": "zones"}"#);
    let (out, _) = call(resample, &b, Some(&z), &r).unwrap();
    assert_eq!(col_i(&out, "start"), [Some(-20), Some(80), Some(200)]);
    assert_eq!(col_i(&out, "end"), [Some(20), Some(120), Some(240)]);
    let li = |n: &str, row: usize| list_row(&out, n, row).as_primitive::<Int64Type>().iter().collect::<Vec<_>>();
    assert_eq!(li("bases_covered", 0), [Some(0), Some(0), Some(10), Some(10)]);
    assert_eq!(li("bases_covered", 1), [Some(10), Some(10), Some(0), Some(0)]);
    assert_eq!(li("bases_covered", 2), [Some(0); 4]);
    assert_eq!(list_f(&out, "mean", 0), [None, None, Some(5.0), Some(5.0)]);
    assert_eq!(list_f(&out, "mean", 2), [None; 4]);
    assert_eq!(list_f(&out, "mean0", 1), [Some(5.0), Some(5.0), Some(0.0), Some(0.0)]);
    assert_eq!(list_f(&out, "coverage_frac", 2), [Some(0.0); 4]);
    // Member aggregates: count 0 outside, as on any empty bin.
    let m = runs(&[("c", 90, 100, None)]);
    let r = req(r#"{"contigs": [["c", 100]], "grid": {"bins": 4}, "aggregates": ["count", "bases_covered", {"name": "sum", "column": "value"}], "layout": "zones"}"#);
    let (out, _) = call(rasterize, &m, Some(&z), &r).unwrap();
    let li = |n: &str, row: usize| list_row(&out, n, row).as_primitive::<Int64Type>().iter().collect::<Vec<_>>();
    assert_eq!(li("count", 1), [Some(0), Some(1), Some(0), Some(0)]);
    assert_eq!(li("count", 2), [Some(0); 4]);
    assert_eq!(list_f(&out, "sum", 2), [Some(0.0); 4]);
    // `bins = n` keeps the fixed form with a zone wholly outside.
    assert_eq!(out.schema().field_with_name("count").unwrap().data_type(), &DataType::FixedSizeList(Arc::new(Field::new("item", DataType::Int64, true)), 4));
    // Under `value`, a zone wholly outside is null, and a one-base slice is
    // null past the end.
    let (out, _) = slice(&b, &zones(&[("c", 200, 202, "+"), ("c", 98, 102, "+")]), &req(r#"{"contigs": [["c", 100]], "signal": ["value"]}"#)).unwrap();
    assert_eq!(list_f(&out, "value", 0), [None, None]);
    assert_eq!(list_f(&out, "value", 1), [Some(5.0), Some(5.0), None, None]);
    let (out, _) = call(resample, &b, Some(&zones(&[("c", 200, 240, "+")])), &req(r#"{"contigs": [["c", 100]], "grid": {"bins": 4}, "signal": ["value"], "statistics": ["value"], "layout": "zones"}"#)).unwrap();
    assert_eq!(list_f(&out, "value", 0), [None; 4]);
}

#[test]
fn a_bin_across_the_contig_end() {
    // The bin [20, 30) on a contig of 25 holds 5 bases inside; mean0 and
    // coverage_frac divide by its full width.
    let b = runs(&[("c", 0, 25, Some(2.0))]);
    let z = zones(&[("c", 0, 30, "+")]);
    let r = req(r#"{"contigs": [["c", 25]], "grid": {"bin_size": 10}, "signal": ["value"], "statistics": ["coverage_frac", "mean0", "mean"]}"#);
    let (out, _) = call(resample, &b, Some(&z), &r).unwrap();
    assert_eq!(col_f(&out, "coverage_frac"), [Some(1.0), Some(1.0), Some(0.5)]);
    assert_eq!(col_f(&out, "mean0"), [Some(2.0), Some(2.0), Some(1.0)]);
    assert_eq!(col_f(&out, "mean"), [Some(2.0); 3]);
    // Under `value`, the contig end is a gap edge inside the bin.
    let b = runs(&[("c", 0, 20, Some(1.0)), ("c", 20, 25, Some(2.0))]);
    let r = req(r#"{"contigs": [["c", 25]], "grid": {"bin_size": 10}, "signal": ["value"], "statistics": ["value"]}"#);
    let err = call(resample, &b, Some(&z), &r).unwrap_err();
    assert!(err.to_string().contains("`value` is undefined for the bin [20, 30)"), "{err}");
}

#[test]
fn zero_width_bins() {
    // A zero-width bin in a non-empty zone is read as one base (case 11),
    // so it repeats the value and is covered.
    let b = runs(&[("c", 10, 11, Some(10.0)), ("c", 11, 12, Some(11.0)), ("c", 12, 13, Some(12.0))]);
    let z = zones(&[("c", 10, 13, "+")]);
    let (out, _) = call(resample, &b, Some(&z), &req(r#"{"contigs": [["c", 20]], "grid": {"bins": 10}, "signal": ["value"], "statistics": ["coverage_frac", "mean0"], "layout": "zones"}"#)).unwrap();
    assert_eq!(list_f(&out, "coverage_frac", 0), [Some(1.0); 10]);
    assert_eq!(list_f(&out, "mean0", 0)[0], Some(10.0));
    // An empty zone's bins are empty bins: 0, not null.
    let z = zones(&[("c", 5, 5, "+")]);
    let (out, _) = call(resample, &b, Some(&z), &req(r#"{"contigs": [["c", 20]], "grid": {"bins": 2}, "signal": ["value"], "statistics": ["coverage_frac", "mean0", "mean"], "layout": "zones"}"#)).unwrap();
    assert_eq!(list_f(&out, "coverage_frac", 0), [Some(0.0); 2]);
    assert_eq!(list_f(&out, "mean0", 0), [Some(0.0); 2]);
    assert_eq!(list_f(&out, "mean", 0), [None; 2]);
}

#[test]
fn a_summary_of_no_width_divides_by_nothing() {
    let s = Summary::new();
    assert_eq!(s.stat(Stat::Mean0, 0), None);
    assert_eq!(s.stat(Stat::CoverageFrac, 0), None);
    assert_eq!(s.stat(Stat::CoverageFrac, 4), Some(0.0));
}

#[test]
fn contigs_of_unknown_length() {
    let b = runs(&[("c", 100, 150, None)]);
    let r = |extra: &str| req(&format!(r#"{{"contigs": [["c", null]], "aggregates": ["count"]{extra}}}"#));
    let err = call(rasterize, &b, None, &r(r#", "grid": {"bin_size": 100}"#)).unwrap_err();
    assert!(err.to_string().contains("no known length"), "{err}");
    let (out, _) = call(rasterize, &b, Some(&zones(&[("c", 0, 300, "+")])), &r(r#", "grid": {"bin_size": 100}"#)).unwrap();
    assert_eq!(col_i(&out, "count"), [Some(0), Some(1), Some(0)]);
    let (out, _) = call(rasterize, &b, Some(&zones(&[("c", -10, 300, "+")])), &r(r#", "grid": {"bin_size": 100}"#)).unwrap();
    assert_eq!(col_i(&out, "count"), [Some(0), Some(1), Some(0), Some(0)]);
}

#[test]
fn contigs_from_the_zones() {
    // A zone grid's `chrom` dictionary is the zones' contigs in order of
    // first appearance.
    let b = runs(&[("c", 0, 10, None), ("d", 0, 10, None), ("e", 0, 10, None)]);
    let z = zones(&[("d", 0, 20, "+"), ("c", 0, 20, "+"), ("d", 5, 25, "+")]);
    let (out, report) = call(rasterize, &b, Some(&z), r#"{"grid": {"bins": 2}, "aggregates": ["count"]}"#).unwrap();
    assert_eq!(col_i(&out, "count"), [Some(1), Some(0), Some(1), Some(0), Some(1), Some(0)]);
    let chrom = out.column_by_name("chrom").unwrap().as_any_dictionary();
    let names: Vec<_> = chrom.values().as_string::<i32>().iter().collect();
    assert_eq!(names, [Some("d"), Some("c")]);
    // The `e` rows lie in no zone; the grid was given no list for them to
    // be missing from, so they are not counted as on an unknown contig.
    assert_eq!(report, Report::default());
    // A zone grid knows no lengths, so members are not cut, until
    // check_contigs gives it the input's lengths.
    let long = runs(&[("c", 0, 1000, None)]);
    let (_, report) = call(rasterize, &long, Some(&zones(&[("c", 0, 20, "+")])), r#"{"grid": {"bins": 2}, "aggregates": ["count"]}"#).unwrap();
    assert_eq!(report.clipped, 0);
    let (_, report) = call(rasterize, &long, Some(&zones(&[("c", 0, 20, "+")])), r#"{"contigs": [["c", 500]], "grid": {"bins": 2}, "aggregates": ["count"]}"#).unwrap();
    assert_eq!(report.clipped, 1);
    // A bin past the contig's end is an empty bin.
    let past = runs(&[("c", 2, 12, None)]);
    let (out, report) = call(rasterize, &past, Some(&zones(&[("c", 0, 12, "+")])), r#"{"contigs": [["c", 8]], "grid": {"bin_size": 4}, "aggregates": ["bases_covered"]}"#).unwrap();
    assert_eq!((report.clipped, col_i(&out, "bases_covered")), (1, vec![Some(2), Some(4), Some(0)]));
    // A zone grid takes no contigs; a grid on the contigs needs them.
    let p = GridParams { grid: GridSpec::Bins(2), contigs: Some(vec![("c".into(), Some(10))]), orient: None };
    let err = Grid::new(Some(&z), &p).unwrap_err();
    assert!(err.to_string().contains("a zone grid takes no contigs"), "{err}");
    let err = Grid::new(None, &GridParams::new(GridSpec::Bins(2))).unwrap_err();
    assert!(err.to_string().contains("a grid on the contigs needs contigs"), "{err}");
    // A zone on a contig the input's list lacks fails the check.
    let err = grid(Some(&z), r#"{"bins": 2}"#).check_contigs(&[("c".into(), Some(10))]).unwrap_err();
    assert!(err.to_string().contains(r#"zone 0: unknown contig "d""#), "{err}");
    // Rows past a known length are cut and counted: on a grid on the
    // contigs, and on a disjoin given contigs.
    let (_, report) = call(rasterize, &long, None, r#"{"contigs": [["c", 500]], "grid": {"bins": 2}, "aggregates": ["count"]}"#).unwrap();
    assert_eq!(report.clipped, 1);
    let (out, report) = call(rasterize, &long, Some(&zones(&[("c", 0, 20, "+")])), r#"{"contigs": [["c", 500]], "grid": "disjoin", "aggregates": ["count"]}"#).unwrap();
    assert_eq!((report.clipped, col_i(&out, "count")), (1, vec![Some(1)]));
}

#[test]
fn no_fill_metadata_is_written_or_copied() {
    let b = runs(&[("c", 0, 10, Some(1.0))]);
    let meta = HashMap::from([("composeq:fill".to_string(), "0".to_string()), ("composeq:fill_oob".to_string(), "NaN".to_string()), ("note".to_string(), "kept".to_string())]);
    let fields: Vec<Field> = b.schema().fields().iter().map(|f| if f.name() == "value" { f.as_ref().clone().with_metadata(meta.clone()) } else { f.as_ref().clone() }).collect();
    let b = RecordBatch::try_new(Arc::new(Schema::new(fields)), b.columns().to_vec()).unwrap();
    let z = zones(&[("c", 0, 10, "+")]);
    let no_fill = |out: &RecordBatch| {
        for f in out.schema().fields() {
            assert!(!f.metadata().contains_key("composeq:fill") && !f.metadata().contains_key("composeq:fill_oob"), "{f:?}");
        }
    };
    for layout in ["runs", "zones"] {
        let (out, _) = call(resample, &b, Some(&z), &req(&format!(r#"{{"contigs": [["c", 10]], "grid": {{"bin_size": 5}}, "signal": ["value"], "statistics": ["value", "mean"], "layout": "{layout}"}}"#))).unwrap();
        no_fill(&out);
        let (out, _) = call(rasterize, &b, Some(&z), &req(&format!(r#"{{"contigs": [["c", 10]], "grid": {{"bin_size": 5}}, "aggregates": ["count"], "layout": "{layout}"}}"#))).unwrap();
        no_fill(&out);
    }
    // A run-form `value` keeps the input field's other metadata.
    let (out, _) = call(resample, &b, None, &req(r#"{"contigs": [["c", 10]], "grid": {"bin_size": 5}, "signal": ["value"], "statistics": ["value"]}"#)).unwrap();
    assert_eq!(out.schema().field_with_name("value").unwrap().metadata().get("note").map(String::as_str), Some("kept"));
}

#[test]
fn zone_id_only_under_with_zone_id() {
    let b = runs(&[("c", 0, 10, None)]);
    let z = zones(&[("c", 0, 10, "+"), ("c", 0, 10, "+")]);
    let r = Request { aggregates: Some(vec![AggSpec::Name("count".into())]), ..Default::default() };
    let g = grid(Some(&z), r#"{"bins": 2}"#);
    let names = |out: &RecordBatch| out.schema().fields().iter().map(|f| f.name().clone()).collect::<Vec<_>>();
    assert_eq!(names(&rasterize(&b, &g, &r).unwrap().0), ["chrom", "start", "end", "count"]);
    assert_eq!(names(&rasterize(&b, &g.as_zones(false), &r).unwrap().0), ["chrom", "start", "end", "count"]);
    let (out, _) = rasterize(&b, &g.with_zone_id(), &r).unwrap();
    assert_eq!(col_i(&out, "zone_id"), [Some(0), Some(0), Some(1), Some(1)]);
    let (out, _) = rasterize(&b, &g.with_zone_id().as_zones(false), &r).unwrap();
    assert_eq!(col_i(&out, "zone_id"), [Some(0), Some(1)]);
    // On a grid on the contigs, `zone_id` is the contig's position.
    let g = grid(None, r#"{"bins": 1, "contigs": [["a", 5], ["c", 10]], "zone_id": true}"#);
    assert_eq!(col_i(&rasterize(&b, &g, &r).unwrap().0, "zone_id"), [Some(0), Some(1)]);
}

#[test]
fn a_filtered_input_oriented_by_the_zones() {
    // A stranded raster, filtered to its `-` rows and sliced over `-` zones
    // with orientation, gives the `-` values reversed.
    let b = RecordBatch::try_from_iter(vec![
        ("chrom", Arc::new(StringArray::from(vec!["c"; 6])) as ArrayRef),
        ("start", Arc::new(Int64Array::from(vec![0, 1, 2, 0, 1, 2])) as ArrayRef),
        ("end", Arc::new(Int64Array::from(vec![1, 2, 3, 1, 2, 3])) as ArrayRef),
        ("strand", Arc::new(StringArray::from(vec!["+", "+", "+", "-", "-", "-"])) as ArrayRef),
        ("value", Arc::new(Float64Array::from(vec![1.0, 2.0, 3.0, 7.0, 8.0, 9.0])) as ArrayRef),
    ])
    .unwrap();
    let minus = crate::expr::filter_batch(&b, "strand == '-'").unwrap();
    let (out, _) = slice(&minus, &zones(&[("c", 0, 3, "-")]), &req(r#"{"contigs": [["c", 3]], "signal": ["value"], "orient": "strand"}"#)).unwrap();
    assert_eq!(list_f(&out, "value", 0), [Some(9.0), Some(8.0), Some(7.0)]);
}

#[test]
fn several_aggregates_and_value_columns() {
    let b = RecordBatch::try_from_iter(vec![
        ("chrom", Arc::new(StringArray::from(vec!["c", "c"])) as ArrayRef),
        ("start", Arc::new(Int64Array::from(vec![0, 5])) as ArrayRef),
        ("end", Arc::new(Int64Array::from(vec![5, 10])) as ArrayRef),
        ("a", Arc::new(Float64Array::from(vec![1.0, 2.0])) as ArrayRef),
        ("b", Arc::new(Float64Array::from(vec![10.0, 20.0])) as ArrayRef),
    ])
    .unwrap();
    let (out, _) = call(rasterize, &b, None, &req(r#"{"contigs": [["c", 10]], "grid": {"bins": 1}, "aggregates": [{"name": "sum", "column": "a", "as": "x"}, {"name": "sum", "column": "b", "as": "y"}]}"#)).unwrap();
    assert_eq!((col_f(&out, "x"), col_f(&out, "y")), (vec![Some(3.0)], vec![Some(30.0)]));
    let (out, _) = call(resample, &b, None, &req(r#"{"contigs": [["c", 10]], "grid": {"bins": 1}, "signal": ["a", "b"], "statistics": ["sum"]}"#)).unwrap();
    let sum = |n: &str| out.column_by_name(n).unwrap().as_struct().column_by_name("sum").unwrap().as_primitive::<Float64Type>().value(0);
    assert_eq!((sum("a"), sum("b")), (15.0, 150.0));
}
#[test]
fn slices_and_orientation() {
    let b = runs(&[("c", 0, 10, Some(1.0)), ("c", 20, 30, Some(2.0))]);
    let z = zones(&[("c", 5, 25, "+")]);
    let (out, _) = slice(&b, &z, &req(r#"{"contigs": [["c", 40]], "signal": ["value"]}"#)).unwrap();
    let v = list_f(&out, "value", 0);
    assert_eq!(v.len(), 20);
    assert_eq!(v[..5], [Some(1.0); 5]);
    assert_eq!(v[5..15], [None; 10]);
    assert_eq!(v[15..], [Some(2.0); 5]);
    // A `-` zone, oriented: the list reversed, and `reversed` set.
    let b = runs(&[("c", 0, 1, Some(1.0)), ("c", 1, 2, Some(2.0)), ("c", 2, 3, Some(3.0))]);
    let z = zones(&[("c", 0, 3, "+"), ("c", 0, 3, "-"), ("c", 0, 3, "?")]);
    let (out, _) = slice(&b, &z, &req(r#"{"contigs": [["c", 3]], "signal": ["value"], "orient": "strand"}"#)).unwrap();
    assert_eq!(list_f(&out, "value", 0), [Some(1.0), Some(2.0), Some(3.0)]);
    assert_eq!(list_f(&out, "value", 1), [Some(3.0), Some(2.0), Some(1.0)]);
    assert_eq!(list_f(&out, "value", 2), [Some(1.0), Some(2.0), Some(3.0)]);
    let rev = out.column_by_name("reversed").unwrap().as_boolean();
    assert_eq!(rev.iter().collect::<Vec<_>>(), [Some(false), Some(true), Some(false)]);
    // Without orient, a strand column does nothing.
    let (out, _) = slice(&b, &z, &req(r#"{"contigs": [["c", 3]], "signal": ["value"]}"#)).unwrap();
    assert_eq!(list_f(&out, "value", 1), [Some(1.0), Some(2.0), Some(3.0)]);
    assert!(out.column_by_name("reversed").is_none());
    // An oriented zone's strand is +, -, ? or null (`.` read as null).
    let z = zones(&[("c", 0, 3, "."), ("c", 0, 3, "x")]);
    let err = slice(&b, &z, &req(r#"{"contigs": [["c", 3]], "signal": ["value"], "orient": "strand"}"#)).unwrap_err();
    assert!(err.to_string().contains(r#"zone 1: strand must be +, -, ?, . or null, not "x""#), "{err}");
    assert!(slice(&b, &z, &req(r#"{"contigs": [["c", 3]], "signal": ["value"]}"#)).is_ok(), "unoriented, the strand is not read");
}

#[test]
fn resample_needs_the_value_columns_named() {
    let b = runs(&[("c", 0, 10, Some(1.0))]);
    let z = zones(&[("c", 0, 5, "+")]);
    for values in ["", r#""signal": [], "#] {
        let err = call(resample, &b, Some(&z), &format!(r#"{{{values}"grid": {{"bin_size": 1}}, "statistics": ["value"], "layout": "zones"}}"#)).unwrap_err().to_string();
        assert!(err.contains("resample needs the value columns named"), "{err}");
    }
}

#[test]
fn rows_with_a_null_locus_are_counted() {
    let b = RecordBatch::try_from_iter(vec![
        ("chrom", Arc::new(StringArray::from(vec![Some("c"), None, Some("c"), Some("c")])) as ArrayRef),
        ("start", Arc::new(Int64Array::from(vec![Some(0), Some(0), None, Some(5)])) as ArrayRef),
        ("end", Arc::new(Int64Array::from(vec![Some(10), Some(10), Some(10), None])) as ArrayRef),
    ])
    .unwrap();
    let (out, report) = call(rasterize, &b, None, &req(r#"{"contigs": [["c", 10]], "grid": {"bins": 1}, "aggregates": ["count"]}"#)).unwrap();
    assert_eq!(col_i(&out, "count"), [Some(1)]);
    assert_eq!((report.null_locus, report.unknown_contig, report.clipped), (3, 0, 0));
}

#[test]
fn edges_and_cell_encodings() {
    // Histogram edges with no start or end.
    let b = runs(&[("c", 100, 200, Some(1.0))]);
    let edges = arrow_array::ListArray::from_iter_primitive::<Int64Type, _, _>(vec![Some(vec![Some(100), Some(130), Some(160), Some(200)])]);
    let z = RecordBatch::try_from_iter(vec![("chrom", Arc::new(StringArray::from(vec!["c"])) as ArrayRef), ("breaks", Arc::new(edges) as ArrayRef)]).unwrap();
    let r = r#"{"grid": {"edges": "breaks"}, "signal": ["value"], "statistics": ["bases_covered"], "layout": "zones"}"#;
    let (out, _) = call(resample, &b, Some(&z), r).unwrap();
    assert_eq!(col_i(&out, "start"), [Some(100)]);
    assert_eq!(col_i(&out, "end"), [Some(200)]);
    // Without coordinates the table has no other bin column.
    let names: Vec<String> = out.schema().fields().iter().map(|f| f.name().clone()).collect();
    assert_eq!(names, ["chrom", "start", "end", "bases_covered"]);
    assert!(out.schema().metadata().is_empty());
    let li = |out: &RecordBatch, n: &str| list_row(out, n, 0).as_primitive::<Int64Type>().values().to_vec();
    let (out, _) = resample(&b, &grid(Some(&z), r#"{"edges": "breaks"}"#).as_zones(true), &Request { signal: Some(vec!["value".into()]), statistics: Some(vec!["bases_covered".into()]), ..Default::default() }).unwrap();
    assert_eq!((li(&out, "starts"), li(&out, "ends")), (vec![100, 130, 160], vec![130, 160, 200]));
    // A `bin_size` grid carries `bin_size`, whether or not it divides the zone.
    let z = zones(&[("c", 0, 25, "+")]);
    for w in [10, 5] {
        let (out, _) = call(rasterize, &b, Some(&z), &format!(r#"{{"grid": {{"bin_size": {w}}}, "aggregates": ["count"], "layout": "zones"}}"#)).unwrap();
        assert_eq!(col_i(&out, "bin_size"), [Some(w)]);
    }
}

#[test]
fn unknown_contigs_and_clipping_are_reported() {
    let b = runs(&[("c", 90, 110, None), ("x", 0, 5, None)]);
    let (_, report) = call(rasterize, &b, None, &req(r#"{"contigs": [["c", 100]], "grid": {"bin_size": 50}, "aggregates": ["count"]}"#)).unwrap();
    assert_eq!(report, Report { unknown_contig: 1, clipped: 1, null_locus: 0 });
}

#[test]
fn old_request_fields_are_refused() {
    assert!(serde_json::from_str::<Request>(r#"{"aggregates": ["count"], "uncovered": 0}"#).is_err());
    assert!(serde_json::from_str::<GridJson>(r#"{"kind": "self"}"#).is_err());
    for (k, v) in [("oob", r#""pad""#), ("group_by", r#"["strand"]"#), ("empty", r#""omit""#), ("echo", r#""*""#), ("length", "10"), ("strand_group", r#""strand""#), ("strand_pairs", r#"[["a", "b"]]"#), ("input_layout", r#""zones""#), ("first_row", "1"), ("values", r#"["value"]"#), ("contigs", "[]"), ("grid", r#"{"bin_size": 1}"#), ("layout", r#""zones""#), ("orient", r#""strand""#)] {
        let e = serde_json::from_str::<Request>(&format!(r#"{{"{k}": {v}}}"#)).unwrap_err().to_string();
        assert!(e.contains(&format!("unknown field `{k}`")), "{k}: {e}");
    }
}

#[test]
fn an_aggregate_name_collides_with_a_coordinate() {
    let b = runs(&[("c", 0, 10, None)]);
    let err = call(rasterize, &b, None, &req(r#"{"contigs": [["c", 10]], "grid": {"bins": 2}, "aggregates": [{"name": "count", "as": "start"}]}"#)).unwrap_err();
    assert!(err.to_string().contains("two output columns are named \"start\""), "{err}");
}

#[test]
fn the_request_decides_the_shape() {
    let b = runs(&[("c", 0, 100, Some(1.0))]);
    let z = zones(&[("c", 0, 100, "+"), ("c", 0, 50, "+")]);
    let r = |extra: &str| req(&format!(r#"{{"contigs": [["c", 100]], "signal": ["value"], "statistics": ["mean"], "layout": "zones"{extra}}}"#));
    let (out, _) = call(resample, &b, Some(&z), &r(r#", "grid": {"bins": 10}"#)).unwrap();
    assert_eq!(out.schema().field_with_name("mean").unwrap().data_type(), &DataType::FixedSizeList(Arc::new(Field::new("item", DataType::Float64, true)), 10));
    let (out, _) = call(resample, &b, Some(&z), &r(r#", "grid": {"bin_size": 10}"#)).unwrap();
    assert!(matches!(out.schema().field_with_name("mean").unwrap().data_type(), DataType::LargeList(_)));
    assert_eq!((list_f(&out, "mean", 0).len(), list_f(&out, "mean", 1).len()), (10, 5));
    let one = zones(&[("c", 0, 10, "+")]);
    let (out, _) = slice(&b, &one, &req(r#"{"contigs": [["c", 100]], "signal": ["value"]}"#)).unwrap();
    assert!(matches!(out.schema().field_with_name("value").unwrap().data_type(), DataType::LargeList(_)), "ragged although its one row has 10 elements");
}

#[test]
fn request_shorthand_forms() {
    let parse = |json: &str| serde_json::from_str::<Request>(json);
    let err = |json: &str| parse(json).unwrap_err().to_string();
    let grid_json = |json: &str| serde_json::from_str::<GridJson>(json);
    // A grid as the string "disjoin", or as {"disjoin": true}.
    assert_eq!(grid_json(r#""disjoin""#).unwrap().spec, None);
    assert_eq!(grid_json(r#"{"disjoin": true}"#).unwrap(), grid_json(r#""disjoin""#).unwrap());
    let g = grid_json(r#"{"bins": 4, "orient": "strand", "layout": "zones", "coords": true, "zone_id": true, "bin": true}"#).unwrap();
    assert_eq!((g.spec, g.orient.as_deref(), g.zones, g.coords, g.zone_id, g.bin), (Some(GridSpec::Bins(4)), Some("strand"), true, true, true, true));
    // Any other shape gets the one forms message.
    for g in ["5", r#""x""#, "{}", r#"{"bins": 2, "bin_size": 2}"#, "[1]", r#"{"bins": 2, "zones": 1}"#, r#"{"disjoin": false}"#] {
        let e = grid_json(g).unwrap_err().to_string();
        assert!(e.starts_with(r#"a grid is "disjoin", {"disjoin": true}"#), "{g}: {e}");
    }
    for (g, want) in [(r#"{"bins": 0}"#, "bins must be a positive integer"), (r#"{"bin_size": 2, "coords": true}"#, "coords applies to the zone layout"), (r#"{"bin_size": 2, "layout": "rows"}"#, "layout is")] {
        let e = grid_json(g).unwrap_err().to_string();
        assert!(e.contains(want), "{g}: {e}");
    }
    // A disjoin needs its defining table.
    let e = grid_json(r#""disjoin""#).unwrap().build(None, None).unwrap_err().to_string();
    assert!(e.contains("a disjoin grid needs its defining table"), "{e}");
    // An aggregate as a [name, column] pair, a name, or an object.
    let r: Request = parse(r#"{"aggregates": [["sum", "w"], "count", {"name": "sum", "column": "w", "as": "s"}]}"#).unwrap();
    let aggs = r.aggregates.unwrap();
    assert!(matches!(&aggs[0], AggSpec::Full { name, column: Some(c), alias: None } if name == "sum" && c == "w"));
    assert!(matches!(&aggs[1], AggSpec::Name(n) if n == "count"));
    assert!(matches!(&aggs[2], AggSpec::Full { alias: Some(a), .. } if a == "s"));
    // An unknown key, or no name, is refused.
    let e = err(r#"{"aggregates": [{"name": "sum", "column": "w", "As": "x"}]}"#);
    assert!(e.contains("is not an aggregate; an object has a \"name\""), "{e}");
    let e = err(r#"{"aggregates": [{"column": "w"}]}"#);
    assert!(e.starts_with(r#"{"column":"w"} is not an aggregate"#), "{e}");
    for bad in ["1", r#"["sum"]"#, r#"["sum", "w", "x"]"#, r#"["sum", 1]"#] {
        let e = err(&format!(r#"{{"aggregates": [{bad}]}}"#));
        assert!(e.contains("is not an aggregate; write a name"), "{bad}: {e}");
    }
}

#[test]
fn mergeable_statistics() {
    let names = |n: &[&str]| n.iter().map(|s| s.to_string()).collect::<Vec<_>>();
    assert!(mergeable(&names(&["sum", "summary", "mean0", "coverage_frac"])));
    assert!(mergeable(&[]));
    assert!(!mergeable(&names(&["sum", "value"])));
    assert!(!mergeable(&names(&["nope"])));
}

#[test]
fn grid_new_checks_every_zone() {
    let p = |orient: Option<&str>| GridParams { grid: GridSpec::BinSize(1), contigs: None, orient: orient.map(String::from) };
    // A zone past its contig is no error, and nor is a zone on any contig.
    let z = zones(&[("c", 0, 10, "+"), ("c", 90, 110, "+"), ("c", -5, 5, "+"), ("nope", 0, 10, "+")]);
    let g = Grid::new(Some(&z), &p(None)).unwrap();
    // The input's contigs are checked apart.
    let err = g.check_contigs(&[("c".into(), Some(100))]).unwrap_err();
    assert!(err.to_string().contains("zone 3: unknown contig \"nope\""), "{err}");
    let bad = zones(&[("c", 0, 10, "+"), ("c", 0, 10, "x")]);
    let err = Grid::new(Some(&bad), &p(Some("strand"))).unwrap_err();
    assert!(err.to_string().contains("zone 1: strand must be"), "{err}");
    let bad = zones(&[("c", 0, 10, "+"), ("c", 10, 5, "+")]);
    let err = Grid::new(Some(&bad), &p(None)).unwrap_err();
    assert!(err.to_string().contains("zone 1: end 5 is before start 10"), "{err}");
    // Positions labeled 1-based are refused.
    let fields: Vec<Field> = z.schema().fields().iter().map(|f| if f.name() == "start" { f.as_ref().clone().with_metadata(HashMap::from([("composeq:base".to_string(), "1".to_string())])) } else { f.as_ref().clone() }).collect();
    let one = RecordBatch::try_new(Arc::new(Schema::new(fields)), z.columns().to_vec()).unwrap();
    assert!(Grid::new(Some(&one), &p(None)).unwrap_err().to_string().contains("labeled 1-based"));
    // A grid on the contigs refuses edges and orientation.
    let c = |grid: GridSpec, orient: Option<&str>| Grid::new(None, &GridParams { grid, contigs: Some(vec![("c".into(), Some(10))]), orient: orient.map(String::from) });
    assert!(c(GridSpec::Edges("e".into()), None).unwrap_err().to_string().contains("explicit edges are a column of a zone table"));
    assert!(c(GridSpec::Bins(2), Some("strand")).unwrap_err().to_string().contains("the contigs have none"));
    assert!(c(GridSpec::BinSize(0), None).unwrap_err().to_string().contains("bin_size must be a positive integer"));
}

/// A summary table on contig `c` without a `nan_count` column, as in a
/// bigWig zoom level: `(start, end, bases_covered, sum, sum_squares, min,
/// max)`.
fn summaries(rows: &[(i64, i64, i64, f64, f64, f64, f64)]) -> RecordBatch {
    RecordBatch::try_from_iter(vec![
        ("chrom", Arc::new(StringArray::from(vec!["c"; rows.len()])) as ArrayRef),
        ("start", Arc::new(Int64Array::from(rows.iter().map(|r| r.0).collect::<Vec<_>>())) as ArrayRef),
        ("end", Arc::new(Int64Array::from(rows.iter().map(|r| r.1).collect::<Vec<_>>())) as ArrayRef),
        ("bases_covered", Arc::new(Int64Array::from(rows.iter().map(|r| r.2).collect::<Vec<_>>())) as ArrayRef),
        ("sum", Arc::new(Float64Array::from(rows.iter().map(|r| r.3).collect::<Vec<_>>())) as ArrayRef),
        ("sum_squares", Arc::new(Float64Array::from(rows.iter().map(|r| r.4).collect::<Vec<_>>())) as ArrayRef),
        ("min", Arc::new(Float64Array::from(rows.iter().map(|r| r.5).collect::<Vec<_>>())) as ArrayRef),
        ("max", Arc::new(Float64Array::from(rows.iter().map(|r| r.6).collect::<Vec<_>>())) as ArrayRef),
    ])
    .unwrap()
}

const ALL_STATS: &str = r#"["bases_covered", "sum", "sum_squares", "min", "max", "mean", "mean0", "std", "coverage_frac"]"#;

fn close(a: Option<f64>, b: f64) -> bool {
    a.is_some_and(|a| (a - b).abs() <= 1e-12 * b.abs().max(1.0))
}

#[test]
fn the_weighted_merge_splits_a_crossing_cell() {
    let s = summaries(&[(0, 10, 10, 20.0, 50.0, 1.0, 3.0), (10, 20, 5, 5.0, 5.0, 1.0, 1.0)]);
    let r = req(&format!(r#"{{"contigs": [["c", 20]], "grid": {{"bin_size": 15}}, "statistics": {ALL_STATS}, "exact": false}}"#));
    let (out, _) = call(resample_summaries, &s, None, &r).unwrap();
    assert_eq!(col_i(&out, "start"), [Some(0), Some(15)]);
    // [0, 15): the first cell whole, half of the second. c = 12.5, rounded
    // up to 13, and the sums scaled by 13 / 12.5.
    // [15, 20): half of the second. c = 2.5, rounded up to 3.
    assert_eq!(col_i(&out, "bases_covered"), [Some(13), Some(3)]);
    let sum = col_f(&out, "sum");
    assert!(close(sum[0], 22.5 * 13.0 / 12.5) && close(sum[1], 2.5 * 3.0 / 2.5), "{sum:?}");
    let sq = col_f(&out, "sum_squares");
    assert!(close(sq[0], 52.5 * 13.0 / 12.5) && close(sq[1], 3.0), "{sq:?}");
    // `min` and `max` are taken whole.
    assert_eq!(col_f(&out, "min"), [Some(1.0), Some(1.0)]);
    assert_eq!(col_f(&out, "max"), [Some(3.0), Some(1.0)]);
    // `mean` and `std` are the unrounded weighted values.
    let mean = col_f(&out, "mean");
    assert!(close(mean[0], 22.5 / 12.5) && close(mean[1], 1.0), "{mean:?}");
    let std = col_f(&out, "std");
    let m: f64 = 22.5 / 12.5;
    assert!(close(std[0], (52.5_f64 / 12.5 - m * m).sqrt()) && close(std[1], 0.0), "{std:?}");
    // `mean0` and `coverage_frac` follow the rounded count and scaled sum.
    let mean0 = col_f(&out, "mean0");
    assert!(close(mean0[0], 23.4 / 15.0) && close(mean0[1], 3.0 / 5.0), "{mean0:?}");
    let frac = col_f(&out, "coverage_frac");
    assert!(close(frac[0], 13.0 / 15.0) && close(frac[1], 3.0 / 5.0), "{frac:?}");
}

#[test]
fn the_weighted_merge_equals_the_exact_merge_on_aligned_input() {
    let s = summaries(&[(0, 10, 7, 20.0, 50.0, 1.0, 3.0), (10, 20, 5, 5.0, 5.0, 1.0, 1.0), (30, 40, 3, 1.5, 0.9, 0.2, 0.7)]);
    let body = format!(r#""contigs": [["c", 40]], "grid": {{"bin_size": 10}}, "statistics": {ALL_STATS}"#);
    let (a, _) = call(resample_summaries, &s, None, &req(&format!("{{{body}}}"))).unwrap();
    let (b, _) = call(resample_summaries, &s, None, &req(&format!(r#"{{{body}, "exact": false}}"#))).unwrap();
    let (c, _) = call(resample_summaries, &s, None, &req(&format!(r#"{{{body}, "exact": true}}"#))).unwrap();
    assert_eq!(a, b);
    assert_eq!(a, c);
}

#[test]
fn the_weighted_merge_leaves_a_gap_cell_empty() {
    let s = summaries(&[(0, 10, 10, 10.0, 10.0, 1.0, 1.0), (30, 40, 10, 20.0, 40.0, 2.0, 2.0)]);
    let r = req(&format!(r#"{{"contigs": [["c", 40]], "grid": {{"bin_size": 8}}, "statistics": {ALL_STATS}, "exact": false}}"#));
    let (out, _) = call(resample_summaries, &s, None, &r).unwrap();
    // [0, 8) [8, 16) [16, 24) [24, 32) [32, 40): the middle one is a gap.
    assert_eq!(col_i(&out, "bases_covered"), [Some(8), Some(2), Some(0), Some(2), Some(8)]);
    assert_eq!(col_f(&out, "sum")[2], Some(0.0));
    assert_eq!(col_f(&out, "mean")[2], None);
    assert_eq!(col_f(&out, "min")[2], None);
    assert_eq!(col_f(&out, "mean"), [Some(1.0), Some(1.0), None, Some(2.0), Some(2.0)]);
}

#[test]
fn the_weighted_merge_does_not_rescale_a_zero_count() {
    let s = summaries(&[(0, 10, 0, 0.0, 0.0, f64::NAN, f64::NAN)]);
    let r = req(r#"{"contigs": [["c", 10]], "grid": {"bin_size": 5}, "statistics": ["bases_covered", "sum", "mean"], "exact": false}"#);
    let (out, _) = call(resample_summaries, &s, None, &r).unwrap();
    assert_eq!(col_i(&out, "bases_covered"), [Some(0), Some(0)]);
    assert_eq!(col_f(&out, "sum"), [Some(0.0), Some(0.0)]);
    assert_eq!(col_f(&out, "mean"), [None, None]);
}

#[test]
fn the_weighted_merge_keeps_a_whole_count_whole() {
    // Thirds of 3 bases sum to 3 with rounding error, which must not round up to 4.
    let s = summaries(&[(0, 3, 3, 3.0, 3.0, 1.0, 1.0), (3, 6, 3, 3.0, 3.0, 1.0, 1.0), (6, 9, 3, 3.0, 3.0, 1.0, 1.0)]);
    let r = req(r#"{"contigs": [["c", 9]], "grid": {"bins": 1}, "statistics": ["bases_covered"], "exact": false}"#);
    let (out, _) = call(resample_summaries, &s, None, &r).unwrap();
    assert_eq!(col_i(&out, "bases_covered"), [Some(9)]);
    let s = summaries(&[(0, 9, 6, 6.0, 6.0, 1.0, 1.0)]);
    let r = req(r#"{"contigs": [["c", 9]], "grid": {"bin_size": 3}, "statistics": ["bases_covered", "mean"], "exact": false}"#);
    let (out, _) = call(resample_summaries, &s, None, &r).unwrap();
    assert_eq!(col_i(&out, "bases_covered"), [Some(2), Some(2), Some(2)]);
    assert!(col_f(&out, "mean").iter().all(|m| close(*m, 1.0)));
}

/// A counted `nan_count` (ZL-CQ1, decided 2026-12-21): it is weighted like
/// `bases_covered`, and the count of numeric bases is rounded up, so
/// `mean` and `std` keep their unrounded weighted values (here the
/// record's mean). `mean0` matches the record's mean too, but only
/// because of this input.
#[test]
fn the_weighted_merge_weights_a_counted_nan_count() {
    let b = runs(&[("c", 0, 4, Some(f64::NAN)), ("c", 4, 10, Some(1.0))]);
    let base = r#""bases_covered", "nan_count", "sum", "sum_squares", "min", "max""#;
    let r = req(&format!(r#"{{"contigs": [["c", 10]], "grid": {{"bin_size": 10}}, "signal": ["value"], "statistics": [{base}]}}"#));
    let (s, _) = call(resample, &b, None, &r).unwrap();
    assert_eq!(col_i(&s, "bases_covered"), [Some(10)]);
    assert_eq!(col_i(&s, "nan_count"), [Some(4)]);
    assert_eq!(col_f(&s, "sum"), [Some(6.0)]);
    let stats = format!(r#"[{base}, "mean", "mean0", "std"]"#);
    // At 5, half the record: 5 bases, 2 of them NaN, 3 numeric, whole.
    let r = req(&format!(r#"{{"contigs": [["c", 10]], "grid": {{"bin_size": 5}}, "statistics": {stats}, "exact": false}}"#));
    let (out, _) = call(resample_summaries, &s, None, &r).unwrap();
    assert_eq!(col_i(&out, "bases_covered"), [Some(5), Some(5)]);
    assert_eq!(col_i(&out, "nan_count"), [Some(2), Some(2)]);
    assert_eq!(col_f(&out, "sum"), [Some(3.0), Some(3.0)]);
    assert_eq!(col_f(&out, "max"), [Some(1.0), Some(1.0)]);
    assert_eq!(col_f(&out, "mean"), [Some(1.0), Some(1.0)]);
    assert_eq!(col_f(&out, "mean0"), [Some(1.0), Some(1.0)]);
    // At 3, a cell takes 3 bases, 1.2 NaN and 1.8 numeric. The numeric
    // count rounds up to 2 and the sums scale by 2 / 1.8; bases_covered
    // rounds up to 3, so nan_count is 3 - 2 = 1. The last cell takes 1
    // base, 0.4 NaN and 0.6 numeric: 1 numeric base and no NaN.
    let r = req(&format!(r#"{{"contigs": [["c", 10]], "grid": {{"bin_size": 3}}, "statistics": {stats}, "exact": false}}"#));
    let (out, _) = call(resample_summaries, &s, None, &r).unwrap();
    assert_eq!(col_i(&out, "bases_covered"), [Some(3), Some(3), Some(3), Some(1)]);
    assert_eq!(col_i(&out, "nan_count"), [Some(1), Some(1), Some(1), Some(0)]);
    let sum = col_f(&out, "sum");
    for (got, want) in sum.iter().zip([2.0, 2.0, 2.0, 1.0]) {
        assert!(close(*got, want), "{sum:?}");
    }
    // The mean stays within each cell's min..max (here 1, the base data's
    // mean), and the std is 0, as on the base data.
    for (stat, want) in [("mean", 1.0), ("mean0", 1.0), ("std", 0.0)] {
        let got = col_f(&out, stat);
        assert!(got.iter().all(|v| close(*v, want)), "{stat}: {got:?}");
    }
}

#[test]
fn the_weighted_merge_keeps_nan_count_within_bases_covered() {
    // A record of 1 numeric base and 9 NaN, split three ways: each cell's
    // nan_count lies within its bases_covered, and a cell whose numeric
    // part rounds to a base gets the record's mean.
    let b = runs(&[("c", 0, 9, Some(f64::NAN)), ("c", 9, 10, Some(2.0))]);
    let r = req(r#"{"contigs": [["c", 10]], "grid": {"bin_size": 10}, "signal": ["value"], "statistics": ["summary"]}"#);
    let (s, _) = call(resample, &b, None, &r).unwrap();
    assert_eq!(col_i(&s, "nan_count"), [Some(9)]);
    let r = req(r#"{"contigs": [["c", 10]], "grid": {"bin_size": 4}, "statistics": ["bases_covered", "nan_count", "sum", "mean"], "exact": false}"#);
    let (out, _) = call(resample_summaries, &s, None, &r).unwrap();
    let bc = col_i(&out, "bases_covered");
    let k = col_i(&out, "nan_count");
    assert_eq!(bc, [Some(4), Some(4), Some(2)]);
    assert_eq!(k, [Some(3), Some(3), Some(1)]);
    assert!(bc.iter().zip(&k).all(|(b, k)| k.unwrap() >= 0 && k.unwrap() <= b.unwrap()), "{k:?}");
    let mean = col_f(&out, "mean");
    assert!(mean.iter().all(|m| close(*m, 2.0)), "{mean:?}");
}

#[test]
fn the_exact_merge_refuses_a_crossing_cell() {
    let s = summaries(&[(0, 10, 10, 20.0, 50.0, 1.0, 3.0)]);
    let r = req(r#"{"contigs": [["c", 10]], "grid": {"bin_size": 4}, "statistics": ["sum"], "exact": true}"#);
    let err = call(resample_summaries, &s, None, &r).unwrap_err();
    assert!(matches!(err, Error::Misaligned(_)), "{err}");
    assert!(err.to_string().contains("leave exact false"), "{err}");
    // Without `exact`, the request is the weighted merge: the crossing cell
    // is split.
    let r = req(r#"{"contigs": [["c", 10]], "grid": {"bin_size": 4}, "statistics": ["sum"]}"#);
    let (out, _) = call(resample_summaries, &s, None, &r).unwrap();
    assert_eq!(col_f(&out, "sum"), [Some(8.0), Some(8.0), Some(4.0)]);
}

#[test]
fn exact_is_resample_summaries_only() {
    let b = runs(&[("c", 0, 10, Some(1.0))]);
    let z = zones(&[("c", 0, 10, "+")]);
    let r = req(r#"{"contigs": [["c", 10]], "grid": {"bin_size": 5}, "aggregates": ["count"], "exact": false}"#);
    assert!(call(rasterize, &b, None, &r).unwrap_err().to_string().contains("rasterize takes no exact"));
    let r = req(r#"{"contigs": [["c", 10]], "grid": {"bin_size": 5}, "signal": ["value"], "statistics": ["mean"], "exact": true}"#);
    assert!(call(resample, &b, None, &r).unwrap_err().to_string().contains("resample takes no exact"));
    let r = req(r#"{"signal": ["value"], "exact": false}"#);
    assert!(slice(&b, &z, &r).unwrap_err().to_string().contains("resample takes no exact"));
}

// The grid as a value.

/// A zone table with a strand and an `edges` list column `breaks`.
fn stranded_zones() -> RecordBatch {
    let z = zones(&[("c", 0, 40, "+"), ("c", 50, 100, "-"), ("c", 20, 30, "?")]);
    let breaks = arrow_array::ListArray::from_iter_primitive::<Int64Type, _, _>(vec![Some(vec![Some(0), Some(10), Some(40)]), Some(vec![Some(50), Some(60), Some(70), Some(100)]), Some(vec![Some(20), Some(30)])]);
    let mut cols = z.columns().to_vec();
    cols.push(Arc::new(breaks));
    let mut fields: Vec<Field> = z.schema().fields().iter().map(|f| f.as_ref().clone()).collect();
    fields.push(Field::new("breaks", cols[4].data_type().clone(), true));
    RecordBatch::try_new(Arc::new(Schema::new(fields)), cols).unwrap()
}

fn request(json: &str) -> Request {
    serde_json::from_str(json).unwrap()
}

/// One of each kind of grid, unoriented and oriented where it can be.
fn every_grid(defining: &RecordBatch) -> Vec<Grid> {
    let z = stranded_zones();
    let mut out = vec![grid(None, r#"{"bin_size": 30, "contigs": [["c", 100]]}"#)];
    for orient in ["", r#", "orient": "strand""#] {
        for g in [r#"{"bins": 4"#, r#"{"bin_size": 15"#, r#"{"edges": "breaks""#] {
            out.push(grid(Some(&z), &format!("{g}{orient}}}")));
        }
        out.push(serde_json::from_str::<GridJson>(&format!(r#"{{"disjoin": true{orient}}}"#)).unwrap().build(Some(&z), Some(defining)).unwrap());
    }
    let mut b = GridBuilder::new(None, Some(&[("c".into(), Some(100))]), None).unwrap();
    b.push(defining).unwrap();
    out.push(b.build().unwrap());
    out
}

/// Each grid in every layout, with and without each key column.
fn every_shape(g: &Grid) -> Vec<Grid> {
    let mut out = Vec::new();
    for l in [g.as_runs(), g.as_zones(false), g.as_zones(true)] {
        out.extend([l.clone(), l.with_zone_id(), l.with_bin(), l.with_zone_id().with_bin()]);
    }
    out
}

#[test]
fn schema_is_the_output_schema_for_empty_and_full_inputs() {
    let two = RecordBatch::try_from_iter(vec![
        ("chrom", Arc::new(StringArray::from(vec!["c"])) as ArrayRef),
        ("start", Arc::new(Int64Array::from(vec![0])) as ArrayRef),
        ("end", Arc::new(Int64Array::from(vec![100])) as ArrayRef),
        ("a", Arc::new(Float64Array::from(vec![1.0])) as ArrayRef),
        ("b", Arc::new(arrow_array::Float32Array::from(vec![3.0])) as ArrayRef),
    ])
    .unwrap();
    let one = runs(&[("c", 0, 100, Some(1.0))]);
    let summ = summaries(&[(0, 50, 50, 50.0, 50.0, 1.0, 1.0), (50, 100, 50, 100.0, 200.0, 2.0, 2.0)]);
    let cases: Vec<(Mode, &RecordBatch, &str)> = vec![
        (Mode::Rasterize, &one, r#"{"aggregates": ["count", {"name": "sum", "column": "value"}]}"#),
        (Mode::Resample, &one, r#"{"signal": ["value"], "statistics": ["value", "mean", "bases_covered"]}"#),
        (Mode::Resample, &two, r#"{"signal": ["a", "b"], "statistics": ["value", "summary"]}"#),
        (Mode::Summaries, &summ, r#"{"statistics": ["mean", "bases_covered"]}"#),
    ];
    let mut n = 0;
    for (mode, input, r) in cases {
        let r = request(r);
        let f: Op = match mode {
            Mode::Rasterize => rasterize,
            Mode::Resample => resample,
            Mode::Summaries => resample_summaries,
        };
        let empty = RecordBatch::new_empty(input.schema());
        for g in every_grid(input) {
            for g in every_shape(&g) {
                let want = output_schema(&input.schema(), &g, &r, mode).unwrap();
                let (full, _) = f(input, &g, &r).unwrap();
                let (none, _) = f(&empty, &g, &r).unwrap();
                assert!(full.num_rows() > 0, "{g}");
                assert_eq!(full.schema(), want, "{g}");
                assert_eq!(none.schema(), want, "{g}");
                n += 1;
            }
        }
    }
    assert_eq!(n, 4 * 10 * 12);
}

#[test]
fn the_grid_table_is_a_result_without_its_statistics() {
    let b = runs(&[("c", 0, 100, Some(1.0))]);
    let r = request(r#"{"signal": ["value"], "statistics": ["mean"]}"#);
    let mut n = 0;
    for g in every_grid(&b) {
        for g in every_shape(&g) {
            let (out, _) = resample(&b, &g, &r).unwrap();
            let keep: Vec<usize> = (0..out.num_columns()).filter(|&i| out.schema().field(i).name() != "mean").collect();
            assert_eq!(g.table().unwrap(), out.project(&keep).unwrap(), "{g}");
            n += 1;
        }
    }
    assert_eq!(n, 10 * 12);
}

#[test]
fn bin_follows_zone_id() {
    let b = runs(&[("c", 0, 100, Some(1.0))]);
    let r = request(r#"{"signal": ["value"], "statistics": ["mean"]}"#);
    let g = grid(Some(&stranded_zones()), r#"{"bins": 2}"#);
    let names = |g: &Grid| resample(&b, g, &r).unwrap().0.schema().fields().iter().map(|f| f.name().clone()).collect::<Vec<_>>();
    assert_eq!(names(&g.with_zone_id().with_bin()), ["zone_id", "bin", "chrom", "start", "end", "mean"]);
    assert_eq!(names(&g.with_bin()), ["bin", "chrom", "start", "end", "mean"]);
    assert_eq!(names(&g.with_zone_id().with_bin().as_zones(false)), ["zone_id", "chrom", "start", "end", "mean"]);
    let bins = g.with_zone_id().with_bin().bins(10).unwrap().schema();
    assert_eq!(bins.fields().iter().map(|f| f.name().as_str()).collect::<Vec<_>>(), ["zone_id", "bin", "chrom", "start", "end"]);
}

#[test]
fn as_zones_then_as_runs_is_the_original() {
    let b = runs(&[("c", 0, 100, Some(1.0))]);
    let r = request(r#"{"signal": ["value"], "statistics": ["mean"]}"#);
    for g in every_grid(&b) {
        for g in [g.clone(), g.with_zone_id(), g.with_bin(), g.with_zone_id().with_bin()] {
            let back = g.as_zones(true).as_runs();
            assert_eq!(back.to_string(), g.to_string());
            let all = |g: &Grid| g.bins(1000).unwrap().collect::<Result<Vec<_>>>().unwrap();
            assert_eq!(all(&back), all(&g), "{g}");
            assert_eq!(resample(&b, &back, &r).unwrap(), resample(&b, &g, &r).unwrap(), "{g}");
        }
    }
}

#[test]
fn zone_id_survives_both_switches() {
    let b = runs(&[("c", 0, 100, Some(1.0))]);
    let r = request(r#"{"signal": ["value"], "statistics": ["mean"]}"#);
    let g = grid(Some(&stranded_zones()), r#"{"bins": 2}"#);
    let has = |g: &Grid| resample(&b, g, &r).unwrap().0.column_by_name("zone_id").is_some();
    assert!(!has(&g));
    assert!(has(&g.with_zone_id().as_zones(false)));
    assert!(has(&g.with_zone_id().as_zones(false).as_runs()));
    assert!(has(&g.as_zones(false).with_zone_id().as_runs()));
    assert!(has(&g.as_zones(true).with_zone_id()));
}

#[test]
fn with_bin_numbers_bins_in_the_zones_orientation() {
    let z = zones(&[("c", 0, 8, "+"), ("c", 0, 8, "-")]);
    let g = grid(Some(&z), r#"{"bins": 4, "orient": "strand"}"#).with_bin();
    let b = runs(&[("c", 0, 8, Some(1.0))]);
    let r = request(r#"{"signal": ["value"], "statistics": ["mean"]}"#);
    let (out, _) = resample(&b, &g, &r).unwrap();
    assert_eq!(col_i(&out, "bin"), [0, 1, 2, 3, 0, 1, 2, 3].map(Some));
    assert_eq!(col_i(&out, "start"), [0, 2, 4, 6, 6, 4, 2, 0].map(Some));
    // `bin` is a run-form column; the flag is kept in zone form.
    let (out, _) = resample(&b, &g.as_zones(false), &r).unwrap();
    assert!(out.column_by_name("bin").is_none());
    let (out, _) = resample(&b, &g.as_zones(false).as_runs(), &r).unwrap();
    assert_eq!(col_i(&out, "bin")[4], Some(0));
}

#[test]
fn zone_id_and_bin_are_unique_on_zero_width_bins() {
    let z = zones(&[("c", 10, 13, "+"), ("c", 20, 23, "+")]);
    let g = grid(Some(&z), r#"{"bins": 10}"#).with_zone_id().with_bin();
    let t = g.bins(100).unwrap().next().unwrap().unwrap();
    let (id, s, e, bin) = (col_i(&t, "zone_id"), col_i(&t, "start"), col_i(&t, "end"), col_i(&t, "bin"));
    let keys: std::collections::HashSet<_> = id.iter().zip(&bin).collect();
    assert_eq!(keys.len(), 20);
    let coords: std::collections::HashSet<_> = id.iter().zip(&s).zip(&e).collect();
    assert!(coords.len() < 20, "zero-width bins repeat their coordinates");
}

#[test]
fn a_minus_zone_runs_in_reverse_genomic_order() {
    let b = runs(&[("c", 0, 1, Some(1.0)), ("c", 1, 2, Some(2.0)), ("c", 2, 3, Some(3.0))]);
    let z = zones(&[("c", 0, 3, "-"), ("c", 0, 3, "?"), ("c", 0, 3, "+")]);
    let r = request(r#"{"signal": ["value"], "statistics": ["value"]}"#);
    let (out, _) = resample(&b, &grid(Some(&z), r#"{"bin_size": 1, "orient": "strand"}"#), &r).unwrap();
    assert_eq!(col_i(&out, "start"), [2, 1, 0, 0, 1, 2, 0, 1, 2].map(Some));
    assert_eq!(col_f(&out, "value"), [3.0, 2.0, 1.0, 1.0, 2.0, 3.0, 1.0, 2.0, 3.0].map(Some));
    // Unoriented, every zone is in genomic order.
    let (out, _) = resample(&b, &grid(Some(&z), r#"{"bin_size": 1}"#), &r).unwrap();
    assert_eq!(col_i(&out, "start"), [0, 1, 2, 0, 1, 2, 0, 1, 2].map(Some));
    // Through the general path too (not the one-base slice path).
    let r = request(r#"{"signal": ["value"], "statistics": ["mean"]}"#);
    let (out, _) = resample(&b, &grid(Some(&z), r#"{"bins": 3, "orient": "strand"}"#), &r).unwrap();
    assert_eq!(col_f(&out, "mean")[..3], [Some(3.0), Some(2.0), Some(1.0)]);
}

#[test]
fn bins_n_run_form_reshapes_to_the_zone_form_matrix() {
    let b = runs(&[("c", 0, 10, Some(1.0)), ("c", 10, 50, Some(2.0)), ("c", 50, 100, Some(5.0))]);
    let g = grid(Some(&stranded_zones()), r#"{"bins": 4, "orient": "strand"}"#);
    let r = request(r#"{"signal": ["value"], "statistics": ["mean"]}"#);
    let (flat, _) = resample(&b, &g, &r).unwrap();
    let (rows, _) = resample(&b, &g.as_zones(false), &r).unwrap();
    let flat = col_f(&flat, "mean");
    for (i, chunk) in flat.chunks(4).enumerate() {
        assert_eq!(chunk, list_f(&rows, "mean", i), "zone {i}");
    }
    assert_eq!(flat.len(), 4 * rows.num_rows());
}

#[test]
fn check_contigs_refuses_a_zone_on_a_missing_contig() {
    let g = grid(Some(&zones(&[("chr1", 0, 10, "+")])), r#"{"bin_size": 5}"#);
    let err = g.check_contigs(&[("1".into(), Some(100))]).unwrap_err();
    assert!(err.to_string().contains(r#"zone 0: unknown contig "chr1""#), "{err}");
    assert!(g.check_contigs(&[("chr1".into(), None)]).is_ok());
    // The checked grid takes the input's lengths, and keeps its shape.
    let checked = g.with_zone_id().as_zones(true).check_contigs(&[("chr1".into(), Some(8))]).unwrap();
    assert_eq!(checked.core.contigs, [("chr1".to_string(), Some(8))]);
    assert_eq!((checked.form, checked.zone_id), (Form::Zones { coords: true }, true));
}

#[test]
fn large_bin_sizes_and_counts() {
    // A bin_size at i64::MAX is one bin per zone; past it, and bins past
    // i32::MAX (a FixedSizeList's length), are refused.
    let z = zones(&[("c", 5, 15, "+")]);
    let g = grid(Some(&z), &format!(r#"{{"bin_size": {}}}"#, i64::MAX));
    assert_eq!(bins_of(&g), [("c".to_string(), 5, 15)]);
    for json in [format!(r#"{{"bin_size": {}}}"#, i64::MAX as u64 + 1), format!(r#"{{"bins": {}}}"#, i32::MAX as u64 + 1)] {
        let spec: GridJson = serde_json::from_str(&json).unwrap();
        let err = spec.build(Some(&z), None).unwrap_err();
        assert!(err.to_string().contains("must be at most"), "{err}");
    }
}

#[test]
fn the_builder_names_the_row_in_the_table_and_checks_an_empty_schema() {
    let mut b = GridBuilder::new(None, None, None).unwrap();
    b.push(&runs(&[("c", 0, 10, None), ("c", 5, 20, None)])).unwrap();
    let bad = runs(&[("c", 9, 5, None)]);
    let err = b.push(&bad).unwrap_err();
    assert!(err.to_string().contains("defining table row 2: end 5 is before start 9"), "{err}");
    let schema = Arc::new(Schema::new(vec![Field::new("x", DataType::Int64, true)]));
    let err = GridBuilder::check_schema(&schema).unwrap_err();
    assert!(err.to_string().contains(r#"the defining table has no column "chrom""#), "{err}");
    assert!(GridBuilder::check_schema(&bad.schema()).is_ok());
}

/// The bins of a grid, as `(chrom, start, end)`.
fn bins_of(g: &Grid) -> Vec<(String, i64, i64)> {
    let mut out = Vec::new();
    for t in g.bins(7).unwrap() {
        let t = t.unwrap();
        let chrom = t.column_by_name("chrom").unwrap().as_any_dictionary();
        let names: Vec<_> = chrom.values().as_string::<i32>().iter().map(|v| v.unwrap().to_string()).collect();
        let keys = crate::columns::dict_keys(chrom);
        for (i, (s, e)) in col_i(&t, "start").into_iter().zip(col_i(&t, "end")).enumerate() {
            out.push((names[keys[i]].clone(), s.unwrap(), e.unwrap()));
        }
    }
    out
}

#[test]
fn disjoin_equals_the_member_disjoin() {
    // Overlapping rows, an empty row, a row past its contig, a null locus
    // and a row on a contig that is not listed.
    let m = RecordBatch::try_from_iter(vec![
        ("chrom", Arc::new(StringArray::from(vec![Some("c"), Some("c"), Some("c"), Some("c"), None, Some("x")])) as ArrayRef),
        ("start", Arc::new(Int64Array::from(vec![Some(0), Some(5), Some(20), Some(90), Some(3), Some(0)])) as ArrayRef),
        ("end", Arc::new(Int64Array::from(vec![Some(10), Some(15), Some(20), Some(120), Some(4), Some(5)])) as ArrayRef),
    ])
    .unwrap();
    let cut = |pts: &[i64], c: &str| pts.windows(2).map(|p| (c.to_string(), p[0], p[1])).collect::<Vec<_>>();
    let build = |zones: Option<&RecordBatch>, contigs: Option<&[(String, Option<u64>)]>, parts: &[RecordBatch]| {
        let mut b = GridBuilder::new(zones, contigs, None).unwrap();
        for p in parts {
            b.push(p).unwrap();
        }
        bins_of(&b.build().unwrap())
    };
    let c100 = [("c".to_string(), Some(100))];
    // Given contigs: the rows are cut to `c`'s length, and `x` is dropped.
    assert_eq!(build(None, Some(&c100), std::slice::from_ref(&m)), cut(&[0, 5, 10, 15, 90, 100], "c"));
    // Without: the contigs are the table's, each ending at its last end.
    let mut want = cut(&[0, 5, 10, 15, 90, 120], "c");
    want.extend(cut(&[0, 5], "x"));
    assert_eq!(build(None, None, std::slice::from_ref(&m)), want);
    // With zones, each zone is cut at the edges inside it.
    let z = zones(&[("c", 8, 95, "+"), ("c", 30, 40, "+")]);
    let mut want = cut(&[8, 10, 15, 90, 95], "c");
    want.extend(cut(&[30, 40], "c"));
    assert_eq!(build(Some(&z), None, std::slice::from_ref(&m)), want);
    assert_eq!(build(Some(&z), Some(&c100), std::slice::from_ref(&m)), want);
    // Two pushes equal one.
    assert_eq!(build(None, None, &[m.slice(0, 3), m.slice(3, 3)]), build(None, None, std::slice::from_ref(&m)));
    // A rasterize over the disjoin of its own input is the depth.
    let mut b = GridBuilder::new(None, Some(&c100), None).unwrap();
    b.push(&m).unwrap();
    let (out, _) = rasterize(&m, &b.build().unwrap(), &request(r#"{"aggregates": ["count"]}"#)).unwrap();
    assert_eq!(col_i(&out, "count"), [1, 2, 1, 0, 1].map(Some));
    // A disjoin given contigs refuses a zone on another.
    let err = GridBuilder::new(Some(&zones(&[("d", 0, 5, "+")])), Some(&c100), None).err().unwrap();
    assert!(err.to_string().contains(r#"zone 0: unknown contig "d""#), "{err}");
}

#[test]
fn a_zoneless_disjoin_ends_at_the_known_length_or_the_last_end() {
    let m = runs(&[("c", 0, 40, None), ("d", 0, 40, None)]);
    let contigs = [("c".to_string(), Some(100)), ("d".to_string(), None), ("e".to_string(), None)];
    let mut b = GridBuilder::new(None, Some(&contigs), None).unwrap();
    b.push(&m).unwrap();
    let g = b.build().unwrap();
    assert_eq!(bins_of(&g), [("c".to_string(), 0, 40), ("c".to_string(), 40, 100), ("d".to_string(), 0, 40)]);
    // `e` has neither a length nor a row: it is the zone [0, 0), with no
    // bins, and keeps its position as zone_id.
    let (out, _) = rasterize(&m, &g.as_zones(false).with_zone_id(), &request(r#"{"aggregates": ["count"]}"#)).unwrap();
    assert_eq!((col_i(&out, "zone_id"), col_i(&out, "end")), (vec![Some(0), Some(1), Some(2)], vec![Some(100), Some(40), Some(0)]));
    assert_eq!(list_row(&out, "count", 2).len(), 0);
}

/// No result carries table metadata, in any layout.
#[test]
fn results_have_no_schema_label() {
    let b = runs(&[("c", 0, 100, Some(1.0))]);
    let r = request(r#"{"signal": ["value"], "statistics": ["mean"]}"#);
    let z = stranded_zones();
    let zone_disjoin = serde_json::from_str::<GridJson>(r#""disjoin""#).unwrap().build(Some(&z), Some(&b)).unwrap();
    let grids = [
        grid(None, r#"{"bin_size": 10, "contigs": [["c", 100]]}"#),
        grid(Some(&z), r#"{"bin_size": 10}"#),
        grid(Some(&z), r#"{"bins": 4}"#),
        grid(Some(&z), r#"{"edges": "breaks"}"#),
        zone_disjoin,
    ];
    for g in grids {
        for g in [g.with_zone_id(), g.as_zones(false), g.as_zones(true), g] {
            assert!(resample(&b, &g, &r).unwrap().0.schema().metadata().is_empty(), "{g}");
        }
    }
}

#[test]
fn coords_give_starts_and_ends_and_no_bin_size() {
    let b = runs(&[("c", 0, 100, Some(1.0))]);
    let r = request(r#"{"signal": ["value"], "statistics": ["mean"]}"#);
    let z = zones(&[("c", 0, 25, "+"), ("c", 0, 25, "-")]);
    let (out, _) = resample(&b, &grid(Some(&z), r#"{"bin_size": 10, "orient": "strand"}"#).as_zones(true), &r).unwrap();
    let names: Vec<String> = out.schema().fields().iter().map(|f| f.name().clone()).collect();
    assert_eq!(names, ["chrom", "start", "end", "reversed", "starts", "ends", "mean"]);
    let li = |n: &str, row: usize| list_row(&out, n, row).as_primitive::<Int64Type>().values().to_vec();
    assert_eq!((li("starts", 0), li("ends", 0)), (vec![0, 10, 20], vec![10, 20, 25]));
    assert_eq!((li("starts", 1), li("ends", 1)), (vec![20, 10, 0], vec![25, 20, 10]));
    assert!(matches!(out.schema().field_with_name("starts").unwrap().data_type(), DataType::LargeList(_)));
    let (out, _) = resample(&b, &grid(Some(&z), r#"{"bins": 3}"#).as_zones(true), &r).unwrap();
    assert_eq!(out.schema().field_with_name("ends").unwrap().data_type(), &DataType::FixedSizeList(Arc::new(Field::new("item", DataType::Int64, false)), 3));
}

#[test]
fn bin_size_is_the_smallest_bin() {
    let z = zones(&[("c", 0, 10, "+"), ("c", 0, 21, "+")]);
    assert_eq!(grid(Some(&z), r#"{"bin_size": 7}"#).bin_size().unwrap(), 7);
    assert_eq!(grid(Some(&z), r#"{"bins": 4}"#).bin_size().unwrap(), 2);
    let edges = arrow_array::ListArray::from_iter_primitive::<Int64Type, _, _>(vec![Some(vec![Some(0), Some(3), Some(10)])]);
    let e = RecordBatch::try_from_iter(vec![("chrom", Arc::new(StringArray::from(vec!["c"])) as ArrayRef), ("breaks", Arc::new(edges) as ArrayRef)]).unwrap();
    assert_eq!(grid(Some(&e), r#"{"edges": "breaks"}"#).bin_size().unwrap(), 3);
    let d = serde_json::from_str::<GridJson>(r#""disjoin""#).unwrap().build(Some(&z), Some(&runs(&[]))).unwrap();
    assert!(d.bin_size().unwrap_err().to_string().contains("a disjoin grid has no bin size"));
    assert_eq!(grid(Some(&zones(&[("c", 0, 10, "+"), ("c", 5, 5, "+")])), r#"{"bins": 4}"#).bin_size().unwrap(), 0);
    assert!(grid(Some(&zones(&[])), r#"{"bins": 4}"#).bin_size().unwrap_err().to_string().contains("the grid has no bins"));
}

#[test]
fn bins_streams_in_batches() {
    let g = grid(Some(&zones(&[("c", 0, 40, "+"), ("c", 50, 110, "-")])), r#"{"bin_size": 10, "orient": "strand"}"#).with_zone_id().with_bin();
    let batches: Vec<RecordBatch> = g.bins(3).unwrap().collect::<Result<_>>().unwrap();
    assert_eq!(batches.iter().map(|b| b.num_rows()).collect::<Vec<_>>(), [3, 3, 3, 1]);
    let all = arrow_select::concat::concat_batches(&batches[0].schema(), &batches).unwrap();
    // The key columns of any run-form result over the grid.
    let (out, _) = rasterize(&runs(&[("c", 0, 5, None)]), &g, &request(r#"{"aggregates": ["count"]}"#)).unwrap();
    for c in ["zone_id", "chrom", "start", "end", "bin"] {
        assert_eq!(all.column_by_name(c).unwrap().as_ref(), out.column_by_name(c).unwrap().as_ref(), "{c}");
    }
    // A grid with no bins gives no batch, and keeps its schema.
    let none = grid(Some(&zones(&[])), r#"{"bin_size": 10}"#);
    let b = none.bins(3).unwrap();
    assert_eq!(b.schema().fields().len(), 3);
    assert_eq!(b.count(), 0);
}

#[test]
fn grid_is_send_and_sync() {
    fn shared<T: Send + Sync + Clone>() {}
    shared::<Grid>();
}

#[test]
fn grid_display() {
    let z = stranded_zones();
    assert_eq!(grid(None, r#"{"bin_size": 1000, "contigs": [["c", 10], ["d", 20]]}"#).to_string(), "Grid(bin_size=1000, 2 contigs, runs)");
    assert_eq!(grid(Some(&z), r#"{"bins": 100, "orient": "strand"}"#).as_zones(false).with_zone_id().to_string(), r#"Grid(bins=100, 3 zones, orient="strand", zones, zone_id)"#);
    let d = serde_json::from_str::<GridJson>(r#""disjoin""#).unwrap().build(Some(&z.slice(0, 1)), Some(&runs(&[]))).unwrap();
    assert_eq!(d.as_zones(true).with_zone_id().with_bin().to_string(), "Grid(disjoin, 1 zone, zones(coords), zone_id, bin)");
}

#[test]
fn a_deep_pileup_does_not_overflow() {
    let b = runs(&vec![("c", 0, 10, None); 40_000]);
    let (out, _) = call(rasterize, &b, None, r#"{"contigs": [["c", 10]], "grid": {"disjoin": true}, "aggregates": ["count"]}"#).unwrap();
    assert_eq!(col_i(&out, "count"), [Some(40_000)]);
}

#[test]
fn repeated_zones_stay_apart() {
    let b = runs(&[("c", 0, 10, None)]);
    let g = grid(Some(&zones(&[("c", 0, 20, "+"), ("c", 0, 20, "+")])), r#"{"bins": 1}"#).with_zone_id();
    let (out, _) = rasterize(&b, &g, &request(r#"{"aggregates": ["count"]}"#)).unwrap();
    assert_eq!((col_i(&out, "zone_id"), col_i(&out, "count")), (vec![Some(0), Some(1)], vec![Some(1), Some(1)]));
}

/// Two 100-base bins merge exactly into the 200-base bin, with NaN bases
/// counted apart and a gap left out.
#[test]
fn merging_two_bins_gives_the_whole_bin() {
    let stats = r#"["bases_covered", "nan_count", "sum", "sum_squares", "min", "max"]"#;
    let at = |b: &RecordBatch, f: Op, w: i64| call(f, b, None, &format!(r#"{{"contigs": [["c", 200]], "grid": {{"bin_size": {w}}}, "statistics": {stats}{}}}"#, if b.column_by_name("sum").is_none() { r#", "signal": ["value"]"# } else { "" })).unwrap().0;
    for third in [Some(("c", 120, 200, Some(1.0))), None] {
        let mut rows = vec![("c", 0, 50, Some(2.0)), ("c", 50, 60, Some(f64::NAN))];
        rows.extend(third);
        let b = runs(&rows);
        let (whole, halves) = (at(&b, resample, 200), at(&b, resample, 100));
        let merged = at(&halves, resample_summaries, 200);
        for n in ["bases_covered", "nan_count"] {
            assert_eq!(col_i(&merged, n), col_i(&whole, n), "{n}");
        }
        for n in ["sum", "sum_squares", "min", "max"] {
            assert_eq!(col_f(&merged, n), col_f(&whole, n), "{n}");
        }
        if third.is_some() {
            assert_eq!((col_i(&whole, "bases_covered"), col_i(&whole, "nan_count")), (vec![Some(140)], vec![Some(10)]));
            assert_eq!((col_f(&whole, "sum"), col_f(&whole, "sum_squares")), (vec![Some(180.0)], vec![Some(280.0)]));
        } else {
            assert_eq!(col_f(&halves, "min"), [Some(2.0), None]);
        }
    }
}

#[test]
fn bad_edges_are_refused() {
    let table = |edges: Vec<i64>, end: i64| {
        let list = arrow_array::ListArray::from_iter_primitive::<Int64Type, _, _>(vec![Some(edges.into_iter().map(Some).collect::<Vec<_>>())]);
        let cols: Vec<(&str, ArrayRef)> = vec![("chrom", Arc::new(StringArray::from(vec!["c"]))), ("start", Arc::new(Int64Array::from(vec![100]))), ("end", Arc::new(Int64Array::from(vec![end]))), ("breaks", Arc::new(list))];
        RecordBatch::try_from_iter(cols).unwrap()
    };
    let build = |z: &RecordBatch| Grid::new(Some(z), &GridParams::new(GridSpec::Edges("breaks".into())));
    assert!(build(&table(vec![100, 130, 160, 200], 200)).is_ok());
    assert!(build(&table(vec![100, 130, 160, 200], 210)).unwrap_err().to_string().contains("disagrees"));
    assert!(build(&table(vec![100, 160, 130, 200], 200)).unwrap_err().to_string().contains("strictly increasing"));
}

#[test]
fn the_input_is_canonical_and_its_signal_a_number() {
    let b = runs(&[("c", 0, 10, Some(1.0))]);
    let fields: Vec<Field> = b.schema().fields().iter().map(|f| if f.name() == "start" { f.as_ref().clone().with_metadata(HashMap::from([("composeq:base".to_string(), "1".to_string())])) } else { f.as_ref().clone() }).collect();
    let one = RecordBatch::try_new(Arc::new(Schema::new(fields)), b.columns().to_vec()).unwrap();
    let r = r#"{"contigs": [["c", 10]], "grid": {"bins": 1}, "aggregates": ["count"]}"#;
    assert!(call(rasterize, &one, None, r).unwrap_err().to_string().contains("labeled 1-based"));
    let mut fields: Vec<Field> = b.schema().fields().iter().map(|f| f.as_ref().clone()).collect();
    let mut cols = b.columns().to_vec();
    fields.push(Field::new("text", DataType::Utf8, true));
    cols.push(Arc::new(StringArray::from(vec!["ACGTACGTAC"])));
    let text = RecordBatch::try_new(Arc::new(Schema::new(fields)), cols).unwrap();
    assert!(call(resample, &text, None, r#"{"contigs": [["c", 10]], "grid": {"bins": 1}, "signal": ["text"], "statistics": ["mean"]}"#).is_err());
}
