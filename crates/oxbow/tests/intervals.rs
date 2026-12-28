//! `table_intervals`: the rows of a table of intervals, checked.

use std::collections::HashMap;
use std::sync::Arc;

use arrow_array::{ArrayRef, Int64Array, RecordBatch, StringArray};
use arrow_schema::{DataType, Field, Schema};
use oxbow::options::{OPEN_END, Region};

fn table(chrom: Vec<Option<&str>>, start: Vec<Option<i64>>, end: Vec<Option<i64>>) -> RecordBatch {
    let columns: Vec<ArrayRef> = vec![Arc::new(StringArray::from(chrom)), Arc::new(Int64Array::from(start)), Arc::new(Int64Array::from(end))];
    RecordBatch::try_from_iter(["chrom", "start", "end"].into_iter().zip(columns)).unwrap()
}

fn error(batch: &RecordBatch) -> String {
    oxbow::table_intervals(batch).unwrap_err().to_string()
}

#[test]
fn rows_become_loci_and_a_null_end_is_open() {
    let got = oxbow::table_intervals(&table(vec![Some("c1"), Some("c2")], vec![Some(0), Some(5)], vec![Some(10), None])).unwrap();
    assert_eq!(got, vec![Region::locus("c1", 0, 10), Region::locus("c2", 5, OPEN_END)]);
}

#[test]
fn bad_rows_are_named() {
    let e = error(&table(vec![Some("c1"), None], vec![Some(0), Some(1)], vec![Some(5), Some(6)]));
    assert!(e.contains("row at index 1: the chrom is null"), "{e}");
    let e = error(&table(vec![Some("c1"), Some("c1")], vec![Some(0), None], vec![Some(5), Some(6)]));
    assert!(e.contains("row at index 1: the start is null"), "{e}");
    let e = error(&table(vec![Some("c1")], vec![Some(-1)], vec![Some(5)]));
    assert!(e.contains("row at index 0: bad region") && e.contains("at least 0"), "{e}");
    let e = error(&table(vec![Some("c1")], vec![Some(8)], vec![Some(5)]));
    assert!(e.contains("the end must be at least the start"), "{e}");
}

#[test]
fn a_missing_column_or_a_one_based_start_is_refused() {
    let only_chrom = RecordBatch::try_from_iter([("chrom", Arc::new(StringArray::from(vec!["c1"])) as ArrayRef)]).unwrap();
    assert!(error(&only_chrom).contains("missing start, end"));

    let base = table(vec![Some("c1")], vec![Some(1)], vec![Some(5)]);
    let one_based = Field::new("start", DataType::Int64, true).with_metadata(HashMap::from([("composeq:base".to_string(), "1".to_string())]));
    let schema = Schema::new(vec![base.schema().field(0).clone(), one_based, base.schema().field(2).clone()]);
    let labeled = RecordBatch::try_new(Arc::new(schema), base.columns().to_vec()).unwrap();
    assert!(error(&labeled).contains("1-based"));
}
