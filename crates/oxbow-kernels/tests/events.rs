//! Members from records, on batches built here.

use std::sync::Arc;

use arrow_array::builder::{Float64Builder, Int32Builder, Int64Builder, ListBuilder, StringBuilder, StructBuilder, UInt16Builder, UInt32Builder};
use arrow_array::cast::AsArray;
use arrow_array::types::{Float64Type, Int8Type, Int64Type};
use oxbow_kernels::events::Position;
use arrow_array::{Array, ArrayRef, RecordBatch};
use arrow_schema::{DataType, Field, Fields, Schema};
use oxbow_kernels::events::{EventRequest, run};

/// A read: chrom, start, end, strand, flags, CIGAR, template length, weight.
struct Read(&'static str, i64, i64, &'static str, u16, Option<&'static str>, i32, f64);

fn reads(rows: &[Read]) -> RecordBatch {
    let op_fields = Fields::from(vec![Field::new("op", DataType::Utf8, false), Field::new("len", DataType::UInt32, false)]);
    let mut name = StringBuilder::new();
    let mut chrom = StringBuilder::new();
    let mut start = Int64Builder::new();
    let mut end = Int64Builder::new();
    let mut strand = StringBuilder::new();
    let mut flags = UInt16Builder::new();
    let mut cigar = ListBuilder::new(StructBuilder::from_fields(op_fields.clone(), 8)).with_field(Field::new("item", DataType::Struct(op_fields.clone()), false));
    let mut tlen = Int32Builder::new();
    let mut weight = Float64Builder::new();
    for (i, r) in rows.iter().enumerate() {
        name.append_value(format!("read{i}"));
        chrom.append_value(r.0);
        start.append_value(r.1);
        end.append_value(r.2);
        strand.append_value(r.3);
        flags.append_value(r.4);
        match r.5 {
            Some(c) => {
                let s = cigar.values();
                let mut n = 0u32;
                for ch in c.chars() {
                    if let Some(d) = ch.to_digit(10) {
                        n = n * 10 + d;
                    } else {
                        s.field_builder::<StringBuilder>(0).unwrap().append_value(ch.to_string());
                        s.field_builder::<UInt32Builder>(1).unwrap().append_value(n);
                        s.append(true);
                        n = 0;
                    }
                }
                cigar.append(true);
            }
            None => cigar.append_null(),
        }
        tlen.append_value(r.6);
        weight.append_value(r.7);
    }
    let fields = vec![
        Field::new("name", DataType::Utf8, false),
        Field::new("chrom", DataType::Utf8, false),
        Field::new("start", DataType::Int64, false),
        Field::new("end", DataType::Int64, false),
        Field::new("strand", DataType::Utf8, false),
        Field::new("flags", DataType::UInt16, false),
        Field::new("cigar", DataType::List(Arc::new(Field::new("item", DataType::Struct(op_fields), false))), true),
        Field::new("template_length", DataType::Int32, false),
        Field::new("w", DataType::Float64, false),
    ];
    let columns: Vec<ArrayRef> = vec![
        Arc::new(name.finish()),
        Arc::new(chrom.finish()),
        Arc::new(start.finish()),
        Arc::new(end.finish()),
        Arc::new(strand.finish()),
        Arc::new(flags.finish()),
        Arc::new(cigar.finish()),
        Arc::new(tlen.finish()),
        Arc::new(weight.finish()),
    ];
    RecordBatch::try_new(Arc::new(Schema::new(fields)), columns).unwrap()
}

fn request(position: Position) -> EventRequest {
    EventRequest { position, start_shift: 0, end_shift: 0, weight: None, spliced: false, stranded: None }
}

/// Members as (chrom, start, end, strand).
fn members(b: &RecordBatch) -> Vec<(String, i64, i64, Option<String>)> {
    let chrom = b.column_by_name("chrom").unwrap().as_string::<i32>();
    let start = b.column_by_name("start").unwrap().as_primitive::<Int64Type>();
    let end = b.column_by_name("end").unwrap().as_primitive::<Int64Type>();
    let strand = b.column_by_name("strand").map(|s| {
        let d = s.as_dictionary::<Int8Type>();
        (0..s.len()).map(|i| d.values().as_string::<i32>().value(d.keys().value(i) as usize).to_string()).collect::<Vec<_>>()
    });
    (0..b.num_rows()).map(|i| (chrom.value(i).to_string(), start.value(i), end.value(i), strand.as_ref().map(|s| s[i].clone()))).collect()
}

fn m(s: i64, e: i64, strand: Option<&str>) -> (String, i64, i64, Option<String>) {
    ("chr".into(), s, e, strand.map(String::from))
}

fn unstranded(position: Position) -> EventRequest {
    EventRequest { stranded: Some(false), ..request(position) }
}

#[test]
fn case_1_deletion_covered() {
    let b = reads(&[Read("chr", 100, 122, "+", 0, Some("10M2D10M"), 0, 1.0)]);
    assert_eq!(members(&run(&b, &unstranded(Position::Span)).unwrap()), vec![m(100, 122, None)]);
}

#[test]
fn case_2_intron_refused_then_skipped() {
    let b = reads(&[Read("chr", 100, 220, "+", 0, Some("10M100N10M"), 0, 1.0)]);
    let err = run(&b, &unstranded(Position::Span)).unwrap_err().to_string();
    assert!(err.contains("read0") && err.contains("set spliced to true"), "{err}");
    assert!(!err.contains("spliced = true") && !err.contains("pass "), "{err}");
    let out = run(&b, &EventRequest { spliced: true, ..unstranded(Position::Span) }).unwrap();
    assert_eq!(members(&out), vec![m(100, 110, None), m(210, 220, None)]);
}

#[test]
fn case_3_overlapping_mates_count_twice() {
    let b = reads(&[Read("chr", 100, 150, "+", 0x63, Some("50M"), 70, 1.0), Read("chr", 120, 170, "-", 0x93, Some("50M"), -70, 1.0)]);
    let out = run(&b, &request(Position::Span)).unwrap();
    assert_eq!(members(&out), vec![m(100, 150, Some("+")), m(120, 170, Some("-"))]);
    // Depth is the members rasterized on a disjoin grid.
    let out = run(&b, &unstranded(Position::Span)).unwrap();
    use oxbow_kernels::raster;
    let mut grid = raster::GridBuilder::new(None, Some(&[("chr".into(), Some(1000))]), None).unwrap();
    grid.push(&out).unwrap();
    let rq: raster::Request = serde_json::from_value(serde_json::json!({"aggregates": ["count"]})).unwrap();
    let (cells, _) = raster::rasterize(&out, &grid.build().unwrap(), &rq).unwrap();
    // The gaps are bins of count 0; keep the covered ones.
    let cells = oxbow_kernels::expr::filter_batch(&cells, "count > 0").unwrap();
    let col = |n: &str| cells.column_by_name(n).unwrap().as_primitive::<Int64Type>().values().to_vec();
    assert_eq!((col("start"), col("end"), col("count")), (vec![100, 120, 150], vec![120, 150, 170], vec![1, 2, 1]));
}

#[test]
fn case_4_unmapped_records_give_no_members() {
    let b = reads(&[
        Read("chr", 100, 150, "+", 0, Some("50M"), 0, 1.0),
        Read("chr", 100, 150, "+", 0x100, Some("50M"), 0, 1.0),
        Read("chr", 100, 150, "+", 0x4, None, 0, 1.0),
    ]);
    assert_eq!(run(&b, &unstranded(Position::Span)).unwrap().num_rows(), 2);
}

#[test]
fn case_6_reverse_read_five_prime_end() {
    let b = reads(&[Read("chr", 100, 150, "-", 0x10, Some("50M"), 0, 1.0)]);
    assert_eq!(members(&run(&b, &request(Position::FivePrime)).unwrap()), vec![m(149, 150, Some("-"))]);
    assert_eq!(members(&run(&b, &request(Position::ThreePrime)).unwrap()), vec![m(100, 101, Some("-"))]);
    // The strand column decides when present; flags alone decide when it is absent.
    let no_strand = b.project(&[0, 1, 2, 3, 5, 6, 7, 8]).unwrap();
    assert_eq!(members(&run(&no_strand, &request(Position::FivePrime)).unwrap()), vec![m(149, 150, Some("-"))]);
}

#[test]
fn case_7_tn5_shift_moves_the_right_end() {
    let b = reads(&[Read("chr", 100, 150, "+", 0, Some("50M"), 0, 1.0), Read("chr", 100, 150, "-", 0x10, Some("50M"), 0, 1.0)]);
    let tn5 = EventRequest { start_shift: 4, end_shift: -4, ..request(Position::FivePrime) };
    assert_eq!(members(&run(&b, &tn5).unwrap()), vec![m(104, 105, Some("+")), m(145, 146, Some("-"))]);
    let archr = EventRequest { end_shift: -5, ..tn5 };
    assert_eq!(members(&run(&b, &archr).unwrap()), vec![m(104, 105, Some("+")), m(144, 145, Some("-"))]);
    // Shifts are an error under midpoint and span.
    assert!(run(&b, &EventRequest { start_shift: 4, ..request(Position::Span) }).is_err());
    assert!(run(&b, &EventRequest { end_shift: -4, ..request(Position::Midpoint) }).is_err());
}

#[test]
fn case_8_a_member_off_the_contig_is_left_to_the_kernel() {
    let b = reads(&[Read("chr", 0, 50, "+", 0, Some("50M"), 0, 1.0)]);
    let out = run(&b, &EventRequest { start_shift: -4, ..request(Position::FivePrime) }).unwrap();
    assert_eq!(members(&out), vec![m(-4, -3, Some("+"))]);
}

#[test]
fn case_10_midpoint_parity_and_which_mate() {
    let pair = |tlen: i32| reads(&[Read("chr", 100, 150, "+", 0x63, Some("50M"), tlen, 1.0), Read("chr", 100 + tlen as i64 - 50, 100 + tlen as i64, "-", 0x93, Some("50M"), -tlen, 1.0)]);
    let out = run(&pair(10), &request(Position::Midpoint)).unwrap();
    assert_eq!(members(&out), vec![m(104, 105, None)]);
    assert!(out.column_by_name("strand").is_none(), "midpoint output has no strand column");
    assert_eq!(members(&run(&pair(11), &request(Position::Midpoint)).unwrap()), vec![m(105, 106, None)]);
    assert!(run(&pair(10), &EventRequest { stranded: Some(true), ..request(Position::Midpoint) }).is_err());
    // The positive-TLEN mate may be the reverse one: the fragment is then [end - tlen, end).
    let b = reads(&[Read("chr", 140, 150, "-", 0x93, Some("10M"), 10, 1.0)]);
    assert_eq!(members(&run(&b, &request(Position::Midpoint)).unwrap()), vec![m(144, 145, None)]);
}

#[test]
fn case_14_unstranded_pooling() {
    let b = reads(&[Read("chr", 149, 200, "+", 0, Some("51M"), 0, 1.0), Read("chr", 100, 150, "-", 0x10, Some("50M"), 0, 1.0)]);
    let out = run(&b, &unstranded(Position::FivePrime)).unwrap();
    assert_eq!(members(&out), vec![m(149, 150, None), m(149, 150, None)]);
    assert!(out.column_by_name("strand").is_none());
}

#[test]
fn weights_are_carried() {
    let b = reads(&[Read("chr", 100, 150, "+", 0, Some("50M"), 0, 0.5), Read("chr", 120, 170, "+", 0, Some("50M"), 0, 2.0)]);
    let out = run(&b, &EventRequest { weight: Some("w * 10".into()), ..unstranded(Position::Span) }).unwrap();
    assert_eq!(out.column_by_name("weight").unwrap().as_primitive::<Float64Type>().values().to_vec(), vec![5.0, 20.0]);
}

#[test]
fn no_records_give_no_members() {
    for position in [Position::Span, Position::FivePrime, Position::Midpoint] {
        assert_eq!(run(&reads(&[]), &EventRequest { stranded: Some(false), ..request(position) }).unwrap().num_rows(), 0, "{position:?}");
    }
}

#[test]
fn midpoint_needs_template_length() {
    let b = reads(&[Read("chr", 100, 150, "+", 0x63, Some("50M"), 70, 1.0)]);
    let without = b.project(&(0..b.num_columns()).filter(|&i| b.schema().field(i).name() != "template_length").collect::<Vec<_>>()).unwrap();
    let err = run(&without, &request(Position::Midpoint)).unwrap_err().to_string();
    assert!(err.contains("template_length") && err.contains("midpoint"), "{err}");
    // The check is on the schema, so an empty table without the column fails too.
    let err = run(&without.slice(0, 0), &request(Position::Midpoint)).unwrap_err().to_string();
    assert!(err.contains("template_length"), "{err}");
    assert_eq!(run(&b, &request(Position::Midpoint)).unwrap().num_rows(), 1);
}

#[test]
fn an_input_column_named_weight_is_not_read_as_the_weight() {
    // The weight is computed into `__weight`, which replaces an
    // input column of that name.
    let b = reads(&[Read("chr", 100, 150, "+", 0, None, 0, 2.0)]);
    let mut fields: Vec<Field> = b.schema().fields().iter().map(|f| f.as_ref().clone()).collect();
    fields.push(Field::new("__weight", DataType::Float64, false));
    let mut columns = b.columns().to_vec();
    columns.push(Arc::new(arrow_array::Float64Array::from(vec![7.0])));
    let b = RecordBatch::try_new(Arc::new(Schema::new(fields)), columns).unwrap();
    let out = run(&b, &EventRequest { weight: Some("w".into()), ..unstranded(Position::Span) }).unwrap();
    assert_eq!(out.column_by_name("weight").unwrap().as_primitive::<Float64Type>().values().to_vec(), vec![2.0]);
}
