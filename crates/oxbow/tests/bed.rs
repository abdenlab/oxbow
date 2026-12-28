//! BED records: the locus and block checks, UTF-8, and
//! which columns 1-based output shifts.

use arrow_array::Array;
use arrow_array::cast::AsArray;
use arrow_array::types::Int64Type;
use oxbow::bed::{BedBuilder, BedLayout};
use oxbow::options::{Region, Table};
use oxbow::scan::{ScanOptions, drive};
use oxbow::seq::header_parts;
use oxbow::bed::{BedOptions, BedTable};

fn builder(standard: usize) -> BedBuilder {
    BedBuilder::new(&[], &BedLayout::standard(standard, false), 8).unwrap()
}

/// A BED12 line's fields after the locus, with the given blocks.
fn bed12<'a>(count: &'a [u8], sizes: &'a [u8], starts: &'a [u8]) -> Vec<&'a [u8]> {
    vec![b"x", b"0", b"+", b"100", b"200", b"0", count, sizes, starts]
}

#[test]
fn an_end_before_the_start_is_an_error() {
    let err = builder(3).push("c1", 10, 5, &[]).unwrap_err();
    assert!(err.to_string().contains("end is before the start"), "{err}");
    builder(3).push("c1", 5, 5, &[]).expect("an empty interval is allowed");
}

#[test]
fn blocks_must_lie_inside_the_interval_in_order() {
    let mut b = builder(12);
    b.push("c1", 100, 200, &bed12(b"2", b"10,20,", b"0,80,")).expect("blocks that fit");
    let cases: [(&[u8], &[u8], &str); 4] = [
        (b"10,30", b"0,80", "extends past the end"),
        (b"10,20", b"50,0", "starts before the end of the block before it"),
        (b"60,20", b"0,50", "starts before the end of the block before it"),
        (b"10,20", b"0,-5", "negative offset or size"),
    ];
    for (sizes, starts, msg) in cases {
        let err = builder(12).push("c1", 100, 200, &bed12(b"2", sizes, starts)).unwrap_err();
        assert!(err.to_string().contains(msg), "{sizes:?} {starts:?}: {err}");
    }
    let err = builder(12).push("c1", 100, 200, &bed12(b"3", b"10,20", b"0,80")).unwrap_err();
    assert!(err.to_string().contains("blockCount is 3"), "{err}");
}

#[test]
fn invalid_utf8_is_an_error_not_a_replacement() {
    let err = builder(4).push("c1", 0, 10, &[b"bad\xff"]).unwrap_err();
    assert!(err.to_string().contains("not UTF-8"), "{err}");
    let mut b = BedBuilder::new(&[], &BedLayout::standard(3, true), 8).unwrap();
    assert!(b.push("c1", 0, 10, &[b"extra\xfe"]).is_err(), "the rest column is checked too");
    assert!(header_parts(b"read1 desc\xff").is_err(), "a FASTA or FASTQ header too");
    assert_eq!(header_parts(b"read1  some text ").unwrap(), ("read1".to_string(), Some("some text".to_string())));
}

/// Without an index, a BED lists no contigs, though its records lie on
/// some, so a predicate on the locus does not narrow the read.
#[test]
fn without_an_index_the_contig_list_is_not_complete() {
    use oxbow::locus::{Cmp, LocusPredicate};
    let p = LocusPredicate::And(vec![LocusPredicate::Chrom(vec!["chr1".into()]), LocusPredicate::Start(Cmp::Lt, 1_000_000)]);
    let indexed = BedTable::open(Some(include_bytes!("../../../fixtures/sample.bed.gz.tbi")), BedOptions::default()).unwrap();
    assert!(indexed.contigs_complete());
    assert!(p.loci_in(&indexed).is_some_and(|l| !l.intervals("chr1").is_empty()));
    let plain = BedTable::open(None, BedOptions::default()).unwrap();
    assert!(!plain.contigs_complete() && plain.contigs().is_empty());
    assert_eq!(p.loci_in(&plain), None);
}

/// `loci_in` reads the table's `start` label: on a 1-based table, a
/// bound on `start` is moved back to 0-based.
#[test]
fn loci_in_follows_a_one_based_start() {
    use oxbow::locus::{Cmp, LocusPredicate};
    let p = LocusPredicate::And(vec![LocusPredicate::Chrom(vec!["chr1".into()]), LocusPredicate::Start(Cmp::Ge, 101), LocusPredicate::Start(Cmp::Le, 200)]);
    let index = include_bytes!("../../../fixtures/sample.bed.gz.tbi");
    let zero = BedTable::open(Some(index), BedOptions::default()).unwrap();
    let opts: BedOptions = serde_json::from_str(r#"{"coords": "11"}"#).unwrap();
    let one = BedTable::open(Some(index), opts).unwrap();
    assert_eq!(p.loci_in(&zero).unwrap().intervals("chr1"), vec![(101, 201)]);
    assert_eq!(p.loci_in(&one).unwrap().intervals("chr1"), vec![(100, 200)]);
}

/// Scan a whole plain-text BED from memory.
fn scan_all(table: &BedTable, text: &[u8]) -> Vec<arrow_array::RecordBatch> {
    let mut scan = table.scan(&Region::All, &ScanOptions::default()).unwrap();
    drive(scan.as_mut(), |(s, e)| Ok(text[(s as usize).min(text.len())..(e as usize).min(text.len())].to_vec())).unwrap()
}

#[test]
fn one_based_output_shifts_only_the_positions_bed_defines() {
    let opts: BedOptions = serde_json::from_str(r#"{"schema": "bed8", "fields": [["summit_pos", "i64"], ["peak_start", "i64"]], "coords": "11"}"#).unwrap();
    let table = BedTable::open(None, opts).unwrap();
    let text = b"c1\t10\t50\tx\t0\t+\t20\t40\t5\t7\n";
    let batch = &scan_all(&table, text)[0];
    let int = |name: &str| batch.column_by_name(name).unwrap().as_primitive::<Int64Type>().value(0);
    let base = |name: &str| batch.schema().field_with_name(name).unwrap().metadata().get("composeq:base").cloned();
    assert_eq!((int("start"), int("end"), int("thick_start"), int("thick_end")), (11, 50, 21, 40));
    assert_eq!((base("start").as_deref(), base("thick_start").as_deref()), (Some("1"), Some("1")));
    assert_eq!((int("summit_pos"), int("peak_start")), (5, 7), "declared attributes are never shifted");
    assert_eq!((base("summit_pos"), base("peak_start"), base("end")), (None, None, None));
    assert_eq!(table.schema().field_with_name("summit_pos").unwrap().metadata().get("composeq:base"), None);
    assert!(!batch.column_by_name("name").unwrap().is_null(0));
}
