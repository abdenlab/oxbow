//! Keyed columns (SAM tags, VCF INFO and genotypes, GFF attributes): `null`
//! or `false` leaves the column out, and an empty list keeps it as a struct
//! with no keys. A catch-all works with its typed column left out.

use arrow_array::RecordBatch;
use arrow_schema::{DataType, Fields};
use arrow_select::concat::concat_batches;

use oxbow::bam::{BamOptions, BamTable};
use oxbow::gxf::{Flavor, GxfOptions, GxfTable};
use oxbow::options::{Region, Table};
use arrow_array::Array;
use oxbow::scan::{ScanOptions, Step};
use oxbow::vcf::{VcfOptions, VcfTable};

fn fixture(name: &str) -> Vec<u8> {
    std::fs::read(format!("{}/../../fixtures/{name}", env!("CARGO_MANIFEST_DIR"))).unwrap()
}

/// Every record of `t`, read from `file`.
fn read(t: &dyn Table, file: &[u8]) -> RecordBatch {
    let mut scan = t.scan(&Region::All, &ScanOptions::default()).unwrap();
    let mut out = Vec::new();
    loop {
        match scan.step().unwrap() {
            Step::Need(ranges) => {
                for (s, e) in ranges {
                    let (s, e) = ((s as usize).min(file.len()), (e as usize).min(file.len()));
                    scan.add(s as u64, file[s..e].to_vec());
                }
            }
            Step::Done => break,
        }
        out.extend(scan.take());
    }
    out.extend(scan.take());
    concat_batches(scan.schema(), &out).unwrap()
}

fn names(t: &dyn Table) -> Vec<String> {
    t.schema().fields().iter().map(|f| f.name().clone()).collect()
}

fn bam(options: &str) -> BamTable {
    BamTable::open(&fixture("sample.bam"), Some(&fixture("sample.bam.bai")), serde_json::from_str::<BamOptions>(options).unwrap()).unwrap()
}

fn vcf(options: &str) -> VcfTable {
    VcfTable::open(&fixture("sample.vcf.gz"), Some(&fixture("sample.vcf.gz.tbi")), serde_json::from_str::<VcfOptions>(options).unwrap()).unwrap()
}

fn gff(options: &str) -> GxfTable {
    GxfTable::open(Some(&fixture("sample.sorted.gff.gz.tbi")), Flavor::Gff3, serde_json::from_str::<GxfOptions>(options).unwrap()).unwrap()
}

#[test]
fn null_or_false_leaves_the_column_out() {
    for omit in ["null", "false"] {
        assert!(!names(&bam(&format!(r#"{{"tags": {omit}}}"#))).contains(&"tags".into()), "tags: {omit}");
        assert!(!names(&vcf(&format!(r#"{{"info_fields": {omit}}}"#))).contains(&"info".into()), "info: {omit}");
        assert!(!names(&vcf(&format!(r#"{{"samples": "*", "genotype_fields": {omit}}}"#))).contains(&"genotypes".into()), "genotype_fields: {omit}");
        assert!(!names(&vcf(&format!(r#"{{"samples": {omit}}}"#))).contains(&"genotypes".into()), "samples: {omit}");
        assert!(!names(&gff(&format!(r#"{{"attributes": {omit}}}"#))).contains(&"attributes".into()), "attributes: {omit}");
    }
    // A scan cannot select a column the table leaves out.
    let t = bam(r#"{"tags": null}"#);
    assert!(t.scan(&Region::All, &ScanOptions { columns: Some(vec!["tags".into()]), ..ScanOptions::default() }).is_err());
    // A table with the column left out still reads.
    let file = fixture("sample.bam");
    assert!(read(&t, &file).num_rows() > 0);
    let file = fixture("sample.vcf.gz");
    assert!(read(&vcf(r#"{"info_fields": null}"#), &file).num_rows() > 0);
}

#[test]
fn an_empty_list_keeps_the_column_with_no_keys() {
    let empty = DataType::Struct(Fields::empty());
    for (what, t, column) in [
        ("tags", Box::new(bam(r#"{"tags": []}"#)) as Box<dyn Table>, "tags"),
        ("info", Box::new(vcf(r#"{"info_fields": []}"#)), "info"),
        ("attributes", Box::new(gff(r#"{"attributes": []}"#)), "attributes"),
    ] {
        assert_eq!(t.schema().field_with_name(column).unwrap().data_type(), &empty, "{what}");
    }
    let file = fixture("sample.sorted.gff.gz");
    let t = gff(r#"{"attributes": []}"#);
    let batch = read(&t, &file);
    assert!(batch.num_rows() > 0);
    assert_eq!(batch.column_by_name("attributes").unwrap().len(), batch.num_rows());
}

#[test]
fn an_empty_sample_list_keeps_genotypes_in_every_layout() {
    let file = fixture("sample.vcf.gz");
    for (layout, column) in [("field", "genotypes"), ("sample", "samples"), ("field_struct", "genotypes"), ("sample_struct", "samples")] {
        let t = vcf(&format!(r#"{{"samples": [], "genotype_layout": "{layout}"}}"#));
        assert!(names(&t).contains(&column.to_string()), "{layout}");
        let batch = read(&t, &file);
        assert!(batch.num_rows() > 0, "{layout}");
        assert_eq!(batch.column_by_name(column).unwrap().len(), batch.num_rows(), "{layout}");
    }
}

#[test]
fn a_catch_all_works_with_its_typed_column_left_out() {
    let t = bam(r#"{"tags": null, "tags_other": true}"#);
    assert!(!names(&t).contains(&"tags".into()) && names(&t).contains(&"tags_other".into()));
    let batch = read(&t, &fixture("sample.bam"));
    assert!(batch.num_rows() > 0);

    let t = vcf(r#"{"info_fields": null, "info_other": true}"#);
    assert!(!names(&t).contains(&"info".into()) && names(&t).contains(&"info_other".into()));
    let batch = read(&t, &fixture("sample.vcf.gz"));
    let other = batch.column_by_name("info_other").unwrap().as_any().downcast_ref::<arrow_array::MapArray>().unwrap();
    assert!(other.value(0).len() > 0, "every INFO key is gathered");

    let t = gff(r#"{"attributes": null, "attributes_other": true}"#);
    assert!(!names(&t).contains(&"attributes".into()) && names(&t).contains(&"attributes_other".into()));
    assert!(read(&t, &fixture("sample.sorted.gff.gz")).num_rows() > 0);
}
