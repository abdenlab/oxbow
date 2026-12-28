//! Discovering undeclared keys from a table's catch-all column: the type
//! rules of each format, conflicts, and merging partial discoveries.

use oxbow::bam::{BamOptions, BamTable};
use oxbow::declare::{CommonType, FieldSpec};
use oxbow::discover::{Conflict, Discovery};
use oxbow::gxf::{Flavor, GxfTable};
use oxbow::options::{Region, Table};
use oxbow::sam::SamTable;
use oxbow::scan::{ScanOptions, drive};
use oxbow::vcf::VcfTable;

fn fixture(name: &str) -> Vec<u8> {
    std::fs::read(format!("{}/../../fixtures/{name}", env!("CARGO_MANIFEST_DIR"))).unwrap()
}

/// Every batch of `t` over `file`, with only the discovery's column
/// selected, in batches of `batch_size` rows.
fn batches(t: &dyn Table, file: &[u8], d: &Discovery, batch_size: usize) -> Vec<arrow_array::RecordBatch> {
    let opts = ScanOptions { columns: Some(vec![d.column().to_string()]), batch_size, ..ScanOptions::default() };
    let mut scan = t.scan(&Region::All, &opts).unwrap();
    drive(scan.as_mut(), |(s, e)| Ok(file[(s as usize).min(file.len())..(e as usize).min(file.len())].to_vec())).unwrap()
}

fn discover(format: &str, t: &dyn Table, file: &[u8]) -> oxbow::discover::Discovered {
    let mut d = Discovery::new(format).unwrap();
    for b in batches(t, file, &d, 1024) {
        d.add(&b).unwrap();
    }
    d.finish()
}

fn field(name: &str, ty: CommonType, list: bool) -> FieldSpec {
    FieldSpec { name: name.into(), ty, list }
}

#[test]
fn vcf_info_keys_take_the_narrowest_type_the_reader_parses() {
    let header = "##fileformat=VCFv4.3\n##contig=<ID=c,length=100>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    let rows = "c\t5\t.\tA\tG\t.\t.\tXI=3;XF=0.5;XL=1,2;XS=a;XB;XM=.,7;XW=3000000000\nc\t9\t.\tC\tT\t.\t.\tXI=4;XF=2;XL=3;XS=b;XB;XM=8;XW=1\n";
    let file = format!("{header}{rows}").into_bytes();
    let t = VcfTable::open(&file, None, serde_json::from_str(r#"{"info_other": true}"#).unwrap()).unwrap();
    let found = discover("vcf", &t, &file);
    assert_eq!(
        found.fields,
        [
            field("XI", CommonType::Int, false),
            field("XF", CommonType::Float, false),
            field("XL", CommonType::Int, true),
            field("XS", CommonType::String, false),
            field("XB", CommonType::Bool, false),
            // A missing list element says nothing about the type.
            field("XM", CommonType::Int, true),
            // Too large for an Integer, which is 32 bits.
            field("XW", CommonType::Float, false),
        ]
    );
    assert!(found.conflicts.is_empty());

    // The declarations read every value.
    let spec = serde_json::json!({ "info_fields": found.fields.iter().map(|f| serde_json::json!({"name": f.name, "type": f.ty, "list": f.list})).collect::<Vec<_>>() });
    let typed = VcfTable::open(&file, None, serde_json::from_value(spec).unwrap()).unwrap();
    let mut scan = typed.scan(&Region::All, &ScanOptions::default()).unwrap();
    let out = drive(scan.as_mut(), |(s, e)| Ok(file[(s as usize).min(file.len())..(e as usize).min(file.len())].to_vec())).unwrap();
    assert_eq!(out.iter().map(|b| b.num_rows()).sum::<usize>(), 2);
}

#[test]
fn sam_tags_with_two_types_are_conflicts() {
    let head = "@SQ\tSN:c1\tLN:100\n";
    let rec = |n: u32, tags: &str| format!("r{n}\t0\tc1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\t{tags}\n");
    let file = format!("{head}{}{}", rec(1, "NM:i:0\tXS:i:5\tML:B:C,1,2\tXF:B:f,1.5"), rec(2, "NM:i:1\tXS:A:+\tMD:Z:4\tXH:H:1AE3")).into_bytes();
    let t = SamTable::open(&file, None, serde_json::from_str(r#"{"tags_other": true}"#).unwrap()).unwrap();
    let found = discover("sam", &t, &file);
    assert_eq!(
        found.fields,
        [field("NM", CommonType::Int, false), field("ML", CommonType::Int, true), field("XF", CommonType::Float, true), field("MD", CommonType::String, false), field("XH", CommonType::Bytes, false)]
    );
    assert_eq!(found.conflicts, [Conflict { name: "XS".into(), types: vec!["string".into(), "int".into()] }]);
}

#[test]
fn gff_attributes_given_twice_in_a_row_are_lists() {
    let file = b"##gff-version 3\nc1\t.\tgene\t1\t9\t.\t+\t.\tID=g;Name=a;Dbxref=x,y;tag=p;tag=q\nc1\t.\tmRNA\t1\t9\t.\t+\t.\tID=m;Parent=g;Name=b\n".to_vec();
    let t = GxfTable::open(None, Flavor::Gff3, serde_json::from_str(r#"{"attributes_other": true}"#).unwrap()).unwrap();
    let found = discover("gff", &t, &file);
    let names: Vec<_> = found.fields.iter().map(|f| f.name.as_str()).collect();
    assert!(!names.contains(&"ID") && !names.contains(&"Parent"), "{names:?}");
    let tag = found.fields.iter().find(|f| f.name == "tag").unwrap();
    assert_eq!(*tag, field("tag", CommonType::String, true));
    assert_eq!(*found.fields.iter().find(|f| f.name == "Name").unwrap(), field("Name", CommonType::String, false));
}

#[test]
fn merged_discoveries_match_one_pass() {
    let file = fixture("sample.bam");
    let t = BamTable::open(&file, None, serde_json::from_str::<BamOptions>(r#"{"tags_other": true}"#).unwrap()).unwrap();
    let whole = discover("bam", &t, &file);
    assert!(!whole.fields.is_empty());

    // One discovery per small batch, merged in order.
    let mut merged = Discovery::new("bam").unwrap();
    for b in batches(&t, &file, &merged.clone(), 3) {
        let mut part = Discovery::new("bam").unwrap();
        part.add(&b).unwrap();
        merged.merge(part).unwrap();
    }
    assert_eq!(merged.finish(), whole);
    assert_eq!(merged.rows(), 10);

    // A batch without the column, or another format's discovery, is an error.
    let mut d = Discovery::new("vcf").unwrap();
    assert!(d.add(&batches(&t, &file, &Discovery::new("bam").unwrap(), 1024)[0]).is_err());
    assert!(d.merge(Discovery::new("bam").unwrap()).is_err());
    assert!(Discovery::new("bed").is_err());
}

// The probe plan: which records a host reads for discovery.

use oxbow::discover::{Probe, ProbeHost};

const INDEXED: ProbeHost = ProbeHost { indexed: true, whole: true, unplaced: true };

/// A batch of `rows` rows of the `tags_other` column, to stand for the
/// records a probe read.
fn tag_rows(rows: usize) -> arrow_array::RecordBatch {
    let head = "@SQ\tSN:c1\tLN:100\n";
    let body: String = (0..rows.max(1)).map(|n| format!("r{n}\t0\tc1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\tNM:i:0\n")).collect();
    let file = format!("{head}{body}").into_bytes();
    let t = SamTable::open(&file, None, serde_json::from_str(r#"{"tags_other": true}"#).unwrap()).unwrap();
    let d = Discovery::new("sam").unwrap();
    let b = batches(&t, &file, &d, 1 << 20).remove(0);
    b.slice(0, rows)
}

fn contigs(list: &[(&str, Option<u64>)]) -> Vec<(String, Option<u64>)> {
    list.iter().map(|&(n, l)| (n.to_string(), l)).collect()
}

fn locus(chrom: &str, end: Option<i64>, limit: Option<u64>) -> Probe {
    Probe::Locus { chrom: chrom.into(), start: 0, end, limit }
}

#[test]
fn an_indexed_plan_reads_contigs_in_order_until_n_rows() {
    let mut d = Discovery::new("bam").unwrap();
    d.plan(&contigs(&[("a", Some(10)), ("b", Some(20)), ("c", None)]), Some(5), INDEXED, None).unwrap();
    // The first contig holds fewer than 5 records, so the next is read for
    // the rest.
    assert_eq!(d.next_probe(), Some(locus("a", Some(10), Some(5))));
    d.add(&tag_rows(2)).unwrap();
    assert_eq!(d.next_probe(), Some(locus("b", Some(20), Some(3))));
    d.add(&tag_rows(3)).unwrap();
    // 5 rows read: the plan stops before the third contig.
    assert_eq!(d.next_probe(), None);
    assert_eq!(d.next_probe(), None);
}

#[test]
fn a_contig_of_unknown_length_is_read_to_its_end_and_unplaced_records_follow() {
    let mut d = Discovery::new("bam").unwrap();
    d.plan(&contigs(&[("a", None)]), Some(5), INDEXED, None).unwrap();
    assert_eq!(d.next_probe(), Some(locus("a", None, Some(5))));
    d.add(&tag_rows(1)).unwrap();
    assert_eq!(d.next_probe(), Some(Probe::Unplaced { limit: Some(4) }));
    assert_eq!(d.next_probe(), None);
}

#[test]
fn unplaced_records_are_read_only_where_the_format_has_them() {
    let mut d = Discovery::new("vcf").unwrap();
    d.plan(&contigs(&[("a", Some(10))]), Some(5), INDEXED, None).unwrap();
    assert_eq!(d.next_probe(), Some(locus("a", Some(10), Some(5))));
    assert_eq!(d.next_probe(), None);
    // Nor for SAM text, whose index does not place them.
    let mut d = Discovery::new("sam").unwrap();
    d.plan(&contigs(&[("a", Some(10))]), Some(5), INDEXED, None).unwrap();
    assert_eq!(d.next_probe(), Some(locus("a", Some(10), Some(5))));
    assert_eq!(d.next_probe(), None);
    // Nor when the host cannot read them.
    let mut d = Discovery::new("bam").unwrap();
    d.plan(&contigs(&[("a", Some(10))]), Some(5), ProbeHost { unplaced: false, ..INDEXED }, None).unwrap();
    assert_eq!(d.next_probe(), Some(locus("a", Some(10), Some(5))));
    assert_eq!(d.next_probe(), None);
}

#[test]
fn without_an_index_the_file_is_read_from_its_start() {
    let mut d = Discovery::new("sam").unwrap();
    d.plan(&contigs(&[("a", Some(10))]), Some(5), ProbeHost { indexed: false, ..INDEXED }, None).unwrap();
    assert_eq!(d.next_probe(), Some(Probe::All { limit: Some(5) }));
    assert_eq!(d.next_probe(), None);
    // As is a table with no contigs.
    let mut d = Discovery::new("bam").unwrap();
    d.plan(&[], Some(5), INDEXED, None).unwrap();
    assert_eq!(d.next_probe(), Some(Probe::All { limit: Some(5) }));
}

#[test]
fn every_record_is_one_whole_scan_or_every_contig_and_the_unplaced_records() {
    let cs = contigs(&[("a", Some(10)), ("b", None)]);
    let mut d = Discovery::new("bam").unwrap();
    d.plan(&cs, None, INDEXED, None).unwrap();
    assert_eq!(d.next_probe(), Some(Probe::All { limit: None }));
    assert_eq!(d.next_probe(), None);

    let mut d = Discovery::new("bam").unwrap();
    d.plan(&cs, None, ProbeHost { whole: false, ..INDEXED }, None).unwrap();
    assert_eq!(d.next_probe(), Some(locus("a", Some(10), None)));
    d.add(&tag_rows(100)).unwrap();
    assert_eq!(d.next_probe(), Some(locus("b", None, None)));
    assert_eq!(d.next_probe(), Some(Probe::Unplaced { limit: None }));
    assert_eq!(d.next_probe(), None);
}

#[test]
fn zero_rows_reads_nothing() {
    let mut d = Discovery::new("bam").unwrap();
    d.plan(&contigs(&[("a", Some(10))]), Some(0), INDEXED, None).unwrap();
    assert_eq!(d.next_probe(), None);
    // Even for a host that could read nothing.
    let mut d = Discovery::new("bam").unwrap();
    d.plan(&[], Some(0), ProbeHost { indexed: false, whole: false, unplaced: false }, None).unwrap();
    assert_eq!(d.next_probe(), None);
}

#[test]
fn regions_are_read_in_order_with_the_rows_left() {
    let mut d = Discovery::new("bam").unwrap();
    let regions = vec![("b".to_string(), 5, Some(9)), ("a".to_string(), 0, None)];
    d.plan(&contigs(&[("a", Some(10)), ("b", Some(20))]), Some(4), ProbeHost { whole: false, ..INDEXED }, Some(regions)).unwrap();
    assert_eq!(d.next_probe(), Some(Probe::Locus { chrom: "b".into(), start: 5, end: Some(9), limit: Some(4) }));
    d.add(&tag_rows(1)).unwrap();
    assert_eq!(d.next_probe(), Some(Probe::Locus { chrom: "a".into(), start: 0, end: None, limit: Some(3) }));
    assert_eq!(d.next_probe(), None);
}

#[test]
fn a_host_that_reads_neither_loci_nor_the_whole_file_is_an_error() {
    let none = ProbeHost { indexed: false, whole: false, unplaced: true };
    let mut d = Discovery::new("bam").unwrap();
    assert!(d.plan(&contigs(&[("a", Some(10))]), Some(5), none, None).is_err());
    assert!(d.plan(&contigs(&[("a", Some(10))]), None, none, None).is_err());
    // Regions need an index.
    assert!(d.plan(&[], Some(5), none, Some(vec![("a".into(), 0, None)])).is_err());
}

#[test]
fn a_new_plan_counts_its_rows_from_the_rows_read_so_far() {
    let mut d = Discovery::new("bam").unwrap();
    d.add(&tag_rows(7)).unwrap();
    d.plan(&contigs(&[("a", Some(10))]), Some(2), INDEXED, None).unwrap();
    assert_eq!(d.next_probe(), Some(locus("a", Some(10), Some(2))));
}

#[test]
fn probes_serialize_with_their_kind() {
    let p = serde_json::to_value(locus("a", None, Some(3))).unwrap();
    assert_eq!(p, serde_json::json!({"kind": "locus", "chrom": "a", "start": 0, "end": null, "limit": 3}));
    assert_eq!(serde_json::to_value(Probe::Unplaced { limit: None }).unwrap(), serde_json::json!({"kind": "unplaced", "limit": null}));
    // The gff3 alias is known.
    assert!(Discovery::new("gff3").is_ok());
}
