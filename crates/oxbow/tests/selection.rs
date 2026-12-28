//! Selection at the scan (crate plan, decision 2): a scan that names its
//! columns returns exactly those columns of the full scan, in the order
//! given, for every format; two scans of one table may select different
//! columns at once; a column the table does not declare is an error; and a
//! table whose options name `columns` uses them when a scan names none.

use std::sync::Arc;

use arrow_array::RecordBatch;
use arrow_select::concat::concat_batches;

use oxbow::bam::{BamOptions, BamTable};
use oxbow::bbi::{BbiFile, BbiOptions, data_offset};
use oxbow::bcf::BcfTable;
use oxbow::bed::{BedOptions, BedTable};
use oxbow::cram::CramTable;
use oxbow::fasta::{FastaOptions, FastaTable};
use oxbow::fastq::{FastqOptions, FastqTable};
use oxbow::generic::{GenericOptions, GenericTable};
use oxbow::gxf::{Flavor, GxfOptions, GxfTable};
use oxbow::options::{Region, Select, Table};
use oxbow::sam::SamTable;
use oxbow::scan::{Scan, ScanOptions, Step};
use oxbow::vcf::{VcfOptions, VcfTable};

fn fixture(name: &str) -> Vec<u8> {
    std::fs::read(format!("{}/../../fixtures/{name}", env!("CARGO_MANIFEST_DIR"))).unwrap()
}

fn scan(t: &dyn Table, region: &Region, columns: Option<Vec<String>>) -> oxbow::Result<Box<dyn Scan>> {
    t.scan(region, &ScanOptions { columns, ..ScanOptions::default() })
}

/// Step `scan` once, answering from `file`; `true` when it is done.
fn advance(scan: &mut dyn Scan, file: &[u8], out: &mut Vec<RecordBatch>) -> bool {
    let done = match scan.step().unwrap() {
        Step::Need(ranges) => {
            for (s, e) in ranges {
                let (s, e) = ((s as usize).min(file.len()), (e as usize).min(file.len()));
                scan.add(s as u64, file[s..e].to_vec());
            }
            false
        }
        Step::Done => true,
    };
    out.extend(scan.take());
    done
}

fn collect(mut scan: Box<dyn Scan>, file: &[u8]) -> RecordBatch {
    let mut out = Vec::new();
    while !advance(scan.as_mut(), file, &mut out) {}
    concat_batches(scan.schema(), &out).unwrap()
}

/// The full scan's columns `names`, in that order.
fn pick(full: &RecordBatch, names: &[String]) -> RecordBatch {
    let idx: Vec<usize> = names.iter().map(|n| full.schema().index_of(n).unwrap()).collect();
    full.project(&idx).unwrap()
}

fn check(what: &str, t: &dyn Table, file: &[u8], region: Region) {
    let full = collect(scan(t, &region, None).unwrap(), file);
    assert!(full.num_rows() > 0, "{what}: the fixture has records in the region");
    let names: Vec<String> = t.schema().fields().iter().map(|f| f.name().clone()).collect();
    assert_eq!(full.schema().fields().len(), names.len(), "{what}: a scan that names no columns builds every declared one");

    // The last column, then the first: the order given, not the declared one.
    let some = vec![names[names.len() - 1].clone(), names[0].clone()];
    let got = collect(scan(t, &region, Some(some.clone())).unwrap(), file);
    assert_eq!(got, pick(&full, &some), "{what}: {some:?}");

    // Two scans of one table with different columns, stepped in turn.
    let other = vec![names[names.len() / 2].clone()];
    let (mut a, mut b) = (scan(t, &region, Some(some.clone())).unwrap(), scan(t, &region, Some(other.clone())).unwrap());
    let (mut out_a, mut out_b) = (Vec::new(), Vec::new());
    let (mut done_a, mut done_b) = (false, false);
    while !(done_a && done_b) {
        if !done_a {
            done_a = advance(a.as_mut(), file, &mut out_a);
        }
        if !done_b {
            done_b = advance(b.as_mut(), file, &mut out_b);
        }
    }
    assert_eq!(concat_batches(a.schema(), &out_a).unwrap(), pick(&full, &some), "{what}: the first of two scans");
    assert_eq!(concat_batches(b.schema(), &out_b).unwrap(), pick(&full, &other), "{what}: the second of two scans");

    assert!(scan(t, &region, Some(vec!["no_such_column".into()])).is_err(), "{what}: an undeclared column");
}

#[test]
fn every_format_selects_at_the_scan() {
    let bam = fixture("sample.bam");
    check("bam", &BamTable::open(&bam, Some(&fixture("sample.bam.bai")), BamOptions::default()).unwrap(), &bam, Region::All);
    let t = BamTable::open(&bam, Some(&fixture("sample.bam.bai")), BamOptions::default()).unwrap();
    let (chrom, len) = t.contigs()[0].clone();
    check("bam, a locus", &t, &bam, Region::locus(&chrom, 0, len.unwrap() as i64));

    let sam = fixture("sample.sam.gz");
    check("sam", &SamTable::open(&sam, Some(&fixture("sample.sam.gz.tbi")), BamOptions::default()).unwrap(), &sam, Region::All);

    let cram = fixture("cram/reads-embed.cram");
    check("cram", &CramTable::open(&cram, Some(&fixture("cram/reads-embed.cram.crai")), BamOptions::default()).unwrap(), &cram, Region::All);

    let vcf = fixture("sample.vcf.gz");
    let t = VcfTable::open(&vcf, Some(&fixture("sample.vcf.gz.tbi")), VcfOptions::default()).unwrap();
    check("vcf", &t, &vcf, Region::All);
    check("vcf, a locus", &t, &vcf, Region::locus(&t.contigs()[0].0, 0, 1 << 29));

    let bcf = fixture("sample.bcf");
    check("bcf", &BcfTable::open(&bcf, Some(&fixture("sample.bcf.csi")), VcfOptions::default()).unwrap(), &bcf, Region::All);

    let bed = fixture("sample.bed.gz");
    let t = BedTable::open(Some(&fixture("sample.bed.gz.tbi")), BedOptions::default()).unwrap();
    check("bed", &t, &bed, Region::All);
    check("bed, a locus", &t, &bed, Region::locus(&t.contigs()[0].0, 0, 1 << 29));
    check("generic", &GenericTable::open(Some(&fixture("sample.bed.gz.tbi")), GenericOptions::default()).unwrap(), &bed, Region::All);

    let gff = fixture("sample.sorted.gff.gz");
    check("gff", &GxfTable::open(Some(&fixture("sample.sorted.gff.gz.tbi")), Flavor::Gff3, GxfOptions::default()).unwrap(), &gff, Region::All);
    let gtf = fixture("sample.sorted.gtf.gz");
    check("gtf", &GxfTable::open(Some(&fixture("sample.sorted.gtf.gz.tbi")), Flavor::Gtf, GxfOptions::default()).unwrap(), &gtf, Region::All);

    for (name, bbi) in [("bigwig", fixture("sample.bw")), ("bigbed", fixture("sample.bb"))] {
        let off = data_offset(&bbi[..64]).unwrap() as usize;
        let file = Arc::new(BbiFile::open(&bbi[..off]).unwrap());
        let t = file.table(BbiOptions::default()).unwrap();
        let (chrom, len) = t.contigs()[0].clone();
        check(name, &t, &bbi, Region::locus(&chrom, 0, len.unwrap() as i64));
    }

    check("fasta", &FastaTable::open_with(None, FastaOptions::default()).unwrap(), &fixture("sample-ref.fa"), Region::All);
    check("fastq", &FastqTable::open(FastqOptions::default()).unwrap(), &fixture("sample.fastq.gz"), Region::All);
}

#[test]
fn columns_is_not_a_table_option() {
    let mut files = std::collections::HashMap::new();
    files.insert("main", fixture("sample.vcf.gz"));
    let opened = oxbow::open::drive(oxbow::registry().by_name("vcf").unwrap().open(None).unwrap(), |r, rx| {
        match r.object {
            oxbow::open::Object::Main => {
                let f = &files["main"];
                rx.add(&r.object, 0, f.clone());
                rx.size(&r.object, f.len() as u64);
            }
            _ => rx.absent(&r.object, oxbow::open::Absence::NotLooked),
        }
        Ok(())
    })
    .unwrap();
    let err = opened.table(r#"{"columns": ["start"]}"#).err().unwrap().to_string();
    assert!(err.contains("a scan selects its columns"), "{err}");
    assert!(opened.table(r#"{"columns": null}"#).is_ok());
}

#[test]
fn a_catch_all_the_table_does_not_declare_cannot_be_selected() {
    let gff = GxfTable::open(Some(&fixture("sample.sorted.gff.gz.tbi")), Flavor::Gff3, GxfOptions::default()).unwrap();
    assert!(scan(&gff, &Region::All, Some(vec!["attributes_other".into()])).is_err());
    let gff = GxfTable::open(Some(&fixture("sample.sorted.gff.gz.tbi")), Flavor::Gff3, GxfOptions { attributes_other: Select::All, ..GxfOptions::default() }).unwrap();
    assert!(scan(&gff, &Region::All, Some(vec!["attributes_other".into()])).is_ok());
    let bam = BamTable::open(&fixture("sample.bam"), None, BamOptions::default()).unwrap();
    assert!(scan(&bam, &Region::All, Some(vec!["tags_other".into()])).is_err());
}

/// Every row of `t` through its partitions, with `columns` selected.
fn through_parts(t: &dyn Table, file: &[u8], columns: Option<Vec<String>>) -> RecordBatch {
    use oxbow::partition::PartitionPlan;
    let mut source = oxbow::source::SparseBuffer::new();
    let parts = loop {
        match t.plan_partitions(4, None, &source).unwrap() {
            PartitionPlan::Done(p) => break p.expect("the table splits"),
            PartitionPlan::Need(ranges) => {
                for (s, e) in ranges {
                    let (s, e) = ((s as usize).min(file.len()), (e as usize).min(file.len()));
                    source.insert(s as u64, file[s..e].to_vec());
                }
                source.merge_adjacent();
            }
        }
    };
    let opts = ScanOptions { columns, file_size: Some(file.len() as u64), ..ScanOptions::default() };
    let mut out = Vec::new();
    let mut schema = None;
    for part in parts.iter().flat_map(|p| &p.parts) {
        let mut scan = t.scan_part(part, &opts).unwrap();
        while !advance(scan.as_mut(), file, &mut out) {}
        schema = Some(scan.schema().clone());
    }
    concat_batches(&schema.unwrap(), &out).unwrap()
}

#[test]
fn partitions_select_at_the_scan_too() {
    let fa = fixture("partition/multi.fa");
    let fai = fixture("partition/multi.fa.fai");
    let bam = fixture("partition/multi.bam");
    let vcf = fixture("partition/multi.vcf.gz");
    let bw = fixture("partition/multi.bw");
    let off = data_offset(&bw[..64]).unwrap() as usize;
    let tables: Vec<(&str, Box<dyn Table>, &[u8])> = vec![
        ("fasta", Box::new(FastaTable::open_with(Some(&fai), FastaOptions::default()).unwrap()), &fa),
        ("bam", Box::new(BamTable::open(&bam, Some(&fixture("partition/multi.bam.bai")), BamOptions::default()).unwrap()), &bam),
        ("vcf", Box::new(VcfTable::open(&vcf, Some(&fixture("partition/multi.vcf.gz.tbi")), VcfOptions::default()).unwrap()), &vcf),
        ("bigwig", Box::new(Arc::new(BbiFile::open(&bw[..off]).unwrap()).table(BbiOptions::default()).unwrap()), &bw),
    ];
    for (what, t, file) in tables {
        let names: Vec<String> = t.schema().fields().iter().map(|f| f.name().clone()).collect();
        // A part's scan claims its records by `start`, so a selection
        // keeps it, as the SQL hosts do.
        let mut some = vec![names[names.len() - 1].clone(), names[0].clone()];
        if names.iter().any(|n| n == "start") && !some.iter().any(|n| n == "start") {
            some.push("start".into());
        }
        let full = through_parts(t.as_ref(), file, None);
        assert_eq!(through_parts(t.as_ref(), file, Some(some.clone())), pick(&full, &some), "{what}");
    }
}
