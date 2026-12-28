//! `Table::estimate_bytes` against the bytes a scan of the same region
//! requests: positive where the region has records, and never more than the
//! scan asks for (it aligns to whole blocks and merges nearby ranges). Both
//! count a block whose end the index does not record at the BGZF maximum of
//! 64 KiB, so on these small fixtures they exceed the file; a fetch stops at
//! the end of the file.

use oxbow::bam::{BamOptions, BamTable};
use oxbow::bbi::{BbiFile, BbiOptions};
use oxbow::bcf::BcfTable;
use oxbow::cram::CramTable;
use oxbow::fasta::FastaTable;
use oxbow::gxf::Flavor;
use oxbow::index::union_size;
use oxbow::options::{Region, Select, Table};
use oxbow::sam::SamTable;
use oxbow::scan::{ScanOptions, Step};
use oxbow::bed::BedTable;
use oxbow::gxf::GxfTable;
use oxbow::vcf::{VcfOptions, VcfTable};

fn fixture(name: &str) -> Vec<u8> {
    std::fs::read(format!("{}/../../fixtures/{name}", env!("CARGO_MANIFEST_DIR"))).unwrap()
}

/// The estimate, and the union of the ranges a scan of the region requests, with its row count.
fn estimate_and_scan(table: &dyn Table, file: &[u8], region: &Region) -> (u64, u64, usize) {
    let estimate = table.estimate_bytes(region).unwrap().expect("an indexed table estimates a locus");
    let mut scan = table.scan(region, &ScanOptions::default()).unwrap();
    let mut requested = Vec::new();
    while let Step::Need(ranges) = scan.step().unwrap() {
        for (s, e) in ranges {
            requested.push((s, e));
            let e = e.min(file.len() as u64);
            scan.add(s, file[s as usize..e as usize].to_vec());
        }
    }
    let rows = scan.take().iter().map(|b| b.num_rows()).sum();
    (estimate, union_size(requested), rows)
}

fn check(name: &str, table: &dyn Table, file: &[u8], chrom: &str, start: i64, end: i64) {
    let (estimate, fetched, rows) = estimate_and_scan(table, file, &Region::locus(chrom, start, end));
    assert!(rows > 0, "{name}: the region has records");
    assert!(estimate > 0, "{name}: a region with records costs bytes");
    assert!(estimate <= fetched, "{name}: estimate {estimate} > requested {fetched}");
    assert_eq!(table.estimate_bytes(&Region::All).unwrap(), None, "{name}: a whole scan is not estimated");
}

#[test]
fn indexed_tables_estimate_no_more_than_a_scan_fetches() {
    let bam = fixture("sample.bam");
    check("bam", &BamTable::open(&bam, Some(&fixture("sample.bam.bai")), BamOptions::default()).unwrap(), &bam, "chr1", 0, 1_100_000);

    let sam = fixture("sample.sam.gz");
    let sam_opts = BamOptions { tags: Select::Omit, ..BamOptions::default() };
    check("sam", &SamTable::open(&sam, Some(&fixture("sample.sam.gz.tbi")), sam_opts).unwrap(), &sam, "chr1", 0, 1_100_000);

    let cram = fixture("cram/reads-embed.cram");
    check("cram", &CramTable::open(&cram, Some(&fixture("cram/reads-embed.cram.crai")), BamOptions::default()).unwrap(), &cram, "c1", 0, 30_000);

    let vcf = fixture("sample.vcf.gz");
    check("vcf", &VcfTable::open(&vcf, Some(&fixture("sample.vcf.gz.tbi")), VcfOptions::default()).unwrap(), &vcf, "1", 0, 1_000_000);

    let bcf = fixture("sample.bcf");
    check("bcf", &BcfTable::open(&bcf, Some(&fixture("sample.bcf.csi")), VcfOptions::default()).unwrap(), &bcf, "1", 0, 1_000_000);

    let bed = fixture("sample.bed.gz");
    check("bed", &BedTable::open(Some(&fixture("sample.bed.gz.tbi")), Default::default()).unwrap(), &bed, "chr1", 0, 2_000_000);

    let gff = fixture("sample.sorted.gff.gz");
    let gxf = GxfTable::open(Some(&fixture("sample.sorted.gff.gz.tbi")), Flavor::Gff3, Default::default()).unwrap();
    check("gff3", &gxf, &gff, "chr1", 0, 100_000_000);
}

#[test]
fn a_wider_region_costs_at_least_as_much() {
    let bam = BamTable::open(&fixture("sample.bam"), Some(&fixture("sample.bam.bai")), BamOptions::default()).unwrap();
    let narrow = bam.estimate_bytes(&Region::locus("chr1", 10_000, 11_000)).unwrap().unwrap();
    let wide = bam.estimate_bytes(&Region::locus("chr1", 0, 248_956_422)).unwrap().unwrap();
    assert!(narrow <= wide);
}

#[test]
fn tables_that_cannot_tell_say_none() {
    let bam = BamTable::open(&fixture("sample.bam"), None, BamOptions::default()).unwrap();
    assert_eq!(bam.estimate_bytes(&Region::locus("chr1", 0, 1000)).unwrap(), None, "no index");
    let bw = std::sync::Arc::new(BbiFile::open(&fixture("sample.bw")).unwrap());
    assert_eq!(bw.table(BbiOptions::default()).unwrap().estimate_bytes(&Region::locus("chr21", 0, 1000)).unwrap(), None, "bbi");
    let fa = FastaTable::open(&fixture("sample-ref.fa.fai")).unwrap();
    assert_eq!(fa.estimate_bytes(&Region::locus("chr1", 0, 10)).unwrap(), None, "fasta");
}

#[test]
fn union_size_counts_overlaps_once() {
    assert_eq!(union_size(vec![]), 0);
    assert_eq!(union_size(vec![(10, 20), (0, 5), (15, 30), (30, 31), (40, 40)]), 5 + 21);
}
