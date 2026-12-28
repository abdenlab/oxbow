//! `Table::scan_union` reads what a scan of each interval reads, each
//! record once and in file order, in every format that has an index.

use std::sync::Arc;

use arrow_array::RecordBatch;
use arrow_array::cast::AsArray;
use arrow_array::types::Int64Type;
use arrow_select::concat::concat_batches;

use oxbow::bam::{BamOptions, BamTable};
use oxbow::bbi::{BbiFile, BbiOptions};
use oxbow::bcf::BcfTable;
use oxbow::bed::{BedOptions, BedTable};
use oxbow::cram::CramTable;
use oxbow::generic::{GenericOptions, GenericTable};
use oxbow::gxf::{Flavor, GxfOptions, GxfTable};
use oxbow::locus::LocusSet;
use oxbow::options::{Region, Table};
use oxbow::partition::scan_each;
use oxbow::sam::SamTable;
use oxbow::scan::{Scan, ScanOptions, Step, drive};
use oxbow::vcf::{VcfOptions, VcfTable};

fn fixture(name: &str) -> Vec<u8> {
    std::fs::read(format!("{}/../../fixtures/{name}", env!("CARGO_MANIFEST_DIR"))).unwrap()
}

/// Every row of a scan as one batch, and how many bytes it asked for.
fn read(mut scan: Box<dyn Scan>, file: &[u8]) -> (RecordBatch, usize) {
    let mut bytes = 0;
    let batches = drive(scan.as_mut(), |(s, e)| {
        let part = &file[(s as usize).min(file.len())..(e as usize).min(file.len())];
        bytes += part.len();
        Ok(part.to_vec())
    })
    .unwrap();
    (concat_batches(scan.schema(), &batches).unwrap(), bytes)
}

/// Every table with an index, with its file.
fn tables() -> Vec<(&'static str, Box<dyn Table>, Vec<u8>)> {
    let mut out: Vec<(&str, Box<dyn Table>, Vec<u8>)> = Vec::new();
    for (name, index) in [("partition/multi.bam", "partition/multi.bam.bai"), ("sample.bam", "sample.bam.bai"), ("cram/reads.bam", "cram/reads.bam.bai")] {
        let file = fixture(name);
        out.push((name, Box::new(BamTable::open(&file, Some(&fixture(index)), BamOptions::default()).unwrap()), file));
    }
    for (name, index) in [("cram/reads-noref.cram", "cram/reads-noref.cram.crai"), ("cram/reads-embed.cram", "cram/reads-embed.cram.crai")] {
        let file = fixture(name);
        out.push((name, Box::new(CramTable::open(&file, Some(&fixture(index)), BamOptions::default()).unwrap()), file));
    }
    let file = fixture("sample.sam.gz");
    out.push(("sample.sam.gz", Box::new(SamTable::open(&file, Some(&fixture("sample.sam.gz.tbi")), BamOptions::default()).unwrap()), file));
    for (name, index) in [("partition/multi.vcf.gz", "partition/multi.vcf.gz.tbi"), ("sample.vcf.gz", "sample.vcf.gz.tbi"), ("sv-45.vcf.gz", "sv-45.vcf.gz.tbi")] {
        let file = fixture(name);
        out.push((name, Box::new(VcfTable::open(&file, Some(&fixture(index)), VcfOptions::default()).unwrap()), file));
    }
    for (name, index) in [("partition/multi.bcf", "partition/multi.bcf.csi"), ("sample.bcf", "sample.bcf.csi")] {
        let file = fixture(name);
        out.push((name, Box::new(BcfTable::open(&file, Some(&fixture(index)), VcfOptions::default()).unwrap()), file));
    }
    let bed = Some(fixture("sample.bed.gz.tbi"));
    out.push(("sample.bed.gz", Box::new(BedTable::open(bed.as_deref(), BedOptions::default()).unwrap()), fixture("sample.bed.gz")));
    let fields: GenericOptions = serde_json::from_str(r#"{"fields": [["name", "string"]]}"#).unwrap();
    out.push(("sample.bed.gz, as any text", Box::new(GenericTable::open(bed.as_deref(), fields).unwrap()), fixture("sample.bed.gz")));
    for (name, flavor) in [("sample.sorted.gff.gz", Flavor::Gff3), ("sample.sorted.gtf.gz", Flavor::Gtf)] {
        out.push((name, Box::new(GxfTable::open(Some(&fixture(&format!("{name}.tbi"))), flavor, GxfOptions::default()).unwrap()), fixture(name)));
    }
    for name in ["partition/multi.bw", "partition/multi.bb"] {
        let file = fixture(name);
        let bbi = Arc::new(BbiFile::open(&file).unwrap());
        out.push((name, Box::new(bbi.table(BbiOptions::default()).unwrap()), file.clone()));
        out.push((name, Box::new(bbi.zoom(0, None).unwrap()), file));
    }
    out
}

/// A small generator of numbers, the same on every run.
struct Numbers(u64);

impl Numbers {
    fn below(&mut self, n: usize) -> usize {
        self.0 = self.0.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 33) as usize % n
    }
}

/// The contigs with records, each with where its records start.
fn starts(t: &dyn Table, file: &[u8]) -> Vec<(String, Vec<i64>)> {
    let mut out = Vec::new();
    for (chrom, _) in t.contigs() {
        let scan = t.scan(&Region::locus(&chrom, 0, 1 << 29), &ScanOptions::default()).unwrap();
        let (rows, _) = read(scan, file);
        let start = rows.column_by_name("start").unwrap().as_primitive::<Int64Type>();
        if !start.is_empty() {
            out.push((chrom, start.iter().flatten().collect()));
        }
        if out.len() == 4 {
            break;
        }
    }
    out
}

#[test]
fn a_union_reads_what_its_intervals_read() {
    std::thread::scope(|scope| {
        for (name, t, file) in tables() {
            scope.spawn(move || {
                let mut numbers = Numbers(5);
                let contigs = starts(&*t, &file);
                assert!(!contigs.is_empty(), "{name}");
                let mut rows = 0;
                for round in 0..24 {
                    // Regions near records: single bases, and up to 2 kb.
                    let (chrom, starts) = &contigs[numbers.below(contigs.len())];
                    let near = (0..1 + numbers.below(30)).map(|_| {
                        let start = (starts[numbers.below(starts.len())] + 20 - numbers.below(200) as i64).max(0);
                        let length = if numbers.below(3) == 0 { 1 } else { 1 + numbers.below(2_000) as i64 };
                        (chrom.clone(), start, start + length)
                    });
                    let set = LocusSet::from_intervals(near.collect::<Vec<_>>());
                    let intervals = set.intervals(chrom);
                    // Down to a window that holds one block.
                    for (group, window, batch_size) in [(6, 4 << 20, 4096), (2, 1 << 15, 5), (3, 1, 4096)] {
                        let opts = ScanOptions { group, window, batch_size, ..ScanOptions::default() };
                        let (got, _) = read(t.scan_union(chrom, intervals, &opts).unwrap(), &file);
                        let (want, _) = read(scan_each(&*t, chrom, intervals, &opts).unwrap(), &file);
                        assert_eq!(got.num_rows(), want.num_rows(), "{name}, round {round}, window {window}: {intervals:?}");
                        assert_eq!(got, want, "{name}, round {round}, window {window}: {intervals:?}");
                        rows += got.num_rows();
                    }
                }
                assert!(rows > 0, "{name}");
            });
        }
    });
}

#[test]
fn a_union_fetches_what_its_intervals_share_once() {
    for (name, t, file) in tables() {
        let (chrom, starts) = &starts(&*t, &file)[0];
        let from = starts[0];
        let intervals: Vec<_> = (0..100).map(|i| (from + i * 20, from + i * 20 + 10)).collect();
        let opts = ScanOptions { block_size: 1, merge_gap: 0, ..ScanOptions::default() };
        let (rows, union) = read(t.scan_union(chrom, &intervals, &opts).unwrap(), &file);
        let (_, whole) = read(t.scan(&Region::locus(chrom, from, from + 1_990), &opts).unwrap(), &file);
        let (_, each) = read(scan_each(&*t, chrom, &intervals, &opts).unwrap(), &file);
        assert!(rows.num_rows() > 0, "{name}");
        assert!(union <= whole, "{name}: {union} bytes, and {whole} for the region that holds them all");
        assert!(each > 20 * union, "{name}: {each} bytes one at a time, {union} together");
    }
}

/// What each step of a scan asks for, in bytes.
fn steps(mut scan: Box<dyn Scan>, file: &[u8]) -> Vec<u64> {
    let mut out = Vec::new();
    while let Step::Need(ranges) = scan.step().unwrap() {
        out.push(ranges.iter().map(|(s, e)| e - s).sum());
        for (s, e) in ranges {
            scan.add(s, file[(s as usize).min(file.len())..(e as usize).min(file.len())].to_vec());
        }
    }
    out
}

#[test]
fn a_step_of_scattered_bigwig_runs_holds_about_a_window() {
    let file = fixture("partition/multi.bw");
    let t = Arc::new(BbiFile::open(&file).unwrap()).table(BbiOptions::default()).unwrap();
    let (chrom, starts) = &starts(&t, &file)[0];
    let (first, last) = (starts[0], *starts.last().unwrap());
    let every = |from: i64| (0..200).map(|i| from + i * (last - from) / 200).map(|s| (s, s + 1)).collect::<Vec<_>>();
    // Blocks of 512 bytes, so that rounding outweighs the runs themselves.
    let opts = ScanOptions { window: 4096, block_size: 512, merge_gap: 0, ..ScanOptions::default() };
    let short = steps(t.scan_union(chrom, &every(first), &opts).unwrap(), &file);
    // The first step reads the index.
    assert!((4..12).contains(&short.len()) && short[1..].iter().all(|&n| n <= 5120), "{short:?}");
    // One long region first: the short ones after it still share steps.
    let middle = first + (last - first) / 2;
    let mut mixed = every(middle + 1);
    mixed.insert(0, (first, middle));
    let mixed = steps(t.scan_union(chrom, &mixed, &opts).unwrap(), &file);
    assert!((4..12).contains(&mixed.len()) && mixed[1..].iter().all(|&n| n <= 5120), "{mixed:?}");
}
