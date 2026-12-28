//! A scan's `limit`: the rows it produces, and the bytes a small limit
//! saves by making small steps.

use arrow_array::RecordBatch;
use arrow_select::concat::concat_batches;

use oxbow::adapt::scan_table;
use oxbow::bam::{BamOptions, BamTable};
use oxbow::options::{Region, Table};
use oxbow::scan::{ScanOptions, drive};

fn fixture(name: &str) -> Vec<u8> {
    std::fs::read(format!("{}/../../fixtures/{name}", env!("CARGO_MANIFEST_DIR"))).unwrap()
}

/// The rows of a scan through `scan_table`, and the bytes it fetched.
fn read(t: &dyn Table, file: &[u8], region: &Region, limit: Option<usize>) -> (RecordBatch, usize) {
    let opts = ScanOptions { limit, file_size: Some(file.len() as u64), ..ScanOptions::default() };
    let mut scan = scan_table(t, region, &opts).unwrap();
    let mut fetched = 0;
    let batches = drive(scan.as_mut(), |(s, e)| {
        let bytes = file[(s as usize).min(file.len())..(e as usize).min(file.len())].to_vec();
        fetched += bytes.len();
        Ok(bytes)
    })
    .unwrap();
    assert!(batches.iter().all(|b| b.num_rows() <= limit.unwrap_or(usize::MAX).max(1)), "a batch holds no more than the limit");
    (concat_batches(scan.schema(), &batches).unwrap(), fetched)
}

#[test]
fn a_limit_stops_the_scan_and_cuts_its_last_batch() {
    let file = fixture("cram/reads.bam");
    let t = BamTable::open(&file, Some(&fixture("cram/reads.bam.bai")), BamOptions::default()).unwrap();
    let (chrom, len) = t.contigs()[0].clone();
    for region in [Region::All, Region::locus(&chrom, 0, len.unwrap() as i64)] {
        let (all, _) = read(&t, &file, &region, None);
        assert!(all.num_rows() > 10, "{region:?}");
        for limit in [0, 1, 7, all.num_rows(), all.num_rows() + 5] {
            let (head, _) = read(&t, &file, &region, Some(limit));
            let n = limit.min(all.num_rows());
            assert_eq!(head, all.slice(0, n), "{region:?}, limit {limit}");
        }
    }
}

/// A whole-file scan with a small limit reads a small window. A locus
/// query fetches whole index chunks, and here one chunk holds the whole
/// contig, so it saves nothing.
#[test]
fn a_small_limit_fetches_less() {
    let file = fixture("cram/reads.bam");
    let t = BamTable::open(&file, None, BamOptions::default()).unwrap();
    let (_, all) = read(&t, &file, &Region::All, None);
    let (_, head) = read(&t, &file, &Region::All, Some(5));
    assert!(head < all / 2, "{head} bytes for 5 rows, {all} for every row");
}

#[test]
fn limited_options() {
    let opts = ScanOptions { limit: Some(5), ..ScanOptions::default() }.limited();
    assert_eq!((opts.batch_size, opts.group, opts.window), (5, 1, 64 << 10));
    // A limit of a batch or more keeps the steps as asked.
    let big = ScanOptions { limit: Some(10_000), ..ScanOptions::default() }.limited();
    assert_eq!((big.batch_size, big.group, big.window), (4096, 6, 4 << 20));
    assert_eq!(ScanOptions::default().limited(), ScanOptions::default());
    // A limit of 0 still makes batches of at least one row.
    assert_eq!(ScanOptions { limit: Some(0), ..ScanOptions::default() }.limited().batch_size, 1);
}
