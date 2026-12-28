//! The index query: chunks start no earlier than the index's minimum
//! offset for the query's start, so a region late in a contig does not
//! read from the contig's beginning.

use oxbow::bam::{BamOptions, BamTable};
use oxbow::options::{Region, Table};
use oxbow::scan::{ScanOptions, drive};

fn fixture(name: &str) -> Vec<u8> {
    std::fs::read(format!("{}/../../fixtures/{name}", env!("CARGO_MANIFEST_DIR"))).unwrap()
}

/// The rows of a region scan, and the lowest offset it fetched.
fn scan(t: &BamTable, file: &[u8], region: &Region) -> (usize, u64) {
    let mut scan = t.scan(region, &ScanOptions::default()).unwrap();
    let mut lowest = u64::MAX;
    let batches = drive(scan.as_mut(), |(s, e)| {
        lowest = lowest.min(s);
        Ok(file[(s as usize).min(file.len())..(e as usize).min(file.len())].to_vec())
    })
    .unwrap();
    (batches.iter().map(|b| b.num_rows()).sum(), lowest)
}

#[test]
fn chunks_start_at_the_minimum_offset() {
    let file = fixture("partition/multi.bam");
    let bai = fixture("partition/multi.bam.bai");
    let index = oxbow::index::from_bytes(&bai).unwrap();
    let t = BamTable::open(&file, Some(&bai), BamOptions::default()).unwrap();
    // Reads that cross window boundaries put chunks in parent bins, which
    // start near the beginning of the contig.
    let chunks = index.query(0, 300_001, 305_000).unwrap();
    assert!(!chunks.is_empty());
    let first = chunks.iter().map(|c| c.0.compressed()).min().unwrap();
    let (_, early) = scan(&t, &file, &Region::locus("c1", 0, 5_000));
    assert!(first > early, "a late region's chunks start at {first}, an early one's at {early}");
    let (rows, lowest) = scan(&t, &file, &Region::locus("c1", 300_000, 305_000));
    assert!(rows > 100);
    assert!(lowest >= first - first % (16 << 10), "the scan fetched from {lowest}");
}

/// The indexes of the query-limit tests: a BAI and a TBI, both with a limit
/// of 2^29, and the reference sequence each queries.
fn limited_indexes() -> Vec<(&'static str, oxbow::index::IndexType, usize)> {
    vec![
        ("bai", oxbow::index::from_bytes(&fixture("sample.bam.bai")).unwrap(), 0),
        ("tbi", oxbow::index::IndexType::from_csi_or_tbi(&fixture("sample.vcf.gz.tbi")).unwrap(), 0),
    ]
}

/// An end past the index's limit, including an open end (`OPEN_END`) and
/// `u64::MAX`, is clamped to the limit rather than refused.
#[test]
fn an_end_past_the_limit_is_clamped() {
    const LIMIT: u64 = 1 << 29;
    for (name, index, id) in limited_indexes() {
        let at_limit = index.query(id, 0, LIMIT).unwrap();
        assert!(!at_limit.is_empty(), "{name}: no chunks for the whole contig");
        for end in [LIMIT + 1, 10_000_000_000, i64::MAX as u64, u64::MAX] {
            assert_eq!(index.query(id, 0, end).unwrap(), at_limit, "{name}: end {end}");
        }
        let late = index.query(id, 50_000, LIMIT).unwrap();
        assert_eq!(index.query(id, 50_000, u64::MAX).unwrap(), late, "{name}: start 50000");
    }
}

/// A start at or past the limit gives no chunks; a start on the last
/// position before it still queries.
#[test]
fn a_start_past_the_limit_gives_no_chunks() {
    const LIMIT: u64 = 1 << 29;
    for (name, index, id) in limited_indexes() {
        assert!(index.query(id, LIMIT, LIMIT).unwrap().is_empty(), "{name}");
        assert!(index.query(id, LIMIT, u64::MAX).unwrap().is_empty(), "{name}");
        assert!(index.query(id, u64::MAX - 1, u64::MAX).unwrap().is_empty(), "{name}");
        index.query(id, LIMIT - 1, LIMIT).unwrap();
        index.query(id, LIMIT - 1, u64::MAX).unwrap();
        assert!(index.query(id, 10, 5).is_err(), "{name}: an end before the start");
    }
}

/// `max_position` is the index's limit itself, 2^29 for BAI and tabix: the
/// largest 0-based half-open end noodles accepts, and the end that a query
/// is clamped to (O7 of the I/O plan).
#[test]
fn max_position_is_the_query_limit() {
    for (name, index, id) in limited_indexes() {
        assert_eq!(index.max_position(), 1 << 29, "{name}");
        let at_max = index.query(id, 0, index.max_position()).unwrap();
        assert_eq!(index.query(id, 0, u64::MAX).unwrap(), at_max, "{name}");
        assert!(index.query(id, index.max_position(), u64::MAX).unwrap().is_empty(), "{name}");
    }
}
