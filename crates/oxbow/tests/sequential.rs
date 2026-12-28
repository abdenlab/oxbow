//! Whole reads of files without an index, as a host that fetches a window
//! in pieces delivers them: in any order, with no file size, so that only
//! a short read marks the end. Every read must equal the read of the same
//! file delivered in one piece per window.

use arrow_array::RecordBatch;
use arrow_select::concat::concat_batches;

use oxbow::fasta::{FastaOptions, FastaTable};
use oxbow::fastq::{FastqOptions, FastqTable};
use oxbow::options::{Region, Table};
use oxbow::scan::{ScanOptions, Step};
use oxbow::vcf::{VcfOptions, VcfTable};

fn fixture(name: &str) -> Vec<u8> {
    std::fs::read(format!("{}/../../fixtures/{name}", env!("CARGO_MANIFEST_DIR"))).unwrap()
}

/// Read `table` whole with windows of `window` bytes, each window cut into
/// `pieces` pieces clipped at the end of `file`. With `reverse`, the pieces
/// of a window are added last first.
fn read(table: &dyn Table, file: &[u8], window: u64, pieces: u64, reverse: bool) -> RecordBatch {
    let opts = ScanOptions { window, file_size: None, ..ScanOptions::default() };
    let mut scan = table.scan(&Region::All, &opts).unwrap();
    let len = file.len() as u64;
    let mut batches = Vec::new();
    loop {
        match scan.step().unwrap() {
            Step::Need(ranges) => {
                for (s, e) in ranges {
                    let step = ((e - s) / pieces).max(1);
                    let mut cuts: Vec<(u64, u64)> = (s..e).step_by(step as usize).map(|a| (a, (a + step).min(e))).collect();
                    if reverse {
                        cuts.reverse();
                    }
                    for (a, b) in cuts {
                        let (a, b) = (a.min(len), b.min(len));
                        if a < b {
                            scan.add(a, file[a as usize..b as usize].to_vec());
                        }
                    }
                }
            }
            Step::Done => break,
        }
        batches.extend(scan.take());
    }
    batches.extend(scan.take());
    concat_batches(scan.schema(), &batches).unwrap()
}

fn check(what: &str, table: &dyn Table, file: &[u8], window: u64) {
    let expected = read(table, file, window, 1, false);
    assert!(expected.num_rows() > 0, "{what}: the fixture has records");
    for pieces in [2, 3, 7] {
        let got = read(table, file, window, pieces, true);
        assert_eq!(got, expected, "{what}: a window in {pieces} pieces, last first");
    }
}

#[test]
fn a_window_added_in_pieces_last_first_reads_every_record() {
    let fastq = FastqTable::open(FastqOptions::default()).unwrap();
    check("plain FASTQ", &fastq, &fixture("sample.fastq"), 1000);
    check("gzip FASTQ", &fastq, &fixture("sample.fastq.gz"), 1000);

    let vcf = fixture("sample.vcf.gz");
    let table = VcfTable::open(&vcf, None, VcfOptions::default()).unwrap();
    check("VCF without an index", &table, &vcf, 2000);

    let fasta = FastaTable::open_with(None, FastaOptions::default()).unwrap();
    check("FASTA without a .fai", &fasta, &fixture("sample-ref.fa"), 16);
}

#[test]
fn a_piece_past_a_gap_is_an_error_not_the_end_of_the_file() {
    let file = fixture("sample.fastq");
    let table = FastqTable::open(FastqOptions::default()).unwrap();
    let opts = ScanOptions { window: 1000, file_size: None, ..ScanOptions::default() };
    let mut scan = table.scan(&Region::All, &opts).unwrap();
    let Step::Need(ranges) = scan.step().unwrap() else { panic!("a first request") };
    let (s, e) = ranges[0];
    // The second half of the window, without the first.
    let mid = (s + e) / 2;
    scan.add(mid, file[mid as usize..e as usize].to_vec());
    let err = scan.step().unwrap_err().to_string();
    assert!(err.contains("must cover"), "{err}");
}
