//! Time the stages of reading a BAM region, to see where the per-read cost goes.
//! Usage: bam_stages <file.bam> <file.bam.bai> <chrom> [all]
use std::io::{Read, Write};
use std::time::Instant;

use oxbow::bam::{BamOptions, BamTable};
use oxbow::options::{Region, Table};
use oxbow::scan::{ScanOptions, drive};

fn best<T>(mut f: impl FnMut() -> T) -> (f64, T) {
    let mut t = f64::MAX;
    let mut out = None;
    for _ in 0..5 {
        let t0 = Instant::now();
        let r = f();
        t = t.min(t0.elapsed().as_secs_f64());
        out = Some(r);
    }
    (t, out.unwrap())
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let file = std::fs::read(&args[1]).unwrap();
    let bai = std::fs::read(&args[2]).unwrap();
    let chrom = &args[3];

    // 1. Decompress the whole file.
    let (t, plain) = best(|| {
        let mut out = Vec::new();
        noodles::bgzf::io::Reader::new(&file[..]).read_to_end(&mut out).unwrap();
        out
    });
    let n = {
        // Count records: skip the header, then walk the length prefixes.
        let mut r = noodles::bam::io::Reader::new(&file[..]);
        r.read_header().unwrap();
        r.records().count()
    };
    let per = |t: f64| t / n as f64 * 1e9;
    println!("{n} records, {} MB compressed, {} MB plain", file.len() >> 20, plain.len() >> 20);
    println!("decompress               {:6.0} ns/read", per(t));

    // 2. Decompress and split into records (copy each into a Record, index its fields).
    let (t, _) = best(|| {
        let mut r = noodles::bam::io::Reader::new(&file[..]);
        r.read_header().unwrap();
        let mut rec = noodles::bam::Record::default();
        let mut k = 0;
        while r.read_record(&mut rec).unwrap() > 0 {
            k += 1;
        }
        k
    });
    println!("+ split into records     {:6.0} ns/read", per(t));

    // 3. Plus each record's placement and reference span (what the overlap check does).
    let (t, _) = best(|| {
        let mut r = noodles::bam::io::Reader::new(&file[..]);
        r.read_header().unwrap();
        let mut rec = noodles::bam::Record::default();
        let mut s = 0u64;
        while r.read_record(&mut rec).unwrap() > 0 {
            let _ = rec.reference_sequence_id();
            if let Some(Ok(p)) = rec.alignment_start() {
                s += p.get() as u64;
            }
            for op in rec.cigar().iter() {
                s += op.unwrap().len() as u64;
            }
        }
        s
    });
    println!("+ placement and span     {:6.0} ns/read", per(t));

    // 4. The real region scan, one column, from an in-memory source.
    // `all` as a fourth argument reads every column instead of `flags`.
    let all = args.get(4).map(String::as_str) == Some("all");
    let columns = if all { None } else { Some(vec!["flags".into()]) };
    let table = BamTable::open(&file, Some(&bai), BamOptions::default()).unwrap();
    let opts = ScanOptions { columns, batch_size: 8192, ..ScanOptions::default() };
    let (t, batches) = best(|| {
        let mut scan = table.scan(&Region::locus(chrom, 0, (1 << 29) - 1), &opts).unwrap();
        drive(scan.as_mut(), |(s, e)| Ok(file[s as usize..(e as usize).min(file.len())].to_vec())).unwrap()
    });
    let rows: usize = batches.iter().map(|b| b.num_rows()).sum();
    println!("region scan, {}  {:6.0} ns/read  ({rows} rows)", if all { "all columns" } else { "flags only " }, per(t));
    std::io::stdout().flush().unwrap();
}
