//! Time the stages of reading a bgzipped VCF, to see where the per-record cost goes.
//! Usage: vcf_stages <file.vcf.gz> [profile [sites]]
use std::io::{BufRead, Read};
use std::time::Instant;

use oxbow::declare::KeySpec;
use oxbow::options::{Region, Select, Table};
use oxbow::scan::{drive, ScanOptions};
use oxbow::vcf::{VcfOptions, VcfTable};

fn best<T>(mut f: impl FnMut() -> T) -> (f64, T) {
    let mut t = f64::MAX;
    let mut out = None;
    for _ in 0..3 {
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
    if args.get(2).map(String::as_str) == Some("profile") {
        // Repeat only the every-sample scan, for a sampling profiler.
        // `profile sites` profiles a sites-only scan instead.
        let samples = if args.get(3).map(String::as_str) == Some("sites") { Select::Omit } else { Select::All };
        let table = VcfTable::open(&file, None, VcfOptions { samples, ..Default::default() }).unwrap();
        for _ in 0..20 {
            let mut scan = table.scan(&Region::All, &ScanOptions::default()).unwrap();
            drive(&mut *scan, |(s, e)| Ok(file[s as usize..(e as usize).min(file.len())].to_vec())).unwrap();
        }
        return;
    }
    let (t, plain) = best(|| {
        let mut out = Vec::new();
        noodles::bgzf::io::Reader::new(&file[..]).read_to_end(&mut out).unwrap();
        out
    });
    let mut reader = noodles::vcf::io::Reader::new(&plain[..]);
    let header = reader.read_header().unwrap();
    let body_start = plain.len() - reader.get_ref().len();
    let body = &plain[body_start..];
    let n = body.lines().count();
    let per = |t: f64| t / n as f64 * 1e6;
    println!("{n} records, {} samples, {} MB plain", header.sample_names().len(), plain.len() >> 20);
    println!("decompress                    {:7.1} us/record", per(t));

    let (t, _) = best(|| {
        let mut r = noodles::vcf::io::Reader::new(body);
        let mut rec = noodles::vcf::Record::default();
        let mut k = 0;
        while r.read_record(&mut rec).unwrap() > 0 {
            k += 1;
        }
        k
    });
    println!("+ noodles read_record         {:7.1} us/record", per(t));

    let (t, _) = best(|| {
        let mut r = noodles::vcf::io::Reader::new(body);
        let mut rec = noodles::vcf::Record::default();
        let mut k = 0usize;
        while r.read_record(&mut rec).unwrap() > 0 {
            for s in rec.samples().iter() {
                for item in s.iter(&header) {
                    k += item.unwrap().1.is_some() as usize;
                }
            }
        }
        k
    });
    println!("+ noodles parse every value   {:7.1} us/record", per(t));

    let named = |keys: &[&str]| Select::Some(keys.iter().map(|k| KeySpec::Named(k.to_string())).collect());
    for (label, samples, fields) in [
        ("scan, sites only", Select::Omit, Select::All),
        ("scan, samples, no fields", Select::All, Select::Omit),
        ("scan, samples, GT", Select::All, named(&["GT"])),
        ("scan, samples, DP", Select::All, named(&["DP"])),
        ("scan, every sample", Select::All, Select::All),
    ] {
        let opts = VcfOptions { samples, genotype_fields: fields, ..Default::default() };
        let table = VcfTable::open(&file, None, opts).unwrap();
        let (t, rows) = best(|| {
            let mut scan = table.scan(&Region::All, &ScanOptions::default()).unwrap();
            let batches = drive(&mut *scan, |(s, e)| Ok(file[s as usize..(e as usize).min(file.len())].to_vec())).unwrap();
            batches.iter().map(|b| b.num_rows()).sum::<usize>()
        });
        println!("{label:30}{:7.1} us/record  ({rows} rows)", per(t));
    }
}
