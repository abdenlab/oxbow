//! Time the stages of reading a bgzipped GFF3, to see where the per-line cost goes.
//! Usage: gff_stages <file.gff3.gz>
use std::io::Read;
use std::time::Instant;

use oxbow::gxf::{parse_gff3_attributes, Flavor, GxfBuilder};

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
    let (t, plain) = best(|| {
        let mut out = Vec::new();
        noodles::bgzf::io::Reader::new(&file[..]).read_to_end(&mut out).unwrap();
        out
    });
    let lines: Vec<&[u8]> = plain.split(|&b| b == b'\n').filter(|l| !l.is_empty() && l[0] != b'#').collect();
    let n = lines.len();
    let per = |t: f64| t / n as f64 * 1e9;
    println!("{n} lines, {} MB plain", plain.len() >> 20);
    println!("decompress               {:6.0} ns/line", per(t));
    let (t, _) = best(|| plain.split(|&b| b == b'\n').filter(|l| !l.is_empty() && l[0] != b'#').count());
    println!("split lines              {:6.0} ns/line", per(t));
    let (t, _) = best(|| lines.iter().map(|l| parse_gff3_attributes(l.rsplit(|&b| b == b'\t').next().unwrap()).unwrap().len()).sum::<usize>());
    println!("attribute parsing only   {:6.0} ns/line", per(t));
    let contigs = vec!["chr1".to_string()];
    let (t, _) = best(|| {
        let mut b = GxfBuilder::new(Flavor::Gff3, &contigs, &[], 8192).unwrap();
        let mut rows = 0;
        for l in &lines {
            b.push(l).unwrap();
            if b.len() == 8192 {
                rows += b.finish().unwrap().num_rows();
            }
        }
        rows + b.finish().unwrap().num_rows()
    });
    println!("GxfBuilder push + finish {:6.0} ns/line", per(t));
}
