//! Time BAM queries through the provider, for comparison with
//! datafusion-bio-formats (`bench-dfbf/`), which runs the same queries.
//!
//!     cargo run --release --example bench -- --file chr20.bam
//!     cargo run --release --example bench -- --url https://s3.amazonaws.com/bucket/file.bam
//!
//! Every query is a count, so both sides decode what the query needs and
//! return one number. `regions` counts the reads overlapping 10 kb, 100 kb
//! and 1 Mb at four positions of the contig; `contained` counts the reads
//! inside the same windows; `contig` counts the contig's reads; `projected`
//! counts its reads of mapping quality 30 or more. Each
//! line of output is one JSON measurement: the median of `--reps` runs.

use std::sync::Arc;
use std::time::Instant;

use datafusion::logical_expr::Expr;
use datafusion::prelude::{SessionConfig, SessionContext, col, lit};
use object_store::ObjectStore;
use object_store::http::HttpBuilder;
use object_store::local::LocalFileSystem;
use object_store::path::Path;
use oxbow::bam::BamOptions;
use oxbow_datafusion::{Decode, Location, bam_table};

const POSITIONS: [i64; 4] = [10_000_000, 25_000_000, 40_000_000, 55_000_000];
const SIZES: [i64; 3] = [10_000, 100_000, 1_000_000];

struct Args {
    store: Arc<dyn ObjectStore>,
    path: Path,
    label: String,
    contig: String,
    partitions: Vec<usize>,
    decodes: Vec<Decode>,
    queries: Vec<String>,
    reps: usize,
}

fn args() -> Args {
    let mut a = std::env::args().skip(1);
    let (mut store, mut path, mut label): (Option<Arc<dyn ObjectStore>>, Option<Path>, String) = (None, None, String::new());
    let mut contig = "20".to_string();
    let mut partitions = vec![1, 4, 10];
    let mut decodes = vec![Decode::Blocking, Decode::Inline];
    let mut queries = vec!["regions".to_string(), "contained".into(), "contig".into(), "projected".into()];
    let mut reps = 3;
    while let Some(k) = a.next() {
        let v = a.next().expect("a value after each flag");
        match k.as_str() {
            "--file" => {
                let p = std::fs::canonicalize(&v).unwrap();
                store = Some(Arc::new(LocalFileSystem::new_with_prefix(p.parent().unwrap()).unwrap()));
                path = Some(Path::from(p.file_name().unwrap().to_str().unwrap()));
                label = "local".into();
            }
            "--url" => {
                let (scheme, rest) = v.split_once("://").unwrap();
                let (host, p) = rest.split_once('/').unwrap();
                store = Some(Arc::new(HttpBuilder::new().with_url(format!("{scheme}://{host}")).build().unwrap()));
                path = Some(Path::from(p));
                label = "remote".into();
            }
            "--contig" => contig = v,
            "--partitions" => partitions = v.split(',').map(|x| x.parse().unwrap()).collect(),
            "--decode" => {
                decodes = v.split(',').map(|x| if x == "inline" { Decode::Inline } else { Decode::Blocking }).collect();
            }
            "--queries" => queries = v.split(',').map(String::from).collect(),
            "--reps" => reps = v.parse().unwrap(),
            other => panic!("unknown flag {other}"),
        }
    }
    Args { store: store.expect("--file or --url"), path: path.unwrap(), label, contig, partitions, decodes, queries, reps }
}

/// The queries, by name, as filters.
fn queries(names: &[String], contig: &str) -> Vec<(String, Expr)> {
    let on = || col("chrom").eq(lit(contig.to_string()));
    let mut out = Vec::new();
    for name in names {
        match name.as_str() {
            "regions" => {
                for size in SIZES {
                    for pos in POSITIONS {
                        out.push((format!("region {}kb @{}M", size / 1000, pos / 1_000_000), on().and(col("start").lt(lit(pos + size))).and(col("end").gt(lit(pos)))));
                    }
                }
            }
            // The form datafusion-bio-formats turns into a region: it uses
            // `start >= a` as a lower bound, but not `end > a`.
            "contained" => {
                for size in SIZES {
                    for pos in POSITIONS {
                        out.push((format!("contained {}kb @{}M", size / 1000, pos / 1_000_000), on().and(col("start").gt_eq(lit(pos))).and(col("end").lt_eq(lit(pos + size)))));
                    }
                }
            }
            "contig" => out.push(("contig".into(), on())),
            "projected" => out.push(("projected".into(), on().and(col("mapping_quality").gt_eq(lit(30i64))))),
            other => panic!("unknown query {other}"),
        }
    }
    out
}

#[tokio::main]
async fn main() {
    let a = args();
    let t = Instant::now();
    let table = Arc::new(bam_table(a.store.clone(), a.path.clone(), oxbow_datafusion::Companion::Named(Location::new(a.store.clone(), format!("{}.bai", a.path))), BamOptions::default()).await.unwrap());
    eprintln!("opened in {:.2}s", t.elapsed().as_secs_f64());
    for decode in &a.decodes {
        for &n in &a.partitions {
            let ctx = SessionContext::new_with_config(SessionConfig::new().with_target_partitions(n));
            // The table is shared; its decode setting is per provider.
            let provider = bam_table(a.store.clone(), a.path.clone(), oxbow_datafusion::Companion::Named(Location::new(a.store.clone(), format!("{}.bai", a.path))), BamOptions::default()).await.unwrap().with_decode(*decode);
            ctx.register_table("reads", Arc::new(provider)).unwrap();
            for (name, filter) in queries(&a.queries, &a.contig) {
                let mut times = Vec::new();
                let mut rows = 0;
                for _ in 0..a.reps {
                    let t = Instant::now();
                    rows = ctx.table("reads").await.unwrap().filter(filter.clone()).unwrap().count().await.unwrap();
                    times.push(t.elapsed().as_secs_f64());
                }
                times.sort_by(f64::total_cmp);
                let secs = times[times.len() / 2];
                println!(
                    "{{\"impl\":\"oxbow\",\"source\":\"{}\",\"decode\":\"{:?}\",\"partitions\":{n},\"query\":\"{name}\",\"rows\":{rows},\"secs\":{secs:.4}}}",
                    a.label, decode
                );
            }
        }
    }
    drop(table);
}
