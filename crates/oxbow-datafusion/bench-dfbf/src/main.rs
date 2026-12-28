//! `examples/bench.rs` through datafusion-bio-formats: the same queries,
//! timed the same way, printed in the same JSON lines.
//!
//!     cargo run --release -- --file /abs/path/chr20.bam
//!     AWS_REGION=us-east-1 cargo run --release -- --url s3://bucket/file.bam --timeout 300
//!
//! The provider finds a local file's index next to it; it reads a remote
//! file without one. `--timeout` caps each query, and a query that hits it
//! is reported with `"rows": null`.

use std::sync::Arc;
use std::time::{Duration, Instant};

use datafusion::logical_expr::Expr;
use datafusion::prelude::{SessionConfig, SessionContext, col, lit};
use datafusion_bio_format_bam::table_provider::BamTableProvider;
use datafusion_bio_format_core::object_storage::ObjectStorageOptions;

const POSITIONS: [i64; 4] = [10_000_000, 25_000_000, 40_000_000, 55_000_000];
const SIZES: [i64; 3] = [10_000, 100_000, 1_000_000];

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
    let mut a = std::env::args().skip(1);
    let (mut path, mut label) = (String::new(), String::new());
    let mut contig = "20".to_string();
    let mut partitions = vec![1usize, 4, 10];
    let mut queries_named = vec!["regions".to_string(), "contained".into(), "contig".into(), "projected".into()];
    let mut reps = 3;
    let mut timeout = 600u64;
    let mut only: Option<String> = None;
    while let Some(k) = a.next() {
        let v = a.next().expect("a value after each flag");
        match k.as_str() {
            "--file" => (path, label) = (v, "local".into()),
            "--url" => (path, label) = (v, "remote".into()),
            "--contig" => contig = v,
            "--partitions" => partitions = v.split(',').map(|x| x.parse().unwrap()).collect(),
            "--queries" => queries_named = v.split(',').map(String::from).collect(),
            "--reps" => reps = v.parse().unwrap(),
            "--timeout" => timeout = v.parse().unwrap(),
            "--only" => only = Some(v),
            other => panic!("unknown flag {other}"),
        }
    }
    let options = (label == "remote").then(ObjectStorageOptions::default);
    for &n in &partitions {
        let ctx = SessionContext::new_with_config(SessionConfig::new().with_target_partitions(n));
        let t = Instant::now();
        // 0-based coordinates, as the provider; no tags, as the provider's default.
        let table = BamTableProvider::new(path.clone(), options.clone(), true, None, false, false, 100, None).await.unwrap();
        eprintln!("opened in {:.2}s", t.elapsed().as_secs_f64());
        ctx.register_table("reads", Arc::new(table)).unwrap();
        for (name, filter) in queries(&queries_named, &contig).into_iter().filter(|(n, _)| only.as_ref().is_none_or(|o| n == o)) {
            let mut times = Vec::new();
            let mut rows: Option<usize> = None;
            for _ in 0..reps {
                let t = Instant::now();
                let run = async { ctx.table("reads").await.unwrap().filter(filter.clone()).unwrap().count().await.unwrap() };
                match tokio::time::timeout(Duration::from_secs(timeout), run).await {
                    Ok(r) => rows = Some(r),
                    Err(_) => {
                        rows = None;
                        times.push(t.elapsed().as_secs_f64());
                        break;
                    }
                }
                times.push(t.elapsed().as_secs_f64());
            }
            times.sort_by(f64::total_cmp);
            let secs = times[times.len() / 2];
            let rows = rows.map_or("null".to_string(), |r| r.to_string());
            println!("{{\"impl\":\"datafusion-bio-formats\",\"source\":\"{label}\",\"decode\":\"Inline\",\"partitions\":{n},\"query\":\"{name}\",\"rows\":{rows},\"secs\":{secs:.4}}}");
        }
    }
}
