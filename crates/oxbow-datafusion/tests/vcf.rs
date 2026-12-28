//! VCF (tabix) and BCF (CSI) through the provider, checked against the
//! core's whole-file scans of the same files.

use std::sync::Arc;

use datafusion::arrow::array::{AsArray, RecordBatch};
use datafusion::arrow::datatypes::{DataType, Int64Type};
use datafusion::logical_expr::Expr;
use datafusion::prelude::{SessionConfig, SessionContext, col, lit};
use object_store::ObjectStore;
use object_store::local::LocalFileSystem;
use object_store::path::Path;
use oxbow::bcf::BcfTable;
use oxbow::options::{Region, Table};
use oxbow::scan::{ScanOptions, drive};
use oxbow::vcf::{VcfOptions, VcfTable};
use oxbow_datafusion::{Companion, Location, OxbowTable, bcf_table, vcf_table};

type Row = (String, i64, i64);

fn fixtures() -> std::path::PathBuf {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fixtures")
}

fn store() -> Arc<dyn ObjectStore> {
    Arc::new(LocalFileSystem::new_with_prefix(fixtures()).unwrap())
}

fn rows(batches: &[RecordBatch]) -> Vec<Row> {
    let mut out = Vec::new();
    for b in batches {
        let chrom = datafusion::arrow::compute::cast(b.column_by_name("chrom").unwrap(), &DataType::Utf8).unwrap();
        let chrom = chrom.as_string::<i32>();
        let start = b.column_by_name("start").unwrap().as_primitive::<Int64Type>();
        let end = b.column_by_name("end").unwrap().as_primitive::<Int64Type>();
        for i in 0..b.num_rows() {
            out.push((chrom.value(i).to_string(), start.value(i), end.value(i)));
        }
    }
    out.sort();
    out
}

/// Every record, from the core's whole-file scan.
fn core_rows(table: &dyn Table, file: &[u8]) -> Vec<Row> {
    let mut scan = table.scan(&Region::All, &ScanOptions::default()).unwrap();
    rows(&drive(scan.as_mut(), |(s, e)| Ok(file[s as usize..(e as usize).min(file.len())].to_vec())).unwrap())
}

struct Case {
    name: &'static str,
    all: Vec<Row>,
}

async fn provider(name: &str) -> OxbowTable {
    let path = Path::from(format!("partition/{name}"));
    let t = if name.ends_with(".bcf") {
        bcf_table(store(), path, Companion::Named(Location::new(store(), format!("partition/{name}.csi"))), VcfOptions::default()).await
    } else {
        vcf_table(store(), path, Companion::Named(Location::new(store(), format!("partition/{name}.tbi"))), VcfOptions::default()).await
    };
    t.unwrap().with_min_partition_bytes(0)
}

fn cases() -> Vec<Case> {
    let read = |n: &str| std::fs::read(fixtures().join("partition").join(n)).unwrap();
    let vcf = read("multi.vcf.gz");
    let vcf_table = VcfTable::open(&vcf, Some(&read("multi.vcf.gz.tbi")), VcfOptions::default()).unwrap();
    let bcf = read("multi.bcf");
    let bcf_table = BcfTable::open(&bcf, Some(&read("multi.bcf.csi")), VcfOptions::default()).unwrap();
    vec![Case { name: "multi.vcf.gz", all: core_rows(&vcf_table, &vcf) }, Case { name: "multi.bcf", all: core_rows(&bcf_table, &bcf) }]
}

async fn query(name: &str, partitions: usize, filter: Option<Expr>) -> Vec<Row> {
    let ctx = SessionContext::new_with_config(SessionConfig::new().with_target_partitions(partitions));
    ctx.register_table("variants", Arc::new(provider(name).await)).unwrap();
    let mut df = ctx.table("variants").await.unwrap();
    if let Some(f) = filter {
        df = df.filter(f).unwrap();
    }
    rows(&df.select_columns(&["chrom", "start", "end"]).unwrap().collect().await.unwrap())
}

#[tokio::test]
async fn every_record_once_at_any_partition_count() {
    for case in cases() {
        assert!(case.all.len() > 1000, "{}", case.name);
        for n in [1, 3, 8] {
            assert_eq!(query(case.name, n, None).await, case.all, "{}, {n} partitions", case.name);
        }
    }
}

#[tokio::test]
async fn locus_predicates_match_the_core() {
    // Overlap with two loci on c1, where the 25 kb deletions span both,
    // and a containment query on c2.
    let overlap = || {
        col("chrom")
            .eq(lit("c1"))
            .and((col("start").lt(lit(60_000i64)).and(col("end").gt(lit(50_000i64)))).or(col("start").lt(lit(150_000i64)).and(col("end").gt(lit(65_000i64)))))
    };
    let contained = || col("chrom").eq(lit("c2")).and(col("start").gt_eq(lit(10_000i64))).and(col("end").lt_eq(lit(40_000i64)));
    for case in cases() {
        let want: Vec<Row> = case.all.iter().filter(|(c, s, e)| c == "c1" && ((*s < 60_000 && *e > 50_000) || (*s < 150_000 && *e > 65_000))).cloned().collect();
        assert!(want.len() > 100, "{}", case.name);
        for n in [1, 4] {
            assert_eq!(query(case.name, n, Some(overlap())).await, want, "{}: overlap, {n} partitions", case.name);
        }
        let want: Vec<Row> = case.all.iter().filter(|(c, s, e)| c == "c2" && *s >= 10_000 && *e <= 40_000).cloned().collect();
        assert!(!want.is_empty(), "{}", case.name);
        assert_eq!(query(case.name, 4, Some(contained())).await, want, "{}: containment", case.name);
    }
}

#[tokio::test]
async fn unindexed_files_are_scanned_whole() {
    let all = cases().remove(0).all;
    let ctx = SessionContext::new();
    let t = vcf_table(store(), Path::from("partition/multi.vcf.gz"), Companion::Off, VcfOptions::default()).await.unwrap();
    ctx.register_table("variants", Arc::new(t)).unwrap();
    let df = ctx.table("variants").await.unwrap().filter(col("chrom").eq(lit("c3"))).unwrap();
    assert_eq!(df.count().await.unwrap(), all.iter().filter(|(c, _, _)| c == "c3").count());
}
