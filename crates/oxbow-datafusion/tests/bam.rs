//! SQL over BAM files through the provider, checked against the core's own
//! scans of the same file.

use std::sync::Arc;

use datafusion::arrow::array::{Array, AsArray, RecordBatch};
use datafusion::arrow::datatypes::Int64Type;
use datafusion::physical_plan::{ExecutionPlan, displayable};
use datafusion::logical_expr::Expr;
use datafusion::prelude::{DataFrame, SessionConfig, SessionContext, col, lit};
use object_store::ObjectStore;
use object_store::local::LocalFileSystem;
use object_store::path::Path;
use oxbow::bam::{BamOptions, BamTable};
use oxbow::options::{Region, Table};
use oxbow::scan::{ScanOptions, drive};
use oxbow_datafusion::{Companion, Location, OxbowExec, bam_table};

fn fixtures() -> std::path::PathBuf {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fixtures")
}

fn store() -> Arc<dyn ObjectStore> {
    Arc::new(LocalFileSystem::new_with_prefix(fixtures()).unwrap())
}

async fn context(name: &str, index: bool, partitions: usize) -> SessionContext {
    let ctx = SessionContext::new_with_config(SessionConfig::new().with_target_partitions(partitions));
    let index = if index { Companion::Named(Location::new(store(), format!("{name}.bai"))) } else { Companion::Off };
    // The fixtures are small: split them however small the partitions.
    let table = bam_table(store(), Path::from(name), index, BamOptions::default()).await.unwrap().with_min_partition_bytes(0);
    ctx.register_table("reads", Arc::new(table)).unwrap();
    ctx
}

async fn reads(ctx: &SessionContext) -> DataFrame {
    ctx.table("reads").await.unwrap()
}

async fn filtered(ctx: &SessionContext, e: Expr) -> DataFrame {
    reads(ctx).await.filter(e).unwrap()
}

/// Every record of the file, as `(chrom, start, end)`, from the core.
fn core_rows(name: &str) -> Vec<(String, Option<i64>, Option<i64>)> {
    let file = std::fs::read(fixtures().join(name)).unwrap();
    let index = std::fs::read(fixtures().join(format!("{name}.bai"))).unwrap();
    let t = BamTable::open(&file, Some(&index), BamOptions::default()).unwrap();
    let mut scan = t.scan(&Region::All, &ScanOptions::default()).unwrap();
    let batches = drive(scan.as_mut(), |(s, e)| Ok(file[s as usize..(e as usize).min(file.len())].to_vec())).unwrap();
    rows(&batches)
}

fn rows(batches: &[RecordBatch]) -> Vec<(String, Option<i64>, Option<i64>)> {
    let mut out = Vec::new();
    for b in batches {
        let chrom = datafusion::arrow::compute::cast(b.column_by_name("chrom").unwrap(), &datafusion::arrow::datatypes::DataType::Utf8).unwrap();
        let chrom = chrom.as_string::<i32>();
        let start = b.column_by_name("start").unwrap().as_primitive::<Int64Type>();
        let end = b.column_by_name("end").unwrap().as_primitive::<Int64Type>();
        for i in 0..b.num_rows() {
            out.push((chrom.value(i).to_string(), start.is_valid(i).then(|| start.value(i)), end.is_valid(i).then(|| end.value(i))));
        }
    }
    out.sort();
    out
}

async fn plan(df: DataFrame) -> Arc<dyn ExecutionPlan> {
    df.create_physical_plan().await.unwrap()
}

#[tokio::test]
async fn count_matches_the_core_with_and_without_the_index() {
    let all = core_rows("partition/multi.bam");
    for (index, partitions) in [(true, 1), (true, 4), (true, 16), (false, 4)] {
        let ctx = context("partition/multi.bam", index, partitions).await;
        assert_eq!(reads(&ctx).await.count().await.unwrap(), all.len(), "index {index}, {partitions} partitions");
    }
}

#[tokio::test]
async fn the_index_splits_the_scan_into_partitions() {
    let ctx = context("partition/multi.bam", true, 8).await;
    let p = plan(reads(&ctx).await.select_columns(&["chrom", "start"]).unwrap()).await;
    let text = displayable(p.as_ref()).indent(true).to_string();
    assert!(text.contains("OxbowExec"), "{text}");
    let exec = find_exec(&p).unwrap();
    assert!(exec.properties().partitioning.partition_count() > 4, "{text}");
    let parts = parts(&p);
    assert_eq!(parts.iter().flatten().filter(|p| *p == "*").count(), 1, "the unplaced reads in one part: {parts:?}");
}

fn parts(p: &Arc<dyn ExecutionPlan>) -> Vec<Vec<String>> {
    let exec = find_exec(p).expect("an OxbowExec in the plan");
    let any: &dyn std::any::Any = exec.as_ref();
    any.downcast_ref::<OxbowExec>().unwrap().parts()
}

fn find_exec(p: &Arc<dyn ExecutionPlan>) -> Option<Arc<dyn ExecutionPlan>> {
    if p.name() == "OxbowExec" {
        return Some(p.clone());
    }
    p.children().into_iter().find_map(find_exec)
}

#[tokio::test]
async fn a_locus_predicate_becomes_region_scans() {
    let all = core_rows("partition/multi.bam");
    let ctx = context("partition/multi.bam", true, 4).await;
    // Two loci on c1 that many 20 kb reads span both of: each such read
    // must be counted once.
    let e = || col("chrom").eq(lit("c1")).and((col("start").lt(lit(60_000i64)).and(col("end").gt(lit(50_000i64)))).or(col("start").lt(lit(150_000i64)).and(col("end").gt(lit(65_000i64)))));
    let want: Vec<_> = all
        .iter()
        .filter(|(c, s, e)| {
            let (Some(s), Some(e)) = (*s, *e) else { return false };
            c == "c1" && ((s < 60_000 && e > 50_000) || (s < 150_000 && e > 65_000))
        })
        .cloned()
        .collect();
    let got = rows(&filtered(&ctx, e()).await.collect().await.unwrap());
    assert!(want.len() > 100);
    assert_eq!(got, want);
    // Only the loci are read: parts on c1 that stop at 150 kb, and no
    // unplaced reads.
    let parts = parts(&plan(filtered(&ctx, e()).await).await);
    let flat: Vec<&String> = parts.iter().flatten().collect();
    assert!(!flat.is_empty());
    assert!(flat.iter().all(|p| p.starts_with("c1:")), "{parts:?}");
    assert!(flat.iter().all(|p| p.rsplit('-').next().unwrap().parse::<i64>().unwrap() <= 150_000), "{parts:?}");
}

#[tokio::test]
async fn a_contradiction_reads_nothing() {
    let ctx = context("partition/multi.bam", true, 4).await;
    let e = || col("start").gt(lit(100i64)).and(col("start").lt(lit(50i64)));
    assert_eq!(filtered(&ctx, e()).await.count().await.unwrap(), 0);
    assert!(find_exec(&plan(filtered(&ctx, e()).await).await).is_none());
}

#[tokio::test]
async fn projection_without_start_and_other_filters() {
    let all = core_rows("partition/multi.bam");
    let ctx = context("partition/multi.bam", true, 4).await;
    let df = filtered(&ctx, col("chrom").eq(lit("c2")).and(col("mapping_quality").gt_eq(lit(60i64)))).await;
    let batches = df.select_columns(&["name", "mapping_quality"]).unwrap().collect().await.unwrap();
    let n: usize = batches.iter().map(|b| b.num_rows()).sum();
    assert_eq!(n, all.iter().filter(|(c, _, _)| c == "c2").count());
    assert_eq!(batches[0].schema().fields().iter().map(|f| f.name().as_str()).collect::<Vec<_>>(), ["name", "mapping_quality"]);
}

#[tokio::test]
async fn the_unplaced_reads_are_scanned_once() {
    let ctx = context("partition/multi.bam", true, 8).await;
    assert_eq!(filtered(&ctx, col("chrom").is_null()).await.count().await.unwrap(), 500);
}

#[tokio::test]
async fn limit_stops_early() {
    let ctx = context("partition/multi.bam", true, 1).await;
    let batches = reads(&ctx).await.select_columns(&["name"]).unwrap().limit(0, Some(7)).unwrap().collect().await.unwrap();
    assert_eq!(batches.iter().map(|b| b.num_rows()).sum::<usize>(), 7);
}

#[tokio::test]
async fn small_queries_get_few_partitions() {
    let ctx = SessionContext::new_with_config(SessionConfig::new().with_target_partitions(8));
    let name = "partition/multi.bam";
    // 66,170 bytes of records: one partition at 128 KiB a partition, two
    // at 40 KiB.
    for (min, want) in [(128 << 10, 1), (40 << 10, 2)] {
        let table = bam_table(store(), Path::from(name), Companion::Named(Location::new(store(), format!("{name}.bai"))), BamOptions::default()).await.unwrap().with_min_partition_bytes(min);
        ctx.deregister_table("reads").unwrap();
        ctx.register_table("reads", Arc::new(table)).unwrap();
        let parts = parts(&plan(reads(&ctx).await).await);
        let windows = parts.iter().filter(|p| !p.contains(&"*".to_string())).count();
        assert_eq!(windows, want, "min {min}: {parts:?}");
    }
}

#[tokio::test]
async fn an_index_beside_the_file_is_found_by_its_derived_names() {
    let name = "partition/multi.bam";
    let main = Location::new(store(), name);
    let look = oxbow_datafusion::beside(&main, &oxbow::bam::BamFormat, oxbow::open::Role::Index);
    let table = bam_table(store(), Path::from(name), look, BamOptions::default()).await.unwrap().with_min_partition_bytes(0);
    let ctx = SessionContext::new_with_config(SessionConfig::new().with_target_partitions(4));
    ctx.register_table("reads", Arc::new(table)).unwrap();
    let p = plan(reads(&ctx).await.select_columns(&["chrom", "start"]).unwrap()).await;
    assert!(parts(&p).len() > 1, "the index splits the scan: {:?}", parts(&p));
}

/// The rows the core gives for a restricted read of `declared`.
fn core_restricted(name: &str, declared: &oxbow::restrict::Declared) -> Vec<(String, Option<i64>, Option<i64>)> {
    let file = std::fs::read(fixtures().join(name)).unwrap();
    let index = std::fs::read(fixtures().join(format!("{name}.bai"))).unwrap();
    let t = oxbow::restrict::Restricted::new(Arc::new(BamTable::open(&file, Some(&index), BamOptions::default()).unwrap()) as Arc<dyn Table>, declared.clone());
    let mut scan = t.scan(&Region::All, &ScanOptions::default()).unwrap();
    rows(&drive(scan.as_mut(), |(s, e)| Ok(file[s as usize..(e as usize).min(file.len())].to_vec())).unwrap())
}

#[tokio::test]
async fn a_restricted_table_reads_its_declaration_in_the_declared_partitions() {
    use oxbow::restrict::Declared;
    let set = |v: &[(&str, i64, i64)]| oxbow::locus::LocusSet::from_intervals(v.iter().map(|&(c, s, e)| (c.to_string(), s, e)));
    // A union with overlapping items and the whole of c2, so that the
    // index gives enough chunks to cut into 3 partitions. A union of a
    // few small loci stays in one partition.
    let declared = Declared(set(&[("c1", 10_000, 10_100), ("c1", 10_050, 10_200), ("c2", 0, oxbow::options::OPEN_END)]));
    let want = core_restricted("partition/multi.bam", &declared);
    assert!(!want.is_empty());
    for (index, n) in [(true, 1), (true, 2), (true, 3), (false, 3)] {
        let ctx = SessionContext::new_with_config(SessionConfig::new().with_target_partitions(8));
        let companion = if index { Companion::Named(Location::new(store(), "partition/multi.bam.bai")) } else { Companion::Off };
        let full = bam_table(store(), Path::from("partition/multi.bam"), companion, BamOptions::default()).await.unwrap().with_min_partition_bytes(0).with_partitions(n);
        ctx.register_table("reads", Arc::new(full.restricted(declared.clone()))).unwrap();
        let df = reads(&ctx).await.select_columns(&["chrom", "start", "end"]).unwrap();
        let got = rows(&df.clone().collect().await.unwrap());
        assert_eq!(got, want, "index {index}, n = {n}");
        // The declared number of partitions, not the session's target;
        // without an index, the whole declaration is one partition.
        let p = plan(df).await;
        assert_eq!(find_exec(&p).unwrap().properties().partitioning.partition_count(), if index { n } else { 1 }, "index {index}, n = {n}");
    }
    // A filter on the locus applies to the declared rows; it does not
    // read other records.
    let ctx = SessionContext::new();
    let full = bam_table(store(), Path::from("partition/multi.bam"), Companion::Named(Location::new(store(), "partition/multi.bam.bai")), BamOptions::default()).await.unwrap();
    ctx.register_table("reads", Arc::new(full.restricted(declared.clone()))).unwrap();
    let c3 = filtered(&ctx, col("chrom").eq(lit("c3"))).await.count().await.unwrap();
    assert_eq!(c3, 0);
    let c2 = filtered(&ctx, col("chrom").eq(lit("c2"))).await.count().await.unwrap();
    assert_eq!(c2, want.iter().filter(|(c, _, _)| c == "c2").count());
}
