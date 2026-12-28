//! bigWig and bigBed through the provider, checked against core scans of
//! every contig. The split reads the R-tree from the file.

use std::sync::Arc;

use datafusion::arrow::array::{AsArray, RecordBatch};
use datafusion::arrow::datatypes::{DataType, Int64Type};
use datafusion::prelude::{SessionConfig, SessionContext, col, lit};
use object_store::ObjectStore;
use object_store::local::LocalFileSystem;
use object_store::path::Path;
use oxbow::bbi::{BbiFile, BbiOptions};
use oxbow::options::{Region, Table};
use oxbow::scan::{ScanOptions, drive};
use datafusion::physical_plan::ExecutionPlan;
use oxbow_datafusion::{BbiSource, OxbowExec, bbi_table};

type Row = (String, i64, i64);

fn fixtures() -> std::path::PathBuf {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fixtures")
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

fn core_rows(name: &str) -> Vec<Row> {
    let file = std::fs::read(fixtures().join(name)).unwrap();
    let table = Arc::new(BbiFile::open(&file).unwrap()).table(BbiOptions::default()).unwrap();
    let mut batches = Vec::new();
    for (chrom, length) in table.contigs() {
        let mut scan = table.scan(&Region::locus(&chrom, 0, length.unwrap() as i64), &ScanOptions::default()).unwrap();
        batches.extend(drive(scan.as_mut(), |(s, e)| Ok(file[s as usize..(e as usize).min(file.len())].to_vec())).unwrap());
    }
    rows(&batches)
}

#[tokio::test]
async fn bigwig_and_bigbed() {
    let store: Arc<dyn ObjectStore> = Arc::new(LocalFileSystem::new_with_prefix(fixtures()).unwrap());
    for name in ["sample.bw", "sample.bb"] {
        let all = core_rows(name);
        assert!(!all.is_empty(), "{name}");
        let ctx = SessionContext::new_with_config(SessionConfig::new().with_target_partitions(4));
        ctx.register_table("t", Arc::new(bbi_table(store.clone(), Path::from(name), BbiOptions::default()).await.unwrap())).unwrap();
        let got = rows(&ctx.table("t").await.unwrap().select_columns(&["chrom", "start", "end"]).unwrap().collect().await.unwrap());
        assert_eq!(got, all, "{name}: every record");

        let (chrom, s, e) = all[all.len() / 2].clone();
        let (a, b) = (s, e + 5_000);
        let want: Vec<Row> = all.iter().filter(|(c, rs, re)| *c == chrom && *rs < b && *re > a).cloned().collect();
        let df = ctx.table("t").await.unwrap().filter(col("chrom").eq(lit(chrom.clone())).and(col("start").lt(lit(b))).and(col("end").gt(lit(a)))).unwrap();
        assert_eq!(rows(&df.select_columns(&["chrom", "start", "end"]).unwrap().collect().await.unwrap()), want, "{name}: {chrom}:{a}-{b}");
    }
}

/// Files whose R-tree has several levels (`fixtures/partition/make.py`):
/// the split cuts contigs, and every record comes back once, also for a
/// query whose loci many long bigBed features span.
#[tokio::test]
async fn deep_indexes_split_inside_contigs() {
    let store: Arc<dyn ObjectStore> = Arc::new(LocalFileSystem::new_with_prefix(fixtures()).unwrap());
    for name in ["partition/multi.bw", "partition/multi.bb"] {
        let all = core_rows(name);
        let table = bbi_table(store.clone(), Path::from(name), BbiOptions::default()).await.unwrap().with_min_partition_bytes(0);
        let ctx = SessionContext::new_with_config(SessionConfig::new().with_target_partitions(8));
        ctx.register_table("t", Arc::new(table)).unwrap();
        let df = ctx.table("t").await.unwrap().select_columns(&["chrom", "start", "end"]).unwrap();
        let split = parts(&df.clone().create_physical_plan().await.unwrap());
        assert!(split.len() > 4, "{name}: {split:?}");
        let cut = split.iter().flatten().any(|p| !p.split_once(':').unwrap().1.starts_with("0-"));
        assert!(cut, "{name}: no contig was cut: {split:?}");
        assert_eq!(rows(&df.collect().await.unwrap()), all, "{name}: every record");

        let (a, b) = (50_000, 150_000);
        let want: Vec<Row> = all.iter().filter(|(c, s, e)| c == "c1" && *s < b && *e > a).cloned().collect();
        let df = ctx.table("t").await.unwrap().filter(col("chrom").eq(lit("c1")).and(col("start").lt(lit(b))).and(col("end").gt(lit(a)))).unwrap();
        let df = df.select_columns(&["chrom", "start", "end"]).unwrap();
        let split = parts(&df.clone().create_physical_plan().await.unwrap());
        assert!(split.len() > 1, "{name}: {split:?}");
        assert_eq!(rows(&df.collect().await.unwrap()), want, "{name}: c1:{a}-{b}");
    }
}

fn parts(p: &Arc<dyn ExecutionPlan>) -> Vec<Vec<String>> {
    fn find(p: &Arc<dyn ExecutionPlan>) -> Option<Arc<dyn ExecutionPlan>> {
        if p.name() == "OxbowExec" {
            return Some(p.clone());
        }
        p.children().into_iter().find_map(find)
    }
    let exec = find(p).expect("an OxbowExec in the plan");
    let any: &dyn std::any::Any = exec.as_ref();
    any.downcast_ref::<OxbowExec>().unwrap().parts()
}

/// Every zoom level as a table: each split into several partitions, and
/// the rows those return the same as the core's scans of every contig.
#[tokio::test]
async fn zoom_levels_are_tables() {
    let store: Arc<dyn ObjectStore> = Arc::new(LocalFileSystem::new_with_prefix(fixtures()).unwrap());
    for name in ["partition/multi.bw", "partition/multi.bb"] {
        let bytes = std::fs::read(fixtures().join(name)).unwrap();
        let core = Arc::new(BbiFile::open(&bytes).unwrap());
        let source = BbiSource::open(store.clone(), Path::from(name)).await.unwrap();
        assert!(!source.file().zoom_levels.is_empty(), "{name}");
        let mut split_any = false;
        for level in 0..source.file().zoom_levels.len() {
            let table = core.zoom(level, None).unwrap();
            let mut batches = Vec::new();
            for (chrom, length) in table.contigs() {
                let mut scan = table.scan(&Region::locus(&chrom, 0, length.unwrap() as i64), &ScanOptions::default()).unwrap();
                batches.extend(drive(scan.as_mut(), |(s, e)| Ok(bytes[s as usize..(e as usize).min(bytes.len())].to_vec())).unwrap());
            }
            let all = rows(&batches);
            assert!(!all.is_empty(), "{name}, level {level}");

            let ctx = SessionContext::new_with_config(SessionConfig::new().with_target_partitions(4));
            ctx.register_table("z", Arc::new(source.zoom(level).unwrap().with_min_partition_bytes(0))).unwrap();
            let df = ctx.table("z").await.unwrap();
            assert!(df.schema().field_with_unqualified_name("sum_squares").is_ok(), "{name}: a summary schema");
            let df = df.select_columns(&["chrom", "start", "end"]).unwrap();
            split_any |= parts(&df.clone().create_physical_plan().await.unwrap()).len() > 1;
            assert_eq!(rows(&df.collect().await.unwrap()), all, "{name}, level {level}");
        }
        assert!(split_any, "{name}: no zoom level was split");
    }
}
