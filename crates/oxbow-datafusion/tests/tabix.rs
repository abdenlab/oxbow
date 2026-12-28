//! BED, GFF3, GTF and generic tabix tables through the provider, checked
//! against the core's whole-file scans.

use std::sync::Arc;

use datafusion::arrow::array::{AsArray, RecordBatch};
use datafusion::arrow::datatypes::{DataType, Int64Type};
use datafusion::prelude::{SessionConfig, SessionContext, col, lit};
use object_store::ObjectStore;
use object_store::local::LocalFileSystem;
use object_store::path::Path;
use oxbow::gxf::Flavor;
use oxbow::options::{Region, Table};
use oxbow::scan::{ScanOptions, drive};
use oxbow::bed::BedTable;
use oxbow::generic::GenericTable;
use oxbow::gxf::GxfTable;
use oxbow_datafusion::{Companion, Location, OxbowTable, bed_table, generic_table, gxf_table};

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

fn core_rows(table: &dyn Table, name: &str) -> Vec<Row> {
    let file = std::fs::read(fixtures().join(name)).unwrap();
    let mut scan = table.scan(&Region::All, &ScanOptions::default()).unwrap();
    rows(&drive(scan.as_mut(), |(s, e)| Ok(file[s as usize..(e as usize).min(file.len())].to_vec())).unwrap())
}

async fn check(name: &str, core: &dyn Table, provider: OxbowTable) {
    let all = core_rows(core, name);
    assert!(!all.is_empty(), "{name}");
    let ctx = SessionContext::new_with_config(SessionConfig::new().with_target_partitions(4));
    ctx.register_table("t", Arc::new(provider.with_min_partition_bytes(0))).unwrap();
    let got = rows(&ctx.table("t").await.unwrap().select_columns(&["chrom", "start", "end"]).unwrap().collect().await.unwrap());
    assert_eq!(got, all, "{name}: every record");

    // An overlap query on the first record's contig, around its middle.
    let (chrom, s, e) = all[all.len() / 2].clone();
    let (a, b) = (s, e + 10_000);
    let want: Vec<Row> = all.iter().filter(|(c, rs, re)| *c == chrom && ((*rs < b && *re > a) || (rs == re && *rs >= a && *rs < b))).cloned().collect();
    let df = ctx.table("t").await.unwrap().filter(col("chrom").eq(lit(chrom.clone())).and(col("start").lt(lit(b))).and(col("end").gt(lit(a)))).unwrap();
    let got = rows(&df.select_columns(&["chrom", "start", "end"]).unwrap().collect().await.unwrap());
    assert_eq!(got, want, "{name}: {chrom}:{a}-{b}");
}

fn index(name: &str) -> Vec<u8> {
    std::fs::read(fixtures().join(format!("{name}.tbi"))).unwrap()
}

#[tokio::test]
async fn bed() {
    let name = "sample.bed.gz";
    let core = BedTable::open(Some(&index(name)), Default::default()).unwrap();
    let provider = bed_table(store(), Path::from(name), Companion::Named(Location::new(store(), format!("{name}.tbi"))), Default::default()).await.unwrap();
    check(name, &core, provider).await;
}

#[tokio::test]
async fn gff3_and_gtf() {
    for (name, flavor) in [("sample.sorted.gff.gz", Flavor::Gff3), ("sample.sorted.gtf.gz", Flavor::Gtf)] {
        let core = GxfTable::open(Some(&index(name)), flavor, Default::default()).unwrap();
        let provider = gxf_table(store(), Path::from(name), Companion::Named(Location::new(store(), format!("{name}.tbi"))), flavor, Default::default()).await.unwrap();
        check(name, &core, provider).await;
    }
}

#[tokio::test]
async fn generic() {
    let name = "sample.bed.gz";
    let core = GenericTable::open(Some(&index(name)), Default::default()).unwrap();
    let provider = generic_table(store(), Path::from(name), Companion::Named(Location::new(store(), format!("{name}.tbi"))), Default::default()).await.unwrap();
    check(name, &core, provider).await;
}
