//! FASTA records through the provider, checked against the core's scan:
//! one whole scan without an index, plain, gzipped and in two gzip
//! members, and runs of records split by the `.fai`, plain and bgzipped.

use std::io::Write;
use std::sync::Arc;

use datafusion::arrow::array::{AsArray, RecordBatch};
use datafusion::arrow::datatypes::DataType;
use datafusion::physical_plan::ExecutionPlan;
use datafusion::prelude::{SessionConfig, SessionContext, col, lit};
use object_store::local::LocalFileSystem;
use object_store::memory::InMemory;
use object_store::path::Path;
use object_store::{ObjectStore, ObjectStoreExt, PutPayload};
use oxbow::fasta::{FastaOptions, FastaTable};
use oxbow::options::{Region, Table};
use oxbow::scan::{ScanOptions, drive};
use oxbow_datafusion::{Companion, Location, OxbowExec, fasta_table};

/// Each record's name and sequence, in file order.
fn records(batches: &[RecordBatch]) -> Vec<(String, String)> {
    let mut out = Vec::new();
    for b in batches {
        let text = |name: &str| datafusion::arrow::compute::cast(b.column_by_name(name).unwrap(), &DataType::LargeUtf8).unwrap();
        let (names, seqs) = (text("name"), text("sequence"));
        let (names, seqs) = (names.as_string::<i64>(), seqs.as_string::<i64>());
        for i in 0..b.num_rows() {
            out.push((names.value(i).to_string(), seqs.value(i).to_string()));
        }
    }
    out
}

#[tokio::test]
async fn plain_and_gzipped() {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fixtures/sample-ref.fa");
    let plain = std::fs::read(path).unwrap();
    let gzip = |bytes: &[u8]| {
        let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        gz.write_all(bytes).unwrap();
        gz.finish().unwrap()
    };
    let gzipped = gzip(&plain);
    // Two gzip members back to back, as bgzip writes, split mid-record.
    let half = plain.len() / 2;
    let members = [gzip(&plain[..half]), gzip(&plain[half..])].concat();

    let table = FastaTable::open_with(None, FastaOptions::default()).unwrap();
    let mut scan = table.scan(&Region::All, &ScanOptions::default()).unwrap();
    let want = records(&drive(scan.as_mut(), |(s, e)| Ok(plain[s as usize..(e as usize).min(plain.len())].to_vec())).unwrap());
    assert!(want.len() > 1 && want.iter().all(|(_, s)| !s.is_empty()));

    let store: Arc<dyn ObjectStore> = Arc::new(InMemory::new());
    for (name, bytes) in [("ref.fa", plain), ("ref.fa.gz", gzipped), ("members.fa.gz", members)] {
        store.put(&Path::from(name), PutPayload::from(bytes)).await.unwrap();
        let ctx = SessionContext::new();
        ctx.register_table("seqs", Arc::new(fasta_table(store.clone(), Path::from(name), Companion::Off, Companion::Off, FastaOptions::default()).await.unwrap())).unwrap();
        let got = records(&ctx.table("seqs").await.unwrap().collect().await.unwrap());
        assert_eq!(got, want, "{name}");
        let (first, _) = &want[0];
        let df = ctx.table("seqs").await.unwrap().filter(col("name").eq(lit(first.clone()))).unwrap().select_columns(&["name", "sequence"]).unwrap();
        assert_eq!(records(&df.collect().await.unwrap()), want[..1], "{name}: one record by name");
    }
}

/// With a `.fai` (and the `.gzi` of a bgzipped file), a query is split
/// into runs of whole records, and every record comes back once.
#[tokio::test]
async fn the_fai_splits_the_records() {
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fixtures/partition");
    let plain = std::fs::read(dir.join("multi.fa")).unwrap();
    let table = FastaTable::open_with(None, FastaOptions::default()).unwrap();
    let mut scan = table.scan(&Region::All, &ScanOptions::default()).unwrap();
    let mut want = records(&drive(scan.as_mut(), |(s, e)| Ok(plain[s as usize..(e as usize).min(plain.len())].to_vec())).unwrap());
    want.sort();

    let store: Arc<dyn ObjectStore> = Arc::new(LocalFileSystem::new_with_prefix(&dir).unwrap());
    for (name, gzi) in [("multi.fa", Companion::Off), ("multi.fa.gz", Companion::Named(Location::new(store.clone(), "multi.fa.gz.gzi")))] {
        let fai = Companion::Named(Location::new(store.clone(), format!("{name}.fai")));
        let table = fasta_table(store.clone(), Path::from(name), fai, gzi, FastaOptions::default()).await.unwrap().with_min_partition_bytes(0);
        let ctx = SessionContext::new_with_config(SessionConfig::new().with_target_partitions(8));
        ctx.register_table("seqs", Arc::new(table)).unwrap();
        let df = ctx.table("seqs").await.unwrap();
        let split = parts(&df.clone().create_physical_plan().await.unwrap());
        assert!(split.len() > 4, "{name}: {split:?}");
        let mut got = records(&df.collect().await.unwrap());
        got.sort();
        assert_eq!(got, want, "{name}");
        let names = ctx.table("seqs").await.unwrap().select_columns(&["name"]).unwrap().count().await.unwrap();
        assert_eq!(names, want.len(), "{name}: projected");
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
