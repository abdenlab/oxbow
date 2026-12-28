//! FASTQ through the provider: one whole scan, plain and gzipped.

use std::sync::Arc;

use datafusion::prelude::SessionContext;
use object_store::ObjectStore;
use object_store::local::LocalFileSystem;
use object_store::path::Path;
use oxbow::fastq::{FastqOptions, FastqTable};
use oxbow::options::{Region, Table};
use oxbow::scan::{ScanOptions, drive};
use oxbow_datafusion::fastq_table;

#[tokio::test]
async fn plain_and_gzipped() {
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fixtures");
    let store: Arc<dyn ObjectStore> = Arc::new(LocalFileSystem::new_with_prefix(&dir).unwrap());
    let file = std::fs::read(dir.join("sample.fastq")).unwrap();
    let table = FastqTable::open(FastqOptions::default()).unwrap();
    let mut scan = table.scan(&Region::All, &ScanOptions::default()).unwrap();
    let n: usize = drive(scan.as_mut(), |(s, e)| Ok(file[s as usize..(e as usize).min(file.len())].to_vec())).unwrap().iter().map(|b| b.num_rows()).sum();
    assert!(n > 0);
    for name in ["sample.fastq", "sample.fastq.gz"] {
        let ctx = SessionContext::new();
        ctx.register_table("reads", Arc::new(fastq_table(store.clone(), Path::from(name), FastqOptions::default()).await.unwrap())).unwrap();
        assert_eq!(ctx.table("reads").await.unwrap().count().await.unwrap(), n, "{name}");
        let names = ctx.table("reads").await.unwrap().select_columns(&["name"]).unwrap();
        assert_eq!(names.collect().await.unwrap().iter().map(|b| b.num_rows()).sum::<usize>(), n, "{name}: projected");
    }
}
