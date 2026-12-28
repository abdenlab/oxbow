//! The drivers over local files: opening through the open protocol with
//! each kind of companion, splitting a table, and filling a scan.

use std::sync::{Arc, Mutex};

use object_store::local::LocalFileSystem;
use object_store::path::Path;
use oxbow::open::{Role, candidates};
use oxbow::options::{Region, Table};
use oxbow::scan::{ScanOptions, Step};
use oxbow::source::SparseBuffer;
use oxbow_io::Location;
use oxbow_io::drive::{self, Companion};

fn fixtures() -> std::path::PathBuf {
    std::path::PathBuf::from(concat!(env!("CARGO_MANIFEST_DIR"), "/../../fixtures"))
}

fn at(name: &str) -> Location {
    let store = Arc::new(LocalFileSystem::new_with_prefix(fixtures()).unwrap());
    Location::new(store, Path::from(name))
}

/// Read every row of `t` at `region` through `drive::fill`.
async fn rows(t: &dyn Table, main: &Location, region: &Region) -> usize {
    let size = main.size().await.unwrap();
    let mut scan = t.scan(region, &ScanOptions { file_size: Some(size), ..ScanOptions::default() }).unwrap();
    let mut n = 0;
    loop {
        let step = scan.step().unwrap();
        n += scan.take().iter().map(|b| b.num_rows()).sum::<usize>();
        match step {
            Step::Done => return n,
            Step::Need(ranges) => drive::fill(main, size, scan.as_mut(), &ranges).await.unwrap(),
        }
    }
}

#[tokio::test]
async fn opening_with_each_kind_of_companion() {
    let registry = oxbow::registry();
    let bam = registry.by_name("bam").unwrap();
    let main = at("sample.bam");

    // Derived names, the first missing: the second is used.
    let names = candidates("sample.bam", &bam.companions()[0]);
    let missing_first = vec![at("no-such.bai"), at(&names[0])];
    let opened = drive::open(&main, bam, |_| Companion::Candidates(missing_first.clone())).await.unwrap();
    assert_eq!(opened.info()["companions"]["index"], "found");
    let t = opened.table("").unwrap();
    let (chrom, len) = t.contigs()[0].clone();
    assert!(rows(t.as_ref(), &main, &Region::locus(&chrom, 0, len.unwrap() as i64)).await > 0);

    // None found, turned off, or no names to derive.
    let opened = drive::open(&main, bam, |_| Companion::Candidates(vec![at("no-such.bai")])).await.unwrap();
    assert_eq!(opened.info()["companions"]["index"], "absent");
    let opened = drive::open(&main, bam, |_| Companion::Off).await.unwrap();
    assert_eq!(opened.info()["companions"]["index"], "not looked for");
    let opened = drive::open(&main, bam, |_| Companion::Candidates(Vec::new())).await.unwrap();
    assert_eq!(opened.info()["companions"]["index"], "not looked for");
    assert!(rows(opened.table("").unwrap().as_ref(), &main, &Region::All).await > 0);

    // A named companion that is missing is an error.
    assert!(drive::open(&main, bam, |_| Companion::Named(at("no-such.bai"))).await.is_err());

    // FASTA's two companions, the .gzi in a second round.
    let fasta = registry.by_name("fasta").unwrap();
    let main = at("cram/ref.fa.gz");
    let opened = drive::open(&main, fasta, |role| match role {
        Role::Fai => Companion::Named(at("cram/ref.fa.gz.fai")),
        Role::Gzi => Companion::Named(at("cram/ref.fa.gz.gzi")),
        Role::Index => Companion::Off,
    })
    .await
    .unwrap();
    assert_eq!(opened.info()["companions"]["gzi"], "found");
}

#[tokio::test]
async fn splitting_a_bigwig_fetches_its_r_tree() {
    let main = at("partition/multi.bw");
    let opened = drive::open(&main, oxbow::registry().by_name("bigwig").unwrap(), |_| Companion::Off).await.unwrap();
    let t = opened.table("").unwrap();
    let size = main.size().await.unwrap();
    let source = Mutex::new(SparseBuffer::new());
    let parts = drive::partitions(&main, size, t.as_ref(), 4, None, &source).await.unwrap().unwrap();
    assert!(!parts.is_empty() && parts.len() <= 4, "{} partitions", parts.len());
    assert!(!source.lock().unwrap().is_empty(), "the R-tree was fetched");
}
