//! Snapshots (`oxbow::snapshot`): every format's fixtures, opened, taken
//! as a snapshot, encoded, decoded and reopened, give the same opened file
//! without fetching anything; and reopening refuses what it cannot use.

use std::collections::HashMap;
use std::sync::Arc;

use arrow_array::RecordBatch;

use oxbow::open::{Absence, Object, Opened, Range, Receive, Request, Role, drive_with_snapshot};
use oxbow::options::{Region, Table};
use oxbow::scan::{ScanOptions, drive as drive_scan};
use oxbow::snapshot::{Snapshot, reopen};

fn fixture(name: &str) -> Vec<u8> {
    std::fs::read(format!("{}/../../fixtures/{name}", env!("CARGO_MANIFEST_DIR"))).unwrap()
}

/// A host over files in memory, answering each request in one piece and
/// reporting each object's size, or a companion it does not have as absent.
struct Files {
    main: Vec<u8>,
    companions: HashMap<Role, Vec<u8>>,
}

impl Files {
    fn fetch(&self, r: &Request, rx: &mut dyn Receive) -> oxbow::Result<()> {
        let file = match &r.object {
            Object::Main => &self.main,
            Object::Companion(role) => match self.companions.get(role) {
                Some(b) => b,
                None => {
                    rx.absent(&r.object, Absence::NotFound);
                    return Ok(());
                }
            },
            Object::Key(_) => unreachable!(),
        };
        let len = file.len() as u64;
        let (s, e) = match r.range {
            Range::Whole => (0, len),
            Range::Span(s, e) => (s.min(len), e.min(len)),
        };
        rx.add(&r.object, s, file[s as usize..e as usize].to_vec());
        rx.size(&r.object, len);
        Ok(())
    }
}

/// `name` opened as `format`, with the companions given, and its snapshot.
fn open(format: &str, name: &str, companions: &[(Role, &str)]) -> (Arc<dyn Opened>, Snapshot, Vec<u8>) {
    let files = Files { main: fixture(name), companions: companions.iter().map(|&(r, n)| (r, fixture(n))).collect() };
    let f = oxbow::registry().by_name(format).unwrap();
    let (opened, snapshot) = drive_with_snapshot(f.open(None).unwrap(), f.name(), |r, rx| files.fetch(r, rx)).unwrap();
    (opened, snapshot, files.main)
}

fn rows(t: &dyn Table, file: &[u8]) -> Option<Vec<RecordBatch>> {
    let mut scan = t.scan(&Region::All, &ScanOptions::default()).ok()?;
    Some(drive_scan(scan.as_mut(), |(s, e)| Ok(file[(s as usize).min(file.len())..(e as usize).min(file.len())].to_vec())).unwrap())
}

/// A format, a fixture, and its companions by role.
type Case = (&'static str, &'static str, &'static [(Role, &'static str)]);

const CASES: &[Case] = &[
    ("bam", "sample.bam", &[(Role::Index, "sample.bam.bai")]),
    ("bam", "sample.bam", &[]),
    ("sam", "sample.sam.gz", &[(Role::Index, "sample.sam.gz.tbi")]),
    ("cram", "cram/reads.cram", &[(Role::Index, "cram/reads.cram.crai")]),
    ("vcf", "sample.vcf.gz", &[(Role::Index, "sample.vcf.gz.tbi")]),
    ("bcf", "sample.bcf", &[(Role::Index, "sample.bcf.csi")]),
    ("bed", "sample.bed.gz", &[(Role::Index, "sample.bed.gz.tbi")]),
    ("gff", "sample.sorted.gff.gz", &[(Role::Index, "sample.sorted.gff.gz.tbi")]),
    ("gtf", "sample.sorted.gtf.gz", &[(Role::Index, "sample.sorted.gtf.gz.tbi")]),
    ("bigwig", "sample.bw", &[]),
    ("bigbed", "sample.bb", &[]),
    ("fasta", "cram/ref.fa.gz", &[(Role::Fai, "cram/ref.fa.gz.fai"), (Role::Gzi, "cram/ref.fa.gz.gzi")]),
    ("fasta", "slices.fa", &[(Role::Fai, "slices.fa.fai")]),
    ("fastq", "sample.fastq.gz", &[]),
];

#[test]
fn every_format_reopens_from_its_snapshot_without_fetching() {
    for &(format, name, companions) in CASES {
        let what = format!("{format} {name} with {} companions", companions.len());
        let (opened, snapshot, file) = open(format, name, companions);
        assert_eq!(snapshot.format(), format, "{what}");
        let decoded = Snapshot::from_bytes(&snapshot.to_bytes()).unwrap();
        assert_eq!(decoded, snapshot, "{what}: the encoding round-trips");
        let f = oxbow::registry().by_name(format).unwrap();
        // `reopen` has no host to call: it can only use the snapshot.
        let again = reopen(f, &decoded).unwrap();
        assert_eq!(again.info(), opened.info(), "{what}: info");
        assert_eq!(again.size(), opened.size(), "{what}: size");
        let (a, b) = (opened.table("").unwrap(), again.table("").unwrap());
        assert_eq!(a.schema(), b.schema(), "{what}: schema");
        assert_eq!(a.contigs(), b.contigs(), "{what}: contigs");
        // CRAM needs its reference to read records.
        if format != "cram" {
            let want = rows(a.as_ref(), &file);
            assert!(want.is_some(), "{what}: a whole read");
            assert_eq!(rows(b.as_ref(), &file), want, "{what}: records");
        }
    }
}

#[test]
fn an_absent_companion_stays_absent() {
    let (opened, snapshot, _) = open("bam", "sample.bam", &[]);
    let again = reopen(oxbow::registry().by_name("bam").unwrap(), &snapshot).unwrap();
    assert_eq!(again.info()["companions"], opened.info()["companions"]);
    assert!(again.table("").unwrap().scan(&Region::locus("chr1", 0, 1000), &ScanOptions::default()).is_err(), "no index, so no region reads");
}

#[test]
fn reopening_refuses_what_it_cannot_use() {
    let (_, snapshot, _) = open("bam", "sample.bam", &[(Role::Index, "sample.bam.bai")]);
    let registry = oxbow::registry();
    let err = |r: oxbow::Result<Arc<dyn Opened>>| r.map(|_| ()).expect_err("an error").to_string();

    assert!(err(reopen(registry.by_name("vcf").unwrap(), &snapshot)).contains("not a vcf file"));

    let bytes = snapshot.to_bytes();
    let e = |b: &[u8]| Snapshot::from_bytes(b).expect_err("an error").to_string();
    assert!(e(b"NOTSNAP!").contains("does not start with OXSNAP"));
    let mut other = bytes.clone();
    other[6..10].copy_from_slice(&99u32.to_le_bytes());
    assert!(e(&other).contains("encoding version 99"));
    assert!(e(&bytes[..bytes.len() - 3]).contains("truncated"));
    let mut longer = bytes.clone();
    longer.push(0);
    assert!(e(&longer).contains("after its end"));

    // A snapshot that holds too little, as one taken by another version of
    // the format's opening might: a BAM of 1,000,000 bytes of which it holds
    // only the first 10. Encoded by hand, to check the encoding too.
    let mut short = Vec::new();
    short.extend_from_slice(b"OXSNAP");
    short.extend_from_slice(&1u32.to_le_bytes());
    short.extend_from_slice(&3u64.to_le_bytes());
    short.extend_from_slice(b"bam");
    short.extend_from_slice(&1u64.to_le_bytes()); // one object
    short.push(0); // the main file
    short.push(1);
    short.extend_from_slice(&1_000_000u64.to_le_bytes()); // its size
    short.push(0); // no eof
    short.push(0); // not absent
    short.extend_from_slice(&1u64.to_le_bytes()); // one piece
    short.extend_from_slice(&0u64.to_le_bytes());
    short.extend_from_slice(&10u64.to_le_bytes());
    short.extend_from_slice(&fixture("sample.bam")[..10]);
    let short = Snapshot::from_bytes(&short).unwrap();
    assert_eq!(short.size(), Some(1_000_000));
    assert!(err(reopen(registry.by_name("bam").unwrap(), &short)).contains("does not hold"));
}
