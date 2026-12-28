//! The planner (`oxbow::plan`): a region of several intervals gives each
//! intersecting record once, in file order, however it is split; and a
//! table without an index is refused or read whole, as asked.

use arrow_array::RecordBatch;
use arrow_array::cast::AsArray;
use arrow_array::types::Int64Type;

use oxbow::bam::{BamOptions, BamTable};
use oxbow::bbi::{BbiFile, BbiOptions};
use oxbow::locus::LocusSet;
use oxbow::options::{Region, Table};
use oxbow::partition::{Part, Partition};
use oxbow::plan::{Plan, PlanOptions, Query, narrow, parts_of, plan, scan_partition, scan_query};
use oxbow::restrict::{Declared, Restricted};
use oxbow::scan::{Scan, ScanOptions, drive};
use oxbow::source::SparseBuffer;

fn fixture(name: &str) -> Vec<u8> {
    std::fs::read(format!("{}/../../fixtures/{name}", env!("CARGO_MANIFEST_DIR"))).unwrap()
}

fn run(mut scan: Box<dyn Scan>, file: &[u8]) -> Vec<RecordBatch> {
    drive(scan.as_mut(), |(s, e)| Ok(file[(s as usize).min(file.len())..(e as usize).min(file.len())].to_vec())).unwrap()
}

/// A read: its name, contig, start and end, in the order scanned.
type Read = (String, String, i64, i64);

fn reads(batches: &[RecordBatch]) -> Vec<Read> {
    let mut out = Vec::new();
    for b in batches {
        let name = b.column_by_name("name").unwrap().as_string::<i32>();
        let chrom = strings(b.column_by_name("chrom").unwrap());
        let start = b.column_by_name("start").unwrap().as_primitive::<Int64Type>();
        let end = b.column_by_name("end").unwrap().as_primitive::<Int64Type>();
        for i in 0..b.num_rows() {
            out.push((name.value(i).to_string(), chrom[i].clone(), start.value(i), end.value(i)));
        }
    }
    out
}

fn strings(a: &arrow_array::ArrayRef) -> Vec<String> {
    match a.data_type() {
        arrow_schema::DataType::Utf8 => a.as_string::<i32>().iter().map(|v| v.unwrap_or("").to_string()).collect(),
        _ => {
            let d = a.as_dictionary::<arrow_array::types::Int32Type>();
            let values = d.values().as_string::<i32>();
            d.keys().iter().map(|k| k.map_or(String::new(), |k| values.value(k as usize).to_string())).collect()
        }
    }
}

/// The partitions of `query`, fetching from `file` what the plan asks for.
fn partitions(table: &dyn Table, file: &[u8], query: &Query, opts: PlanOptions) -> Vec<Partition> {
    let mut source = SparseBuffer::new();
    for _ in 0..16 {
        match plan(table, query, &opts, &source).unwrap() {
            Plan::Done(p) => return p,
            Plan::Need(ranges) => {
                for (s, e) in ranges {
                    let (s, e) = ((s as usize).min(file.len()), (e as usize).min(file.len()));
                    source.insert(s as u64, file[s..e].to_vec());
                }
                source.merge_adjacent();
            }
        }
    }
    panic!("the plan did not finish");
}

fn read_partition(table: &dyn Table, file: &[u8], p: &Partition) -> Vec<Read> {
    reads(&run(scan_partition(table, p, &ScanOptions::default()).unwrap(), file))
}

fn bam() -> (BamTable, Vec<u8>) {
    let file = fixture("partition/multi.bam");
    let t = BamTable::open(&file, Some(&fixture("partition/multi.bam.bai")), BamOptions::default()).unwrap();
    (t, file)
}

/// The placed reads of the whole file that intersect any interval of the
/// region, in file order.
fn expected(table: &dyn Table, file: &[u8], intervals: &[(&str, i64, i64)]) -> Vec<Read> {
    let all = reads(&run(table.scan(&Region::All, &ScanOptions::default()).unwrap(), file));
    all.into_iter().filter(|(_, c, s, e)| intervals.iter().any(|&(ic, is, ie)| ic == c && *s < ie && *e > is)).collect()
}

fn set(intervals: &[(&str, i64, i64)]) -> LocusSet {
    LocusSet::from_intervals(intervals.iter().map(|&(c, s, e)| (c.to_string(), s, e)))
}

/// Intervals with gaps that reads cross, two that overlap, two that touch,
/// and contigs given out of file order.
const UNION: &[(&str, i64, i64)] = &[("c2", 1_000, 5_000), ("c1", 10_000, 10_050), ("c1", 10_100, 10_150), ("c1", 50_000, 80_000), ("c1", 70_000, 90_000), ("c1", 90_000, 95_000), ("c3", 0, 20_000)];

#[test]
fn a_union_gives_each_record_once_in_file_order() {
    let (t, file) = bam();
    let want = expected(&t, &file, UNION);
    assert!(want.len() > 100);
    // A read that crosses the gap between two intervals is there once.
    assert!(want.iter().any(|(_, c, s, e)| c == "c1" && *s < 10_050 && *e > 10_100));
    let one = partitions(&t, &file, &Query::Region(set(UNION)), PlanOptions::default());
    assert_eq!(one.len(), 1);
    assert_eq!(read_partition(&t, &file, &one[0]), want, "one partition, in file order");

    // However the region is split, the partitions hold each record once.
    for n in [2, 3, 8, 64] {
        let parts = partitions(&t, &file, &Query::Region(set(UNION)), PlanOptions { n, ..PlanOptions::default() });
        assert!(parts.len() <= n, "{} partitions for n = {n}", parts.len());
        let got: Vec<Read> = parts.iter().flat_map(|p| read_partition(&t, &file, p)).collect();
        assert_eq!(got, want, "n = {n}");
    }
}

#[test]
fn without_an_index_a_region_is_refused_or_read_whole() {
    let (_, file) = bam();
    let t = BamTable::open(&file, None, BamOptions::default()).unwrap();
    let query = Query::Region(set(&[("c1", 0, 1_000)]));
    let err = plan(&t, &query, &PlanOptions::default(), &SparseBuffer::new()).unwrap_err().to_string();
    assert!(err.contains("index"), "{err}");
    let lenient = partitions(&t, &file, &query, PlanOptions { exact: false, ..PlanOptions::default() });
    assert_eq!(lenient, vec![Partition { parts: vec![Part::All], bytes: 0 }]);
    let all = partitions(&t, &file, &Query::All, PlanOptions { n: 4, ..PlanOptions::default() });
    assert_eq!(all, vec![Partition { parts: vec![Part::All], bytes: 0 }]);
    assert_eq!(read_partition(&t, &file, &all[0]).len(), 9_999);
}

#[test]
fn an_unknown_contig_is_an_error_when_exact() {
    let (t, file) = bam();
    let query = Query::Region(set(&[("c1", 0, 1_000), ("chrX", 0, 10)]));
    let err = plan(&t, &query, &PlanOptions::default(), &SparseBuffer::new()).unwrap_err().to_string();
    assert!(err.contains("chrX"), "{err}");
    let lenient = partitions(&t, &file, &query, PlanOptions { exact: false, ..PlanOptions::default() });
    assert_eq!(read_partition(&t, &file, &lenient[0]), expected(&t, &file, &[("c1", 0, 1_000)]));
    assert_eq!(partitions(&t, &file, &Query::Region(LocusSet::default()), PlanOptions::default()), vec![]);
}

#[test]
fn every_record_with_the_unplaced_ones() {
    let (t, file) = bam();
    let parts = partitions(&t, &file, &Query::All, PlanOptions { n: 4, ..PlanOptions::default() });
    let total: usize = parts.iter().map(|p| read_partition(&t, &file, p).len()).sum();
    assert_eq!(total, 9_999);
    // A minimum size per partition makes fewer of them.
    let few = partitions(&t, &file, &Query::All, PlanOptions { n: 64, min_partition_bytes: 1 << 30, ..PlanOptions::default() });
    assert!(few.len() <= 2, "{} partitions", few.len());
}

#[test]
fn narrowing_parts_keeps_each_record_once() {
    let (t, file) = bam();
    let region = set(UNION);
    let want = expected(&t, &file, UNION);
    for n in [1, 3, 8] {
        let parts = partitions(&t, &file, &Query::All, PlanOptions { n, ..PlanOptions::default() });
        let got: Vec<Read> = parts
            .iter()
            .flat_map(|p| {
                let narrowed = Partition { parts: narrow(&p.parts, &region), bytes: p.bytes };
                read_partition(&t, &file, &narrowed)
            })
            .collect();
        let mut got_sorted = got.clone();
        got_sorted.sort();
        let mut want_sorted = want.clone();
        want_sorted.sort();
        assert_eq!(got_sorted, want_sorted, "n = {n}");
    }
}

#[test]
fn a_bigwig_region_asks_for_its_r_tree() {
    let file = fixture("partition/multi.bw");
    let t = std::sync::Arc::new(BbiFile::open(&file).unwrap()).table(BbiOptions::default()).unwrap();
    let region = set(&[("c1", 0, 50_000), ("c2", 10_000, 20_000)]);
    let mut source = SparseBuffer::new();
    let first = plan(&t, &Query::Region(region.clone()), &PlanOptions { n: 4, ..PlanOptions::default() }, &source).unwrap();
    assert!(matches!(first, Plan::Need(_)), "the split reads the R-tree first");
    if let Plan::Need(ranges) = first {
        for (s, e) in ranges {
            source.insert(s, file[s as usize..(e as usize).min(file.len())].to_vec());
        }
    }
    let parts = partitions(&t, &file, &Query::Region(region), PlanOptions { n: 4, ..PlanOptions::default() });
    let rows: usize = parts.iter().map(|p| run(scan_partition(&t, p, &ScanOptions::default()).unwrap(), &file).iter().map(|b| b.num_rows()).sum::<usize>()).sum();
    assert!(rows > 0);
}

#[test]
fn a_claiming_partition_builds_start_for_its_claims() {
    let (t, file) = bam();
    let parts = partitions(&t, &file, &Query::Region(set(UNION)), PlanOptions { n: 3, ..PlanOptions::default() });
    assert!(parts.iter().flat_map(|p| &p.parts).any(|p| matches!(p, Part::Locus { min_start, .. } if *min_start != i64::MIN)));
    let opts = ScanOptions { columns: Some(vec!["name".into()]), ..ScanOptions::default() };
    let mut names = Vec::new();
    for p in &parts {
        let batches = run(scan_partition(&t, p, &opts).unwrap(), &file);
        for b in &batches {
            assert_eq!(b.schema().fields().iter().map(|f| f.name().as_str()).collect::<Vec<_>>(), ["name"]);
            names.extend(b.column(0).as_string::<i32>().iter().map(|v| v.unwrap().to_string()));
        }
    }
    let want: Vec<String> = expected(&t, &file, UNION).into_iter().map(|r| r.0).collect();
    assert_eq!(names, want);
}

#[test]
fn the_unplaced_records_are_one_partition_and_a_partition_is_not_planned() {
    let (t, file) = bam();
    let parts = partitions(&t, &file, &Query::Unplaced, PlanOptions { n: 4, ..PlanOptions::default() });
    assert_eq!(parts, vec![Partition { parts: vec![Part::Unplaced], bytes: 0 }]);
    let unplaced = reads(&run(scan_query(&t, &Query::Unplaced, &ScanOptions::default()).unwrap(), &file));
    assert_eq!(read_partition(&t, &file, &parts[0]), unplaced);
    let query = Query::Partition { declared: None, partition: parts[0].clone() };
    let err = plan(&t, &query, &PlanOptions::default(), &SparseBuffer::new()).unwrap_err().to_string();
    assert!(err.contains("a partition is scanned, not planned"), "{err}");
}

#[test]
fn a_declared_query_plans_and_scans_as_the_restricted_table() {
    let (_, file) = bam();
    for index in [true, false] {
        let t = BamTable::open(&file, index.then(|| fixture("partition/multi.bam.bai")).as_deref(), BamOptions::default()).unwrap();
        let shared: std::sync::Arc<dyn Table> = std::sync::Arc::new(BamTable::open(&file, index.then(|| fixture("partition/multi.bam.bai")).as_deref(), BamOptions::default()).unwrap());
        for declared in [Declared(set(UNION)), Declared(set(&[("c1", 10_000, 10_100), ("c2", 0, 700)]))] {
            let restricted = Restricted::new(shared.clone(), declared.clone());
            let opts = PlanOptions { n: 3, ..PlanOptions::default() };
            let got = partitions(&t, &file, &Query::Declared(declared.clone()), opts);
            assert_eq!(got, partitions(&restricted, &file, &Query::All, opts), "index {index}");
            // The whole declaration, and each partition of it.
            let whole = reads(&run(scan_query(&t, &Query::Declared(declared.clone()), &ScanOptions::default()).unwrap(), &file));
            assert_eq!(whole, reads(&run(restricted.scan(&Region::All, &ScanOptions::default()).unwrap(), &file)));
            for p in &got {
                let query = Query::Partition { declared: Some(declared.clone()), partition: p.clone() };
                let one = reads(&run(scan_query(&t, &query, &ScanOptions::default()).unwrap(), &file));
                assert_eq!(one, read_partition(&restricted, &file, p), "index {index}");
            }
        }
    }
}

#[test]
fn a_region_query_scans_without_planning() {
    // A bigWig's plan reads its R-tree first; its scan is built without
    // any bytes and reads the region's records.
    let file = fixture("partition/multi.bw");
    let t = std::sync::Arc::new(BbiFile::open(&file).unwrap()).table(BbiOptions::default()).unwrap();
    let region = set(&[("c1", 0, 50_000), ("c2", 10_000, 20_000)]);
    let parts = partitions(&t, &file, &Query::Region(region.clone()), PlanOptions::default());
    let planned: Vec<RecordBatch> = parts.iter().flat_map(|p| run(scan_partition(&t, p, &ScanOptions::default()).unwrap(), &file)).collect();
    let scanned = run(scan_query(&t, &Query::Region(region.clone()), &ScanOptions::default()).unwrap(), &file);
    let rows = |b: &[RecordBatch]| b.iter().map(|b| b.num_rows()).sum::<usize>();
    assert!(rows(&scanned) > 0);
    assert_eq!(rows(&scanned), rows(&planned));
}

#[test]
fn a_region_query_resolves_open_ends() {
    let (t, file) = bam();
    let open: Query = serde_json::from_str(r#"{"union": [["c2", 1000, null]]}"#).unwrap();
    let length = t.contigs().into_iter().find(|(c, _)| c == "c2").unwrap().1.unwrap() as i64;
    let closed = Query::Region(set(&[("c2", 1_000, length)]));
    assert_eq!(partitions(&t, &file, &open, PlanOptions::default()), partitions(&t, &file, &closed, PlanOptions::default()));
    let rows = |q: &Query| reads(&run(scan_query(&t, q, &ScanOptions::default()).unwrap(), &file));
    assert_eq!(rows(&open), rows(&closed));
}

#[test]
fn a_union_claims_only_for_the_part_before_it() {
    let (t, file) = bam();
    // Two partitions' worth of one region: the second begins with a claim.
    let parts = parts_of(&set(&[("c1", 10_000, 10_050), ("c1", 10_100, 10_150), ("c1", 10_200, 12_000), ("c2", 0, 9_000)]), &t.contigs());
    let whole = read_partition(&t, &file, &Partition { parts: parts.clone(), bytes: 0 });
    for cut in 0..=parts.len() {
        let got: Vec<Read> = [&parts[..cut], &parts[cut..]].iter().flat_map(|p| read_partition(&t, &file, &Partition { parts: p.to_vec(), bytes: 0 })).collect();
        assert_eq!(got, whole, "cut at {cut}");
        // Without `start`, which the claim still has to read.
        let opts = ScanOptions { columns: Some(vec!["name".into()]), ..ScanOptions::default() };
        let rest = Partition { parts: parts[cut..].to_vec(), bytes: 0 };
        let named: Vec<String> = run(scan_partition(&t, &rest, &opts).unwrap(), &file)
            .iter()
            .inspect(|b| assert_eq!(b.num_columns(), 1))
            .flat_map(|b| strings(b.column(0)))
            .collect();
        assert_eq!(named, read_partition(&t, &file, &rest).into_iter().map(|r| r.0).collect::<Vec<_>>());
    }
}
