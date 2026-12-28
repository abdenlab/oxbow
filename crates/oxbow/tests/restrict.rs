//! Restricted tables (`oxbow::restrict`): a table limited to a declared
//! union of intervals reads exactly the records that a filter of the whole
//! file keeps, each once and in file order, with or without an index; and
//! planning reads the declaration, however it is split.

use std::sync::Arc;

use arrow_array::RecordBatch;
use arrow_array::cast::AsArray;
use arrow_array::types::Int64Type;

use oxbow::bam::{BamOptions, BamTable};
use oxbow::locus::LocusSet;
use oxbow::options::{Region, Table};
use oxbow::partition::{Part, Partition};
use oxbow::plan::{Plan, PlanOptions, Query, plan, scan_partition};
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
        let chrom = b.column_by_name("chrom").unwrap().as_dictionary::<arrow_array::types::Int32Type>();
        let values = chrom.values().as_string::<i32>();
        let start = b.column_by_name("start").unwrap().as_primitive::<Int64Type>();
        let end = b.column_by_name("end").unwrap().as_primitive::<Int64Type>();
        for i in 0..b.num_rows() {
            let c = values.value(chrom.keys().value(i) as usize).to_string();
            out.push((name.value(i).to_string(), c, start.value(i), end.value(i)));
        }
    }
    out
}

fn bam(indexed: bool) -> (Arc<dyn Table>, Vec<u8>) {
    let file = fixture("partition/multi.bam");
    let index = indexed.then(|| fixture("partition/multi.bam.bai"));
    let t = BamTable::open(&file, index.as_deref(), BamOptions::default()).unwrap();
    (Arc::new(t), file)
}

fn set(intervals: &[(&str, i64, i64)]) -> LocusSet {
    LocusSet::from_intervals(intervals.iter().map(|&(c, s, e)| (c.to_string(), s, e)))
}

/// The placed reads of the whole file that overlap any interval, in file
/// order.
fn expected(file_table: &dyn Table, file: &[u8], intervals: &[(&str, i64, i64)]) -> Vec<Read> {
    let all = reads(&run(file_table.scan(&Region::All, &ScanOptions::default()).unwrap(), file));
    all.into_iter().filter(|(_, c, s, e)| intervals.iter().any(|&(ic, is, ie)| ic == c && *s < ie && *e > is)).collect()
}

fn partitions(table: &dyn Table, file: &[u8], opts: PlanOptions) -> Vec<Partition> {
    let mut source = SparseBuffer::new();
    for _ in 0..16 {
        // The query is not used: a restricted table plans its declaration.
        match plan(table, &Query::All, &opts, &source).unwrap() {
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

const UNION: &[(&str, i64, i64)] = &[("c2", 1_000, 5_000), ("c1", 10_000, 10_050), ("c1", 10_100, 10_150), ("c1", 50_000, 80_000), ("c3", 0, 20_000)];

#[test]
fn a_region_reads_the_overlapping_records_with_or_without_an_index() {
    let (whole, file) = bam(true);
    let want = expected(whole.as_ref(), &file, UNION);
    assert!(want.len() > 100);
    for indexed in [true, false] {
        let (inner, _) = bam(indexed);
        let t = Restricted::new(inner, Declared(set(UNION)));
        assert_eq!(t.indexed(), indexed);
        let got = reads(&run(t.scan(&Region::All, &ScanOptions::default()).unwrap(), &file));
        assert_eq!(got, want, "indexed: {indexed}");
        // Planned in any number of partitions, the records are the same.
        for n in [1, 3, 16] {
            let parts = partitions(&t, &file, PlanOptions { n, exact: false, ..PlanOptions::default() });
            assert!(parts.len() <= n);
            if !indexed {
                assert_eq!(parts, vec![Partition { parts: vec![Part::All], bytes: 0 }]);
            }
            let got: Vec<Read> = parts.iter().flat_map(|p| reads(&run(scan_partition(&t, p, &ScanOptions::default()).unwrap(), &file))).collect();
            assert_eq!(got, want, "indexed: {indexed}, n = {n}");
        }
    }
}

#[test]
fn a_union_of_overlapping_intervals_reads_each_record_once_in_file_order() {
    let (whole, file) = bam(true);
    // Given out of order, with two that overlap and one repeated.
    let intervals: &[(&str, i64, i64)] = &[("c2", 400, 700), ("c1", 10_050, 10_200), ("c2", 0, 300), ("c1", 10_000, 10_100), ("c2", 0, 300)];
    let want = expected(whole.as_ref(), &file, intervals);
    // The two overlapping intervals share reads, which come once.
    let first = expected(whole.as_ref(), &file, &intervals[1..2]);
    assert!(first.iter().any(|r| expected(whole.as_ref(), &file, &intervals[3..4]).contains(r)));
    let mut unique = want.clone();
    unique.dedup();
    assert_eq!(unique, want);
    for indexed in [true, false] {
        let (inner, _) = bam(indexed);
        let t = Restricted::new(inner, Declared(set(intervals)));
        let got = reads(&run(t.scan(&Region::All, &ScanOptions::default()).unwrap(), &file));
        assert_eq!(got, want, "indexed: {indexed}");
        let parts = partitions(&t, &file, PlanOptions { n: 2, ..PlanOptions::default() });
        let got: Vec<Read> = parts.iter().flat_map(|p| reads(&run(scan_partition(&t, p, &ScanOptions::default()).unwrap(), &file))).collect();
        assert_eq!(got, want, "planned, indexed: {indexed}");
    }
}

#[test]
fn the_row_check_builds_the_columns_it_needs_and_drops_them() {
    let (inner, file) = bam(false);
    let t = Restricted::new(inner, Declared(set(UNION)));
    let opts = ScanOptions { columns: Some(vec!["name".into()]), ..ScanOptions::default() };
    let batches = run(t.scan(&Region::All, &opts).unwrap(), &file);
    assert_eq!(batches[0].schema().fields().len(), 1);
    let rows: usize = batches.iter().map(RecordBatch::num_rows).sum();
    let (whole, _) = bam(true);
    assert_eq!(rows, expected(whole.as_ref(), &file, UNION).len());
}

#[test]
fn an_unknown_contig_and_the_unplaced_records_are_errors() {
    let (inner, file) = bam(true);
    let t = Restricted::new(inner, Declared(set(&[("chrZ", 0, 100)])));
    assert!(plan(&t, &Query::All, &PlanOptions::default(), &SparseBuffer::new()).unwrap_err().to_string().contains("unknown contig"));
    assert!(t.scan(&Region::All, &ScanOptions::default()).err().unwrap().to_string().contains("unknown contig"));
    assert!(t.scan(&Region::Unplaced, &ScanOptions::default()).is_err());
    let empty = Restricted::new(bam(true).0, Declared(LocusSet::default()));
    assert_eq!(partitions(&empty, &file, PlanOptions::default()), Vec::new());
    assert!(run(empty.scan(&Region::All, &ScanOptions::default()).unwrap(), &file).iter().all(|b| b.num_rows() == 0));
}

#[test]
fn a_declaration_reads_from_json() {
    let one: Declared = serde_json::from_str(r#"{"union": [["c1", 0, 10], ["c1", 5, 20]]}"#).unwrap();
    assert_eq!(one, Declared(set(&[("c1", 0, 20)])));
    let empty: Declared = serde_json::from_str(r#"{"union": []}"#).unwrap();
    assert_eq!(empty, Declared(LocusSet::default()));
    // A list of independent regions is no longer a declaration.
    assert!(serde_json::from_str::<Declared>(r#"{"regions": [[["c1", 0, 10]], []]}"#).is_err());
    assert!(serde_json::from_str::<Declared>(r#"{"other": []}"#).is_err());
}

/// The contig of each row, from a plain or dictionary-encoded column.
fn chroms(batches: &[RecordBatch]) -> Vec<String> {
    let mut out = Vec::new();
    for b in batches {
        let c = b.column_by_name("chrom").unwrap();
        match c.as_dictionary_opt::<arrow_array::types::Int32Type>() {
            Some(d) => {
                let values = d.values().as_string::<i32>();
                out.extend(d.keys().iter().map(|k| values.value(k.unwrap() as usize).to_string()));
            }
            None => out.extend(c.as_string::<i32>().iter().map(|v| v.unwrap().to_string())),
        }
    }
    out
}

/// The rows a restricted table reads, through its plan and through a
/// whole scan, which must agree.
fn read_declared(t: &dyn Table, file: &[u8]) -> Vec<String> {
    let mut planned = Vec::new();
    for p in partitions(t, file, PlanOptions::default()) {
        planned.extend(chroms(&run(scan_partition(t, &p, &ScanOptions::default()).unwrap(), file)));
    }
    let whole = chroms(&run(t.scan(&Region::All, &ScanOptions::default()).unwrap(), file));
    assert_eq!(planned, whole);
    whole
}

/// Without an index, a text format's contig list is not complete,
/// so a declaration on a contig it leaves out scans the file and keeps the
/// records on it. With an index, the list is complete, and such a contig is
/// an error.
#[test]
fn an_unlisted_contig_without_an_index_is_scanned() {
    use oxbow::bed::{BedOptions, BedTable};
    use oxbow::vcf::{VcfOptions, VcfTable};

    let bed = fixture("sample.bed.gz");
    let plain: Arc<dyn Table> = Arc::new(BedTable::open(None, BedOptions::default()).unwrap());
    assert!(plain.contigs().is_empty());
    let t = Restricted::new(plain.clone(), Declared(set(&[("chr1", 0, i64::MAX)])));
    assert!(!t.indexed());
    assert_eq!(read_declared(&t, &bed), vec!["chr1"; 3]);
    let none = Restricted::new(plain, Declared(set(&[("chrNone", 0, 100)])));
    assert_eq!(read_declared(&none, &bed), Vec::<String>::new());
    let indexed: Arc<dyn Table> = Arc::new(BedTable::open(Some(&fixture("sample.bed.gz.tbi")), BedOptions::default()).unwrap());
    let t = Restricted::new(indexed, Declared(set(&[("chrNone", 0, 100)])));
    assert!(t.scan(&Region::All, &ScanOptions::default()).err().unwrap().to_string().contains("unknown contig"));

    // The VCF header lists `chr1` and not `1`, where the records lie.
    let vcf = fixture("sample.vcf.gz");
    let plain: Arc<dyn Table> = Arc::new(VcfTable::open(&vcf, None, VcfOptions::default()).unwrap());
    assert!(!plain.contigs().iter().any(|(n, _)| n == "1"));
    let t = Restricted::new(plain, Declared(set(&[("1", 0, i64::MAX), ("2", 0, i64::MAX)])));
    assert!(!t.indexed());
    assert_eq!(read_declared(&t, &vcf), [vec!["1"; 5], vec!["2"; 3]].concat());
    let indexed: Arc<dyn Table> = Arc::new(VcfTable::open(&vcf, Some(&fixture("sample.vcf.gz.tbi")), VcfOptions::default()).unwrap());
    let t = Restricted::new(indexed, Declared(set(&[("chrNone", 0, 100)])));
    assert!(plan(&t, &Query::All, &PlanOptions::default(), &SparseBuffer::new()).unwrap_err().to_string().contains("unknown contig"));
}

#[test]
fn a_declaration_checks_its_contigs_only_against_a_complete_list() {
    let d = Declared(set(&[("chrZ", 0, 10)]));
    let contigs = vec![("chr1".to_string(), Some(100))];
    assert!(d.check_contigs(&contigs, true).unwrap_err().to_string().contains("unknown contig \"chrZ\""));
    assert!(d.check_contigs(&contigs, false).is_ok());
    assert!(Declared(set(&[("chr1", 0, 10)])).check_contigs(&contigs, true).is_ok());
}

/// All batches of a scan as one.
fn concat(batches: &[RecordBatch]) -> RecordBatch {
    arrow_select::concat::concat_batches(&batches[0].schema(), batches).unwrap()
}

/// On an indexed VCF, whose contigs have no known
/// length, an open-ended interval reads through the index, alone and in a
/// union with a bounded interval, and the union reads the records of its
/// intervals once each, in file order.
#[test]
fn an_open_end_on_a_contig_of_unknown_length_reads_by_index() {
    use oxbow::options::OPEN_END;
    use oxbow::vcf::{VcfOptions, VcfTable};

    let vcf = fixture("sample.vcf.gz");
    let table = || -> Arc<dyn Table> { Arc::new(VcfTable::open(&vcf, Some(&fixture("sample.vcf.gz.tbi")), VcfOptions::default()).unwrap()) };
    let open = Restricted::new(table(), Declared(set(&[("1", 0, OPEN_END)])));
    assert!(open.indexed(), "an open-ended region falls back to the whole file");
    let alone = |intervals: &[(&str, i64, i64)]| {
        let t = Restricted::new(table(), Declared(set(intervals)));
        run(t.scan(&Region::All, &ScanOptions::default()).unwrap(), &vcf)
    };
    for second in [("1", 0, OPEN_END), ("2", 0, OPEN_END), ("1", 80_000, OPEN_END), ("1", 0, 10_000_000_000)] {
        let first = ("1", 65_000, 70_000);
        let want = concat(&alone(&[first, second]));
        assert!(want.num_rows() > 2, "{second:?}");
        // The flipped order declares the same union.
        assert_eq!(concat(&alone(&[second, first])), want, "{second:?}");
        let t = Restricted::new(table(), Declared(set(&[first, second])));
        assert!(t.indexed());
        let got = concat(&run(t.scan(&Region::All, &ScanOptions::default()).unwrap(), &vcf));
        assert_eq!(got, want, "{second:?}");
        let planned: Vec<RecordBatch> = partitions(&t, &vcf, PlanOptions { n: 2, ..PlanOptions::default() })
            .iter()
            .flat_map(|p| run(scan_partition(&t, p, &ScanOptions::default()).unwrap(), &vcf))
            .collect();
        assert_eq!(concat(&planned), want, "planned, {second:?}");
    }
}
