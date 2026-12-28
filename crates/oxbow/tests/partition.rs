//! `Table::partitions` against whole-contig scans: the parts of every split
//! hold each record exactly once, whatever the number of partitions asked
//! for, and a split never has more partitions than asked for (plus the
//! unplaced records of an alignment file). A table whose index lives in
//! the file (bbi) is split through `Table::plan_partitions`, which asks for
//! the index bytes it needs.

use arrow_array::cast::AsArray;
use arrow_array::types::Int64Type;
use arrow_array::{Array, RecordBatch};
use std::sync::Arc;

use oxbow::bam::{BamOptions, BamTable};
use oxbow::bbi::{BbiFile, BbiOptions};
use oxbow::locus::LocusSet;
use oxbow::bcf::BcfTable;
use oxbow::gxf::Flavor;
use oxbow::options::{Coords, Region, Table};
use oxbow::locus::{Cmp, LocusPredicate};
use oxbow::partition::{Part, Partition, PartitionPlan, claim};
use oxbow::plan::scan_partition;
use oxbow::source::SparseBuffer;
use oxbow::scan::{Scan, ScanOptions, drive};
use oxbow::bed::BedTable;
use oxbow::gxf::GxfTable;
use oxbow::vcf::{VcfOptions, VcfTable};

fn fixture(name: &str) -> Vec<u8> {
    std::fs::read(format!("{}/../../fixtures/{name}", env!("CARGO_MANIFEST_DIR"))).unwrap()
}

fn run(mut scan: Box<dyn Scan>, file: &[u8]) -> Vec<RecordBatch> {
    drive(scan.as_mut(), |(s, e)| {
        let (s, e) = (s.min(file.len() as u64) as usize, e.min(file.len() as u64) as usize);
        Ok(file[s..e].to_vec())
    })
    .unwrap()
}

/// Each row's `(chrom, start, end)`, sorted.
fn rows(batches: &[RecordBatch]) -> Vec<(String, Option<i64>, Option<i64>)> {
    let mut out = Vec::new();
    for b in batches {
        let chrom = arrow_cast_strings(b.column_by_name("chrom").unwrap());
        let start = b.column_by_name("start").unwrap().as_primitive::<Int64Type>();
        let end = b.column_by_name("end").unwrap().as_primitive::<Int64Type>();
        for i in 0..b.num_rows() {
            out.push((chrom[i].clone(), start.is_valid(i).then(|| start.value(i)), end.is_valid(i).then(|| end.value(i))));
        }
    }
    out.sort();
    out
}

fn arrow_cast_strings(a: &arrow_array::ArrayRef) -> Vec<String> {
    match a.data_type() {
        arrow_schema::DataType::Utf8 => a.as_string::<i32>().iter().map(|v| v.unwrap_or("").to_string()).collect(),
        arrow_schema::DataType::Dictionary(_, _) => {
            let d = a.as_dictionary::<arrow_array::types::Int32Type>();
            let values = d.values().as_string::<i32>();
            (0..d.len()).map(|i| if d.is_null(i) { String::new() } else { values.value(d.keys().value(i) as usize).to_string() }).collect()
        }
        other => panic!("chrom has type {other}"),
    }
}

/// Every record, from one scan per whole contig, plus the unplaced ones.
fn reference(table: &dyn Table, file: &[u8], max: i64, unplaced: bool) -> Vec<(String, Option<i64>, Option<i64>)> {
    let opts = ScanOptions::default();
    let mut batches = Vec::new();
    for (chrom, length) in table.contigs() {
        let region = Region::locus(&chrom, 0, length.map_or(max, |l| l as i64));
        if let Ok(scan) = table.scan(&region, &opts) {
            batches.extend(run(scan, file));
        }
    }
    if unplaced {
        batches.extend(run(table.scan(&Region::Unplaced, &opts).unwrap(), file));
    }
    rows(&batches)
}

/// The partitions, fetching from `file` what the plan asks for.
fn plan(table: &dyn Table, file: &[u8], n: usize, within: Option<&LocusSet>) -> (Option<Vec<Partition>>, usize) {
    plan_from(SparseBuffer::new(), table, file, n, within)
}

/// The partitions, starting from the bytes already in `source`, and the
/// number of bytes fetched on top of them.
fn plan_from(mut source: SparseBuffer, table: &dyn Table, file: &[u8], n: usize, within: Option<&LocusSet>) -> (Option<Vec<Partition>>, usize) {
    let mut fetched = 0;
    for _ in 0..16 {
        match table.plan_partitions(n, within, &source).unwrap() {
            PartitionPlan::Done(parts) => return (parts, fetched),
            PartitionPlan::Need(ranges) => {
                for (s, e) in oxbow::source::coalesce(ranges, 0) {
                    let (s, e) = (s.min(file.len() as u64) as usize, e.min(file.len() as u64) as usize);
                    source.insert(s as u64, file[s..e].to_vec());
                    fetched += e - s;
                }
                source.merge_adjacent();
            }
        }
    }
    panic!("the plan did not finish");
}

fn split(table: &dyn Table, file: &[u8], n: usize) -> (Vec<Partition>, Vec<(String, Option<i64>, Option<i64>)>) {
    let parts = plan(table, file, n, None).0.expect("an indexed table splits");
    let mut batches = Vec::new();
    for p in &parts {
        for part in &p.parts {
            batches.extend(run(table.scan_part(part, &ScanOptions::default()).unwrap(), file));
        }
    }
    (parts, rows(&batches))
}

fn check(name: &str, table: &dyn Table, file: &[u8], unplaced: bool) {
    let max = 1 << 29;
    let all = reference(table, file, max, unplaced);
    assert!(!all.is_empty(), "{name}: the fixture has records");
    for n in [1, 2, 3, 8, 64] {
        let (parts, got) = split(table, file, n);
        let windows = parts.iter().filter(|p| !p.parts.contains(&Part::Unplaced)).count();
        assert!(windows >= 1 && windows <= n.max(1), "{name}: {windows} window partitions for n = {n}");
        assert_eq!(got.len(), all.len(), "{name}, n = {n}: row count");
        assert_eq!(got, all, "{name}, n = {n}: the same records");
    }
}

#[test]
fn partitions_hold_every_record_once() {
    let bam = fixture("sample.bam");
    let t = BamTable::open(&bam, Some(&fixture("sample.bam.bai")), BamOptions::default()).unwrap();
    check("bam", &t, &bam, true);

    let vcf = fixture("sample.vcf.gz");
    check("vcf", &VcfTable::open(&vcf, Some(&fixture("sample.vcf.gz.tbi")), VcfOptions::default()).unwrap(), &vcf, false);

    let bcf = fixture("sample.bcf");
    check("bcf", &BcfTable::open(&bcf, Some(&fixture("sample.bcf.csi")), VcfOptions::default()).unwrap(), &bcf, false);

    let bed = fixture("sample.bed.gz");
    check("bed", &BedTable::open(Some(&fixture("sample.bed.gz.tbi")), Default::default()).unwrap(), &bed, false);

    let gff = fixture("sample.sorted.gff.gz");
    let gxf = GxfTable::open(Some(&fixture("sample.sorted.gff.gz.tbi")), Flavor::Gff3, Default::default()).unwrap();
    check("gff3", &gxf, &gff, false);

    for name in ["sample.bw", "sample.bb"] {
        let file = fixture(name);
        check(name, &bbi(&file), &file, false);
    }
}

fn bbi(file: &[u8]) -> oxbow::bbi::BbiTable {
    Arc::new(BbiFile::open(file).unwrap()).table(BbiOptions::default()).unwrap()
}

/// Files of many BGZF blocks, where windows start at different offsets
/// and a contig can be cut (`fixtures/partition/make.py`).
#[test]
fn multi_block_files_are_cut_inside_contigs() {
    let bam = fixture("partition/multi.bam");
    let t = BamTable::open(&bam, Some(&fixture("partition/multi.bam.bai")), BamOptions::default()).unwrap();
    check("multi bam", &t, &bam, true);
    assert_cut("multi bam", &t, &bam, 8);

    let vcf = fixture("partition/multi.vcf.gz");
    let t = VcfTable::open(&vcf, Some(&fixture("partition/multi.vcf.gz.tbi")), VcfOptions::default()).unwrap();
    check("multi vcf", &t, &vcf, false);
    assert_cut("multi vcf", &t, &vcf, 8);

    let bcf = fixture("partition/multi.bcf");
    let t = BcfTable::open(&bcf, Some(&fixture("partition/multi.bcf.csi")), VcfOptions::default()).unwrap();
    // No balance check: htslib writes a CSI with each bin of less than
    // 64 KiB of compressed records folded into its parent, so a contig as
    // small as these has one offset and cannot be cut.
    check("multi bcf", &t, &bcf, false);

    for name in ["partition/multi.bw", "partition/multi.bb"] {
        let file = fixture(name);
        let t = bbi(&file);
        check(name, &t, &file, false);
        assert_cut(name, &t, &file, 8);
        // Each zoom level has an R-tree of its own.
        for level in 0..t.file().zoom_levels.len() {
            check(&format!("{name} zoom {level}"), &t.file().zoom(level, None).unwrap(), &file, false);
        }
    }
}

/// A bbi split reads the R-tree from the root down, and stops at the first
/// level with four entries per partition. The fixtures' indexes are small
/// enough that a plan from nothing fetches each whole, so the plans here
/// start from the R-tree's header and root alone, as for a large file.
#[test]
fn a_bbi_split_reads_the_top_of_the_index() {
    for name in ["partition/multi.bw", "partition/multi.bb"] {
        let file = fixture(name);
        let t = bbi(&file);
        let root = t.file().full_index_offset as usize;
        let start = || {
            let mut source = SparseBuffer::new();
            source.insert(root as u64, file[root..root + 48 + 4 + 4 * 24].to_vec());
            source
        };
        let index_bytes = t.file().zoom_levels[0].data_offset as usize - root;
        let (one, none) = plan_from(start(), &t, &file, 1, None);
        let (_, few) = plan_from(start(), &t, &file, 2, None);
        let (many, more) = plan_from(start(), &t, &file, 16, None);
        assert_eq!((one.unwrap().len(), none), (1, 0), "{name}: one partition from the root alone");
        assert!(0 < few && few < more, "{name}: {few} bytes for 2 partitions, {more} for 16");
        assert!(more < index_bytes / 2, "{name}: {more} bytes fetched of an index of {index_bytes}");
        assert!(many.unwrap().len() > 8, "{name}");
    }
}

/// Some window starts inside its contig, and the partitions of window parts
/// hold similar bytes: none more than twice the mean.
fn assert_cut(name: &str, table: &dyn Table, file: &[u8], n: usize) {
    let parts = plan(table, file, n, None).0.unwrap();
    let windows: Vec<&Partition> = parts.iter().filter(|p| !p.parts.contains(&Part::Unplaced)).collect();
    assert!(windows.len() > 1, "{name}: {} partitions", windows.len());
    assert!(windows.iter().flat_map(|p| &p.parts).any(|p| matches!(p, Part::Locus { start, .. } if *start > 0)), "{name}: no contig was cut");
    let mean = windows.iter().map(|p| p.bytes).sum::<u64>() / windows.len() as u64;
    assert!(windows.iter().all(|p| p.bytes <= 2 * mean), "{name}: {:?}", windows.iter().map(|p| p.bytes).collect::<Vec<_>>());
}

#[test]
fn more_partitions_when_asked_for_more() {
    let bam = fixture("partition/multi.bam");
    let t = BamTable::open(&bam, Some(&fixture("partition/multi.bam.bai")), BamOptions::default()).unwrap();
    let one = t.partitions(1, None).unwrap().unwrap();
    let many = t.partitions(8, None).unwrap().unwrap();
    assert!(many.len() > one.len(), "{} vs {}", many.len(), one.len());
    let bytes = |ps: &[Partition]| ps.iter().map(|p| p.bytes).sum::<u64>();
    assert_eq!(bytes(&one), bytes(&many), "a split moves bytes between partitions, never adds them");
}

#[test]
fn a_table_without_an_index_does_not_split() {
    let bam = fixture("sample.bam");
    let t = BamTable::open(&bam, None, BamOptions::default()).unwrap();
    assert_eq!(t.partitions(4, None).unwrap(), None);
}

#[test]
fn window_offsets_never_decrease() {
    let index = oxbow::index::from_bytes(&fixture("sample.bam.bai")).unwrap();
    let mut seen = 0;
    for id in 0..index.reference_sequence_count() {
        if let Some(w) = index.window_offsets(id, None) {
            seen += 1;
            assert!(w.starts.windows(2).all(|p| p[0] <= p[1]));
            assert!(*w.starts.last().unwrap() <= w.end);
        }
    }
    assert!(seen > 0);
}

#[test]
fn claim_keeps_the_records_that_start_in_the_window() {
    let bam = fixture("sample.bam");
    let t = BamTable::open(&bam, Some(&fixture("sample.bam.bai")), BamOptions::default()).unwrap();
    // pysam: reads at [10541,10591) and [10545,10620) on chr1.
    let region = Region::locus("chr1", 10_000, 11_000);
    let both = rows(&run(t.scan(&region, &ScanOptions::default()).unwrap(), &bam));
    assert_eq!(both.len(), 2);
    let window = Region::locus("chr1", 10_543, 11_000);
    let overlapping = rows(&run(t.scan(&window, &ScanOptions::default()).unwrap(), &bam));
    assert_eq!(overlapping.len(), 2, "both reads overlap the window");
    let claimed = rows(&run(claim(t.scan(&window, &ScanOptions::default()).unwrap(), 10_543).unwrap(), &bam));
    assert_eq!(claimed, vec![("chr1".into(), Some(10_545), Some(10_620))]);
}

#[test]
fn claim_compares_a_one_based_start_one_greater() {
    let bam = fixture("sample.bam");
    let opts = BamOptions { coords: Coords::OneBased, ..BamOptions::default() };
    let t = BamTable::open(&bam, Some(&fixture("sample.bam.bai")), opts).unwrap();
    let part = Part::Locus { chrom: "chr1".into(), start: 10_543, end: 11_000, min_start: 10_543 };
    let got = rows(&run(t.scan_part(&part, &ScanOptions::default()).unwrap(), &bam));
    assert_eq!(got, vec![("chr1".into(), Some(10_546), Some(10_620))]);
}

#[test]
fn one_based_rows_are_counted_without_columns() {
    let bam = fixture("partition/multi.bam");
    let opts = BamOptions { coords: Coords::OneBased, ..BamOptions::default() };
    let t = BamTable::open(&bam, Some(&fixture("partition/multi.bam.bai")), opts).unwrap();
    let locus = |start, end, min_start| Part::Locus { chrom: "c1".into(), start, end, min_start };
    let (first, second) = (locus(10_000, 10_050, i64::MIN), locus(10_100, 10_150, 10_050));
    for parts in [vec![first.clone()], vec![first, second]] {
        let partition = Partition { parts, bytes: 0 };
        let count = |columns| -> usize {
            let opts = ScanOptions { columns, ..ScanOptions::default() };
            run(scan_partition(&t, &partition, &opts).unwrap(), &bam).iter().map(|b| b.num_rows()).sum()
        };
        assert!(count(None) > 0);
        assert_eq!(count(Some(vec![])), count(None));
    }
}

/// Whether a row overlaps `[s, e)`, with an empty row counted when its
/// position lies inside, as the region scans count it.
fn overlaps(start: i64, end: i64, s: i64, e: i64) -> bool {
    (start < e && end > s) || (start == end && start >= s && start < e)
}

#[test]
fn partitions_within_loci_hold_each_overlapping_record_once() {
    let bam = fixture("partition/multi.bam");
    let t = BamTable::open(&bam, Some(&fixture("partition/multi.bam.bai")), BamOptions::default()).unwrap();
    check_within("multi bam", &t, &bam);
    for name in ["partition/multi.bw", "partition/multi.bb"] {
        let file = fixture(name);
        check_within(name, &bbi(&file), &file);
    }
}

fn check_within(name: &str, t: &dyn Table, file: &[u8]) {
    // Two loci on c1 that many long records span both of, and one on c2.
    let c = |n: &str| LocusPredicate::Chrom(vec![n.into()]);
    let predicate = LocusPredicate::Or(vec![
        LocusPredicate::And(vec![c("c1"), LocusPredicate::End(Cmp::Gt, 50_000), LocusPredicate::Start(Cmp::Lt, 60_000)]),
        LocusPredicate::And(vec![c("c1"), LocusPredicate::End(Cmp::Gt, 65_000), LocusPredicate::Start(Cmp::Lt, 150_000)]),
        LocusPredicate::And(vec![c("c2"), LocusPredicate::Start(Cmp::Ge, 100_000)]),
    ]);
    let loci = predicate.loci(Some(&t.contigs()[..]), false).unwrap();
    let all = reference(t, file, 1 << 29, false);
    let want: Vec<_> = all
        .into_iter()
        .filter(|(chrom, s, e)| {
            let (s, e) = (s.unwrap(), e.unwrap());
            loci.intervals(chrom).iter().any(|&(ls, le)| overlaps(s, e, ls, le))
        })
        .collect();
    assert!(want.len() > 100, "{name}: {} rows", want.len());
    for n in [1, 2, 5, 16] {
        let parts = plan(t, file, n, Some(&loci)).0.unwrap();
        assert!(parts.len() <= n, "{name}, n = {n}: {} partitions", parts.len());
        assert!(parts.iter().all(|p| !p.parts.contains(&Part::Unplaced)));
        let mut batches = Vec::new();
        for p in &parts {
            for part in &p.parts {
                batches.extend(run(t.scan_part(part, &ScanOptions::default()).unwrap(), file));
            }
        }
        let got = rows(&batches);
        assert_eq!(got.len(), want.len(), "{name}, n = {n}: row count");
        assert_eq!(got, want, "{name}, n = {n}");
    }
}

#[test]
fn partitions_within_no_loci_are_empty() {
    let bam = fixture("partition/multi.bam");
    let t = BamTable::open(&bam, Some(&fixture("partition/multi.bam.bai")), BamOptions::default()).unwrap();
    let loci = LocusPredicate::Never.loci(Some(&t.contigs()[..]), false).unwrap();
    assert_eq!(t.partitions(4, Some(&loci)).unwrap().unwrap(), vec![]);
}

/// Each record's name and sequence, in order.
fn fasta_records(batches: &[RecordBatch]) -> Vec<(String, String)> {
    let mut out = Vec::new();
    for b in batches {
        let text = |name: &str| -> Vec<String> {
            let a = b.column_by_name(name).unwrap();
            match a.data_type() {
                arrow_schema::DataType::LargeUtf8 => a.as_string::<i64>().iter().map(|v| v.unwrap().to_string()).collect(),
                _ => a.as_string::<i32>().iter().map(|v| v.unwrap().to_string()).collect(),
            }
        };
        out.extend(text("name").into_iter().zip(text("sequence")));
    }
    out
}

/// A FASTA with a `.fai` splits into runs of whole records, cut where the
/// index says a record ends: the runs, read in order, give every record
/// once and in file order, plain or bgzipped with its `.gzi`.
#[test]
fn fasta_records_split_by_the_fai() {
    use oxbow::fasta::{FastaOptions, FastaTable};
    let plain = fixture("partition/multi.fa");
    let whole = FastaTable::open_with(None, FastaOptions::default()).unwrap();
    let all = fasta_records(&run(whole.scan(&Region::All, &ScanOptions::default()).unwrap(), &plain));
    assert_eq!(all.len(), 300);
    let bgzipped = fixture("partition/multi.fa.gz");
    let tables = [
        ("plain", FastaTable::open_with(Some(&fixture("partition/multi.fa.fai")), FastaOptions::default()).unwrap(), &plain),
        ("bgzip", FastaTable::open_with_gzi(Some(&fixture("partition/multi.fa.gz.fai")), Some(&fixture("partition/multi.fa.gz.gzi")), FastaOptions::default()).unwrap(), &bgzipped),
    ];
    for (name, table, file) in &tables {
        for n in [1, 2, 3, 8, 64, 1000] {
            let parts = table.partitions(n, None).unwrap().expect("a FASTA with a .fai splits");
            assert!(!parts.is_empty() && parts.len() <= n, "{name}, n = {n}: {} partitions", parts.len());
            if n > 1 {
                assert!(parts.len() > 1, "{name}, n = {n}: one partition");
            }
            let mut got = Vec::new();
            for p in &parts {
                for part in &p.parts {
                    assert!(matches!(part, Part::Records { .. }));
                    got.extend(fasta_records(&run(table.scan_part(part, &ScanOptions::default()).unwrap(), file)));
                }
            }
            assert_eq!(got.len(), all.len(), "{name}, n = {n}: record count");
            assert_eq!(&got, &all, "{name}, n = {n}");
        }
        let parts = table.partitions(8, None).unwrap().unwrap();
        let mean = parts.iter().map(|p| p.bytes).sum::<u64>() / parts.len() as u64;
        assert!(parts.iter().all(|p| p.bytes <= 2 * mean), "{name}: {:?}", parts.iter().map(|p| p.bytes).collect::<Vec<_>>());
    }
    // Without a .fai there is nothing to cut at.
    assert_eq!(whole.partitions(4, None).unwrap(), None);
}

/// A bgzipped BED of one contig of unknown length, with a record on the
/// last position a tabix index addresses (0-based 2^29 - 1), and its
/// index.
fn bed_at_the_limit() -> (Vec<u8>, Vec<u8>) {
    use noodles::bgzf;
    use noodles::core::Position;
    use noodles::csi::binning_index::index::header::Builder;
    use noodles::csi::binning_index::index::reference_sequence::bin::Chunk;
    use std::io::Write;

    let last = (1i64 << 29) - 1;
    let records = [(100, 200), (last - 10, last - 5), (last, last + 1)];
    let mut writer = bgzf::io::Writer::new(Vec::new());
    let mut indexer = noodles::tabix::index::Indexer::default();
    indexer.set_header(Builder::bed().build());
    for (s, e) in records {
        let start = writer.virtual_position();
        writeln!(writer, "chr1\t{s}\t{e}\tA1\t.\t.\t{s}\t{e}\t226,56,56").unwrap();
        writer.flush().unwrap();
        let end = writer.virtual_position();
        let (s1, e1) = (Position::try_from((s + 1) as usize).unwrap(), Position::try_from(e as usize).unwrap());
        indexer.add_record("chr1", s1, e1, Chunk::new(start, end)).unwrap();
    }
    let file = writer.finish().unwrap();
    let index = indexer.build();
    let mut tbi = noodles::tabix::io::Writer::new(Vec::new());
    tbi.write_index(&index).unwrap();
    (file, tbi.into_inner().finish().unwrap())
}

/// A contig of unknown length is split up to the index's `max_position`,
/// 2^29, so a record on its last position, 2^29 - 1, is in a part (O7 of
/// the I/O plan: the end was 2^29 - 1, which lost that record).
#[test]
fn a_split_reaches_the_last_position_of_the_index() {
    let (file, tbi) = bed_at_the_limit();
    let t = BedTable::open(Some(&tbi), Default::default()).unwrap();
    assert_eq!(t.contigs(), vec![("chr1".to_string(), None)]);
    let all = reference(&t, &file, 1 << 29, false);
    assert_eq!(all.len(), 3);
    assert!(all.contains(&("chr1".to_string(), Some((1 << 29) - 1), Some(1 << 29))));
    for n in [1, 2, 4] {
        let (parts, got) = split(&t, &file, n);
        assert_eq!(got, all, "n = {n}");
        let last_end = parts.iter().flat_map(|p| &p.parts).filter_map(|p| match p {
            Part::Locus { end, .. } => Some(*end),
            _ => None,
        }).max();
        assert_eq!(last_end, Some(1 << 29), "n = {n}");
    }
    // Within loci that run past the limit, the parts end at the limit too.
    let within = LocusSet::from_intervals([("chr1".to_string(), 0, i64::MAX)]);
    let (parts, _) = plan(&t, &file, 2, Some(&within));
    let ends: Vec<i64> = parts.unwrap().iter().flat_map(|p| &p.parts).filter_map(|p| match p {
        Part::Locus { end, .. } => Some(*end),
        _ => None,
    }).collect();
    assert_eq!(ends.into_iter().max(), Some(1 << 29));
}
