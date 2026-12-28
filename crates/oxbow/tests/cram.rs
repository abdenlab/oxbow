//! CRAM against the BAM it was written from (fixtures/cram, made by
//! scripts/make-cram-fixtures.py with htslib).

use std::collections::HashMap;

use arrow_array::RecordBatch;
use oxbow::bam::{BamOptions, BamTable};
use oxbow::cram::{CramTable, Reference};
use oxbow::locus::LocusSet;
use oxbow::options::{Region, Select, Table};
use oxbow::plan::{Query, scan_query};
use oxbow::scan::{ScanOptions, drive};

const BAM: &[u8] = include_bytes!("../../../fixtures/cram/reads.bam");
const BAI: &[u8] = include_bytes!("../../../fixtures/cram/reads.bam.bai");
const REF: &str = include_str!("../../../fixtures/cram/ref.fa");

fn cram(name: &str) -> (Vec<u8>, Vec<u8>) {
    let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/../../fixtures/cram/");
    (std::fs::read(format!("{dir}{name}")).unwrap(), std::fs::read(format!("{dir}{name}.crai")).unwrap())
}

fn fasta() -> HashMap<String, Vec<u8>> {
    let mut out = HashMap::new();
    let mut name = String::new();
    for line in REF.lines() {
        if let Some(n) = line.strip_prefix('>') {
            name = n.to_string();
            out.insert(name.clone(), Vec::new());
        } else {
            out.get_mut(&name).unwrap().extend_from_slice(line.as_bytes());
        }
    }
    out
}

fn opts() -> BamOptions {
    BamOptions { tags_other: Select::All, ..Default::default() }
}

fn read(t: &dyn Table, file: &[u8], region: &Region) -> RecordBatch {
    let mut scan = t.scan(region, &ScanOptions::default()).unwrap();
    concat(t, drive(scan.as_mut(), |(s, e)| Ok(file[s as usize..(e as usize).min(file.len())].to_vec())).unwrap())
}

fn read_cram(t: &CramTable, file: &[u8], region: &Region, with_reference: bool) -> oxbow::Result<RecordBatch> {
    let mut reference = Reference::new();
    if with_reference {
        let bases = fasta();
        for (contig, s, e) in t.reference_windows(region).unwrap().unwrap() {
            reference.insert(&contig, s, bases[&contig][s as usize..e as usize].to_vec());
        }
    }
    let mut scan = t.scan_with_reference(region, &ScanOptions::default(), reference)?;
    Ok(concat(t, drive(scan.as_mut(), |(s, e)| Ok(file[s as usize..(e as usize).min(file.len())].to_vec()))?))
}

fn concat(t: &dyn Table, batches: Vec<RecordBatch>) -> RecordBatch {
    arrow_select::concat::concat_batches(t.schema(), &batches).unwrap()
}

/// The columns CRAM keeps exactly. `cigar` differs where the BAM has `=` or
/// `X` (CRAM gives `M`), and `tags_other` where htslib dropped `MD` or `NM`.
const EXACT: [&str; 12] = ["sequence", "quality_scores", "chrom", "start", "end", "strand", "mapping_quality", "flags", "mate_chrom", "mate_start", "template_length", "name"];

fn assert_same(bam: &RecordBatch, cram: &RecordBatch, columns: &[&str], what: &str) {
    assert_eq!(bam.num_rows(), cram.num_rows(), "{what}: rows");
    for c in columns {
        let (x, y) = (bam.column_by_name(c).unwrap(), cram.column_by_name(c).unwrap());
        if x.as_ref() != y.as_ref() {
            let rows: Vec<String> = (0..x.len().min(y.len())).filter(|&i| x.slice(i, 1).as_ref() != y.slice(i, 1).as_ref()).take(3).map(|i| format!("row {i}: {:?} vs {:?}", x.slice(i, 1), y.slice(i, 1))).collect();
            panic!("{what}: column {c} differs: {rows:?}");
        }
    }
}

#[test]
fn cram_matches_its_bam() {
    let bam = BamTable::open(BAM, Some(BAI), opts()).unwrap();
    let regions = [
        ("whole", Region::All),
        ("c1 region", Region::locus("c1", 10_000, 12_000)),
        ("small contig", Region::locus("s7", 0, 600)),
        ("unplaced", Region::Unplaced),
    ];
    for name in ["reads.cram", "reads-3.1.cram", "reads-embed.cram", "reads-noref.cram", "reads-multislice.cram"] {
        let (file, crai) = cram(name);
        let t = CramTable::open(&file, Some(&crai), opts()).unwrap();
        assert_eq!(t.contigs(), bam.contigs());
        for (what, region) in &regions {
            let b = read(&bam, BAM, region);
            let c = read_cram(&t, &file, region, true).unwrap();
            assert_same(&b, &c, &EXACT, &format!("{name} {what}"));
            assert!(b.num_rows() > 0, "{name} {what}: the fixture has records here");
        }
    }
}

#[test]
fn files_that_store_or_skip_the_reference_need_no_fasta() {
    let bam = BamTable::open(BAM, Some(BAI), opts()).unwrap();
    // A file that stores its reference reads whole without a FASTA.
    let (file, crai) = cram("reads-embed.cram");
    let t = CramTable::open(&file, Some(&crai), opts()).unwrap();
    assert_same(&read(&bam, BAM, &Region::All), &read_cram(&t, &file, &Region::All, false).unwrap(), &EXACT, "embed");
    // A file written without one reads its single-contig slices without a
    // FASTA. noodles-cram 0.103 looks up a reference for every mapped record
    // of a slice that spans several contigs, even when the file needs none,
    // so those slices still ask for it.
    let (file, crai) = cram("reads-noref.cram");
    let t = CramTable::open(&file, Some(&crai), opts()).unwrap();
    let region = Region::locus("c1", 0, 30_000);
    assert_same(&read(&bam, BAM, &region), &read_cram(&t, &file, &region, false).unwrap(), &EXACT, "noref c1");
    let err = read_cram(&t, &file, &Region::locus("s2", 0, 600), false).unwrap_err().to_string();
    assert!(err.contains("\"s2\""), "{err}");
}

#[test]
fn a_missing_reference_is_an_error_naming_the_contig() {
    let (file, crai) = cram("reads.cram");
    let t = CramTable::open(&file, Some(&crai), opts()).unwrap();
    let err = read_cram(&t, &file, &Region::locus("c2", 0, 20_000), false).unwrap_err().to_string();
    assert!(err.contains("\"c2\""), "{err}");
}

#[test]
fn lost_names_are_generated() {
    // noodles generates a name (the record's counter) for a read whose name
    // the file does not store, and oxbow keeps it.
    use arrow_array::Array;
    use arrow_array::cast::AsArray;
    let (file, crai) = cram("reads-lossy.cram");
    let t = CramTable::open(&file, Some(&crai), opts()).unwrap();
    let c = read_cram(&t, &file, &Region::All, true).unwrap();
    let bam = BamTable::open(BAM, Some(BAI), opts()).unwrap();
    let b = read(&bam, BAM, &Region::All);
    let (bn, cn) = (b.column_by_name("name").unwrap().as_string::<i32>(), c.column_by_name("name").unwrap().as_string::<i32>());
    let generated: Vec<&str> = (0..bn.len()).filter(|&i| bn.value(i) != cn.value(i)).map(|i| cn.value(i)).collect();
    assert!(!generated.is_empty() && generated.iter().all(|n| n.parse::<u64>().is_ok()), "{:?}", &generated[..generated.len().min(5)]);
    let others: Vec<&str> = EXACT.iter().copied().filter(|c| *c != "name").collect();
    assert_same(&b, &c, &others, "lossy");
}

#[test]
fn windows_cover_only_what_a_region_decodes() {
    let (file, crai) = cram("reads.cram");
    let t = CramTable::open(&file, Some(&crai), opts()).unwrap();
    let w = t.reference_windows(&Region::locus("c1", 10_000, 12_000)).unwrap().unwrap();
    assert!(w.iter().all(|(c, _, _)| c == "c1"), "{w:?}");
    let total: u64 = w.iter().map(|(_, s, e)| e - s).sum();
    assert!(total < 30_000, "a 2 kb region fetches less than the whole contig: {total}");
    // htslib put the unplaced reads in the slice of the last small contigs,
    // so reading them needs those contigs' bases.
    let w = t.reference_windows(&Region::Unplaced).unwrap().unwrap();
    assert!(w.iter().all(|(c, _, _)| c.starts_with('s')), "{w:?}");
    // A slice spanning several small contigs needs all of them.
    let w = t.reference_windows(&Region::locus("s7", 0, 600)).unwrap().unwrap();
    assert!(w.len() > 1 && w.iter().any(|(c, _, _)| c == "s7"), "{w:?}");
}

#[test]
fn windows_that_miss_bases_are_an_error_not_wrong_bases() {
    // Windows cut short, as from an index that does not match its file:
    // noodles' slice MD5 check or the builder's check for the adapter's
    // zeros must report it.
    let (file, crai) = cram("reads.cram");
    let t = CramTable::open(&file, Some(&crai), opts()).unwrap();
    let region = Region::locus("c1", 10_000, 12_000);
    let bases = fasta();
    let mut reference = Reference::new();
    for (contig, s, e) in t.reference_windows(&region).unwrap().unwrap() {
        let s = s + 100;
        reference.insert(&contig, s, bases[&contig][s as usize..e as usize].to_vec());
    }
    let mut scan = t.scan_with_reference(&region, &ScanOptions::default(), reference).unwrap();
    // htslib writes a reference MD5 in every slice header, so here noodles'
    // MD5 check reports it; the builder's zero check covers slices written
    // without one, which no fixture has.
    let err = drive(scan.as_mut(), |(s, e)| Ok(file[s as usize..(e as usize).min(file.len())].to_vec())).unwrap_err();
    assert!(err.to_string().contains("checksum"), "{err}");
}

#[test]
fn a_region_decodes_only_its_slices_of_a_container() {
    // Four slices per container: a 2 kb region chooses some of a
    // container's slices, and only their windows are fetched, so the others
    // must not be decoded.
    let (file, crai) = cram("reads-multislice.cram");
    let index: Vec<(u64, u64)> = {
        let mut r = noodles::cram::crai::io::Reader::new(&crai[..]);
        r.read_index().unwrap().iter().map(|l| (l.offset(), l.landmark())).collect()
    };
    let t = CramTable::open(&file, Some(&crai), opts()).unwrap();
    let region = Region::locus("c1", 10_000, 12_000);
    let windows = t.reference_windows(&region).unwrap().unwrap();
    let covered: u64 = windows.iter().map(|(_, s, e)| e - s).sum();
    let containers: std::collections::HashSet<u64> = index.iter().map(|(o, _)| *o).collect();
    assert!(containers.len() < index.len(), "containers hold several slices");
    assert!(covered < 30_000);
    let bam = BamTable::open(BAM, Some(BAI), opts()).unwrap();
    assert_same(&read(&bam, BAM, &region), &read_cram(&t, &file, &region, true).unwrap(), &EXACT, "multislice region");
}

#[test]
fn an_unsorted_file_reads_whole_without_an_index() {
    // Reads in shuffled order (SO:unsorted), so contigs alternate from read
    // to read and the file has no index. Read whole with the whole
    // reference, it holds the BAM's reads, matched by name and flags.
    use arrow_array::Array;
    use arrow_array::cast::AsArray;
    let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/../../fixtures/cram/");
    let file = std::fs::read(format!("{dir}reads-unsorted.cram")).unwrap();
    let t = CramTable::open(&file, None, opts()).unwrap();
    assert!(t.reference_windows(&Region::All).unwrap().is_none(), "no index: windows unknown");
    let mut reference = Reference::new();
    for (contig, bases) in fasta() {
        reference.insert(&contig, 0, bases);
    }
    let mut scan = t.scan_with_reference(&Region::All, &ScanOptions::default(), reference).unwrap();
    let c = concat(&t, drive(scan.as_mut(), |(s, e)| Ok(file[s as usize..(e as usize).min(file.len())].to_vec())).unwrap());
    let bam = BamTable::open(BAM, Some(BAI), opts()).unwrap();
    let b = read(&bam, BAM, &Region::All);
    let rows = |t: &RecordBatch| -> Vec<(String, u16, Option<String>, Option<i64>)> {
        let (n, f, s, p) = (t.column_by_name("name").unwrap().as_string::<i32>(), t.column_by_name("flags").unwrap().as_primitive::<arrow_array::types::UInt16Type>(), t.column_by_name("sequence").unwrap().as_string::<i32>(), t.column_by_name("start").unwrap().as_primitive::<arrow_array::types::Int64Type>());
        let mut v: Vec<_> = (0..t.num_rows()).map(|i| (n.value(i).to_string(), f.value(i), (!s.is_null(i)).then(|| s.value(i).to_string()), (!p.is_null(i)).then(|| p.value(i)))).collect();
        v.sort();
        v
    };
    assert_eq!(rows(&b), rows(&c));
}

fn file_windows(t: &CramTable, file: &[u8]) -> Vec<(String, u64, u64)> {
    use arrow_array::cast::AsArray;
    use arrow_array::types::UInt64Type;
    let mut scan = t.scan_file_windows(&ScanOptions::default()).unwrap();
    let batches = drive(scan.as_mut(), |(s, e)| Ok(file[s as usize..(e as usize).min(file.len())].to_vec())).unwrap();
    let mut out = Vec::new();
    for b in batches {
        let (c, s, e) = (b.column(0).as_string::<i32>(), b.column(1).as_primitive::<UInt64Type>(), b.column(2).as_primitive::<UInt64Type>());
        out.extend((0..b.num_rows()).map(|i| (c.value(i).to_string(), s.value(i), e.value(i))));
    }
    out
}

#[test]
fn slice_headers_give_the_windows_the_index_gives() {
    // For every indexed fixture, the windows read from the slice headers
    // (and, for slices spanning several contigs, from their records) cover
    // what the .crai's windows cover, within them.
    for name in ["reads.cram", "reads-3.1.cram", "reads-embed.cram", "reads-noref.cram", "reads-lossy.cram", "reads-multislice.cram"] {
        let (file, crai) = cram(name);
        let indexed = CramTable::open(&file, Some(&crai), opts()).unwrap();
        let alone = CramTable::open(&file, None, opts()).unwrap();
        let from_headers = file_windows(&alone, &file);
        let from_index = indexed.reference_windows(&Region::All).unwrap().unwrap();
        // In a slice that spans several contigs, the headers give each
        // record's own span and the index one envelope per contig, so the
        // headers' windows are finer; elsewhere they are the same.
        let inside = |w: &(String, u64, u64), of: &[(String, u64, u64)]| of.iter().any(|o| o.0 == w.0 && o.1 <= w.1 && w.2 <= o.2);
        assert!(from_headers.iter().all(|w| inside(w, &from_index)), "{name}: a header window outside the index's");
        assert!(from_index.iter().all(|o| from_headers.iter().any(|w| inside(w, std::slice::from_ref(o)))), "{name}: an index window with no header window");
        for big in ["c1", "c2"] {
            assert_eq!(from_headers.iter().filter(|w| w.0 == big).collect::<Vec<_>>(), from_index.iter().filter(|w| w.0 == big).collect::<Vec<_>>(), "{name} {big}");
        }
    }
}

#[test]
fn an_unsorted_file_reads_with_only_its_windows() {
    let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/../../fixtures/cram/");
    let file = std::fs::read(format!("{dir}reads-unsorted.cram")).unwrap();
    let t = CramTable::open(&file, None, opts()).unwrap();
    let windows = file_windows(&t, &file);
    let covered: u64 = windows.iter().map(|(_, s, e)| e - s).sum();
    let whole: u64 = fasta().values().map(|v| v.len() as u64).sum();
    assert!(covered < whole, "{covered} of {whole}");
    let bases = fasta();
    let mut reference = Reference::new();
    for (contig, s, e) in &windows {
        reference.insert(contig, *s, bases[contig][*s as usize..*e as usize].to_vec());
    }
    let mut scan = t.scan_with_reference(&Region::All, &ScanOptions::default(), reference).unwrap();
    let c = concat(&t, drive(scan.as_mut(), |(s, e)| Ok(file[s as usize..(e as usize).min(file.len())].to_vec())).unwrap());
    let bam = BamTable::open(BAM, Some(BAI), opts()).unwrap();
    assert_eq!(read(&bam, BAM, &Region::All).num_rows(), c.num_rows());
}

#[test]
fn decoding_names_the_noodles_cram_in_use() {
    // DECODING states the decoder's version; this fails when Cargo.lock
    // moves to another noodles-cram, so the facts get rechecked. The lock
    // lists the 0.8 engine's older one first.
    let lock = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/../../Cargo.lock")).unwrap();
    let version = lock.split("[[package]]").filter(|p| p.contains("name = \"noodles-cram\"")).last().and_then(|p| p.lines().find(|l| l.starts_with("version = ")).map(|l| l.trim_start_matches("version = ").trim_matches('"').to_string())).unwrap();
    let minor: String = version.rsplitn(2, '.').nth(1).unwrap().to_string();
    assert_eq!(oxbow::cram::DECODING.decoder, format!("noodles-cram {minor}"), "DECODING names another noodles-cram than {version}");
}

fn read_union(t: &CramTable, file: &[u8], set: &LocusSet) -> oxbow::Result<RecordBatch> {
    let mut reference = Reference::new();
    let bases = fasta();
    for (contig, s, e) in t.reference_windows_of_union(set)?.unwrap() {
        reference.insert(&contig, s, bases[&contig][s as usize..e as usize].to_vec());
    }
    let mut scan = t.scan_union_with_reference(set, &ScanOptions::default(), reference)?;
    Ok(concat(t, drive(scan.as_mut(), |(s, e)| Ok(file[s as usize..(e as usize).min(file.len())].to_vec()))?))
}

#[test]
fn a_union_reads_each_record_once() {
    // Overlapping and adjacent intervals, and two that fall in one slice of
    // the multislice file: each record once, in file order, as the BAM's
    // union gives them.
    let bam = BamTable::open(BAM, Some(BAI), opts()).unwrap();
    let set = LocusSet::from_intervals([
        ("c1".to_string(), 10_000, 10_500),
        ("c1".to_string(), 10_300, 11_000),
        ("c1".to_string(), 11_000, 11_200),
        ("c1".to_string(), 11_400, 11_600),
        ("c1".to_string(), 25_000, 26_000),
    ]);
    assert_eq!(set.intervals("c1").len(), 3, "the overlapping and adjacent intervals merge");
    let b = {
        let mut scan = scan_query(&bam, &Query::Region(set.clone()), &ScanOptions::default()).unwrap();
        concat(&bam, drive(scan.as_mut(), |(s, e)| Ok(BAM[s as usize..(e as usize).min(BAM.len())].to_vec())).unwrap())
    };
    assert!(b.num_rows() > 0);
    for name in ["reads.cram", "reads-multislice.cram"] {
        let (file, crai) = cram(name);
        let t = CramTable::open(&file, Some(&crai), opts()).unwrap();
        let w = t.reference_windows_of_union(&set).unwrap().unwrap();
        assert!(w.iter().all(|(c, _, _)| c == "c1"), "{name}: {w:?}");
        assert!(w.iter().map(|(_, s, e)| e - s).sum::<u64>() < 30_000, "{name}: a union fetches less than the whole contig");
        assert_same(&b, &read_union(&t, &file, &set).unwrap(), &EXACT, name);
    }
    // A union on two contigs is read one contig at a time.
    let (file, crai) = cram("reads.cram");
    let t = CramTable::open(&file, Some(&crai), opts()).unwrap();
    let two = LocusSet::from_intervals([("c1".to_string(), 0, 100), ("c2".to_string(), 0, 100)]);
    let err = read_union(&t, &file, &two).unwrap_err().to_string();
    assert!(err.contains("one contig"), "{err}");
    // An empty union reads nothing and needs no reference.
    let empty = LocusSet::default();
    assert_eq!(t.reference_windows_of_union(&empty).unwrap(), Some(vec![]));
    assert_eq!(read_union(&t, &file, &empty).unwrap().num_rows(), 0);
}

/// `reads-long.cram`: 2,000 reads of 100 bases, 40 apart, in two containers
/// longer than the bytes first asked for to learn a container's length. In a
/// release build, decoding it takes more stack than a test's thread has.
#[test]
fn containers_longer_than_the_first_request_are_read_once() {
    let (file, crai) = cram("reads-long.cram");
    let last = Region::locus("c1", 79_000, 100_000);
    for (index, region, rows) in [(Some(&crai[..]), &last, 27), (Some(&crai[..]), &Region::All, 2_000), (None, &Region::All, 2_000)] {
        let t = CramTable::open(&file, index, opts()).unwrap();
        for file_size in [None, Some(file.len() as u64)] {
            let opts = ScanOptions { file_size, ..ScanOptions::default() };
            let mut scan = t.scan(region, &opts).unwrap();
            let mut asked = Vec::new();
            let batches = drive(scan.as_mut(), |(s, e)| {
                assert!(asked.len() < 10, "asked again and again: {asked:?}");
                assert!(!asked.contains(&(s, e)), "asked twice for {s}..{e}");
                asked.push((s, e));
                Ok(file[(s as usize).min(file.len())..(e as usize).min(file.len())].to_vec())
            });
            assert_eq!(concat(&t, batches.unwrap()).num_rows(), rows);
        }
    }
}

#[test]
fn an_index_and_a_whole_scan_agree_on_long_containers() {
    let (file, crai) = cram("reads-long.cram");
    let indexed = CramTable::open(&file, Some(&crai), opts()).unwrap();
    let plain = CramTable::open(&file, None, opts()).unwrap();
    let everything = Region::locus("c1", 0, 100_000);
    assert_eq!(read(&indexed, &file, &everything), read(&plain, &file, &Region::All));
}

/// A container whose header gives a wrong length fails on the header's
/// checksum, before the bytes that the length names are asked for.
#[test]
fn a_damaged_container_length_is_not_fetched() {
    let (mut file, crai) = cram("reads-long.cram");
    let mut lines = String::new();
    std::io::Read::read_to_string(&mut flate2::read::MultiGzDecoder::new(&crai[..]), &mut lines).unwrap();
    // A `.crai` line's fourth field is the offset of the slice's container.
    let last: usize = lines.lines().map(|l| l.split('\t').nth(3).unwrap().parse().unwrap()).max().unwrap();
    file[last..last + 4].copy_from_slice(&40_000_000i32.to_le_bytes());
    for index in [Some(&crai[..]), None] {
        let t = CramTable::open(&file, index, opts()).unwrap();
        let mut scan = t.scan(&Region::All, &ScanOptions::default()).unwrap();
        let mut asked = 0;
        // Past its end, the file goes on with zeros.
        let read = drive(scan.as_mut(), |(s, e)| {
            asked += e - s;
            Ok((s as usize..e as usize).map(|i| file.get(i).copied().unwrap_or(0)).collect())
        });
        let err = read.unwrap_err().to_string();
        assert!(err.contains("container header is damaged"), "{err}");
        assert!(asked < 1_000_000, "asked for {asked} bytes");
    }
}

/// An index that points into the middle of a container fails after a few
/// requests, whatever the bytes there claim to be.
#[test]
fn an_index_of_another_file_does_not_fetch_the_file() {
    let (container, _) = cram("reads-long.cram");
    let mut file = container.clone();
    while file.len() < 16 << 20 {
        file.extend(&container);
    }
    for offset in (30_000..60_000).step_by(601) {
        let mut crai = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        std::io::Write::write_all(&mut crai, format!("0\t1\t100000\t{offset}\t196\t70700\n").as_bytes()).unwrap();
        let t = CramTable::open(&file, Some(&crai.finish().unwrap()), opts()).unwrap();
        let opts = ScanOptions { file_size: Some(file.len() as u64), ..ScanOptions::default() };
        let mut scan = t.scan(&Region::locus("c1", 0, 100), &opts).unwrap();
        let mut asked = 0;
        let read = drive(scan.as_mut(), |(s, e)| {
            asked += e - s;
            Ok(file[s as usize..e as usize].to_vec())
        });
        assert!(read.is_err(), "{offset}");
        assert!(asked < 4 << 20, "asked for {asked} bytes at {offset}");
    }
}
