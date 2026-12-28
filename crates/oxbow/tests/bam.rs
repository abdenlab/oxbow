use arrow_array::cast::AsArray;
use arrow_array::types::{Int8Type, Int32Type, Int64Type};
use arrow_array::Array;
use oxbow::bam::{BamInner, BamOptions, BamTable, TagDef};
use oxbow::options::{Region, Select, Table};
use oxbow::scan::ScanOptions;
use oxbow::source::{SparseBuffer, coalesce};

const BAM: &[u8] = include_bytes!("../../../fixtures/sample.bam");
const BAI: &[u8] = include_bytes!("../../../fixtures/sample.bam.bai");

fn table(tags: &[(&str, &str)], other: bool) -> BamTable {
    let tags = tags.iter().map(|(n, c)| TagDef { name: n.to_string(), code: c.to_string() }).collect();
    BamTable::open(BAM, Some(BAI), BamOptions { tags: Select::Some(tags), tags_other: if other { Select::All } else { Select::Omit }, ..BamOptions::default() }).unwrap()
}

/// Fetch exactly what the plan asked for, from the in-memory file.
fn fetch(plan: &[(u64, u64)]) -> SparseBuffer {
    let mut src = SparseBuffer::new();
    for (s, e) in coalesce(plan.to_vec(), 4096) {
        let e = (e as usize).min(BAM.len());
        let s = s as usize;
        if s < e {
            src.insert(s as u64, BAM[s..e].to_vec());
        }
    }
    src
}

#[test]
fn header_and_contigs() {
    let t = table(&[], false);
    let contigs = t.contigs();
    assert_eq!(contigs.len(), 24);
    assert_eq!(contigs[0], ("chr1".to_string(), Some(248_956_422)));
    assert_eq!(t.schema().fields().len(), 14);
}

#[test]
fn header_needs_enough_bytes() {
    let err = BamInner::from_header_bytes(&BAM[..100], vec![], Select::Omit).unwrap_err();
    assert!(err.is_unexpected_eof(), "{err}");
}

#[test]
fn region_scan_matches_pysam() {
    // pysam: chr1 has reads at [10541,10591), [10545,10620), [946456,946531), ...
    let t = table(&[("NM", "i"), ("MD", "Z"), ("XA", "Z")], true);
    let plan = t.plan("chr1", 10_000, 11_000).unwrap();
    assert!(!plan.is_empty());
    let src = fetch(&plan);

    let batches = t.scan_source("chr1", 10_000, 11_000, &src, 1024).unwrap();
    assert_eq!(batches.len(), 1);
    let b = &batches[0];
    assert_eq!(b.num_rows(), 2);

    let start = b.column_by_name("start").unwrap().as_primitive::<Int64Type>();
    let end = b.column_by_name("end").unwrap().as_primitive::<Int64Type>();
    assert_eq!(start.values(), &[10541, 10545]);
    assert_eq!(end.values(), &[10591, 10620]);

    let chrom = b.column_by_name("chrom").unwrap().as_dictionary::<Int32Type>();
    let names = chrom.values().as_string::<i32>();
    assert_eq!(names.value(chrom.keys().value(0) as usize), "chr1");
    assert_eq!(names.len(), 24, "dictionary is the @SQ list");

    let strand = b.column_by_name("strand").unwrap().as_dictionary::<Int8Type>();
    let strands: Vec<&str> = (0..2).map(|i| strand.values().as_string::<i32>().value(strand.keys().value(i) as usize)).collect();
    assert_eq!(strands, ["+", "-"]);

    let mapq = b.column_by_name("mapping_quality").unwrap();
    assert_eq!(mapq.as_primitive::<arrow_array::types::UInt8Type>().values(), &[0, 16]);

    let cigar = b.column_by_name("cigar").unwrap().as_list::<i32>();
    let ops = cigar.value(0);
    let ops = ops.as_struct();
    assert_eq!(ops.len(), 1);
    assert_eq!(ops.column(1).as_primitive::<arrow_array::types::UInt32Type>().value(0), 50);

    let tags = b.column_by_name("tags").unwrap().as_struct();
    assert_eq!(tags.column_by_name("NM").unwrap().as_primitive::<Int64Type>().values(), &[1, 2]);
    assert_eq!(tags.column_by_name("MD").unwrap().as_string::<i32>().value(0), "18C31");
    assert!(tags.column_by_name("XA").unwrap().is_null(0));

    let other = b.column_by_name("tags_other").unwrap().as_map();
    let keys = other.keys().as_string::<i32>();
    let first_keys: Vec<&str> = (other.value_offsets()[0]..other.value_offsets()[1]).map(|i| keys.value(i as usize)).collect();
    assert!(first_keys.contains(&"RG") && !first_keys.contains(&"NM"), "{first_keys:?}");
    let values = other.values().as_string::<i32>();
    let rg = first_keys.iter().position(|k| *k == "RG").unwrap();
    assert_eq!(values.value(rg), "Z:brain_50_fcb");
}

#[test]
fn empty_region_gives_empty_batch() {
    let t = table(&[], false);
    let plan = t.plan("chr1", 0, 2000).unwrap();
    let batches = t.scan_source("chr1", 0, 2000, &fetch(&plan), 1024).unwrap();
    assert_eq!(batches.len(), 1);
    assert_eq!(batches[0].num_rows(), 0);
    assert_eq!(batches[0].schema().fields().len(), 14);
}

#[test]
fn wrong_tag_type_is_an_error() {
    let t = table(&[("MD", "i")], false);
    let plan = t.plan("chr1", 10_000, 11_000).unwrap();
    let err = t.scan_source("chr1", 10_000, 11_000, &fetch(&plan), 1024).unwrap_err();
    assert!(err.to_string().contains("declared type"), "{err}");
}

const LONG: &[u8] = include_bytes!("../../../fixtures/long-cigar.bam");
const LONG_BAI: &[u8] = include_bytes!("../../../fixtures/long-cigar.bam.bai");

/// Rule 10: a read with more operations than BAM's 16-bit count holds is
/// stored as the placeholder `33000S66000N` plus the real CIGAR in a `CG:B,I`
/// tag (written by htslib for a 1M1D x 33,000 alignment). The table emits
/// the real CIGAR and no `CG` tag.
#[test]
fn long_cigar_comes_from_the_cg_tag_which_is_then_dropped() {
    let t = BamTable::open(LONG, Some(LONG_BAI), BamOptions { tags: Select::Some(vec![TagDef { name: "NM".into(), code: "i".into() }]), tags_other: Select::All, ..BamOptions::default() }).unwrap();
    assert!(!t.plan("chr1", 0, 200_000).unwrap().is_empty());
    let mut src = SparseBuffer::new();
    src.insert(0, LONG.to_vec());
    let batches = t.scan_source("chr1", 0, 200_000, &src, 1024).unwrap();
    let b = &batches[0];
    assert_eq!(b.num_rows(), 1);
    let cigar = b.column_by_name("cigar").unwrap().as_list::<i32>();
    let ops = cigar.value(0);
    let ops = ops.as_struct();
    assert_eq!(ops.len(), 66_000);
    let kinds = ops.column(0).as_dictionary::<Int8Type>();
    let kind = |i: usize| kinds.values().as_string::<i32>().value(kinds.keys().value(i) as usize);
    assert_eq!((kind(0), kind(1), kind(65_999)), ("M", "D", "D"));
    assert_eq!(ops.column(1).as_primitive::<arrow_array::types::UInt32Type>().value(0), 1);
    let start = b.column_by_name("start").unwrap().as_primitive::<Int64Type>().value(0);
    let end = b.column_by_name("end").unwrap().as_primitive::<Int64Type>().value(0);
    assert_eq!((start, end), (1000, 67_000));
    let other = b.column_by_name("tags_other").unwrap().as_map();
    let keys = other.keys().as_string::<i32>();
    let names: Vec<&str> = (0..keys.len()).map(|i| keys.value(i)).collect();
    assert!(!names.contains(&"CG"), "CG is consumed, not a tag: {names:?}");
    let nm = b.column_by_name("tags").unwrap().as_struct().column_by_name("NM").unwrap();
    assert!(!nm.is_null(0), "an ordinary tag is unaffected");
}

/// A chunk that ends inside a block runs to the next block start the index
/// knows, and only to the 64 KiB maximum when none follows.
#[test]
fn plan_bounds_a_chunk_by_the_next_known_block() {
    use noodles::bgzf::VirtualPosition;
    use oxbow::index::chunk_byte_ranges;
    let vp = |c: u64, u: u16| VirtualPosition::try_from((c, u)).unwrap();
    let chunks = vec![(vp(1_000, 0), vp(20_000, 5)), (vp(50_000, 10), vp(90_000, 0))];
    assert_eq!(chunk_byte_ranges(&chunks, &[1_000, 20_000, 38_000, 50_000]), vec![(1_000, 38_000), (50_000, 90_000)]);
    assert_eq!(chunk_byte_ranges(&chunks, &[1_000, 20_000]), vec![(1_000, 20_000 + 64 * 1024), (50_000, 90_000)]);
    // The fixture: one block, no later start known, so the plan still reaches the whole file.
    let t = table(&[], false);
    let starts = t.index().unwrap().block_starts(0);
    assert!(!starts.is_empty());
    let plan = t.plan("chr1", 10_000, 11_000).unwrap();
    assert!(plan[0].1 >= BAM.len() as u64, "{plan:?}");
}

/// The plan-and-step protocol: a scan asks for aligned ranges, is fed the
/// bytes, and yields the same batches as a scan over a complete source.
#[test]
fn scan_protocol_matches_scan_from_source() {
    use oxbow::scan::{Step, drive};
    let t = table(&[("NM", "i")], false);
    let mut scan = t.scan(&Region::locus("chr1", 10_000, 11_000), &ScanOptions { group: 1, ..ScanOptions::default() }).unwrap();
    // The first step asks, aligned to blocks; a request nobody answers is an error, not a loop.
    let Step::Need(ranges) = scan.step().unwrap() else { panic!("expected a request") };
    assert!(ranges.iter().all(|(s, _)| s % 16384 == 0));
    assert!(scan.step().is_err());
    let Step::Need(ranges) = scan.step().unwrap() else { panic!("expected the request again") };
    for (s, e) in ranges {
        scan.add(s, BAM[s as usize..(e as usize).min(BAM.len())].to_vec());
    }
    let batches;
    loop {
        match scan.step().unwrap() {
            Step::Need(r) => for (s, e) in r { scan.add(s, BAM[s as usize..(e as usize).min(BAM.len())].to_vec()) },
            Step::Done => { batches = scan.take(); break }
        }
    }
    let rows: usize = batches.iter().map(|b| b.num_rows()).sum();
    assert_eq!(rows, 2);
    // `drive` does the same loop; an empty region yields no batches.
    let mut scan = t.scan(&Region::locus("chr1", 0, 2_000), &ScanOptions::default()).unwrap();
    let batches = drive(scan.as_mut(), |(s, e)| Ok(BAM[s as usize..(e as usize).min(BAM.len())].to_vec())).unwrap();
    assert_eq!(batches.iter().map(|b| b.num_rows()).sum::<usize>(), 0);
}

/// Projection: only the declared columns are built, in schema order, with
/// the same values; unknown columns are errors.
#[test]
fn projection_builds_only_the_declared_columns() {
    use oxbow::scan::drive;
    let cols = |names: &[&str]| names.iter().map(|s| s.to_string()).collect::<Vec<_>>();
    let open = |tags: &[(&str, &str)], other: bool, columns: &[&str]| {
        let tags = tags.iter().map(|(n, c)| TagDef { name: n.to_string(), code: c.to_string() }).collect();
        let t = BamTable::open(BAM, Some(BAI), BamOptions { tags: Select::Some(tags), tags_other: if other { Select::All } else { Select::Omit }, ..BamOptions::default() }).unwrap();
        let opts = ScanOptions { columns: Some(cols(columns)), ..ScanOptions::default() };
        t.scan(&Region::locus("chr1", 10_000, 11_000), &opts)
    };
    let mut scan = open(&[("NM", "i")], false, &["flags", "end", "chrom"]).unwrap();
    assert_eq!(scan.schema().fields().iter().map(|f| f.name().as_str()).collect::<Vec<_>>(), ["flags", "end", "chrom"], "the order asked, as a select returns it");
    let batches = drive(scan.as_mut(), |(s, e)| Ok(BAM[s as usize..(e as usize).min(BAM.len())].to_vec())).unwrap();
    let b = &batches[0];
    assert_eq!(b.num_rows(), 2);
    assert_eq!(b.column_by_name("end").unwrap().as_primitive::<Int64Type>().values(), &[10591, 10620]);
    assert!(b.column_by_name("sequence").is_none());
    assert!(open(&[], false, &["nope"]).is_err());
    assert!(open(&[], false, &["flags", "flags"]).is_err(), "a repeated name");
    assert!(open(&[], false, &["tags_other"]).is_err(), "not offered");
    assert!(open(&[], true, &["tags_other"]).is_ok());
    // The vocabulary from JSON, as every host sends it.
    let o: BamOptions = serde_json::from_str(r#"{"tags": [["NM", "i"]], "tagsOther": true}"#).unwrap();
    let t = BamTable::open(BAM, Some(BAI), o).unwrap();
    assert!(t.schema().field_with_name("tags_other").is_ok(), "every declared column");
    let e = BamTable::open(BAM, Some(BAI), BamOptions { tags: Select::All, ..BamOptions::default() }).unwrap_err();
    assert!(e.to_string().contains("tags_other column"), "no header declares tags, and the message names the column: {e}");
    assert!(!e.to_string().contains("catch-all"));
}

/// `Display` keeps the kind first, as JS, DuckDB and DataFusion show it;
/// `message` leaves it out, for a host that maps the kind to its own error
/// type. `Misaligned` keeps it.
#[test]
fn error_message_has_no_kind() {
    let e = oxbow::Error::InvalidInput("no column \"x\" to project".into());
    assert_eq!(e.to_string(), "invalid input: no column \"x\" to project");
    assert_eq!(e.message(), "no column \"x\" to project");
    assert_eq!(oxbow::Error::InvalidData("bad".into()).message(), "bad");
    assert_eq!(oxbow::Error::Misaligned("m".into()).message(), "misaligned: m");
    let io = oxbow::Error::Io(std::io::Error::new(std::io::ErrorKind::InvalidData, "invalid digit found in string"));
    assert_eq!(io.message(), "invalid digit found in string");
    // An entry of no known form is reported as itself, at its place.
    let e = serde_json::from_str::<BamOptions>(r#"{"tags": [["NM", "i"], ["XA"]]}"#).unwrap_err().to_string();
    assert!(e.starts_with("a tag is") && e.contains(r#"got ["XA"]"#), "{e}");
    assert!(!e.contains("untagged"), "{e}");
    // A core error wrapped in a serde message keeps its kind, as every
    // host but Python shows it.
    let e = serde_json::from_str::<oxbow::bed::BedOptions>(r#"{"schema": "bed99"}"#).unwrap_err().to_string();
    assert!(e.starts_with("invalid input: "), "{e}");
}

/// A query with no records crosses IPC as a stream with no batches, which a
/// reader turns into `RecordBatch::new_empty`: dictionary columns with no
/// values at all. The kernels take it.
#[test]
fn kernels_take_a_batch_with_empty_dictionaries() {
    let t = table(&[], false);
    let empty = arrow_array::RecordBatch::new_empty(t.schema().clone());
    let filtered = oxbow::expr::filter_batch(&empty, "flags & 4 == 0 && chrom == \"chr1\"").unwrap();
    assert_eq!(filtered.num_rows(), 0);
    let ev: oxbow::events::EventRequest = serde_json::from_value(serde_json::json!({"position": "span", "stranded": false})).unwrap();
    let events = oxbow::events::run(&filtered, &ev).unwrap();
    assert_eq!(events.num_rows(), 0);
    let mut grid = oxbow::raster::GridBuilder::new(None, Some(&[("chr1".into(), Some(248_956_422))]), None).unwrap();
    grid.push(&empty).unwrap();
    let rq: oxbow::raster::Request = serde_json::from_value(serde_json::json!({"aggregates": ["count"]})).unwrap();
    let (cells, _) = oxbow::raster::rasterize(&empty, &grid.build().unwrap(), &rq).unwrap();
    // One empty bin: the disjoin of no members is the whole contig.
    assert_eq!(cells.num_rows(), 1);
    assert_eq!(cells.column_by_name("count").unwrap().as_primitive::<arrow_array::types::Int64Type>().value(0), 0);
}

#[test]
fn sam_header_dict_keeps_order_and_layout() {
    let text = concat!(
        "@HD\tSO:coordinate\tVN:1.6\n",
        "@SQ\tSN:chr1\tLN:100\tM5:abc\n",
        "@PG\tID:bwa\tPN:bwa\n",
        "@RG\tSM:s\tID:rg1\n",
        "@CO\tone\ttwo\n",
    );
    let header: noodles::sam::Header = text.parse().unwrap();
    let json = serde_json::to_string(&oxbow::sam::SamHeaderDict(&header)).unwrap();
    // The identifying tag comes first in each line, and the kinds come in a
    // fixed order: HD, SQ, RG, PG, CO.
    let expected = concat!(
        r#"{"HD":{"VN":"1.6","SO":"coordinate"},"#,
        r#""SQ":[{"SN":"chr1","LN":100,"M5":"abc"}],"#,
        r#""RG":[{"ID":"rg1","SM":"s"}],"#,
        r#""PG":[{"ID":"bwa","PN":"bwa"}],"#,
        r#""CO":["one\ttwo"]}"#,
    );
    assert_eq!(json, expected);
    // A header with no lines is an empty map.
    let empty = noodles::sam::Header::default();
    assert_eq!(serde_json::to_string(&oxbow::sam::SamHeaderDict(&empty)).unwrap(), "{}");
}
