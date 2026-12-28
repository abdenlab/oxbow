use arrow_array::cast::AsArray;
use arrow_array::types::Int64Type;
use oxbow::fasta::{FastaTable, SliceOptions, Strand, complement};
use oxbow::options::{Region, Table};
use oxbow::scan::{ScanOptions, drive};
use oxbow::source::SparseBuffer;

// Ten-base lines: chrA (21 bases) is ACGTNacgtn / RYKMBVDHSW / U,
// chrB (25 bases) is T x 10 / G x 10 / C x 5.
const FA: &[u8] = include_bytes!("../../../fixtures/slices.fa");
const FAI: &[u8] = include_bytes!("../../../fixtures/slices.fa.fai");

fn table() -> FastaTable {
    FastaTable::open(FAI).unwrap()
}

fn whole() -> SparseBuffer {
    let mut src = SparseBuffer::new();
    src.insert(0, FA.to_vec());
    src
}

/// The slice of a one-row batch, with its zone and whether it was reversed.
fn slice(t: &FastaTable, chrom: &str, start: i64, end: i64, strand: Strand) -> (String, i64, i64, &'static str) {
    let b = t.scan_source(&whole(), chrom, start, end, strand).unwrap();
    assert_eq!(b.num_rows(), 1);
    let seq = b.column_by_name("sequence").unwrap().as_string::<i64>().value(0).to_string();
    let reversed = b.column_by_name("reversed").unwrap().as_boolean().value(0);
    (
        seq,
        b.column_by_name("start").unwrap().as_primitive::<Int64Type>().value(0),
        b.column_by_name("end").unwrap().as_primitive::<Int64Type>().value(0),
        if reversed { "-" } else { "+" },
    )
}

#[test]
fn fai_plans_exact_bytes_across_line_endings() {
    let t = table();
    assert_eq!(t.contigs(), vec![("chrA".to_string(), Some(21)), ("chrB".to_string(), Some(25))]);
    // chrA data starts at byte 6; base 8 is byte 14, base 13 is byte 6 + 11 + 3 = 20.
    assert_eq!(t.plan("chrA", 8, 13).unwrap(), (14, 20));
    // The in-contig part only; nothing inside is an empty range.
    assert_eq!(t.plan("chrA", -3, 4).unwrap(), (6, 10));
    assert_eq!(t.plan("chrA", 30, 35).unwrap(), (6 + 2 * 11 + 1, 6 + 2 * 11 + 1));
    assert!(t.plan("chrA", 13, 8).is_err(), "end before start");
    assert!(t.plan("chrZ", 0, 1).is_err(), "unknown contig");
}

#[test]
fn forward_and_reverse_slices_in_bounds() {
    let t = table();
    assert_eq!(slice(&t, "chrA", 8, 13, Strand::Forward), ("tnRYK".into(), 8, 13, "+"));
    // Reverse complement of tnRYK: complement anYRM, reversed.
    assert_eq!(slice(&t, "chrA", 8, 13, Strand::Reverse), ("MRYna".into(), 8, 13, "-"));
    // The whole of chrA on the reverse strand: every code in the table, both cases, and U unchanged.
    assert_eq!(slice(&t, "chrA", 0, 21, Strand::Reverse).0, "UWSDHBVKMRYnacgtNACGT");
    // An empty query is an empty slice, not an error.
    assert_eq!(slice(&t, "chrB", 5, 5, Strand::Forward).0, "");
}

#[test]
fn a_reversed_range_is_an_error() {
    let t = table();
    let err = t.scan_source(&whole(), "chrA", 10, 5, Strand::Forward).unwrap_err().to_string();
    assert!(err.contains("before start"), "{err}");
}

#[test]
fn complement_table() {
    for (a, b) in [(b'A', b'T'), (b'C', b'G'), (b'R', b'Y'), (b'K', b'M'), (b'B', b'V'), (b'D', b'H')] {
        assert_eq!(complement(a), b);
        assert_eq!(complement(b), a);
        assert_eq!(complement(a.to_ascii_lowercase()), b.to_ascii_lowercase());
    }
    for b in [b'S', b'W', b'N', b's', b'U', b'u', b'*', b'-', b'.', b'X'] {
        assert_eq!(complement(b), b, "{} maps to itself", b as char);
    }
}

#[test]
fn a_zone_before_the_contig_start_is_padded() {
    let t = table();
    // The row reports the zone as given.
    assert_eq!(slice(&t, "chrA", -3, 4, Strand::Forward), ("NNNACGT".into(), -3, 4, "+"));
}

#[test]
fn padding_is_placed_in_reference_coordinates_then_reverse_complemented() {
    let t = table();
    // chrA[16, 24) overhangs the end by three: forward padded is DHSWU + NNN.
    assert_eq!(slice(&t, "chrA", 16, 24, Strand::Forward).0, "DHSWUNNN");
    // Reverse complemented as a whole, the padding past the 3' end lands at
    // the start: a `-` slice past the end starts with `N`.
    assert_eq!(slice(&t, "chrA", 16, 24, Strand::Reverse), ("NNNUWSDH".into(), 16, 24, "-"));
}

#[test]
fn a_query_entirely_outside_the_contig() {
    let t = table();
    let src = whole();
    // A zone wholly past the contig (length 21) is all `N`.
    assert_eq!(slice(&t, "chrA", 30, 35, Strand::Forward), ("NNNNN".into(), 30, 35, "+"));
    assert_eq!(slice(&t, "chrA", -8, -3, Strand::Reverse).0, "NNNNN");
    // An unknown contig is an error.
    assert!(t.scan_source(&src, "chrZ", 0, 5, Strand::Forward).is_err());
}

#[test]
fn strand_parse() {
    assert_eq!(Strand::parse("-").unwrap(), Strand::Reverse);
    for s in ["+", ".", "?", ""] {
        assert_eq!(Strand::parse(s).unwrap(), Strand::Forward);
    }
}

/// The slice through the protocol, with the options as a host sends them.
#[test]
fn slice_through_the_protocol() {
    let t = table();
    let o: SliceOptions = serde_json::from_str(r#"{"strand": "-"}"#).unwrap();
    let mut s = t.slice(&Region::locus("chrA", 16, 24), &o, &ScanOptions::default()).unwrap();
    let batches = drive(s.as_mut(), |(a, b)| Ok(FA[a as usize..(b as usize).min(FA.len())].to_vec())).unwrap();
    assert_eq!(batches[0].column_by_name("sequence").unwrap().as_string::<i64>().value(0), "NNNUWSDH");
    assert_eq!(serde_json::from_str::<SliceOptions>("{}").unwrap(), SliceOptions { strand: Strand::Forward });
    let e = serde_json::from_str::<SliceOptions>(r#"{"strand": "+", "oob": "pad"}"#).unwrap_err().to_string();
    assert!(e.contains("unknown field `oob`"), "{e}");
    assert!(t.scan(&Region::locus("chrA", 0, 5), &ScanOptions::default()).is_err(), "a FASTA region is a slice");
}

#[test]
fn a_bgzipped_fasta_slices_like_the_plain_one() {
    let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/../../fixtures/cram/");
    let read = |f: &str| std::fs::read(format!("{dir}{f}")).unwrap();
    let (plain, gz) = (read("ref.fa"), read("ref.fa.gz"));
    let opts = Default::default();
    let p = FastaTable::open(&read("ref.fa.fai")).unwrap();
    let z = FastaTable::open_with_gzi(Some(&read("ref.fa.gz.fai")), Some(&read("ref.fa.gz.gzi")), opts).unwrap();
    let seq = |t: &FastaTable, file: &[u8], chrom: &str, start: i64, end: i64| -> String {
        let region = Region::locus(chrom, start, end);
        let mut scan = t.slice(&region, &SliceOptions { strand: Strand::Forward }, &ScanOptions::default()).unwrap();
        let batches = drive(scan.as_mut(), |(s, e)| Ok(file[s as usize..(e as usize).min(file.len())].to_vec())).unwrap();
        batches[0].column_by_name("sequence").unwrap().as_string::<i64>().value(0).to_string()
    };
    let mut windows = 0;
    for (chrom, len) in p.contigs() {
        let len = len.unwrap() as i64;
        for (s, e) in [(0, len), (len / 3, len / 2), (len - 7, len), (0, 1)] {
            assert_eq!(seq(&p, &plain, &chrom, s, e), seq(&z, &gz, &chrom, s, e), "{chrom}:{s}-{e}");
            windows += 1;
        }
    }
    assert!(windows > 100);
    // The second BGZF block starts at decompressed offset 65280: a contig
    // whose bytes cross it is read across both blocks.
    let crossing = p.records().iter().find(|r| r.offset < 65_280 && r.offset + r.length + r.length / r.line_bases > 65_280).unwrap();
    assert_eq!(seq(&p, &plain, &crossing.name, 0, crossing.length as i64), seq(&z, &gz, &crossing.name, 0, crossing.length as i64));
}

#[test]
fn a_bgzipped_fasta_slices_in_one_batch() {
    // Every contig at once: the compressed ranges are merged and fetched as
    // several pieces, and a slice crossing the BGZF block boundary is read
    // across them.
    use arrow_array::{Int64Array, RecordBatch, StringArray};
    use oxbow::fasta::BatchSliceOptions;
    use std::sync::Arc;
    let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/../../fixtures/cram/");
    let read = |f: &str| std::fs::read(format!("{dir}{f}")).unwrap();
    let (plain, gz) = (read("ref.fa"), read("ref.fa.gz"));
    let p = FastaTable::open(&read("ref.fa.fai")).unwrap();
    let z = FastaTable::open_with_gzi(Some(&read("ref.fa.gz.fai")), Some(&read("ref.fa.gz.gzi")), Default::default()).unwrap();
    // Every contig, then only the last two: their decompressed offsets lie
    // past the end of the compressed file, so a range planned in
    // decompressed offsets cannot happen to cover them.
    let all = p.contigs();
    for contigs in [all.clone(), all[all.len() - 2..].to_vec()] {
    let zones = RecordBatch::try_from_iter(vec![
        ("chrom", Arc::new(StringArray::from_iter_values(contigs.iter().map(|(n, _)| n.as_str()))) as _),
        ("start", Arc::new(Int64Array::from(vec![0; contigs.len()])) as _),
        ("end", Arc::new(Int64Array::from_iter_values(contigs.iter().map(|(_, l)| l.unwrap() as i64))) as _),
    ])
    .unwrap();
    let opts = BatchSliceOptions { orient: None };
    // No merging of nearby ranges, as for a local file: the pieces arrive
    // separately.
    let scan_opts = ScanOptions { batch_size: contigs.len(), merge_gap: 0, ..ScanOptions::default() };
    let seqs = |t: &FastaTable, file: &[u8]| -> Vec<String> {
        // The file's size bounds the last block's range, as a host gives it.
        let scan_opts = ScanOptions { file_size: Some(file.len() as u64), ..scan_opts.clone() };
        let mut scan = t.slice_batch(&zones, &opts, &scan_opts).unwrap();
        let batches = drive(scan.as_mut(), |(s, e)| Ok(file[(s as usize).min(file.len())..(e as usize).min(file.len())].to_vec())).unwrap();
        batches.iter().flat_map(|b| {
            let c = b.column_by_name("sequence").unwrap().as_string::<i64>();
            (0..b.num_rows()).map(|i| c.value(i).to_string()).collect::<Vec<_>>()
        }).collect()
    };
    assert_eq!(seqs(&p, &plain), seqs(&z, &gz));
    }
}

#[test]
fn a_zone_table_labeled_one_based_is_refused() {
    use arrow_array::{Int64Array, RecordBatch, StringArray};
    use arrow_schema::{DataType, Field, Schema};
    use oxbow::fasta::BatchSliceOptions;
    use std::collections::HashMap;
    use std::sync::Arc;
    let one_based = HashMap::from([("composeq:base".to_string(), "1".to_string())]);
    let schema = Schema::new(vec![
        Field::new("chrom", DataType::Utf8, false),
        Field::new("start", DataType::Int64, false).with_metadata(one_based),
        Field::new("end", DataType::Int64, false),
    ]);
    let zones = RecordBatch::try_new(
        Arc::new(schema),
        vec![Arc::new(StringArray::from(vec!["chrA"])), Arc::new(Int64Array::from(vec![2])), Arc::new(Int64Array::from(vec![5]))],
    )
    .unwrap();
    let opts = BatchSliceOptions { orient: None };
    let Err(e) = table().slice_batch(&zones, &opts, &ScanOptions::default()) else {
        panic!("a zone table labeled 1-based was read as canonical");
    };
    assert!(e.to_string().contains("1-based"), "{e}");
}

/// The zones are checked as a one-base grid's zones are: a strand other
/// than `+`, `-`, `?`, `.` or null is refused, and a zone on a contig the
/// index lacks has the bigWig slicer's message.
#[test]
fn a_fasta_zone_with_a_bad_strand_is_refused() {
    use arrow_array::{ArrayRef, Int64Array, RecordBatch, StringArray};
    use oxbow::fasta::BatchSliceOptions;
    use std::sync::Arc;
    let zones = |chrom: &str, strand: &str| {
        RecordBatch::try_from_iter(vec![
            ("chrom", Arc::new(StringArray::from(vec!["chrA", chrom])) as ArrayRef),
            ("start", Arc::new(Int64Array::from(vec![0, 0])) as ArrayRef),
            ("end", Arc::new(Int64Array::from(vec![2, 2])) as ArrayRef),
            ("strand", Arc::new(StringArray::from(vec!["+", strand])) as ArrayRef),
        ])
        .unwrap()
    };
    let opts = BatchSliceOptions { orient: Some("strand".into()) };
    let Err(e) = table().slice_batch(&zones("chrA", "x"), &opts, &ScanOptions::default()) else { panic!() };
    assert!(e.to_string().contains("zone 1: strand must be +, -, ?, . or null"), "{e}");
    let Err(e) = table().slice_batch(&zones("chrZ", "-"), &opts, &ScanOptions::default()) else { panic!() };
    assert!(e.to_string().contains("zone 1: unknown contig \"chrZ\""), "{e}");
    assert!(table().slice_batch(&zones("chrA", "."), &opts, &ScanOptions::default()).is_ok());
}

#[test]
fn comment_lines_are_not_sequence() {
    use oxbow::options::{Region, Table};
    use oxbow::scan::{ScanOptions, drive};
    let text = b";a comment before the first record\n>r1 one\nAC\n;a comment inside it\nGT\n>r2\nNN\n";
    let t = FastaTable::open_with(None, Default::default()).unwrap();
    let mut scan = t.scan(&Region::All, &ScanOptions::default()).unwrap();
    let batches = drive(scan.as_mut(), |(s, e)| Ok(text[(s as usize).min(text.len())..(e as usize).min(text.len())].to_vec())).unwrap();
    let seq = batches[0].column_by_name("sequence").unwrap();
    let seq: Vec<&str> = arrow_array::cast::AsArray::as_string::<i64>(seq).iter().flatten().collect();
    assert_eq!(seq, ["ACGT", "NN"]);
}
