use arrow_array::Array;
use arrow_array::cast::AsArray;
use arrow_array::types::{Int64Type, Int8Type, UInt8Type};
use oxbow::bed::{BedBuilder, split_bed_line};
use oxbow::fasta::{FastaTable, Strand};
use oxbow::options::Table;
use oxbow::gxf::{AttrSpec, Flavor, GxfBuilder};
use oxbow::source::{SparseBuffer, coalesce};
use oxbow::tabix::TabixTable;

fn fetch(file: &[u8], plan: &[(u64, u64)]) -> SparseBuffer {
    let mut src = SparseBuffer::new();
    for (s, e) in coalesce(plan.to_vec(), 4096) {
        let (s, e) = (s as usize, (e as usize).min(file.len()));
        if s < e {
            src.insert(s as u64, file[s..e].to_vec());
        }
    }
    src.merge_adjacent();
    src
}

#[test]
fn bed_region_through_tabix() {
    let bgz = include_bytes!("../../../fixtures/sample.bed.gz");
    let t = TabixTable::from_index_bytes(include_bytes!("../../../fixtures/sample.bed.gz.tbi")).unwrap();
    assert!(t.contigs().iter().any(|c| c == "chr1"));
    let plan = t.plan("chr1", 1_000_000, 2_000_000).unwrap();
    let src = fetch(bgz, &plan);
    let mut b = BedBuilder::new(t.contigs(), &oxbow::bed::BedLayout::standard(9, true), 64).unwrap();
    let status = t
        .scan_lines(&src, "chr1", 1_000_000, 2_000_000, 0, usize::MAX, |line, _| {
            let (chrom, s, e, rest) = split_bed_line(line).unwrap();
            b.push(std::str::from_utf8(chrom).unwrap(), s, e, &rest)
        })
        .unwrap();
    assert!(status.done);
    let batch = b.finish().unwrap();
    assert_eq!(batch.num_rows(), 3);
    assert_eq!(batch.schema().fields().len(), 3 + 6 + 1, "bed9 + rest: name score strand thick_start thick_end item_rgb");
    let start = batch.column_by_name("start").unwrap().as_primitive::<Int64Type>();
    assert_eq!(start.values(), &[1_100_000, 1_550_000, 1_900_000]);
    assert_eq!(batch.column_by_name("name").unwrap().as_string::<i32>().value(0), "A1");
    assert!(batch.column_by_name("score").unwrap().is_null(0));
    assert!(batch.column_by_name("strand").unwrap().is_null(0));
    let rgb = batch.column_by_name("item_rgb").unwrap().as_fixed_size_list();
    assert_eq!(rgb.value(0).as_primitive::<UInt8Type>().values(), &[226, 56, 56]);
    assert_eq!(batch.column_by_name("rest").unwrap().as_string::<i32>().value(0), "");
}

#[test]
fn gff3_region_through_tabix() {
    let bgz = include_bytes!("../../../fixtures/sample.sorted.gff.gz");
    let t = TabixTable::from_index_bytes(include_bytes!("../../../fixtures/sample.sorted.gff.gz.tbi")).unwrap();
    let plan = t.plan("chr1", 497_000, 498_000).unwrap();
    let src = fetch(bgz, &plan);
    let keys = [AttrSpec::string("gene_name"), AttrSpec::list("tag"), AttrSpec::list("Parent")];
    let mut b = GxfBuilder::new(Flavor::Gff3, t.contigs(), &keys, 64).unwrap();
    t.scan_lines(&src, "chr1", 497_000, 498_000, 0, usize::MAX, |line, _| b.push(line)).unwrap();
    let batch = b.finish().unwrap();
    assert_eq!(batch.num_rows(), 1);
    assert_eq!(batch.column_by_name("start").unwrap().as_primitive::<Int64Type>().value(0), 497_209, "1-based 497210");
    assert_eq!(batch.column_by_name("end").unwrap().as_primitive::<Int64Type>().value(0), 497_299);
    assert_eq!(batch.column_by_name("type").unwrap().as_string::<i32>().value(0), "exon");
    assert_eq!(batch.column_by_name("id").unwrap().as_string::<i32>().value(0), "exon:ENST00000641916.1:4");
    let parents = batch.column_by_name("parent_ids").unwrap().as_list::<i32>().value(0);
    assert_eq!(parents.as_string::<i32>().value(0), "ENST00000641916.1");
    let strand = batch.column_by_name("strand").unwrap().as_dictionary::<Int8Type>();
    assert_eq!(strand.values().as_string::<i32>().value(strand.keys().value(0) as usize), "-");
    let attrs = batch.column_by_name("attributes").unwrap().as_struct();
    assert_eq!(attrs.column_by_name("gene_name").unwrap().as_string::<i32>().value(0), "ENSG00000290385");
    assert!(attrs.column_by_name("tag").unwrap().is_null(0), "no tag attribute on this row");
    // The catch-all holds what no other column holds: not the
    // declared keys, not the hoisted ID and Parent.
    let pairs = batch.column_by_name("attributes_other").unwrap().as_list::<i32>().value(0);
    let keys = pairs.as_struct().column_by_name("key").unwrap().as_string::<i32>();
    let names: Vec<&str> = (0..pairs.len()).map(|i| keys.value(i)).collect();
    assert!(!names.is_empty() && names.len() < 12, "{names:?}");
    assert!(!names.iter().any(|k| matches!(*k, "ID" | "Parent" | "gene_name" | "tag")), "{names:?}");
}

#[test]
fn gtf_region_derives_hierarchy() {
    let bgz = include_bytes!("../../../fixtures/sample.sorted.gtf.gz");
    let t = TabixTable::from_index_bytes(include_bytes!("../../../fixtures/sample.sorted.gtf.gz.tbi")).unwrap();
    let chrom = t.contigs()[0].clone();
    let plan = t.plan(&chrom, 0, 300_000_000).unwrap();
    let src = fetch(bgz, &plan);
    let mut b = GxfBuilder::new(Flavor::Gtf, t.contigs(), &[AttrSpec::string("gene_id")], 64).unwrap();
    t.scan_lines(&src, &chrom, 0, 300_000_000, 0, usize::MAX, |line, _| b.push(line)).unwrap();
    let batch = b.finish().unwrap();
    assert!(batch.num_rows() > 0);
    let kinds = batch.column_by_name("type").unwrap().as_string::<i32>();
    let ids = batch.column_by_name("id").unwrap().as_string::<i32>();
    let parents = batch.column_by_name("parent_ids").unwrap().as_list::<i32>();
    for i in 0..batch.num_rows() {
        match kinds.value(i) {
            "gene" => assert!(!ids.is_null(i) && parents.value(i).is_empty()),
            "transcript" => assert!(!ids.is_null(i) && parents.value(i).len() == 1),
            _ => assert!(ids.is_null(i) && parents.value(i).len() == 1),
        }
    }
}

#[test]
fn fasta_slice() {
    let fa = include_bytes!("../../../fixtures/sample-ref.fa");
    let t = FastaTable::open(include_bytes!("../../../fixtures/sample-ref.fa.fai")).unwrap();
    assert_eq!(t.contigs()[0], ("chr1".to_string(), Some(45)));
    let (s, e) = t.plan("chr1", 2, 10).unwrap();
    let src = fetch(fa, &[(s, e)]);
    let batch = t.scan_source(&src, "chr1", 2, 10, Strand::Forward).unwrap();
    assert_eq!(batch.column_by_name("sequence").unwrap().as_string::<i64>().value(0), "GTACGTAC");
    // Spanning a line break (line width 40 + newline) and past the contig
    // end (40): the row reports the zone as given, padded with `N`.
    let (s, e) = t.plan("chr2", 38, 100).unwrap();
    let batch = t.scan_source(&fetch(fa, &[(s, e)]), "chr2", 38, 100, Strand::Forward).unwrap();
    assert_eq!(batch.column_by_name("end").unwrap().as_primitive::<Int64Type>().value(0), 100);
    let seq = batch.column_by_name("sequence").unwrap().as_string::<i64>().value(0);
    assert_eq!(seq.len(), 62);
    assert!(seq[2..].bytes().all(|b| b == b'N') && !seq[..2].contains('N'), "{seq}");
}

/// The SAM fixture's header declares `chr2`, which has no records and so
/// is absent from its index. A query on it reads nothing; a contig neither
/// declares is an error.
#[test]
fn sam_declared_contig_the_index_lacks_has_no_records() {
    use oxbow::bam::BamOptions;
    use oxbow::options::Region;
    use oxbow::sam::SamTable;
    use oxbow::scan::{ScanOptions, Step};
    let sam = include_bytes!("../../../fixtures/sample.sam.gz");
    let t = SamTable::open(sam, Some(include_bytes!("../../../fixtures/sample.sam.gz.tbi")), BamOptions::default()).unwrap();
    assert!(t.contigs().iter().any(|(n, _)| n == "chr2"));
    assert!(!t.tabix().unwrap().contigs().iter().any(|n| n == "chr2"));

    let region = Region::locus("chr2", 0, 1_000_000);
    let mut s = t.scan(&region, &ScanOptions::default()).unwrap();
    assert!(matches!(s.step().unwrap(), Step::Done));
    assert_eq!(s.take().iter().map(|b| b.num_rows()).sum::<usize>(), 0);
    assert_eq!(t.estimate_bytes(&region).unwrap(), Some(0));

    let unknown = t.scan(&Region::locus("nope", 0, 1_000), &ScanOptions::default());
    assert!(unknown.is_err_and(|e| e.to_string().contains("nope")));
}
