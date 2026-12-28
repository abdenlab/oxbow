use arrow_array::Array;
use arrow_array::cast::AsArray;
use arrow_array::types::{Float32Type, Int32Type, Int64Type};
use oxbow::source::{SparseBuffer, coalesce};
use oxbow::declare::KeySpec;
use oxbow::options::Select;
use oxbow::vcf::{VcfOptions, VcfTable};

const VCF: &[u8] = include_bytes!("../../../fixtures/sample.vcf.gz");
const TBI: &[u8] = include_bytes!("../../../fixtures/sample.vcf.gz.tbi");

fn fetch(plan: &[(u64, u64)]) -> SparseBuffer {
    let mut src = SparseBuffer::new();
    for (s, e) in coalesce(plan.to_vec(), 4096) {
        let (s, e) = (s as usize, (e as usize).min(VCF.len()));
        if s < e {
            src.insert(s as u64, VCF[s..e].to_vec());
        }
    }
    src.merge_adjacent();
    src
}

fn scan(t: &VcfTable, chrom: &str, start: u64, end: u64) -> arrow_array::RecordBatch {
    let plan = t.plan(chrom, start, end).unwrap();
    let mut batches = Vec::new();
    let status = t.scan_chunks(&fetch(&plan), chrom, start, end, 0, usize::MAX, 1024, &mut batches).unwrap();
    assert!(status.done);
    assert_eq!(batches.len(), 1);
    batches.remove(0)
}

#[test]
fn fixed_columns_info_and_genotypes() {
    let t = VcfTable::open(VCF, Some(TBI), VcfOptions { info_fields: Select::Some(["AC", "AF", "DP", "culprit"].iter().map(|k| KeySpec::Named(k.to_string())).collect()), info_other: Select::All, samples: Select::All, ..VcfOptions::default() }).unwrap();
    assert_eq!(t.samples(), ["NA12878i", "NA12891", "NA12892"]);
    let b = scan(&t, "1", 60_000, 70_000);
    assert_eq!(b.num_rows(), 2);
    assert_eq!(b.column_by_name("start").unwrap().as_primitive::<Int64Type>().values(), &[65_871, 69_510]);
    assert_eq!(b.column_by_name("end").unwrap().as_primitive::<Int64Type>().values(), &[65_872, 69_511]);
    assert_eq!(b.column_by_name("ref").unwrap().as_string::<i32>().value(0), "T");
    assert_eq!(b.column_by_name("alt").unwrap().as_list::<i32>().value(0).as_string::<i32>().value(0), "G");
    assert_eq!(b.column_by_name("id").unwrap().as_list::<i32>().value(0).len(), 0, "`.` id is the empty list");
    assert!((b.column_by_name("qual").unwrap().as_primitive::<Float32Type>().value(0) - 44.18).abs() < 1e-3);
    let filter = b.column_by_name("filter").unwrap().as_list::<i32>();
    assert!(!filter.is_null(0) && filter.value(0).is_empty(), "PASS is the empty list");

    let info = b.column_by_name("info").unwrap().as_struct();
    assert_eq!(info.column_by_name("AC").unwrap().as_list::<i32>().value(0).as_primitive::<Int32Type>().values(), &[2]);
    assert!((info.column_by_name("AF").unwrap().as_list::<i32>().value(0).as_primitive::<Float32Type>().value(0) - 0.333).abs() < 1e-3);
    assert_eq!(info.column_by_name("DP").unwrap().as_primitive::<Int32Type>().values(), &[47, 39]);
    assert_eq!(info.column_by_name("culprit").unwrap().as_string::<i32>().value(0), "QD");
    let undeclared = b.column_by_name("info_other").unwrap().as_map();
    let keys = undeclared.keys().as_string::<i32>();
    let first: Vec<&str> = (undeclared.value_offsets()[0]..undeclared.value_offsets()[1]).map(|i| keys.value(i as usize)).collect();
    assert!(first.contains(&"AN") && !first.contains(&"AC"), "{first:?}");

    let g = b.column_by_name("genotypes").unwrap().as_struct();
    let ids = g.column_by_name("sample_id").unwrap().as_list::<i32>().value(0);
    assert_eq!(sample_name(&ids, 2), "NA12892");
    let gt = g.column_by_name("GT").unwrap().as_list::<i32>();
    let row0 = gt.value(0);
    let row0 = row0.as_struct();
    assert_eq!(row0.len(), 3);
    let alleles = row0.column_by_name("allele").unwrap().as_list::<i32>();
    assert_eq!(alleles.value(1).as_primitive::<Int32Type>().values(), &[0, 1], "0|1");
    let phased = row0.column_by_name("phased").unwrap().as_list::<i32>();
    assert_eq!(phased.value(1).as_boolean().values().iter().collect::<Vec<_>>(), [true, true]);
    let row1 = gt.value(1);
    let row1 = row1.as_struct();
    assert!(!row1.is_null(0) && !row1.is_null(1) && !row1.is_null(2), "./. is a struct of null alleles");
    let a1 = row1.column_by_name("allele").unwrap().as_list::<i32>();
    assert_eq!((a1.value(0).len(), a1.value(0).null_count()), (2, 2), "./. is [null, null]");
    assert_eq!(a1.value(2).as_primitive::<Int32Type>().values(), &[1, 1], "1|1");
    let ad = g.column_by_name("AD").unwrap().as_list::<i32>().value(0);
    let ad = ad.as_list::<i32>();
    assert_eq!(ad.value(0).as_primitive::<Int32Type>().values(), &[15, 0]);
    let dp = g.column_by_name("DP").unwrap().as_list::<i32>().value(1);
    assert!(dp.as_primitive::<Int32Type>().is_null(0), "trailing fields omitted for ./. are null");
    assert_eq!(dp.as_primitive::<Int32Type>().value(2), 39);
}

#[test]
fn sites_only_projection() {
    let t = VcfTable::open(VCF, Some(TBI), VcfOptions { info_fields: Select::Some(vec![]), ..VcfOptions::default() }).unwrap();
    let b = scan(&t, "1", 0, 1_000_000);
    assert_eq!(b.schema().fields().len(), 9);
    assert!(b.num_rows() >= 2);
}

const SV45: &[u8] = include_bytes!("../../../fixtures/sv-45.vcf.gz");
const SV45_TBI: &[u8] = include_bytes!("../../../fixtures/sv-45.vcf.gz.tbi");
const SV43: &[u8] = include_bytes!("../../../fixtures/sv-43.vcf.gz");
const SV43_TBI: &[u8] = include_bytes!("../../../fixtures/sv-43.vcf.gz.tbi");

/// Rule 5: `end` is the reference footprint, the largest of the REF end,
/// INFO END, POS + |SVLEN| for a deletion-like symbolic allele and
/// start + LEN over all samples for a reference block, in every version.
/// The records are the VCF 4.5 specification's own examples; htslib (pysam
/// 0.24.1) computes the same ends for both files.
#[test]
fn end_is_the_reference_footprint_in_every_version() {
    for (vcf, tbi) in [(SV45, SV45_TBI), (SV43, SV43_TBI)] {
        // `genotypes: false`: LEN still counts, because `end` is a property of the record.
        let t = VcfTable::open(vcf, Some(tbi), VcfOptions { info_fields: Select::Some(vec![]), ..VcfOptions::default() }).unwrap();
        assert!(!t.plan("chrA", 0, 1_000_000).unwrap().is_empty());
        let mut src = SparseBuffer::new();
        src.insert(0, vcf.to_vec());
        let mut batches = Vec::new();
        let status = t.scan_chunks(&src, "chrA", 0, 1_000_000, 0, usize::MAX, 1024, &mut batches).unwrap();
        assert!(status.done);
        let b = &batches[0];
        assert_eq!(b.num_rows(), 8);
        let start = b.column_by_name("start").unwrap().as_primitive::<Int64Type>();
        let end = b.column_by_name("end").unwrap().as_primitive::<Int64Type>();
        // TGC>T, T><DEL> SVLEN=2, T><DEL> END=4;SVLEN=-2, G><DUP> SVLEN=3, T><INS> SVLEN=100,
        // a breakend, G><*> LEN=14,9, G><NON_REF> END=5010.
        assert_eq!(start.values(), &[1, 1, 1, 4, 13, 19, 4369, 4999]);
        assert_eq!(end.values(), &[4, 4, 4, 8, 14, 20, 4383, 5010]);
    }
}

/// An indexed region read returns the records whose `end` column overlaps
/// the region, SVLEN and LEN included: the same records as a whole read
/// filtered by its own `start` and `end`.
#[test]
fn a_region_read_uses_the_end_column() {
    let loci = |b: &arrow_array::RecordBatch| -> Vec<(i64, i64)> {
        let start = b.column_by_name("start").unwrap().as_primitive::<Int64Type>();
        let end = b.column_by_name("end").unwrap().as_primitive::<Int64Type>();
        start.values().iter().copied().zip(end.values().iter().copied()).collect()
    };
    for (vcf, tbi) in [(SV45, SV45_TBI), (SV43, SV43_TBI)] {
        let t = VcfTable::open(vcf, Some(tbi), VcfOptions { info_fields: Select::Some(vec![]), ..VcfOptions::default() }).unwrap();
        let mut src = SparseBuffer::new();
        src.insert(0, vcf.to_vec());
        let read = |start: u64, end: u64| {
            let mut batches = Vec::new();
            assert!(t.scan_chunks(&src, "chrA", start, end, 0, usize::MAX, 1024, &mut batches).unwrap().done);
            batches.iter().flat_map(loci).collect::<Vec<_>>()
        };
        let all = read(0, 1_000_000);
        // The `<DEL>` SVLEN=2, the `<DUP>` SVLEN=3, the `<*>` block by its LEN of 14.
        for (start, end, expected) in [(2, 3, 3), (5, 8, 1), (4375, 4376, 1), (0, 10, 4), (4380, 5005, 2)] {
            let want: Vec<_> = all.iter().copied().filter(|&(s, e)| s < end as i64 && e > start as i64).collect();
            assert_eq!(want.len(), expected, "[{start}, {end})");
            assert_eq!(read(start, end), want, "[{start}, {end})");
        }
    }
}

const SV42: &[u8] = include_bytes!("../../../fixtures/sv-42.vcf.gz");
const SV42_TBI: &[u8] = include_bytes!("../../../fixtures/sv-42.vcf.gz.tbi");

/// A VCF 4.2 header that declares neither `END` nor SVLEN types both as
/// strings. The `end` column still reads them as integers, as the indexed
/// region read does, so the two agree.
#[test]
fn undeclared_end_and_svlen_are_read_as_integers() {
    let loci = |b: &arrow_array::RecordBatch| -> Vec<(i64, i64)> {
        let start = b.column_by_name("start").unwrap().as_primitive::<Int64Type>();
        let end = b.column_by_name("end").unwrap().as_primitive::<Int64Type>();
        start.values().iter().copied().zip(end.values().iter().copied()).collect()
    };
    let t = VcfTable::open(SV42, Some(SV42_TBI), VcfOptions::default()).unwrap();
    let mut src = SparseBuffer::new();
    src.insert(0, SV42.to_vec());
    let read = |start: u64, end: u64| {
        let mut batches = Vec::new();
        assert!(t.scan_chunks(&src, "chrA", start, end, 0, usize::MAX, 1024, &mut batches).unwrap().done);
        batches.iter().flat_map(loci).collect::<Vec<_>>()
    };
    let all = read(0, 1_000_000);
    assert_eq!(all, [(9, 15), (19, 30), (39, 40)]);
    for (start, end) in [(12, 13), (14, 15), (15, 16), (25, 26), (30, 39)] {
        let want: Vec<_> = all.iter().copied().filter(|&(s, e)| s < end as i64 && e > start as i64).collect();
        assert_eq!(read(start, end), want, "[{start}, {end})");
    }
}

const OTHER: &[u8] = include_bytes!("../../../fixtures/other.vcf.gz");
const OTHER_TBI: &[u8] = include_bytes!("../../../fixtures/other.vcf.gz.tbi");

/// The catch-alls: `info_other` with a bare Flag as a
/// null value and an empty map when nothing is undeclared; `genotypes.other`
/// with one map per sample.
#[test]
fn catch_alls_hold_what_no_other_column_holds() {
    let t = VcfTable::open(OTHER, Some(OTHER_TBI), VcfOptions { info_other: Select::All, samples: Select::All, format_other: Select::All, ..VcfOptions::default() }).unwrap();
    let mut src = SparseBuffer::new();
    src.insert(0, OTHER.to_vec());
    let mut batches = Vec::new();
    t.scan_chunks(&src, "chr1", 0, 100_000, 0, usize::MAX, 1024, &mut batches).unwrap();
    let b = &batches[0];
    assert_eq!(b.num_rows(), 2);
    let other = b.column_by_name("info_other").unwrap().as_map();
    assert!(!other.is_null(0) && !other.is_null(1), "never null");
    let keys = other.keys().as_string::<i32>();
    let vals = other.values().as_string::<i32>();
    let (o0, o1, o2) = (other.value_offsets()[0] as usize, other.value_offsets()[1] as usize, other.value_offsets()[2] as usize);
    let row0: Vec<(&str, Option<&str>)> = (o0..o1).map(|i| (keys.value(i), (!vals.is_null(i)).then(|| vals.value(i)))).collect();
    assert_eq!(row0, vec![("XX", Some("1e-5")), ("FLAG", None)], "raw text for a value, null for a bare key");
    assert_eq!(o2 - o1, 0, "an empty map when nothing is undeclared");
    let g = b.column_by_name("genotypes").unwrap().as_struct();
    assert_eq!(g.column_names().last().copied(), Some("other"), "the last child");
    let per_sample = g.column_by_name("other").unwrap().as_list::<i32>();
    let maps = per_sample.value(0);
    let maps = maps.as_map();
    assert_eq!(maps.len(), 2, "one map per sample");
    // A sliced map's `keys()` is the whole child array; read each sample's map through `value(i)`.
    let entries_of = |m: &arrow_array::MapArray| -> Vec<(String, String)> {
        (0..m.len())
            .flat_map(|i| {
                let e = m.value(i);
                let k = e.column(0).as_string::<i32>();
                let v = e.column(1).as_string::<i32>();
                (0..e.len()).map(|j| (k.value(j).to_string(), v.value(j).to_string())).collect::<Vec<_>>()
            })
            .collect()
    };
    assert_eq!(entries_of(maps), vec![("ZZ".to_string(), "a,b".to_string()), ("ZZ".to_string(), "z".to_string())]);
    let maps2 = per_sample.value(1);
    assert!(entries_of(maps2.as_map()).is_empty(), "no undeclared key on the second record");
    // A declared key is not in the catch-all; the declared DP is still typed.
    assert_eq!(g.column_by_name("DP").unwrap().as_list::<i32>().value(0).as_primitive::<Int32Type>().value(0), 35);
}

/// Selected samples, and keys the caller declares that the header does not.
#[test]
fn selected_samples_and_caller_typed_keys() {
    let o: VcfOptions = serde_json::from_str(r#"{"infoFields": ["DP", ["XX", "1", "Float"], ["FLAG", "0", "Flag"]], "samples": ["s2"], "genotypeFields": ["DP", ["ZZ", ".", "String"]]}"#).unwrap();
    let t = VcfTable::open(OTHER, Some(OTHER_TBI), o).unwrap();
    assert_eq!(t.samples(), ["s2"]);
    let mut src = SparseBuffer::new();
    src.insert(0, OTHER.to_vec());
    let mut batches = Vec::new();
    t.scan_chunks(&src, "chr1", 0, 100_000, 0, usize::MAX, 1024, &mut batches).unwrap();
    let b = &batches[0];
    let info = b.column_by_name("info").unwrap().as_struct();
    let xx = info.column_by_name("XX").unwrap().as_primitive::<Float32Type>();
    assert!((xx.value(0) - 1e-5).abs() < 1e-9 && xx.is_null(1), "a caller-typed float, parsed from the text");
    let flag = info.column_by_name("FLAG").unwrap().as_boolean();
    assert_eq!(flag.values().iter().collect::<Vec<_>>(), [true, false], "a caller-typed Flag: present, absent");
    let g = b.column_by_name("genotypes").unwrap().as_struct();
    let ids = g.column_by_name("sample_id").unwrap().as_list::<i32>().value(0);
    assert_eq!(ids.len(), 1, "one selected sample");
    assert_eq!(sample_name(&ids, 0), "s2");
    let dp = g.column_by_name("DP").unwrap().as_list::<i32>().value(0);
    assert!(dp.as_primitive::<Int32Type>().is_null(0), "s2's DP is `.`");
    let zz = g.column_by_name("ZZ").unwrap().as_list::<i32>().value(0);
    let zz = zz.as_list::<i32>().value(0);
    assert_eq!(zz.as_string::<i32>().value(0), "z", "a caller-typed list of strings");
    assert!(VcfTable::open(OTHER, Some(OTHER_TBI), VcfOptions { samples: Select::Some(vec!["nope".into()]), ..VcfOptions::default() }).is_err());
}

#[test]
fn a_missing_value_under_a_list_declaration_is_null() {
    // `SAVANT_CLASS=.` on the first record: present with no value, which
    // is null and not a flag.
    let t = VcfTable::open(VCF, Some(TBI), VcfOptions { info_fields: Select::Some(vec![KeySpec::Named("SAVANT_CLASS".into())]), ..VcfOptions::default() }).unwrap();
    let b = scan(&t, "1", 60_000, 70_000);
    let col = b.column_by_name("info").unwrap().as_struct().column_by_name("SAVANT_CLASS").unwrap().as_list::<i32>();
    assert!(col.is_null(0), "`.` under a list declaration is a null list");
}

/// A `sample_id` element: a key into the dictionary of names.
fn sample_name(ids: &arrow_array::ArrayRef, i: usize) -> String {
    let d = ids.as_dictionary::<arrow_array::types::Int32Type>();
    d.values().as_string::<i32>().value(d.keys().value(i) as usize).to_string()
}

#[test]
fn a_derived_table_shares_the_parsed_index() {
    let t = VcfTable::open(VCF, Some(TBI), VcfOptions::default()).unwrap();
    let opts = VcfOptions { samples: Select::All, ..Default::default() };
    let u = VcfTable::open_with_index(VCF, t.index().cloned(), opts).unwrap();
    assert!(std::sync::Arc::ptr_eq(t.index().unwrap(), u.index().unwrap()));
    assert_eq!(u.samples().len(), 3);
    assert_eq!(scan(&u, "1", 60_000, 70_000).num_rows(), scan(&t, "1", 60_000, 70_000).num_rows());

    let gff: &[u8] = include_bytes!("../../../fixtures/sample.sorted.gff.gz.tbi");
    let g = oxbow::gxf::GxfTable::open(Some(gff), oxbow::gxf::Flavor::Gff3, Default::default()).unwrap();
    let h = oxbow::gxf::GxfTable::open_with_index(g.index().cloned(), g.flavor(), Default::default()).unwrap();
    assert!(std::sync::Arc::ptr_eq(g.index().unwrap(), h.index().unwrap()));
}

/// Without its index, the table lists only the contigs the header declares,
/// and the fixture's records lie on `1`, which it does not declare. A
/// predicate on the locus then narrows the read only when it keeps no row.
#[test]
fn without_an_index_the_contig_list_is_not_complete() {
    use oxbow::locus::{Cmp, LocusPredicate, LocusSet};
    use oxbow::options::Table;
    let p = LocusPredicate::And(vec![LocusPredicate::Chrom(vec!["1".into()]), LocusPredicate::Start(Cmp::Lt, 1_000_000)]);

    let indexed = VcfTable::open(VCF, Some(TBI), VcfOptions::default()).unwrap();
    assert!(indexed.contigs_complete());
    assert!(p.loci_in(&indexed).is_some_and(|l| !l.intervals("1").is_empty()));

    let plain = VcfTable::open(VCF, None, VcfOptions::default()).unwrap();
    assert!(!plain.contigs_complete());
    assert!(!plain.contigs().iter().any(|(n, _)| n == "1"));
    assert_eq!(p.loci_in(&plain), None);
    assert_eq!(LocusPredicate::Never.loci_in(&plain), Some(LocusSet::default()));
}

/// The fixture's header declares `chr1`, but its records, and so its index,
/// are on `1`. A declared contig is a valid query that has no records; an
/// undeclared one is an error.
#[test]
fn a_declared_contig_the_index_lacks_has_no_records() {
    use oxbow::options::{Region, Table};
    use oxbow::scan::{ScanOptions, Step};
    let t = VcfTable::open(VCF, Some(TBI), VcfOptions::default()).unwrap();
    assert!(t.contigs().iter().any(|(n, _)| n == "chr1"));

    // The plan-and-chunks path, as the coordinator drives it.
    assert!(t.plan("chr1", 0, 1_000_000).unwrap().is_empty());
    assert_eq!(scan(&t, "chr1", 0, 1_000_000).num_rows(), 0);

    // The Table path.
    let region = Region::locus("chr1", 0, 1_000_000);
    let mut s = t.scan(&region, &ScanOptions::default()).unwrap();
    assert!(matches!(s.step().unwrap(), Step::Done));
    assert_eq!(s.take().iter().map(|b| b.num_rows()).sum::<usize>(), 0);
    assert_eq!(t.estimate_bytes(&region).unwrap(), Some(0));

    let unknown = t.scan(&Region::locus("nope", 0, 1_000), &ScanOptions::default());
    assert!(unknown.is_err_and(|e| e.to_string().contains("nope")));
}

#[test]
fn header_dict_keeps_order_and_layout() {
    let text = concat!(
        "##fileformat=VCFv4.3\n",
        "##source=first\n",
        "##INFO=<ID=XI,Number=A,Type=Integer,Description=\"A, \\\"quoted\\\" one\",Source=\"me\",IDX=1>\n",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
        "##FILTER=<ID=q10,Description=\"Quality below 10\">\n",
        "##ALT=<ID=DEL,Description=\"Deletion\">\n",
        "##contig=<ID=c,length=100,md5=abc,assembly=hg>\n",
        "##SAMPLE=<ID=S1,Assay=WGS>\n",
        "##reference=ref.fa\n",
        "##source=second\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n",
    );
    let header: noodles::vcf::Header = text.parse().unwrap();
    let json = serde_json::to_string(&oxbow::vcf::VcfHeaderDict(&header)).unwrap();
    let expected = concat!(
        r#"{"fileformat":"VCFv4.3","#,
        r#""contigs":{"c":{"length":100,"md5":"abc","assembly":"hg"}},"#,
        r#""infos":{"XI":{"Number":"A","Type":"Integer","Description":"A, \"quoted\" one","IDX":"1","Source":"me"}},"#,
        r#""formats":{"GT":{"Number":"1","Type":"String","Description":"Genotype"}},"#,
        r#""filters":{"q10":{"Description":"Quality below 10"}},"#,
        r#""alts":{"DEL":{"Description":"Deletion"}},"#,
        r#""samples":["S1","S2"],"#,
        r#""other":[["source","first"],["source","second"],["SAMPLE",{"ID":"S1","Assay":"WGS"}],["reference","ref.fa"]]}"#,
    );
    assert_eq!(json, expected);
}
