//! Opening files through the open protocol (crate plan, step 2): every
//! fixture opened with `drive` and then `table` gives the same schema,
//! contigs and scan output as the format's constructor does today, and
//! the edges of the header loop, companions and encodings.

use std::collections::HashMap;
use std::sync::Arc;

use arrow_array::RecordBatch;
use arrow_select::concat::concat_batches;

use oxbow::bam::{BamFormat, BamOpened, BamOptions, BamTable};
use oxbow::bbi::{self, BbiFile, BbiOpened, BbiOptions};
use oxbow::bcf::{BcfFormat, BcfTable};
use oxbow::fasta::{FastaFormat, FastaOptions, FastaTable, SliceOptions, Strand};
use oxbow::fastq::{FastqFormat, FastqOptions, FastqTable};
use oxbow::bed::{BedOptions, BedTable};
use oxbow::generic::{GenericOptions, GenericTable};
use oxbow::gxf::{Flavor, GxfOptions, GxfTable};
use oxbow::lines::{self, LinesOpened};
use oxbow::vcf::{VcfFormat, VcfOpened, VcfOptions, VcfTable};
use oxbow::cram::{CramFormat, CramTable};
use oxbow::open::{Absence, Format, Object, Opened, Range, Receive, Request, Role, drive};
use oxbow::options::{Region, Table};
use oxbow::sam::{SamFormat, SamTable};
use oxbow::scan::{ScanOptions, drive as drive_scan};

fn fixture(name: &str) -> Vec<u8> {
    std::fs::read(format!("{}/../../fixtures/{name}", env!("CARGO_MANIFEST_DIR"))).unwrap()
}

/// A host over files in memory: the main file and its companions by role.
/// It answers each request in one piece and reports each object's size,
/// or `absent` for a companion it does not have.
#[derive(Clone, Default)]
struct Files {
    main: Vec<u8>,
    companions: HashMap<Role, Vec<u8>>,
    /// Report ends with `eof` rather than `size`.
    eof_only: bool,
    /// Every request, in order.
    log: Vec<Request>,
}

impl Files {
    fn new(main: Vec<u8>) -> Self {
        Self { main, ..Self::default() }
    }

    fn with(mut self, role: Role, bytes: Vec<u8>) -> Self {
        self.companions.insert(role, bytes);
        self
    }

    fn fetch(&mut self, r: &Request, rx: &mut dyn Receive) -> oxbow::Result<()> {
        self.log.push(r.clone());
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
        if self.eof_only {
            let asked = match r.range {
                Range::Whole => u64::MAX,
                Range::Span(_, e) => e,
            };
            if e < asked {
                rx.eof(&r.object, e);
            }
        } else {
            rx.size(&r.object, len);
        }
        Ok(())
    }

    fn open(&mut self, format: &dyn Format) -> oxbow::Result<Arc<dyn Opened>> {
        drive(format.open(None)?, |r, rx| self.fetch(r, rx))
    }
}

fn read(t: &dyn Table, file: &[u8], region: &Region) -> RecordBatch {
    let mut scan = t.scan(region, &ScanOptions::default()).unwrap();
    let batches = drive_scan(scan.as_mut(), |(s, e)| Ok(file[(s as usize).min(file.len())..(e as usize).min(file.len())].to_vec())).unwrap();
    concat_batches(scan.schema(), &batches).unwrap()
}

/// The table from the opening against the constructor's: schema, contigs,
/// and the scan of `region`.
fn same(what: &str, opened: &dyn Table, built: &dyn Table, file: &[u8], region: &Region) {
    assert_eq!(opened.schema(), built.schema(), "{what}: schema");
    assert_eq!(opened.contigs(), built.contigs(), "{what}: contigs");
    assert_eq!(read(opened, file, region), read(built, file, region), "{what}: {region:?}");
}

#[test]
fn bam_sam_and_cram_open_as_their_constructors_do() {
    let bam = fixture("sample.bam");
    let bai = fixture("sample.bam.bai");
    let mut files = Files::new(bam.clone()).with(Role::Index, bai.clone());
    let opened = files.open(&BamFormat).unwrap();
    assert_eq!(files.log.len(), 2, "the header and the index in one round: {:?}", files.log);
    let built = BamTable::open(&bam, Some(&bai), BamOptions::default()).unwrap();
    let t = opened.table("").unwrap();
    let (chrom, len) = built.contigs()[0].clone();
    same("bam", t.as_ref(), &built, &bam, &Region::All);
    same("bam, a locus", t.as_ref(), &built, &bam, &Region::locus(&chrom, 0, len.unwrap() as i64));
    assert_eq!(opened.info()["companions"]["index"], "found");
    assert_eq!(opened.size(), Some(bam.len() as u64));

    // Options declare the table; two tables share the parsed parts.
    let opts = r#"{"tags": [["NM", "i"]], "coords": "11"}"#;
    let built = BamTable::open(&bam, Some(&bai), serde_json::from_str(opts).unwrap()).unwrap();
    same("bam with tags", opened.table(opts).unwrap().as_ref(), &built, &bam, &Region::All);
    let o = opened.as_any().downcast_ref::<BamOpened>().unwrap();
    let (a, b) = (o.bam_table(BamOptions::default()).unwrap(), o.bam_table(serde_json::from_str(opts).unwrap()).unwrap());
    assert!(a.inner().shares_parts(b.inner()) && a.inner().shares_parts(o.base()));

    let sam = fixture("sample.sam.gz");
    let tbi = fixture("sample.sam.gz.tbi");
    let opened = Files::new(sam.clone()).with(Role::Index, tbi.clone()).open(&SamFormat).unwrap();
    let built = SamTable::open(&sam, Some(&tbi), BamOptions::default()).unwrap();
    same("sam", opened.table("").unwrap().as_ref(), &built, &sam, &Region::All);

    for name in ["reads.cram", "reads-embed.cram"] {
        let cram = fixture(&format!("cram/{name}"));
        let crai = fixture(&format!("cram/{name}.crai"));
        let opened = Files::new(cram.clone()).with(Role::Index, crai.clone()).open(&CramFormat).unwrap();
        let built = CramTable::open(&cram, Some(&crai), BamOptions::default()).unwrap();
        let t = opened.table("").unwrap();
        assert_eq!(t.schema(), built.schema(), "{name}");
        assert_eq!(t.contigs(), built.contigs(), "{name}");
        if name == "reads-embed.cram" {
            same(name, t.as_ref(), &built, &cram, &Region::All);
        }
    }
}

#[test]
fn without_an_index_and_with_ends_from_eof() {
    let bam = fixture("sample.bam");
    let mut files = Files::new(bam.clone());
    files.eof_only = true;
    let opened = files.open(&BamFormat).unwrap();
    assert_eq!(opened.info()["companions"]["index"], "absent");
    let built = BamTable::open(&bam, None, BamOptions::default()).unwrap();
    same("bam without an index", opened.table("").unwrap().as_ref(), &built, &bam, &Region::All);
}

#[test]
fn vcf_and_bcf_open_as_their_constructors_do() {
    for name in ["sample.vcf.gz", "other.vcf.gz"] {
        let vcf = fixture(name);
        let tbi = fixture(&format!("{name}.tbi"));
        let opened = Files::new(vcf.clone()).with(Role::Index, tbi.clone()).open(&VcfFormat).unwrap();
        let built = VcfTable::open(&vcf, Some(&tbi), VcfOptions::default()).unwrap();
        let t = opened.table("").unwrap();
        same(name, t.as_ref(), &built, &vcf, &Region::All);
        let chrom = built.contigs()[0].0.clone();
        same(name, t.as_ref(), &built, &vcf, &Region::locus(&chrom, 0, 1 << 29));
        let opts = r#"{"samples": "*", "info_other": "*"}"#;
        let built = VcfTable::open(&vcf, Some(&tbi), serde_json::from_str(opts).unwrap()).unwrap();
        same(name, opened.table(opts).unwrap().as_ref(), &built, &vcf, &Region::All);
        let o = opened.as_any().downcast_ref::<VcfOpened>().unwrap();
        let a = o.vcf_table(VcfOptions::default()).unwrap();
        assert!(a.shares_header(&o.vcf_table(serde_json::from_str(opts).unwrap()).unwrap()));
    }

    let bcf = fixture("sample.bcf");
    let csi = fixture("sample.bcf.csi");
    let opened = Files::new(bcf.clone()).with(Role::Index, csi.clone()).open(&BcfFormat).unwrap();
    let built = BcfTable::open(&bcf, Some(&csi), VcfOptions::default()).unwrap();
    same("bcf", opened.table("").unwrap().as_ref(), &built, &bcf, &Region::All);
}

#[test]
fn bed_gff_gtf_and_tabix_open_as_their_constructors_do() {
    let bed = fixture("sample.bed.gz");
    let tbi = fixture("sample.bed.gz.tbi");
    let opened = Files::new(bed.clone()).with(Role::Index, tbi.clone()).open(&lines::BED).unwrap();
    let built = BedTable::open(Some(&tbi), BedOptions::default()).unwrap();
    let t = opened.table("").unwrap();
    same("bed", t.as_ref(), &built, &bed, &Region::All);
    same("bed, a locus", t.as_ref(), &built, &bed, &Region::locus(&built.contigs()[0].0, 0, 1 << 29));
    assert_eq!(opened.info()["encoding"], "bgzf");
    let built = GenericTable::open(Some(&tbi), GenericOptions::default()).unwrap();
    let opened = Files::new(bed.clone()).with(Role::Index, tbi.clone()).open(&lines::TABIX).unwrap();
    same("tabix", opened.table("").unwrap().as_ref(), &built, &bed, &Region::All);

    for (name, flavor, format) in [("sample.sorted.gff.gz", Flavor::Gff3, &lines::GFF), ("sample.sorted.gtf.gz", Flavor::Gtf, &lines::GTF)] {
        let file = fixture(name);
        let tbi = fixture(&format!("{name}.tbi"));
        let opened = Files::new(file.clone()).with(Role::Index, tbi.clone()).open(format).unwrap();
        let built = GxfTable::open(Some(&tbi), flavor, GxfOptions::default()).unwrap();
        same(name, opened.table("").unwrap().as_ref(), &built, &file, &Region::All);
    }
}

fn gunzip(bytes: &[u8]) -> Vec<u8> {
    use std::io::Read;
    let mut out = Vec::new();
    flate2::read::MultiGzDecoder::new(bytes).read_to_end(&mut out).unwrap();
    out
}

fn gzip(bytes: &[u8]) -> Vec<u8> {
    use std::io::Write;
    let mut w = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    w.write_all(bytes).unwrap();
    w.finish().unwrap()
}

#[test]
fn the_encoding_decides_what_the_opening_keeps() {
    let bed = fixture("sample.bed.gz");
    let tbi = fixture("sample.bed.gz.tbi");
    let built = BedTable::open(None, BedOptions::default()).unwrap();
    let expected = read(&built, &bed, &Region::All);

    // Plain: an index beside it is not used.
    let plain = gunzip(&bed);
    let opened = Files::new(plain.clone()).with(Role::Index, tbi.clone()).open(&lines::BED).unwrap();
    assert_eq!(opened.info()["encoding"], "plain");
    assert_eq!(opened.info()["companions"]["index"], "not used: the file is not compressed");
    assert_eq!(read(opened.table("").unwrap().as_ref(), &plain, &Region::All), expected);

    // Plain gzip: read whole without an index; an index found is an error.
    let gz = gzip(&plain);
    let opened = Files::new(gz.clone()).open(&lines::BED).unwrap();
    assert_eq!(opened.info()["encoding"], "gzip");
    assert_eq!(read(opened.table("").unwrap().as_ref(), &gz, &Region::All), expected);
    let err = Files::new(gz).with(Role::Index, tbi).open(&lines::BED).err().unwrap().to_string();
    assert!(err.contains("bgzip"), "{err}");

    // A VCF or SAM in plain gzip is read whole, like its BGZF form, and
    // a locus needs an index. As for BED, an index found is an error.
    let vcf = fixture("sample.vcf.gz");
    let sam = fixture("sample.sam.gz");
    for (name, bgzf, format) in [("vcf", &vcf, &VcfFormat as &dyn Format), ("sam", &sam, &SamFormat)] {
        let gz = gzip(&gunzip(bgzf));
        let tbi = fixture(&format!("sample.{name}.gz.tbi"));
        let err = Files::new(gz.clone()).with(Role::Index, tbi).open(format).err().unwrap().to_string();
        assert!(err.contains("bgzip"), "{err}");
        let opened = Files::new(gz.clone()).open(format).unwrap();
        assert_eq!(opened.info()["companions"]["index"], "not used: the file is not BGZF", "{name}");
        let t = opened.table("").unwrap();
        let expected = read(Files::new(bgzf.clone()).open(format).unwrap().table("").unwrap().as_ref(), bgzf, &Region::All);
        assert!(expected.num_rows() > 0, "{name}");
        assert_eq!(read(t.as_ref(), &gz, &Region::All), expected, "{name}");
        let (chrom, _) = t.contigs()[0].clone();
        assert!(t.scan(&Region::locus(&chrom, 0, 1000), &ScanOptions::default()).is_err(), "{name}");
    }

    // The header is parsed from a prefix of the decoded file: a prefix
    // that ends inside it asks for more.
    let gz = gzip(&gunzip(&vcf));
    assert!(oxbow::vcf::VcfParts::parse(&gz[..200]).err().unwrap().is_unexpected_eof());
    let opened = Files::new(gz.clone()).open(&VcfFormat).unwrap();
    assert_eq!(opened.as_any().downcast_ref::<VcfOpened>().unwrap().parts().header_text.as_ref(), oxbow::vcf::header_text_from_bytes(&vcf).unwrap());

    // An empty file is plain, with no rows; a gzip header cut short is an error.
    let opened = Files::new(Vec::new()).open(&lines::BED).unwrap();
    assert_eq!(read(opened.table("").unwrap().as_ref(), &[], &Region::All).num_rows(), 0);
    assert!(Files::new(bed[..10].to_vec()).open(&lines::BED).is_err());
}

#[test]
fn gff_directives_are_a_follow_up_opening() {
    let gff = fixture("sample.sorted.gff.gz");
    let mut files = Files::new(gff.clone()).with(Role::Index, fixture("sample.sorted.gff.gz.tbi"));
    let opened = files.open(&lines::GFF).unwrap();
    let o = opened.as_any().downcast_ref::<LinesOpened>().unwrap();
    let got = drive(o.directives().unwrap(), |r, rx| files.fetch(r, rx)).unwrap();
    assert_eq!(got, oxbow::gxf::directives(&gff));

    // From plain gzip.
    let text = "##gff-version 3\n#!genome-build GRCh38\nc1\t.\tgene\t1\t2\t.\t+\t.\tID=a\n";
    let mut files = Files::new(gzip(text.as_bytes()));
    let opened = files.open(&lines::GFF).unwrap();
    let o = opened.as_any().downcast_ref::<LinesOpened>().unwrap();
    assert_eq!(drive(o.directives().unwrap(), |r, rx| files.fetch(r, rx)).unwrap(), ["##gff-version 3", "#!genome-build GRCh38"]);
}

#[test]
fn uncompressed_bam_and_bcf_are_read_whole() {
    // An uncompressed BAM or BCF is the BGZF file's decoded stream. It is
    // read whole; an index beside it is not used.
    let bam = fixture("sample.bam");
    let raw = gunzip(&bam);
    let opened = Files::new(raw.clone()).with(Role::Index, fixture("sample.bam.bai")).open(&BamFormat).unwrap();
    assert_eq!(opened.info()["companions"]["index"], "not used: the file is not BGZF");
    let t = opened.table("").unwrap();
    let built = BamTable::open(&bam, None, BamOptions::default()).unwrap();
    assert_eq!(t.schema(), built.schema());
    assert_eq!(read(t.as_ref(), &raw, &Region::All), read(&built, &bam, &Region::All));
    let (chrom, _) = t.contigs()[0].clone();
    assert!(t.scan(&Region::locus(&chrom, 0, 1000), &ScanOptions::default()).is_err());

    let bcf = fixture("sample.bcf");
    let raw = gunzip(&bcf);
    let opened = Files::new(raw.clone()).with(Role::Index, fixture("sample.bcf.csi")).open(&BcfFormat).unwrap();
    assert_eq!(opened.info()["companions"]["index"], "not used: the file is not BGZF");
    let built = BcfTable::open(&bcf, None, VcfOptions::default()).unwrap();
    let expected = read(&built, &bcf, &Region::All);
    assert!(expected.num_rows() > 0);
    assert_eq!(read(opened.table("").unwrap().as_ref(), &raw, &Region::All), expected);

    // A BAM or BCF in plain gzip is an error that says what to do.
    for (file, format) in [(&bam, &BamFormat as &dyn Format), (&bcf, &BcfFormat)] {
        let err = Files::new(gzip(&gunzip(file))).open(format).err().unwrap().to_string();
        assert!(err.contains("gzip but not BGZF"), "{err}");
    }
}

#[test]
fn bigwig_and_bigbed_open_as_their_constructors_do() {
    for (name, format, other) in [("sample.bw", &bbi::BIGWIG, &bbi::BIGBED), ("sample.bb", &bbi::BIGBED, &bbi::BIGWIG)] {
        let file = fixture(name);
        let mut files = Files::new(file.clone());
        let opened = files.open(format).unwrap();
        assert_eq!(files.log.len(), 2 + bbi::header_ranges(&file[..64]).unwrap().len() - 1, "{name}: two rounds");
        let off = bbi::data_offset(&file[..64]).unwrap() as usize;
        let built = Arc::new(BbiFile::open(&file[..off]).unwrap()).table(BbiOptions::default()).unwrap();
        let t = opened.table("").unwrap();
        let (chrom, len) = built.contigs()[0].clone();
        same(name, t.as_ref(), &built, &file, &Region::locus(&chrom, 0, len.unwrap() as i64));

        // Zoom is a table option, checked against the file's levels.
        let built = Arc::new(BbiFile::open(&file[..off]).unwrap()).zoom(0, None).unwrap();
        same(name, opened.table(r#"{"zoom": 0}"#).unwrap().as_ref(), &built, &file, &Region::locus(&chrom, 0, len.unwrap() as i64));
        assert!(opened.table(r#"{"zoom": 99}"#).is_err());
        assert!(opened.table(r#"{"zoom": 0, "coords": "11"}"#).is_err());

        // The wrong kind is an error at the table; bbi takes either.
        assert!(Files::new(file.clone()).open(other).unwrap().table("").is_err(), "{name} opened as the other kind");
        assert!(Files::new(file.clone()).open(&bbi::BBI).unwrap().table("").is_ok());

        // Zoom record counts are a follow-up opening.
        let o = opened.as_any().downcast_ref::<BbiOpened>().unwrap();
        let counts = drive(o.zoom_counts(), |r, rx| files.fetch(r, rx)).unwrap();
        assert_eq!(counts.len(), o.file().zoom_levels.len());
    }
}

#[test]
fn a_bigwig_with_its_chromosome_tree_after_the_data() {
    // pybigtools writes the chromosome tree after the data. Copy
    // sample.bw's tree (one leaf, so no offsets inside it) to the end of
    // the file and point the header at the copy.
    let file = fixture("sample.bw");
    let tree = u64::from_le_bytes(file[8..16].try_into().unwrap()) as usize;
    let data = bbi::data_offset(&file[..64]).unwrap() as usize;
    let mut moved = file.clone();
    moved[8..16].copy_from_slice(&(file.len() as u64).to_le_bytes());
    moved.extend_from_slice(&file[tree..data]);
    let opened = Files::new(moved.clone()).open(&bbi::BIGWIG).unwrap();
    let built = Arc::new(BbiFile::open(&file[..data]).unwrap()).table(BbiOptions::default()).unwrap();
    let t = opened.table("").unwrap();
    assert_eq!(t.contigs(), built.contigs());
    let (chrom, len) = built.contigs()[0].clone();
    let region = Region::locus(&chrom, 0, len.unwrap() as i64);
    assert_eq!(read(t.as_ref(), &moved, &region), read(&built, &file, &region));
}

fn slice(t: &FastaTable, file: &[u8], chrom: &str, start: i64, end: i64) -> oxbow::Result<RecordBatch> {
    let mut scan = t.slice(&Region::locus(chrom, start, end), &SliceOptions { strand: Strand::Forward }, &ScanOptions { file_size: Some(file.len() as u64), ..ScanOptions::default() })?;
    let batches = drive_scan(scan.as_mut(), |(s, e)| Ok(file[(s as usize).min(file.len())..(e as usize).min(file.len())].to_vec()))?;
    Ok(concat_batches(scan.schema(), &batches).unwrap())
}

#[test]
fn fasta_and_fastq_open_as_their_constructors_do() {
    use oxbow::fasta::FastaOpened;
    // Plain, with a .fai: one round.
    let fa = fixture("cram/ref.fa");
    let fai = fixture("cram/ref.fa.fai");
    let mut files = Files::new(fa.clone()).with(Role::Fai, fai.clone());
    let opened = files.open(&FastaFormat).unwrap();
    assert_eq!(files.log.len(), 2, "{:?}", files.log);
    let built = FastaTable::open_with(Some(&fai), FastaOptions::default()).unwrap();
    let t = opened.as_any().downcast_ref::<FastaOpened>().unwrap().fasta_table(FastaOptions::default()).unwrap();
    same("fasta", &t, &built, &fa, &Region::All);
    let chrom = built.contigs()[0].0.clone();
    assert_eq!(slice(&t, &fa, &chrom, 10, 60).unwrap(), slice(&built, &fa, &chrom, 10, 60).unwrap());

    // BGZF with .fai and .gzi: the .gzi in a second round, and slices.
    let gz = fixture("cram/ref.fa.gz");
    let (gfai, gzi) = (fixture("cram/ref.fa.gz.fai"), fixture("cram/ref.fa.gz.gzi"));
    let mut files = Files::new(gz.clone()).with(Role::Fai, gfai.clone()).with(Role::Gzi, gzi.clone());
    let opened = files.open(&FastaFormat).unwrap();
    assert_eq!(files.log.len(), 3, "{:?}", files.log);
    let t = opened.as_any().downcast_ref::<FastaOpened>().unwrap().fasta_table(FastaOptions::default()).unwrap();
    assert_eq!(slice(&t, &gz, &chrom, 10, 60).unwrap(), slice(&built, &fa, &chrom, 10, 60).unwrap());

    // BGZF without its .gzi: read whole, but a slice says what is missing.
    let opened = Files::new(gz.clone()).with(Role::Fai, gfai.clone()).open(&FastaFormat).unwrap();
    assert_eq!(opened.info()["companions"]["gzi"], "absent");
    let t = opened.as_any().downcast_ref::<FastaOpened>().unwrap().fasta_table(FastaOptions::default()).unwrap();
    assert!(slice(&t, &gz, &chrom, 10, 60).unwrap_err().to_string().contains(".gzi"));
    // The .gzi is named before the contig is looked up, and as the argument
    // that supplies it.
    let err = slice(&t, &gz, "nope", 10, 60).unwrap_err().to_string();
    assert!(err.contains(".gzi") && err.ends_with("pass it as gzi"), "{err}");
    assert_eq!(read(&t, &gz, &Region::All), read(&built, &fa, &Region::All));

    // FASTQ: plain and gzip.
    for name in ["sample.fastq", "sample.fastq.gz"] {
        let fq = fixture(name);
        let opened = Files::new(fq.clone()).open(&FastqFormat).unwrap();
        same(name, opened.table("").unwrap().as_ref(), &FastqTable::open(FastqOptions::default()).unwrap(), &fq, &Region::All);
    }
}

#[test]
fn the_registry_lists_every_format_by_name_and_alias() {
    let r = oxbow::registry();
    let names: Vec<&str> = r.iter().map(|f| f.name()).collect();
    assert_eq!(names, ["bam", "sam", "cram", "vcf", "bcf", "bed", "gff", "gtf", "tabix", "bigwig", "bigbed", "bbi", "fasta", "fastq"]);
    assert_eq!(r.by_name("gff3").unwrap().name(), "gff");
    assert_eq!(r.by_name("generic").unwrap().name(), "tabix");
    // A format found by name opens its file.
    let opened = Files::new(fixture("sample.vcf.gz")).with(Role::Index, fixture("sample.vcf.gz.tbi")).open(r.by_name("vcf").unwrap()).unwrap();
    assert_eq!(opened.format(), "vcf");
}

#[test]
fn companion_names_in_the_order_a_host_tries_them() {
    use oxbow::open::candidates;
    let r = oxbow::registry();
    let spec = |f: &str| r.by_name(f).unwrap().companions()[0];
    assert_eq!(candidates("dir/x.bam", &spec("bam")), ["dir/x.bam.bai", "dir/x.bam.csi", "dir/x.bai", "dir/x.csi"]);
    assert_eq!(candidates("x.cram", &spec("cram")), ["x.cram.crai", "x.crai"]);
    assert_eq!(candidates("x.vcf.gz", &spec("vcf")), ["x.vcf.gz.tbi", "x.vcf.gz.csi"]);
    assert_eq!(candidates("https://h/x.bam?download=1", &spec("bam"))[2], "https://h/x.bai?download=1");
    assert!(candidates("https://h/x.bam?X-Amz-Signature=abc", &spec("bam")).is_empty(), "a signed URL");
    // A BAM whose name has no .bam ending tries only the appended names.
    assert_eq!(candidates("reads", &spec("bam")), ["reads.bai", "reads.csi"]);
    let fasta = r.by_name("fasta").unwrap().companions();
    assert_eq!((candidates("r.fa", &fasta[0]), candidates("r.fa", &fasta[1])), (vec!["r.fa.fai".to_string()], vec!["r.fa.gzi".to_string()]));
}

#[test]
fn a_local_path_keeps_a_question_mark_or_hash_in_its_companion_names() {
    use oxbow::open::{candidates, path_candidates};
    let r = oxbow::registry();
    let bam = r.by_name("bam").unwrap().companions()[0];
    // Read as a URL, the name is cut at the query or fragment.
    assert_eq!(candidates("/x/a?b.bam", &bam), ["/x/a.bai?b.bam", "/x/a.csi?b.bam"]);
    assert_eq!(path_candidates("/x/a?b.bam", &bam), ["/x/a?b.bam.bai", "/x/a?b.bam.csi", "/x/a?b.bai", "/x/a?b.csi"]);
    assert_eq!(path_candidates("/x/c#d.bam", &bam), ["/x/c#d.bam.bai", "/x/c#d.bam.csi", "/x/c#d.bai", "/x/c#d.csi"]);
    // A local name that looks signed is still only a name.
    assert_eq!(path_candidates("/x/e?sig=1.bam", &bam)[0], "/x/e?sig=1.bam.bai");
    assert_eq!(path_candidates("dir/x.bam", &bam), candidates("dir/x.bam", &bam));
}

/// A plain SAM: `header_bytes` of `@CO` lines, then `records` copies of a
/// record line.
fn sam_text(header_bytes: usize, records: usize) -> Vec<u8> {
    let mut out = b"@HD\tVN:1.6\n@SQ\tSN:c1\tLN:1000\n".to_vec();
    while out.len() < header_bytes {
        let pad = (header_bytes - out.len()).saturating_sub(5).clamp(1, 200);
        out.extend_from_slice(b"@CO\t");
        out.extend(std::iter::repeat_n(b'x', pad));
        out.push(b'\n');
    }
    out.truncate(header_bytes);
    if let Some(last) = out.last_mut() {
        *last = b'\n';
    }
    for _ in 0..records {
        out.extend_from_slice(b"r1\t0\tc1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n");
    }
    out
}

#[test]
fn the_header_loop_reads_only_the_new_bytes() {
    // A header past the first read: a second round for the next bytes only.
    let sam = sam_text(100_000, 3);
    for eof_only in [false, true] {
        let mut files = Files::new(sam.clone());
        files.eof_only = eof_only;
        let opened = files.open(&SamFormat).unwrap();
        let main: Vec<_> = files.log.iter().filter(|r| r.object == Object::Main).map(|r| r.range).collect();
        assert_eq!(main, [Range::Span(0, 65_536), Range::Span(65_536, 262_144)], "eof_only {eof_only}");
        let built = SamTable::open(&sam, None, BamOptions::default()).unwrap();
        same("a long SAM header", opened.table("").unwrap().as_ref(), &built, &sam, &Region::All);
    }

    // A file of header lines only, exactly as long as the first read. With
    // sizes it is whole after one round; with ends only, the second read
    // finds the end.
    let sam = sam_text(65_536, 0);
    assert_eq!(sam.len(), 65_536);
    for (eof_only, reads) in [(false, 1), (true, 2)] {
        let mut files = Files::new(sam.clone());
        files.eof_only = eof_only;
        let opened = files.open(&SamFormat).unwrap();
        assert_eq!(files.log.iter().filter(|r| r.object == Object::Main).count(), reads, "eof_only {eof_only}");
        assert_eq!(read(opened.table("").unwrap().as_ref(), &sam, &Region::All).num_rows(), 0);
    }
}

#[test]
fn one_opened_file_serves_several_threads() {
    let bam = Arc::new(fixture("sample.bam"));
    let opened = Files::new((*bam).clone()).with(Role::Index, fixture("sample.bam.bai")).open(&BamFormat).unwrap();
    let expected = read(opened.table("").unwrap().as_ref(), &bam, &Region::All);
    let threads: Vec<_> = (0..4)
        .map(|_| {
            let (opened, bam) = (opened.clone(), bam.clone());
            std::thread::spawn(move || read(opened.table("").unwrap().as_ref(), &bam, &Region::All))
        })
        .collect();
    for t in threads {
        assert_eq!(t.join().unwrap(), expected);
    }
}

/// A file that ends inside its header is bad data, not a request for more
/// bytes: the opening fails with `InvalidData`.
#[test]
fn a_file_that_ends_inside_its_header_is_invalid_data() {
    let bam = fixture("sample.bam");
    let cases: [(&str, Vec<u8>, &dyn Format); 4] = [
        ("an empty VCF", Vec::new(), &VcfFormat),
        ("a VCF of meta lines only", b"##fileformat=VCFv4.2\n".to_vec(), &VcfFormat),
        ("a BAM cut inside its header", bam[..40].to_vec(), &BamFormat),
        ("an empty BAM", Vec::new(), &BamFormat),
    ];
    for (what, bytes, format) in cases {
        let err = match Files::new(bytes).open(format) {
            Ok(_) => panic!("{what}: opened"),
            Err(e) => e,
        };
        assert!(matches!(err, oxbow::Error::InvalidData(_)), "{what}: {err}");
        assert!(!err.is_unexpected_eof(), "{what}: {err}");
    }
    let err = Files::new(Vec::new()).open(&VcfFormat).err().unwrap();
    assert!(err.to_string().contains("#CHROM"), "{err}");
}
