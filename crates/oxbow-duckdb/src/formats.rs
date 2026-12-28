//! The formats: each one's table function name and parameters, and how
//! bind opens it: the format from oxbow's registry, opened through the
//! open protocol over DuckDB's file system.

use duckdb_neo::Result;
use duckdb_neo::connection::Context;
use duckdb_neo::error::DuckDBError;
use oxbow::open::{Absence, Object, Range, Receive, Request, Role, candidates, drive, path_candidates};

use crate::{cache, fail};
use crate::io;
use crate::source::Source;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    Bam,
    Sam,
    Cram,
    Vcf,
    Bcf,
    Bed,
    Gff,
    Gtf,
    Tabix,
    BigWig,
    BigBed,
    Fasta,
    Fastq,
}

pub const ALL: [Kind; 13] = [Kind::Bam, Kind::Sam, Kind::Cram, Kind::Vcf, Kind::Bcf, Kind::Bed, Kind::Gff, Kind::Gtf, Kind::Tabix, Kind::BigWig, Kind::BigBed, Kind::Fasta, Kind::Fastq];

/// A named parameter beyond `path`, `options`, `batch_size` and
/// `min_partition_bytes`, which every function takes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Extra {
    Index,
    Gzi,
    Zoom,
}

impl Kind {
    /// The format's name in oxbow's registry.
    fn format(self) -> &'static str {
        match self {
            Kind::Bam => "bam",
            Kind::Sam => "sam",
            Kind::Cram => "cram",
            Kind::Vcf => "vcf",
            Kind::Bcf => "bcf",
            Kind::Bed => "bed",
            Kind::Gff => "gff",
            Kind::Gtf => "gtf",
            Kind::Tabix => "tabix",
            Kind::BigWig => "bigwig",
            Kind::BigBed => "bigbed",
            Kind::Fasta => "fasta",
            Kind::Fastq => "fastq",
        }
    }

    pub fn function(self) -> &'static str {
        match self {
            Kind::Bam => "read_bam",
            Kind::Sam => "read_sam",
            Kind::Cram => "read_cram",
            Kind::Vcf => "read_vcf",
            Kind::Bcf => "read_bcf",
            Kind::Bed => "read_bed",
            Kind::Gff => "read_gff",
            Kind::Gtf => "read_gtf",
            Kind::Tabix => "read_tabix",
            Kind::BigWig => "read_bigwig",
            Kind::BigBed => "read_bigbed",
            Kind::Fasta => "read_fasta",
            Kind::Fastq => "read_fastq",
        }
    }

    pub fn extras(self) -> &'static [Extra] {
        match self {
            Kind::BigWig | Kind::BigBed => &[Extra::Zoom],
            Kind::Fasta => &[Extra::Index, Extra::Gzi],
            Kind::Fastq => &[],
            _ => &[Extra::Index],
        }
    }

    pub fn description(self) -> &'static str {
        match self {
            Kind::Bam => "The records of a BAM file, with its BAI or CSI index (path.bai or path.csi unless index := says otherwise).",
            Kind::Sam => "The records of a SAM file, plain, gzipped or bgzipped, with a bgzipped file's tabix or CSI index.",
            Kind::Cram => "The records of a CRAM file that embeds its reference or needs none, with its CRAI index; an external reference cannot be given yet.",
            Kind::Vcf => "The records of a VCF file, with its tabix or CSI index (path.tbi or path.csi unless index := says otherwise).",
            Kind::Bcf => "The records of a BCF file, with its CSI index (path.csi unless index := says otherwise).",
            Kind::Bed => "The records of a BED file, with its tabix or CSI index.",
            Kind::Gff => "The records of a GFF3 file, with its tabix or CSI index.",
            Kind::Gtf => "The records of a GTF file, with its tabix or CSI index.",
            Kind::Tabix => "The records of any tab-delimited file of loci with a tabix or CSI index; options names its columns.",
            Kind::BigWig => "The signal runs of a bigWig file, or with zoom := i the summaries of its zoom level i.",
            Kind::BigBed => "The intervals of a bigBed file, or with zoom := i the summaries of its zoom level i.",
            Kind::Fasta => "The records of a FASTA file, one row per sequence; with its .fai (and a bgzipped file's .gzi), a scan is split by record.",
            Kind::Fastq => "The records of a FASTQ file, plain or gzipped.",
        }
    }

    pub fn example(self) -> &'static str {
        match self {
            Kind::Bam => "SELECT count(*) FROM read_bam('x.bam') WHERE chrom = 'chr1' AND start < 1000000 AND \"end\" > 0",
            Kind::Sam => "SELECT count(*) FROM read_sam('x.sam.gz') WHERE chrom = 'chr1'",
            Kind::Cram => "SELECT count(*) FROM read_cram('x.cram') WHERE chrom = 'chr1'",
            Kind::Vcf => "SELECT chrom, pos, ref, alt FROM read_vcf('x.vcf.gz') WHERE chrom = 'chr1' AND start < 1000000",
            Kind::Bcf => "SELECT count(*) FROM read_bcf('x.bcf') WHERE chrom = 'chr1'",
            Kind::Bed => "SELECT * FROM read_bed('x.bed.gz') WHERE chrom = 'chr1' AND start < 1000000",
            Kind::Gff => "SELECT * FROM read_gff('x.gff3.gz') WHERE chrom = 'chr1' AND start < 1000000",
            Kind::Gtf => "SELECT * FROM read_gtf('x.gtf.gz') WHERE chrom = 'chr1' AND start < 1000000",
            Kind::Tabix => "SELECT * FROM read_tabix('x.txt.gz', options := '{\"columns\": ...}')",
            Kind::BigWig => "SELECT chrom, start, \"end\", value FROM read_bigwig('x.bw') WHERE chrom = 'chr1' AND start < 1000000",
            Kind::BigBed => "SELECT * FROM read_bigbed('x.bb') WHERE chrom = 'chr1' AND start < 1000000",
            Kind::Fasta => "SELECT name, length(sequence) FROM read_fasta('x.fa')",
            Kind::Fastq => "SELECT count(*) FROM read_fastq('x.fastq.gz')",
        }
    }
}

/// What bind was given.
pub struct Arguments {
    pub path: String,
    pub options: String,
    pub index: String,
    pub gzi: String,
    pub zoom: Option<usize>,
}

/// The table options: the `options` JSON, with `zoom :=` as its `zoom`.
fn table_options(args: &Arguments) -> Result<String> {
    let Some(level) = args.zoom else { return Ok(args.options.clone()) };
    let mut json: serde_json::Value = if args.options.trim().is_empty() {
        serde_json::json!({})
    } else {
        serde_json::from_str(&args.options).map_err(|e| fail(format!("bad bbi options: {e}")))?
    };
    let map = json.as_object_mut().ok_or_else(|| fail("bad bbi options: not a JSON object"))?;
    map.insert("zoom".into(), level.into());
    Ok(json.to_string())
}

/// Where a companion is found: the argument that names it (`index :=`
/// names a FASTA's `.fai`), `'none'` to turn it off, or by default the
/// names the format derives from the file's.
fn named(args: &Arguments, role: Role) -> &str {
    match role {
        Role::Index | Role::Fai => &args.index,
        Role::Gzi => &args.gzi,
    }
}

/// A companion's bytes, or why it is absent. A named companion must be
/// read; derived names are each read directly, and a missing one is
/// `NotFound`, a refused one `Denied`, any other failure an error.
fn find(context: &Context, path: &str, format: &dyn oxbow::open::Format, args: &Arguments, role: Role) -> Result<std::result::Result<Vec<u8>, Absence>> {
    match named(args, role) {
        "none" => Ok(Err(Absence::NotLooked)),
        "" => {
            let Some(spec) = format.companions().iter().find(|c| c.role == role) else { return Ok(Err(Absence::NotLooked)) };
            // A path with no scheme is a local file, whose name may hold a
            // `?` or `#`; anything else is a URL.
            let names = if path.contains("://") { candidates(path, spec) } else { path_candidates(path, spec) };
            if names.is_empty() {
                return Ok(Err(Absence::NotLooked));
            }
            let mut why = Absence::NotFound;
            for name in names {
                match io::whole(context, &name) {
                    Ok(bytes) => return Ok(Ok(bytes)),
                    Err(e) if missing(&e) => {}
                    Err(e) if e.message.contains("403") || e.message.contains("Forbidden") => why = Absence::Denied,
                    Err(e) => return Err(e),
                }
            }
            Ok(Err(why))
        }
        name => io::whole(context, name).map(Ok).map_err(|e| fail(format!("no index at {name}: {e}"))),
    }
}

/// Open the file as a table of `kind`. A file opened before, by any call,
/// is taken from the cache of opened files, and only its table is made
/// again (see [`crate::cache`]).
pub fn open(context: &Context, kind: Kind, args: &Arguments) -> Result<Source> {
    let path = args.path.as_str();
    let registry = oxbow::registry();
    let format = registry.by_name(kind.format()).ok_or_else(|| fail(format!("no format {}", kind.format())))?;
    let file = io::open(context, path)?;
    let size = file.size()?;
    let key = cache::Key { format: kind.format(), path: args.path.clone(), index: args.index.clone(), gzi: args.gzi.clone(), size };
    let entry = match cache::get(&key) {
        Some(entry) => entry,
        None => {
            let entry = cache::Entry { opened: open_file(context, format, &file, size, args)?, index: Default::default() };
            cache::put(key, entry.clone());
            entry
        }
    };
    let opened = entry.opened;
    let table = opened.table(&table_options(args)?).map_err(fail)?;
    // The opening asks for a .gzi only after a .fai, for a bgzipped file;
    // one named and never asked for would be ignored without a word.
    if kind == Kind::Fasta && !matches!(named(args, Role::Gzi), "" | "none") && opened.info()["companions"]["gzi"].is_null() {
        return Err(fail("gzi := names a .gzi, but the FASTA was opened without one: a .gzi is read only for a bgzipped FASTA with its .fai"));
    }
    Source::new(args.path.clone(), size, table, entry.index)
}

/// The file opened through the core's open protocol: its header from
/// `file`, and its companions as `args` names them.
fn open_file(context: &Context, format: &'static dyn oxbow::open::Format, file: &duckdb_neo::file::File, size: u64, args: &Arguments) -> Result<std::sync::Arc<dyn oxbow::open::Opened>> {
    let path = args.path.as_str();
    let mut found: std::collections::HashMap<Role, std::result::Result<Vec<u8>, Absence>> = std::collections::HashMap::new();
    let opening = format.open(Some(size)).map_err(fail)?;
    let opened = drive(opening, |r: &Request, rx: &mut dyn Receive| -> oxbow::Result<()> {
        match &r.object {
            Object::Main => {
                let (s, e) = match r.range {
                    Range::Whole => (0, size),
                    Range::Span(s, e) => (s, e),
                };
                if let Some(bytes) = io::range(file, size, s, e).map_err(host_error)? {
                    rx.add(&r.object, s, bytes);
                }
                rx.size(&r.object, size);
            }
            Object::Companion(role) => {
                if !found.contains_key(role) {
                    found.insert(*role, find(context, path, format, args, *role).map_err(host_error)?);
                }
                match &found[role] {
                    Ok(bytes) => {
                        rx.add(&r.object, 0, bytes.clone());
                        rx.size(&r.object, bytes.len() as u64);
                    }
                    Err(why) => rx.absent(&r.object, *why),
                }
            }
            Object::Key(_) => return Err(oxbow::Error::InvalidInput("no format here reads keys".into())),
        }
        Ok(())
    })
    .map_err(fail)?;
    Ok(opened)
}

/// Whether a read failed because the file is not there. DuckDB's code says
/// so for some file systems; a local file says it in the message (code
/// 1004, "No such file or directory"), and httpfs with a 404.
fn missing(e: &duckdb_neo::Error) -> bool {
    e.code == DuckDBError::IoFileNotFound || e.message.contains("No such file or directory") || e.message.contains("404")
}

/// A DuckDB error inside the driver, which speaks oxbow's errors.
fn host_error(e: duckdb_neo::Error) -> oxbow::Error {
    oxbow::Error::InvalidInput(e.to_string())
}
