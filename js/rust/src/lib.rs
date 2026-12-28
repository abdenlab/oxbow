use std::sync::Arc;

use js_sys::{Array, Uint8Array};
use wasm_bindgen::prelude::*;

use oxbow::bam::{self, BamOptions};
use oxbow::bbi::{self, BbiOptions};
use oxbow::bcf;
use oxbow::cram;
use oxbow::fasta::{self, SliceOptions};
use oxbow::generic::GenericOptions;
use oxbow::sam;
use oxbow::options::{Region, Table};
use oxbow::scan::{ScanOptions, Step};
use oxbow::bed::{self, BedOptions};
use oxbow::generic;
use oxbow::gxf::{self, GxfOptions};
use oxbow::vcf::{self, VcfOptions};

fn js_err(e: oxbow::Error) -> JsError {
    JsError::new(&e.to_string())
}

/// Deserialize an options object; `undefined` and `null` are the defaults.
fn options<T: serde::de::DeserializeOwned + Default>(v: JsValue) -> Result<T, JsError> {
    if v.is_undefined() || v.is_null() {
        Ok(T::default())
    } else {
        serde_wasm_bindgen::from_value(v).map_err(|e| JsError::new(&format!("bad options: {e}")))
    }
}

/// Scan options as a JavaScript object: `{ batchSize, group, blockSize, mergeGap }`.
fn scan_options(v: JsValue) -> Result<ScanOptions, JsError> {
    let mut o: ScanOptions = options(v)?;
    o.batch_size = o.batch_size.max(1);
    o.group = o.group.max(1);
    Ok(o)
}

/// One region query in progress (the plan-and-step protocol). Call
/// `step()` for the byte ranges to fetch, `add()` each fetched block, and
/// `step()` again until it returns an empty array; then `finish()`.
#[wasm_bindgen]
pub struct Scan {
    inner: Box<dyn oxbow::scan::Scan>,
}

#[wasm_bindgen]
impl Scan {
    /// Ranges still needed, flat `[start, end, start, end, ...]`, aligned
    /// and merged; empty once every batch is produced.
    pub fn step(&mut self) -> Result<Vec<f64>, JsError> {
        Ok(match self.inner.step().map_err(js_err)? {
            Step::Need(ranges) => ranges.into_iter().flat_map(|(s, e)| [s as f64, e as f64]).collect(),
            Step::Done => Vec::new(),
        })
    }

    /// Give the scan bytes `[offset, offset + bytes.length)` of the file.
    pub fn add(&mut self, offset: f64, bytes: &[u8]) {
        self.inner.add(offset as u64, bytes.to_vec());
    }

    /// Every batch produced, as one Arrow IPC stream.
    pub fn finish(&mut self) -> Result<Vec<u8>, JsError> {
        let batches = self.inner.take();
        oxbow::to_ipc_stream(&batches, self.inner.schema()).map_err(js_err)
    }
}

/// `[name, length]` pairs; the length is `null` when the source gives none.
fn contigs_array(contigs: impl IntoIterator<Item = (String, Option<u64>)>) -> Array {
    contigs.into_iter().map(|(n, l)| Array::of2(&JsValue::from_str(&n), &l.map_or(JsValue::NULL, |l| JsValue::from_f64(l as f64)))).collect()
}

/// `Table::estimate_bytes` for `[start, end)` of `chrom`: the compressed
/// bytes the index says a scan would read, or undefined when the table
/// cannot tell without reading the file.
fn table_estimate(table: &dyn Table, chrom: &str, start: f64, end: f64) -> Result<Option<f64>, JsError> {
    Ok(table.estimate_bytes(&Region::locus(chrom, start as i64, end as i64)).map_err(js_err)?.map(|n| n as f64))
}

/// A region scan on any table: `[start, end)` of `chrom`, 0-based.
fn table_scan(table: &dyn Table, chrom: &str, start: f64, end: f64, opts: JsValue) -> Result<Scan, JsError> {
    let so = scan_options(opts)?;
    let inner = oxbow::adapt::scan_table(table, &Region::locus(chrom, start as i64, end as i64), &so).map_err(js_err)?;
    Ok(Scan { inner })
}

// ---------------------------------------------------------------- opening

use oxbow::open::{Absence, Object, Opened as CoreOpened, Opening as CoreOpening, Outcome, Range, Receive, Step as OpenStep};

/// A core error that a JS caller made, with the message alone.
fn input_err(e: oxbow::Error) -> JsError {
    JsError::new(&e.message())
}

fn object(name: &str) -> Result<Object, JsError> {
    name.parse().map_err(input_err)
}

/// A file being opened, or a follow-up opening, through the open protocol.
/// `step()` returns the requests to cover, as an array of
/// `[object, start, end]` (`start` and `end` are -1 for the whole object),
/// or `null` when it is done; the host reports with `add`, `size`, `eof`
/// and `absent` (`"not found"`, `"denied"`, `"not looked"`) and steps
/// again. `opened()` is a file's result, `result()` a follow-up's.
#[wasm_bindgen]
pub struct Opening {
    run: Option<CoreOpening<Outcome>>,
    done: Option<Outcome>,
}

impl Opening {
    fn receive(&mut self) -> Result<&mut dyn Receive, JsError> {
        Ok(self.run.as_mut().ok_or_else(|| JsError::new("the opening has finished"))?)
    }
}

#[wasm_bindgen]
impl Opening {
    pub fn step(&mut self) -> Result<JsValue, JsError> {
        let Some(run) = self.run.as_mut() else { return Ok(JsValue::NULL) };
        let need = match run.step().map_err(js_err)? {
            OpenStep::Need(r) => r,
            OpenStep::Done(t) => {
                self.done = Some(t);
                self.run = None;
                return Ok(JsValue::NULL);
            }
        };
        let out = Array::new();
        for r in need {
            let (s, e) = match r.range {
                Range::Whole => (-1.0, -1.0),
                Range::Span(s, e) => (s as f64, e as f64),
            };
            out.push(&Array::of3(&JsValue::from_str(r.object.as_str()), &JsValue::from_f64(s), &JsValue::from_f64(e)));
        }
        Ok(out.into())
    }

    pub fn add(&mut self, object: &str, offset: f64, bytes: &[u8]) -> Result<(), JsError> {
        let o = self::object(object)?;
        self.receive()?.add(&o, offset as u64, bytes.to_vec());
        Ok(())
    }

    pub fn size(&mut self, object: &str, size: f64) -> Result<(), JsError> {
        let o = self::object(object)?;
        self.receive()?.size(&o, size as u64);
        Ok(())
    }

    pub fn eof(&mut self, object: &str, at: f64) -> Result<(), JsError> {
        let o = self::object(object)?;
        self.receive()?.eof(&o, at as u64);
        Ok(())
    }

    pub fn absent(&mut self, object: &str, why: &str) -> Result<(), JsError> {
        let o = self::object(object)?;
        let why: Absence = why.parse().map_err(input_err)?;
        self.receive()?.absent(&o, why);
        Ok(())
    }

    /// The opened file, once `step()` has returned null.
    pub fn opened(&self) -> Result<Opened, JsError> {
        match &self.done {
            Some(Outcome::File(f)) => Ok(Opened { opened: f.clone() }),
            _ => Err(JsError::new("the file is not opened yet")),
        }
    }

    /// A follow-up's result: GFF directives as an array of strings, zoom
    /// counts as an array of numbers.
    pub fn result(&self) -> Result<JsValue, JsError> {
        match &self.done {
            Some(Outcome::Directives(d)) => Ok(d.iter().map(|s| JsValue::from_str(s)).collect::<Array>().into()),
            Some(Outcome::ZoomCounts(c)) => Ok(c.iter().map(|&n| JsValue::from_f64(n as f64)).collect::<Array>().into()),
            _ => Err(JsError::new("the follow-up has no result yet")),
        }
    }
}

/// Start opening a file as the format named `format` (`"bam"`, `"gff3"`,
/// ...). `size` is the file's size, when known.
#[wasm_bindgen]
pub fn open_format(format: &str, size: Option<f64>) -> Result<Opening, JsError> {
    let registry = oxbow::registry();
    let f = registry.by_name(format).ok_or_else(|| JsError::new(&format!("no format {format:?}")))?;
    Ok(Opening { run: Some(f.open(size.map(|s| s as u64)).map_err(js_err)?.map(Outcome::File)), done: None })
}

/// A file opened through the open protocol: its parsed header and index,
/// shared by every table made from it.
#[wasm_bindgen]
pub struct Opened {
    opened: Arc<dyn CoreOpened>,
}

impl Opened {
    fn get<T: 'static>(&self, what: &str) -> Result<&T, JsError> {
        self.opened.as_any().downcast_ref::<T>().ok_or_else(|| JsError::new(&format!("a {} file has no {what} table", self.opened.format())))
    }
}

#[wasm_bindgen]
impl Opened {
    pub fn format(&self) -> String {
        self.opened.format().to_string()
    }

    /// Small facts known at open, as JSON.
    pub fn info(&self) -> String {
        self.opened.info().to_string()
    }

    pub fn bam_table(&self, opts: JsValue) -> Result<BamTable, JsError> {
        let o: &bam::BamOpened = self.get("BAM")?;
        Ok(BamTable { table: o.bam_table(options::<BamOptions>(opts)?).map_err(js_err)? })
    }

    pub fn sam_table(&self, opts: JsValue) -> Result<SamTable, JsError> {
        let o: &sam::SamOpened = self.get("SAM")?;
        Ok(SamTable { table: o.sam_table(options::<BamOptions>(opts)?).map_err(js_err)? })
    }

    pub fn cram_table(&self, opts: JsValue) -> Result<CramTable, JsError> {
        let o: &cram::CramOpened = self.get("CRAM")?;
        Ok(CramTable { table: o.cram_table(options::<BamOptions>(opts)?).map_err(js_err)? })
    }

    pub fn vcf_table(&self, opts: JsValue) -> Result<VcfTable, JsError> {
        let o: &vcf::VcfOpened = self.get("VCF")?;
        Ok(VcfTable { table: o.vcf_table(options::<VcfOptions>(opts)?).map_err(js_err)? })
    }

    pub fn bcf_table(&self, opts: JsValue) -> Result<BcfTable, JsError> {
        let o: &bcf::BcfOpened = self.get("BCF")?;
        Ok(BcfTable { table: o.bcf_table(options::<VcfOptions>(opts)?).map_err(js_err)? })
    }

    pub fn bed_table(&self, opts: JsValue) -> Result<BedTable, JsError> {
        let o: &oxbow::lines::LinesOpened = self.get("BED")?;
        Ok(BedTable { table: o.bed_table(options::<BedOptions>(opts)?).map_err(js_err)? })
    }

    pub fn gxf_table(&self, opts: JsValue) -> Result<GxfTable, JsError> {
        let o: &oxbow::lines::LinesOpened = self.get("GFF/GTF")?;
        Ok(GxfTable { table: o.gxf_table(options::<GxfOptions>(opts)?).map_err(js_err)? })
    }

    pub fn generic_table(&self, opts: JsValue) -> Result<GenericTable, JsError> {
        let o: &oxbow::lines::LinesOpened = self.get("tabix")?;
        Ok(GenericTable { table: o.generic_table(options::<GenericOptions>(opts)?).map_err(js_err)? })
    }

    pub fn bbi_file(&self) -> Result<BbiFile, JsError> {
        let o: &bbi::BbiOpened = self.get("bbi")?;
        Ok(BbiFile { file: o.file().clone() })
    }

    pub fn fasta_table(&self) -> Result<FastaTable, JsError> {
        let o: &fasta::FastaOpened = self.get("FASTA")?;
        Ok(FastaTable { table: o.fasta_table(Default::default()).map_err(js_err)? })
    }

    /// The GFF3 directives before the first feature, as a follow-up opening.
    pub fn directives(&self) -> Result<Opening, JsError> {
        let o: &oxbow::lines::LinesOpened = self.get("GFF")?;
        Ok(Opening { run: Some(o.directives().map_err(js_err)?.map(Outcome::Directives)), done: None })
    }

    /// The record count of each zoom level, as a follow-up opening.
    pub fn zoom_counts(&self) -> Result<Opening, JsError> {
        let o: &bbi::BbiOpened = self.get("bbi")?;
        Ok(Opening { run: Some(o.zoom_counts().map(Outcome::ZoomCounts)), done: None })
    }
}

/// The methods every table class but CRAM's and FASTA's has: `contigs`,
/// `schema_ipc`, `scan` and `estimate_bytes`, over its `table` field. A
/// class's own methods are in an impl block of their own: doc comments
/// passed into a `macro_rules!` reach wasm-bindgen's `.d.ts` as raw
/// string literals (`r" ..."`).
macro_rules! table_methods {
    ($($class:ident),*) => {$(
        #[wasm_bindgen]
        impl $class {
            /// `[[name, length], ...]`, in the file's order.
            pub fn contigs(&self) -> Array {
                contigs_array(self.table.contigs())
            }

            /// The schema as an empty Arrow IPC stream.
            pub fn schema_ipc(&self) -> Result<Vec<u8>, JsError> {
                oxbow::schema_ipc(self.table.schema()).map_err(js_err)
            }

            pub fn scan(&self, chrom: &str, start: f64, end: f64, opts: JsValue) -> Result<Scan, JsError> {
                table_scan(&self.table, chrom, start, end, opts)
            }

            /// The compressed bytes a scan of the region would read, from the index alone.
            pub fn estimate_bytes(&self, chrom: &str, start: f64, end: f64) -> Result<Option<f64>, JsError> {
                table_estimate(&self.table, chrom, start, end)
            }
        }
    )*};
}

table_methods!(BamTable, SamTable, BbiTable, BedTable, GxfTable, VcfTable, BcfTable, GenericTable);

/// `has_index` for the tables that may be opened without an index.
macro_rules! index_methods {
    ($($class:ident),*) => {$(
        #[wasm_bindgen]
        impl $class {
            /// Whether an index is in use, so that loci are read through it.
            pub fn has_index(&self) -> bool {
                self.table.has_index()
            }
        }
    )*};
}

index_methods!(BamTable, SamTable, CramTable, BedTable, GxfTable, VcfTable, BcfTable, GenericTable);

/// A BAM opened with its index and declaration:
/// `{ tags: [[name, samType], ...] | null, tagsOther, columns, coords }`.
#[wasm_bindgen]
pub struct BamTable {
    table: bam::BamTable,
}

/// A bgzipped SAM with a tabix or CSI index, under BAM's options:
/// `{ tags, tagsOther, columns, coords }`. A SAM header declares no tags,
/// so `tags` lists them or `tagsOther` gathers them.
#[wasm_bindgen]
pub struct SamTable {
    table: sam::SamTable,
}

#[wasm_bindgen]
impl BamTable {
    /// The parsed header as JSON text, in pysam's `to_dict()` layout
    /// (`sam::SamHeaderDict`): the dict Python's `header()` gives.
    pub fn header_json(&self) -> Result<String, JsError> {
        serde_json::to_string(&sam::SamHeaderDict(self.table.header())).map_err(|e| JsError::new(&e.to_string()))
    }
}

#[wasm_bindgen]
impl SamTable {
    /// The parsed header as JSON text, in pysam's `to_dict()` layout
    /// (`sam::SamHeaderDict`): the dict Python's `header()` gives.
    pub fn header_json(&self) -> Result<String, JsError> {
        serde_json::to_string(&sam::SamHeaderDict(self.table.header())).map_err(|e| JsError::new(&e.to_string()))
    }
}

/// A CRAM with its `.crai`: `{ tags, tagsOther, columns, coords }`, as for
/// BAM. Files that store their reference, or were written without one, read
/// with no reference; a reference-based file needs the bases of the windows
/// `reference_windows` names, passed to `scan`.
#[wasm_bindgen]
pub struct CramTable {
    table: cram::CramTable,
}

#[wasm_bindgen]
impl CramTable {
    /// What this decoder gives that a BAM read would not, as JSON.
    pub fn decoding() -> String {
        serde_json::to_string(&cram::DECODING).expect("DECODING serializes")
    }

    /// The parsed header as JSON text, in pysam's `to_dict()` layout
    /// (`sam::SamHeaderDict`): the dict Python's `header()` gives.
    pub fn header_json(&self) -> Result<String, JsError> {
        serde_json::to_string(&sam::SamHeaderDict(self.table.header())).map_err(|e| JsError::new(&e.to_string()))
    }

    pub fn contigs(&self) -> Array {
        contigs_array(self.table.contigs())
    }

    pub fn schema_ipc(&self) -> Result<Vec<u8>, JsError> {
        oxbow::schema_ipc(self.table.schema()).map_err(js_err)
    }

    /// `[[contig, start, end], ...]`: the reference windows a query of
    /// `[start, end)` of `chrom` decodes, 0-based half-open.
    pub fn reference_windows(&self, chrom: &str, start: f64, end: f64) -> Result<Array, JsError> {
        let windows = self.table.reference_windows(&Region::locus(chrom, start as i64, end as i64)).map_err(js_err)?.unwrap_or_default();
        Ok(windows
            .into_iter()
            .map(|(c, s, e)| JsValue::from(Array::of3(&JsValue::from_str(&c), &JsValue::from_f64(s as f64), &JsValue::from_f64(e as f64))))
            .collect())
    }

    /// The compressed bytes of the slices the `.crai` names for the region.
    pub fn estimate_bytes(&self, chrom: &str, start: f64, end: f64) -> Result<Option<f64>, JsError> {
        table_estimate(&self.table, chrom, start, end)
    }

    /// A query of `[start, end)` of `chrom`. `reference` is undefined, or
    /// `[[contig, start, bases], ...]` with `bases` a `Uint8Array`: the
    /// windows `reference_windows` named.
    pub fn scan(&self, chrom: &str, start: f64, end: f64, opts: JsValue, reference: JsValue) -> Result<Scan, JsError> {
        let so = scan_options(opts)?;
        let mut r = cram::Reference::new();
        if !reference.is_undefined() && !reference.is_null() {
            for w in Array::from(&reference).iter() {
                let w = Array::from(&w);
                let contig = w.get(0).as_string().ok_or_else(|| JsError::new("a reference window's contig is not a string"))?;
                let start = w.get(1).as_f64().ok_or_else(|| JsError::new("a reference window's start is not a number"))? as u64;
                r.insert(&contig, start, Uint8Array::new(&w.get(2)).to_vec());
            }
        }
        let region = Region::locus(chrom, start as i64, end as i64);
        let so = so.limited();
        let inner = self.table.scan_with_reference(&region, &so, r).map_err(js_err)?;
        Ok(Scan { inner: oxbow::adapt::shape(inner, &so) })
    }
}





/// A bigWig or bigBed file: its header, chromosome tree and zoom list.
/// `table(opts)` is the base table, `zoom(k, columns)` a zoom level's.
#[wasm_bindgen]
pub struct BbiFile {
    file: Arc<bbi::BbiFile>,
}

#[wasm_bindgen]
impl BbiFile {
    /// `"bigwig"` or `"bigbed"`.
    pub fn kind(&self) -> String {
        match self.file.kind {
            bbi::Kind::BigWig => "bigwig".into(),
            bbi::Kind::BigBed => "bigbed".into(),
        }
    }

    /// `[[name, length], ...]` in chromosome-id order.
    pub fn contigs(&self) -> Array {
        contigs_array(self.file.contigs().iter().map(|(n, l)| (n.clone(), Some(*l))))
    }

    /// Reduction (bases per record) of each zoom level, in file order.
    pub fn zoom_levels(&self) -> Vec<f64> {
        self.file.zoom_levels.iter().map(|z| f64::from(z.reduction)).collect()
    }

    pub fn auto_sql(&self) -> Option<String> {
        self.file.auto_sql.clone()
    }

    /// Byte ranges holding each index's header and root node (base data
    /// first, then each zoom level), flat, for warming a cache at open.
    pub fn index_roots(&self) -> Vec<f64> {
        self.file.index_roots().into_iter().flat_map(|(s, e)| [s as f64, e as f64]).collect()
    }

    /// The zoom level for a display resolution, or -1 for base data: the
    /// coarsest whose reduction is at most `bp_per_pixel /
    /// pixels_per_record`. For bins, pass bases per bin and the minimum
    /// records per bin; it is the rule of Python's `level_for`.
    pub fn choose_zoom(&self, bp_per_pixel: f64, pixels_per_record: f64) -> i32 {
        self.file.choose_zoom(bp_per_pixel, pixels_per_record).map_or(-1, |i| i as i32)
    }

    /// `composeq:schema` of the output at `level` (-1 for base data).
    pub fn schema_name(&self, level: i32) -> String {
        self.file.schema_name((level >= 0).then_some(level as usize)).into()
    }

    /// The base table: `{ schema: "autosql" | "bedN", columns, coords }` (bigBed).
    pub fn table(&self, opts: JsValue) -> Result<BbiTable, JsError> {
        let o: BbiOptions = options(opts)?;
        Ok(BbiTable { table: self.file.table(o).map_err(js_err)? })
    }

    /// The summary table of zoom level `level`; `columns` projects it.
    pub fn zoom(&self, level: usize, columns: JsValue) -> Result<BbiTable, JsError> {
        let columns: Option<Vec<String>> = options(columns)?;
        Ok(BbiTable { table: self.file.zoom(level, columns).map_err(js_err)? })
    }
}

/// A bbi file at one level: the base table or one zoom level's summary table.
#[wasm_bindgen]
pub struct BbiTable {
    table: bbi::BbiTable,
}

#[wasm_bindgen]
impl BbiTable {
    /// -1 for base data, else the zoom level.
    pub fn level(&self) -> i32 {
        self.table.level().map_or(-1, |l| l as i32)
    }
}

/// A tabix-indexed BED: `{ schema: "bed3+", columns, coords }`.
#[wasm_bindgen]
pub struct BedTable {
    table: bed::BedTable,
}

/// A tabix-indexed GFF3 (`"gff3"`) or GTF (`"gtf"`):
/// `{ attributes: ["key" | ["key", "string" | "list"], ...] | null,
/// attributesOther, columns, coords }`.
#[wasm_bindgen]
pub struct GxfTable {
    table: gxf::GxfTable,
}

/// An indexed FASTA (`.fai`), for slices.
#[wasm_bindgen]
pub struct FastaTable {
    table: fasta::FastaTable,
}

#[wasm_bindgen]
impl FastaTable {
    pub fn contigs(&self) -> Array {
        contigs_array(self.table.contigs())
    }

    pub fn schema_ipc(&self) -> Result<Vec<u8>, JsError> {
        oxbow::schema_ipc(self.table.schema()).map_err(js_err)
    }

    /// A slice of `[start, end)` of `chrom`: `opts` is
    /// `{ strand: "+" | "-" }`. `"-"` reads the reverse complement. Past
    /// the contig, the slice is padded with `N`.
    pub fn slice(&self, chrom: &str, start: f64, end: f64, opts: JsValue) -> Result<Scan, JsError> {
        let o: SliceOptions = slice_options(opts)?;
        let inner = self.table.slice(&Region::locus(chrom, start as i64, end as i64), &o, &ScanOptions::default()).map_err(js_err)?;
        Ok(Scan { inner })
    }
}

/// A bgzip VCF with a tabix (or CSI) index:
/// `{ infoFields: "*" | [...] | null, infoOther, samples: "*" | [...] | null,
///    genotypeFields, formatOther, genotypeLayout, columns, coords }`.
#[wasm_bindgen]
pub struct VcfTable {
    table: vcf::VcfTable,
}

#[wasm_bindgen]
impl VcfTable {
    /// The parsed header as JSON text (`vcf::VcfHeaderDict`): the dict
    /// Python's `header()` gives.
    pub fn header_json(&self) -> Result<String, JsError> {
        serde_json::to_string(&vcf::VcfHeaderDict(self.table.header())).map_err(|e| JsError::new(&e.to_string()))
    }

    /// The selected samples, in output order: as listed by the caller, else in header order.
    pub fn samples(&self) -> Array {
        self.table.samples().iter().map(|n| JsValue::from_str(n)).collect()
    }
}

/// A BCF with its CSI index, under VCF's options.
#[wasm_bindgen]
pub struct BcfTable {
    table: bcf::BcfTable,
}

#[wasm_bindgen]
impl BcfTable {
    /// The parsed header as JSON text (`vcf::VcfHeaderDict`): the dict
    /// Python's `header()` gives.
    pub fn header_json(&self) -> Result<String, JsError> {
        serde_json::to_string(&vcf::VcfHeaderDict(self.table.header())).map_err(|e| JsError::new(&e.to_string()))
    }

    /// The selected samples, in output order: as listed by the caller, else in header order.
    pub fn samples(&self) -> Array {
        self.table.samples().iter().map(|n| JsValue::from_str(n)).collect()
    }
}

/// Any bgzipped, tabix-indexed text of intervals, with its columns
/// declared: `{ fields: [[name, type] | {name, type, list} | null, ...],
/// chromColumn, startColumn, endColumn, zeroBased, commentPrefix, columns,
/// coords }`. `fields[i]` names column `i + 1`, and null skips it. The
/// locus columns are 1-based, as a tabix header stores them, and come from
/// the index when not given.
#[wasm_bindgen]
pub struct GenericTable {
    table: generic::GenericTable,
}

/// An accumulator of the keys in a table's catch-all column that the file
/// does not declare (`oxbow::discover`). JavaScript scans the table with
/// the catch-all on and only its column selected, and passes each IPC
/// stream to `add_ipc`.
#[wasm_bindgen]
pub struct Discovery {
    inner: oxbow::discover::Discovery,
}

#[wasm_bindgen]
impl Discovery {
    #[wasm_bindgen(constructor)]
    pub fn new(format: &str) -> Result<Discovery, JsError> {
        Ok(Self { inner: oxbow::discover::Discovery::new(format).map_err(js_err)? })
    }

    /// The catch-all column to select, and the option that turns it on.
    #[wasm_bindgen(getter)]
    pub fn column(&self) -> String {
        self.inner.column().to_string()
    }

    /// The rows read so far.
    #[wasm_bindgen(getter)]
    pub fn rows(&self) -> f64 {
        self.inner.rows() as f64
    }

    /// Plan which records to read (`oxbow::discover::Discovery::plan`):
    /// the first `rows` records (every record when `rows` is null) of a
    /// table with `contigs` (`[[name, length|null], ...]`), or of
    /// `regions` (`[[chrom, start, end|null], ...]`) when given. `host` is
    /// `{indexed, whole, unplaced}`: what the caller can read.
    pub fn plan(&mut self, contigs: JsValue, rows: Option<f64>, host: JsValue, regions: JsValue) -> Result<(), JsError> {
        let bad = |what: &str, e: serde_wasm_bindgen::Error| JsError::new(&format!("bad {what}: {e}"));
        let contigs: Vec<(String, Option<f64>)> = serde_wasm_bindgen::from_value(contigs).map_err(|e| bad("contigs", e))?;
        let contigs: Vec<(String, Option<u64>)> = contigs.into_iter().map(|(n, l)| (n, l.map(|l| l as u64))).collect();
        let host: oxbow::discover::ProbeHost = serde_wasm_bindgen::from_value(host).map_err(|e| bad("host", e))?;
        let regions: Option<Vec<(String, f64, Option<f64>)>> = if regions.is_null() || regions.is_undefined() { None } else { Some(serde_wasm_bindgen::from_value(regions).map_err(|e| bad("regions", e))?) };
        let regions = regions.map(|r| r.into_iter().map(|(c, s, e)| (c, s as i64, e.filter(|e| e.is_finite()).map(|e| e as i64))).collect());
        if rows.is_some_and(|n| !(n >= 0.0 && n.fract() == 0.0)) {
            return Err(JsError::new("rows must be a whole number, at least 0, or null"));
        }
        self.inner.plan(&contigs, rows.map(|n| n as u64), host, regions).map_err(js_err)
    }

    /// The next read of the plan as JSON, `{"kind": "locus", chrom, start,
    /// end, limit}` (`end` null for the contig's end), `{"kind":
    /// "unplaced", limit}` or `{"kind": "all", limit}`; undefined when the
    /// plan is done.
    pub fn next_probe(&mut self) -> Result<Option<String>, JsError> {
        self.inner.next_probe().map(|p| serde_json::to_string(&p).map_err(|e| JsError::new(&e.to_string()))).transpose()
    }

    /// Read every batch of an Arrow IPC stream.
    pub fn add_ipc(&mut self, ipc: &[u8]) -> Result<(), JsError> {
        let reader = arrow_ipc::reader::StreamReader::try_new(std::io::Cursor::new(ipc), None).map_err(|e| JsError::new(&e.to_string()))?;
        for batch in reader {
            self.inner.add(&batch.map_err(|e| JsError::new(&e.to_string()))?).map_err(js_err)?;
        }
        Ok(())
    }

    /// `{"fields": [...], "conflicts": [...]}` as JSON text.
    pub fn finish(&self) -> Result<String, JsError> {
        serde_json::to_string(&self.inner.finish()).map_err(|e| JsError::new(&e.to_string()))
    }
}

/// One table from an IPC stream.
/// The schema and the batches of an IPC stream, as they are.
fn read_ipc_batches(ipc: &[u8]) -> Result<(arrow_schema::SchemaRef, Vec<arrow_array::RecordBatch>), JsError> {
    let reader = arrow_ipc::reader::StreamReader::try_new(std::io::Cursor::new(ipc), None).map_err(|e| JsError::new(&e.to_string()))?;
    let schema = reader.schema();
    let batches = reader.collect::<std::result::Result<_, _>>().map_err(|e| JsError::new(&e.to_string()))?;
    Ok((schema, batches))
}

fn read_ipc(ipc: &[u8]) -> Result<arrow_array::RecordBatch, JsError> {
    let reader = arrow_ipc::reader::StreamReader::try_new(std::io::Cursor::new(ipc), None).map_err(|e| JsError::new(&e.to_string()))?;
    let schema = reader.schema();
    let batches: Vec<arrow_array::RecordBatch> = reader.collect::<std::result::Result<_, _>>().map_err(|e| JsError::new(&e.to_string()))?;
    arrow_select::concat::concat_batches(&schema, &batches).map_err(|e| JsError::new(&e.to_string()))
}

/// The output of a kernel call and what it could not put in it:
/// input rows on a contig the request does not name, rows cut at a
/// contig's end, and rows with a null locus.
#[wasm_bindgen(getter_with_clone)]
pub struct KernelResult {
    pub ipc: Vec<u8>,
    pub unknown_contig: f64,
    pub clipped: f64,
    pub null_locus: f64,
}


/// A kernel call from JSON: `{grid, contigs, ...request}`. `grid` is a
/// `raster::GridJson`, whose zone table is `zones_ipc`; a disjoin is cut at
/// the call's own input. `contigs` is the input's contig list: a grid
/// without zones is laid on it, and a zone grid's zones are checked against
/// it, and take its lengths, so members are cut to their contig. The rest is
/// the `raster::Request`.
fn kernel(op: oxbow::raster::Op, ipc: &[u8], zones_ipc: Option<Vec<u8>>, request_json: &str) -> Result<KernelResult, JsError> {
    let (schema, batches) = read_ipc_batches(ipc)?;
    let (grid, request) = grid_and_request(request_json, zones_ipc, Some((&schema, &batches)))?;
    let (out, report) = run_operator(op, &grid, &request, schema, &batches, oxbow::raster::Strand::All)?;
    kernel_result(&out, report)
}

/// The grid and the request of a kernel call from JSON (see [`kernel`]). A
/// disjoin is cut at `defining`, the call's input.
fn grid_and_request(request_json: &str, zones_ipc: Option<Vec<u8>>, defining: Option<(&arrow_schema::SchemaRef, &[arrow_array::RecordBatch])>) -> Result<(oxbow::raster::Grid, oxbow::raster::Request), JsError> {
    use oxbow::raster::{GridJson, Request};
    let bad = |e: String| JsError::new(&format!("bad request: {e}"));
    let mut json: serde_json::Value = serde_json::from_str(request_json).map_err(|e| bad(e.to_string()))?;
    let map = json.as_object_mut().ok_or_else(|| bad("a request is an object".into()))?;
    let grid = map.remove("grid").ok_or_else(|| bad("the request needs a grid".into()))?;
    let contigs: Option<Vec<(String, Option<u64>)>> = map.remove("contigs").map(serde_json::from_value).transpose().map_err(|e| bad(format!("contigs: {e}")))?;
    let mut spec: GridJson = serde_json::from_value(grid).map_err(|e| bad(format!("grid: {e}")))?;
    let request: Request = serde_json::from_value(json).map_err(|e| bad(e.to_string()))?;
    let zones = zones_ipc.as_deref().map(read_ipc).transpose()?;
    if spec.contigs.is_none() && (zones.is_none() || spec.spec.is_none()) {
        spec.contigs = contigs.clone();
    }
    // Only a disjoin reads its input to lay the grid, so only it is
    // gathered into one batch.
    let whole = match (&spec.spec, defining) {
        (None, Some((schema, batches))) => Some(arrow_select::concat::concat_batches(schema, batches).map_err(|e| JsError::new(&e.to_string()))?),
        (None, None) => return Err(JsError::new("a disjoin grid is cut at one input; a strand pair takes a grid with zones")),
        _ => None,
    };
    let mut grid = spec.build(zones.as_ref(), whole.as_ref()).map_err(|e| js_err(oxbow::raster::kernel_error(e)))?;
    if let (Some(_), Some(c)) = (&zones, &contigs) {
        grid = grid.check_contigs(c).map_err(|e| js_err(oxbow::raster::kernel_error(e)))?;
    }
    Ok((grid, request))
}

/// One state over every zone, with the input pushed batch by batch.
fn run_operator(op: oxbow::raster::Op, grid: &oxbow::raster::Grid, request: &oxbow::raster::Request, schema: arrow_schema::SchemaRef, batches: &[arrow_array::RecordBatch], strand: oxbow::raster::Strand) -> Result<(arrow_array::RecordBatch, oxbow::raster::Report), JsError> {
    use oxbow::raster::{InputOrder, Operator};
    let k = |e| js_err(oxbow::raster::kernel_error(e));
    let o = Operator::for_strand(op, grid, request, schema, strand).map_err(k)?;
    let mut s = o.state(&grid.all_zones(), InputOrder::Unknown);
    for b in batches {
        s.push(b).map_err(k)?;
    }
    s.finish().map_err(k)?;
    Ok((s.poll().expect("a finished state has its output"), s.report()))
}

fn kernel_result(out: &arrow_array::RecordBatch, report: oxbow::raster::Report) -> Result<KernelResult, JsError> {
    let ipc = oxbow::to_ipc_stream(std::slice::from_ref(out), &out.schema()).map_err(js_err)?;
    Ok(KernelResult { ipc, unknown_contig: report.unknown_contig as f64, clipped: report.clipped as f64, null_locus: report.null_locus as f64 })
}

/// Member aggregates of an IPC stream, over the contigs
/// or the zones of `zones_ipc`, under a JSON `raster::Request`.
#[wasm_bindgen]
pub fn rasterize(ipc: &[u8], zones_ipc: Option<Vec<u8>>, request_json: &str) -> Result<KernelResult, JsError> {
    kernel(oxbow::raster::Op::Rasterize, ipc, zones_ipc, request_json)
}

/// Slice options from a JS object. They pass through JSON so that an
/// unknown key (such as the removed `oob`) is refused: serde-wasm-bindgen
/// reads only the fields a struct names, so `deny_unknown_fields` alone
/// would not see it.
fn slice_options<T: serde::de::DeserializeOwned>(opts: JsValue) -> Result<T, JsError> {
    let value: serde_json::Value = serde_wasm_bindgen::from_value(opts).map_err(|e| JsError::new(&format!("bad slice options: {e}")))?;
    serde_json::from_value(value).map_err(|e| JsError::new(&format!("bad slice options: {e}")))
}

/// Whether every one of `statistics` can be merged from summaries (a zoom
/// level), as `resample_summaries` needs. An empty list is mergeable.
#[wasm_bindgen]
pub fn mergeable(statistics: Vec<String>) -> bool {
    oxbow::raster::mergeable(&statistics)
}

/// Statistics of a raster's named value columns.
#[wasm_bindgen]
pub fn resample(ipc: &[u8], zones_ipc: Option<Vec<u8>>, request_json: &str) -> Result<KernelResult, JsError> {
    kernel(oxbow::raster::Op::Resample, ipc, zones_ipc, request_json)
}

/// A strand dict: statistics of `plus_ipc` over the `+` zones of an
/// oriented grid and of `minus_ipc` over its `-` zones, in zone order. The
/// grid has zones (`zones_ipc`), every one on `+` or `-`, and the two
/// inputs give the same value columns. The report sums the two.
#[wasm_bindgen]
pub fn resample_strands(plus_ipc: &[u8], minus_ipc: &[u8], zones_ipc: Vec<u8>, request_json: &str) -> Result<KernelResult, JsError> {
    use oxbow::raster::{check_strand_pair, interleave_strands, InputOrder, Op, Operator, Strand};
    let k = |e| js_err(oxbow::raster::kernel_error(e));
    let (grid, request) = grid_and_request(request_json, Some(zones_ipc), None)?;
    let (ps, pb) = read_ipc_batches(plus_ipc)?;
    let (ms, mb) = read_ipc_batches(minus_ipc)?;
    let p = Operator::for_strand(Op::Resample, &grid, &request, ps, Strand::Plus).map_err(k)?;
    let m = Operator::for_strand(Op::Resample, &grid, &request, ms, Strand::Minus).map_err(k)?;
    check_strand_pair(&p, &m).map_err(k)?;
    let all = grid.all_zones();
    let run = |o: &Operator, batches: &[arrow_array::RecordBatch]| -> Result<(arrow_array::RecordBatch, oxbow::raster::Report), JsError> {
        let mut s = o.state(&all, InputOrder::Unknown);
        for b in batches {
            s.push(b).map_err(k)?;
        }
        s.finish().map_err(k)?;
        Ok((s.poll().expect("a finished state has its output"), s.report()))
    };
    let ((po, mut report), (mo, mr)) = (run(&p, &pb)?, run(&m, &mb)?);
    report += mr;
    let out = interleave_strands(&p, &all, &po, &mo).map_err(k)?;
    kernel_result(&out, report)
}

/// Rule 8's merge rules over a table of summaries (a zoom level), onto a
/// grid. With the request's `exact` absent or false, a cell that crosses a
/// bin edge is weighted by its overlap; with `exact: true` its cells must
/// nest in the grid's, else `misaligned: ...`.
#[wasm_bindgen]
pub fn resample_summaries(ipc: &[u8], zones_ipc: Option<Vec<u8>>, request_json: &str) -> Result<KernelResult, JsError> {
    kernel(oxbow::raster::Op::ResampleSummaries, ipc, zones_ipc, request_json)
}

/// The adjacent equal bins of a run-form result (an IPC stream) merged
/// into runs (`raster::Merge`); with `drop_gaps`, the bins whose statistics
/// are all 0 or null are dropped first. The result's batches are pushed as
/// they are.
#[wasm_bindgen]
pub fn merge_runs(ipc: &[u8], drop_gaps: bool) -> Result<Vec<u8>, JsError> {
    let k = |e| js_err(oxbow::raster::kernel_error(e));
    let (schema, batches) = read_ipc_batches(ipc)?;
    let mut m = oxbow::raster::Merge::new(schema, drop_gaps).map_err(k)?;
    let mut out = Vec::new();
    for b in &batches {
        m.push(b).map_err(k)?;
        while let Some(o) = m.poll() {
            out.push(o);
        }
    }
    m.finish().map_err(k)?;
    while let Some(o) = m.poll() {
        out.push(o);
    }
    oxbow::to_ipc_stream(&out, &m.output_schema()).map_err(js_err)
}

/// Add a `Float64` column computed by `expr` (the `expr` module) to an IPC
/// stream, after its other columns. If the stream has a column `name`, the
/// new column replaces it, in the same position.
#[wasm_bindgen]
pub fn with_column_ipc(ipc: &[u8], name: &str, expr: &str) -> Result<Vec<u8>, JsError> {
    let input = read_ipc(ipc)?;
    let out = oxbow::expr::with_value_column(&input, expr, name).map_err(js_err)?;
    oxbow::to_ipc_stream(std::slice::from_ref(&out), &out.schema()).map_err(js_err)
}

/// Members from records (`oxbow::events`) over an IPC stream; returns the member table as an IPC stream.
#[wasm_bindgen]
pub fn events(ipc: &[u8], request_json: &str) -> Result<Vec<u8>, JsError> {
    let request: oxbow::events::EventRequest = serde_json::from_str(request_json).map_err(|e| JsError::new(&format!("bad request: {e}")))?;
    let reader = arrow_ipc::reader::StreamReader::try_new(std::io::Cursor::new(ipc), None).map_err(|e| JsError::new(&e.to_string()))?;
    let schema = reader.schema();
    let batches: Vec<arrow_array::RecordBatch> = reader.collect::<std::result::Result<_, _>>().map_err(|e| JsError::new(&e.to_string()))?;
    let input = arrow_select::concat::concat_batches(&schema, &batches).map_err(|e| JsError::new(&e.to_string()))?;
    let out = oxbow::events::run(&input, &request).map_err(js_err)?;
    oxbow::to_ipc_stream(std::slice::from_ref(&out), &out.schema()).map_err(js_err)
}

/// Keep the rows of an IPC stream for which `expr` is true; returns an IPC stream.
#[wasm_bindgen]
pub fn filter_ipc(ipc: &[u8], expr: &str) -> Result<Vec<u8>, JsError> {
    let reader = arrow_ipc::reader::StreamReader::try_new(std::io::Cursor::new(ipc), None).map_err(|e| JsError::new(&e.to_string()))?;
    let schema = reader.schema();
    let batches: Vec<arrow_array::RecordBatch> = reader.collect::<std::result::Result<_, _>>().map_err(|e| JsError::new(&e.to_string()))?;
    let input = arrow_select::concat::concat_batches(&schema, &batches).map_err(|e| JsError::new(&e.to_string()))?;
    let out = oxbow::expr::filter_batch(&input, expr).map_err(js_err)?;
    oxbow::to_ipc_stream(std::slice::from_ref(&out), &schema).map_err(js_err)
}

/// Filter several IPC streams (`exprs[i]` applied to `ipcs[i]`) and
/// concatenate them into one stream. With `columns`, each stream is first
/// projected to those columns, in that order, so streams decoded with
/// different column sets can be merged; without it, all must share a
/// schema.
#[wasm_bindgen]
pub fn merge_ipc(ipcs: Array, exprs: Array, columns: Option<Vec<String>>) -> Result<Vec<u8>, JsError> {
    let mut schema = None;
    let mut batches = Vec::new();
    for (i, ipc) in ipcs.iter().enumerate() {
        let bytes = Uint8Array::new(&ipc).to_vec();
        let reader = arrow_ipc::reader::StreamReader::try_new(std::io::Cursor::new(bytes), None).map_err(|e| JsError::new(&e.to_string()))?;
        let s = reader.schema();
        let parts: Vec<arrow_array::RecordBatch> = reader.collect::<std::result::Result<_, _>>().map_err(|e| JsError::new(&e.to_string()))?;
        let batch = arrow_select::concat::concat_batches(&s, &parts).map_err(|e| JsError::new(&e.to_string()))?;
        let expr = exprs.get(i as u32).as_string();
        let batch = match expr {
            Some(e) if !e.is_empty() => oxbow::expr::filter_batch(&batch, &e).map_err(js_err)?,
            _ => batch,
        };
        let batch = match &columns {
            Some(names) => {
                let indices = names
                    .iter()
                    .map(|n| batch.schema().index_of(n).map_err(|_| JsError::new(&format!("merge_ipc: no column {n:?} in stream {i}"))))
                    .collect::<Result<Vec<_>, _>>()?;
                batch.project(&indices).map_err(|e| JsError::new(&e.to_string()))?
            }
            None => batch,
        };
        schema.get_or_insert(batch.schema());
        batches.push(batch);
    }
    let schema = schema.ok_or_else(|| JsError::new("merge_ipc: no inputs"))?;
    let out = arrow_select::concat::concat_batches(&schema, &batches).map_err(|e| JsError::new(&e.to_string()))?;
    oxbow::to_ipc_stream(std::slice::from_ref(&out), &schema).map_err(js_err)
}
