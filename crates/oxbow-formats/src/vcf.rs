//! VCF (bgzip + tabix) as a mapping onto the variant record type:
//! fixed columns, typed INFO children from the header, and the field-major
//! `genotypes` struct with GT decoded to allele indices and phase.

use std::io::Cursor;
use std::sync::Arc;

use arrow_array::builder::{
    ArrayBuilder, BooleanBuilder, Float32Builder, Int32Builder, Int64Builder, ListBuilder, MapBuilder, StringBuilder,
    StringDictionaryBuilder, StructBuilder,
};
use arrow_array::types::Int32Type;
use arrow_array::{ArrayRef, RecordBatch, StringArray, StructArray};
use arrow_schema::{DataType, Field, Fields, Schema, SchemaRef};
use noodles::vcf::variant::record::info::field::Value as InfoValue;
use noodles::vcf::variant::record::info::field::value::Array as InfoArray;
use noodles::vcf::variant::record::samples::series::Value as SampleValue;
use noodles::vcf::variant::record::samples::series::value::Array as SampleArray;
use noodles::vcf::variant::record::samples::series::value::genotype::Phasing;
use noodles::vcf::variant::record::samples::Sample as _;
use noodles::vcf::variant::record::{AlternateBases as _, Filters as _, Ids as _, Info as _, ReferenceBases as _, Samples as _};
use noodles::vcf::variant::Record as VariantRecord;

use crate::index::UnionPlan;
use crate::scan::ScanStatus;
use crate::open::{CompanionSpec, Fetched, Format, Header, Object, OpenState, Opened, Opening, Role, Step as OpenStep, companion_outcome, first_round, parse_options, read_header, FIRST_READ};
use crate::text::{Encoding, decoded, encoding, is_bgzf, is_gzip};
use crate::adapt::maybe_project;
use crate::declare::{GenotypeLayout, KeyDef, KeySpec, Ty};
use crate::options::{Coords, Region, Select, Table};
use crate::scan::{ChunkScan, ChunkScanner, Compression, Scan, ScanOptions, SequentialScan, StreamReader, line_at};
use crate::source::{ByteRange, SparseBuffer};
use crate::tabix::TabixTable;
use crate::{Error, Result};

impl KeyDef {
    fn arrow_type(&self) -> DataType {
        let scalar = match self.ty {
            Ty::Integer => DataType::Int32,
            Ty::Float => DataType::Float32,
            Ty::Flag => DataType::Boolean,
            Ty::String => DataType::Utf8,
        };
        if self.list {
            DataType::List(Arc::new(Field::new("item", scalar, true)))
        } else {
            scalar
        }
    }
}

/// How a VCF is opened (the Python names): which INFO keys to type
/// (`"*"`: every key the header declares; a list may add keys the header
/// does not, with their type), which samples to carry (`null`: no
/// genotypes), which FORMAT keys, the two catch-alls, the per-sample
/// layout, the projection and the coordinate label.
#[derive(Debug, Clone, serde::Deserialize)]
#[serde(default)]
pub struct VcfOptions {
    #[serde(alias = "infoFields")]
    pub info_fields: Select<KeySpec>,
    /// The INFO catch-all: `"*"` (every undeclared key), a list, an
    /// exclusion, or `null`/`false` for none.
    #[serde(alias = "infoOther")]
    pub info_other: Select<String>,
    pub samples: Select<String>,
    #[serde(alias = "genotypeFields")]
    pub genotype_fields: Select<KeySpec>,
    /// The FORMAT catch-all, as `info_other`.
    #[serde(alias = "formatOther")]
    pub format_other: Select<String>,
    #[serde(alias = "genotypeLayout")]
    pub genotype_layout: GenotypeLayout,
    pub coords: Coords,
}

impl Default for VcfOptions {
    fn default() -> Self {
        Self {
            info_fields: Select::All,
            info_other: Select::Omit,
            samples: Select::Omit,
            genotype_fields: Select::All,
            format_other: Select::Omit,
            genotype_layout: GenotypeLayout::Field,
            coords: Coords::ZeroBased,
        }
    }
}

/// A VCF opened with its index and declaration: a cheap handle over
/// shared state.
#[derive(Clone)]
pub struct VcfTable {
    inner: Arc<VcfInner>,
}

impl VcfTable {
    /// `header_bytes` is the start of the file, long enough to hold the
    /// whole header (an `UnexpectedEof` error means fetch more).
    pub fn open(header_bytes: &[u8], index_bytes: Option<&[u8]>, options: VcfOptions) -> Result<Self> {
        Ok(Self { inner: Arc::new(VcfInner::new(header_bytes, index_bytes, options)?) })
    }

    /// Open over an index already parsed, shared with other handles on the
    /// file, or over none.
    pub fn open_with_index(header_bytes: &[u8], index: Option<Arc<TabixTable>>, options: VcfOptions) -> Result<Self> {
        Ok(Self { inner: Arc::new(VcfInner::with_index(header_bytes, index, options)?) })
    }

    /// A table over a file already parsed: its header and the index,
    /// shared, with the declaration in `options`.
    pub fn from_parsed(parts: &VcfParts, index: Option<Arc<TabixTable>>, options: VcfOptions) -> Result<Self> {
        Ok(Self { inner: Arc::new(VcfInner::from_parts(index, parts, options)?) })
    }

    /// Whether two tables share their parsed header.
    pub fn shares_header(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.inner.header, &other.inner.header)
    }

    /// The parsed index, to share with another handle on the file.
    pub fn index(&self) -> Option<&Arc<TabixTable>> {
        self.inner.tabix.as_ref()
    }

    pub fn header(&self) -> &noodles::vcf::Header {
        &self.inner.header
    }

    /// The header lines as the file holds them, through `#CHROM`.
    pub fn header_text(&self) -> &str {
        &self.inner.header_text
    }

    /// The selected samples, in output order: the caller's order for a
    /// list of names, else header order.
    pub fn samples(&self) -> &[String] {
        &self.inner.samples
    }

    /// Every sample of the header, in order.
    pub fn all_samples(&self) -> &[String] {
        &self.inner.all_samples
    }

    /// The INFO keys the table reads, in the order of the `info` struct.
    pub fn info_keys(&self) -> &[KeyDef] {
        self.inner.info_keys()
    }

    /// The FORMAT keys the table reads, in the order of the genotype
    /// children. Empty when no sample is selected.
    pub fn format_keys(&self) -> &[KeyDef] {
        self.inner.format_keys()
    }

    pub fn tabix(&self) -> Option<&TabixTable> {
        self.inner.tabix.as_deref()
    }

    pub fn has_index(&self) -> bool {
        self.inner.tabix.is_some()
    }

    pub fn plan(&self, chrom: &str, start: u64, end: u64) -> Result<Vec<ByteRange>> {
        self.inner.plan(chrom, start, end)
    }

    /// Scan plan chunks `[first, first + count)`; see `BamTable::scan_chunks`.
    #[allow(clippy::too_many_arguments)]
    pub fn scan_chunks(&self, source: &SparseBuffer, chrom: &str, start: u64, end: u64, first: usize, count: usize, batch_size: usize, batches: &mut Vec<RecordBatch>) -> Result<ScanStatus> {
        self.inner.scan_chunks(source, chrom, start, end, first, count, batch_size, batches)
    }
}

impl Table for VcfTable {
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn schema(&self) -> &SchemaRef {
        &self.inner.view
    }

    /// The index's contigs (the ones a region query can name), in index
    /// order, with the header's lengths (`None` when it gives none); then
    /// the contigs the header declares but the index does not hold.
    fn contigs(&self) -> Vec<(String, Option<u64>)> {
        let declared = self.inner.header_contigs();
        let length = |name: &str| declared.iter().find(|(n, _)| n == name).and_then(|(_, l)| *l);
        let indexed: Vec<String> = self.inner.tabix.as_ref().map(|t| t.contigs().to_vec()).unwrap_or_default();
        let mut out: Vec<(String, Option<u64>)> = indexed.iter().map(|n| (n.clone(), length(n))).collect();
        out.extend(declared.iter().filter(|(n, _)| !indexed.contains(n)).cloned());
        out
    }

    /// The index lists every contig. Without it, the list is the header's,
    /// which may leave out contigs that records name.
    fn contigs_complete(&self) -> bool {
        self.inner.tabix.is_some()
    }

    fn scan(&self, region: &Region, opts: &ScanOptions) -> Result<Box<dyn Scan>> {
        let scan = match region {
            Region::Locus { chrom, start, end } => return self.scan_union(chrom, &[(*start, *end)], opts),
            Region::All => {
                let (offset, skip) = self.inner.data_start;
                let reader = VcfLinesReader { table: self.inner.clone() };
                Box::new(SequentialScan::new(Box::new(reader), Compression::Auto, offset, skip, opts)) as Box<dyn Scan>
            }
            Region::Unplaced => return Err(Error::InvalidInput("a VCF has no unplaced records".into())),
        };
        Ok(self.inner.options.coords.apply(maybe_project(scan, &self.inner.schema, &opts.columns)?, crate::options::LOCUS_START))
    }

    fn scan_union(&self, chrom: &str, intervals: &[(i64, i64)], opts: &ScanOptions) -> Result<Box<dyn Scan>> {
        let scan = self.inner.scan(chrom, crate::options::indexed_union(chrom, intervals)?, opts.clone())?;
        Ok(self.inner.options.coords.apply(maybe_project(scan, &self.inner.schema, &opts.columns)?, crate::options::LOCUS_START))
    }

    fn partitions(&self, n: usize, within: Option<&crate::locus::LocusSet>) -> Result<Option<Vec<crate::partition::Partition>>> {
        Ok(self.inner.tabix.as_ref().map(|t| t.partitions(&self.contigs(), n, within)))
    }

    fn estimate_bytes(&self, region: &Region) -> Result<Option<u64>> {
        match (region, &self.inner.tabix) {
            (Region::Locus { .. }, Some(_)) => {
                let (chrom, start, end) = region.indexed()?;
                Ok(Some(crate::index::union_size(self.inner.plan(chrom, start, end)?)))
            }
            _ => Ok(None),
        }
    }
}

/// The sequential shape over VCF lines: every record after the header.
struct VcfLinesReader {
    table: Arc<VcfInner>,
}

impl StreamReader for VcfLinesReader {
    fn schema(&self) -> &SchemaRef {
        self.table.schema()
    }

    fn consume(&mut self, bytes: &[u8], eof: bool, batch_size: usize, batches: &mut Vec<RecordBatch>) -> Result<usize> {
        let mut b = VcfBuilder::new(&self.table, batch_size);
        let mut record = noodles::vcf::Record::default();
        let mut i = 0;
        while let Some((line, n)) = line_at(bytes, i, eof) {
            i += n;
            if line.is_empty() || line[0] == b'#' {
                continue;
            }
            // noodles parses the site columns; the samples are read from the line.
            noodles::vcf::io::Reader::new(Cursor::new(site_columns(line))).read_record(&mut record)?;
            b.push(&record, line)?;
            if b.rows >= batch_size {
                batches.push(b.finish()?);
            }
        }
        if b.rows > 0 {
            batches.push(b.finish()?);
        }
        Ok(i)
    }

    fn finish(&mut self, _batches: &mut Vec<RecordBatch>) -> Result<()> {
        Ok(())
    }
}

pub struct VcfInner {
    /// The tabix or CSI index; without it only a whole scan is possible.
    tabix: Option<Arc<TabixTable>>,
    header: Arc<noodles::vcf::Header>,
    /// Where the records begin, as in [`VcfParts::data_start`].
    data_start: (u64, usize),
    /// The header lines as the file holds them, through `#CHROM`.
    header_text: Arc<str>,
    infos: Vec<KeyDef>,
    formats: Vec<KeyDef>,
    /// Every sample of the header, in order.
    all_samples: Vec<String>,
    /// Which of them the caller selected, by header index. Records are
    /// decoded in header order, so this is the order the values are built in.
    keep: Vec<bool>,
    /// The selected samples, in output order: the caller's order for a list
    /// of names, else header order.
    samples: Vec<String>,
    /// For each output position, the position of that sample among the
    /// selected samples in header order. `None` when the two orders agree.
    order: Option<Vec<usize>>,
    options: VcfOptions,
    schema: SchemaRef,
    /// `schema` projected to the options' columns: what every batch has.
    view: SchemaRef,
}

fn gt_type() -> DataType {
    DataType::Struct(Fields::from(vec![
        Field::new("allele", DataType::List(Arc::new(Field::new("item", DataType::Int32, true))), false),
        Field::new("phased", DataType::List(Arc::new(Field::new("item", DataType::Boolean, false))), false),
    ]))
}

/// The keys a `Select` names, against what the header declares: a name
/// must be declared; a typed entry stands on its own. A typed entry that
/// matches the header's declaration is the header's key, so that passing
/// back the keys a table reads gives the same table.
fn resolve_keys(declared: &[KeyDef], wanted: &Select<KeySpec>, what: &str) -> Result<Vec<KeyDef>> {
    Ok(match wanted {
        Select::All => declared.to_vec(),
        Select::Omit => Vec::new(),
        Select::Except(names) => {
            for n in names {
                if !declared.iter().any(|d| &d.key == n) {
                    return Err(Error::InvalidInput(format!("{what} key {n:?} is excluded but not declared in the header")));
                }
            }
            declared.iter().filter(|d| !names.contains(&d.key)).cloned().collect()
        }
        Select::Some(specs) => specs
            .iter()
            .map(|s| match s {
                KeySpec::Named(k) => declared
                    .iter()
                    .find(|d| &d.key == k)
                    .cloned()
                    .ok_or_else(|| Error::InvalidInput(format!("{what} key {k:?} is not declared in the header; declare it with a type"))),
                KeySpec::Typed(d) => Ok(declared.iter().find(|h| h.key == d.key && h.ty == d.ty && h.list == d.list).cloned().unwrap_or_else(|| d.clone())),
            })
            .collect::<Result<_>>()?,
    })
}

/// The header lines of a VCF, BGZF, plain gzip or plain, as the file
/// holds them, through the `#CHROM` line. An `UnexpectedEof` error means
/// `bytes` ends first.
pub fn header_text_from_bytes(bytes: &[u8]) -> Result<String> {
    let mut reader = decoded(bytes);
    let mut text = String::new();
    let mut line = String::new();
    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            return Err(Error::Io(std::io::Error::new(std::io::ErrorKind::UnexpectedEof, "no #CHROM line")));
        }
        if !line.starts_with('#') {
            return Err(Error::InvalidData("a record line before the #CHROM line".into()));
        }
        text.push_str(&line);
        if line.starts_with("#CHROM") {
            return Ok(text);
        }
    }
}

/// A VCF's or BCF's parsed header, its text, and where the records begin:
/// what every table of one file shares.
#[derive(Debug, Clone)]
pub struct VcfParts {
    pub header: Arc<noodles::vcf::Header>,
    pub header_text: Arc<str>,
    /// For BGZF the block holding the header's end and the decoded bytes
    /// to skip in it; for plain gzip the file's start and the header's
    /// decoded length; for plain text the byte after the `#CHROM` line.
    pub data_start: (u64, usize),
    /// How the file is encoded. Only a BGZF file can be indexed.
    pub encoding: Encoding,
}

impl VcfParts {
    /// The header of a VCF, BGZF, plain gzip or plain, from the file's
    /// start. An `UnexpectedEof` error means `header_bytes` ends inside the
    /// header.
    pub fn parse(header_bytes: &[u8]) -> Result<Self> {
        let header_text = header_text_from_bytes(header_bytes)?;
        let encoding = if is_bgzf(header_bytes) { Encoding::Bgzf } else if is_gzip(header_bytes) { Encoding::Gzip } else { Encoding::Plain };
        let (header, data_start) = if encoding == Encoding::Bgzf {
            let bgzf = noodles::bgzf::io::Reader::new(Cursor::new(header_bytes));
            let mut reader = noodles::vcf::io::Reader::new(bgzf);
            let header = reader.read_header()?;
            let v = reader.get_ref().virtual_position();
            (header, (v.compressed(), v.uncompressed() as usize))
        } else {
            // Plain gzip is read from the file's start, skipping the
            // header's decoded bytes.
            let mut reader = noodles::vcf::io::Reader::new(Cursor::new(header_text.as_bytes()));
            let header = reader.read_header()?;
            let start = if encoding == Encoding::Gzip { (0, header_text.len()) } else { (header_text.len() as u64, 0) };
            (header, start)
        };
        Ok(Self { header: Arc::new(header), header_text: header_text.into(), data_start, encoding })
    }
}

impl VcfInner {
    pub fn new(header_bytes: &[u8], index_bytes: Option<&[u8]>, options: VcfOptions) -> Result<Self> {
        Self::with_index(header_bytes, index_bytes.map(TabixTable::from_index_bytes).transpose()?.map(Arc::new), options)
    }

    /// As [`VcfInner::new`], over an index already parsed.
    pub fn with_index(header_bytes: &[u8], tabix: Option<Arc<TabixTable>>, options: VcfOptions) -> Result<Self> {
        Self::from_parts(tabix, &VcfParts::parse(header_bytes)?, options)
    }

    /// Over a header already parsed (a BCF's, say) with its text and where
    /// the records begin, shared, and the index.
    pub fn from_parts(tabix: Option<Arc<TabixTable>>, parts: &VcfParts, options: VcfOptions) -> Result<Self> {
        let (header, header_text, data_start) = (parts.header.clone(), parts.header_text.clone(), parts.data_start);
        use noodles::vcf::header::record::value::map::{format, info};
        let declared_infos: Vec<KeyDef> = header
            .infos()
            .iter()
            .map(|(k, m)| KeyDef {
                key: k.to_string(),
                list: !matches!(m.number(), info::Number::Count(0 | 1)),
                ty: match m.ty() {
                    info::Type::Integer => Ty::Integer,
                    info::Type::Float => Ty::Float,
                    info::Type::Flag => Ty::Flag,
                    info::Type::Character | info::Type::String => Ty::String,
                },
                caller_typed: false,
            })
            .collect();
        let declared_formats: Vec<KeyDef> = header
            .formats()
            .iter()
            .map(|(k, m)| KeyDef {
                key: k.to_string(),
                list: !matches!(m.number(), format::Number::Count(1)),
                ty: match m.ty() {
                    format::Type::Integer => Ty::Integer,
                    format::Type::Float => Ty::Float,
                    format::Type::Character | format::Type::String => Ty::String,
                },
                caller_typed: false,
            })
            .collect();
        let infos = resolve_keys(&declared_infos, &options.info_fields, "INFO")?;

        let all_samples: Vec<String> = header.sample_names().iter().cloned().collect();
        let keep: Vec<bool> = match &options.samples {
            Select::Omit => vec![false; all_samples.len()],
            Select::All => vec![true; all_samples.len()],
            Select::Except(names) => {
                for name in names {
                    if !all_samples.contains(name) {
                        return Err(Error::InvalidInput(format!("sample {name:?} is excluded but not in the header")));
                    }
                }
                all_samples.iter().map(|s| !names.contains(s)).collect()
            }
            Select::Some(names) => {
                let mut keep = vec![false; all_samples.len()];
                for name in names {
                    let i = all_samples.iter().position(|s| s == name).ok_or_else(|| Error::InvalidInput(format!("sample {name:?} is not in the header")))?;
                    if keep[i] {
                        return Err(Error::InvalidInput(format!("sample {name:?} is selected more than once")));
                    }
                    keep[i] = true;
                }
                keep
            }
        };
        // Rule 17: a list of names gives the samples in the caller's order;
        // every other selection gives them in header order.
        let in_header_order: Vec<&String> = all_samples.iter().zip(&keep).filter(|(_, k)| **k).map(|(s, _)| s).collect();
        let (samples, order): (Vec<String>, Option<Vec<usize>>) = match &options.samples {
            Select::Some(names) => {
                let order: Vec<usize> = names.iter().map(|n| in_header_order.iter().position(|s| *s == n).expect("a selected sample")).collect();
                let identity = order.iter().enumerate().all(|(k, &i)| k == i);
                (names.clone(), (!identity).then_some(order))
            }
            _ => (in_header_order.into_iter().cloned().collect(), None),
        };
        // The `genotypes` column is present when both declarations are on,
        // even for an empty list of samples; `null` in either leaves it out.
        let genotypes = options.samples.is_on() && options.genotype_fields.is_on();
        let formats = if genotypes { resolve_keys(&declared_formats, &options.genotype_fields, "FORMAT")? } else { Vec::new() };
        if genotypes {
            for reserved in ["sample_id", "other"] {
                if header.formats().contains_key(reserved) {
                    return Err(Error::InvalidData(format!("the header declares a FORMAT key named {reserved:?}, which is a child of `genotypes` that is not a key")));
                }
            }
        }

        let mut fields = vec![
            Field::new("chrom", DataType::Dictionary(Box::new(DataType::Int32), Box::new(DataType::Utf8)), false),
            Field::new("start", DataType::Int64, false),
            Field::new("end", DataType::Int64, false),
            Field::new("ref", DataType::Utf8, false),
            Field::new("alt", DataType::List(Arc::new(Field::new("item", DataType::Utf8, false))), false),
            Field::new("id", DataType::List(Arc::new(Field::new("item", DataType::Utf8, false))), false),
            Field::new("qual", DataType::Float32, true),
            Field::new("filter", DataType::List(Arc::new(Field::new("item", DataType::Utf8, false))), true),
        ];
        // `null` leaves the `info` column out; `[]` keeps it with no keys.
        if options.info_fields.is_on() {
            fields.push(Field::new("info", DataType::Struct(info_fields(&infos)), false));
        }
        if options.info_other.is_on() {
            fields.push(Field::new("info_other", map_type(), false));
        }
        if genotypes {
            fields.push(genotype_column(options.genotype_layout, &formats, &samples, options.format_other.is_on()));
        }
        let schema = Arc::new(crate::options::schema_id(Schema::new(fields), "variant/0.1"));
        let view = match &None::<Vec<String>> {
            Some(columns) => crate::adapt::project_schema(&schema, columns)?.0,
            None => schema.clone(),
        };
        // What every batch has once 1-based output, if asked, is applied.
        let view = options.coords.label(&view, crate::options::LOCUS_START);
        Ok(Self { tabix, header, data_start, header_text, infos, formats, all_samples, keep, samples, order, options, schema, view })
    }

    /// The header lines as the file holds them, through `#CHROM`.
    pub fn header_text(&self) -> &str {
        &self.header_text
    }

    /// `schema` projected to the options' columns: what every batch has.
    pub fn view(&self) -> &SchemaRef {
        &self.view
    }

    pub fn options(&self) -> &VcfOptions {
        &self.options
    }

    /// Where the records begin (see `data_start` on the struct).
    pub fn data_start(&self) -> (u64, usize) {
        self.data_start
    }

    /// The header's contigs with their lengths (0 when it gives none).
    /// The header's `##contig` lines, with their lengths when given.
    pub fn header_contigs(&self) -> Vec<(String, Option<u64>)> {
        self.header.contigs().iter().map(|(name, c)| (name.to_string(), c.length().map(|l| l as u64))).collect()
    }

    /// Every sample of the header, in order, selected or not.
    pub fn all_samples(&self) -> &[String] {
        &self.all_samples
    }

    /// The INFO keys the table reads: the header's declarations selected by
    /// the caller, and the keys the caller declared, in the caller's order
    /// for a list and header order otherwise.
    pub fn info_keys(&self) -> &[KeyDef] {
        &self.infos
    }

    /// The FORMAT keys the table reads, as for [`Self::info_keys`]. Empty
    /// when the `genotypes` column is left out.
    pub fn format_keys(&self) -> &[KeyDef] {
        &self.formats
    }

    /// Whether the `genotypes` column is emitted: both the sample and the
    /// FORMAT declarations are on. The list of samples may be empty.
    fn genotypes(&self) -> bool {
        self.options.samples.is_on() && self.options.genotype_fields.is_on()
    }

    pub fn schema(&self) -> &SchemaRef {
        &self.schema
    }

    pub fn header(&self) -> &noodles::vcf::Header {
        &self.header
    }

    /// The header's contigs, else the index's names.
    pub fn contigs(&self) -> Vec<String> {
        let declared: Vec<String> = self.header.contigs().keys().map(|k| k.to_string()).collect();
        if declared.is_empty() { self.tabix.as_ref().map(|t| t.contigs().to_vec()).unwrap_or_default() } else { declared }
    }

    fn tabix_required(&self) -> Result<&TabixTable> {
        self.tabix.as_deref().ok_or_else(|| Error::InvalidInput("a region query needs the tabix or CSI index; without one the file can only be scanned whole".into()))
    }

    pub fn samples(&self) -> &[String] {
        &self.samples
    }

    /// Whether `chrom` is declared by the header but absent from the index.
    /// Such a contig has no records, so a query on it reads nothing. A name
    /// that neither holds is left to the index, which reports it unknown.
    fn declared_only(&self, chrom: &str) -> Result<bool> {
        Ok(!self.tabix_required()?.contigs().iter().any(|n| n == chrom) && self.header.contigs().contains_key(chrom))
    }

    pub fn plan(&self, chrom: &str, start: u64, end: u64) -> Result<Vec<ByteRange>> {
        if self.declared_only(chrom)? {
            return Ok(Vec::new());
        }
        self.tabix_required()?.plan(chrom, start, end)
    }

    /// A scan of the records of `chrom` that overlap any of the sorted,
    /// disjoint `intervals`: per-query state driven by the plan-and-step
    /// protocol of [`crate::scan`].
    pub fn scan(self: &Arc<Self>, chrom: &str, intervals: Vec<(u64, u64)>, opts: ScanOptions) -> Result<Box<dyn Scan>> {
        let plan = if self.declared_only(chrom)? { UnionPlan::default() } else { self.tabix_required()?.plan_union(chrom, intervals, &opts)? };
        let scanner = VcfScanner { table: self.clone(), chrom: chrom.to_string(), plan };
        Ok(Box::new(ChunkScan::new(scanner, opts)))
    }

    /// `scan_chunks` over a plan.
    #[allow(clippy::too_many_arguments)]
    fn scan_plan(
        &self,
        plan: &UnionPlan,
        source: &SparseBuffer,
        chrom: &str,
        first: usize,
        count: usize,
        batch_size: usize,
        batches: &mut Vec<RecordBatch>,
    ) -> Result<ScanStatus> {
        let mut b = VcfBuilder::new(self, batch_size);
        let mut record = noodles::vcf::Record::default();
        let status = self.tabix_required()?.scan_lines_in(plan, source, chrom, first, count, |line, _| {
            // noodles parses the site columns; the samples are read from the line.
            noodles::vcf::io::Reader::new(Cursor::new(site_columns(line))).read_record(&mut record)?;
            b.push(&record, line)?;
            if b.rows >= batch_size {
                batches.push(b.finish()?);
            }
            Ok(())
        })?;
        if b.rows > 0 {
            batches.push(b.finish()?);
        }
        Ok(status)
    }

    /// Scan plan chunks `[first, first + count)`; see `BamTable::scan_chunks`.
    pub fn scan_chunks(
        &self,
        source: &SparseBuffer,
        chrom: &str,
        start: u64,
        end: u64,
        first: usize,
        count: usize,
        batch_size: usize,
        batches: &mut Vec<RecordBatch>,
    ) -> Result<ScanStatus> {
        let mut b = VcfBuilder::new(self, batch_size);
        if self.declared_only(chrom)? {
            if batches.is_empty() {
                batches.push(b.finish()?);
            }
            return Ok(ScanStatus { scanned: 0, done: true });
        }
        let mut record = noodles::vcf::Record::default();
        let status = self.tabix_required()?.scan_lines(source, chrom, start, end, first, count, |line, _| {
            // noodles parses the site columns; the samples are read from the line.
            noodles::vcf::io::Reader::new(Cursor::new(site_columns(line))).read_record(&mut record)?;
            b.push(&record, line)?;
            if b.rows >= batch_size {
                batches.push(b.finish()?);
            }
            Ok(())
        })?;
        if b.rows > 0 || (status.done && batches.is_empty()) {
            batches.push(b.finish()?);
        }
        Ok(status)
    }
}

fn info_fields(infos: &[KeyDef]) -> Fields {
    Fields::from(infos.iter().map(|d| Field::new(&d.key, d.arrow_type(), d.ty != Ty::Flag || d.list)).collect::<Vec<_>>())
}

fn genotype_fields(formats: &[KeyDef], other: bool) -> Fields {
    let mut f = vec![Field::new("sample_id", DataType::List(Arc::new(Field::new("item", sample_id_type(), false))), false)];
    for d in formats {
        let item = if d.key == "GT" { gt_type() } else { d.arrow_type() };
        f.push(Field::new(&d.key, DataType::List(Arc::new(Field::new("item", item, true))), false));
    }
    if other {
        f.push(Field::new("other", DataType::List(Arc::new(Field::new("item", map_type(), false))), false));
    }
    Fields::from(f)
}

/// The type of one sample's value of a FORMAT key.
fn format_item_type(d: &KeyDef) -> DataType {
    if d.key == "GT" { gt_type() } else { d.arrow_type() }
}

/// One sample's fields in the sample-major layout: `sample_id`
/// first, then the FORMAT keys, then `other` when offered.
fn sample_fields(formats: &[KeyDef], other: bool) -> Fields {
    let mut f = vec![Field::new("sample_id", sample_id_type(), false)];
    f.extend(formats.iter().map(|d| Field::new(&d.key, format_item_type(d), true)));
    if other {
        f.push(Field::new("other", map_type(), false));
    }
    Fields::from(f)
}

/// The genotype column in a layout: `genotypes` for the field-major ones,
/// `samples` for the sample-major ones.
fn genotype_column(layout: GenotypeLayout, formats: &[KeyDef], samples: &[String], other: bool) -> Field {
    let by_sample = |t: &DataType| DataType::Struct(Fields::from(samples.iter().map(|s| Field::new(s, t.clone(), true)).collect::<Vec<_>>()));
    match layout {
        GenotypeLayout::Field => Field::new("genotypes", DataType::Struct(genotype_fields(formats, other)), true),
        GenotypeLayout::Sample => Field::new("samples", DataType::List(Arc::new(Field::new("item", DataType::Struct(sample_fields(formats, other)), false))), true),
        GenotypeLayout::FieldStruct => {
            let mut f: Vec<Field> = formats.iter().map(|d| Field::new(&d.key, by_sample(&format_item_type(d)), false)).collect();
            if other {
                f.push(Field::new("other", by_sample(&map_type()), false));
            }
            Field::new("genotypes", DataType::Struct(Fields::from(f)), true)
        }
        GenotypeLayout::SampleStruct => {
            let mut keys: Vec<Field> = formats.iter().map(|d| Field::new(&d.key, format_item_type(d), true)).collect();
            if other {
                keys.push(Field::new("other", map_type(), false));
            }
            let per = DataType::Struct(Fields::from(keys));
            let f: Vec<Field> = samples.iter().map(|s| Field::new(s, per.clone(), false)).collect();
            Field::new("samples", DataType::Struct(Fields::from(f)), true)
        }
    }
}

/// Every `n`-th element of `values` from `i`: one sample's values in
/// record order, out of the field-major layout's flattened lists. Built
/// with `MutableArrayData`, which keeps `take` out of the wasm.
fn strided(values: &dyn arrow_array::Array, i: usize, n: usize, rows: usize) -> Result<ArrayRef> {
    let data = values.to_data();
    let mut m = arrow_data::transform::MutableArrayData::new(vec![&data], false, rows);
    for r in 0..rows {
        let k = r * n + i;
        m.try_extend(0, k, k + 1)?;
    }
    Ok(arrow_array::make_array(m.freeze()))
}

/// The field-major struct of lists in the requested layout. The lists'
/// flattened values hold one element per sample, record by record, so the
/// sample-major list reuses them as they are; the struct-by-sample layouts
/// gather each sample's values.
fn relayout(field_major: &StructArray, layout: GenotypeLayout, formats: &[KeyDef], samples: &[String], other: bool, rows: usize) -> Result<ArrayRef> {
    let n = samples.len();
    let flat = |name: &str| -> ArrayRef {
        let list = field_major.column_by_name(name).expect("a field-major child").as_any().downcast_ref::<arrow_array::ListArray>().expect("a list");
        list.values().clone()
    };
    let mut keys: Vec<&str> = formats.iter().map(|d| d.key.as_str()).collect();
    if other {
        keys.push("other");
    }
    let offsets = || arrow_buffer::OffsetBuffer::new(arrow_buffer::ScalarBuffer::from((0..=rows).map(|r| (r * n) as i32).collect::<Vec<_>>()));
    Ok(match layout {
        GenotypeLayout::Field => Arc::new(field_major.clone()),
        GenotypeLayout::Sample => {
            let mut children = vec![flat("sample_id")];
            children.extend(keys.iter().map(|k| flat(k)));
            let items = StructArray::try_new_with_length(sample_fields(formats, other), children, None, rows * n)?;
            let item = Arc::new(Field::new("item", DataType::Struct(sample_fields(formats, other)), false));
            Arc::new(arrow_array::ListArray::try_new(item, offsets(), Arc::new(items), None)?)
        }
        GenotypeLayout::FieldStruct | GenotypeLayout::SampleStruct => {
            let column = genotype_column(layout, formats, samples, other);
            let DataType::Struct(outer) = column.data_type() else { unreachable!() };
            let values: Vec<ArrayRef> = keys.iter().map(|k| flat(k)).collect();
            let children: Vec<ArrayRef> = if layout == GenotypeLayout::FieldStruct {
                outer
                    .iter()
                    .zip(&values)
                    .map(|(f, v)| {
                        let DataType::Struct(inner) = f.data_type() else { unreachable!() };
                        let per: Vec<ArrayRef> = (0..n).map(|i| strided(v.as_ref(), i, n, rows)).collect::<Result<_>>()?;
                        Ok(Arc::new(StructArray::try_new_with_length(inner.clone(), per, None, rows)?) as ArrayRef)
                    })
                    .collect::<Result<_>>()?
            } else {
                outer
                    .iter()
                    .enumerate()
                    .map(|(i, f)| {
                        let DataType::Struct(inner) = f.data_type() else { unreachable!() };
                        let per: Vec<ArrayRef> = values.iter().map(|v| strided(v.as_ref(), i, n, rows)).collect::<Result<_>>()?;
                        Ok(Arc::new(StructArray::try_new_with_length(inner.clone(), per, None, rows)?) as ArrayRef)
                    })
                    .collect::<Result<_>>()?
            };
            Arc::new(StructArray::try_new_with_length(outer.clone(), children, None, rows)?)
        }
    })
}

/// The value of `key` in a record's INFO text (`DP=5;DB;AF=0.5`): `None`
/// when the key is absent, `Some(None)` for a bare key, and `Some(Some(v))`
/// for `KEY=v`, still percent-encoded.
fn info_text<'s>(raw: &'s str, key: &str) -> Option<Option<&'s str>> {
    if raw == "." {
        return None;
    }
    raw.split(';').find_map(|field| match field.split_once('=') {
        Some((k, v)) if k == key => Some(Some(v)),
        None if field == key => Some(None),
        _ => None,
    })
}

/// Put each row's per-sample values, built in header order, into output
/// order. `values` holds `n` values per row, one per selected sample, and
/// `order` gives, for each output position, the value's position within its
/// row. `None` leaves the values as they are.
fn reorder(values: ArrayRef, order: Option<&[usize]>, rows: usize) -> Result<ArrayRef> {
    let Some(order) = order else { return Ok(values) };
    let n = order.len();
    let indices = arrow_array::UInt64Array::from_iter_values((0..rows).flat_map(|r| order.iter().map(move |&k| (r * n + k) as u64)));
    Ok(arrow_select::take::take(values.as_ref(), &indices, None)?)
}

/// Rule 21: sample names dictionary-encoded, so that a row stores one key
/// per sample and the names are stored once per batch.
fn sample_id_type() -> DataType {
    DataType::Dictionary(Box::new(DataType::Int32), Box::new(DataType::Utf8))
}

/// Every row's `sample_id`: the selected names, in output order, as keys
/// `0..n` into one dictionary of those names.
fn sample_ids(names: &[String], rows: usize) -> Result<ArrayRef> {
    let n = names.len();
    let keys = arrow_array::Int32Array::from_iter_values((0..rows).flat_map(|_| 0..n as i32));
    let values = Arc::new(StringArray::from_iter_values(names.iter())) as ArrayRef;
    let dict = arrow_array::DictionaryArray::<Int32Type>::try_new(keys, values)?;
    let offsets = arrow_buffer::OffsetBuffer::new(arrow_buffer::ScalarBuffer::from((0..=rows).map(|r| (r * n) as i32).collect::<Vec<_>>()));
    Ok(Arc::new(arrow_array::ListArray::try_new(Arc::new(Field::new("item", sample_id_type(), false)), offsets, Arc::new(dict), None)?))
}

fn map_type() -> DataType {
    DataType::Map(
        Arc::new(Field::new(
            "entries",
            DataType::Struct(Fields::from(vec![Field::new("key", DataType::Utf8, false), Field::new("value", DataType::Utf8, true)])),
            false,
        )),
        false,
    )
}

/// A builder for one declared key's scalar type.
enum Scalar {
    Int(Int32Builder),
    Float(Float32Builder),
    Str(StringBuilder),
    Flag(BooleanBuilder),
}

impl Scalar {
    fn new(ty: Ty) -> Self {
        match ty {
            Ty::Integer => Self::Int(Int32Builder::new()),
            Ty::Float => Self::Float(Float32Builder::new()),
            Ty::Flag => Self::Flag(BooleanBuilder::new()),
            Ty::String => Self::Str(StringBuilder::new()),
        }
    }
    fn null(&mut self) {
        match self {
            Self::Int(b) => b.append_null(),
            Self::Float(b) => b.append_null(),
            Self::Str(b) => b.append_null(),
            Self::Flag(b) => b.append_null(),
        }
    }
    fn int(&mut self, v: Option<i32>, key: &str) -> Result<()> {
        match (self, v) {
            (Self::Int(b), v) => Ok(b.append_option(v)),
            (Self::Float(b), Some(v)) => Ok(b.append_value(v as f32)),
            (Self::Float(b), None) => Ok(b.append_null()),
            _ => Err(mismatch(key, "an integer")),
        }
    }
    fn float(&mut self, v: Option<f32>, key: &str) -> Result<()> {
        match self {
            Self::Float(b) => Ok(b.append_option(v)),
            _ => Err(mismatch(key, "a float")),
        }
    }
    fn str(&mut self, v: Option<&str>, key: &str) -> Result<()> {
        match self {
            Self::Str(b) => Ok(b.append_option(v)),
            _ => Err(mismatch(key, "a string")),
        }
    }
    fn finish(&mut self) -> ArrayRef {
        match self {
            Self::Int(b) => Arc::new(b.finish()),
            Self::Float(b) => Arc::new(b.finish()),
            Self::Str(b) => Arc::new(b.finish()),
            Self::Flag(b) => Arc::new(b.finish()),
        }
    }
    fn len(&self) -> usize {
        match self {
            Self::Int(b) => b.len(),
            Self::Float(b) => b.len(),
            Self::Str(b) => b.len(),
            Self::Flag(b) => b.len(),
        }
    }
}

/// Whether any element of a parsed list is present (not `.`).
fn any_present<T>(items: impl Iterator<Item = std::io::Result<Option<T>>>) -> Result<bool> {
    for item in items {
        if item?.is_some() {
            return Ok(true);
        }
    }
    Ok(false)
}

fn mismatch(key: &str, expected: &str) -> Error {
    Error::InvalidData(format!("{key} is not {expected} as the header declares"))
}

/// A builder for one declared key: a scalar column or a list of scalars.
/// Lists are built by hand (offsets + validity) so one `Scalar` serves both.
struct KeyBuilder {
    def: KeyDef,
    values: Scalar,
    offsets: Vec<i32>,
    valid: Vec<bool>,
}

impl KeyBuilder {
    fn new(def: &KeyDef) -> Self {
        Self { def: def.clone(), values: Scalar::new(def.ty), offsets: vec![0], valid: Vec::new() }
    }

    fn append_null(&mut self) {
        if self.def.list {
            self.offsets.push(self.values.len() as i32);
            self.valid.push(false);
        } else if self.def.ty == Ty::Flag {
            if let Scalar::Flag(b) = &mut self.values {
                b.append_value(false);
            }
        } else {
            self.values.null();
        }
    }

    fn append_info(&mut self, value: Option<&InfoValue<'_>>) -> Result<()> {
        if self.def.caller_typed {
            if let Some(InfoValue::String(s)) = value {
                return self.append_text(s);
            }
        }
        match (self.def.list, value) {
            (_, None) => self.append_null(),
            (false, Some(v)) => match v {
                InfoValue::Integer(i) => self.values.int(Some(*i), &self.def.key)?,
                InfoValue::Float(f) => self.values.float(Some(*f), &self.def.key)?,
                InfoValue::Flag => match &mut self.values {
                    Scalar::Flag(b) => b.append_value(true),
                    _ => return Err(mismatch(&self.def.key, "a flag")),
                },
                InfoValue::Character(c) => self.values.str(Some(&c.to_string()), &self.def.key)?,
                InfoValue::String(s) => self.values.str(Some(s), &self.def.key)?,
                InfoValue::Array(_) => return Err(mismatch(&self.def.key, "a scalar")),
            },
            (true, Some(InfoValue::Array(a))) => {
                // Rule 12: a list whose elements are all `.` is null. Look
                // before appending, since a builder cannot take elements back.
                let any = match a {
                    InfoArray::Integer(xs) => any_present(xs.iter())?,
                    InfoArray::Float(xs) => any_present(xs.iter())?,
                    InfoArray::Character(xs) => any_present(xs.iter())?,
                    InfoArray::String(xs) => any_present(xs.iter())?,
                };
                if any {
                    match a {
                        InfoArray::Integer(xs) => for x in xs.iter() { self.values.int(x?, &self.def.key)?; },
                        InfoArray::Float(xs) => for x in xs.iter() { self.values.float(x?, &self.def.key)?; },
                        InfoArray::Character(xs) => for x in xs.iter() { self.values.str(x?.map(|c| c.to_string()).as_deref(), &self.def.key)?; },
                        InfoArray::String(xs) => for x in xs.iter() { self.values.str(x?.as_deref(), &self.def.key)?; },
                    }
                }
                self.finish_list(any);
            }
            (true, Some(v)) => {
                // A single value under a list declaration is a list of one.
                match v {
                    InfoValue::Integer(i) => self.values.int(Some(*i), &self.def.key)?,
                    InfoValue::Float(f) => self.values.float(Some(*f), &self.def.key)?,
                    InfoValue::Character(c) => self.values.str(Some(&c.to_string()), &self.def.key)?,
                    InfoValue::String(s) => self.values.str(Some(s), &self.def.key)?,
                    InfoValue::Flag | InfoValue::Array(_) => return Err(mismatch(&self.def.key, "a list")),
                }
                self.finish_list(true);
            }
        }
        Ok(())
    }

    /// A key's value from INFO text, as [`info_text`] finds it: absent, a
    /// bare key, or `KEY=value`. A bare key is a Flag that is set; under
    /// any other type it has no value and is null.
    fn append_info_text(&mut self, found: Option<Option<&str>>) -> Result<()> {
        match found {
            None => self.append_null(),
            Some(None) if self.def.ty == Ty::Flag => self.append_text("1")?,
            Some(None) => self.append_null(),
            Some(Some(v)) => self.append_text(&crate::text::percent_decode(v.as_bytes())?)?,
        }
        Ok(())
    }

    fn append_sample(&mut self, value: Option<&SampleValue<'_>>) -> Result<()> {
        if self.def.caller_typed {
            if let Some(SampleValue::String(s)) = value {
                return self.append_text(s);
            }
        }
        match (self.def.list, value) {
            (_, None) => self.append_null(),
            (false, Some(v)) => match v {
                SampleValue::Integer(i) => self.values.int(Some(*i), &self.def.key)?,
                SampleValue::Float(f) => self.values.float(Some(*f), &self.def.key)?,
                SampleValue::Character(c) => self.values.str(Some(&c.to_string()), &self.def.key)?,
                SampleValue::String(s) => self.values.str(Some(s), &self.def.key)?,
                SampleValue::Genotype(_) | SampleValue::Array(_) => return Err(mismatch(&self.def.key, "a scalar")),
            },
            (true, Some(SampleValue::Array(a))) => {
                let any = match a {
                    SampleArray::Integer(xs) => any_present(xs.iter())?,
                    SampleArray::Float(xs) => any_present(xs.iter())?,
                    SampleArray::Character(xs) => any_present(xs.iter())?,
                    SampleArray::String(xs) => any_present(xs.iter())?,
                };
                if any {
                    match a {
                        SampleArray::Integer(xs) => for x in xs.iter() { self.values.int(x?, &self.def.key)?; },
                        SampleArray::Float(xs) => for x in xs.iter() { self.values.float(x?, &self.def.key)?; },
                        SampleArray::Character(xs) => for x in xs.iter() { self.values.str(x?.map(|c| c.to_string()).as_deref(), &self.def.key)?; },
                        SampleArray::String(xs) => for x in xs.iter() { self.values.str(x?.as_deref(), &self.def.key)?; },
                    }
                }
                self.finish_list(any);
            }
            (true, Some(v)) => {
                match v {
                    SampleValue::Integer(i) => self.values.int(Some(*i), &self.def.key)?,
                    SampleValue::Float(f) => self.values.float(Some(*f), &self.def.key)?,
                    SampleValue::Character(c) => self.values.str(Some(&c.to_string()), &self.def.key)?,
                    SampleValue::String(s) => self.values.str(Some(s), &self.def.key)?,
                    SampleValue::Genotype(_) | SampleValue::Array(_) => return Err(mismatch(&self.def.key, "a list")),
                }
                self.finish_list(true);
            }
        }
        Ok(())
    }

    /// A sample's VCF token for this key, parsed as noodles parses it: `.`
    /// or an absent token is missing, list elements split on `,` before
    /// they are percent-decoded, and strings are percent-decoded. An empty
    /// token or list element, which is not valid VCF, is missing like `.`
    /// (noodles rejects it; htslib reads it as missing).
    fn append_token(&mut self, token: Option<&str>) -> Result<()> {
        match token {
            None | Some(".") | Some("") => {
                self.append_null();
                Ok(())
            }
            // An undeclared key reaches the reader as one decoded string.
            Some(t) if self.def.caller_typed => {
                let t = crate::text::percent_decode(t.as_bytes())?;
                self.append_text(&t)
            }
            Some(t) => {
                if self.def.list {
                    let any = t.split(',').any(|p| p != "." && !p.is_empty());
                    if any {
                        for p in t.split(',') {
                            self.append_scalar_token(p)?;
                        }
                    }
                    self.finish_list(any);
                    Ok(())
                } else {
                    self.append_scalar_token(t)
                }
            }
        }
    }

    fn append_scalar_token(&mut self, p: &str) -> Result<()> {
        let p = if p.is_empty() { "." } else { p };
        if self.def.ty == Ty::String && p != "." {
            let p = crate::text::percent_decode(p.as_bytes())?;
            return self.append_scalar_text(&p);
        }
        self.append_scalar_text(p)
    }

    /// A value that reached us as text because the header does not declare
    /// the key: parsed to the type the caller declared.
    fn append_text(&mut self, text: &str) -> Result<()> {
        if self.def.list {
            let parts: Vec<&str> = text.split(',').collect();
            let any = parts.iter().any(|p| *p != ".");
            if any {
                for p in parts {
                    self.append_scalar_text(p)?;
                }
            }
            self.finish_list(any);
        } else {
            self.append_scalar_text(text)?;
        }
        Ok(())
    }

    fn append_scalar_text(&mut self, p: &str) -> Result<()> {
        let key = self.def.key.as_str();
        if p == "." {
            self.values.null();
            return Ok(());
        }
        let bad = |what: &str| Error::InvalidData(format!("{key}: {p:?} is not {what}, as declared"));
        match self.def.ty {
            Ty::Integer => self.values.int(Some(p.parse::<i32>().map_err(|_| bad("an integer"))?), key),
            Ty::Float => self.values.float(Some(p.parse::<f32>().map_err(|_| bad("a float"))?), key),
            Ty::String => self.values.str(Some(p), key),
            Ty::Flag => match &mut self.values {
                Scalar::Flag(b) => Ok(b.append_value(true)),
                _ => Err(mismatch(key, "a flag")),
            },
        }
    }

    /// Close a list; `any_present` false means the list is null and nothing was appended for it.
    fn finish_list(&mut self, any_present: bool) {
        self.offsets.push(self.values.len() as i32);
        self.valid.push(any_present);
    }

    fn finish(&mut self) -> Result<ArrayRef> {
        if !self.def.list {
            return Ok(self.values.finish());
        }
        let values = self.values.finish();
        let offsets = arrow_buffer::OffsetBuffer::new(arrow_buffer::ScalarBuffer::from(std::mem::replace(&mut self.offsets, vec![0])));
        let nulls = arrow_buffer::NullBuffer::from(std::mem::take(&mut self.valid));
        let field = Arc::new(Field::new("item", values.data_type().clone(), true));
        Ok(Arc::new(arrow_array::ListArray::try_new(field, offsets, values, Some(nulls))?))
    }
}

pub(crate) struct VcfBuilder<'a> {
    table: &'a VcfInner,
    chrom: StringDictionaryBuilder<Int32Type>,
    start: Int64Builder,
    end: Int64Builder,
    reference: StringBuilder,
    alt: ListBuilder<StringBuilder>,
    id: ListBuilder<StringBuilder>,
    qual: Float32Builder,
    filter: ListBuilder<StringBuilder>,
    infos: Vec<KeyBuilder>,
    info_other: Option<MapBuilder<StringBuilder, StringBuilder>>,
    /// Per sample, that sample's undeclared FORMAT keys; wrapped per record in `finish`.
    format_other: Option<MapBuilder<StringBuilder, StringBuilder>>,
    /// Per FORMAT key: one `KeyBuilder` whose rows are samples, plus row
    /// offsets so each record's samples become one list.
    formats: Vec<KeyBuilder>,
    gt: Option<ListBuilder<StructBuilder>>,
    pub(crate) rows: usize,
}

impl<'a> VcfBuilder<'a> {
    pub(crate) fn new(table: &'a VcfInner, capacity: usize) -> Self {
        let names = StringArray::from(table.contigs().iter().map(String::as_str).collect::<Vec<_>>());
        let gt = table.formats.iter().any(|d| d.key == "GT").then(|| {
            ListBuilder::new(StructBuilder::new(
                match gt_type() {
                    DataType::Struct(f) => f,
                    _ => unreachable!(),
                },
                vec![
                    Box::new(ListBuilder::new(Int32Builder::new()).with_field(Field::new("item", DataType::Int32, true))),
                    Box::new(ListBuilder::new(BooleanBuilder::new()).with_field(Field::new("item", DataType::Boolean, false))),
                ],
            ))
            .with_field(Field::new("item", gt_type(), true))
        });
        Self {
            table,
            chrom: StringDictionaryBuilder::<Int32Type>::new_with_dictionary(capacity, &names).expect("unique names"),
            start: Int64Builder::with_capacity(capacity),
            end: Int64Builder::with_capacity(capacity),
            reference: StringBuilder::new(),
            alt: ListBuilder::new(StringBuilder::new()).with_field(Field::new("item", DataType::Utf8, false)),
            id: ListBuilder::new(StringBuilder::new()).with_field(Field::new("item", DataType::Utf8, false)),
            qual: Float32Builder::new(),
            filter: ListBuilder::new(StringBuilder::new()).with_field(Field::new("item", DataType::Utf8, false)),
            infos: table.infos.iter().map(KeyBuilder::new).collect(),
            info_other: table.options.info_other.is_on().then(|| MapBuilder::new(None, StringBuilder::new(), StringBuilder::new())),
            format_other: (table.genotypes() && table.options.format_other.is_on()).then(|| MapBuilder::new(None, StringBuilder::new(), StringBuilder::new())),
            formats: table.formats.iter().filter(|d| d.key != "GT").map(KeyBuilder::new).collect(),
            gt,
            rows: 0,
        }
    }

    /// Push a VCF record parsed from `line`; the catch-alls keep its text,
    /// and the samples are read from the line.
    pub(crate) fn push(&mut self, record: &noodles::vcf::Record, line: &[u8]) -> Result<()> {
        let line = std::str::from_utf8(line).map_err(|_| Error::InvalidData("VCF line is not UTF-8".into()))?;
        // An empty INFO value or list element (`KEY=`, `KEY=1,,2`) is not
        // valid VCF, and noodles rejects it; it is read as missing, as
        // htslib does, by parsing the line again with `.` in its place.
        if let Some(fixed) = fill_empty_info(line) {
            let mut fixed_record = noodles::vcf::Record::default();
            noodles::vcf::io::Reader::new(Cursor::new(site_columns(fixed.as_bytes()))).read_record(&mut fixed_record)?;
            return self.push_variant(&fixed_record, Some((&fixed_record, line)));
        }
        self.push_variant(record, Some((record, line)))
    }

    /// Push a BCF record; the catch-alls hold each value rendered as VCF
    /// text.
    pub(crate) fn push_bcf(&mut self, record: &noodles::bcf::Record) -> Result<()> {
        self.push_variant(record, None)
    }

    fn push_variant<R: VariantRecord>(&mut self, record: &R, text: Option<(&noodles::vcf::Record, &str)>) -> Result<()> {
        let header = &self.table.header;
        self.chrom.append_value(record.reference_sequence_name(header)?);
        let pos = record.variant_start().transpose()?.map(|p| p.get() as i64 - 1).unwrap_or(-1);
        let reference: std::borrow::Cow<'_, str> = match text {
            Some((t, _)) => t.reference_bases().into(),
            None => record.reference_bases().iter().map(|b| b.map(char::from)).collect::<std::io::Result<String>>()?.into(),
        };
        let alternate_bases = record.alternate_bases();
        let alts: Vec<&str> = alternate_bases.iter().collect::<std::io::Result<_>>()?;
        let info = record.info();
        let samples = record.samples()?;
        let sample_len = || match text {
            Some((_, line)) => max_text_len(line),
            None => max_typed_len(header, samples.as_ref()),
        };
        let info_raw = text.map(|(t, _)| t.info());
        let info_raw = info_raw.as_ref().map(|i| i.as_ref());
        let end = record_end(header, info.as_ref(), info_raw, sample_len, pos, reference.len() as i64, &alts)?;
        self.start.append_value(pos);
        self.end.append_value(end);
        self.reference.append_value(&reference);
        for a in &alts {
            self.alt.values().append_value(a);
        }
        self.alt.append(true);
        for i in record.ids().iter() {
            self.id.values().append_value(i);
        }
        self.id.append(true);
        self.qual.append_option(record.quality_score().transpose()?);
        let filters = record.filters();
        if filters.as_ref().is_pass(header)? {
            self.filter.append(true);
        } else {
            let mut any = false;
            for f in filters.iter(header) {
                let f = f?;
                if f == "." {
                    continue;
                }
                any = true;
                self.filter.values().append_value(f);
            }
            self.filter.append(any);
        }

        // A key the caller declares is read from the record's INFO text by
        // that declaration. noodles would parse it by the header's line,
        // which the caller's declaration may be correcting. BCF stores a
        // type with every value, so its keys are always read through noodles.
        let text_info = text.map(|(t, _)| t.info());
        let raw_info: Option<&str> = text_info.as_ref().map(|i| i.as_ref());
        for b in self.infos.iter_mut() {
            if let (true, Some(raw)) = (b.def.caller_typed, raw_info) {
                b.append_info_text(info_text(raw, &b.def.key))?;
                continue;
            }
            // Outer None: the key is absent. Inner None: `KEY=.`, present
            // with no value, which is null like absence. A bare
            // Flag key comes back as `Some(Flag)`, never as the inner None.
            let got = info.get(header, &b.def.key).transpose()?;
            let value: Option<&InfoValue<'_>> = match &got {
                None | Some(None) => None,
                Some(Some(v)) => Some(v),
            };
            b.append_info(value)?;
        }
        if let Some(m) = self.info_other.as_mut() {
            let skip = |k: &str| self.table.infos.iter().any(|d| d.key == k) || !self.table.options.info_other.admits(k);
            match text {
                // Rule 15: the raw text after `=`, as the source has it; a bare key
                // (an undeclared Flag) has a null value.
                Some((_, line)) => {
                    let raw = line_field(line, 7).unwrap_or(".");
                    if raw != "." {
                        for field in raw.split(';').filter(|f| !f.is_empty()) {
                            let (k, v) = match field.split_once('=') {
                                Some((k, v)) => (k, Some(v)),
                                None => (field, None),
                            };
                            if skip(k) {
                                continue;
                            }
                            m.keys().append_value(k);
                            m.values().append_option(v);
                        }
                    }
                }
                // Rule A2: each value rendered as VCF text; a Flag has a null
                // value, and a missing value is `.`.
                None => {
                    let mut buf = String::new();
                    for item in info.iter(header) {
                        let (k, v) = item?;
                        if skip(k) {
                            continue;
                        }
                        m.keys().append_value(k);
                        match v {
                            Some(InfoValue::Flag) => m.values().append_null(),
                            None => m.values().append_value("."),
                            Some(v) => {
                                buf.clear();
                                render_info(&v, &mut buf)?;
                                m.values().append_value(&buf);
                            }
                        }
                    }
                }
            }
            m.append(true)?;
        }

        if self.table.genotypes() {
            // VCF text is read token by token: a sample's `:`-separated
            // values are split once, and only the tokens a column wants are
            // parsed. BCF goes through noodles' typed samples.
            let mut raw_columns = text.map(|(_, line)| SampleColumns::new(format_and_samples(line)));
            let mut tokens: Vec<&str> = Vec::new();
            let raw_keys: Vec<&str> = match raw_columns.as_mut() {
                Some(c) => {
                    c.next(&mut tokens);
                    tokens.clone()
                }
                None => Vec::new(),
            };
            let mut typed = text.is_none().then(|| samples.iter());
            let mut alleles: Vec<(Option<usize>, bool)> = Vec::new();
            let mut render = String::new();
            // Each declared key's position among this record's FORMAT keys.
            let names: Vec<&str> = match text {
                Some(_) => raw_keys.clone(),
                None => samples.column_names(header).collect::<std::io::Result<_>>()?,
            };
            let at: Vec<Option<usize>> = self.formats.iter().map(|b| names.iter().position(|n| *n == b.def.key)).collect();
            let gt_at = names.iter().position(|n| *n == "GT");
            let keep = &self.table.keep;
            let n_header = keep.len();
            let mut i = 0; // the header index of the sample being read
            loop {
                let sample = match (raw_columns.as_mut(), typed.as_mut()) {
                    (Some(c), _) => match c.next(&mut tokens) {
                        Some(_) => SampleSource::Text,
                        None => break,
                    },
                    (None, Some(t)) => match t.next() {
                        Some(s) => SampleSource::Typed(s),
                        None => break,
                    },
                    (None, None) => break,
                };
                if i >= n_header {
                    return Err(Error::InvalidData(format!("record has more than the {n_header} samples the header declares")));
                }
                if !keep[i] {
                    i += 1;
                    continue;
                }
                // None when the record lacks the key, the sample stops short
                // of it, or its value is `.`.
                let get = |j: Option<usize>| -> Result<Option<SampleValue<'_>>> {
                    Ok(match (&sample, j) {
                        (SampleSource::Typed(s), Some(j)) => s.get_index(header, j).transpose()?.flatten(),
                        _ => None,
                    })
                };
                for (b, j) in self.formats.iter_mut().zip(&at) {
                    match sample {
                        SampleSource::Text => b.append_token(j.and_then(|j| tokens.get(j).copied()))?,
                        SampleSource::Typed(_) => b.append_sample(get(*j)?.as_ref())?,
                    }
                }
                if let Some(m) = self.format_other.as_mut() {
                    let skip = |k: &str| self.table.formats.iter().any(|d| d.key == k) || !self.table.options.format_other.admits(k);
                    match &sample {
                        // Rule 17: the raw token text of each undeclared key the
                        // sample carries; a `.` token is a missing value, not carried.
                        SampleSource::Text => {
                            for (k, v) in raw_keys.iter().zip(&tokens) {
                                if *v == "." || v.is_empty() || skip(k) {
                                    continue;
                                }
                                m.keys().append_value(k);
                                m.values().append_value(v);
                            }
                        }
                        // Rule A2: each present value rendered as VCF text; a
                        // value that renders as `.` is missing, as in the text.
                        SampleSource::Typed(s) => {
                            for item in s.iter(header) {
                                let (k, v) = item?;
                                let Some(v) = v else { continue };
                                if skip(k) {
                                    continue;
                                }
                                render.clear();
                                render_sample(&v, &mut render)?;
                                if render == "." {
                                    continue;
                                }
                                m.keys().append_value(k);
                                m.values().append_value(&render);
                            }
                        }
                    }
                    m.append(true)?;
                }
                if let Some(gt) = self.gt.as_mut() {
                    alleles.clear();
                    let present = match &sample {
                        SampleSource::Text => match gt_at.and_then(|j| tokens.get(j).copied()) {
                            None | Some(".") | Some("") => false,
                            Some(t) => {
                                parse_gt(t, &mut alleles)?;
                                true
                            }
                        },
                        SampleSource::Typed(_) => match get(gt_at)? {
                            Some(SampleValue::Genotype(g)) => {
                                for item in g.iter() {
                                    let (a, p) = item?;
                                    alleles.push((a, matches!(p, Phasing::Phased)));
                                }
                                true
                            }
                            Some(_) => return Err(mismatch("GT", "a genotype")),
                            None => false,
                        },
                    };
                    let s = gt.values();
                    if present {
                        // Rule 19: a `.` allele is a null element, so `./.` is
                        // `[null, null]`; only a GT of `.` (one missing allele)
                        // nulls the whole struct, as an absent GT does.
                        let is_dot = alleles.len() == 1 && alleles[0].0.is_none();
                        let list = s.field_builder::<ListBuilder<Int32Builder>>(0).unwrap();
                        // Indices are kept as written, even past `len(alt)`;
                        // one that does not fit Int32 is an error.
                        for (allele, _) in &alleles {
                            let a = allele.map(|a| i32::try_from(a).map_err(|_| Error::InvalidData(format!("GT allele index {a} does not fit Int32")))).transpose()?;
                            list.values().append_option(a);
                        }
                        list.append(true);
                        let phased = s.field_builder::<ListBuilder<BooleanBuilder>>(1).unwrap();
                        for (_, p) in &alleles {
                            phased.values().append_value(*p);
                        }
                        phased.append(true);
                        s.append(!is_dot);
                    } else {
                        s.field_builder::<ListBuilder<Int32Builder>>(0).unwrap().append(true);
                        s.field_builder::<ListBuilder<BooleanBuilder>>(1).unwrap().append(true);
                        s.append(false);
                    }
                }
                i += 1;
            }
            // Trailing samples a short record omits, among those selected.
            for j in i..n_header {
                if !keep[j] {
                    continue;
                }
                for b in self.formats.iter_mut() {
                    b.append_sample(None)?;
                }
                if let Some(m) = self.format_other.as_mut() {
                    m.append(true)?;
                }
                if let Some(gt) = self.gt.as_mut() {
                    let s = gt.values();
                    s.field_builder::<ListBuilder<Int32Builder>>(0).unwrap().append(true);
                    s.field_builder::<ListBuilder<BooleanBuilder>>(1).unwrap().append(true);
                    s.append(false);
                }
            }
            if let Some(gt) = self.gt.as_mut() {
                gt.append(true);
            }
        }
        self.rows += 1;
        Ok(())
    }

    pub(crate) fn finish(&mut self) -> Result<RecordBatch> {
        let info_arrays = self.infos.iter_mut().map(KeyBuilder::finish).collect::<Result<Vec<_>>>()?;
        let mut columns: Vec<ArrayRef> = vec![
            Arc::new(self.chrom.finish()),
            Arc::new(self.start.finish()),
            Arc::new(self.end.finish()),
            Arc::new(self.reference.finish()),
            Arc::new(self.alt.finish()),
            Arc::new(self.id.finish()),
            Arc::new(self.qual.finish()),
            Arc::new(self.filter.finish()),
        ];
        if self.table.options.info_fields.is_on() {
            columns.push(Arc::new(StructArray::try_new_with_length(info_fields(&self.table.infos), info_arrays, None, self.rows)?));
        }
        if let Some(m) = self.info_other.as_mut() {
            columns.push(Arc::new(m.finish()));
        }
        if self.table.genotypes() {
            let n = self.table.samples.len();
            let rows = self.rows;
            let order = self.table.order.as_deref();
            let mut children: Vec<ArrayRef> = vec![sample_ids(&self.table.samples, rows)?];
            let mut fi = 0;
            for d in &self.table.formats {
                if d.key == "GT" {
                    let gt = self.gt.as_mut().unwrap().finish();
                    let (field, offsets, values, nulls) = gt.into_parts();
                    let values = reorder(values, order, rows)?;
                    children.push(Arc::new(arrow_array::ListArray::try_new(field, offsets, values, nulls)?));
                } else {
                    // Per-sample values become one list per record of n elements.
                    let values = reorder(self.formats[fi].finish()?, order, rows)?;
                    fi += 1;
                    let offsets = arrow_buffer::OffsetBuffer::new(arrow_buffer::ScalarBuffer::from((0..=rows).map(|r| (r * n) as i32).collect::<Vec<_>>()));
                    let field = Arc::new(Field::new("item", values.data_type().clone(), true));
                    children.push(Arc::new(arrow_array::ListArray::try_new(field, offsets, values, None)?));
                }
            }
            if let Some(m) = self.format_other.as_mut() {
                let values: ArrayRef = reorder(Arc::new(m.finish()), order, rows)?;
                let offsets = arrow_buffer::OffsetBuffer::new(arrow_buffer::ScalarBuffer::from((0..=rows).map(|r| (r * n) as i32).collect::<Vec<_>>()));
                let field = Arc::new(Field::new("item", values.data_type().clone(), false));
                children.push(Arc::new(arrow_array::ListArray::try_new(field, offsets, values, None)?));
            }
            let field_major = StructArray::try_new_with_length(genotype_fields(&self.table.formats, self.table.options.format_other.is_on()), children, None, rows)?;
            columns.push(relayout(&field_major, self.table.options.genotype_layout, &self.table.formats, &self.table.samples, self.table.options.format_other.is_on(), rows)?);
        }
        let rows = self.rows;
        self.rows = 0;
        Ok(RecordBatch::try_new_with_options(self.table.schema.clone(), columns, &arrow_array::RecordBatchOptions::new().with_row_count(Some(rows)))?)
    }
}

/// The record's exclusive 0-based end: the largest of the
/// REF end, INFO `END`, `POS + |SVLEN|` for a deletion-like symbolic allele
/// and `start + LEN` over every sample for a `<*>` / `<NON_REF>` block,
/// whatever version the file declares. This is VCF 4.5's definition of `END`
/// and of BCF `rlen`, with `END` standing in for a missing SVLEN or LEN.
///
/// A VCF record's `END` and SVLEN are read from `info_text`, the text of its
/// INFO column, by the rule the tabix line extent uses, so that a region read
/// through an index and the `end` column agree whatever type the header
/// declares for them. A BCF record's are read from its typed values, with a
/// string value read as an integer as the text rule reads it.
fn record_end(
    header: &noodles::vcf::Header,
    info: &dyn noodles::vcf::variant::record::Info,
    info_text: Option<&str>,
    sample_len: impl FnOnce() -> Result<Option<i64>>,
    start: i64,
    ref_len: i64,
    alts: &[&str],
) -> Result<i64> {
    let mut end = match info_text {
        Some(text) => {
            let alts: Vec<&[u8]> = alts.iter().map(|a| a.as_bytes()).collect();
            oxbow_core::tabix::vcf_info_end(text.as_bytes(), &alts, start, ref_len)
        }
        None => typed_info_end(header, info, start, ref_len, alts)?,
    };
    if alts.iter().any(|a| *a == "<*>" || *a == "<NON_REF>") {
        if let Some(l) = sample_len()? {
            end = end.max(start + l);
        }
    }
    Ok(end)
}

/// [`oxbow_core::tabix::vcf_info_end`] for a BCF record's typed INFO values.
fn typed_info_end(header: &noodles::vcf::Header, info: &dyn noodles::vcf::variant::record::Info, start: i64, ref_len: i64, alts: &[&str]) -> Result<i64> {
    let int = |s: &str| s.parse::<i64>().ok();
    let mut end = start + ref_len;
    match info.get(header, "END") {
        Some(Ok(Some(InfoValue::Integer(e)))) => end = end.max(i64::from(e)),
        Some(Ok(Some(InfoValue::String(e)))) => end = end.max(int(&e).unwrap_or(end)),
        _ => {}
    }
    if alts.iter().any(|a| spans_reference(a)) {
        if let Some(Ok(Some(v))) = info.get(header, "SVLEN") {
            let lens: Vec<Option<i64>> = match v {
                InfoValue::Integer(n) => vec![Some(i64::from(n))],
                InfoValue::String(s) => vec![int(&s)],
                InfoValue::Array(InfoArray::Integer(xs)) => {
                    xs.iter().map(|x| x.map(|o| o.map(i64::from))).collect::<std::io::Result<_>>()?
                }
                InfoValue::Array(InfoArray::String(xs)) => {
                    xs.iter().map(|x| x.map(|o| o.and_then(|s| int(&s)))).collect::<std::io::Result<_>>()?
                }
                _ => Vec::new(),
            };
            for (i, a) in alts.iter().enumerate() {
                if let (true, Some(Some(l))) = (spans_reference(a), lens.get(i)) {
                    end = end.max(start + ref_len + l.abs());
                }
            }
        }
    }
    Ok(end)
}

/// One sample of a record: VCF text (its tokens split out), or BCF's typed
/// view of it.
enum SampleSource<'a> {
    Text,
    Typed(Box<dyn noodles::vcf::variant::record::samples::Sample + 'a>),
}

/// The first eight columns of a VCF line, CHROM through INFO: what noodles
/// parses, since the samples are read from the line itself.
fn site_columns(line: &[u8]) -> &[u8] {
    let mut tabs = 0;
    for (i, &b) in line.iter().enumerate() {
        if b == b'\t' {
            tabs += 1;
            if tabs == 8 {
                return &line[..i];
            }
        }
    }
    line
}

/// Field `i` (0-based) of a tab-separated line, without a line ending.
fn line_field(line: &str, i: usize) -> Option<&str> {
    line.trim_end_matches(['\n', '\r']).split('\t').nth(i)
}

/// The line with each empty INFO value or list element replaced by `.`,
/// or `None` when it has none.
fn fill_empty_info(line: &str) -> Option<String> {
    let info = line_field(line, 7)?;
    let empty = |v: &str| v.is_empty() || v.split(',').any(str::is_empty);
    if !info.split(';').any(|f| f.split_once('=').is_some_and(|(_, v)| empty(v))) {
        return None;
    }
    let filled: Vec<String> = info
        .split(';')
        .map(|f| match f.split_once('=') {
            Some((k, v)) => format!("{k}={}", v.split(',').map(|e| if e.is_empty() { "." } else { e }).collect::<Vec<_>>().join(",")),
            None => f.to_string(),
        })
        .collect();
    let line = line.trim_end_matches(['\n', '\r']);
    let mut fields: Vec<&str> = line.split('\t').collect();
    let filled = filled.join(";");
    fields[7] = &filled;
    Some(fields.join("\t"))
}

/// The FORMAT column and the sample columns of a VCF line: the text after
/// the eighth tab, without a line ending; empty for a sites-only line.
fn format_and_samples(line: &str) -> &str {
    let line = line.trim_end_matches(['\n', '\r']);
    match line.match_indices('\t').nth(7) {
        Some((i, _)) => &line[i + 1..],
        None => "",
    }
}

/// The tab-separated sample columns of a VCF record, each split into its
/// `:`-separated tokens in the same pass over the bytes.
struct SampleColumns<'a> {
    text: &'a str,
    pos: usize,
}

impl<'a> SampleColumns<'a> {
    fn new(text: &'a str) -> Self {
        Self { text, pos: 0 }
    }

    /// The next column, with its tokens in `tokens` (none for an empty
    /// column); `None` after the last.
    fn next(&mut self, tokens: &mut Vec<&'a str>) -> Option<&'a str> {
        if self.pos > self.text.len() {
            return None;
        }
        tokens.clear();
        let bytes = self.text.as_bytes();
        let start = self.pos;
        let mut token = start;
        let mut i = start;
        while i < bytes.len() && bytes[i] != b'\t' {
            if bytes[i] == b':' {
                tokens.push(&self.text[token..i]);
                token = i + 1;
            }
            i += 1;
        }
        if i > start {
            tokens.push(&self.text[token..i]);
        }
        self.pos = i + 1;
        Some(&self.text[start..i])
    }
}

/// A VCF GT token as alleles and whether each is phased, as noodles reads
/// it: a separator before the first allele gives its phasing (VCF 4.4);
/// otherwise the first allele is phased unless any separator is `/`.
fn parse_gt(token: &str, out: &mut Vec<(Option<usize>, bool)>) -> Result<()> {
    let b = token.as_bytes();
    let bad = || Error::InvalidData(format!("invalid GT {token:?}"));
    let is_sep = |c: u8| c == b'|' || c == b'/';
    // One allele from `i`: `.` or a decimal index (with the `+` that
    // integer parsing allows), ending at a separator or the end.
    let allele = |i: &mut usize| -> Result<Option<usize>> {
        let start = *i;
        while *i < b.len() && !is_sep(b[*i]) {
            *i += 1;
        }
        match &b[start..*i] {
            b"." => Ok(None),
            [b'+', rest @ ..] | rest if !rest.is_empty() && rest.iter().all(u8::is_ascii_digit) => {
                rest.iter().try_fold(0usize, |n, d| n.checked_mul(10)?.checked_add(usize::from(d - b'0'))).map(Some).ok_or_else(bad)
            }
            _ => Err(bad()),
        }
    };
    let mut i = 0;
    let first_phase = match b.first() {
        Some(b'|') => Some(true),
        Some(b'/') => Some(false),
        _ => None,
    };
    if first_phase.is_some() {
        i = 1;
    }
    let first = allele(&mut i)?;
    let inferred = !b[i..].contains(&b'/');
    out.push((first, first_phase.unwrap_or(inferred)));
    while i < b.len() {
        let phased = b[i] == b'|';
        i += 1;
        out.push((allele(&mut i)?, phased));
    }
    Ok(())
}

/// A BCF INFO value as VCF text: integers in decimal,
/// floats in the shortest text that reads back to the same 32-bit value,
/// list elements separated by commas with `.` for a missing element.
fn render_info(v: &InfoValue<'_>, out: &mut String) -> Result<()> {
    use std::fmt::Write as _;
    match v {
        InfoValue::Integer(n) => write!(out, "{n}").unwrap(),
        InfoValue::Float(x) => write!(out, "{x}").unwrap(),
        InfoValue::Flag => {}
        InfoValue::Character(c) => out.push(*c),
        InfoValue::String(t) => out.push_str(t),
        InfoValue::Array(InfoArray::Integer(xs)) => join(xs.iter(), out)?,
        InfoValue::Array(InfoArray::Float(xs)) => join(xs.iter(), out)?,
        InfoValue::Array(InfoArray::Character(xs)) => join(xs.iter(), out)?,
        InfoValue::Array(InfoArray::String(xs)) => join(xs.iter(), out)?,
    }
    Ok(())
}

/// A BCF FORMAT value as VCF text, as [`render_info`]; a genotype as its
/// alleles with `/` or `|` before each allele after the first, and before
/// the first only when its phasing differs from the phasing VCF infers for
/// it (phased when every other allele is).
fn render_sample(v: &SampleValue<'_>, out: &mut String) -> Result<()> {
    use std::fmt::Write as _;
    match v {
        SampleValue::Integer(n) => write!(out, "{n}").unwrap(),
        SampleValue::Float(x) => write!(out, "{x}").unwrap(),
        SampleValue::Character(c) => out.push(*c),
        SampleValue::String(t) => out.push_str(t),
        SampleValue::Genotype(g) => {
            let items = g.iter().collect::<std::io::Result<Vec<_>>>()?;
            let inferred = items.iter().skip(1).all(|(_, p)| matches!(p, Phasing::Phased));
            for (i, (allele, phasing)) in items.into_iter().enumerate() {
                let phased = matches!(phasing, Phasing::Phased);
                if i > 0 || phased != inferred {
                    out.push(if phased { '|' } else { '/' });
                }
                match allele {
                    Some(a) => write!(out, "{a}").unwrap(),
                    None => out.push('.'),
                }
            }
        }
        SampleValue::Array(SampleArray::Integer(xs)) => join(xs.iter(), out)?,
        SampleValue::Array(SampleArray::Float(xs)) => join(xs.iter(), out)?,
        SampleValue::Array(SampleArray::Character(xs)) => join(xs.iter(), out)?,
        SampleValue::Array(SampleArray::String(xs)) => join(xs.iter(), out)?,
    }
    Ok(())
}

fn join<T: std::fmt::Display>(items: impl Iterator<Item = std::io::Result<Option<T>>>, out: &mut String) -> Result<()> {
    use std::fmt::Write as _;
    for (i, x) in items.enumerate() {
        if i > 0 {
            out.push(',');
        }
        match x? {
            Some(x) => write!(out, "{x}").unwrap(),
            None => out.push('.'),
        }
    }
    Ok(())
}

/// The largest FORMAT `LEN` of a record's samples, from noodles' typed view.
fn max_typed_len(header: &noodles::vcf::Header, samples: &dyn noodles::vcf::variant::record::Samples) -> Result<Option<i64>> {
    let mut max = None;
    if let Some(series) = samples.select(header, "LEN").transpose()? {
        for v in series.iter(header) {
            if let Some(SampleValue::Integer(l)) = v? {
                max = max.max(Some(i64::from(l)));
            }
        }
    }
    Ok(max)
}

/// The largest FORMAT `LEN` of a VCF line's samples, read from its text as
/// noodles reads an Integer: `.` or an empty token is missing.
fn max_text_len(line: &str) -> Result<Option<i64>> {
    let mut columns = SampleColumns::new(format_and_samples(line));
    let mut tokens = Vec::new();
    columns.next(&mut tokens);
    let Some(at) = tokens.iter().position(|k| *k == "LEN") else { return Ok(None) };
    let mut max = None;
    while columns.next(&mut tokens).is_some() {
        match tokens.get(at).copied() {
            None | Some(".") | Some("") => {}
            Some(t) => {
                let l: i32 = t.parse().map_err(|_| Error::InvalidData(format!("LEN {t:?} is not an integer")))?;
                max = max.max(Some(i64::from(l)));
            }
        }
    }
    Ok(max)
}

/// Whether a symbolic ALT allele describes a segment of the reference, so
/// that its SVLEN is a span: `<DEL>`, `<DUP>`, `<INV>`, `<CNV>` and their
/// subtypes. An `<INS>` is not: its SVLEN counts bases that occupy no
/// reference, and a breakend has no SVLEN.
fn spans_reference(alt: &str) -> bool {
    oxbow_core::tabix::vcf_spans_reference(alt.as_bytes())
}

/// The chunk scanner behind [`VcfTable::scan`].
pub struct VcfScanner {
    table: Arc<VcfInner>,
    chrom: String,
    plan: UnionPlan,
}

impl ChunkScanner for VcfScanner {
    fn schema(&self) -> &SchemaRef {
        self.table.schema()
    }

    fn ranges(&self) -> &[ByteRange] {
        &self.plan.ranges
    }

    fn scan_group(&mut self, source: &SparseBuffer, first: usize, count: usize, batch_size: usize, batches: &mut Vec<RecordBatch>) -> Result<ScanStatus> {
        self.table.scan_plan(&self.plan, source, &self.chrom, first, count, batch_size, batches)
    }
}

/// A VCF header as a map: `fileformat`; `contigs`, `infos`, `formats`,
/// `filters` and `alts` keyed by ID, each with its remaining fields;
/// `samples`; and `other`, a list of `(key, value)` pairs for the other `##`
/// lines.
///
/// Inside a line the standard fields come first (`Number`, `Type`,
/// `Description`, `IDX` for INFO and FORMAT; `Description`, `IDX` for
/// FILTER; `Description` for ALT; `length`, `md5`, `URL`, `IDX` for a
/// contig), then the other fields in file order. A contig's `length` is a
/// number; every other value is text, `IDX` included. In `other`, each line
/// of a key is grouped where the key first appears, as noodles holds them.
/// An unstructured value is a string, and a structured value is a map with
/// `ID` first. The maps are written in order, so a Python dict or a JSON
/// object keeps it.
pub struct VcfHeaderDict<'a>(pub &'a noodles::vcf::Header);

/// A field value: text, or a number for a contig's `length`.
enum HeaderValue<'a> {
    Text(&'a str),
    Owned(String),
    Number(usize),
}

impl serde::Serialize for HeaderValue<'_> {
    fn serialize<Z: serde::Serializer>(&self, s: Z) -> std::result::Result<Z::Ok, Z::Error> {
        match self {
            Self::Text(t) => s.serialize_str(t),
            Self::Owned(t) => s.serialize_str(t),
            Self::Number(n) => s.serialize_u64(*n as u64),
        }
    }
}

/// The fields of one structured line, in order.
struct HeaderFields<'a>(Vec<(&'a str, HeaderValue<'a>)>);

impl<'a> HeaderFields<'a> {
    fn new() -> Self {
        Self(Vec::new())
    }
    fn text(mut self, key: &'a str, value: &'a str) -> Self {
        self.0.push((key, HeaderValue::Text(value)));
        self
    }
    fn owned(mut self, key: &'a str, value: String) -> Self {
        self.0.push((key, HeaderValue::Owned(value)));
        self
    }
    fn idx(self, idx: Option<usize>) -> Self {
        match idx {
            Some(i) => self.owned("IDX", i.to_string()),
            None => self,
        }
    }
    fn others<T: AsRef<str> + 'a>(mut self, fields: impl IntoIterator<Item = (&'a T, &'a String)>) -> Self {
        for (k, v) in fields {
            self.0.push((k.as_ref(), HeaderValue::Text(v)));
        }
        self
    }
}

impl serde::Serialize for HeaderFields<'_> {
    fn serialize<Z: serde::Serializer>(&self, s: Z) -> std::result::Result<Z::Ok, Z::Error> {
        use serde::ser::SerializeMap;
        let mut map = s.serialize_map(Some(self.0.len()))?;
        for (k, v) in &self.0 {
            map.serialize_entry(k, v)?;
        }
        map.end()
    }
}

/// Lines keyed by ID, in order.
struct ById<'a>(Vec<(&'a str, HeaderFields<'a>)>);

impl serde::Serialize for ById<'_> {
    fn serialize<Z: serde::Serializer>(&self, s: Z) -> std::result::Result<Z::Ok, Z::Error> {
        use serde::ser::SerializeMap;
        let mut map = s.serialize_map(Some(self.0.len()))?;
        for (k, v) in &self.0 {
            map.serialize_entry(k, v)?;
        }
        map.end()
    }
}

/// An `other` entry: a `(key, value)` pair, written as a two-item tuple.
enum OtherValue<'a> {
    Text(&'a str),
    Map(HeaderFields<'a>),
}

struct OtherPair<'a>(&'a str, OtherValue<'a>);

impl serde::Serialize for OtherPair<'_> {
    fn serialize<Z: serde::Serializer>(&self, s: Z) -> std::result::Result<Z::Ok, Z::Error> {
        use serde::ser::SerializeTuple;
        let mut t = s.serialize_tuple(2)?;
        t.serialize_element(self.0)?;
        match &self.1 {
            OtherValue::Text(v) => t.serialize_element(v)?,
            OtherValue::Map(m) => t.serialize_element(m)?,
        }
        t.end()
    }
}

fn info_number(n: noodles::vcf::header::record::value::map::info::Number) -> String {
    use noodles::vcf::header::record::value::map::info::Number;
    match n {
        Number::Count(n) => n.to_string(),
        Number::AlternateBases => "A".into(),
        Number::ReferenceAlternateBases => "R".into(),
        Number::Samples => "G".into(),
        Number::Unknown => ".".into(),
    }
}

fn format_number(n: noodles::vcf::header::record::value::map::format::Number) -> String {
    use noodles::vcf::header::record::value::map::format::Number;
    match n {
        Number::Count(n) => n.to_string(),
        Number::AlternateBases => "A".into(),
        Number::ReferenceAlternateBases => "R".into(),
        Number::Samples => "G".into(),
        Number::LocalAlternateBases => "LA".into(),
        Number::LocalReferenceAlternateBases => "LR".into(),
        Number::LocalSamples => "LG".into(),
        Number::Ploidy => "P".into(),
        Number::BaseModifications => "M".into(),
        Number::Unknown => ".".into(),
    }
}

impl serde::Serialize for VcfHeaderDict<'_> {
    fn serialize<Z: serde::Serializer>(&self, s: Z) -> std::result::Result<Z::Ok, Z::Error> {
        use noodles::vcf::header::record::value::Collection;
        use serde::ser::SerializeMap;
        let h = self.0;
        let ff = h.file_format();
        let mut map = s.serialize_map(Some(8))?;
        map.serialize_entry("fileformat", &format!("VCFv{}.{}", ff.major(), ff.minor()))?;

        let contigs = h
            .contigs()
            .iter()
            .map(|(id, m)| {
                let mut f = HeaderFields::new();
                if let Some(n) = m.length() {
                    f.0.push(("length", HeaderValue::Number(n)));
                }
                if let Some(v) = m.md5() {
                    f = f.text("md5", v);
                }
                if let Some(v) = m.url() {
                    f = f.text("URL", v);
                }
                (id.as_str(), f.idx(m.idx()).others(m.other_fields()))
            })
            .collect();
        map.serialize_entry("contigs", &ById(contigs))?;

        let infos = h
            .infos()
            .iter()
            .map(|(id, m)| {
                let f = HeaderFields::new()
                    .owned("Number", info_number(m.number()))
                    .owned("Type", m.ty().as_ref().to_string())
                    .text("Description", m.description())
                    .idx(m.idx())
                    .others(m.other_fields());
                (id.as_str(), f)
            })
            .collect();
        map.serialize_entry("infos", &ById(infos))?;

        let formats = h
            .formats()
            .iter()
            .map(|(id, m)| {
                let f = HeaderFields::new()
                    .owned("Number", format_number(m.number()))
                    .owned("Type", m.ty().as_ref().to_string())
                    .text("Description", m.description())
                    .idx(m.idx())
                    .others(m.other_fields());
                (id.as_str(), f)
            })
            .collect();
        map.serialize_entry("formats", &ById(formats))?;

        let filters = h
            .filters()
            .iter()
            .map(|(id, m)| (id.as_str(), HeaderFields::new().text("Description", m.description()).idx(m.idx()).others(m.other_fields())))
            .collect();
        map.serialize_entry("filters", &ById(filters))?;

        let alts = h
            .alternative_alleles()
            .iter()
            .map(|(id, m)| (id.as_str(), HeaderFields::new().text("Description", m.description()).others(m.other_fields())))
            .collect();
        map.serialize_entry("alts", &ById(alts))?;

        let samples: Vec<&str> = h.sample_names().iter().map(String::as_str).collect();
        map.serialize_entry("samples", &samples)?;

        let mut other = Vec::new();
        for (key, collection) in h.other_records() {
            let key = key.as_ref();
            match collection {
                Collection::Unstructured(values) => {
                    other.extend(values.iter().map(|v| OtherPair(key, OtherValue::Text(v))));
                }
                Collection::Structured(maps) => {
                    other.extend(maps.iter().map(|(id, m)| OtherPair(key, OtherValue::Map(HeaderFields::new().text("ID", id).others(m.other_fields())))));
                }
            }
        }
        map.serialize_entry("other", &other)?;
        map.end()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The VCF text path parses sample tokens itself; the typed path goes
    /// through noodles. One record through both must give the same table.
    #[test]
    fn sample_tokens_parse_as_noodles_parses_them() {
        let header = "##fileformat=VCFv4.4\n##contig=<ID=c>\n\
            ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
            ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"a\">\n\
            ##FORMAT=<ID=F,Number=1,Type=Float,Description=\"f\">\n\
            ##FORMAT=<ID=S,Number=1,Type=String,Description=\"s\">\n\
            ##FORMAT=<ID=L,Number=.,Type=String,Description=\"l\">\n\
            #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\tc\td\te\tf\tg\th\n";
        let line = "c\t1\t.\tA\tC,G\t.\t.\t.\tGT:AD:F:S:L\t\
            0/1:1,2,3:0.5:x%3Ay:p%2Cq,r\t|0/1:.:.:.:.\t1|0/2:.,1:1e3:.:.\t/1|0\t.\t./.:.,.:.:%zz:.,q\t1:7\t0|1";
        let inner = VcfInner::new(header.as_bytes(), None, VcfOptions { samples: Select::All, ..Default::default() }).unwrap();
        let mut record = noodles::vcf::Record::default();
        noodles::vcf::io::Reader::new(Cursor::new(line.as_bytes())).read_record(&mut record).unwrap();
        let mut text = VcfBuilder::new(&inner, 1);
        text.push(&record, line.as_bytes()).unwrap();
        let mut typed = VcfBuilder::new(&inner, 1);
        typed.push_variant(&record, None).unwrap();
        let (text, typed) = (text.finish().unwrap(), typed.finish().unwrap());
        assert_eq!(text, typed);

        // An empty value, alone or in a list, in INFO or a sample, reads as
        // missing: the same table as the line with `.` written in.
        for (bad, dotted) in [
            ("1,,3:.:.:.", "1,.,3:.:.:."),
            (":.:.:.", ".:.:.:."),
            (".:.:.:p,", ".:.:.:p,."),
            ("", "."),
        ] {
            let line = |s: &str| format!("c\t1\t.\tA\tC,G\t.\t.\t.\tGT:AD:F:S:L\t0/1:{s}\t0/1\t0/1\t0/1\t0/1\t0/1\t0/1\t0/1");
            let (bad, dotted) = (line(bad), line(dotted));
            noodles::vcf::io::Reader::new(Cursor::new(bad.as_bytes())).read_record(&mut record).unwrap();
            let mut b = VcfBuilder::new(&inner, 1);
            b.push(&record, bad.as_bytes()).unwrap();
            noodles::vcf::io::Reader::new(Cursor::new(dotted.as_bytes())).read_record(&mut record).unwrap();
            let mut d = VcfBuilder::new(&inner, 1);
            d.push_variant(&record, None).unwrap();
            assert_eq!(b.finish().unwrap(), d.finish().unwrap(), "{bad}");
        }
    }

    #[test]
    fn gt_phasing_follows_vcf_4_4() {
        let gt = |t: &str| {
            let mut out = Vec::new();
            parse_gt(t, &mut out).map(|_| out)
        };
        assert_eq!(gt("0/1").unwrap(), [(Some(0), false), (Some(1), false)]);
        assert_eq!(gt("0|1").unwrap(), [(Some(0), true), (Some(1), true)]);
        assert_eq!(gt("1").unwrap(), [(Some(1), true)]);
        assert_eq!(gt("0|1/2").unwrap(), [(Some(0), false), (Some(1), true), (Some(2), false)]);
        assert_eq!(gt("/1|0").unwrap(), [(Some(1), false), (Some(0), true)]);
        assert_eq!(gt(".|.").unwrap(), [(None, true), (None, true)]);
        // noodles parses allele indices as usize, which allows a leading `+`.
        assert_eq!(gt("+1/0").unwrap(), [(Some(1), false), (Some(0), false)]);
        assert!(gt("0|").is_err() && gt("a/1").is_err() && gt("").is_err() && gt("|").is_err() && gt("1.5").is_err());
    }
}

// ------------------------------------------------------------ opening

/// VCF through the open protocol: the header lines from the file's start
/// and the tabix or CSI index beside it, in one round. The index is used
/// only for a BGZF file. A plain-gzip VCF can only be read whole.
pub struct VcfFormat;

impl Format for VcfFormat {
    fn capabilities(&self) -> crate::open::Capabilities {
        crate::open::Capabilities::LOCI
    }

    fn name(&self) -> &'static str {
        "vcf"
    }
    fn companions(&self) -> &'static [CompanionSpec] {
        crate::tabix::TABIX_COMPANIONS
    }
    fn open(&self, size: Option<u64>) -> Result<Opening<Arc<dyn Opened>>> {
        Ok(Opening::new(Box::new(VcfOpening { have: FIRST_READ, asked: false }), size))
    }
}

struct VcfOpening {
    have: u64,
    asked: bool,
}

impl OpenState<Arc<dyn Opened>> for VcfOpening {
    fn step(&mut self, fetched: &Fetched) -> Result<OpenStep<Arc<dyn Opened>>> {
        if !std::mem::replace(&mut self.asked, true) {
            return Ok(first_round(&[Role::Index]));
        }
        let parsed = read_header(fetched, &mut self.have, |b, complete| {
            let enc = encoding(b, complete)?;
            VcfParts::parse(b).map(|p| (p, enc))
        })?;
        let (parts, enc) = match parsed {
            Header::Need(r) => return Ok(OpenStep::Need(vec![r])),
            Header::Parsed(p) => p,
        };
        let index = match enc {
            Encoding::Bgzf => fetched.whole(&Object::Companion(Role::Index)).map(TabixTable::from_index_bytes).transpose()?.map(Arc::new),
            Encoding::Gzip if fetched.whole(&Object::Companion(Role::Index)).is_some() => return Err(crate::lines::index_for_gzip("vcf")),
            _ => None,
        };
        let info = vcf_info("vcf", &parts, if enc == Encoding::Bgzf { companion_outcome(fetched, Role::Index) } else { Some("not used: the file is not BGZF") });
        Ok(OpenStep::Done(Arc::new(VcfOpened { parts, index, size: fetched.end(&Object::Main), info })))
    }
}

/// The facts `info()` gives for a VCF or BCF.
pub(crate) fn vcf_info(format: &str, parts: &VcfParts, index: Option<&str>) -> serde_json::Value {
    let contigs: Vec<(String, Option<u64>)> = parts.header.contigs().iter().map(|(name, c)| (name.to_string(), c.length().map(|l| l as u64))).collect();
    let samples: Vec<&String> = parts.header.sample_names().iter().collect();
    serde_json::json!({ "format": format, "contigs": contigs, "samples": samples, "companions": { "index": index } })
}

/// An opened VCF: its parsed header and index, shared by its tables.
pub struct VcfOpened {
    parts: VcfParts,
    index: Option<Arc<TabixTable>>,
    size: Option<u64>,
    info: serde_json::Value,
}

impl VcfOpened {
    pub fn parts(&self) -> &VcfParts {
        &self.parts
    }

    pub fn index(&self) -> Option<&Arc<TabixTable>> {
        self.index.as_ref()
    }

    /// A table with the declaration in `options`.
    pub fn vcf_table(&self, options: VcfOptions) -> Result<VcfTable> {
        VcfTable::from_parsed(&self.parts, self.index.clone(), options)
    }
}

impl Opened for VcfOpened {
    fn format(&self) -> &'static str {
        "vcf"
    }
    fn size(&self) -> Option<u64> {
        self.size
    }
    fn info(&self) -> &serde_json::Value {
        &self.info
    }
    fn table(&self, options: &str) -> Result<Arc<dyn Table>> {
        Ok(Arc::new(self.vcf_table(parse_options(options, "VCF")?)?))
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}
