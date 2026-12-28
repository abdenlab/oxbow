//! BAM as a mapping onto the alignment record type.

use std::io::{self, Cursor};
use std::sync::Arc;

use arrow_array::builder::{
    BinaryBuilder, Float32Builder, Int32Builder, Int64Builder, ListBuilder,
    MapBuilder, StringBuilder, StringDictionaryBuilder, StructBuilder, UInt8Builder,
    UInt16Builder, UInt32Builder,
};
use arrow_array::types::{Int8Type, Int32Type};
use arrow_array::{ArrayRef, RecordBatch, RecordBatchOptions, StringArray};
use arrow_schema::{DataType, Field, Fields, Schema, SchemaRef};
use noodles::sam::alignment::record::cigar::op::Kind;
use noodles::sam::alignment::record::data::field::{Tag, Value};
use noodles::sam::alignment::record::data::field::value::Array as TagArray;

use crate::index::{BgzfChunkReader, IndexType, Placed, UnionPlan, chunk_byte_ranges};
use crate::open::{CompanionSpec, Fetched, Format, Header, Name, Object, OpenState, Opened, Opening, Role, Step as OpenStep, companion_outcome, first_round, parse_options, read_header, FIRST_READ};
use crate::options::{Coords, Region, Select, Table};
use crate::scan::{ChunkScan, ChunkScanner, Scan, ScanOptions, ScanStatus};
use crate::scan::{Compression, SequentialScan, StreamReader};
use crate::source::{ByteRange, SparseBuffer};
use crate::{Error, Result};

/// The CIGAR operation characters, in BAM code order, so that the
/// dictionary index is the BAM op code.
const CIGAR_OPS: [&str; 9] = ["M", "I", "D", "N", "S", "H", "P", "=", "X"];

/// Each packed sequence byte as its two bases, so a sequence decodes a
/// byte at a time.
const BASE_PAIRS: [[u8; 2]; 256] = {
    const BASES: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
    let mut t = [[0u8; 2]; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = [BASES[i >> 4], BASES[i & 0xf]];
        i += 1;
    }
    t
};

/// A declared tag: its two-letter name and SAM type code (`i`, `Z`, `B:C`, …).
/// Deserializes from `["NM", "i"]`, `{"name": "NM", "code": "i"}`, or the
/// common form `{"name": "NM", "type": "int"}`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TagDef {
    pub name: String,
    pub code: String,
}

impl<'de> serde::Deserialize<'de> for TagDef {
    fn deserialize<D: serde::Deserializer<'de>>(d: D) -> std::result::Result<Self, D::Error> {
        #[derive(serde::Deserialize)]
        struct Obj {
            name: String,
            code: String,
        }
        #[derive(serde::Deserialize)]
        #[serde(untagged)]
        enum Raw {
            Tuple(String, String),
            Common(crate::declare::FieldSpec),
            Object(Obj),
        }
        // Read through a JSON value, so that an entry of no known form is
        // reported as itself, with the forms that are accepted.
        let value = serde_json::Value::deserialize(d)?;
        let raw = Raw::deserialize(&value).map_err(|_| {
            serde::de::Error::custom(format!(
                "a tag is (name, SAM type code) such as (\"NM\", \"i\"), {{\"name\": ..., \"code\": ...}}, \
                 or {{\"name\": ..., \"type\": ..., \"list\": ...}} with type \"string\", \"int\", \"float\" \
                 or \"bytes\"; got {value}"
            ))
        })?;
        Ok(match raw {
            Raw::Tuple(name, code) => TagDef { name, code },
            Raw::Common(spec) => TagDef { code: spec.to_sam_code().map_err(serde::de::Error::custom)?, name: spec.name },
            Raw::Object(o) => TagDef { name: o.name, code: o.code },
        })
    }
}

/// How a BAM is opened: the tag declaration (`"*"` is an error, since no
/// header declares tags; declare them or discover them), the catch-all,
/// the projection and the coordinate label.
#[derive(Debug, Clone, Default, serde::Deserialize)]
#[serde(default)]
pub struct BamOptions {
    pub tags: Select<TagDef>,
    #[serde(alias = "tagsOther")]
    /// The tag catch-all: `"*"` (every undeclared tag), a list, an
    /// exclusion, or `null`/`false` for none.
    pub tags_other: Select<String>,
    pub coords: Coords,
}

/// A BAM opened with its index and declaration: a cheap handle over shared
/// state, so that every scan can hold what it needs.
#[derive(Debug, Clone)]
pub struct BamTable {
    /// Every declared column, for a scan that selects its own.
    full: Arc<BamInner>,
    /// The table's default selection.
    inner: Arc<BamInner>,
    coords: Coords,
    schema: SchemaRef,
}

impl BamTable {
    /// With the BAI or CSI index, or without one: then only a whole scan
    /// (`Region::All`) is possible.
    pub fn open(header_bytes: &[u8], index_bytes: Option<&[u8]>, opts: BamOptions) -> Result<Self> {
        let index = index_bytes.map(crate::bai::read_index).transpose()?.map(Arc::new);
        Self::open_with_index(header_bytes, index, opts)
    }

    /// Open over an index already parsed, shared with other handles on the
    /// file, or over none.
    pub fn open_with_index(header_bytes: &[u8], index: Option<Arc<IndexType>>, opts: BamOptions) -> Result<Self> {
        let mut base = BamInner::from_header_bytes(header_bytes, Vec::new(), Select::Omit)?;
        base.index = index;
        Self::from_parsed(&base, opts)
    }

    /// A table over a file already parsed: `base`'s header, data start and
    /// index, shared, with the declaration in `opts`. Nothing is parsed.
    pub fn from_parsed(base: &BamInner, opts: BamOptions) -> Result<Self> {
        let full = base.declare(declared_tags(opts.tags)?, opts.tags_other)?;
        let (full, inner) = full.with_default(&None)?;
        let schema = opts.coords.label(inner.schema(), POSITIONS);
        Ok(Self { full, inner, coords: opts.coords, schema })
    }

    /// The table's parsed parts with every declared column.
    pub fn inner(&self) -> &Arc<BamInner> {
        &self.full
    }

    pub fn header(&self) -> &noodles::sam::Header {
        &self.inner.header
    }

    /// The header text as the file holds it.
    pub fn header_text(&self) -> &str {
        self.inner.header_text()
    }

    pub fn index(&self) -> Option<&Arc<IndexType>> {
        self.inner.index.as_ref()
    }

    pub fn has_index(&self) -> bool {
        self.inner.index.is_some()
    }

    fn index_required(&self) -> Result<&Arc<IndexType>> {
        self.index().ok_or_else(|| Error::InvalidInput("a region query needs the BAI or CSI index; without one the file can only be scanned whole".into()))
    }

    /// The index's count of unplaced unmapped records, when it keeps one.
    pub fn unmapped_count(&self) -> Option<u64> {
        self.index().and_then(|i| i.unplaced_unmapped_record_count())
    }

    /// The byte range of each index chunk for a region, in file order.
    pub fn plan(&self, chrom: &str, start: u64, end: u64) -> Result<Vec<ByteRange>> {
        self.inner.plan(self.index_required()?, chrom, start, end)
    }

    /// The index chunks of a region.
    pub fn chunks(&self, chrom: &str, start: u64, end: u64) -> Result<Vec<crate::index::VirtualRange>> {
        self.inner.chunks(self.index_required()?, chrom, start, end)
    }

    /// Scan a whole region from a source holding every planned range.
    pub fn scan_source(&self, chrom: &str, start: u64, end: u64, source: &SparseBuffer, batch_size: usize) -> Result<Vec<RecordBatch>> {
        self.inner.scan_source(self.index_required()?, chrom, start, end, source, batch_size)
    }
}

impl Table for BamTable {
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn schema(&self) -> &SchemaRef {
        &self.schema
    }

    fn contigs(&self) -> Vec<(String, Option<u64>)> {
        self.inner.contigs().into_iter().map(|(n, l)| (n, Some(l))).collect()
    }

    /// Each record names its contig by an ID into the header's dictionary.
    fn contigs_complete(&self) -> bool {
        true
    }

    fn scan(&self, region: &Region, opts: &ScanOptions) -> Result<Box<dyn Scan>> {
        Ok(self.coords.apply(self.scan_canonical(region, opts)?, POSITIONS))
    }

    fn scan_union(&self, chrom: &str, intervals: &[(i64, i64)], opts: &ScanOptions) -> Result<Box<dyn Scan>> {
        let intervals = crate::options::indexed_union(chrom, intervals)?;
        let inner = BamInner::for_scan(&self.full, &self.inner, opts)?;
        let scan = inner.scan(self.index_required()?, chrom, intervals, opts.clone())?;
        Ok(self.coords.apply(scan, POSITIONS))
    }

    /// Reference sequence ids are header order. The unplaced unmapped
    /// records are a partition of their own, unless the index counts none
    /// or `within` narrows the scan (they have no locus to lie in).
    fn partitions(&self, n: usize, within: Option<&crate::locus::LocusSet>) -> Result<Option<Vec<crate::partition::Partition>>> {
        let Some(index) = self.index() else { return Ok(None) };
        let declared = self.inner.contigs();
        let contigs: Vec<_> = declared.iter().enumerate().map(|(id, (name, length))| crate::partition::IndexedContig { name, length: Some(*length), id }).collect();
        let mut out = crate::partition::split_by_index(index, &contigs, n, within);
        if within.is_none() && index.unplaced_unmapped_record_count() != Some(0) && self.inner.data_start.is_some() {
            out.push(crate::partition::Partition { parts: vec![crate::partition::Part::Unplaced], bytes: 0 });
        }
        Ok(Some(out))
    }

    fn estimate_bytes(&self, region: &Region) -> Result<Option<u64>> {
        let (Region::Locus { .. }, Some(index)) = (region, self.index()) else { return Ok(None) };
        let (chrom, start, end) = region.indexed()?;
        Ok(Some(crate::index::union_size(self.inner.plan(index, chrom, start, end)?)))
    }
}

impl BamTable {
    fn scan_canonical(&self, region: &Region, opts: &ScanOptions) -> Result<Box<dyn Scan>> {
        let data_start = || self.inner.data_start.ok_or_else(|| Error::InvalidInput("the header was not read from the file, so the first record's offset is unknown".into()));
        let inner = BamInner::for_scan(&self.full, &self.inner, opts)?;
        match region {
            Region::Locus { .. } => {
                let (chrom, start, end) = region.indexed()?;
                inner.scan(self.index_required()?, chrom, vec![(start, end)], opts.clone())
            }
            Region::All => {
                let (offset, skip) = data_start()?;
                Ok(inner.sequential(offset, skip, false, opts))
            }
            Region::Unplaced => {
                let (offset, skip) = match self.index_required()?.unplaced_start() {
                    Some(v) => (v.compressed(), v.uncompressed() as usize),
                    None => data_start()?,
                };
                Ok(inner.sequential(offset, skip, true, opts))
            }
        }
    }
}

/// The sequential shape over BAM records: every record from an offset, or
/// only the unplaced ones.
struct BamStreamReader {
    table: Arc<BamInner>,
    unplaced_only: bool,
}

impl StreamReader for BamStreamReader {
    fn schema(&self) -> &SchemaRef {
        self.table.schema()
    }

    fn consume(&mut self, bytes: &[u8], eof: bool, batch_size: usize, batches: &mut Vec<RecordBatch>) -> Result<usize> {
        let mut builder = BatchBuilder::new(&self.table, batch_size);
        let mut record = noodles::bam::Record::default();
        let mut i = 0;
        while bytes.len() - i >= 4 {
            let n = u32::from_le_bytes(bytes[i..i + 4].try_into().unwrap()) as usize;
            if bytes.len() - i < 4 + n {
                break;
            }
            let mut reader = noodles::bam::io::Reader::from(Cursor::new(&bytes[i..i + 4 + n]));
            if reader.read_record(&mut record)? == 0 {
                break;
            }
            i += 4 + n;
            if self.unplaced_only && record.reference_sequence_id().is_some() {
                continue;
            }
            builder.push(&record)?;
            if builder.len() >= batch_size {
                batches.push(builder.finish()?);
            }
        }
        if builder.len() > 0 {
            batches.push(builder.finish()?);
        }
        if eof && i < bytes.len() {
            return Err(Error::InvalidData(format!("{} bytes of a truncated record at the end", bytes.len() - i)));
        }
        Ok(i)
    }

    fn finish(&mut self, _batches: &mut Vec<RecordBatch>) -> Result<()> {
        Ok(())
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum TagType {
    Char,
    Int,
    Float,
    Str,
    Hex,
    IntArray,
    FloatArray,
}

impl TagType {
    fn parse(code: &str) -> Result<Self> {
        Ok(match code {
            "A" => Self::Char,
            "c" | "C" | "s" | "S" | "i" | "I" => Self::Int,
            "f" => Self::Float,
            "Z" => Self::Str,
            "H" => Self::Hex,
            "B:c" | "B:C" | "B:s" | "B:S" | "B:i" | "B:I" => Self::IntArray,
            "B:f" => Self::FloatArray,
            _ => return Err(Error::InvalidInput(format!("unknown SAM tag type {code:?}"))),
        })
    }

    fn arrow_type(self) -> DataType {
        match self {
            Self::Char | Self::Str => DataType::Utf8,
            Self::Int => DataType::Int64,
            Self::Float => DataType::Float32,
            Self::Hex => DataType::Binary,
            Self::IntArray => DataType::List(Arc::new(Field::new("item", DataType::Int64, false))),
            Self::FloatArray => {
                DataType::List(Arc::new(Field::new("item", DataType::Float32, false)))
            }
        }
    }
}

/// The tags a declaration names, or `None` when it leaves the `tags`
/// column out (`null` or `false`). `"*"` and an exclusion are errors,
/// since no header declares tags.
pub(crate) fn declared_tags(tags: Select<TagDef>) -> Result<Option<Vec<TagDef>>> {
    match tags {
        Select::All | Select::Except(_) => Err(Error::InvalidInput("SAM tags are not declared by a header, so \"*\" selects none: list the tags, or read the undeclared ones in the tags_other column".into())),
        Select::Omit => Ok(None),
        Select::Some(v) => Ok(Some(v)),
    }
}

/// A BAM file's declared schema: the header, the tag declaration, and
/// whether the `tags_other` catch-all is offered; the index once opened.
/// Cheap to clone: the header, its text and the index are shared.
#[derive(Debug, Clone)]
pub struct BamInner {
    header: Arc<noodles::sam::Header>,
    /// Where the records begin: the compressed offset of the block holding
    /// the header's end, and the decoded bytes to skip inside it. Known
    /// when the header was read from the file. For an uncompressed BAM
    /// the byte after the header, with nothing to skip.
    data_start: Option<(u64, usize)>,
    /// Whether the file is an uncompressed BAM: its records follow the
    /// header with no BGZF framing, so no index can address them.
    raw: bool,
    /// The header text as the file holds it (rendered, when built from a
    /// parsed header).
    header_text: Arc<str>,
    tags: Vec<(TagDef, TagType)>,
    /// Whether the `tags` column is present. A declaration of no tags
    /// (`[]`) keeps it as a struct with no fields; `null` leaves it out.
    tags_on: bool,
    tags_other: Select<String>,
    schema: SchemaRef,
    want: Want,
    /// The projected column order, when `project` chose one.
    order: Option<Vec<String>>,
    index: Option<Arc<IndexType>>,
}

/// Which columns a table builds (a declaration is a projection).
/// Everything by default; `BamTable::project` narrows it.
#[derive(Debug, Clone, Copy)]
struct Want {
    name: bool,
    sequence: bool,
    quality_scores: bool,
    chrom: bool,
    start: bool,
    end: bool,
    strand: bool,
    mapping_quality: bool,
    cigar: bool,
    flags: bool,
    mate_chrom: bool,
    mate_start: bool,
    template_length: bool,
    tags: bool,
    tags_other: bool,
}

impl Want {
    const ALL: Want = Want {
        name: true, sequence: true, quality_scores: true, chrom: true, start: true, end: true, strand: true,
        mapping_quality: true, cigar: true, flags: true, mate_chrom: true, mate_start: true, template_length: true,
        tags: true, tags_other: true,
    };
    const NONE: Want = Want {
        name: false, sequence: false, quality_scores: false, chrom: false, start: false, end: false, strand: false,
        mapping_quality: false, cigar: false, flags: false, mate_chrom: false, mate_start: false, template_length: false,
        tags: false, tags_other: false,
    };

    fn slot(&mut self, column: &str) -> Option<&mut bool> {
        Some(match column {
            "name" => &mut self.name,
            "sequence" => &mut self.sequence,
            "quality_scores" => &mut self.quality_scores,
            "chrom" => &mut self.chrom,
            "start" => &mut self.start,
            "end" => &mut self.end,
            "strand" => &mut self.strand,
            "mapping_quality" => &mut self.mapping_quality,
            "cigar" => &mut self.cigar,
            "flags" => &mut self.flags,
            "mate_chrom" => &mut self.mate_chrom,
            "mate_start" => &mut self.mate_start,
            "template_length" => &mut self.template_length,
            "tags" => &mut self.tags,
            "tags_other" => &mut self.tags_other,
            _ => return None,
        })
    }
}

/// The header text as the file holds it: after the magic and `l_text`,
/// trailing NULs dropped. An `UnexpectedEof` means `bytes` ends first.
fn raw_header_text(bytes: &[u8]) -> Result<String> {
    use std::io::Read;
    let mut reader = crate::text::decoded(bytes);
    let mut magic = [0u8; 4];
    reader.read_exact(&mut magic)?;
    if &magic != b"BAM\x01" {
        return Err(Error::InvalidData("not a BAM file (bad magic)".into()));
    }
    let mut len = [0u8; 4];
    reader.read_exact(&mut len)?;
    let mut text = vec![0u8; i32::from_le_bytes(len).max(0) as usize];
    reader.read_exact(&mut text)?;
    Ok(String::from_utf8_lossy(&text).trim_end_matches('\0').to_string())
}

impl BamInner {
    /// Reads the header from the start of the file, BGZF or uncompressed.
    /// `bytes` must cover the whole header; an `UnexpectedEof` error means
    /// fetch more.
    pub fn from_header_bytes(bytes: &[u8], tags: Vec<TagDef>, tags_other: Select<String>) -> Result<Self> {
        use crate::text::{is_bgzf, is_gzip};
        if is_gzip(bytes) && !is_bgzf(bytes) {
            return Err(Error::InvalidInput("this BAM is gzip but not BGZF; recompress it with bgzip, or write it with samtools".into()));
        }
        let header_text = raw_header_text(bytes)?;
        let raw = !is_gzip(bytes);
        let (header, data_start) = if raw {
            let mut reader = noodles::bam::io::Reader::from(Cursor::new(bytes));
            let header = reader.read_header()?;
            (header, (reader.get_ref().position(), 0))
        } else {
            let mut reader = noodles::bam::io::Reader::from(noodles::bgzf::io::Reader::new(Cursor::new(bytes)));
            let header = reader.read_header()?;
            let start = reader.get_ref().virtual_position();
            (header, (start.compressed(), start.uncompressed() as usize))
        };
        let mut inner = Self::with_text(header, header_text, tags, tags_other)?;
        inner.data_start = Some(data_start);
        inner.raw = raw;
        Ok(inner)
    }

    /// Whether the file is an uncompressed BAM.
    pub fn is_raw(&self) -> bool {
        self.raw
    }

    /// From a parsed header; its text is rendered from it.
    pub fn new(header: noodles::sam::Header, tags: Vec<TagDef>, tags_other: Select<String>) -> Result<Self> {
        let mut rendered = Vec::new();
        noodles::sam::io::Writer::new(&mut rendered).write_header(&header)?;
        Self::with_text(header, String::from_utf8_lossy(&rendered).into_owned(), tags, tags_other)
    }

    pub fn with_text(header: noodles::sam::Header, header_text: String, tags: Vec<TagDef>, tags_other: Select<String>) -> Result<Self> {
        let tags = tags
            .into_iter()
            .map(|def| TagType::parse(&def.code).map(|t| (def, t)))
            .collect::<Result<Vec<_>>>()?;
        let schema = Arc::new(build_schema(&tags, true, tags_other.is_on()));
        Ok(Self { header: Arc::new(header), data_start: None, raw: false, header_text: header_text.into(), tags, tags_on: true, tags_other, schema, want: Want::ALL, order: None, index: None })
    }

    /// An inner over this one's parsed parts (the same header, header
    /// text, data start and index, shared) with `tags` and `tags_other`
    /// declared, building every column. `tags` of `None` leaves the `tags`
    /// column out.
    pub fn declare(&self, tags: Option<Vec<TagDef>>, tags_other: Select<String>) -> Result<Self> {
        let tags_on = tags.is_some();
        let tags = tags
            .unwrap_or_default()
            .into_iter()
            .map(|def| TagType::parse(&def.code).map(|t| (def, t)))
            .collect::<Result<Vec<_>>>()?;
        let schema = Arc::new(build_schema(&tags, tags_on, tags_other.is_on()));
        let mut want = Want::ALL;
        want.tags = tags_on;
        Ok(Self {
            header: self.header.clone(),
            data_start: self.data_start,
            raw: self.raw,
            header_text: self.header_text.clone(),
            tags,
            tags_on,
            tags_other,
            schema,
            want,
            order: None,
            index: self.index.clone(),
        })
    }

    /// Whether two inners share their parsed header and index.
    pub fn shares_parts(&self, other: &Self) -> bool {
        let index = match (&self.index, &other.index) {
            (Some(a), Some(b)) => Arc::ptr_eq(a, b),
            (None, None) => true,
            _ => false,
        };
        Arc::ptr_eq(&self.header, &other.header) && Arc::ptr_eq(&self.header_text, &other.header_text) && index
    }

    /// The index, once set.
    pub fn index(&self) -> Option<&Arc<IndexType>> {
        self.index.as_ref()
    }

    pub(crate) fn set_index(&mut self, index: Option<Arc<IndexType>>) {
        self.index = index;
    }

    /// The full inner and the table's default selection of it: `columns`
    /// when the options name them, else the full inner itself.
    pub(crate) fn with_default(self, columns: &Option<Vec<String>>) -> Result<(Arc<Self>, Arc<Self>)> {
        let full = Arc::new(self);
        let default = match columns {
            Some(c) => Arc::new(full.as_ref().clone().project(c)?),
            None => full.clone(),
        };
        Ok((full, default))
    }

    /// What a scan builds with: `full` projected to the scan's own
    /// columns, or else the table's `default`.
    pub(crate) fn for_scan(full: &Arc<Self>, default: &Arc<Self>, opts: &ScanOptions) -> Result<Arc<Self>> {
        match &opts.columns {
            Some(c) => Ok(Arc::new(full.as_ref().clone().project(c)?)),
            None => Ok(default.clone()),
        }
    }

    /// Build only `columns`, in the order asked: the work for every other
    /// column is skipped. An unknown or repeated column, or `tags` or
    /// `tags_other` when the declaration leaves it out, is an error.
    pub fn project(mut self, columns: &[String]) -> Result<Self> {
        let mut want = Want::NONE;
        let full = build_schema(&self.tags, self.tags_on, self.tags_other.is_on());
        let mut fields: Vec<Field> = Vec::with_capacity(columns.len());
        for c in columns {
            match want.slot(c) {
                Some(slot) if *slot => return Err(Error::InvalidInput(format!("column {c:?} is projected twice"))),
                Some(slot) if (c != "tags_other" || self.tags_other.is_on()) && (c != "tags" || self.tags_on) => *slot = true,
                _ => return Err(Error::InvalidInput(format!("no column {c:?} to project"))),
            }
            fields.push(full.field_with_name(c)?.clone());
        }
        self.schema = Arc::new(Schema::new(fields).with_metadata(full.metadata().clone()));
        self.want = want;
        self.order = Some(columns.to_vec());
        Ok(self)
    }

    pub fn schema(&self) -> &SchemaRef {
        &self.schema
    }

    pub fn header(&self) -> &noodles::sam::Header {
        &self.header
    }

    /// The header text as the file holds it.
    pub fn header_text(&self) -> &str {
        &self.header_text
    }

    /// Reference sequence names and lengths, in `@SQ` order.
    pub fn contigs(&self) -> Vec<(String, u64)> {
        self.header
            .reference_sequences()
            .iter()
            .map(|(name, rs)| (name.to_string(), rs.length().get() as u64))
            .collect()
    }

    pub fn reference_sequence_id(&self, chrom: &str) -> Result<usize> {
        self.header
            .reference_sequences()
            .get_index_of(chrom.as_bytes())
            .ok_or_else(|| Error::InvalidInput(format!("unknown reference sequence {chrom:?}")))
    }

    /// The index chunks that may hold records overlapping the 0-based
    /// half-open region.
    pub fn chunks(&self, index: &IndexType, chrom: &str, start: u64, end: u64) -> Result<Vec<crate::index::VirtualRange>> {
        let id = self.reference_sequence_id(chrom)?;
        index.query(id, start, end)
    }

    /// Plan: the compressed byte ranges to fetch for a region.
    pub fn plan(&self, index: &IndexType, chrom: &str, start: u64, end: u64) -> Result<Vec<ByteRange>> {
        let chunks = self.chunks(index, chrom, start, end)?;
        Ok(chunk_byte_ranges(&chunks, &index.block_starts(self.reference_sequence_id(chrom)?)))
    }

    /// Scan chunks `[first, first + count)` of the plan, in file order, from
    /// a source that holds their bytes, appending batches of at most
    /// `batch_size` rows. Stops early once a record starts at or past `end`:
    /// a BAI/CSI-indexed file is coordinate-sorted, so every later chunk is
    /// past the region too. Returns how many chunks were consumed and whether
    /// the region is complete.
    pub fn scan_chunks(
        &self,
        index: &IndexType,
        chrom: &str,
        start: u64,
        end: u64,
        source: &SparseBuffer,
        batch_size: usize,
        first: usize,
        count: usize,
        batches: &mut Vec<RecordBatch>,
    ) -> Result<ScanStatus> {
        let id = self.reference_sequence_id(chrom)?;
        let plan = UnionPlan::of_chunks(start, end, &self.chunks(index, chrom, start, end)?);
        self.scan_plan(id, &plan, source, batch_size, first, count, batches)
    }

    /// `scan_chunks` over a plan, for the records that
    /// overlap any of the intervals of `plan`.
    #[allow(clippy::too_many_arguments)]
    fn scan_plan(
        &self,
        id: usize,
        plan: &UnionPlan,
        source: &SparseBuffer,
        batch_size: usize,
        first: usize,
        count: usize,
        batches: &mut Vec<RecordBatch>,
    ) -> Result<ScanStatus> {
        let chunks = &plan.chunks;
        let last = chunks.len().min(first + count);
        let mut builder = BatchBuilder::new(self, batch_size);
        let mut record = noodles::bam::Record::default();
        let mut scanned = 0;
        let mut done = last >= chunks.len();
        'chunks: for chunk in &chunks[first..last] {
            scanned += 1;
            let bgzf = noodles::bgzf::io::Reader::new(source.reader());
            let mut reader = noodles::bam::io::Reader::from(BgzfChunkReader::new(bgzf, vec![chunk.range]));
            loop {
                if reader.read_record(&mut record)? == 0 {
                    break;
                }
                let Some(pos) = record.alignment_start().transpose()? else { continue };
                if record.reference_sequence_id().transpose()? != Some(id) {
                    continue;
                }
                let start = pos.get() as u64 - 1;
                match plan.place(chunk, start, || Ok(start + reference_span(&record)?))? {
                    Placed::Keep => {}
                    Placed::Skip => continue,
                    Placed::ChunkDone => break,
                    Placed::Done => {
                        done = true;
                        break 'chunks;
                    }
                }
                builder.push(&record)?;
                if builder.len() >= batch_size {
                    batches.push(builder.finish()?);
                }
            }
        }
        if builder.len() > 0 || (done && batches.is_empty()) {
            batches.push(builder.finish()?);
        }
        Ok(ScanStatus { scanned, done })
    }

    /// The sequential shape from byte `offset`, skipping `skip` decoded bytes
    /// of its block: every record, or the unplaced ones only.
    pub fn sequential(self: &Arc<Self>, offset: u64, skip: usize, unplaced_only: bool, opts: &ScanOptions) -> Box<dyn Scan> {
        let reader = BamStreamReader { table: self.clone(), unplaced_only };
        let compression = if self.raw { Compression::None } else { Compression::Gzip };
        Box::new(SequentialScan::new(Box::new(reader), compression, offset, skip, opts))
    }

    /// A scan of the records of `chrom` that overlap any of the sorted,
    /// disjoint `intervals`: per-query state driven by the plan-and-step
    /// protocol of [`crate::scan`].
    pub fn scan(self: &Arc<Self>, index: &Arc<IndexType>, chrom: &str, intervals: Vec<(u64, u64)>, opts: ScanOptions) -> Result<Box<dyn Scan>> {
        let id = self.reference_sequence_id(chrom)?;
        let plan = index.plan_union(id, intervals, &opts)?;
        let scanner = BamScanner { table: self.clone(), id, plan };
        Ok(Box::new(ChunkScan::new(scanner, opts)))
    }

    /// Scan a whole region from a source holding every planned range.
    pub fn scan_source(
        &self,
        index: &IndexType,
        chrom: &str,
        start: u64,
        end: u64,
        source: &SparseBuffer,
        batch_size: usize,
    ) -> Result<Vec<RecordBatch>> {
        let mut batches = Vec::new();
        self.scan_chunks(index, chrom, start, end, source, batch_size, 0, usize::MAX, &mut batches)?;
        Ok(batches)
    }
}

/// The chunk scanner behind [`BamTable::scan`].
pub struct BamScanner {
    table: Arc<BamInner>,
    id: usize,
    plan: UnionPlan,
}

impl ChunkScanner for BamScanner {
    fn schema(&self) -> &SchemaRef {
        self.table.schema()
    }

    fn ranges(&self) -> &[ByteRange] {
        &self.plan.ranges
    }

    fn scan_group(&mut self, source: &SparseBuffer, first: usize, count: usize, batch_size: usize, batches: &mut Vec<RecordBatch>) -> Result<ScanStatus> {
        self.table.scan_plan(self.id, &self.plan, source, batch_size, first, count, batches)
    }
}

/// Reference span of a CIGAR: the bases of the reference it consumes.
fn reference_span(record: &noodles::bam::Record) -> io::Result<u64> {
    let mut span = 0u64;
    for op in record.cigar().iter() {
        let op = op?;
        if matches!(op.kind(), Kind::Match | Kind::Deletion | Kind::Skip | Kind::SequenceMatch | Kind::SequenceMismatch) {
            span += op.len() as u64;
        }
    }
    Ok(span)
}

/// The position columns of the alignment schema: the only
/// columns that 1-based output shifts and labels. A tag is never shifted.
pub const POSITIONS: &[&str] = &["start", "mate_start"];

fn build_schema(tags: &[(TagDef, TagType)], tags_on: bool, tags_other: bool) -> Schema {
    let chrom_type = DataType::Dictionary(Box::new(DataType::Int32), Box::new(DataType::Utf8));
    let mut fields = vec![
        Field::new("name", DataType::Utf8, true),
        Field::new("sequence", DataType::Utf8, true),
        Field::new("quality_scores", DataType::List(Arc::new(Field::new("item", DataType::UInt8, false))), true),
        Field::new("chrom", chrom_type.clone(), true),
        Field::new("start", DataType::Int64, true),
        Field::new("end", DataType::Int64, true),
        Field::new("strand", DataType::Dictionary(Box::new(DataType::Int8), Box::new(DataType::Utf8)), true),
        Field::new("mapping_quality", DataType::UInt8, true),
        Field::new("cigar", DataType::List(Arc::new(Field::new("item", cigar_op_type(), false))), true),
        Field::new("flags", DataType::UInt16, false),
        Field::new("mate_chrom", chrom_type, true),
        Field::new("mate_start", DataType::Int64, true),
        Field::new("template_length", DataType::Int32, false),
    ];
    if tags_on {
        fields.push(Field::new("tags", DataType::Struct(tag_fields(tags)), false));
    }
    if tags_other {
        fields.push(Field::new("tags_other", tags_other_type(), false));
    }
    crate::options::schema_id(Schema::new(fields), "alignment/0.1")
}

fn cigar_op_type() -> DataType {
    DataType::Struct(Fields::from(vec![
        Field::new("op", DataType::Dictionary(Box::new(DataType::Int8), Box::new(DataType::Utf8)), false),
        Field::new("len", DataType::UInt32, false),
    ]))
}

fn tag_fields(tags: &[(TagDef, TagType)]) -> Fields {
    Fields::from(tags.iter().map(|(def, t)| Field::new(&def.name, t.arrow_type(), true)).collect::<Vec<_>>())
}

fn tags_other_type() -> DataType {
    DataType::Map(
        Arc::new(Field::new(
            "entries",
            DataType::Struct(Fields::from(vec![
                Field::new("key", DataType::Utf8, false),
                Field::new("value", DataType::Utf8, true),
            ])),
            false,
        )),
        false,
    )
}

enum TagBuilder {
    Str(StringBuilder),
    Int(Int64Builder),
    Float(Float32Builder),
    Hex(BinaryBuilder),
    IntArray(ListBuilder<Int64Builder>),
    FloatArray(ListBuilder<Float32Builder>),
}

impl TagBuilder {
    fn new(t: TagType) -> Self {
        match t {
            TagType::Char | TagType::Str => Self::Str(StringBuilder::new()),
            TagType::Int => Self::Int(Int64Builder::new()),
            TagType::Float => Self::Float(Float32Builder::new()),
            TagType::Hex => Self::Hex(BinaryBuilder::new()),
            TagType::IntArray => Self::IntArray(ListBuilder::new(Int64Builder::new()).with_field(Field::new("item", DataType::Int64, false))),
            TagType::FloatArray => Self::FloatArray(ListBuilder::new(Float32Builder::new()).with_field(Field::new("item", DataType::Float32, false))),
        }
    }

    fn append_null(&mut self) {
        match self {
            Self::Str(b) => b.append_null(),
            Self::Int(b) => b.append_null(),
            Self::Float(b) => b.append_null(),
            Self::Hex(b) => b.append_null(),
            Self::IntArray(b) => b.append(false),
            Self::FloatArray(b) => b.append(false),
        }
    }

    fn append(&mut self, tag: Tag, value: &Value<'_>) -> Result<()> {
        let mismatch = || Error::InvalidData(format!("tag {} has type {:?}, not its declared type", String::from_utf8_lossy(tag.as_ref()), value.ty()));
        match (self, value) {
            (Self::Str(b), Value::Character(c)) => b.append_value((*c as char).to_string()),
            (Self::Str(b), Value::String(s)) => b.append_value(utf8(s)?),
            (Self::Int(b), v) => b.append_value(v.as_int().ok_or_else(mismatch)?),
            (Self::Float(b), Value::Float(f)) => b.append_value(*f),
            // An integer under an `f` declaration matches
            // when `Float32` represents it exactly, and is converted.
            (Self::Float(b), v) if v.as_int().is_some() => {
                let i = v.as_int().unwrap();
                let f = i as f32;
                if f as i64 != i {
                    return Err(mismatch());
                }
                b.append_value(f)
            }
            (Self::Hex(b), Value::Hex(h)) => b.append_value(decode_hex(h).ok_or_else(mismatch)?),
            (Self::IntArray(b), Value::Array(a)) => {
                let values = b.values();
                match a {
                    TagArray::Int8(xs) => for x in xs.iter() { values.append_value(x? as i64) },
                    TagArray::UInt8(xs) => for x in xs.iter() { values.append_value(x? as i64) },
                    TagArray::Int16(xs) => for x in xs.iter() { values.append_value(x? as i64) },
                    TagArray::UInt16(xs) => for x in xs.iter() { values.append_value(x? as i64) },
                    TagArray::Int32(xs) => for x in xs.iter() { values.append_value(x? as i64) },
                    TagArray::UInt32(xs) => for x in xs.iter() { values.append_value(x? as i64) },
                    TagArray::Float(_) => return Err(mismatch()),
                }
                b.append(true);
            }
            (Self::FloatArray(b), Value::Array(TagArray::Float(xs))) => {
                for x in xs.iter() {
                    b.values().append_value(x?);
                }
                b.append(true);
            }
            _ => return Err(mismatch()),
        }
        Ok(())
    }

    fn finish(&mut self) -> ArrayRef {
        match self {
            Self::Str(b) => Arc::new(b.finish()),
            Self::Int(b) => Arc::new(b.finish()),
            Self::Float(b) => Arc::new(b.finish()),
            Self::Hex(b) => Arc::new(b.finish()),
            Self::IntArray(b) => Arc::new(b.finish()),
            Self::FloatArray(b) => Arc::new(b.finish()),
        }
    }
}

fn decode_hex(h: &[u8]) -> Option<Vec<u8>> {
    if h.len() % 2 != 0 {
        return None;
    }
    h.chunks(2)
        .map(|pair| {
            let s = std::str::from_utf8(pair).ok()?;
            u8::from_str_radix(s, 16).ok()
        })
        .collect()
}

/// A `Z` value as UTF-8; invalid UTF-8 is an error, not replaced.
fn utf8(s: &[u8]) -> Result<&str> {
    std::str::from_utf8(s).map_err(|_| Error::InvalidData("invalid UTF-8 in a Z tag".into()))
}

/// SAM text of a tag value, `TYPE:VALUE`, for `tags_other`.
fn tag_text(value: &Value<'_>) -> io::Result<String> {
    Ok(match value {
        Value::Character(c) => format!("A:{}", *c as char),
        Value::Int8(_) | Value::UInt8(_) | Value::Int16(_) | Value::UInt16(_) | Value::Int32(_) | Value::UInt32(_) => {
            format!("i:{}", value.as_int().unwrap())
        }
        Value::Float(f) => format!("f:{f}"),
        Value::String(s) => format!("Z:{}", utf8(s).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e.to_string()))?),
        Value::Hex(h) => format!("H:{}", String::from_utf8_lossy(h)),
        Value::Array(a) => {
            let (sub, items): (char, Vec<String>) = match a {
                TagArray::Int8(xs) => ('c', xs.iter().map(|x| x.map(|v| v.to_string())).collect::<io::Result<_>>()?),
                TagArray::UInt8(xs) => ('C', xs.iter().map(|x| x.map(|v| v.to_string())).collect::<io::Result<_>>()?),
                TagArray::Int16(xs) => ('s', xs.iter().map(|x| x.map(|v| v.to_string())).collect::<io::Result<_>>()?),
                TagArray::UInt16(xs) => ('S', xs.iter().map(|x| x.map(|v| v.to_string())).collect::<io::Result<_>>()?),
                TagArray::Int32(xs) => ('i', xs.iter().map(|x| x.map(|v| v.to_string())).collect::<io::Result<_>>()?),
                TagArray::UInt32(xs) => ('I', xs.iter().map(|x| x.map(|v| v.to_string())).collect::<io::Result<_>>()?),
                TagArray::Float(xs) => ('f', xs.iter().map(|x| x.map(|v| v.to_string())).collect::<io::Result<_>>()?),
            };
            let mut s = format!("B:{sub}");
            for item in items {
                s.push(',');
                s.push_str(&item);
            }
            s
        }
    })
}

/// A SAM text record's RNAME and RNEXT, with `=` read as the RNAME.
type TextContigs<'r> = (Option<&'r [u8]>, Option<&'r [u8]>);

/// A contig name as SAM text holds it, which must be UTF-8.
fn contig_name(n: Option<&[u8]>) -> Result<Option<&str>> {
    n.map(|n| std::str::from_utf8(n).map_err(|_| Error::InvalidData(format!("contig name {:?} is not UTF-8", String::from_utf8_lossy(n))))).transpose()
}

pub(crate) struct BatchBuilder<'a> {
    table: &'a BamInner,
    names: Vec<String>,
    name: Option<StringBuilder>,
    sequence: Option<StringBuilder>,
    quality_scores: Option<ListBuilder<UInt8Builder>>,
    chrom: Option<StringDictionaryBuilder<Int32Type>>,
    start: Option<Int64Builder>,
    end: Option<Int64Builder>,
    strand: Option<StringDictionaryBuilder<Int8Type>>,
    mapping_quality: Option<UInt8Builder>,
    cigar: Option<ListBuilder<StructBuilder>>,
    flags: Option<UInt16Builder>,
    mate_chrom: Option<StringDictionaryBuilder<Int32Type>>,
    mate_start: Option<Int64Builder>,
    template_length: Option<Int32Builder>,
    tags: Option<Vec<TagBuilder>>,
    tags_other: Option<MapBuilder<StringBuilder, StringBuilder>>,
    // Reused for each record's decoded bases.
    bases: Vec<u8>,
    /// Records come from CRAM: an unmapped read with no stored mapping
    /// quality reads as 0 (as htslib gives it, so that a CRAM gives the
    /// table of the BAM it came from; in SAM text an absent value means
    /// 255), and a read's bases are checked for the zeros the CRAM reference
    /// adapter puts outside the fetched windows.
    cram: bool,
    rows: usize,
}

impl<'a> BatchBuilder<'a> {
    pub(crate) fn new(table: &'a BamInner, capacity: usize) -> Self {
        let names: Vec<String> = table.contigs().into_iter().map(|(n, _)| n).collect();
        let dictionary = StringArray::from(names.iter().map(String::as_str).collect::<Vec<_>>());
        let chrom_builder = || {
            StringDictionaryBuilder::<Int32Type>::new_with_dictionary(capacity, &dictionary)
                .expect("reference names are unique")
        };
        let strand = StringDictionaryBuilder::<Int8Type>::new_with_dictionary(capacity, &StringArray::from(vec!["+", "-"]))
            .expect("fixed dictionary");
        let op_dictionary = StringArray::from(CIGAR_OPS.to_vec());
        let cigar = ListBuilder::new(StructBuilder::new(
            match cigar_op_type() {
                DataType::Struct(f) => f,
                _ => unreachable!(),
            },
            vec![
                Box::new(StringDictionaryBuilder::<Int8Type>::new_with_dictionary(capacity, &op_dictionary).expect("fixed dictionary")),
                Box::new(UInt32Builder::new()),
            ],
        ))
        .with_field(Field::new("item", cigar_op_type(), false));
        let w = table.want;
        Self {
            table,
            names,
            name: w.name.then(StringBuilder::new),
            sequence: w.sequence.then(StringBuilder::new),
            quality_scores: w.quality_scores.then(|| ListBuilder::new(UInt8Builder::new()).with_field(Field::new("item", DataType::UInt8, false))),
            chrom: w.chrom.then(chrom_builder),
            start: w.start.then(|| Int64Builder::with_capacity(capacity)),
            end: w.end.then(|| Int64Builder::with_capacity(capacity)),
            strand: w.strand.then_some(strand),
            mapping_quality: w.mapping_quality.then(|| UInt8Builder::with_capacity(capacity)),
            cigar: w.cigar.then_some(cigar),
            flags: w.flags.then(|| UInt16Builder::with_capacity(capacity)),
            mate_chrom: w.mate_chrom.then(chrom_builder),
            mate_start: w.mate_start.then(|| Int64Builder::with_capacity(capacity)),
            template_length: w.template_length.then(|| Int32Builder::with_capacity(capacity)),
            tags: w.tags.then(|| table.tags.iter().map(|(_, t)| TagBuilder::new(*t)).collect()),
            tags_other: (table.tags_other.is_on() && w.tags_other).then(|| MapBuilder::new(None, StringBuilder::new(), StringBuilder::new())),
            bases: Vec::new(),
            cram: false,
            rows: 0,
        }
    }

    /// For CRAM records (see the `cram` field).
    pub(crate) fn cram(mut self) -> Self {
        self.cram = true;
        self
    }

    pub(crate) fn len(&self) -> usize {
        self.rows
    }

    /// Push a BAM record, reading its packed sequence, quality scores and
    /// CIGAR directly.
    pub(crate) fn push(&mut self, record: &noodles::bam::Record) -> Result<()> {
        self.push_alignment(record, Some(record), None)
    }

    /// Push a CRAM record through the `sam::alignment::Record` trait. Its
    /// contigs are IDs into the header's dictionary.
    pub(crate) fn push_record<R: noodles::sam::alignment::Record>(&mut self, record: &R) -> Result<()> {
        self.push_alignment(record, None, None)
    }

    /// Push a SAM text record. Its RNAME and RNEXT are read as names, so a
    /// contig that `@SQ` leaves out is read too, and added to the `chrom`
    /// and `mate_chrom` dictionaries when it is first met.
    pub(crate) fn push_sam(&mut self, record: &noodles::sam::Record) -> Result<()> {
        let names = (record.reference_sequence_name().map(|n| n.as_ref()), record.mate_reference_sequence_name().map(|n| n.as_ref()));
        self.push_alignment(record, None, Some(names))
    }

    /// Push one record. `names` holds the record's contig and mate contig
    /// as the text names them; without it, they are IDs into the header.
    fn push_alignment<R: noodles::sam::alignment::Record>(&mut self, record: &R, bam: Option<&noodles::bam::Record>, names: Option<TextContigs>) -> Result<()> {
        let header = &self.table.header;
        let names_of = &self.names;
        let (chrom, mate_chrom): (Option<&str>, Option<&str>) = match names {
            Some((c, m)) => (contig_name(c)?, contig_name(m)?),
            None => (
                record.reference_sequence_id(header).transpose()?.map(|id| names_of[id].as_str()),
                match &self.mate_chrom {
                    Some(_) => record.mate_reference_sequence_id(header).transpose()?.map(|id| names_of[id].as_str()),
                    None => None,
                },
            ),
        };
        let flags = record.flags()?;
        if let Some(b) = &mut self.name {
            match record.name() {
                Some(n) => b.append_value(std::str::from_utf8(n).map_err(|_| Error::InvalidData(format!("read name {:?} is not UTF-8", String::from_utf8_lossy(n))))?),
                None => b.append_null(),
            }
        }
        if let Some(b) = &mut self.sequence {
            self.bases.clear();
            match bam {
                Some(bam) => {
                    let seq = bam.sequence();
                    self.bases.extend(seq.as_ref().iter().flat_map(|&b| BASE_PAIRS[b as usize]));
                    self.bases.truncate(seq.len());
                }
                None => self.bases.extend(record.sequence().iter()),
            }
            // A CRAM read rebuilt from reference bases outside the windows the
            // scan was given would carry the adapter's zeros. The windows come
            // from the index's slice spans, so this means an index that does
            // not match its file.
            if self.cram && self.bases.contains(&0) {
                let name = record.name().map(|n| String::from_utf8_lossy(n).into_owned()).unwrap_or_default();
                return Err(Error::InvalidData(format!("read {name:?} was rebuilt from reference bases outside the windows the .crai names: is the index out of date?")));
            }
            if self.bases.is_empty() {
                b.append_null();
            } else {
                b.append_value(std::str::from_utf8(&self.bases).map_err(|_| Error::InvalidData("sequence is not ASCII".into()))?);
            }
        }
        if let Some(b) = &mut self.quality_scores {
            // BAM marks absent quality scores with 0xff; SAM text with `*`,
            // which reads as none.
            match bam {
                Some(bam) => {
                    let qual = bam.quality_scores();
                    let qual = qual.as_ref();
                    if qual.is_empty() || qual.iter().all(|&q| q == 0xff) {
                        b.append(false);
                    } else {
                        b.values().append_slice(qual);
                        b.append(true);
                    }
                }
                None => {
                    let qual = record.quality_scores();
                    if qual.is_empty() {
                        b.append(false);
                    } else {
                        for q in qual.iter() {
                            b.values().append_value(q?);
                        }
                        b.append(true);
                    }
                }
            }
        }

        // Placement: a record may name a reference without a position (SAM
        // allows RNAME with POS 0), so `chrom` can be known when `start` is not.
        let pos = record.alignment_start().transpose()?;
        let placed = chrom.zip(pos);
        if let Some(b) = &mut self.chrom {
            b.append_option(chrom);
        }
        if let Some(b) = &mut self.start {
            b.append_option(placed.map(|(_, p)| p.get() as i64 - 1));
        }
        let cigar = match bam {
            Some(bam) => CigarView::Bam(bam.cigar()),
            None => CigarView::Any(record.cigar()),
        };
        if let Some(b) = &mut self.end {
            b.append_option(match placed {
                Some((_, p)) => Some(p.get() as i64 - 1 + cigar.span()? as i64),
                None => None,
            });
        }
        if let Some(b) = &mut self.strand {
            match placed {
                Some(_) => b.append_value(if flags.is_reverse_complemented() { "-" } else { "+" }),
                None => b.append_null(),
            }
        }
        if let Some(b) = &mut self.mapping_quality {
            // 255 means unavailable, which is null. noodles gives
            // None for it in BAM and SAM text but 255 from CRAM.
            let q = match record.mapping_quality().transpose()? {
                None if self.cram && flags.is_unmapped() => Some(0),
                q => q.map(u8::from).filter(|&q| q != 255),
            };
            b.append_option(q);
        }

        if let Some(b) = &mut self.cigar {
            if cigar.is_empty() {
                b.append(false);
            } else {
                let s = b.values();
                cigar.each(|op| {
                    s.field_builder::<StringDictionaryBuilder<Int8Type>>(0).unwrap().append_value(CIGAR_OPS[op.kind() as usize]);
                    s.field_builder::<UInt32Builder>(1).unwrap().append_value(op.len() as u32);
                    s.append(true);
                })?;
                b.append(true);
            }
        }
        if let Some(b) = &mut self.flags {
            b.append_value(flags.bits());
        }
        if let Some(b) = &mut self.mate_chrom {
            b.append_option(mate_chrom);
        }
        if let Some(b) = &mut self.mate_start {
            b.append_option(record.mate_alignment_start().transpose()?.map(|p| p.get() as i64 - 1));
        }
        if let Some(b) = &mut self.template_length {
            b.append_value(record.template_length()?);
        }

        if self.tags.is_some() || self.tags_other.is_some() {
            let data = match bam {
                Some(bam) => DataView::Bam(bam.data()),
                None => DataView::Any(record.data()),
            };
            // A `CG` tag that supplied the CIGAR (the record's
            // own CIGAR field held the `kSmN` placeholder, which noodles has
            // already swapped out) is consumed, not a tag.
            let cg = Tag::from(*b"CG");
            let cg_consumed = match data.get(&cg) {
                Some(Ok(Value::Array(TagArray::UInt32(xs)))) => cigar_equals_cg(cigar.as_dyn(), &*xs)?,
                _ => false,
            };
            if let Some(tags) = &mut self.tags {
                for ((def, _), builder) in self.table.tags.iter().zip(tags.iter_mut()) {
                    let tag = Tag::from([def.name.as_bytes()[0], def.name.as_bytes()[1]]);
                    match data.get(&tag) {
                        Some(_) if cg_consumed && tag == cg => builder.append_null(),
                        Some(value) => builder.append(tag, &value?)?,
                        None => builder.append_null(),
                    }
                }
            }
            if let Some(other) = self.tags_other.as_mut() {
                let mut seen: Vec<Tag> = Vec::new();
                for item in data.iter() {
                    let (tag, value) = item?;
                    // SAM forbids a repeated tag. It is an error here,
                    // since the map cannot hold both.
                    if seen.contains(&tag) {
                        return Err(Error::InvalidData(format!("tag {} appears twice", String::from_utf8_lossy(tag.as_ref()))));
                    }
                    seen.push(tag);
                    if cg_consumed && tag == cg {
                        continue;
                    }
                    if self.table.tags.iter().any(|(def, _)| def.name.as_bytes() == tag.as_ref()) {
                        continue;
                    }
                    let name = String::from_utf8_lossy(tag.as_ref());
                    if !self.table.tags_other.admits(&name) {
                        continue;
                    }
                    other.keys().append_value(String::from_utf8_lossy(tag.as_ref()));
                    other.values().append_value(tag_text(&value)?);
                }
                other.append(true)?;
            }
        }
        self.rows += 1;
        Ok(())
    }

    pub(crate) fn finish(&mut self) -> Result<RecordBatch> {
        // Built in schema order, then emitted in the projected order.
        let mut built: Vec<(&str, ArrayRef)> = Vec::with_capacity(15);
        macro_rules! push {
            ($name:literal, $b:expr) => {
                if let Some(b) = $b.as_mut() {
                    built.push(($name, Arc::new(b.finish())));
                }
            };
        }
        push!("name", self.name);
        push!("sequence", self.sequence);
        push!("quality_scores", self.quality_scores);
        push!("chrom", self.chrom);
        push!("start", self.start);
        push!("end", self.end);
        push!("strand", self.strand);
        push!("mapping_quality", self.mapping_quality);
        push!("cigar", self.cigar);
        push!("flags", self.flags);
        push!("mate_chrom", self.mate_chrom);
        push!("mate_start", self.mate_start);
        push!("template_length", self.template_length);
        if let Some(tags) = self.tags.as_mut() {
            let tag_arrays: Vec<ArrayRef> = tags.iter_mut().map(TagBuilder::finish).collect();
            built.push(("tags", Arc::new(arrow_array::StructArray::try_new_with_length(tag_fields(&self.table.tags), tag_arrays, None, self.rows)?)));
        }
        push!("tags_other", self.tags_other);
        let columns: Vec<ArrayRef> = match &self.table.order {
            Some(order) => order.iter().map(|n| built.iter().find(|(b, _)| b == n).expect("projected column was built").1.clone()).collect(),
            None => built.into_iter().map(|(_, a)| a).collect(),
        };
        let rows = self.rows;
        self.rows = 0;
        Ok(RecordBatch::try_new_with_options(
            self.table.schema.clone(),
            columns,
            &RecordBatchOptions::new().with_row_count(Some(rows)),
        )?)
    }
}


/// A record's CIGAR: BAM's own, read directly, or any record's through the
/// alignment record trait. BAM is the hot path, and reading it through the
/// trait (a boxed CIGAR and a boxed iterator per record) cost about a
/// quarter of a full-column scan.
enum CigarView<'r> {
    Bam(noodles::bam::record::Cigar<'r>),
    Any(Box<dyn noodles::sam::alignment::record::Cigar + 'r>),
}

impl CigarView<'_> {
    fn is_empty(&self) -> bool {
        match self {
            Self::Bam(c) => c.is_empty(),
            Self::Any(c) => c.is_empty(),
        }
    }

    fn as_dyn(&self) -> &dyn noodles::sam::alignment::record::Cigar {
        match self {
            Self::Bam(c) => c,
            Self::Any(c) => c.as_ref(),
        }
    }

    /// Call `f` with each operation, in order.
    fn each(&self, mut f: impl FnMut(noodles::sam::alignment::record::cigar::Op)) -> io::Result<()> {
        match self {
            Self::Bam(c) => {
                for op in c.iter() {
                    f(op?);
                }
            }
            Self::Any(c) => {
                for op in c.iter() {
                    f(op?);
                }
            }
        }
        Ok(())
    }

    /// The reference bases the operations consume.
    fn span(&self) -> io::Result<u64> {
        let mut span = 0u64;
        self.each(|op| {
            if matches!(op.kind(), Kind::Match | Kind::Deletion | Kind::Skip | Kind::SequenceMatch | Kind::SequenceMismatch) {
                span += op.len() as u64;
            }
        })?;
        Ok(span)
    }
}

/// A record's tags: BAM's own, read directly, or any record's through the
/// alignment record trait (see [`CigarView`]).
enum DataView<'r> {
    Bam(noodles::bam::record::Data<'r>),
    Any(Box<dyn noodles::sam::alignment::record::Data<'r> + 'r>),
}

impl<'r> DataView<'r> {
    fn get(&self, tag: &Tag) -> Option<io::Result<Value<'r>>> {
        match self {
            Self::Bam(d) => d.get(tag),
            Self::Any(d) => d.get(tag),
        }
    }

    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<(Tag, Value<'r>)>> + 'r> {
        match self {
            Self::Bam(d) => Box::new(d.iter()),
            Self::Any(d) => d.iter(),
        }
    }
}

/// Whether the decoded CIGAR is the one a `CG:B,I` tag carries, operation by
/// operation (each element is `len << 4 | op`, BAM's own encoding).
fn cigar_equals_cg(
    cigar: &dyn noodles::sam::alignment::record::Cigar,
    xs: &dyn noodles::sam::alignment::record::data::field::value::array::Values<'_, u32>,
) -> Result<bool> {
    if cigar.len() != xs.len() {
        return Ok(false);
    }
    for (op, x) in cigar.iter().zip(xs.iter()) {
        let (op, x) = (op?, x?);
        if (x & 0xf) as usize != op.kind() as usize || (x >> 4) as usize != op.len() {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Parse one SAM text line into `record`.
pub(crate) fn read_sam_line(line: &[u8], record: &mut noodles::sam::Record) -> Result<()> {
    noodles::sam::io::Reader::new(Cursor::new(line)).read_record(record)?;
    Ok(())
}

// ------------------------------------------------------------ opening

/// BAM through the open protocol: the header from the file's start, and
/// the BAI or CSI index beside it, in one round.
pub struct BamFormat;

static BAM_COMPANIONS: &[CompanionSpec] = &[CompanionSpec {
    role: Role::Index,
    names: &[Name::Append(".bai"), Name::Append(".csi"), Name::Replace { extension: ".bam", with: ".bai" }, Name::Replace { extension: ".bam", with: ".csi" }],
}];

impl Format for BamFormat {
    fn capabilities(&self) -> crate::open::Capabilities {
        crate::open::Capabilities::ALIGNMENTS
    }

    fn name(&self) -> &'static str {
        "bam"
    }
    fn companions(&self) -> &'static [CompanionSpec] {
        BAM_COMPANIONS
    }
    fn open(&self, size: Option<u64>) -> Result<Opening<Arc<dyn Opened>>> {
        Ok(Opening::new(Box::new(BamOpening { have: FIRST_READ, asked: false }), size))
    }
}

struct BamOpening {
    have: u64,
    asked: bool,
}

impl OpenState<Arc<dyn Opened>> for BamOpening {
    fn step(&mut self, fetched: &Fetched) -> Result<OpenStep<Arc<dyn Opened>>> {
        if !std::mem::replace(&mut self.asked, true) {
            return Ok(first_round(&[Role::Index]));
        }
        let mut base = match read_header(fetched, &mut self.have, |b, _| BamInner::from_header_bytes(b, Vec::new(), Select::Omit))? {
            Header::Need(r) => return Ok(OpenStep::Need(vec![r])),
            Header::Parsed(b) => b,
        };
        // An uncompressed BAM has no BGZF blocks for an index to address.
        let outcome = if base.is_raw() {
            Some("not used: the file is not BGZF")
        } else {
            let index = fetched.whole(&Object::Companion(Role::Index)).map(crate::bai::read_index).transpose()?.map(Arc::new);
            base.set_index(index);
            companion_outcome(fetched, Role::Index)
        };
        let info = serde_json::json!({
            "format": "bam",
            "contigs": base.contigs(),
            "unplaced": base.index().and_then(|i| i.unplaced_unmapped_record_count()),
            "companions": { "index": outcome },
        });
        Ok(OpenStep::Done(Arc::new(BamOpened { base, size: fetched.end(&Object::Main), info })))
    }
}

/// An opened BAM: its parsed header and index, shared by its tables.
pub struct BamOpened {
    base: BamInner,
    size: Option<u64>,
    info: serde_json::Value,
}

impl BamOpened {
    /// The parsed header, its text, the data start and the index.
    pub fn base(&self) -> &BamInner {
        &self.base
    }

    /// A table with the declaration in `opts`.
    pub fn bam_table(&self, opts: BamOptions) -> Result<BamTable> {
        BamTable::from_parsed(&self.base, opts)
    }
}

impl Opened for BamOpened {
    fn format(&self) -> &'static str {
        "bam"
    }
    fn size(&self) -> Option<u64> {
        self.size
    }
    fn info(&self) -> &serde_json::Value {
        &self.info
    }
    fn table(&self, options: &str) -> Result<Arc<dyn Table>> {
        Ok(Arc::new(self.bam_table(parse_options(options, "BAM")?)?))
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}
