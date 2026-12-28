//! GFF3 and GTF lines as mappings onto the feature record type.

use std::borrow::Cow;
use std::sync::Arc;

use arrow_array::builder::{
    Float32Builder, Int64Builder, ListBuilder, StringBuilder, StringDictionaryBuilder, StructBuilder, UInt8Builder,
};
use arrow_array::types::{Int8Type, Int32Type};
use arrow_array::{ArrayRef, RecordBatch, StringArray, StructArray};
use arrow_schema::{DataType, Field, Fields, Schema, SchemaRef};

use crate::adapt::{maybe_project, project_schema};
use crate::options::{Coords, Region, Select, Table};
use crate::scan::{Compression, Scan, ScanOptions, SequentialScan};
use crate::tabix::{LineBuilder, LineFormat, LineRole, TabixTable, TextLinesReader, index_contigs, index_required};
use crate::text::{percent_decode, utf8};
use crate::{Error, Result};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Flavor {
    Gff3,
    Gtf,
}

fn pair_type() -> DataType {
    DataType::Struct(Fields::from(vec![Field::new("key", DataType::Utf8, false), Field::new("value", DataType::Utf8, false)]))
}

/// A declared attribute key and its kind: a string key
/// holds one value per row, a list key every value in source order.
/// Deserializes from `"gene_name"` (a string key), `["Dbxref", "list"]` /
/// `["gene_name", "string"]`, or the common form
/// `{"name": "Dbxref", "type": "string", "list": true}`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AttrSpec {
    pub key: String,
    pub list: bool,
}

impl AttrSpec {
    pub fn string(key: &str) -> Self {
        Self { key: key.into(), list: false }
    }

    pub fn list(key: &str) -> Self {
        Self { key: key.into(), list: true }
    }

    fn data_type(&self) -> DataType {
        if self.list { DataType::List(Arc::new(Field::new("item", DataType::Utf8, false))) } else { DataType::Utf8 }
    }
}

impl<'de> serde::Deserialize<'de> for AttrSpec {
    fn deserialize<D: serde::Deserializer<'de>>(d: D) -> std::result::Result<Self, D::Error> {
        #[derive(serde::Deserialize)]
        #[serde(untagged)]
        enum Raw {
            Key(String),
            Pair(String, String),
            Common(crate::declare::FieldSpec),
        }
        // Read through a JSON value, so that an entry of no known form is
        // reported as itself, with the forms that are accepted.
        let value = serde_json::Value::deserialize(d)?;
        let raw = Raw::deserialize(&value).map_err(|_| {
            serde::de::Error::custom(format!(
                "an attribute is a key (\"gene_id\"), (key, \"string\" or \"list\"), \
                 or {{\"name\": ..., \"type\": \"string\", \"list\": ...}}; got {value}"
            ))
        })?;
        match raw {
            Raw::Key(key) => Ok(Self { key, list: false }),
            Raw::Common(spec) => Ok(Self { list: spec.to_gff_list().map_err(serde::de::Error::custom)?, key: spec.name }),
            Raw::Pair(key, kind) => match kind.as_str() {
                "string" => Ok(Self { key, list: false }),
                "list" => Ok(Self { key, list: true }),
                other => Err(serde::de::Error::custom(format!("attribute kind is \"string\" or \"list\", not {other:?}"))),
            },
        }
    }
}

/// The feature schema. `attributes` is present when `attributes` is true,
/// as a struct of the declared keys, which may be none.
pub fn gxf_schema(keys: &[AttrSpec], attributes: bool) -> Schema {
    let dict = |k: DataType| DataType::Dictionary(Box::new(k), Box::new(DataType::Utf8));
    let mut fields = vec![
        Field::new("chrom", dict(DataType::Int32), false),
        Field::new("start", DataType::Int64, false),
        Field::new("end", DataType::Int64, false),
        Field::new("strand", dict(DataType::Int8), true),
        Field::new("type", DataType::Utf8, false),
        Field::new("id", DataType::Utf8, true),
        Field::new("parent_ids", DataType::List(Arc::new(Field::new("item", DataType::Utf8, false))), false),
        Field::new("phase", DataType::UInt8, true),
        Field::new("source", DataType::Utf8, true),
        Field::new("score", DataType::Float32, true),
    ];
    if attributes {
        fields.push(Field::new("attributes", DataType::Struct(attribute_fields(keys)), true));
    }
    fields.push(Field::new("attributes_other", DataType::List(Arc::new(Field::new("item", pair_type(), false))), false));
    crate::options::schema_id(Schema::new(fields), "feature/0.1")
}

fn attribute_fields(keys: &[AttrSpec]) -> Fields {
    Fields::from(keys.iter().map(|k| Field::new(&k.key, k.data_type(), true)).collect::<Vec<_>>())
}

/// One declared key's builder: its one value, or its list of values.
enum AttrBuilder {
    Str(StringBuilder),
    List(ListBuilder<StringBuilder>),
}

impl AttrBuilder {
    fn new(spec: &AttrSpec) -> Self {
        if spec.list {
            Self::List(ListBuilder::new(StringBuilder::new()).with_field(Field::new("item", DataType::Utf8, false)))
        } else {
            Self::Str(StringBuilder::new())
        }
    }

    fn append(&mut self, key: &str, values: &[&str]) -> Result<()> {
        match self {
            Self::Str(b) => match values {
                [] => b.append_null(),
                [v] => b.append_value(v),
                _ => return Err(Error::InvalidData(format!("attribute {key} is declared as a string but has {} values", values.len()))),
            },
            Self::List(b) => {
                for v in values {
                    b.values().append_value(v);
                }
                b.append(!values.is_empty());
            }
        }
        Ok(())
    }

    fn finish(&mut self) -> ArrayRef {
        match self {
            Self::Str(b) => Arc::new(b.finish()),
            Self::List(b) => Arc::new(b.finish()),
        }
    }
}

/// Builds feature-record batches from GFF3 or GTF lines.
pub struct GxfBuilder {
    flavor: Flavor,
    keys: Vec<AttrSpec>,
    /// Whether the `attributes` column is built.
    attributes_on: bool,
    schema: SchemaRef,
    chrom: StringDictionaryBuilder<Int32Type>,
    start: Int64Builder,
    end: Int64Builder,
    strand: StringDictionaryBuilder<Int8Type>,
    kind: StringBuilder,
    id: StringBuilder,
    parent_ids: ListBuilder<StringBuilder>,
    source: StringBuilder,
    score: Float32Builder,
    phase: UInt8Builder,
    pairs: ListBuilder<StructBuilder>,
    attributes: Vec<AttrBuilder>,
    /// Which undeclared keys the catch-all gathers.
    other: crate::options::Select<String>,
    rows: usize,
}

impl GxfBuilder {
    /// Gather only the undeclared keys `other` admits into `attributes_other`;
    /// by default, every one.
    pub fn select_other(mut self, other: crate::options::Select<String>) -> Self {
        self.other = other;
        self
    }

    /// Build the `attributes` column, or leave it out. By default it is
    /// built when some key is declared; with `true` and no keys it is a
    /// struct with no fields.
    pub fn keep_attributes(mut self, on: bool) -> Self {
        self.attributes_on = on;
        self.schema = Arc::new(gxf_schema(&self.keys, on));
        self
    }

    pub fn new(flavor: Flavor, contigs: &[String], keys: &[AttrSpec], capacity: usize) -> Result<Self> {
        let dictionary = StringArray::from(contigs.iter().map(String::as_str).collect::<Vec<_>>());
        let pairs = ListBuilder::new(StructBuilder::new(
            match pair_type() {
                DataType::Struct(f) => f,
                _ => unreachable!(),
            },
            vec![Box::new(StringBuilder::new()), Box::new(StringBuilder::new())],
        ))
        .with_field(Field::new("item", pair_type(), false));
        Ok(Self {
            flavor,
            keys: keys.to_vec(),
            attributes_on: !keys.is_empty(),
            schema: Arc::new(gxf_schema(keys, !keys.is_empty())),
            chrom: StringDictionaryBuilder::<Int32Type>::new_with_dictionary(capacity, &dictionary).map_err(Error::Arrow)?,
            start: Int64Builder::with_capacity(capacity),
            end: Int64Builder::with_capacity(capacity),
            strand: StringDictionaryBuilder::<Int8Type>::new_with_dictionary(capacity, &StringArray::from(vec!["+", "-", "?"])).map_err(Error::Arrow)?,
            kind: StringBuilder::new(),
            id: StringBuilder::new(),
            parent_ids: ListBuilder::new(StringBuilder::new()).with_field(Field::new("item", DataType::Utf8, false)),
            source: StringBuilder::new(),
            score: Float32Builder::new(),
            phase: UInt8Builder::new(),
            pairs,
            attributes: keys.iter().map(AttrBuilder::new).collect(),
            other: crate::options::Select::All,
            rows: 0,
        })
    }

    pub fn schema(&self) -> &SchemaRef {
        &self.schema
    }

    pub fn len(&self) -> usize {
        self.rows
    }

    pub fn is_empty(&self) -> bool {
        self.rows == 0
    }

    /// Push one feature line (nine tab-separated columns).
    pub fn push<'a>(&mut self, line: &'a [u8]) -> Result<()> {
        let mut fields: [&'a [u8]; 9] = [&[]; 9];
        let mut split = line.split(|&b| b == b'\t');
        for (i, f) in fields.iter_mut().enumerate() {
            *f = split.next().ok_or_else(|| Error::InvalidData(format!("feature line has {i} columns, not 9")))?;
        }
        let flavor = self.flavor;
        let text = |f: &'a [u8]| -> Result<Cow<'a, str>> {
            match flavor {
                Flavor::Gff3 => percent_decode(f),
                Flavor::Gtf => utf8(f),
            }
        };
        let num = |f: &[u8], what: &str| -> Result<u64> {
            std::str::from_utf8(f).ok().and_then(|s| s.parse().ok()).ok_or_else(|| Error::InvalidData(format!("{what} is not a position")))
        };
        let chrom = text(fields[0])?;
        self.chrom.append_value(&chrom);
        let start = num(fields[3], "start")?;
        let end = num(fields[4], "end")?;
        if start == 0 {
            return Err(Error::InvalidData("start is 0 in a 1-based format".into()));
        }
        // Start == end is one base; start > end is an error.
        if start > end {
            return Err(Error::InvalidData(format!("start {start} is greater than end {end}")));
        }
        self.start.append_value(start as i64 - 1);
        self.end.append_value(end as i64);
        match fields[6] {
            b"+" | b"-" | b"?" => self.strand.append_value(std::str::from_utf8(fields[6]).unwrap()),
            b"." => self.strand.append_null(),
            other => return Err(Error::InvalidData(format!("bad strand {}", String::from_utf8_lossy(other)))),
        }
        // Both formats require a type.
        if fields[2] == b"." {
            return Err(Error::InvalidData("type is '.'".into()));
        }
        self.kind.append_value(text(fields[2])?);
        match fields[1] {
            b"." => self.source.append_null(),
            f => self.source.append_value(text(f)?),
        }
        match fields[5] {
            b"." => self.score.append_null(),
            f => self.score.append_value(
                std::str::from_utf8(f).ok().and_then(|s| s.parse::<f32>().ok()).ok_or_else(|| Error::InvalidData("score is not a number".into()))?,
            ),
        }
        match fields[7] {
            b"." => self.phase.append_null(),
            b"0" => self.phase.append_value(0),
            b"1" => self.phase.append_value(1),
            b"2" => self.phase.append_value(2),
            other => return Err(Error::InvalidData(format!("bad phase {}", String::from_utf8_lossy(other)))),
        }

        let pairs = match self.flavor {
            Flavor::Gff3 => parse_gff3_attributes(fields[8])?,
            Flavor::Gtf => parse_gtf_attributes(fields[8])?,
        };
        let values = |key: &'static str| pairs.iter().filter(move |(k, _)| k == key).map(|(_, v)| v.as_ref());
        let first = |key: &'static str| values(key).next();
        match self.flavor {
            Flavor::Gff3 => {
                let mut ids = values("ID");
                self.id.append_option(ids.next());
                if ids.next().is_some() {
                    return Err(Error::InvalidData("ID has more than one value".into()));
                }
                for p in values("Parent") {
                    self.parent_ids.values().append_value(p);
                }
            }
            Flavor::Gtf => {
                let (id, parent) = match fields[2] {
                    b"gene" => (first("gene_id"), None),
                    b"transcript" => (first("transcript_id"), first("gene_id")),
                    _ => (None, first("transcript_id")),
                };
                self.id.append_option(id);
                if let Some(p) = parent {
                    self.parent_ids.values().append_value(p);
                }
            }
        }
        self.parent_ids.append(true);

        // The catch-all holds what no other column holds: not a
        // declared key, and not a pair hoisted into `id` or `parent_ids`.
        let hoisted: &[&str] = match self.flavor {
            Flavor::Gff3 => &["ID", "Parent"],
            Flavor::Gtf => match fields[2] {
                b"gene" => &["gene_id"],
                b"transcript" => &["transcript_id", "gene_id"],
                _ => &["transcript_id"],
            },
        };
        for (k, v) in &pairs {
            if hoisted.contains(&k.as_ref()) || self.keys.iter().any(|d| d.key == *k) || !self.other.admits(k) {
                continue;
            }
            let s = self.pairs.values();
            s.field_builder::<StringBuilder>(0).unwrap().append_value(k);
            s.field_builder::<StringBuilder>(1).unwrap().append_value(v);
            s.append(true);
        }
        self.pairs.append(true);

        let mut declared: Vec<&str> = Vec::new();
        for (spec, builder) in self.keys.iter().zip(self.attributes.iter_mut()) {
            declared.clear();
            declared.extend(pairs.iter().filter(|(k, _)| *k == spec.key).map(|(_, v)| v.as_ref()));
            builder.append(&spec.key, &declared)?;
        }
        self.rows += 1;
        Ok(())
    }

    pub fn finish(&mut self) -> Result<RecordBatch> {
        let attrs: Vec<ArrayRef> = self.attributes.iter_mut().map(AttrBuilder::finish).collect();
        let attributes = StructArray::try_new_with_length(attribute_fields(&self.keys), attrs, None, self.rows)?;
        let mut columns: Vec<ArrayRef> = vec![
            Arc::new(self.chrom.finish()),
            Arc::new(self.start.finish()),
            Arc::new(self.end.finish()),
            Arc::new(self.strand.finish()),
            Arc::new(self.kind.finish()),
            Arc::new(self.id.finish()),
            Arc::new(self.parent_ids.finish()),
            Arc::new(self.phase.finish()),
            Arc::new(self.source.finish()),
            Arc::new(self.score.finish()),
        ];
        if self.attributes_on {
            columns.push(Arc::new(attributes));
        }
        columns.push(Arc::new(self.pairs.finish()));
        let rows = self.rows;
        self.rows = 0;
        Ok(RecordBatch::try_new_with_options(
            self.schema.clone(),
            columns,
            &arrow_array::RecordBatchOptions::new().with_row_count(Some(rows)),
        )?)
    }
}

/// The directive lines at the start of a GFF3 or GTF file, in file order:
/// every `##` line but `###`, and Ensembl's `#!`
/// lines, up to the first feature line, `##FASTA` or `>` line, or the end
/// of `bytes`. Plain `#` comments are not directives. `bytes` is the start
/// of the file, plain or BGZF; `directives_need_more` says whether the
/// directives may run past it. Directives after the first feature line are
/// not read.
pub fn directives(bytes: &[u8]) -> Vec<String> {
    scan_directives(bytes).0
}

/// Whether `bytes` ends before the first feature line, so that more of the
/// file may hold more directives.
pub fn directives_need_more(bytes: &[u8]) -> bool {
    !scan_directives(bytes).1
}

/// The directives, and whether the section they open was seen to end.
fn scan_directives(bytes: &[u8]) -> (Vec<String>, bool) {
    use std::io::BufRead;
    let mut reader = crate::text::decoded(bytes);
    let mut out = Vec::new();
    let mut line = Vec::new();
    loop {
        line.clear();
        match reader.read_until(b'\n', &mut line) {
            Ok(0) | Err(_) => return (out, false),
            Ok(_) => {}
        }
        let text = String::from_utf8_lossy(&line);
        let text = text.trim_end_matches(['\n', '\r']);
        if text.starts_with("##FASTA") || text.starts_with('>') {
            return (out, true);
        }
        if text == "###" || text.is_empty() {
            continue;
        }
        if text.starts_with("##") || text.starts_with("#!") {
            out.push(text.to_string());
        } else if !text.starts_with('#') {
            return (out, true);
        }
    }
}

/// GFF3 column 9: `key=value` pairs separated by `;`, values
/// split on `,`, parts percent-decoded after splitting. `.` is no attributes.
pub fn parse_gff3_attributes(col: &[u8]) -> Result<Vec<(Cow<'_, str>, Cow<'_, str>)>> {
    let mut pairs = Vec::new();
    if col == b"." || col.is_empty() {
        return Ok(pairs);
    }
    for attr in col.split(|&b| b == b';') {
        let attr = trim(attr);
        if attr.is_empty() {
            continue;
        }
        let eq = attr.iter().position(|&b| b == b'=').ok_or_else(|| Error::InvalidData(format!("attribute without '=': {}", String::from_utf8_lossy(attr))))?;
        // Whitespace around the key and the value is removed.
        let key = percent_decode(trim(&attr[..eq]))?;
        for part in trim(&attr[eq + 1..]).split(|&b| b == b',') {
            pairs.push((key.clone(), percent_decode(part)?));
        }
    }
    Ok(pairs)
}

/// GTF column 9: `key "value"` or `key value`, separated by
/// `;`; quotes removed; no decoding, no comma splitting.
pub fn parse_gtf_attributes(col: &[u8]) -> Result<Vec<(Cow<'_, str>, Cow<'_, str>)>> {
    let mut pairs = Vec::new();
    let col = match col.iter().position(|&b| b == b'#') {
        Some(i) if !in_quotes(&col[..i]) => &col[..i],
        _ => col,
    };
    for attr in split_outside_quotes(col, b';') {
        let attr = trim(attr);
        if attr.is_empty() {
            continue;
        }
        let sp = attr.iter().position(|&b| b == b' ').ok_or_else(|| Error::InvalidData(format!("GTF attribute without a value: {}", String::from_utf8_lossy(attr))))?;
        let key = utf8(&attr[..sp])?;
        let mut value = trim(&attr[sp..]);
        if value.len() >= 2 && value[0] == b'"' && value[value.len() - 1] == b'"' {
            value = &value[1..value.len() - 1];
        }
        pairs.push((key, utf8(value)?));
    }
    Ok(pairs)
}

fn trim(s: &[u8]) -> &[u8] {
    let start = s.iter().position(|b| !b.is_ascii_whitespace()).unwrap_or(s.len());
    let end = s.iter().rposition(|b| !b.is_ascii_whitespace()).map_or(start, |i| i + 1);
    &s[start..end.max(start)]
}

fn in_quotes(s: &[u8]) -> bool {
    s.iter().filter(|&&b| b == b'"').count() % 2 == 1
}

fn split_outside_quotes(s: &[u8], sep: u8) -> Vec<&[u8]> {
    let mut out = Vec::new();
    let mut quoted = false;
    let mut last = 0;
    for (i, &b) in s.iter().enumerate() {
        if b == b'"' {
            quoted = !quoted;
        } else if b == sep && !quoted {
            out.push(&s[last..i]);
            last = i + 1;
        }
    }
    out.push(&s[last..]);
    out
}

/// GFF3 or GTF lines, with the declared attribute keys and the catch-all.
pub struct GxfLines {
    pub flavor: Flavor,
    pub keys: Vec<AttrSpec>,
    /// Whether the `attributes` column is built.
    pub attributes: bool,
    pub other: Select<String>,
}

impl LineFormat for GxfLines {
    fn builder<'a>(&'a self, names: &[String], batch_size: usize) -> Result<Box<dyn LineBuilder + 'a>> {
        Ok(Box::new(GxfBuilder::new(self.flavor, names, &self.keys, batch_size)?.keep_attributes(self.attributes).select_other(self.other.clone())))
    }

    fn role(&self, line: &[u8]) -> LineRole {
        if line.starts_with(b"##FASTA") || line.starts_with(b">") {
            LineRole::End
        } else if line.is_empty() || line[0] == b'#' {
            LineRole::Skip
        } else {
            LineRole::Record
        }
    }
}

impl LineBuilder for GxfBuilder {
    fn push_line(&mut self, line: &[u8]) -> Result<()> {
        self.push(line)
    }
    fn len(&self) -> usize {
        GxfBuilder::len(self)
    }
    fn finish(&mut self) -> Result<RecordBatch> {
        GxfBuilder::finish(self)
    }
}

/// How a GFF3 or GTF file is opened (the Python names): the attribute keys
/// to type (`"*"` is an error: no header declares them; declare them, or
/// discover them with the catch-all), the catch-all, the projection and
/// the coordinate label.
#[derive(Debug, Clone, serde::Deserialize)]
#[serde(default)]
pub struct GxfOptions {
    pub attributes: Select<AttrSpec>,
    /// The attribute catch-all: `"*"` (every undeclared key), a list, an
    /// exclusion, or `null`/`false` for none.
    #[serde(alias = "attributesOther")]
    pub attributes_other: Select<String>,
    pub coords: Coords,
}

impl Default for GxfOptions {
    fn default() -> Self {
        Self { attributes: Select::Omit, attributes_other: Select::Omit, coords: Coords::ZeroBased }
    }
}

/// A tabix-indexed GFF3 or GTF opened with its declaration.
#[derive(Clone)]
pub struct GxfTable {
    /// The index; without it only a whole scan is possible.
    table: Option<Arc<TabixTable>>,
    flavor: Flavor,
    keys: Vec<AttrSpec>,
    /// Whether the `attributes` column is present: `null` leaves it out,
    /// and `[]` keeps it with no keys.
    attributes: bool,
    other: Select<String>,
    schema: SchemaRef,
    columns: Option<Vec<String>>,
    coords: Coords,
}

impl GxfTable {
    pub fn open(index_bytes: Option<&[u8]>, flavor: Flavor, opts: GxfOptions) -> Result<Self> {
        Self::open_with_index(index_bytes.map(TabixTable::from_index_bytes).transpose()?.map(Arc::new), flavor, opts)
    }

    pub fn flavor(&self) -> Flavor {
        self.flavor
    }

    /// Open over an index already parsed, shared with other handles on the
    /// file, or over none.
    pub fn open_with_index(table: Option<Arc<TabixTable>>, flavor: Flavor, opts: GxfOptions) -> Result<Self> {
        let (keys, attributes) = match opts.attributes {
            Select::All | Select::Except(_) => return Err(Error::InvalidInput("GFF and GTF attributes are not declared by a header, so \"*\" selects none: list the attributes, or read the undeclared ones in the attributes_other column".into())),
            Select::Omit => (Vec::new(), false),
            Select::Some(v) => (v, true),
        };
        let full = gxf_schema(&keys, attributes);
        // The builder always makes the catch-all; without `attributes_other` it is projected away.
        let columns = match (&None::<Vec<String>>, opts.attributes_other.is_on()) {
            (Some(c), _) => Some(c.clone()),
            (None, true) => None,
            (None, false) => Some(full.fields().iter().map(|f| f.name().clone()).filter(|n| n != "attributes_other").collect()),
        };
        let schema = match &columns {
            Some(c) => project_schema(&full, c)?.0,
            None => Arc::new(full),
        };
        let schema = opts.coords.label(&schema, crate::options::LOCUS_START);
        Ok(Self { table, flavor, keys, attributes, other: opts.attributes_other, schema, columns, coords: opts.coords })
    }

    pub fn tabix(&self) -> Option<&TabixTable> {
        self.table.as_deref()
    }

    /// The parsed index, to share with another handle on the file.
    pub fn index(&self) -> Option<&Arc<TabixTable>> {
        self.table.as_ref()
    }

    pub fn has_index(&self) -> bool {
        self.table.is_some()
    }
}

impl GxfTable {
    fn lines(&self) -> Box<GxfLines> {
        Box::new(GxfLines { flavor: self.flavor, keys: self.keys.clone(), attributes: self.attributes, other: self.other.clone() })
    }

    /// The columns and the coordinates asked for, from a scan of every
    /// column.
    fn finish(&self, scan: Box<dyn Scan>, opts: &ScanOptions) -> Result<Box<dyn Scan>> {
        let full = scan.schema().clone();
        // The builder always makes the catch-all; a scan may select it only
        // when the table declares it.
        if let Some(c) = &opts.columns {
            if !self.other.is_on() && c.iter().any(|n| n == "attributes_other") {
                return Err(Error::InvalidInput("no column \"attributes_other\" to select: the table declares no attributes_other catch-all".into()));
            }
        }
        Ok(self.coords.apply(maybe_project(scan, &full, opts.selection(&self.columns))?, crate::options::LOCUS_START))
    }
}

impl Table for GxfTable {
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn schema(&self) -> &SchemaRef {
        &self.schema
    }

    fn contigs(&self) -> Vec<(String, Option<u64>)> {
        index_contigs(self.table.as_deref())
    }

    /// The index lists every contig; without it the list is empty.
    fn contigs_complete(&self) -> bool {
        self.table.is_some()
    }

    fn estimate_bytes(&self, region: &Region) -> Result<Option<u64>> {
        self.table.as_ref().map_or(Ok(None), |t| t.estimate_bytes(region))
    }

    fn partitions(&self, n: usize, within: Option<&crate::locus::LocusSet>) -> Result<Option<Vec<crate::partition::Partition>>> {
        Ok(self.table.as_ref().map(|t| t.partitions(&[], n, within)))
    }

    fn scan(&self, region: &Region, opts: &ScanOptions) -> Result<Box<dyn Scan>> {
        let full = gxf_schema(&self.keys, self.attributes);
        let scan = match region {
            Region::Locus { chrom, start, end } => return self.scan_union(chrom, &[(*start, *end)], opts),
            Region::All => {
                let names = self.table.as_ref().map(|t| t.contigs().to_vec()).unwrap_or_default();
                let reader = TextLinesReader::new(self.lines(), names, Arc::new(full.clone()));
                Box::new(SequentialScan::new(Box::new(reader), Compression::Auto, 0, 0, opts)) as Box<dyn Scan>
            }
            Region::Unplaced => return Err(Error::InvalidInput("a GFF has no unplaced records".into())),
        };
        self.finish(scan, opts)
    }

    fn scan_union(&self, chrom: &str, intervals: &[(i64, i64)], opts: &ScanOptions) -> Result<Box<dyn Scan>> {
        let intervals = crate::options::indexed_union(chrom, intervals)?;
        let full = gxf_schema(&self.keys, self.attributes);
        let scan = index_required(self.table.as_ref())?.scan_lines_of(self.lines(), Arc::new(full), chrom, intervals, opts.clone())?;
        self.finish(scan, opts)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn builder(flavor: Flavor) -> GxfBuilder {
        GxfBuilder::new(flavor, &["c1".to_string()], &[], 8).unwrap()
    }

    #[test]
    fn column_order_follows_the_rfc() {
        let names: Vec<String> = gxf_schema(&[AttrSpec::string("Name")], true).fields().iter().map(|f| f.name().clone()).collect();
        assert_eq!(
            names,
            ["chrom", "start", "end", "strand", "type", "id", "parent_ids", "phase", "source", "score", "attributes", "attributes_other"]
        );
    }

    #[test]
    fn coordinates_and_type() {
        let mut b = builder(Flavor::Gff3);
        b.push(b"c1\t.\tSNV\t100\t100\t.\t+\t.\tID=a").unwrap();
        let batch = b.finish().unwrap();
        let start = batch.column(1).as_any().downcast_ref::<arrow_array::Int64Array>().unwrap().value(0);
        let end = batch.column(2).as_any().downcast_ref::<arrow_array::Int64Array>().unwrap().value(0);
        assert_eq!((start, end), (99, 100), "start == end is one base");
        assert!(b.push(b"c1\t.\tgene\t200\t100\t.\t+\t.\tID=a").is_err(), "start > end");
        assert!(b.push(b"c1\t.\t.\t1\t2\t.\t+\t.\tID=a").is_err(), "type '.'");
        assert!(b.push(b"c1\t.\tgene\t1\t2\t.\t+\t.\tNote=\xff").is_err(), "invalid UTF-8");
        let none: Vec<String> = gxf_schema(&[], false).fields().iter().map(|f| f.name().clone()).collect();
        assert!(!none.contains(&"attributes".to_string()), "attributes off, no attributes column");
        let empty = gxf_schema(&[], true);
        assert_eq!(empty.field_with_name("attributes").unwrap().data_type(), &DataType::Struct(Fields::empty()), "no keys, an empty struct");
    }

    #[test]
    fn string_and_list_keys() {
        let keys = [AttrSpec::string("Name"), AttrSpec::list("Dbxref")];
        let mut b = GxfBuilder::new(Flavor::Gff3, &["c1".to_string()], &keys, 8).unwrap();
        b.push(b"c1\t.\tgene\t1\t2\t.\t+\t.\tName=a;Dbxref=x,y").unwrap();
        b.push(b"c1\t.\tgene\t1\t2\t.\t+\t.\tID=g").unwrap();
        let batch = b.finish().unwrap();
        let attrs = batch.column_by_name("attributes").unwrap().as_any().downcast_ref::<StructArray>().unwrap();
        assert_eq!(attrs.column(0).data_type(), &DataType::Utf8);
        assert!(matches!(attrs.column(1).data_type(), DataType::List(_)));
        assert!(attrs.column(0).is_null(1) && attrs.column(1).is_null(1));
        assert!(b.push(b"c1\t.\tgene\t1\t2\t.\t+\t.\tName=a,b").is_err(), "two values for a string key");
        let spec: Vec<AttrSpec> = serde_json::from_str(r#"["Name", ["Dbxref", "list"], ["Alias", "string"]]"#).unwrap();
        assert_eq!(spec, vec![AttrSpec::string("Name"), AttrSpec::list("Dbxref"), AttrSpec::string("Alias")]);
        assert!(serde_json::from_str::<Vec<AttrSpec>>(r#"[["X", "set"]]"#).is_err());
    }

    #[test]
    fn directives_up_to_the_first_feature() {
        let text = b"##gff-version 3\n# a comment\n#!genome-build GRCh38\n###\n##sequence-region c1 1 100\nc1\t.\tgene\t1\t2\t.\t+\t.\tID=a\n##late 1\n";
        assert_eq!(directives(text), ["##gff-version 3", "#!genome-build GRCh38", "##sequence-region c1 1 100"]);
        assert!(!directives_need_more(text));
        assert!(directives_need_more(b"##gff-version 3\n##spec"), "no feature line yet");
        assert_eq!(directives(b"##gff-version 3\n##FASTA\n>c1\nACGT\n"), ["##gff-version 3"]);
    }

    #[test]
    fn gff3_attribute_recommendations() {
        let pairs = parse_gff3_attributes(b"ID = a ; Note=50%;Name=%zz%3B").unwrap();
        assert_eq!(
            pairs,
            vec![("ID".into(), "a".into()), ("Note".into(), "50%".into()), ("Name".into(), "%zz;".into())]
        );
        assert!(parse_gff3_attributes(b"ID=a;flag").is_err(), "a key without '='");
    }
}
