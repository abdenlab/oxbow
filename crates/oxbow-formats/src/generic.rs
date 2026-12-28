//! Any delimited text with a chromosome, a start and an end column: the locus columns the tabix index names,
//! or the caller gives, mapped onto the interval type, and the caller's
//! declared columns typed beside them, in file order.

use std::sync::Arc;

use arrow_array::builder::{Int64Builder, StringDictionaryBuilder};
use arrow_array::types::Int32Type;
use arrow_array::{ArrayRef, RecordBatch, StringArray};
use arrow_schema::{DataType, Field, Schema, SchemaRef};

use crate::adapt::{maybe_project, project_schema};
use crate::options::{Coords, Region, Table};
use crate::ptype::{ColumnBuilder, PType};
use crate::scan::{Compression, Scan, ScanOptions, SequentialScan};
use crate::tabix::{LineBuilder, LineFormat, LineRole, TabixTable, TextLinesReader, index_contigs, index_required};
use crate::{Error, Result};

/// A declared column: `["name", "type"]` or `{"name": .., "type": ..}` with
/// an exact type string (`i32`, `Float64`, `ushort`, `u32[]`; see
/// [`crate::ptype`]), or the common form `{"name": .., "type": "int",
/// "list": ..}`, where `int` is `Int64` and `float` `Float64`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FieldDecl {
    pub name: String,
    pub ty: PType,
}

impl<'de> serde::Deserialize<'de> for FieldDecl {
    fn deserialize<D: serde::Deserializer<'de>>(d: D) -> std::result::Result<Self, D::Error> {
        #[derive(serde::Deserialize)]
        struct Obj {
            name: String,
            #[serde(rename = "type")]
            ty: String,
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
                "a field is (name, type) such as (\"score\", \"i32\"), {{\"name\": ..., \"type\": ...}}, \
                 or {{\"name\": ..., \"type\": ..., \"list\": ...}} with type \"string\", \"int\", \
                 \"float\" or \"bool\"; got {value}"
            ))
        })?;
        let (name, ty) = match raw {
            Raw::Tuple(n, t) => (n, t),
            Raw::Object(o) => (o.name, o.ty),
            Raw::Common(spec) => {
                let ty = PType::from_common(&spec, "a text field").map_err(serde::de::Error::custom)?;
                return Ok(FieldDecl { name: spec.name, ty });
            }
        };
        Ok(FieldDecl { name, ty: PType::parse(&ty).map_err(serde::de::Error::custom)? })
    }
}

/// How a generic file is opened (the Python names): `fields[i]` declares
/// column `i + 1` (null skips it); the locus columns, 1-based as a tabix
/// header stores them, whether starts are 0-based, the comment prefix and
/// the number of header lines to skip, each taken from the index when not
/// given; and the column delimiter, a tab unless given.
#[derive(Debug, Clone, Default, serde::Deserialize)]
#[serde(default)]
pub struct GenericOptions {
    pub fields: Vec<Option<FieldDecl>>,
    #[serde(alias = "chromColumn")]
    pub chrom_column: Option<usize>,
    #[serde(alias = "startColumn")]
    pub start_column: Option<usize>,
    #[serde(alias = "endColumn")]
    pub end_column: Option<usize>,
    #[serde(alias = "zeroBased")]
    pub zero_based: Option<bool>,
    #[serde(alias = "commentPrefix")]
    pub comment_prefix: Option<char>,
    #[serde(alias = "skipLines")]
    pub skip_lines: Option<u32>,
    pub delimiter: Option<char>,
    pub coords: Coords,
}

/// The locus columns, 0-based indices into a line's fields.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Layout {
    pub chrom: usize,
    pub start: usize,
    /// None: a point feature, one base from `start`.
    pub end: Option<usize>,
    pub zero_based: bool,
    pub comment: u8,
    /// Lines at the start of the file that a whole read skips, whatever
    /// they hold. An indexed read never sees them.
    pub skip: u32,
    pub delimiter: u8,
}

/// `chrom`, `start`, `end`, then the declared fields in file order.
pub fn generic_schema(fields: &[Option<FieldDecl>]) -> Result<Schema> {
    let mut out = vec![
        Field::new("chrom", DataType::Dictionary(Box::new(DataType::Int32), Box::new(DataType::Utf8)), false),
        Field::new("start", DataType::Int64, false),
        Field::new("end", DataType::Int64, false),
    ];
    for f in fields.iter().flatten() {
        if out.iter().any(|o| o.name() == &f.name) {
            return Err(Error::InvalidInput(format!("field {:?} is declared twice (chrom, start and end are the locus columns)", f.name)));
        }
        out.push(Field::new(&f.name, f.ty.data_type(), true));
    }
    Ok(Schema::new(out))
}

/// Builds interval batches from delimited lines.
pub struct GenericBuilder {
    layout: Layout,
    fields: Vec<usize>,
    schema: SchemaRef,
    chrom: StringDictionaryBuilder<Int32Type>,
    start: Int64Builder,
    end: Int64Builder,
    values: Vec<ColumnBuilder>,
    rows: usize,
}

impl GenericBuilder {
    pub fn new(contigs: &[String], layout: Layout, fields: &[Option<FieldDecl>], capacity: usize) -> Result<Self> {
        let schema = Arc::new(generic_schema(fields)?);
        let dictionary = StringArray::from(contigs.iter().map(String::as_str).collect::<Vec<_>>());
        let declared: Vec<(usize, &FieldDecl)> = fields.iter().enumerate().filter_map(|(i, f)| f.as_ref().map(|f| (i, f))).collect();
        let values = declared.iter().map(|(_, f)| ColumnBuilder::new(&f.name, f.ty)).collect();
        let fields = declared.iter().map(|(i, _)| *i).collect();
        Ok(Self {
            layout,
            fields,
            schema,
            chrom: StringDictionaryBuilder::<Int32Type>::new_with_dictionary(capacity, &dictionary).map_err(Error::Arrow)?,
            start: Int64Builder::with_capacity(capacity),
            end: Int64Builder::with_capacity(capacity),
            values,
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

    pub fn push(&mut self, line: &[u8]) -> Result<()> {
        let delimiter = self.layout.delimiter;
        let cols: Vec<&[u8]> = line.split(|&b| b == delimiter).collect();
        let col = |i: usize| cols.get(i).copied().ok_or_else(|| Error::InvalidData(format!("line has no column {}", i + 1)));
        let text = |f: &[u8]| String::from_utf8_lossy(f).into_owned();
        let number = |f: &[u8], what: &str| -> Result<i64> {
            std::str::from_utf8(f).ok().and_then(|s| s.trim().parse().ok()).ok_or_else(|| Error::InvalidData(format!("{what} is not an integer: {}", text(f))))
        };
        let raw_start = number(col(self.layout.start)?, "start")?;
        let start = if self.layout.zero_based { raw_start } else { raw_start - 1 };
        let end = match self.layout.end {
            Some(i) => number(col(i)?, "end")?,
            None => start + 1,
        };
        let chrom = std::str::from_utf8(col(self.layout.chrom)?).map_err(|_| Error::InvalidData(format!("chrom is not UTF-8: {}", text(col(self.layout.chrom).unwrap()))))?;
        if end < start {
            return Err(Error::InvalidData(format!("{chrom}:{start}-{end}: the end is before the start")));
        }
        self.chrom.append_value(chrom);
        self.start.append_value(start);
        self.end.append_value(end);
        for (i, b) in self.fields.iter().zip(self.values.iter_mut()) {
            b.push(col(*i)?)?;
        }
        self.rows += 1;
        Ok(())
    }

    pub fn finish(&mut self) -> Result<RecordBatch> {
        let mut columns: Vec<ArrayRef> = vec![Arc::new(self.chrom.finish()), Arc::new(self.start.finish()), Arc::new(self.end.finish())];
        for b in self.values.iter_mut() {
            columns.push(b.finish()?);
        }
        self.rows = 0;
        Ok(RecordBatch::try_new(self.schema.clone(), columns)?)
    }
}

/// Delimited lines with declared columns.
pub struct GenericLines {
    pub layout: Layout,
    pub fields: Vec<Option<FieldDecl>>,
}

impl LineFormat for GenericLines {
    fn builder<'a>(&'a self, names: &[String], batch_size: usize) -> Result<Box<dyn LineBuilder + 'a>> {
        Ok(Box::new(GenericBuilder::new(names, self.layout, &self.fields, batch_size)?))
    }

    fn role(&self, line: &[u8]) -> LineRole {
        if line.is_empty() || line[0] == self.layout.comment { LineRole::Skip } else { LineRole::Record }
    }
}

impl LineBuilder for GenericBuilder {
    fn push_line(&mut self, line: &[u8]) -> Result<()> {
        self.push(line)
    }
    fn len(&self) -> usize {
        GenericBuilder::len(self)
    }
    fn finish(&mut self) -> Result<RecordBatch> {
        GenericBuilder::finish(self)
    }
}

/// Any tabix-indexed (or plain) delimited text with declared columns.
pub struct GenericTable {
    table: Option<Arc<TabixTable>>,
    layout: Layout,
    fields: Vec<Option<FieldDecl>>,
    schema: SchemaRef,
    view: SchemaRef,
    columns: Option<Vec<String>>,
    coords: Coords,
}

impl GenericTable {
    /// The locus columns come from the index's header unless given; without
    /// an index they must be given.
    pub fn open(index_bytes: Option<&[u8]>, opts: GenericOptions) -> Result<Self> {
        Self::open_with_index(index_bytes.map(TabixTable::from_index_bytes).transpose()?.map(Arc::new), opts)
    }

    /// Open over an index already parsed, shared with other handles on the
    /// file, or over none.
    pub fn open_with_index(table: Option<Arc<TabixTable>>, opts: GenericOptions) -> Result<Self> {
        let h = table.as_ref().map(|t| t.tabix_header());
        let need = |what: &str| Error::InvalidInput(format!("without an index, {what} must be given"));
        let column = |given: Option<usize>, from_index: Option<usize>, what: &str| -> Result<usize> {
            let c = given.or(from_index).ok_or_else(|| need(what))?;
            if c == 0 {
                return Err(Error::InvalidInput(format!("{what} is 1-based; 0 names no column")));
            }
            Ok(c - 1)
        };
        let layout = Layout {
            chrom: column(opts.chrom_column, h.as_ref().map(|h| h.chrom_column), "chrom_column")?,
            start: column(opts.start_column, h.as_ref().map(|h| h.start_column), "start_column")?,
            end: match opts.end_column.or(h.as_ref().and_then(|h| h.end_column)) {
                Some(0) | None => None,
                Some(c) => Some(c - 1),
            },
            // Without an index, starts are 0-based as in BED, the common case.
            zero_based: opts.zero_based.or(h.as_ref().map(|h| h.zero_based)).unwrap_or(true),
            comment: opts.comment_prefix.map(|c| c as u8).or(h.as_ref().map(|h| h.comment_prefix as u8)).unwrap_or(b'#'),
            skip: opts.skip_lines.or(h.as_ref().map(|h| h.skip_lines)).unwrap_or(0),
            delimiter: match opts.delimiter {
                None => b'\t',
                Some(c) if c.is_ascii() => c as u8,
                Some(c) => return Err(Error::InvalidInput(format!("the delimiter must be one ASCII character, not {c:?}"))),
            },
        };
        let schema = Arc::new(generic_schema(&opts.fields)?);
        let view = match &None::<Vec<String>> {
            Some(c) => project_schema(&schema, c)?.0,
            None => schema.clone(),
        };
        // Only the locus `start` is ours to relabel; the declared fields are
        // the caller's, whatever their names.
        let view = opts.coords.label(&view, crate::options::LOCUS_START);
        Ok(Self { table, layout, fields: opts.fields, schema, view, columns: None, coords: opts.coords })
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

    pub fn layout(&self) -> Layout {
        self.layout
    }
}

impl GenericTable {
    /// The columns and the coordinates asked for, from a scan of every
    /// column.
    fn finish(&self, scan: Box<dyn Scan>, opts: &ScanOptions) -> Result<Box<dyn Scan>> {
        Ok(self.coords.apply(maybe_project(scan, &self.schema, opts.selection(&self.columns))?, crate::options::LOCUS_START))
    }
}

impl Table for GenericTable {
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn schema(&self) -> &SchemaRef {
        &self.view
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
        let scan = match region {
            Region::Locus { chrom, start, end } => return self.scan_union(chrom, &[(*start, *end)], opts),
            Region::All => {
                let names = self.table.as_ref().map(|t| t.contigs().to_vec()).unwrap_or_default();
                let reader = TextLinesReader::new(Box::new(GenericLines { layout: self.layout, fields: self.fields.clone() }), names, self.schema.clone()).skipping(self.layout.skip);
                Box::new(SequentialScan::new(Box::new(reader), Compression::Auto, 0, 0, opts)) as Box<dyn Scan>
            }
            Region::Unplaced => return Err(Error::InvalidInput("a delimited text file has no unplaced records".into())),
        };
        self.finish(scan, opts)
    }

    fn scan_union(&self, chrom: &str, intervals: &[(i64, i64)], opts: &ScanOptions) -> Result<Box<dyn Scan>> {
        let intervals = crate::options::indexed_union(chrom, intervals)?;
        let scan = index_required(self.table.as_ref())?.scan_lines_of(Box::new(GenericLines { layout: self.layout, fields: self.fields.clone() }), self.schema.clone(), chrom, intervals, opts.clone())?;
        self.finish(scan, opts)
    }
}
