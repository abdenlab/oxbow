//! BED text (through tabix) and bigBed records as mappings onto the
//! interval type: the declared standard columns, typed,
//! and the untyped remainder in `rest`, one tab-joined string.

use std::sync::Arc;

use arrow_array::builder::{
    FixedSizeListBuilder, Int64Builder, ListBuilder, StringBuilder, StringDictionaryBuilder, UInt8Builder,
};
use arrow_array::types::{Int8Type, Int32Type};
use arrow_array::{ArrayRef, RecordBatch, StringArray};
use arrow_schema::{DataType, Field, Schema, SchemaRef};

use crate::adapt::{maybe_project, project_schema};
use crate::generic::FieldDecl;
use crate::declare::BedSchema;
use crate::options::{Coords, Region, Table};
use crate::ptype::{ColumnBuilder, PType};
use crate::scan::{Compression, Scan, ScanOptions, SequentialScan};
use crate::tabix::{LineBuilder, LineFormat, LineRole, TabixTable, TextLinesReader, index_contigs, index_required};
use crate::{Error, Result};

/// What a BED-shaped record holds: `standard`
/// columns (3..=12), then the typed attribute columns `attrs` in source
/// order, then, when `rest`, the remainder as one string.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BedLayout {
    pub standard: usize,
    pub attrs: Vec<FieldDecl>,
    pub rest: bool,
}

impl BedLayout {
    pub fn standard(standard: usize, rest: bool) -> Self {
        Self { standard, attrs: Vec::new(), rest }
    }

    /// A named attribute set (`narrowPeak`,
    /// `broadPeak`, `gappedPeak`, `bedGraph`; case and underscores
    /// ignored), or `None`.
    pub fn named(name: &str) -> Option<Self> {
        let key: String = name.chars().filter(|c| *c != '_').collect::<String>().to_lowercase();
        let f = |n: &str, t: &str| FieldDecl { name: n.to_string(), ty: PType::parse(t).expect("a valid type") };
        let peaks = || vec![f("signal_value", "f32"), f("p_value", "f32"), f("q_value", "f32")];
        Some(match key.as_str() {
            "narrowpeak" => Self { standard: 6, attrs: [peaks(), vec![f("peak", "i32")]].concat(), rest: false },
            "broadpeak" => Self { standard: 6, attrs: peaks(), rest: false },
            "gappedpeak" => Self { standard: 12, attrs: peaks(), rest: false },
            "bedgraph" => Self { standard: 3, attrs: vec![f("value", "f32")], rest: false },
            _ => return None,
        })
    }

    /// The fields after the locus a line must have.
    fn needed(&self) -> usize {
        self.standard - 3 + self.attrs.len()
    }
}

/// The fields of an autoSql `table` declaration, as `(type, name)` pairs in
/// order. Comments (quoted strings) are skipped; a type may hold spaces, as
/// `enum(a, b)` does.
pub fn autosql_fields(text: &str) -> Result<Vec<(String, String)>> {
    // Drop the quoted descriptions, then read `type name;` statements
    // between the table's parentheses.
    let mut plain = String::with_capacity(text.len());
    let mut quoted = false;
    for c in text.chars() {
        if c == '"' {
            quoted = !quoted;
        } else if !quoted {
            plain.push(c);
        }
    }
    let open = plain.find('(').ok_or_else(|| Error::InvalidData("autoSql has no field list".into()))?;
    let close = plain.rfind(')').ok_or_else(|| Error::InvalidData("autoSql has no field list".into()))?;
    let mut out = Vec::new();
    // Split on `;`, keeping `enum(...)`'s commas and spaces intact.
    for stmt in plain[open + 1..close].split(';') {
        let stmt = stmt.trim();
        if stmt.is_empty() {
            continue;
        }
        let (ty, name) = stmt.rsplit_once(char::is_whitespace).ok_or_else(|| Error::InvalidData(format!("bad autoSql field {stmt:?}")))?;
        out.push((ty.trim().to_string(), name.trim().to_string()));
    }
    Ok(out)
}

impl BedLayout {
    /// A bigBed's own declaration: its first
    /// `defined` fields are the standard columns; the autoSql types the
    /// ones after them, with autoSql's meanings; `rest` keeps any field the
    /// autoSql does not declare.
    pub fn from_autosql(text: Option<&str>, defined: usize) -> Result<Self> {
        let standard = defined.clamp(3, 12);
        let Some(text) = text else {
            return Ok(Self::standard(standard, true));
        };
        let fields = autosql_fields(text)?;
        let attrs = fields
            .iter()
            .skip(defined)
            .map(|(ty, name)| Ok(FieldDecl { name: name.clone(), ty: PType::parse_autosql(ty)? }))
            .collect::<Result<_>>()?;
        Ok(Self { standard, attrs, rest: true })
    }
}

/// The position columns of the interval type that BED defines: the only columns that 1-based output shifts and labels.
/// An attribute column is never shifted, whatever its name, since nothing
/// says whether it holds a position or an offset.
pub const POSITIONS: &[&str] = &["start", "thick_start"];

/// The standard BED column names, in column order after `chrom`, `start`,
/// `end`. Column 10 (`blockCount`) has no column of its own.
const STANDARD: [&str; 9] = ["name", "score", "strand", "thick_start", "thick_end", "item_rgb", "block_count", "block_sizes", "block_starts"];

/// Builds interval-type batches from BED fields: the first `standard`
/// columns (3..=12) typed, the rest kept as strings when `with_rest`.
pub struct BedBuilder {
    names: Vec<String>,
    standard: usize,
    with_rest: bool,
    layout: BedLayout,
    attrs: Vec<ColumnBuilder>,
    schema: SchemaRef,
    chrom: StringDictionaryBuilder<Int32Type>,
    start: Int64Builder,
    end: Int64Builder,
    name: StringBuilder,
    score: Int64Builder,
    strand: StringDictionaryBuilder<Int8Type>,
    thick_start: Int64Builder,
    thick_end: Int64Builder,
    item_rgb: FixedSizeListBuilder<UInt8Builder>,
    block_sizes: ListBuilder<Int64Builder>,
    block_starts: ListBuilder<Int64Builder>,
    rest: StringBuilder,
    rows: usize,
}

pub fn bed_schema(layout: &BedLayout) -> Result<Schema> {
    let (standard, with_rest) = (layout.standard, layout.rest);
    if !(3..=12).contains(&standard) {
        return Err(Error::InvalidInput(format!("a BED declaration has 3 to 12 standard columns, not {standard}")));
    }
    let dict = |k: DataType| DataType::Dictionary(Box::new(k), Box::new(DataType::Utf8));
    let int_list = || DataType::List(Arc::new(Field::new("item", DataType::Int64, false)));
    let mut fields = vec![
        Field::new("chrom", dict(DataType::Int32), false),
        Field::new("start", DataType::Int64, false),
        Field::new("end", DataType::Int64, false),
    ];
    let typed = [
        Some(Field::new("name", DataType::Utf8, true)),
        Some(Field::new("score", DataType::Int64, true)),
        Some(Field::new("strand", dict(DataType::Int8), true)),
        Some(Field::new("thick_start", DataType::Int64, true)),
        Some(Field::new("thick_end", DataType::Int64, true)),
        Some(Field::new("item_rgb", DataType::FixedSizeList(Arc::new(Field::new("item", DataType::UInt8, false)), 3), true)),
        None,
        Some(Field::new("block_sizes", int_list(), true)),
        Some(Field::new("block_starts", int_list(), true)),
    ];
    fields.extend(typed.into_iter().take(standard - 3).flatten());
    for a in &layout.attrs {
        if fields.iter().any(|f| f.name() == &a.name) || a.name == "rest" {
            return Err(Error::InvalidInput(format!("attribute {:?} repeats a column name", a.name)));
        }
        fields.push(Field::new(&a.name, a.ty.data_type(), true));
    }
    if with_rest {
        fields.push(Field::new("rest", DataType::Utf8, false));
    }
    Ok(crate::options::schema_id(Schema::new(fields), "interval/0.1"))
}

impl BedBuilder {
    /// `contigs` seeds the `chrom` dictionary in that order.
    pub fn new(contigs: &[String], layout: &BedLayout, capacity: usize) -> Result<Self> {
        let (standard, with_rest) = (layout.standard, layout.rest);
        let schema = Arc::new(bed_schema(layout)?);
        let dictionary = StringArray::from(contigs.iter().map(String::as_str).collect::<Vec<_>>());
        Ok(Self {
            names: contigs.to_vec(),
            standard,
            with_rest,
            layout: layout.clone(),
            // `.` is null in a non-string attribute, the
            // value itself in a string one.
            attrs: layout.attrs.iter().map(|a| ColumnBuilder::new(&a.name, a.ty).dot_is_text()).collect(),
            schema,
            chrom: StringDictionaryBuilder::<Int32Type>::new_with_dictionary(capacity, &dictionary).map_err(Error::Arrow)?,
            start: Int64Builder::with_capacity(capacity),
            end: Int64Builder::with_capacity(capacity),
            name: StringBuilder::new(),
            score: Int64Builder::new(),
            strand: StringDictionaryBuilder::<Int8Type>::new_with_dictionary(capacity, &StringArray::from(vec!["+", "-", "?"])).map_err(Error::Arrow)?,
            thick_start: Int64Builder::new(),
            thick_end: Int64Builder::new(),
            item_rgb: FixedSizeListBuilder::new(UInt8Builder::new(), 3).with_field(Field::new("item", DataType::UInt8, false)),
            block_sizes: ListBuilder::new(Int64Builder::new()).with_field(Field::new("item", DataType::Int64, false)),
            block_starts: ListBuilder::new(Int64Builder::new()).with_field(Field::new("item", DataType::Int64, false)),
            rest: StringBuilder::new(),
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

    /// Push a record whose locus is already known and whose remaining
    /// fields (BED columns 4 onward) are `fields`. `chrom` is the contig
    /// name. A line with fewer fields than declared is an error; fields past the declaration go to `rest` or are dropped. An end
    /// before the start is an error, as is a block outside the
    /// interval, out of order or overlapping another.
    pub fn push(&mut self, chrom: &str, start: u64, end: u64, fields: &[&[u8]]) -> Result<()> {
        let n = self.standard - 3;
        if end < start {
            return Err(Error::InvalidData(format!("{chrom}:{start}-{end}: the end is before the start")));
        }
        if fields.len() < self.layout.needed() {
            return Err(Error::InvalidData(format!(
                "line has {} fields after the locus, declaration needs {}",
                fields.len(),
                self.layout.needed()
            )));
        }
        // With an index, a chromosome it does not name is an error; without
        // one (a whole scan of an unindexed file) every name is new once.
        if !self.names.is_empty() && !self.names.iter().any(|c| c == chrom) {
            return Err(Error::InvalidData(format!("unknown chromosome {chrom:?}")));
        }
        let lossy = |f: &[u8]| String::from_utf8_lossy(f).into_owned();
        let text = |f: &[u8], what: &str| -> Result<String> {
            String::from_utf8(f.to_vec()).map_err(|_| Error::InvalidData(format!("{what} is not UTF-8: {}", lossy(f))))
        };
        let dot = |f: &[u8]| f == b"." || f.is_empty();
        // The blocks are read and checked whole before any column is
        // appended to (the two lists and the interval must agree).
        let lists = (n >= 9).then(|| -> Result<(Vec<i64>, Vec<i64>)> {
            let parse = |f: &[u8], what: &str| -> Result<Vec<i64>> {
                if dot(f) {
                    return Ok(Vec::new());
                }
                let mut items = f.split(|&b| b == b',').peekable();
                let mut out = Vec::new();
                while let Some(item) = items.next() {
                    if item.is_empty() {
                        if items.peek().is_none() {
                            break; // one trailing comma
                        }
                        return Err(Error::InvalidData("empty element in a block list".into()));
                    }
                    out.push(std::str::from_utf8(item).ok().and_then(|s| s.parse().ok()).ok_or_else(|| Error::InvalidData(format!("{what} is not an integer: {}", lossy(item))))?);
                }
                Ok(out)
            };
            Ok((parse(fields[7], "block_sizes")?, parse(fields[8], "block_starts")?))
        });
        let lists = lists.transpose()?;
        if let Some((sizes, starts)) = lists.as_ref().filter(|_| !dot(fields[7]) || !dot(fields[8])) {
            let declared: i64 = std::str::from_utf8(fields[6]).ok().and_then(|s| s.parse().ok()).ok_or_else(|| Error::InvalidData(format!("blockCount is not an integer: {}", lossy(fields[6]))))?;
            for (col, v) in [("block_sizes", sizes), ("block_starts", starts)] {
                if v.len() as i64 != declared {
                    return Err(Error::InvalidData(format!("{col} has {} elements, blockCount is {declared}", v.len())));
                }
            }
            let width = (end - start) as i64;
            let mut prev_end = 0i64;
            for (k, (&o, &w)) in starts.iter().zip(sizes).enumerate() {
                if o < 0 || w < 0 {
                    return Err(Error::InvalidData(format!("{chrom}:{start}-{end}: block {k} has a negative offset or size")));
                }
                if o < prev_end {
                    return Err(Error::InvalidData(format!("{chrom}:{start}-{end}: block {k} starts before the end of the block before it")));
                }
                if o + w > width {
                    return Err(Error::InvalidData(format!("{chrom}:{start}-{end}: block {k} extends past the end")));
                }
                prev_end = o + w;
            }
        }
        let name = if n >= 1 && !dot(fields[0]) { Some(text(fields[0], "name")?) } else { None };
        let rest = if self.with_rest { Some(text(&fields[self.layout.needed()..].join(&b'\t'), "rest")?) } else { None };
        self.chrom.append_value(chrom);
        self.start.append_value(start as i64);
        self.end.append_value(end as i64);
        let text = lossy;
        let int = |f: &[u8], what: &str| -> Result<i64> {
            std::str::from_utf8(f).ok().and_then(|s| s.parse().ok()).ok_or_else(|| Error::InvalidData(format!("{what} is not an integer: {}", text(f))))
        };
        for (i, col) in STANDARD.iter().enumerate().take(n) {
            let f = fields[i];
            match *col {
                "name" => self.name.append_option(name.as_deref()),
                "score" => if dot(f) { self.score.append_null() } else { self.score.append_value(int(f, "score")?) },
                "strand" => match f {
                    b"+" | b"-" | b"?" => self.strand.append_value(std::str::from_utf8(f).unwrap()),
                    _ if dot(f) => self.strand.append_null(),
                    _ => return Err(Error::InvalidData(format!("bad strand {}", text(f)))),
                },
                "thick_start" => if dot(f) { self.thick_start.append_null() } else { self.thick_start.append_value(int(f, "thickStart")?) },
                "thick_end" => if dot(f) { self.thick_end.append_null() } else { self.thick_end.append_value(int(f, "thickEnd")?) },
                "item_rgb" => {
                    if dot(f) {
                        for _ in 0..3 {
                            self.item_rgb.values().append_value(0);
                        }
                        self.item_rgb.append(false);
                    } else {
                        let parts: Vec<&[u8]> = f.split(|&b| b == b',').collect();
                        let rgb: [u8; 3] = match parts.as_slice() {
                            [one] => {
                                let v = int(one, "itemRgb")?;
                                if !(0..=0xFF_FFFF).contains(&v) {
                                    return Err(Error::InvalidData(format!("packed color out of range: {v}")));
                                }
                                [(v >> 16) as u8, (v >> 8) as u8, v as u8]
                            }
                            [r, g, b] => {
                                let c = |x: &[u8]| -> Result<u8> {
                                    let v = int(x, "itemRgb")?;
                                    u8::try_from(v).map_err(|_| Error::InvalidData(format!("color component out of range: {v}")))
                                };
                                [c(r)?, c(g)?, c(b)?]
                            }
                            _ => return Err(Error::InvalidData(format!("bad itemRgb {}", text(f)))),
                        };
                        for v in rgb {
                            self.item_rgb.values().append_value(v);
                        }
                        self.item_rgb.append(true);
                    }
                }
                "block_count" => {}
                "block_sizes" | "block_starts" => {
                    let builder = if *col == "block_sizes" { &mut self.block_sizes } else { &mut self.block_starts };
                    if dot(f) {
                        builder.append(false);
                    } else {
                        let (sizes, starts) = lists.as_ref().expect("blocks are parsed when declared");
                        builder.values().append_slice(if *col == "block_sizes" { sizes } else { starts });
                        builder.append(true);
                    }
                }
                _ => unreachable!(),
            }
        }
        for (i, a) in self.attrs.iter_mut().enumerate() {
            a.push(fields[n + i])?;
        }
        if let Some(rest) = rest {
            // What follows the declared columns, as the source
            // has it, tab-joined; "" when nothing remains.
            self.rest.append_value(rest);
        }
        self.rows += 1;
        Ok(())
    }

    pub fn finish(&mut self) -> Result<RecordBatch> {
        let n = self.standard - 3;
        let mut columns: Vec<ArrayRef> = vec![Arc::new(self.chrom.finish()), Arc::new(self.start.finish()), Arc::new(self.end.finish())];
        let typed: [Option<ArrayRef>; 9] = [
            Some(Arc::new(self.name.finish())),
            Some(Arc::new(self.score.finish())),
            Some(Arc::new(self.strand.finish())),
            Some(Arc::new(self.thick_start.finish())),
            Some(Arc::new(self.thick_end.finish())),
            Some(Arc::new(self.item_rgb.finish())),
            None,
            Some(Arc::new(self.block_sizes.finish())),
            Some(Arc::new(self.block_starts.finish())),
        ];
        columns.extend(typed.into_iter().take(n).flatten());
        for a in self.attrs.iter_mut() {
            columns.push(a.finish()?);
        }
        if self.with_rest {
            columns.push(Arc::new(self.rest.finish()));
        }
        self.rows = 0;
        Ok(RecordBatch::try_new(self.schema.clone(), columns)?)
    }
}

/// Parse a BED line into its locus and remaining fields. The locus columns
/// are the first three; the rest is returned as byte fields.
pub fn split_bed_line(line: &[u8]) -> Result<(&[u8], u64, u64, Vec<&[u8]>)> {
    let mut fields = line.split(|&b| b == b'\t');
    let chrom = fields.next().ok_or_else(|| Error::InvalidData("empty BED line".into()))?;
    let pos = |f: Option<&[u8]>, what: &str| -> Result<u64> {
        f.and_then(|f| std::str::from_utf8(f).ok())
            .and_then(|s| s.parse().ok())
            .ok_or_else(|| Error::InvalidData(format!("{what} is not a position")))
    };
    let start = pos(fields.next(), "chromStart")?;
    let end = pos(fields.next(), "chromEnd")?;
    Ok((chrom, start, end, fields.collect()))
}

/// BED lines, typed by their layout.
pub struct BedLines {
    pub layout: BedLayout,
}

impl LineFormat for BedLines {
    fn builder<'a>(&'a self, names: &[String], batch_size: usize) -> Result<Box<dyn LineBuilder + 'a>> {
        Ok(Box::new(BedBuilder::new(names, &self.layout, batch_size)?))
    }

    fn role(&self, line: &[u8]) -> LineRole {
        if line.is_empty() || line[0] == b'#' || line.starts_with(b"track") || line.starts_with(b"browser") { LineRole::Skip } else { LineRole::Record }
    }
}

impl LineBuilder for BedBuilder {
    fn push_line(&mut self, line: &[u8]) -> Result<()> {
        let (c, s, e, fields) = split_bed_line(line)?;
        let chrom = std::str::from_utf8(c).map_err(|_| Error::InvalidData(format!("chrom is not UTF-8: {}", String::from_utf8_lossy(c))))?;
        self.push(chrom, s, e, &fields)
    }
    fn len(&self) -> usize {
        BedBuilder::len(self)
    }
    fn finish(&mut self) -> Result<RecordBatch> {
        BedBuilder::finish(self)
    }
}

/// How a BED file is opened (the Python names): its declaration
/// (`"bed6"`, `"bed3+"`, `"narrowPeak"`, ...), the caller's attribute
/// columns after it, the projection and the coordinate
/// label.
#[derive(Debug, Clone, serde::Deserialize)]
#[serde(default)]
pub struct BedOptions {
    pub schema: BedSchema,
    /// Typed attribute columns that follow the declaration's own, in
    /// source order; `rest` holds what follows them.
    pub fields: Vec<FieldDecl>,
    pub coords: Coords,
}

impl Default for BedOptions {
    fn default() -> Self {
        Self { schema: BedSchema::default(), fields: Vec::new(), coords: Coords::ZeroBased }
    }
}

/// A tabix-indexed BED opened with its declaration.
#[derive(Clone)]
pub struct BedTable {
    /// The index; without it only a whole scan is possible.
    table: Option<Arc<TabixTable>>,
    layout: BedLayout,
    schema: SchemaRef,
    /// `schema` projected to `columns`: what every batch has.
    view: SchemaRef,
    columns: Option<Vec<String>>,
    coords: Coords,
}

impl BedTable {
    pub fn open(index_bytes: Option<&[u8]>, opts: BedOptions) -> Result<Self> {
        Self::open_with_index(index_bytes.map(TabixTable::from_index_bytes).transpose()?.map(Arc::new), opts)
    }

    /// Open over an index already parsed, shared with other handles on the
    /// file, or over none.
    pub fn open_with_index(table: Option<Arc<TabixTable>>, opts: BedOptions) -> Result<Self> {
        let mut layout = match opts.schema {
            BedSchema::Layout(l) => l,
            BedSchema::AutoSql => return Err(Error::InvalidInput("autosql declares a bigBed's own fields; a BED file takes bedN, bedN+, bedN+M or a named set".into())),
        };
        layout.attrs.extend(opts.fields);
        let schema = Arc::new(crate::bed::bed_schema(&layout)?);
        let view = match &None::<Vec<String>> {
            Some(c) => project_schema(&schema, c)?.0,
            None => schema.clone(),
        };
        let view = opts.coords.label(&view, crate::bed::POSITIONS);
        Ok(Self { table, layout, schema, view, columns: None, coords: opts.coords })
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

impl BedTable {
    /// The columns and the coordinates asked for, from a scan of every
    /// column.
    fn finish(&self, scan: Box<dyn Scan>, opts: &ScanOptions) -> Result<Box<dyn Scan>> {
        Ok(self.coords.apply(maybe_project(scan, &self.schema, opts.selection(&self.columns))?, crate::bed::POSITIONS))
    }
}

impl Table for BedTable {
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn schema(&self) -> &SchemaRef {
        &self.view
    }

    /// The index names contigs but not their lengths; none without an index.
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
                let reader = TextLinesReader::new(Box::new(BedLines { layout: self.layout.clone() }), names, self.schema.clone());
                Box::new(SequentialScan::new(Box::new(reader), Compression::Auto, 0, 0, opts)) as Box<dyn Scan>
            }
            Region::Unplaced => return Err(Error::InvalidInput("a BED has no unplaced records".into())),
        };
        self.finish(scan, opts)
    }

    fn scan_union(&self, chrom: &str, intervals: &[(i64, i64)], opts: &ScanOptions) -> Result<Box<dyn Scan>> {
        let intervals = crate::options::indexed_union(chrom, intervals)?;
        let scan = index_required(self.table.as_ref())?.scan_lines_of(Box::new(BedLines { layout: self.layout.clone() }), self.schema.clone(), chrom, intervals, opts.clone())?;
        self.finish(scan, opts)
    }
}

#[cfg(test)]
mod attribute_tests {
    use super::*;
    use arrow_array::Array;
    use arrow_array::cast::AsArray;

    const NARROW_PEAK_AS: &str = r#"table narrowPeak
"BED6+4 Peaks of signal enrichment based on pooled, normalized (interpreted) data."
(
    string chrom;        "Reference sequence chromosome or scaffold"
    uint   chromStart;   "Start position in chromosome"
    uint   chromEnd;     "End position in chromosome"
    string name;         "Name given to a region (preferably unique). Use . if no name is assigned"
    uint   score;        "Indicates how dark the peak will be displayed in the browser (0-1000) "
    char[1]  strand;     "+ or - or . for unknown"
    float  signalValue;  "Measurement of average enrichment for the region"
    float  pValue;       "Statistical significance of signal value (-log10). Set to -1 if not used."
    float  qValue;       "Statistical significance with multiple-test correction applied (FDR -log10). Set to -1 if not used."
    int   peak;          "Point-source called for this peak; 0-based offset from chromStart. Set to -1 if no point-source called."
    enum(a, b) kind;     "An enum"
    int[3] xyz;          "A fixed list"
)
"#;

    #[test]
    fn autosql_types_the_fields_after_the_standard_ones() {
        let fields = autosql_fields(NARROW_PEAK_AS).unwrap();
        assert_eq!(fields[10], ("enum(a, b)".to_string(), "kind".to_string()));
        let layout = BedLayout::from_autosql(Some(NARROW_PEAK_AS), 6).unwrap();
        let schema = bed_schema(&layout).unwrap();
        let ty = |n: &str| schema.field_with_name(n).unwrap().data_type().clone();
        assert_eq!(ty("signalValue"), DataType::Float32, "autoSql float is 32 bits");
        assert_eq!(ty("peak"), DataType::Int32, "autoSql int is 32 bits");
        assert!(matches!(ty("kind"), DataType::Dictionary(_, _)));
        assert!(matches!(ty("xyz"), DataType::FixedSizeList(_, 3)));
        assert!(schema.field_with_name("rest").is_ok());
        assert!(BedLayout::from_autosql(Some("table t\n(\n object x y;\n)"), 0).is_err(), "composites are refused");
    }

    #[test]
    fn named_set_line_with_a_string_dot() {
        let mut layout = BedLayout::named("narrowPeak").unwrap();
        layout.attrs.push(FieldDecl { name: "note".into(), ty: PType::parse("str").unwrap() });
        let mut b = BedBuilder::new(&["c1".into()], &layout, 8).unwrap();
        let f: Vec<&[u8]> = vec![b".", b"0", b".", b"5.5", b"-1", b"-1", b"12", b"."];
        b.push("c1", 0, 10, &f).unwrap();
        let batch = b.finish().unwrap();
        assert_eq!(batch.column_by_name("p_value").unwrap().as_primitive::<arrow_array::types::Float32Type>().value(0), -1.0, "-1 kept");
        assert_eq!(batch.column_by_name("peak").unwrap().as_primitive::<arrow_array::types::Int32Type>().value(0), 12);
        let note = batch.column_by_name("note").unwrap();
        assert!(!note.is_null(0) && note.as_string::<i32>().value(0) == ".", "a string attribute keeps `.`");
        assert!(batch.column_by_name("name").unwrap().is_null(0), "a standard name's `.` is null");
        assert!(b.push("c1", 0, 10, &f[..7]).is_err(), "too few fields for the declaration");
    }
}
