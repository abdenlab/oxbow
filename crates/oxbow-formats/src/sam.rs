//! SAM text, plain, gzip or BGZF: whole scans, and region queries
//! through a tabix or CSI index built with the SAM preset. The records go
//! through the BAM batch builder, so the two forms give one schema.

use std::io::{BufRead, Cursor};
use std::sync::Arc;

use arrow_array::RecordBatch;
use arrow_schema::SchemaRef;

use crate::bam::{BamInner, BamOptions};
use crate::options::{Coords, Region, Select, Table};
use crate::scan::{Compression, OneShotScan, Scan, ScanOptions, SequentialScan};
use crate::tabix::{LineBuilder, LineFormat, LineRole, TabixTable, TextLinesReader};
use crate::open::{CompanionSpec, Fetched, Format, Header, Object, OpenState, Opened, Opening, Role, Step as OpenStep, companion_outcome, first_round, parse_options, read_header, FIRST_READ};
use crate::text::{Encoding, decoded, encoding, is_bgzf, is_gzip};
use crate::{Error, Result};

/// A SAM text file: a cheap handle over the parsed header and index.
#[derive(Clone)]
pub struct SamTable {
    /// Every declared column, for a scan that selects its own.
    full: Arc<BamInner>,
    /// The table's default selection.
    inner: Arc<BamInner>,
    index: Option<Arc<TabixTable>>,
    /// Where the records begin: for BGZF the block holding the header's end
    /// and the decoded bytes to skip in it, for plain gzip the file's start
    /// and the header's decoded length, for plain text the byte after the
    /// last `@` line.
    data_start: (u64, usize),
    coords: Coords,
    schema: SchemaRef,
}

/// The `@` lines as the file holds them. An `UnexpectedEof` error means
/// `bytes` ends before the first record line, so the header may go on.
pub fn header_text_from_bytes(bytes: &[u8]) -> Result<String> {
    let mut reader = decoded(bytes);
    let mut text = String::new();
    let mut line = String::new();
    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            return Err(Error::Io(std::io::Error::new(std::io::ErrorKind::UnexpectedEof, "no record line yet")));
        }
        if !line.starts_with('@') {
            return Ok(text);
        }
        if !line.ends_with('\n') {
            return Err(Error::Io(std::io::Error::new(std::io::ErrorKind::UnexpectedEof, "the header's last line is cut")));
        }
        text.push_str(&line);
    }
}

impl SamTable {
    /// `header_bytes` is the start of the file through the first record
    /// line (or the whole file, when it has no records); `index_bytes` the
    /// tabix or CSI index, or None.
    pub fn open(header_bytes: &[u8], index_bytes: Option<&[u8]>, opts: BamOptions) -> Result<Self> {
        Self::open_with_index(header_bytes, index_bytes.map(TabixTable::from_index_bytes).transpose()?.map(Arc::new), opts)
    }

    /// Open over an index already parsed, shared with other handles on the
    /// file, or over none.
    pub fn open_with_index(header_bytes: &[u8], index: Option<Arc<TabixTable>>, opts: BamOptions) -> Result<Self> {
        let (base, data_start) = Self::parse_header(header_bytes, true)?;
        Self::from_parsed(&base, index, data_start, opts)
    }

    /// A table over a file already parsed: `base`'s header, the index and
    /// where the records begin, with the declaration in `opts`.
    pub fn from_parsed(base: &BamInner, index: Option<Arc<TabixTable>>, data_start: (u64, usize), opts: BamOptions) -> Result<Self> {
        let full = base.declare(crate::bam::declared_tags(opts.tags)?, opts.tags_other)?;
        let (full, inner) = full.with_default(&None)?;
        let schema = opts.coords.label(inner.schema(), crate::bam::POSITIONS);
        Ok(Self { full, inner, index, data_start, coords: opts.coords, schema })
    }

    /// The header from the file's start, with no tags declared, and where
    /// the records begin. With `complete`, `header_bytes` is the whole file,
    /// and a file of header lines only is a header; without it, running out
    /// of bytes before the first record is an `UnexpectedEof` error.
    pub fn parse_header(header_bytes: &[u8], complete: bool) -> Result<(BamInner, (u64, usize))> {
        let header_text = match header_text_from_bytes(header_bytes) {
            Ok(t) => t,
            // A file of header lines only: the header is what there is.
            Err(e) if e.is_unexpected_eof() && complete => header_lines_only(header_bytes)?,
            Err(e) => return Err(e),
        };
        let (header, data_start) = if is_bgzf(header_bytes) {
            let bgzf = noodles::bgzf::io::Reader::new(Cursor::new(header_bytes));
            let mut reader = noodles::sam::io::Reader::new(bgzf);
            let header = reader.read_header()?;
            let v = reader.get_ref().virtual_position();
            (header, (v.compressed(), v.uncompressed() as usize))
        } else {
            // Plain gzip is read from the file's start, skipping the
            // header's decoded bytes.
            let mut reader = noodles::sam::io::Reader::new(Cursor::new(header_text.as_bytes()));
            let header = reader.read_header()?;
            let start = if is_gzip(header_bytes) { (0, header_text.len()) } else { (header_text.len() as u64, 0) };
            (header, start)
        };
        Ok((BamInner::with_text(header, header_text, Vec::new(), Select::Omit)?, data_start))
    }

    pub fn header(&self) -> &noodles::sam::Header {
        self.inner.header()
    }

    pub fn header_text(&self) -> &str {
        self.inner.header_text()
    }

    /// The parsed index, to share with another handle on the file.
    pub fn index(&self) -> Option<&Arc<TabixTable>> {
        self.index.as_ref()
    }

    pub fn has_index(&self) -> bool {
        self.index.is_some()
    }

    pub fn tabix(&self) -> Option<&TabixTable> {
        self.index.as_deref()
    }
}

/// The `@` lines of bytes that hold nothing else.
fn header_lines_only(bytes: &[u8]) -> Result<String> {
    let mut text = String::new();
    decoded(bytes).read_to_string(&mut text)?;
    Ok(text)
}

impl Table for SamTable {
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn schema(&self) -> &SchemaRef {
        &self.schema
    }

    /// The `@SQ` contigs in header order, then the contigs that the index
    /// names and `@SQ` leaves out, of unknown length.
    fn contigs(&self) -> Vec<(String, Option<u64>)> {
        let mut out: Vec<(String, Option<u64>)> = self.inner.contigs().into_iter().map(|(n, l)| (n, Some(l))).collect();
        if let Some(index) = &self.index {
            for name in index.contigs() {
                if !out.iter().any(|(n, _)| n == name) {
                    out.push((name.clone(), None));
                }
            }
        }
        out
    }

    fn scan(&self, region: &Region, opts: &ScanOptions) -> Result<Box<dyn Scan>> {
        Ok(self.coords.apply(self.scan_canonical(region, opts)?, crate::bam::POSITIONS))
    }

    fn scan_union(&self, chrom: &str, intervals: &[(i64, i64)], opts: &ScanOptions) -> Result<Box<dyn Scan>> {
        Ok(self.coords.apply(self.scan_intervals(chrom, intervals, opts)?, crate::bam::POSITIONS))
    }

    /// The index lists every contig with records. The `@SQ` lines of a
    /// text header are not trusted.
    fn contigs_complete(&self) -> bool {
        self.index.is_some()
    }

    fn estimate_bytes(&self, region: &Region) -> Result<Option<u64>> {
        match (region, &self.index) {
            (Region::Locus { chrom, .. }, Some(index)) if self.declared_only(index, chrom) => Ok(Some(0)),
            (_, index) => index.as_ref().map_or(Ok(None), |t| t.estimate_bytes(region)),
        }
    }
}

impl SamTable {
    /// Whether `chrom` is declared by the header but absent from the index.
    /// Such a contig has no records, so a query on it reads nothing. A name
    /// that neither holds is left to the index, which reports it unknown.
    fn declared_only(&self, index: &TabixTable, chrom: &str) -> bool {
        !index.contigs().iter().any(|n| n == chrom) && self.inner.reference_sequence_id(chrom).is_ok()
    }

    fn scan_intervals(&self, chrom: &str, intervals: &[(i64, i64)], opts: &ScanOptions) -> Result<Box<dyn Scan>> {
        let inner = BamInner::for_scan(&self.full, &self.inner, opts)?;
        let intervals = crate::options::indexed_union(chrom, intervals)?;
        let index = self.index.as_ref().ok_or_else(|| Error::InvalidInput("a region query needs a tabix or CSI index built with the SAM preset; without one the file can only be scanned whole".into()))?;
        if self.declared_only(index, chrom) {
            return Ok(Box::new(OneShotScan::new(inner.schema().clone(), Vec::new(), opts.clone(), |_| Ok(Vec::new()))));
        }
        index.scan_lines_of(Box::new(SamLines { table: inner.clone() }), inner.schema().clone(), chrom, intervals, opts.clone())
    }

    fn scan_canonical(&self, region: &Region, opts: &ScanOptions) -> Result<Box<dyn Scan>> {
        match region {
            Region::Locus { chrom, start, end } => self.scan_intervals(chrom, &[(*start, *end)], opts),
            Region::All => {
                let inner = BamInner::for_scan(&self.full, &self.inner, opts)?;
                let (offset, skip) = self.data_start;
                let reader = TextLinesReader::new(Box::new(SamLines { table: inner.clone() }), Vec::new(), inner.schema().clone());
                Ok(Box::new(SequentialScan::new(Box::new(reader), Compression::Auto, offset, skip, opts)))
            }
            Region::Unplaced => Err(Error::InvalidInput("a SAM index does not place its unmapped records; scan the file whole and filter on chrom".into())),
        }
    }
}

/// SAM lines, parsed by noodles and built by the BAM batch builder.
pub struct SamLines {
    pub table: Arc<BamInner>,
}

impl LineFormat for SamLines {
    fn builder<'a>(&'a self, _names: &[String], batch_size: usize) -> Result<Box<dyn LineBuilder + 'a>> {
        Ok(Box::new(SamLineBuilder { b: crate::bam::BatchBuilder::new(&self.table, batch_size), text: noodles::sam::Record::default() }))
    }

    fn role(&self, line: &[u8]) -> LineRole {
        if line.is_empty() || line[0] == b'@' { LineRole::Skip } else { LineRole::Record }
    }
}

/// SAM lines go through noodles' record parser into the BAM builder.
struct SamLineBuilder<'a> {
    b: crate::bam::BatchBuilder<'a>,
    text: noodles::sam::Record,
}

impl LineBuilder for SamLineBuilder<'_> {
    fn push_line(&mut self, line: &[u8]) -> Result<()> {
        crate::bam::read_sam_line(line, &mut self.text)?;
        self.b.push_sam(&self.text)
    }
    fn len(&self) -> usize {
        self.b.len()
    }
    fn finish(&mut self) -> Result<RecordBatch> {
        self.b.finish()
    }
}

// ------------------------------------------------------------ opening

/// SAM through the open protocol: the header lines from the file's start
/// and the tabix or CSI index beside it, in one round. The index is used
/// only for a BGZF file. A plain-gzip SAM can only be read whole.
pub struct SamFormat;

impl Format for SamFormat {
    fn capabilities(&self) -> crate::open::Capabilities {
        crate::open::Capabilities::ALIGNMENTS
    }

    fn name(&self) -> &'static str {
        "sam"
    }
    fn companions(&self) -> &'static [CompanionSpec] {
        crate::tabix::TABIX_COMPANIONS
    }
    fn open(&self, size: Option<u64>) -> Result<Opening<Arc<dyn Opened>>> {
        Ok(Opening::new(Box::new(SamOpening { have: FIRST_READ, asked: false }), size))
    }
}

struct SamOpening {
    have: u64,
    asked: bool,
}

impl OpenState<Arc<dyn Opened>> for SamOpening {
    fn step(&mut self, fetched: &Fetched) -> Result<OpenStep<Arc<dyn Opened>>> {
        if !std::mem::replace(&mut self.asked, true) {
            return Ok(first_round(&[Role::Index]));
        }
        let parsed = read_header(fetched, &mut self.have, |b, complete| {
            let enc = encoding(b, complete)?;
            SamTable::parse_header(b, complete).map(|(base, start)| (base, start, enc))
        })?;
        let (base, data_start, enc) = match parsed {
            Header::Need(r) => return Ok(OpenStep::Need(vec![r])),
            Header::Parsed(p) => p,
        };
        let index = match enc {
            Encoding::Bgzf => fetched.whole(&Object::Companion(Role::Index)).map(TabixTable::from_index_bytes).transpose()?.map(Arc::new),
            Encoding::Gzip if fetched.whole(&Object::Companion(Role::Index)).is_some() => return Err(crate::lines::index_for_gzip("sam")),
            _ => None,
        };
        let info = serde_json::json!({
            "format": "sam",
            "contigs": base.contigs(),
            "companions": { "index": if enc == Encoding::Bgzf { companion_outcome(fetched, Role::Index) } else { Some("not used: the file is not BGZF") } },
        });
        Ok(OpenStep::Done(Arc::new(SamOpened { base, index, data_start, size: fetched.end(&Object::Main), info })))
    }
}

/// An opened SAM: its parsed header and index, shared by its tables.
pub struct SamOpened {
    base: BamInner,
    index: Option<Arc<TabixTable>>,
    data_start: (u64, usize),
    size: Option<u64>,
    info: serde_json::Value,
}

impl SamOpened {
    pub fn base(&self) -> &BamInner {
        &self.base
    }

    pub fn index(&self) -> Option<&Arc<TabixTable>> {
        self.index.as_ref()
    }

    /// A table with the declaration in `opts`.
    pub fn sam_table(&self, opts: BamOptions) -> Result<SamTable> {
        SamTable::from_parsed(&self.base, self.index.clone(), self.data_start, opts)
    }
}

impl Opened for SamOpened {
    fn format(&self) -> &'static str {
        "sam"
    }
    fn size(&self) -> Option<u64> {
        self.size
    }
    fn info(&self) -> &serde_json::Value {
        &self.info
    }
    fn table(&self, options: &str) -> Result<Arc<dyn Table>> {
        Ok(Arc::new(self.sam_table(parse_options(options, "SAM")?)?))
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

/// A SAM header in pysam's `to_dict()` layout: `HD` a map, `SQ`, `RG` and
/// `PG` lists of maps, and `CO` a list of strings. Each key is present only
/// when the header has such lines. `SQ`'s `LN` is a number, and every other
/// value is the header's text.
///
/// Inside a line the identifying tag comes first (`VN` in `HD`, `SN` and
/// `LN` in `SQ`, `ID` in `RG` and `PG`), then the other tags in file order.
/// The maps are written in order, so a Python dict or a JSON object keeps it.
pub struct SamHeaderDict<'a>(pub &'a noodles::sam::Header);

/// Header bytes as text. A header that the core parsed is UTF-8 in practice;
/// any byte that is not is replaced.
fn sam_text(bytes: &[u8]) -> std::borrow::Cow<'_, str> {
    String::from_utf8_lossy(bytes)
}

/// The nonstandard tags of one `@` line, as text, in file order.
fn sam_fields<'a, T, V>(fields: impl IntoIterator<Item = (&'a T, &'a V)>) -> Vec<(std::borrow::Cow<'a, str>, std::borrow::Cow<'a, str>)>
where
    T: AsRef<[u8; 2]> + 'a,
    V: AsRef<[u8]> + 'a,
{
    fields.into_iter().map(|(t, v)| (sam_text(t.as_ref()), sam_text(v.as_ref()))).collect()
}

/// One `@` line: its identifying field, then `LN` for `SQ`, then the rest.
struct SamLine<'a> {
    id: (&'static str, std::borrow::Cow<'a, str>),
    length: Option<usize>,
    fields: Vec<(std::borrow::Cow<'a, str>, std::borrow::Cow<'a, str>)>,
}

impl serde::Serialize for SamLine<'_> {
    fn serialize<Z: serde::Serializer>(&self, s: Z) -> std::result::Result<Z::Ok, Z::Error> {
        use serde::ser::SerializeMap;
        let mut map = s.serialize_map(None)?;
        map.serialize_entry(self.id.0, &self.id.1)?;
        if let Some(length) = self.length {
            map.serialize_entry("LN", &length)?;
        }
        for (tag, value) in &self.fields {
            map.serialize_entry(tag, value)?;
        }
        map.end()
    }
}

impl serde::Serialize for SamHeaderDict<'_> {
    fn serialize<Z: serde::Serializer>(&self, s: Z) -> std::result::Result<Z::Ok, Z::Error> {
        use serde::ser::SerializeMap;
        let header = self.0;
        let mut map = s.serialize_map(None)?;
        if let Some(hd) = header.header() {
            // The version is a typed field; serialize it as the text "1.6".
            let line = SamLine { id: ("VN", hd.version().to_string().into()), length: None, fields: sam_fields(hd.other_fields()) };
            map.serialize_entry("HD", &line)?;
        }
        let sq = header.reference_sequences();
        if !sq.is_empty() {
            let lines: Vec<_> = sq
                .iter()
                .map(|(name, m)| SamLine { id: ("SN", sam_text(name)), length: Some(m.length().get()), fields: sam_fields(m.other_fields()) })
                .collect();
            map.serialize_entry("SQ", &lines)?;
        }
        let rg = header.read_groups();
        if !rg.is_empty() {
            let lines: Vec<_> = rg
                .iter()
                .map(|(id, m)| SamLine { id: ("ID", sam_text(id)), length: None, fields: sam_fields(m.other_fields()) })
                .collect();
            map.serialize_entry("RG", &lines)?;
        }
        let pg = header.programs().as_ref();
        if !pg.is_empty() {
            let lines: Vec<_> = pg
                .iter()
                .map(|(id, m)| SamLine { id: ("ID", sam_text(id)), length: None, fields: sam_fields(m.other_fields()) })
                .collect();
            map.serialize_entry("PG", &lines)?;
        }
        let co = header.comments();
        if !co.is_empty() {
            let lines: Vec<_> = co.iter().map(|c| sam_text(c)).collect();
            map.serialize_entry("CO", &lines)?;
        }
        map.end()
    }
}
