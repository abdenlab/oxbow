//! Openings of the tabix-indexed text formats that have no header to parse
//! at open: BED, GFF3, GTF and any delimited text of loci. One opening
//! serves the four. It reads the file's first bytes, for the encoding, and
//! the tabix or CSI index, in one round.
//!
//! The encoding decides what the opening keeps. A BGZF file keeps its
//! index. A plain file cannot be indexed, so an index found beside it is
//! not used. A plain-gzip file is read whole; an index found beside it is
//! an error, since it cannot match the file, and the caller either
//! recompresses with bgzip or turns the index off.

use std::sync::Arc;

use crate::bed::{BedOptions, BedTable};
use crate::generic::{GenericOptions, GenericTable};
use crate::gxf::{Flavor, GxfOptions, GxfTable};
use crate::open::{CompanionSpec, Fetched, Format, Header, Object, OpenState, Opened, Opening, Role, Step, companion_outcome, parse_options, read_header, Request};
use crate::options::Table;
use crate::tabix::{TABIX_COMPANIONS, TabixTable};
use crate::text::{Encoding, encoding};
use crate::{Error, Result};

/// How many bytes of the file's start tell its encoding (noodles' BGZF
/// check reads 18).
const HEAD: u64 = 64;

/// Which of the four formats an opening serves.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Lines {
    Bed,
    Gff,
    Gtf,
    /// Any delimited text with declared columns.
    Tabix,
}

impl Lines {
    fn name(self) -> &'static str {
        match self {
            Lines::Bed => "bed",
            Lines::Gff => "gff",
            Lines::Gtf => "gtf",
            Lines::Tabix => "tabix",
        }
    }
}

/// A text format through the open protocol.
pub struct LinesFormat(pub Lines);

pub static BED: LinesFormat = LinesFormat(Lines::Bed);
pub static GFF: LinesFormat = LinesFormat(Lines::Gff);
pub static GTF: LinesFormat = LinesFormat(Lines::Gtf);
pub static TABIX: LinesFormat = LinesFormat(Lines::Tabix);

impl Format for LinesFormat {
    fn capabilities(&self) -> crate::open::Capabilities {
        crate::open::Capabilities::LOCI
    }

    fn name(&self) -> &'static str {
        self.0.name()
    }
    fn aliases(&self) -> &'static [&'static str] {
        match self.0 {
            Lines::Gff => &["gff3"],
            Lines::Tabix => &["generic"],
            _ => &[],
        }
    }
    fn companions(&self) -> &'static [CompanionSpec] {
        TABIX_COMPANIONS
    }
    fn open(&self, size: Option<u64>) -> Result<Opening<Arc<dyn Opened>>> {
        Ok(Opening::new(Box::new(LinesOpening { kind: self.0, asked: false }), size))
    }
}

struct LinesOpening {
    kind: Lines,
    asked: bool,
}

/// The error for an index found beside a plain-gzip file, which no index
/// can address.
pub(crate) fn index_for_gzip(format: &str) -> Error {
    Error::InvalidInput(format!("an index was found for this {format} file, but the file is gzip, not BGZF, so it cannot be indexed; recompress it with bgzip, or turn the index off"))
}

impl OpenState<Arc<dyn Opened>> for LinesOpening {
    fn step(&mut self, fetched: &Fetched) -> Result<Step<Arc<dyn Opened>>> {
        if !std::mem::replace(&mut self.asked, true) {
            return Ok(Step::Need(vec![Request::span(Object::Main, 0, HEAD), Request::whole(Object::Companion(Role::Index))]));
        }
        if let Some(why) = fetched.absence(&Object::Main) {
            return Err(Error::InvalidInput(format!("the file to open is {}", why.as_str())));
        }
        let (head, complete) = fetched.prefix(&Object::Main);
        let enc = encoding(head, complete)?;
        let index_bytes = fetched.whole(&Object::Companion(Role::Index));
        let (index, outcome) = match enc {
            Encoding::Bgzf => (index_bytes.map(TabixTable::from_index_bytes).transpose()?.map(Arc::new), companion_outcome(fetched, Role::Index)),
            Encoding::Plain => (None, index_bytes.map(|_| "not used: the file is not compressed")),
            Encoding::Gzip if index_bytes.is_some() => return Err(index_for_gzip(self.kind.name())),
            Encoding::Gzip => (None, companion_outcome(fetched, Role::Index)),
        };
        let contigs: Vec<&String> = index.as_ref().map(|t| t.contigs().iter().collect()).unwrap_or_default();
        let info = serde_json::json!({
            "format": self.kind.name(),
            "contigs": contigs,
            "encoding": match enc { Encoding::Plain => "plain", Encoding::Gzip => "gzip", Encoding::Bgzf => "bgzf" },
            "companions": { "index": outcome },
        });
        Ok(Step::Done(Arc::new(LinesOpened { kind: self.kind, index, encoding: enc, size: fetched.end(&Object::Main), info })))
    }
}

/// An opened BED, GFF3, GTF or delimited text file: its index, shared by
/// its tables.
pub struct LinesOpened {
    kind: Lines,
    index: Option<Arc<TabixTable>>,
    encoding: Encoding,
    size: Option<u64>,
    info: serde_json::Value,
}

impl LinesOpened {
    pub fn index(&self) -> Option<&Arc<TabixTable>> {
        self.index.as_ref()
    }

    pub fn encoding(&self) -> Encoding {
        self.encoding
    }

    /// A BED table with `options`.
    pub fn bed_table(&self, options: BedOptions) -> Result<BedTable> {
        BedTable::open_with_index(self.index.clone(), options)
    }

    /// A GFF3 or GTF table with `options`, as the file was opened.
    pub fn gxf_table(&self, options: GxfOptions) -> Result<GxfTable> {
        let flavor = if self.kind == Lines::Gtf { Flavor::Gtf } else { Flavor::Gff3 };
        GxfTable::open_with_index(self.index.clone(), flavor, options)
    }

    /// A table of delimited text with `options`.
    pub fn generic_table(&self, options: GenericOptions) -> Result<GenericTable> {
        GenericTable::open_with_index(self.index.clone(), options)
    }

    /// The GFF3 directives (`##` lines) before the first feature, as a
    /// follow-up opening: the file's start, read until a feature line or
    /// its end, whatever its encoding.
    pub fn directives(&self) -> Result<Opening<Vec<String>>> {
        Ok(Opening::new(Box::new(Directives { have: 0 }), self.size))
    }
}

struct Directives {
    have: u64,
}

impl OpenState<Vec<String>> for Directives {
    fn step(&mut self, fetched: &Fetched) -> Result<Step<Vec<String>>> {
        if self.have == 0 {
            self.have = crate::open::FIRST_READ;
            return Ok(Step::Need(vec![Request::span(Object::Main, 0, self.have)]));
        }
        let parsed = read_header(fetched, &mut self.have, |b, complete| {
            if !complete && crate::gxf::directives_need_more(b) {
                return Err(Error::Io(std::io::Error::new(std::io::ErrorKind::UnexpectedEof, "the directives may go on")));
            }
            Ok(crate::gxf::directives(b))
        })?;
        Ok(match parsed {
            Header::Parsed(d) => Step::Done(d),
            Header::Need(r) => Step::Need(vec![r]),
        })
    }
}

impl Opened for LinesOpened {
    fn format(&self) -> &'static str {
        self.kind.name()
    }
    fn size(&self) -> Option<u64> {
        self.size
    }
    fn info(&self) -> &serde_json::Value {
        &self.info
    }
    fn table(&self, options: &str) -> Result<Arc<dyn Table>> {
        let index = self.index.clone();
        Ok(match self.kind {
            Lines::Bed => Arc::new(BedTable::open_with_index(index, parse_options::<BedOptions>(options, "BED")?)?),
            Lines::Gff => Arc::new(GxfTable::open_with_index(index, Flavor::Gff3, parse_options::<GxfOptions>(options, "GFF")?)?),
            Lines::Gtf => Arc::new(GxfTable::open_with_index(index, Flavor::Gtf, parse_options::<GxfOptions>(options, "GTF")?)?),
            Lines::Tabix => Arc::new(GenericTable::open_with_index(index, parse_options::<GenericOptions>(options, "tabix")?)?),
        })
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}
