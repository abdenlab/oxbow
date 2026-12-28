//! FASTQ, plain or gzip, read from its start to its end.

use std::sync::Arc;

use arrow_schema::SchemaRef;

use crate::adapt::{maybe_project, project_schema};
use crate::options::{Region, Table};
use crate::scan::{Compression, Scan, ScanOptions, SequentialScan};
use crate::seq::{FastqReader, seq_schema};
use crate::{Error, Result};

/// How a FASTQ is read: whether `quality_scores` is emitted, the Phred
/// offset of its characters (33, or 64 for old Illumina files), the
/// projection.
#[derive(Debug, Clone, serde::Deserialize)]
#[serde(default)]
pub struct FastqOptions {
    #[serde(alias = "qualityScores")]
    pub quality_scores: bool,
    #[serde(alias = "qualityOffset")]
    pub quality_offset: u8,
}

impl Default for FastqOptions {
    fn default() -> Self {
        Self { quality_scores: true, quality_offset: 33 }
    }
}

/// A FASTQ, plain or gzip, read from its start to its end.
/// Multi-line records are refused.
#[derive(Debug, Clone)]
pub struct FastqTable {
    full: SchemaRef,
    view: SchemaRef,
    options: FastqOptions,
}

impl FastqTable {
    pub fn open(options: FastqOptions) -> Result<Self> {
        let full = Arc::new(seq_schema(false, options.quality_scores.then_some(false)));
        let view = match &None::<Vec<String>> {
            Some(c) => project_schema(&full, c)?.0,
            None => full.clone(),
        };
        Ok(Self { full, view, options })
    }
}

impl Table for FastqTable {
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn schema(&self) -> &SchemaRef {
        &self.view
    }

    fn contigs(&self) -> Vec<(String, Option<u64>)> {
        Vec::new()
    }

    fn scan(&self, region: &Region, opts: &ScanOptions) -> Result<Box<dyn Scan>> {
        match region {
            Region::All => {
                let reader = FastqReader::new(self.full.clone(), self.options.quality_offset);
                let scan: Box<dyn Scan> = Box::new(SequentialScan::new(Box::new(reader), Compression::Auto, 0, 0, opts));
                maybe_project(scan, &self.full, &opts.columns)
            }
            Region::Locus { .. } => Err(Error::InvalidInput("a FASTQ has no regions: scan it whole".into())),
            Region::Unplaced => Err(Error::InvalidInput("a FASTQ has no unplaced records".into())),
        }
    }
}

// ------------------------------------------------------------ opening

/// FASTQ through the open protocol: the file's first bytes, for its
/// encoding and size. A FASTQ has no header and no index, and is read
/// whole, plain or gzip.
pub struct FastqFormat;

impl crate::open::Format for FastqFormat {
    fn capabilities(&self) -> crate::open::Capabilities {
        crate::open::Capabilities::RECORDS
    }

    fn name(&self) -> &'static str {
        "fastq"
    }
    fn open(&self, size: Option<u64>) -> Result<crate::open::Opening<Arc<dyn crate::open::Opened>>> {
        Ok(crate::open::Opening::new(Box::new(FastqOpening { asked: false }), size))
    }
}

struct FastqOpening {
    asked: bool,
}

impl crate::open::OpenState<Arc<dyn crate::open::Opened>> for FastqOpening {
    fn step(&mut self, fetched: &crate::open::Fetched) -> Result<crate::open::Step<Arc<dyn crate::open::Opened>>> {
        use crate::open::{Object, Request, Step};
        use crate::text::{Encoding, encoding};
        if !std::mem::replace(&mut self.asked, true) {
            return Ok(Step::Need(vec![Request::span(Object::Main, 0, 64)]));
        }
        if let Some(why) = fetched.absence(&Object::Main) {
            return Err(Error::InvalidInput(format!("the file to open is {}", why.as_str())));
        }
        let (head, complete) = fetched.prefix(&Object::Main);
        let enc = encoding(head, complete)?;
        let info = serde_json::json!({
            "format": "fastq",
            "encoding": match enc { Encoding::Plain => "plain", Encoding::Gzip => "gzip", Encoding::Bgzf => "bgzf" },
        });
        Ok(Step::Done(Arc::new(FastqOpened { size: fetched.end(&Object::Main), info })))
    }
}

/// An opened FASTQ: nothing is parsed at open, so a table is only its
/// options.
pub struct FastqOpened {
    size: Option<u64>,
    info: serde_json::Value,
}

impl crate::open::Opened for FastqOpened {
    fn format(&self) -> &'static str {
        "fastq"
    }
    fn size(&self) -> Option<u64> {
        self.size
    }
    fn info(&self) -> &serde_json::Value {
        &self.info
    }
    fn table(&self, options: &str) -> Result<Arc<dyn Table>> {
        Ok(Arc::new(FastqTable::open(crate::open::parse_options(options, "FASTQ")?)?))
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}
