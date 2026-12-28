//! The sans-I/O core of oxbow. It says which bytes it needs and never
//! fetches them: a scan or a partition plan answers "fetch these ranges"
//! until it is done ([`scan`], [`partition`]), and an opening does the same
//! for a file's header and companions ([`open`], [`request`]).
//!
//! It also holds what every format shares: the table vocabulary
//! ([`options`]), tables limited to declared regions ([`restrict`]), binning indexes ([`index`]), the tabix container of
//! text lines ([`tabix`]), sparse byte buffers ([`source`]) and loci
//! ([`locus`]). The formats themselves live in `oxbow-formats`.

pub mod adapt;
pub mod index;
pub mod locus;
pub mod open;
pub mod options;
pub mod partition;
pub mod plan;
pub mod request;
pub mod restrict;
pub mod scan;
pub mod snapshot;
pub mod source;
pub mod tabix;
pub mod text;

use std::io;

#[derive(Debug, thiserror::Error)]
pub enum Error {
    #[error("arrow: {0}")]
    Arrow(#[from] arrow_schema::ArrowError),
    #[error("io: {0}")]
    Io(#[from] io::Error),
    #[error("invalid input: {0}")]
    InvalidInput(String),
    #[error("invalid data: {0}")]
    InvalidData(String),
    /// A summary input whose cells do not nest in the requested grid, so
    /// that they cannot be combined exactly: the caller
    /// may fall back to the cells' own extents.
    #[error("misaligned: {0}")]
    Misaligned(String),
}

impl Error {
    /// The message without the kind that `Display` puts first, for a
    /// host that maps the kind to its own error type (Python's
    /// `ValueError`). `Misaligned` keeps its kind, which callers match on.
    pub fn message(&self) -> String {
        match self {
            Error::InvalidInput(m) | Error::InvalidData(m) => m.clone(),
            Error::Io(e) => e.to_string(),
            Error::Arrow(e) => e.to_string(),
            Error::Misaligned(_) => self.to_string(),
        }
    }

    /// True when the failure is a byte source that ran out: the caller
    /// fetched too little (a header longer than the first fetch).
    pub fn is_unexpected_eof(&self) -> bool {
        matches!(self, Error::Io(e) if e.kind() == io::ErrorKind::UnexpectedEof)
    }
}

pub type Result<T> = std::result::Result<T, Error>;
