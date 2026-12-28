//! oxbow's tables over object_store, for Rust hosts that read through it:
//! the DataFusion provider today, and an R binding or a CLI later.
//!
//! - [`Location`]: a file in a store, with its size probe and whole reads.
//! - [`drive`]: async drivers that answer the core's requests from a
//!   location: opening a file through the open protocol, splitting a table
//!   into partitions, and filling a scan's byte ranges.
//! - `store` (feature `resolve`): from a URL and storage options to a
//!   location, with the policy for schemes, presigned URLs, credentials
//!   and S3 regions.
//!
//! DuckDB, Python and the browser fetch through their own file systems and
//! do not use this crate.

pub mod drive;
mod location;
#[cfg(feature = "resolve")]
pub mod store;

pub use location::Location;

#[derive(Debug, thiserror::Error)]
pub enum Error {
    #[error(transparent)]
    Store(#[from] object_store::Error),
    #[error(transparent)]
    Core(#[from] oxbow_core::Error),
    /// A URL, storage option or credential the policy refuses.
    #[error("{0}")]
    Invalid(String),
    /// A lookup the policy makes failed: an S3 bucket's region.
    #[error("{0}")]
    Lookup(String),
}

pub type Result<T> = std::result::Result<T, Error>;
