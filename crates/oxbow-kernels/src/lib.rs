//! Kernels over Arrow tables of genomic intervals.
//!
//! As in Arrow's compute kernels, a kernel is a function from Arrow arrays
//! or batches to Arrow arrays. It does no I/O, no scheduling and no memory
//! management, and it keeps no state between calls. The engine decides
//! what goes in, in what chunks, and what happens to the output.
//!
//! - [`raster`]: the operations over bins (`rasterize`, `resample`,
//!   `resample_summaries`) over a [`raster::Grid`].
//! - [`events`]: the positions a table of intervals starts and ends at.
//!
//! [`expr`] and [`columns`] are not kernels: they serve the kernels, and
//! the hosts use `expr` to filter and compute columns.
//!
//! The crate depends on Arrow alone, so it works on any Arrow input,
//! whatever read it.

pub mod columns;
pub mod events;
pub mod expr;
pub mod raster;

#[derive(Debug, thiserror::Error)]
pub enum Error {
    #[error("arrow: {0}")]
    Arrow(#[from] arrow_schema::ArrowError),
    #[error("invalid input: {0}")]
    InvalidInput(String),
    /// A summary input whose cells do not nest in the requested grid, so
    /// that they cannot be combined exactly: the caller
    /// may fall back to the cells' own extents.
    #[error("misaligned: {0}")]
    Misaligned(String),
}

pub type Result<T> = std::result::Result<T, Error>;
