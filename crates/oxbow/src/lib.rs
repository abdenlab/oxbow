//! Region reads of genomic file formats into Arrow, for the browser and
//! for engines.
//!
//! A read is three phases: *plan* the byte ranges a region needs from the
//! index, *fetch* them (the caller's job, asynchronously), and *scan* them
//! from a [`source::SparseBuffer`] into record batches of a CompoSeq schema.
//! Opening a file works the same way ([`open`]): the format says what it
//! needs, the host fetches it, and the opening goes on.
//!
//! This crate is a facade over `oxbow-core`, `oxbow-formats` and
//! `oxbow-kernels`, under one set of module paths.

pub use oxbow_core::{Error, Result, adapt, locus, open, options, partition, plan, restrict, scan, snapshot, source, tabix};
pub use oxbow_formats::{bam, bbi, bcf, bed, cram, declare, discover, fasta, fastq, generic, gxf, lines, sam, seq, vcf};

/// Binning indexes (BAI, CSI, TBI), from `oxbow-core`, and [`from_bytes`],
/// which reads any of the three.
pub mod index {
    pub use oxbow_core::index::*;
    pub use oxbow_formats::bai::read_index as from_bytes;
}

/// The registry of every format this build reads.
pub fn registry() -> open::Registry {
    open::Registry::new(oxbow_formats::formats::formats()).expect("the formats' names are distinct")
}

use arrow_array::RecordBatch;
use arrow_schema::SchemaRef;

/// The raster kernels, from `oxbow-kernels`, returning this crate's
/// [`Result`].
pub mod raster {
    use arrow_array::RecordBatch;
    pub use oxbow_kernels::raster::*;
    /// A kernel error, such as one from [`Grid::new`], as this crate's.
    pub use oxbow_formats::kernel_error;

    pub fn rasterize(members: &RecordBatch, grid: &Grid, req: &Request) -> crate::Result<(RecordBatch, Report)> {
        oxbow_kernels::raster::rasterize(members, grid, req).map_err(oxbow_formats::kernel_error)
    }

    pub fn resample(raster: &RecordBatch, grid: &Grid, req: &Request) -> crate::Result<(RecordBatch, Report)> {
        oxbow_kernels::raster::resample(raster, grid, req).map_err(oxbow_formats::kernel_error)
    }

    pub fn resample_summaries(summaries: &RecordBatch, grid: &Grid, req: &Request) -> crate::Result<(RecordBatch, Report)> {
        oxbow_kernels::raster::resample_summaries(summaries, grid, req).map_err(oxbow_formats::kernel_error)
    }
}

/// The events kernel, from `oxbow-kernels`, returning this crate's
/// [`Result`].
pub mod events {
    use arrow_array::RecordBatch;
    pub use oxbow_kernels::events::*;

    pub fn run(batch: &RecordBatch, req: &EventRequest) -> crate::Result<RecordBatch> {
        oxbow_kernels::events::run(batch, req).map_err(oxbow_formats::kernel_error)
    }
}

/// Filters and computed columns, from `oxbow-kernels`, returning this
/// crate's [`Result`].
pub mod expr {
    use arrow_array::RecordBatch;
    pub use oxbow_kernels::expr::*;

    pub fn filter_batch(batch: &RecordBatch, filter: &str) -> crate::Result<RecordBatch> {
        oxbow_kernels::expr::filter_batch(batch, filter).map_err(oxbow_formats::kernel_error)
    }

    pub fn with_value_column(batch: &RecordBatch, expr: &str, name: &str) -> crate::Result<RecordBatch> {
        oxbow_kernels::expr::with_value_column(batch, expr, name).map_err(oxbow_formats::kernel_error)
    }
}

/// The rows of a table of intervals, each a [`options::Region::Locus`]
/// checked by [`options::Region::interval`]. The table has `chrom`,
/// `start` and `end` columns, 0-based and half-open. A null `end` is an
/// open end ([`options::OPEN_END`]). A missing column, a `start` labeled
/// 1-based, a null `chrom` or `start`, and a bad interval are errors, and
/// each error names the row.
pub fn table_intervals(batch: &RecordBatch) -> Result<Vec<options::Region>> {
    use oxbow_formats::kernel_error;
    use oxbow_kernels::columns;
    columns::require_canonical(batch, "interval table").map_err(kernel_error)?;
    let missing: Vec<&str> = ["chrom", "start", "end"].into_iter().filter(|c| batch.column_by_name(c).is_none()).collect();
    if !missing.is_empty() {
        return Err(Error::InvalidInput(format!(
            "a table of intervals needs chrom, start and end columns; missing {}",
            missing.join(", ")
        )));
    }
    let column = |name: &str| batch.column_by_name(name).expect("checked above");
    let chroms = columns::strings(column("chrom"), "the interval table's chrom").map_err(kernel_error)?;
    let starts = columns::ints(column("start"), "the interval table's start").map_err(kernel_error)?;
    let ends = columns::ints(column("end"), "the interval table's end").map_err(kernel_error)?;
    let at = |row: usize, why: String| Error::InvalidInput(format!("the interval table's row at index {row}: {why}"));
    let mut out = Vec::with_capacity(batch.num_rows());
    for (row, ((chrom, start), end)) in chroms.into_iter().zip(starts).zip(ends).enumerate() {
        let chrom = chrom.ok_or_else(|| at(row, "the chrom is null".to_string()))?;
        let start = start.ok_or_else(|| at(row, "the start is null".to_string()))?;
        let region = options::Region::interval(&chrom, start, end).map_err(|e| match e {
            Error::InvalidInput(m) => at(row, m),
            other => other,
        })?;
        out.push(region);
    }
    Ok(out)
}

/// Serialize batches as an Arrow IPC stream.
pub fn to_ipc_stream(batches: &[RecordBatch], schema: &SchemaRef) -> Result<Vec<u8>> {
    let mut writer = arrow_ipc::writer::StreamWriter::try_new(Vec::new(), schema)?;
    for batch in batches {
        writer.write(batch)?;
    }
    writer.finish()?;
    Ok(writer.into_inner()?)
}

/// The schema alone as an IPC stream with no batches.
pub fn schema_ipc(schema: &SchemaRef) -> Result<Vec<u8>> {
    to_ipc_stream(&[], schema)
}
