//! oxbow tables as DuckDB table functions, through DuckDB's C API v2
//! (`duckdb-neo`), at parity with `oxbow-datafusion`:
//!
//! `read_bam`, `read_vcf`, `read_bcf`, `read_bed`, `read_gff`, `read_gtf`,
//! `read_tabix`, `read_bigwig` and `read_bigbed` (with `zoom`), `read_fasta`
//! and `read_fastq`. Each takes the path, and the named parameters
//! `options` (the JSON of the format's options, as the oxbow classes
//! build it), `batch_size`, `min_partition_bytes`, and, by format, `index`,
//! `gzi` and `zoom`.
//!
//! - **Filters choose the parts of the file read.** The filter pushdown
//!   callback reads the predicates on `chrom`, `start` and `end` and
//!   accepts none, so DuckDB applies every filter to the rows; the
//!   predicate only picks the partitions, as in the DataFusion provider.
//! - **Projection pushdown.** Only the queried columns are decoded.
//! - **Parallel scans** over the core's partitions, with as many workers as
//!   DuckDB's `threads` setting allows.
//! - **DuckDB's file system.** Local paths, and with httpfs `s3://`,
//!   `https://` and the rest, with DuckDB's settings and secrets.
//! - **Arrow import without a copy.**
//!
//! The filter callback and the global init are in the C API's unstable
//! surface, so the extension loads only in the DuckDB version it was built
//! for (v2.0.1).

mod arrow;
mod cache;
mod filter;
mod formats;
mod function;
mod io;
mod source;

use duckdb_neo::error::Error;
use duckdb_neo::extension::Extension;
use duckdb_neo::{Result, duckdb_entrypoint_c_api_v2};

#[duckdb_entrypoint_c_api_v2(extension_name = "oxbow", api_version = "2.0.1")]
pub fn entrypoint(extension: &Extension) -> Result<()> {
    for kind in formats::ALL {
        function::register(extension, kind)?;
    }
    Ok(())
}

pub(crate) fn fail(e: impl std::fmt::Display) -> Error {
    Error::invalid_input(format!("oxbow: {e}"))
}
