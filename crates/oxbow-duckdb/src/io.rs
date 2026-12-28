//! Reading through DuckDB's file system, so a path may be local or any URL
//! DuckDB reads (with httpfs: `s3://`, `gs://`, `https://`, ...), with
//! DuckDB's own settings and secrets.

use duckdb_neo::Result;
use duckdb_neo::connection::Context;
use duckdb_neo::file::{File, FileBuilder, FileSystem};


/// A file opened for positional reads from several threads.
pub fn open(context: &Context, path: &str) -> Result<File> {
    let fs = FileSystem::new(context)?;
    FileBuilder::new(&fs, path)?.read().parallel_access().open()
}

/// Every byte of a small file, such as an index.
pub fn whole(context: &Context, path: &str) -> Result<Vec<u8>> {
    let f = open(context, path)?;
    let size = f.size()? as usize;
    f.read_at(0, size)
}

/// The bytes `[start, end)` of a file, clamped to its size.
pub fn range(file: &File, size: u64, start: u64, end: u64) -> Result<Option<Vec<u8>>> {
    let end = end.min(size);
    if start >= end {
        return Ok(None);
    }
    file.read_at(start as usize, (end - start) as usize).map(Some)
}
