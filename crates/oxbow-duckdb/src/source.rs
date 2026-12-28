//! What bind makes for every format: the file, its table, which every
//! query of the bind scans with its own columns, and the index bytes that
//! partition planning has fetched.

use std::sync::{Arc, Mutex};

use duckdb_neo::Result;
use duckdb_neo::file::File;
use oxbow::options::Table;
use oxbow::partition::Partition;
use oxbow::plan::{Plan, PlanOptions, Query};
use oxbow::source::{SparseBuffer, coalesce};

use crate::{fail, io};

pub struct Source {
    pub path: String,
    pub size: u64,
    /// The table as the options declare it; a scan selects its columns.
    pub table: Arc<dyn Table>,
    /// Index bytes fetched for `plan_partitions` (the bbi R-tree), kept
    /// for later scans, and shared with later binds of the same file
    /// through the cache of opened files.
    index: Arc<Mutex<SparseBuffer>>,
}

impl Source {
    pub fn new(path: String, size: u64, table: Arc<dyn Table>, index: Arc<Mutex<SparseBuffer>>) -> Result<Self> {
        Ok(Self { path, size, table, index })
    }

    /// The partitions of `query` (see `oxbow::plan`), reading the index
    /// bytes the plan asks for from `file`.
    pub fn plan(&self, file: &File, query: &Query, opts: &PlanOptions) -> Result<Vec<Partition>> {
        // An R-tree is a handful of levels deep; this bound only stops a
        // plan that keeps asking.
        for _ in 0..32 {
            let answer = {
                let source = self.index.lock().unwrap_or_else(|e| e.into_inner());
                oxbow::plan::plan(self.table.as_ref(), query, opts, &source).map_err(fail)?
            };
            let ranges = match answer {
                Plan::Done(parts) => return Ok(parts),
                Plan::Need(r) => coalesce(r, 0),
            };
            let mut fetched = Vec::new();
            for (s, e) in ranges {
                if let Some(bytes) = io::range(file, self.size, s, e)? {
                    fetched.push((s, bytes));
                }
            }
            if fetched.is_empty() {
                return Err(fail("the plan asked for bytes past the end of the file"));
            }
            let mut source = self.index.lock().unwrap_or_else(|e| e.into_inner());
            for (s, bytes) in fetched {
                source.insert(s, bytes);
            }
            source.merge_adjacent();
        }
        Err(fail("the plan did not finish"))
    }
}
