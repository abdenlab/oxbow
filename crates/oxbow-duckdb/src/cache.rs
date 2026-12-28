//! Opened files, kept between calls of the table functions.
//!
//! DuckDB binds a table function once per query, and a view of one is
//! bound again each time it is queried. Opening a file fetches its header
//! and reads its index whole, so without this cache every query, and every
//! declaration of regions made for a batch, would fetch them again. An
//! entry holds the opened file, from which bind makes a table under any
//! options, and the index bytes that planning has fetched (a bbi file's
//! R-tree).
//!
//! An entry is found by the format, the path, the companions the call
//! names, and the file's size. DuckDB's file system gives no time of last
//! change, so the size is the check that the file is the same one: a file
//! replaced by another of the same size is served from the entry. An
//! index that appears after its file was opened without one is not seen
//! until the entry is evicted.

use std::sync::{Arc, Mutex};

use oxbow::open::Opened;
use oxbow::source::SparseBuffer;

/// The most files kept. The least recently used is evicted first.
const CAPACITY: usize = 16;

/// What identifies an opened file.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Key {
    pub format: &'static str,
    pub path: String,
    /// The `index :=` and `gzi :=` arguments, as given.
    pub index: String,
    pub gzi: String,
    pub size: u64,
}

/// An opened file and the index bytes fetched for it.
#[derive(Clone)]
pub struct Entry {
    pub opened: Arc<dyn Opened>,
    pub index: Arc<Mutex<SparseBuffer>>,
}

/// The entries, least recently used first.
static OPENED: Mutex<Vec<(Key, Entry)>> = Mutex::new(Vec::new());

/// The entry for `key`, marked as the most recently used.
pub fn get(key: &Key) -> Option<Entry> {
    let mut entries = OPENED.lock().unwrap_or_else(|e| e.into_inner());
    let i = entries.iter().position(|(k, _)| k == key)?;
    let found = entries.remove(i);
    let entry = found.1.clone();
    entries.push(found);
    Some(entry)
}

/// Keep `entry` for `key`, evicting the least recently used beyond the
/// capacity.
pub fn put(key: Key, entry: Entry) {
    let mut entries = OPENED.lock().unwrap_or_else(|e| e.into_inner());
    entries.retain(|(k, _)| *k != key);
    entries.push((key, entry));
    if entries.len() > CAPACITY {
        let excess = entries.len() - CAPACITY;
        entries.drain(..excess);
    }
}
