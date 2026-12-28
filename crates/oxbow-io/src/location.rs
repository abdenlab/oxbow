//! A file in a store.

use std::ops::Range;
use std::sync::Arc;

use object_store::path::Path;
use object_store::{GetOptions, ObjectStore, ObjectStoreExt};

use crate::Result;

/// A file in a store. A companion is given as a location of its own, since
/// it may be in another store than its file: two presigned URLs, for
/// example, differ in their query strings, so each is a store of its own.
#[derive(Debug, Clone)]
pub struct Location {
    pub store: Arc<dyn ObjectStore>,
    pub path: Path,
}

impl Location {
    pub fn new(store: Arc<dyn ObjectStore>, path: impl Into<Path>) -> Self {
        Self { store, path: path.into() }
    }

    /// The size of the file, from the `Content-Range` of a `GET` for its
    /// first byte. A presigned URL is signed for `GET` alone and refuses
    /// `HEAD`, so `HEAD` is the fallback, for a server that answers the
    /// range with anything but a 206 and for an empty file. When both
    /// fail, the error is the `GET`'s.
    pub async fn size(&self) -> Result<u64> {
        let probe = GetOptions { range: Some((0..1).into()), ..GetOptions::default() };
        match self.store.get_opts(&self.path, probe).await {
            Ok(r) => Ok(r.meta.size),
            Err(e) => match self.store.head(&self.path).await {
                Ok(meta) => Ok(meta.size),
                Err(_) => Err(e.into()),
            },
        }
    }

    /// Every byte of the file. Meant for small files, such as an index.
    pub async fn whole(&self) -> Result<Vec<u8>> {
        Ok(self.store.get(&self.path).await?.bytes().await?.to_vec())
    }

    /// The bytes of `ranges`, each clipped to `size`; a range wholly past
    /// the end is dropped. Each answer is `(offset, bytes)`.
    pub async fn ranges(&self, ranges: &[(u64, u64)], size: u64) -> Result<Vec<(u64, Vec<u8>)>> {
        let clipped: Vec<Range<u64>> = ranges.iter().map(|&(s, e)| s.min(size)..e.min(size)).filter(|r| r.start < r.end).collect();
        if clipped.is_empty() {
            return Ok(Vec::new());
        }
        let bytes = self.store.get_ranges(&self.path, &clipped).await?;
        Ok(clipped.iter().zip(bytes).map(|(r, b)| (r.start, b.to_vec())).collect())
    }
}
