//! bigWig and bigBed files as DataFusion tables: the base level, and each
//! zoom level as a table of summaries.
//!
//! Each level has its own R-tree in the file, so a query's split fetches
//! the top levels of that tree the first time it needs them (see
//! [`oxbow::bbi::BbiFile::plan_partitions`]).

use std::sync::Arc;

use datafusion::common::Result;
use object_store::path::Path;
use object_store::ObjectStore;
use oxbow_io::drive::Companion;
use oxbow::bbi::{BbiFile, BbiOpened, BbiOptions};

use crate::fetch::Location;
use crate::provider::{OxbowTable, core_error, open_file};

/// A bbi file whose header structures have been read, from which the base
/// table and the zoom tables are made without reading the header again.
#[derive(Debug, Clone)]
pub struct BbiSource {
    file: Arc<BbiFile>,
    store: Arc<dyn ObjectStore>,
    path: Path,
    size: u64,
}

impl BbiSource {
    /// Open the bigWig or bigBed at `path`: its first 64 bytes, then the
    /// header structures they point to.
    pub async fn open(store: Arc<dyn ObjectStore>, path: Path) -> Result<Self> {
        let main = Location::new(store, path);
        let opened = open_file(&oxbow::bbi::BBI, &main, |_| Companion::Off).await?;
        let file = opened.as_any().downcast_ref::<BbiOpened>().expect("a bbi opening").file().clone();
        Ok(Self { file, store: main.store, path: main.path, size: opened.size().unwrap_or_default() })
    }

    /// The parsed header: the contigs, and the zoom levels with the bases
    /// each summary record covers (`zoom_levels[i].reduction`).
    pub fn file(&self) -> &Arc<BbiFile> {
        &self.file
    }

    /// The base table: the signal runs of a bigWig, the intervals of a
    /// bigBed.
    pub fn base(&self, options: BbiOptions) -> Result<OxbowTable> {
        Ok(OxbowTable::new(Arc::new(self.file.table(options).map_err(core_error)?), self.store.clone(), self.path.clone(), self.size))
    }

    /// The summary table of zoom level `level`, an index into the file's
    /// zoom levels, from the finest (0) to the coarsest.
    pub fn zoom(&self, level: usize) -> Result<OxbowTable> {
        Ok(OxbowTable::new(Arc::new(self.file.zoom(level, None).map_err(core_error)?), self.store.clone(), self.path.clone(), self.size))
    }
}

/// The base table of the bigWig or bigBed at `path`.
pub async fn bbi_table(store: Arc<dyn ObjectStore>, path: Path, options: BbiOptions) -> Result<OxbowTable> {
    BbiSource::open(store, path).await?.base(options)
}

/// The summary table of zoom level `level` of the bigWig or bigBed at
/// `path`. To make several tables of one file, use [`BbiSource`], which
/// reads the header once.
pub async fn bbi_zoom_table(store: Arc<dyn ObjectStore>, path: Path, level: usize) -> Result<OxbowTable> {
    BbiSource::open(store, path).await?.zoom(level)
}
