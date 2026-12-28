//! FASTQ files as DataFusion tables, plain or gzipped, read whole.

use std::sync::Arc;

use datafusion::common::Result;
use object_store::path::Path;
use object_store::ObjectStore;
use oxbow_io::drive::Companion;
use oxbow::fastq::{FastqFormat, FastqOptions, FastqTable};

use crate::fetch::Location;
use crate::provider::{OxbowTable, core_error, open_file};

/// The FASTQ at `path`, plain or gzipped, as a table.
pub async fn fastq_table(store: Arc<dyn ObjectStore>, path: Path, options: FastqOptions) -> Result<OxbowTable> {
    let main = Location::new(store, path);
    let opened = open_file(&FastqFormat, &main, |_| Companion::Off).await?;
    let table = FastqTable::open(options).map_err(core_error)?;
    Ok(OxbowTable::new(Arc::new(table), main.store, main.path, opened.size().unwrap_or_default()))
}
