//! BAM files as DataFusion tables.

use datafusion::common::Result;
use object_store::path::Path;
use object_store::ObjectStore;
use oxbow_io::drive::Companion;
use oxbow::bam::{BamOpened, BamOptions};
use oxbow::open::Role;
use std::sync::Arc;

use crate::fetch::Location;
use crate::provider::{OxbowTable, core_error, open_file};

/// The BAM at `path` as a table. `index` is its BAI or CSI index: named,
/// looked for beside the file (`Companion::Candidates`, see
/// [`crate::provider::beside`]), or `Companion::Off`. Without an index the
/// table is scanned whole, in one partition.
pub async fn bam_table(store: Arc<dyn ObjectStore>, path: Path, index: Companion, options: BamOptions) -> Result<OxbowTable> {
    let main = Location::new(store, path);
    let opened = open_file(&oxbow::bam::BamFormat, &main, |role| if role == Role::Index { index.clone() } else { Companion::Off }).await?;
    let o = opened.as_any().downcast_ref::<BamOpened>().expect("a BAM opening");
    let table = o.bam_table(options).map_err(core_error)?;
    Ok(OxbowTable::new(Arc::new(table), main.store, main.path, opened.size().unwrap_or_default()))
}
