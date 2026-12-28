//! BED, GFF3, GTF and other tab-delimited files of loci as DataFusion
//! tables.

use std::sync::Arc;

use datafusion::common::Result;
use object_store::path::Path;
use object_store::ObjectStore;
use oxbow_io::drive::Companion;
use oxbow::bed::BedOptions;
use oxbow::generic::GenericOptions;
use oxbow::gxf::{Flavor, GxfOptions};
use oxbow::lines::{self, LinesOpened};
use oxbow::open::{Format, Opened, Role};

use crate::fetch::Location;
use crate::provider::{OxbowTable, core_error, open_file};

async fn open(format: &dyn Format, store: Arc<dyn ObjectStore>, path: Path, index: Companion) -> Result<(Arc<dyn Opened>, Location)> {
    let main = Location::new(store, path);
    let opened = open_file(format, &main, |role| if role == Role::Index { index.clone() } else { Companion::Off }).await?;
    Ok((opened, main))
}

fn lines(o: &Arc<dyn Opened>) -> &LinesOpened {
    o.as_any().downcast_ref::<LinesOpened>().expect("a text opening")
}

/// The BED file at `path` as a table. `index` is its tabix or CSI index:
/// named, looked for, or off.
pub async fn bed_table(store: Arc<dyn ObjectStore>, path: Path, index: Companion, options: BedOptions) -> Result<OxbowTable> {
    let (o, main) = open(&lines::BED, store, path, index).await?;
    let table = lines(&o).bed_table(options).map_err(core_error)?;
    Ok(OxbowTable::new(Arc::new(table), main.store, main.path, o.size().unwrap_or_default()))
}

/// The GFF3 or GTF file at `path` as a table, with its index.
pub async fn gxf_table(store: Arc<dyn ObjectStore>, path: Path, index: Companion, flavor: Flavor, options: GxfOptions) -> Result<OxbowTable> {
    let format = if flavor == Flavor::Gtf { &lines::GTF } else { &lines::GFF };
    let (o, main) = open(format, store, path, index).await?;
    let table = lines(&o).gxf_table(options).map_err(core_error)?;
    Ok(OxbowTable::new(Arc::new(table), main.store, main.path, o.size().unwrap_or_default()))
}

/// Any other tab-delimited table of loci at `path`, with its index;
/// `options` names its columns.
pub async fn generic_table(store: Arc<dyn ObjectStore>, path: Path, index: Companion, options: GenericOptions) -> Result<OxbowTable> {
    let (o, main) = open(&lines::TABIX, store, path, index).await?;
    let table = lines(&o).generic_table(options).map_err(core_error)?;
    Ok(OxbowTable::new(Arc::new(table), main.store, main.path, o.size().unwrap_or_default()))
}
