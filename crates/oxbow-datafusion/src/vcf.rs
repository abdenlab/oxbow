//! VCF and BCF files as DataFusion tables.

use std::sync::Arc;

use datafusion::common::Result;
use object_store::path::Path;
use object_store::ObjectStore;
use oxbow_io::drive::Companion;
use oxbow::bcf::{BcfFormat, BcfOpened};
use oxbow::open::Role;
use oxbow::vcf::{VcfFormat, VcfOpened, VcfOptions};

use crate::fetch::Location;
use crate::provider::{OxbowTable, core_error, open_file};

/// The VCF at `path` (BGZF, or plain without an index) as a table. `index`
/// is its tabix or CSI index: named, looked for, or off.
pub async fn vcf_table(store: Arc<dyn ObjectStore>, path: Path, index: Companion, options: VcfOptions) -> Result<OxbowTable> {
    let main = Location::new(store, path);
    let opened = open_file(&VcfFormat, &main, |role| if role == Role::Index { index.clone() } else { Companion::Off }).await?;
    let table = opened.as_any().downcast_ref::<VcfOpened>().expect("a VCF opening").vcf_table(options).map_err(core_error)?;
    Ok(OxbowTable::new(Arc::new(table), main.store, main.path, opened.size().unwrap_or_default()))
}

/// The BCF at `path` as a table. `index` is its CSI index: named, looked
/// for, or off.
pub async fn bcf_table(store: Arc<dyn ObjectStore>, path: Path, index: Companion, options: VcfOptions) -> Result<OxbowTable> {
    let main = Location::new(store, path);
    let opened = open_file(&BcfFormat, &main, |role| if role == Role::Index { index.clone() } else { Companion::Off }).await?;
    let table = opened.as_any().downcast_ref::<BcfOpened>().expect("a BCF opening").bcf_table(options).map_err(core_error)?;
    Ok(OxbowTable::new(Arc::new(table), main.store, main.path, opened.size().unwrap_or_default()))
}
