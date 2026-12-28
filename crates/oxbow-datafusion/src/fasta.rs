//! FASTA files as DataFusion tables: one row per record.
//!
//! With its `.fai`, a FASTA is split into runs of whole records. A
//! bgzipped FASTA also needs its `.gzi`, which maps the cuts to BGZF
//! blocks; without it, or without a `.fai`, the file is one whole scan,
//! plain or gzipped.

use std::sync::Arc;

use datafusion::common::{DataFusionError, Result};
use object_store::path::Path;
use object_store::ObjectStore;
use oxbow_io::drive::Companion;
use oxbow::fasta::{FastaFormat, FastaOpened, FastaOptions};
use oxbow::open::Role;

use crate::fetch::Location;
use crate::provider::{OxbowTable, core_error, open_file};

/// The records of the FASTA at `path` as a table. `fai` is its `.fai`,
/// which lets a query be split; `gzi` the `.gzi` of a bgzipped FASTA. Each
/// is named, looked for, or off. A `.gzi` is read only with a `.fai`, for
/// a bgzipped file, so a named one that is never read is an error.
pub async fn fasta_table(store: Arc<dyn ObjectStore>, path: Path, fai: Companion, gzi: Companion, options: FastaOptions) -> Result<OxbowTable> {
    let main = Location::new(store, path);
    let gzi_named = matches!(gzi, Companion::Named(_));
    let opened = open_file(&FastaFormat, &main, |role| match role {
        Role::Fai => fai.clone(),
        Role::Gzi => gzi.clone(),
        Role::Index => Companion::Off,
    })
    .await?;
    if gzi_named && opened.info()["companions"]["gzi"].is_null() {
        return Err(DataFusionError::Plan("a .gzi was named, but the FASTA was opened without one: a .gzi is read only for a bgzipped FASTA with its .fai".into()));
    }
    let table = opened.as_any().downcast_ref::<FastaOpened>().expect("a FASTA opening").fasta_table(options).map_err(core_error)?;
    Ok(OxbowTable::new(Arc::new(table), main.store, main.path, opened.size().unwrap_or_default()))
}
