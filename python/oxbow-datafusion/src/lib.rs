//! The extension module `oxbow_datafusion._core`: oxbow tables
//! as DataFusion table providers for datafusion-python.
//!
//! A table crosses to datafusion-python as an `FFI_TableProvider` in a
//! capsule, through the `__datafusion_table_provider__` protocol, so its
//! partitions and filter pushdown run here, in Rust. Bytes are read with
//! `object_store`, from a path or a URL, on a tokio runtime owned by this
//! module: the host's runtime lives in another library and cannot be
//! reached from this one.

mod credential;
mod store;

use std::collections::HashMap;
use std::ptr::NonNull;
use std::sync::{Arc, OnceLock};

use datafusion::catalog::TableProvider;
use datafusion_ffi::proto::logical_extension_codec::FFI_LogicalExtensionCodec;
use datafusion_ffi::table_provider::FFI_TableProvider;
use oxbow::open::Role;
use oxbow::scan::ScanOptions;
use oxbow_datafusion as odf;
use pyo3::exceptions::{PyImportError, PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyCapsule;

fn runtime() -> &'static tokio::runtime::Runtime {
    static RUNTIME: OnceLock<tokio::runtime::Runtime> = OnceLock::new();
    RUNTIME.get_or_init(|| {
        tokio::runtime::Builder::new_multi_thread().thread_name("oxbow-datafusion").enable_all().build().expect("a tokio runtime")
    })
}

/// How a companion is chosen before its locations are resolved.
enum Choice {
    Off,
    Named(url::Url),
    Look(Vec<url::Url>),
}

fn df_err(e: datafusion::error::DataFusionError) -> PyErr {
    PyRuntimeError::new_err(e.to_string())
}

/// An oxbow table as a DataFusion table provider. Register it with
/// `SessionContext.register_table(name, table)`.
#[pyclass(frozen, name = "Table", module = "oxbow_datafusion._core")]
struct Table {
    inner: Arc<odf::OxbowTable>,
    describe: String,
}

/// What a session hands `__datafusion_table_provider__`: an object with a
/// `__datafusion_logical_extension_codec__` getter, or the codec's capsule
/// itself. This follows `ffi_logical_codec_from_pycapsule` in
/// datafusion-python's util crate.
fn logical_codec(session: Bound<'_, PyAny>) -> PyResult<FFI_LogicalExtensionCodec> {
    let obj = if session.hasattr("__datafusion_logical_extension_codec__")? { session.call_method0("__datafusion_logical_extension_codec__")? } else { session };
    let capsule = obj.cast::<PyCapsule>()?;
    let name = c"datafusion_logical_extension_codec";
    let data: NonNull<FFI_LogicalExtensionCodec> = capsule.pointer_checked(Some(name))?.cast();
    // SAFETY: the capsule's name says what it holds, and the session keeps
    // it alive for this call; the codec is cloned out of it.
    let codec = unsafe { data.as_ref() };
    let found = unsafe { (codec.version)() };
    if found != datafusion_ffi::version() {
        return Err(PyImportError::new_err(format!(
            "datafusion-python uses DataFusion {found}, and oxbow-datafusion was built against {}; install matching versions",
            datafusion_ffi::version()
        )));
    }
    Ok(codec.clone())
}

#[pymethods]
impl Table {
    fn __datafusion_table_provider__<'py>(&self, py: Python<'py>, session: Bound<'py, PyAny>) -> PyResult<Bound<'py, PyCapsule>> {
        let codec = logical_codec(session)?;
        let provider: Arc<dyn TableProvider> = self.inner.clone();
        let ffi = FFI_TableProvider::new_with_ffi_codec(provider, true, Some(runtime().handle().clone()), codec);
        PyCapsule::new_with_value(py, ffi, c"datafusion_table_provider")
    }

    /// The column names, in order.
    #[getter]
    fn columns(&self) -> Vec<String> {
        self.inner.schema().fields().iter().map(|f| f.name().clone()).collect()
    }

    fn __repr__(&self) -> String {
        format!("oxbow_datafusion.Table({})", self.describe)
    }
}

/// A table over the file at `url` (a path or a URL: file, http(s), s3, gs,
/// az). `kind` names the format: bam, sam, cram, vcf, bcf, bed, gff3, gtf, tabix,
/// bbi, fasta or fastq. `options` is the JSON of the format's options, as
/// the oxbow file classes build it. `index` is the file's index, and
/// `gzi` a bgzipped FASTA's `.gzi`; `fasta` takes its `.fai` as `index`.
/// `regions` limits the table to the union of declared intervals, as a
/// list of `(chrom, start, end)` tuples. The Python `open_table` makes the
/// list from the forms that `with_regions` takes (UR-O4). Each interval is
/// 0-based and half-open, and an `end` of `None` runs to the end of the
/// contig. Intervals that overlap or repeat are merged, so each record is
/// read once. `partitions` is the most partitions of a query, in place of the
/// session's `target_partitions`.
/// Each is a path or URL, `"none"` for none, or by default looked for
/// beside the file under the names the format derives from its URL
/// (`x.bam.bai`, `x.bam.csi`, `x.bai`, `x.csi` for a BAM). A presigned
/// URL gives no names to derive, so its index must be named. `level`
/// picks a bbi zoom level; `bigwig` and `bigbed` check the file's kind,
/// and `bbi` takes either.
///
/// `storage_options` configure the store, by `object_store`'s names for
/// its settings; an unknown name is an error. Requests to S3, GCS and
/// Azure are unsigned unless credentials are given: as keys in
/// `storage_options`; as `credentials=<function>`, a function in the shape
/// of Polars' `credential_provider` that returns `(dict, expiry)`; or by
/// `credentials="chain"`, which uses the store's standard chain:
/// environment variables, then web identity or container credentials, then
/// instance metadata. An S3 bucket's region is looked up
/// when not given. An `http(s)://` URL is always read with plain range
/// requests, and keeps its query string, so a presigned URL works; its
/// index is then a presigned URL of its own.
#[pyfunction]
#[pyo3(signature = (kind, url, *, index=None, gzi=None, options="{}", level=None, storage_options=None, credentials=None, batch_size=None, min_partition_bytes=None, regions=None, partitions=None))]
#[allow(clippy::too_many_arguments)]
fn open_table(
    py: Python<'_>,
    kind: &str,
    url: &str,
    index: Option<&str>,
    gzi: Option<&str>,
    options: &str,
    level: Option<usize>,
    storage_options: Option<HashMap<String, String>>,
    credentials: Option<Bound<'_, PyAny>>,
    batch_size: Option<usize>,
    min_partition_bytes: Option<u64>,
    regions: Option<Vec<(String, i64, Option<i64>)>>,
    partitions: Option<usize>,
) -> PyResult<Table> {
    let declared = match regions {
        None => None,
        Some(r) => Some(oxbow::restrict::Declared(oxbow::locus::LocusSet::from_open_intervals(r).map_err(|e| PyValueError::new_err(format!("bad regions: {e}")))?)),
    };
    let storage = storage_options.unwrap_or_default();
    let credentials = store::credentials(credentials.as_ref())?;
    let file = store::to_url(url)?;
    let registry = oxbow::registry();
    let format = registry.by_name(&kind.to_ascii_lowercase()).ok_or_else(|| PyValueError::new_err(format!("no DataFusion table for {kind:?} files")))?;
    // The table options: the JSON, with `level` as the bbi option `zoom`.
    let json = match level {
        None => options.to_string(),
        Some(level) => {
            let mut v: serde_json::Value = serde_json::from_str(options).map_err(|e| PyValueError::new_err(format!("bad bbi options: {e}")))?;
            v.as_object_mut().ok_or_else(|| PyValueError::new_err("bad bbi options: not a JSON object"))?.insert("zoom".into(), level.into());
            v.to_string()
        }
    };
    // Each companion: the one named (`index` names a FASTA's .fai), off for
    // "none", or else the names the format derives from the file's URL.
    let named = |role: Role| -> Option<&str> {
        match role {
            Role::Index | Role::Fai => index,
            Role::Gzi => gzi,
        }
    };
    let mut wanted = Vec::new();
    for spec in format.companions() {
        let choice = match named(spec.role) {
            Some("none") => Choice::Off,
            Some(u) => Choice::Named(store::to_url(u)?),
            None => Choice::Look(oxbow::open::candidates(file.as_str(), spec).iter().map(|u| url::Url::parse(u).map_err(|e| PyValueError::new_err(format!("{u}: {e}")))).collect::<PyResult<_>>()?),
        };
        wanted.push((spec.role, choice));
    }
    let gzi_named = matches!(gzi, Some(g) if g != "none");
    let open = async move {
        let (storage, credentials) = (&storage, &credentials);
        let main = store::resolve(&file, storage, credentials).await?;
        let mut found: HashMap<Role, odf::Companion> = HashMap::new();
        for (role, choice) in wanted {
            let c = match choice {
                Choice::Off => odf::Companion::Off,
                Choice::Named(u) => odf::Companion::Named(store::resolve(&u, storage, credentials).await?),
                Choice::Look(urls) => {
                    let mut locations = Vec::new();
                    for u in urls {
                        locations.push(store::resolve(&u, storage, credentials).await?);
                    }
                    odf::Companion::Candidates(locations)
                }
            };
            found.insert(role, c);
        }
        let opened = odf::open_file(format, &main, |role| found.get(&role).cloned().unwrap_or(odf::Companion::Off)).await.map_err(df_err)?;
        if gzi_named && opened.info()["companions"]["gzi"].is_null() {
            return Err(PyValueError::new_err("gzi names a .gzi, but the FASTA was opened without one: a .gzi is read only for a bgzipped FASTA with its .fai"));
        }
        Ok::<_, PyErr>(odf::OxbowTable::from_opened(opened.as_ref(), main, &json))
    };
    let table = py.detach(|| runtime().block_on(open))?.map_err(df_err)?;
    let mut table = table;
    if let Some(batch_size) = batch_size {
        table = table.with_scan_options(ScanOptions { batch_size, ..ScanOptions::default() });
    }
    if let Some(bytes) = min_partition_bytes {
        table = table.with_min_partition_bytes(bytes);
    }
    if let Some(n) = partitions {
        table = table.with_partitions(n);
    }
    if let Some(declared) = declared {
        table = table.restricted(declared);
    }
    Ok(Table { inner: Arc::new(table), describe: url.to_string() })
}

#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<Table>()?;
    m.add_function(wrap_pyfunction!(open_table, m)?)?;
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    m.add("DATAFUSION_MAJOR", datafusion_ffi::version())?;
    Ok(())
}
