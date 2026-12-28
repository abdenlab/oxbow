//! Python bindings over the oxbow core: one `Opening` that opens any
//! format through the open protocol, one `Opened` that makes its tables,
//! one class per table, and a scan as a Python iterator of Arrow batches
//! that drives the plan-and-step protocol through a Python `read_ranges`
//! callable, with the GIL released while the core decodes.
//!
//! Options cross the boundary as JSON text in the core's vocabulary
//! (`options.rs`): the Python package builds the object, this crate
//! deserializes it. The Arrow objects cross through `pyo3-arrow`, which
//! implements the PyCapsule protocol, so no Arrow Python library is
//! required here.

use std::collections::VecDeque;
use std::sync::{Arc, Mutex, TryLockError};

use arrow_array::RecordBatch;
use arrow_schema::SchemaRef;
use pyo3::buffer::PyBuffer;
use pyo3::exceptions::{PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use pyo3_arrow::{PyRecordBatch, PySchema, PyTable};

use oxbow::locus::LocusSet;
use oxbow::options::{Region, Table};
use oxbow::partition::Partition;
use oxbow::plan::{Plan, PlanOptions, Query};
use oxbow::restrict::Declared;
use oxbow::scan::{Scan, ScanOptions, Step};
use oxbow::source::SparseBuffer;
use oxbow::events as evt;
use oxbow::{bam, bbi, bcf, bed, cram, expr, fasta, generic, gxf, raster, sam, tabix, vcf};

/// A core error as a Python exception. The core reads only the bytes
/// that Python gave it, so its errors, `Io` included, are bad data or bad
/// input: ValueError. An I/O failure of the byte source reaches Python as
/// the source's own exception, not through here.
/// The message leaves out the kind that the core's `Display` puts first
/// ("invalid input: "), which the exception's type already says.
fn to_py(e: oxbow::Error) -> PyErr {
    PyValueError::new_err(e.message())
}

/// `json` as a `T`. An error names where in the options it is, as the
/// Python argument (`tags[0]: ...`), and has no JSON position.
fn from_json<T: serde::de::DeserializeOwned>(json: &str) -> PyResult<T> {
    let mut d = serde_json::Deserializer::from_str(json);
    serde_path_to_error::deserialize(&mut d).map_err(json_error)
}

/// A serde error as `path: message`, where the path's first key is the
/// Python argument that it comes from, without the ` at line L column C`
/// that serde_json adds and without a core error's kind.
fn json_error(e: serde_path_to_error::Error<serde_json::Error>) -> PyErr {
    use serde_path_to_error::Segment;
    let inner = e.inner();
    let mut message = inner.to_string();
    if inner.line() > 0 {
        let at = format!(" at line {} column {}", inner.line(), inner.column());
        if let Some(m) = message.strip_suffix(&at) {
            message = m.to_string();
        }
    }
    // A core error inside a serde message keeps the kind that its
    // `Display` puts first; the exception's type already says it.
    for kind in ["invalid input: ", "invalid data: "] {
        if let Some(m) = message.strip_prefix(kind) {
            message = m.to_string();
        }
    }
    let mut path = String::new();
    for segment in e.path().iter() {
        match segment {
            Segment::Seq { index } => path.push_str(&format!("[{index}]")),
            Segment::Map { key } if path.is_empty() => path.push_str(python_name(key)),
            Segment::Map { key } | Segment::Enum { variant: key } => {
                if !path.is_empty() {
                    path.push('.');
                }
                path.push_str(key);
            }
            Segment::Unknown => break,
        }
    }
    PyValueError::new_err(if path.is_empty() { message } else { format!("{path}: {message}") })
}

/// The Python argument for a top-level key of the core's options, where
/// the two names differ.
fn python_name(key: &str) -> &str {
    match key {
        "schema" => "bed_schema",
        "tags_other" | "attributes_other" | "info_other" | "format_other" => "undeclared",
        other => other,
    }
}

/// One scan in progress, as a Python iterator of Arrow batches. Each
/// `__next__` steps the protocol: the core names the byte ranges it needs,
/// Python's `read_ranges(ranges) -> list[bytes]` supplies them, the core
/// decodes with the GIL released, and the batches produced so far are
/// handed out one at a time. An exception from `read_ranges` goes back to
/// Python as it was raised.
#[pyclass(name = "Scan", frozen, module = "oxbow._core")]
struct PyScan {
    schema: SchemaRef,
    state: Mutex<ScanState>,
}

struct ScanState {
    scan: Box<dyn Scan>,
    read_ranges: Py<PyAny>,
    /// The file's size from the scan's options, for `fetch`'s check.
    size: Option<u64>,
    pending: VecDeque<RecordBatch>,
    done: bool,
}

impl PyScan {
    fn new(scan: Box<dyn Scan>, read_ranges: Py<PyAny>, opts: &ScanOptions) -> Self {
        let schema = scan.schema().clone();
        let size = opts.file_size;
        Self { schema, state: Mutex::new(ScanState { scan, read_ranges, size, pending: VecDeque::new(), done: false }) }
    }
}

/// The bytes of `ranges`, from Python's `read_ranges`, one block per
/// range. Each block must hold the bytes of its range up to the end of
/// the file: with the file's `size` known, exactly those bytes; without
/// it, at most the range's length, a shorter block marking the end of the
/// file. A wrong number of blocks, or a block of another length, raises
/// ValueError, since the bytes would be added at the wrong place.
fn fetch(py: Python<'_>, read_ranges: &Py<PyAny>, ranges: &[(u64, u64)], size: Option<u64>) -> PyResult<Vec<Vec<u8>>> {
    let got = read_ranges.bind(py).call1((ranges.to_vec(),))?;
    let blocks: Vec<Bound<'_, PyAny>> = got.try_iter()?.collect::<PyResult<_>>()?;
    if blocks.len() != ranges.len() {
        return Err(PyValueError::new_err(format!(
            "read_ranges returned {} blocks for {} ranges",
            blocks.len(),
            ranges.len()
        )));
    }
    let mut out = Vec::with_capacity(blocks.len());
    for (&(start, end), block) in ranges.iter().zip(&blocks) {
        let bytes = block_bytes(py, block, start, end)?;
        check_length(start, end, bytes.len() as u64, size)?;
        out.push(bytes);
    }
    Ok(out)
}

/// The bytes of `block`, the answer for the range `[start, end)`. A block
/// that is not a buffer of single bytes raises ValueError, with the message
/// that `io._byte_count` gives on the opening path.
fn block_bytes(py: Python<'_>, block: &Bound<'_, PyAny>, start: u64, end: u64) -> PyResult<Vec<u8>> {
    let not_bytes = || {
        let ty = block.get_type().name().map(|n| n.to_string()).unwrap_or_else(|_| "object".into());
        PyValueError::new_err(format!("read_ranges returned a {ty} for the range [{start}, {end}), not a buffer of bytes"))
    };
    let buffer = PyBuffer::<u8>::get(block).map_err(|_| not_bytes())?;
    buffer.to_vec(py)
}

/// Check that `got` bytes answer the range `[start, end)` of a file of
/// `size` bytes, or of unknown size (see `fetch`). `io._read_checked`
/// applies the same rule, with the same message, on the opening path.
fn check_length(start: u64, end: u64, got: u64, size: Option<u64>) -> PyResult<()> {
    let ok = match size {
        Some(size) => got == end.min(size).saturating_sub(start),
        None => got <= end.saturating_sub(start),
    };
    if ok {
        Ok(())
    } else {
        // Past the end of the file the right length is less than the
        // range's, so the message names the file's size.
        let of_size = match size {
            Some(size) if end > size => format!(" of a file of {size} bytes"),
            _ => String::new(),
        };
        Err(PyValueError::new_err(format!("read_ranges returned {got} bytes for the range [{start}, {end}){of_size}")))
    }
}

impl ScanState {
    fn advance(&mut self, py: Python<'_>) -> PyResult<()> {
        let scan = &mut self.scan;
        let step = py.detach(|| scan.step()).map_err(to_py)?;
        match step {
            Step::Need(ranges) => {
                for ((start, _), bytes) in ranges.iter().zip(fetch(py, &self.read_ranges, &ranges, self.size)?) {
                    self.scan.add(*start, bytes);
                }
            }
            Step::Done => self.done = true,
        }
        self.pending.extend(self.scan.take());
        // A Ctrl-C during a long scan that yields no batches.
        py.check_signals()
    }
}

#[pymethods]
impl PyScan {
    #[getter]
    fn schema(&self) -> PySchema {
        PySchema::new(self.schema.clone())
    }

    fn __iter__(slf: Py<Self>) -> Py<Self> {
        slf
    }

    fn __next__(&self, py: Python<'_>) -> PyResult<Option<PyRecordBatch>> {
        // A blocking lock could deadlock: this thread would wait with the
        // GIL held for one that holds the lock and waits for the GIL.
        let mut state = match self.state.try_lock() {
            Ok(state) => state,
            Err(TryLockError::WouldBlock) => {
                return Err(PyRuntimeError::new_err("the scan is being read on another thread"));
            }
            // A panic in the core poisoned the lock: the scan is over.
            Err(TryLockError::Poisoned(_)) => return Ok(None),
        };
        loop {
            if let Some(batch) = state.pending.pop_front() {
                return Ok(Some(PyRecordBatch::new(batch)));
            }
            if state.done {
                return Ok(None);
            }
            if let Err(e) = state.advance(py) {
                state.done = true;
                state.pending.clear();
                return Err(e);
            }
        }
    }
}

/// A scan on any table, as an iterator of batches that Python wraps in
/// a pyarrow reader. The query is the core's JSON query
/// (`oxbow::plan::Query`), read by `oxbow::plan::scan_query`.
fn scan_reader(table: &(dyn Table + 'static), query: &str, read_ranges: Py<PyAny>, options: &str) -> PyResult<PyScan> {
    let opts: ScanOptions = from_json(options)?;
    let query: Query = from_json(query)?;
    Ok(PyScan::new(oxbow::plan::scan_query(table, &query, &opts).map_err(to_py)?, read_ranges, &opts))
}

/// One region, as `(chrom, start, end)`, 0-based and half-open, with `end`
/// None for the end of the contig. `item` is a region string, read by the
/// core's `Region::parse`, or a `(chrom, start, end)` tuple, checked by
/// `Region::interval`. A coordinate must be an integer (NumPy's included)
/// and not a bool; one that is not raises TypeError, and a bad value or one
/// that does not fit in 64 bits raises ValueError.
#[pyfunction]
fn region(item: &Bound<'_, PyAny>) -> PyResult<(String, i64, Option<i64>)> {
    use pyo3::exceptions::PyTypeError;
    use pyo3::types::{PyBool, PyString, PyTuple};
    let parsed = if let Ok(text) = item.cast::<PyString>() {
        Region::parse(text.to_str()?).map_err(to_py)?
    } else if let Ok(t) = item.cast::<PyTuple>() {
        let shown = item.repr()?;
        if t.len() != 3 {
            return Err(PyTypeError::new_err(format!(
                "bad region {shown}: a region tuple is (chrom, start, end), with 3 items, not {}",
                t.len()
            )));
        }
        let chrom = t.get_item(0)?;
        let Ok(chrom) = chrom.cast::<PyString>() else {
            return Err(PyTypeError::new_err(format!("bad region {shown}: the chrom must be a str, not {}", chrom.get_type().name()?)));
        };
        let coordinate = |i: usize, name: &str| -> PyResult<Option<i64>> {
            let v = t.get_item(i)?;
            if name == "end" && v.is_none() {
                return Ok(None);
            }
            // NumPy's bool is named "bool" (or "bool_" before NumPy 2).
            let kind = v.get_type().name()?;
            let is_bool = v.is_instance_of::<PyBool>() || matches!(kind.to_str()?, "bool" | "bool_");
            if is_bool || !v.hasattr("__index__")? {
                let or_none = if name == "end" { " or None" } else { "" };
                return Err(PyTypeError::new_err(format!("bad region {shown}: the {name} must be an int{or_none}, not {kind}")));
            }
            let n: i128 = v.call_method0("__index__")?.extract()?;
            i64::try_from(n).map(Some).map_err(|_| PyValueError::new_err(format!("bad region {shown}: the {name} does not fit in a 64-bit integer")))
        };
        let start = coordinate(1, "start")?.expect("a start is never None here");
        Region::interval(chrom.to_str()?, start, coordinate(2, "end")?).map_err(to_py)?
    } else {
        return Err(pyo3::exceptions::PyTypeError::new_err(format!(
            "not a region: {}; expected a region string or a (chrom, start, end) tuple",
            item.get_type().name()?
        )));
    };
    Ok(as_interval(parsed))
}

/// A locus as `(chrom, start, end)`, with `end` None for an open end.
fn as_interval(region: Region) -> (String, i64, Option<i64>) {
    match region {
        Region::Locus { chrom, start, end } => (chrom, start, (end != oxbow::options::OPEN_END).then_some(end)),
        _ => unreachable!("parse and interval give a locus"),
    }
}

/// The rows of a table of intervals, each as `(chrom, start, end)` as
/// `region` gives it. The core checks each row (`oxbow::table_intervals`):
/// a missing column, a `start` labeled 1-based, a null `chrom` or `start`,
/// and a bad interval raise ValueError. A null `end` is an open end.
#[pyfunction]
fn table_intervals(table: PyTable) -> PyResult<Vec<(String, i64, Option<i64>)>> {
    let (batches, schema) = table.into_inner();
    let batch = concat(&schema, &batches).map_err(to_py)?;
    Ok(oxbow::table_intervals(&batch).map_err(to_py)?.into_iter().map(as_interval).collect())
}

/// The rows of a table that overlap the intervals, each `(chrom, start,
/// end)`, 0-based, with a null `end` for an open one.
#[pyfunction]
fn overlapping(py: Python<'_>, data: PyTable, intervals: Vec<(String, i64, Option<i64>)>) -> PyResult<PyTable> {
    let (batches, schema) = data.into_inner();
    let out = py
        .detach(move || {
            let set = LocusSet::from_open_intervals(intervals)?;
            concat(&schema, &batches).and_then(|input| oxbow::restrict::overlapping(&input, &set))
        })
        .map_err(to_py)?;
    one_batch_table(out)
}

/// Check a projection against a schema as a read checks it: an unknown or
/// repeated column raises ValueError.
#[pyfunction]
fn check_projection(schema: PySchema, columns: Vec<String>) -> PyResult<()> {
    oxbow::adapt::project_schema(schema.as_ref(), &columns).map(|_| ()).map_err(to_py)
}

/// The partitions of `query`, fetching the bytes the plan asks for
/// through Python's `read_ranges`.
fn drive_plan(table: &dyn Table, query: &Query, opts: &PlanOptions, read_ranges: &Py<PyAny>, size: Option<u64>) -> PyResult<Vec<Partition>> {
    let mut source = SparseBuffer::new();
    // An R-tree is a handful of levels deep; this bound only stops a plan
    // that keeps asking.
    for _ in 0..32 {
        let ranges = match oxbow::plan::plan(table, query, opts, &source).map_err(to_py)? {
            Plan::Done(parts) => return Ok(parts),
            Plan::Need(r) => oxbow::source::coalesce(r, 0),
        };
        let blocks = Python::attach(|py| fetch(py, read_ranges, &ranges, size))?;
        for ((start, _), bytes) in ranges.iter().zip(blocks) {
            source.insert(*start, bytes);
        }
        source.merge_adjacent();
    }
    Err(PyValueError::new_err("the plan did not finish"))
}

/// The partitions of a query on any table, as a list of dicts. The query
/// is the core's JSON query (`oxbow::plan::Query`); `{"declared": ...}`
/// plans a declaration, and a table without an index gives one partition
/// whose only part is `"all"`, the whole declaration read with a row
/// check. The options are `{"n", "min_partition_bytes", "exact",
/// "file_size"}`.
fn plan_parts<'py>(py: Python<'py>, table: &dyn Table, query: &str, options: &str, read_ranges: Py<PyAny>) -> PyResult<Bound<'py, PyAny>> {
    #[derive(serde::Deserialize)]
    struct Options {
        n: usize,
        #[serde(default)]
        min_partition_bytes: u64,
        /// False to read a region whole when the table cannot read it by
        /// locus, for a caller that filters afterward.
        #[serde(default = "yes")]
        exact: bool,
        /// The file's size, when the source knows it, for `fetch`'s check.
        #[serde(default)]
        file_size: Option<u64>,
    }
    fn yes() -> bool {
        true
    }
    let o: Options = from_json(options)?;
    let query: Query = from_json(query)?;
    let opts = PlanOptions { n: o.n, min_partition_bytes: o.min_partition_bytes, exact: o.exact };
    to_object(py, &drive_plan(table, &query, &opts, &read_ranges, o.file_size)?)
}

fn one_batch_table(out: RecordBatch) -> PyResult<PyTable> {
    let schema = out.schema();
    PyTable::try_new(vec![out], schema).map_err(|e| PyValueError::new_err(e.to_string()))
}

/// A structured result as Python objects, the one way this crate returns
/// one: a struct or map becomes a dict (a struct's fields in their
/// declared order), a sequence a list, a tuple a tuple, and None stays
/// None. Floats and integers keep their values.
fn to_object<'py, T: serde::Serialize + ?Sized>(py: Python<'py>, value: &T) -> PyResult<Bound<'py, PyAny>> {
    Ok(pythonize::pythonize(py, value)?)
}

/// What an index records, for `metadata()["index"]`: the tabix header's
/// fields where the index has one, and `unplaced` where the index counts
/// unplaced records and the reader has no `unplaced` property of its own.
/// None when the index records neither.
fn index_dict<'py>(py: Python<'py>, tabix: Option<&tabix::TabixTable>, unplaced: Option<u64>) -> PyResult<Option<Bound<'py, PyAny>>> {
    #[derive(serde::Serialize)]
    struct Facts {
        #[serde(flatten)]
        header: Option<tabix::TabixHeader>,
        #[serde(skip_serializing_if = "Option::is_none")]
        unplaced: Option<u64>,
    }
    if tabix.is_none() && unplaced.is_none() {
        return Ok(None);
    }
    to_object(py, &Facts { header: tabix.map(|t| t.tabix_header()), unplaced }).map(Some)
}

/// Keys as a list of declarations in the common form.
fn common<'py>(py: Python<'py>, keys: &[oxbow::declare::KeyDef]) -> PyResult<Bound<'py, PyAny>> {
    to_object(py, &keys.iter().map(|d| d.to_common()).collect::<Vec<_>>())
}

// ---------------------------------------------------------------- opening

use oxbow::lines::LinesOpened;
use oxbow::open::{Absence, Object, Opened, Opening, Outcome, Range, Receive, Step as OpenStep};

/// An object by the name Python gives it: `"main"`, `"index"`, `"fai"`,
/// `"gzi"`.
fn object(name: &str) -> PyResult<Object> {
    name.parse().map_err(to_py)
}

/// A file being opened, or a follow-up opening, through the open protocol
/// (see `oxbow::open`): `step()` gives the requests to cover, as
/// `[(object, (start, end) or None for the whole object)]`, or None when
/// it is done; the host reports with `add`, `size`, `eof` and `absent`,
/// and steps again. `opened()` is a file's result, `result()` a
/// follow-up's.
#[pyclass(name = "Opening", module = "oxbow._core")]
struct PyOpening {
    run: Mutex<Option<Opening<Outcome>>>,
    done: Mutex<Option<Outcome>>,
    /// The format's name, for a file's opening, which takes a snapshot.
    format: Option<&'static str>,
    /// The encoded snapshot of a file's finished opening.
    snapshot: Mutex<Option<Vec<u8>>>,
}

impl PyOpening {
    fn of(run: Opening<Outcome>) -> Self {
        Self { run: Mutex::new(Some(run)), done: Mutex::new(None), format: None, snapshot: Mutex::new(None) }
    }

    fn with<T>(&self, f: impl FnOnce(&mut dyn Receive) -> T) -> PyResult<T> {
        let mut run = self.run.lock().unwrap_or_else(|e| e.into_inner());
        Ok(f(run.as_mut().ok_or_else(|| PyValueError::new_err("the opening has finished"))?))
    }
}

fn requests(r: Vec<oxbow::open::Request>) -> Vec<(&'static str, Option<(u64, u64)>)> {
    r.iter()
        .map(|r| {
            let range = match r.range {
                Range::Whole => None,
                Range::Span(s, e) => Some((s, e)),
            };
            (r.object.as_str(), range)
        })
        .collect()
}

#[pymethods]
impl PyOpening {
    fn step(&self, py: Python<'_>) -> PyResult<Option<Vec<(&'static str, Option<(u64, u64)>)>>> {
        let mut guard = self.run.lock().unwrap_or_else(|e| e.into_inner());
        let Some(run) = guard.as_mut() else { return Ok(None) };
        let need = py.detach(|| -> oxbow::Result<Option<Vec<oxbow::open::Request>>> {
            let done = match run.step()? {
                OpenStep::Need(r) => return Ok(Some(r)),
                OpenStep::Done(t) => t,
            };
            if let (Outcome::File(_), Some(format)) = (&done, self.format) {
                *self.snapshot.lock().unwrap_or_else(|e| e.into_inner()) = Some(run.snapshot(format)?.to_bytes());
            }
            *self.done.lock().unwrap_or_else(|e| e.into_inner()) = Some(done);
            Ok(None)
        })
        .map_err(to_py)?;
        if need.is_none() {
            *guard = None;
        }
        Ok(need.map(requests))
    }

    /// `bytes` is any buffer of single bytes. It is copied once, since the
    /// core keeps its own bytes.
    fn add(&self, py: Python<'_>, object: &str, offset: u64, bytes: PyBuffer<u8>) -> PyResult<()> {
        let o = self::object(object)?;
        let bytes = bytes.to_vec(py)?;
        self.with(|rx| rx.add(&o, offset, bytes))
    }

    fn size(&self, object: &str, size: u64) -> PyResult<()> {
        let o = self::object(object)?;
        self.with(|rx| rx.size(&o, size))
    }

    fn eof(&self, object: &str, at: u64) -> PyResult<()> {
        let o = self::object(object)?;
        self.with(|rx| rx.eof(&o, at))
    }

    /// `why` is `"not found"`, `"denied"` or `"not looked"`.
    fn absent(&self, object: &str, why: &str) -> PyResult<()> {
        let o = self::object(object)?;
        let why: Absence = why.parse().map_err(to_py)?;
        self.with(|rx| rx.absent(&o, why))
    }

    /// The opened file, once `step()` has returned None.
    fn opened(&self) -> PyResult<PyOpened> {
        match self.done.lock().unwrap_or_else(|e| e.into_inner()).as_ref() {
            Some(Outcome::File(f)) => Ok(PyOpened { opened: f.clone() }),
            _ => Err(PyValueError::new_err("the file is not opened yet")),
        }
    }

    /// What the file's opening fetched, as bytes, once `step()` has
    /// returned None. `reopen` opens the file again from it, without I/O.
    fn snapshot<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, pyo3::types::PyBytes>> {
        match self.snapshot.lock().unwrap_or_else(|e| e.into_inner()).as_ref() {
            Some(b) => Ok(pyo3::types::PyBytes::new(py, b)),
            None => Err(PyValueError::new_err("the file is not opened yet")),
        }
    }

    /// A follow-up's result, once `step()` has returned None: GFF
    /// directives as a list of strings, zoom counts as a list of ints.
    fn result<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        match self.done.lock().unwrap_or_else(|e| e.into_inner()).as_ref() {
            Some(Outcome::Directives(d)) => Ok(d.clone().into_pyobject(py)?.into_any()),
            Some(Outcome::ZoomCounts(c)) => Ok(c.clone().into_pyobject(py)?.into_any()),
            _ => Err(PyValueError::new_err("the follow-up has no result yet")),
        }
    }
}

/// Start opening a file as the format named `format` (`"bam"`, `"gff3"`,
/// ...). `size` is the file's size, when the host knows it.
#[pyfunction]
#[pyo3(signature = (format, size=None))]
fn open_format(format: &str, size: Option<u64>) -> PyResult<PyOpening> {
    let registry = oxbow::registry();
    let f = registry.by_name(format).ok_or_else(|| PyValueError::new_err(format!("no format {format:?}")))?;
    let mut opening = PyOpening::of(f.open(size).map_err(to_py)?.map(Outcome::File));
    opening.format = Some(f.name());
    Ok(opening)
}

/// The file opened again, as the format named `format`, from the snapshot
/// of an earlier opening (`Opening.snapshot()`), without I/O.
#[pyfunction]
fn reopen(py: Python<'_>, format: &str, snapshot: &[u8]) -> PyResult<PyOpened> {
    let registry = oxbow::registry();
    let f = registry.by_name(format).ok_or_else(|| PyValueError::new_err(format!("no format {format:?}")))?;
    let snapshot = oxbow::snapshot::Snapshot::from_bytes(snapshot).map_err(to_py)?;
    let opened = py.detach(|| oxbow::snapshot::reopen(f, &snapshot)).map_err(to_py)?;
    Ok(PyOpened { opened })
}

/// What the records of `format` allow, as `{"regions": bool, "unplaced":
/// bool}`: whether they have a locus, so that regions can be read, and
/// whether some have no position, as an alignment file's unplaced reads.
#[pyfunction]
fn capabilities<'py>(py: Python<'py>, format: &str) -> PyResult<Bound<'py, PyAny>> {
    let registry = oxbow::registry();
    let f = registry.by_name(format).ok_or_else(|| PyValueError::new_err(format!("no format {format:?}")))?;
    to_object(py, &f.capabilities())
}

/// The candidate names of `format`'s companion `role` beside `main`. With
/// `path`, `main` is a local path rather than a URL, so a `?` or `#` in it
/// is part of the name.
#[pyfunction]
#[pyo3(signature = (format, role, main, *, path = false))]
fn candidates(format: &str, role: &str, main: &str, path: bool) -> PyResult<Vec<String>> {
    let registry = oxbow::registry();
    let f = registry.by_name(format).ok_or_else(|| PyValueError::new_err(format!("no format {format:?}")))?;
    let role = match object(role)? {
        Object::Companion(r) => r,
        _ => return Err(PyValueError::new_err("the main file is no companion")),
    };
    Ok(f.companions().iter().find(|c| c.role == role).map(|spec| if path { oxbow::open::path_candidates(main, spec) } else { oxbow::open::candidates(main, spec) }).unwrap_or_default())
}

/// A file opened through the open protocol: its parsed header and index,
/// shared by every table made from it.
#[pyclass(name = "Opened", frozen, module = "oxbow._core")]
struct PyOpened {
    opened: Arc<dyn Opened>,
}

/// A table class, made from a core table or its error.
fn class<C, T>(py: Python<'_>, made: oxbow::Result<T>) -> PyResult<Py<PyAny>>
where
    C: pyo3::PyClass + From<T> + Into<pyo3::PyClassInitializer<C>>,
{
    Ok(Py::new(py, C::from(made.map_err(to_py)?))?.into_any())
}

impl PyOpened {
    fn get<T: 'static>(&self, what: &str) -> PyResult<&T> {
        self.opened.as_any().downcast_ref::<T>().ok_or_else(|| PyValueError::new_err(format!("a {} file has no {what} table", self.opened.format())))
    }
}

#[pymethods]
impl PyOpened {
    fn size(&self) -> Option<u64> {
        self.opened.size()
    }

    /// Small facts known at open, as a dict.
    fn info<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        to_object(py, self.opened.info())
    }

    /// The table of this file as `options` (the format's options as JSON)
    /// declare it, as the format's table class. A bbi file gives its base
    /// table, or a zoom level's with `zoom` in the options.
    fn table(&self, py: Python<'_>, options: &str) -> PyResult<Py<PyAny>> {
        Ok(match self.opened.format() {
            "bam" => class::<PyBamTable, _>(py, self.get::<bam::BamOpened>("BAM")?.bam_table(from_json(options)?))?,
            "sam" => class::<PySamTable, _>(py, self.get::<sam::SamOpened>("SAM")?.sam_table(from_json(options)?))?,
            "cram" => class::<PyCramTable, _>(py, self.get::<cram::CramOpened>("CRAM")?.cram_table(from_json(options)?))?,
            "vcf" => class::<PyVcfTable, _>(py, self.get::<vcf::VcfOpened>("VCF")?.vcf_table(from_json(options)?))?,
            "bcf" => class::<PyBcfTable, _>(py, self.get::<bcf::BcfOpened>("BCF")?.bcf_table(from_json(options)?))?,
            "bed" => class::<PyBedTable, _>(py, self.get::<LinesOpened>("BED")?.bed_table(from_json(options)?))?,
            "gff" | "gtf" => class::<PyGxfTable, _>(py, self.get::<LinesOpened>("GFF/GTF")?.gxf_table(from_json(options)?))?,
            "tabix" => class::<PyGenericTable, _>(py, self.get::<LinesOpened>("tabix")?.generic_table(from_json(options)?))?,
            "bbi" => class::<PyBbiTable, _>(py, self.get::<bbi::BbiOpened>("bbi")?.file().table(from_json(options)?))?,
            "fasta" => class::<PyFastaTable, _>(py, self.get::<fasta::FastaOpened>("FASTA")?.fasta_table(from_json(options)?))?,
            "fastq" => class::<PyFastqTable, _>(py, oxbow::fastq::FastqTable::open(from_json(options)?))?,
            other => return Err(PyValueError::new_err(format!("no table for a {other} file"))),
        })
    }

    fn bbi_file(&self) -> PyResult<PyBbiFile> {
        let o: &bbi::BbiOpened = self.get("bbi")?;
        Ok(PyBbiFile { file: o.file().clone() })
    }

    /// The GFF3 directives before the first feature, as a follow-up
    /// opening whose result is a list of strings.
    fn directives(&self) -> PyResult<PyOpening> {
        let o: &LinesOpened = self.get("GFF")?;
        Ok(PyOpening::of(o.directives().map_err(to_py)?.map(Outcome::Directives)))
    }

    /// The record count of each zoom level, as a follow-up opening whose
    /// result is a list of ints.
    fn zoom_counts(&self) -> PyResult<PyOpening> {
        let o: &bbi::BbiOpened = self.get("bbi")?;
        Ok(PyOpening::of(o.zoom_counts().map(Outcome::ZoomCounts)))
    }
}

/// A table class: the pyclass `$class` over the core table `$inner`, named
/// `$name` in Python, with the methods every table has (`contigs`,
/// `contigs_complete`, `schema`, `check_declared`, `loci`) and the
/// format's own, given in the braces. With `scan`, it also has the
/// generic `scan` and `plan`; CRAM has its own `scan`, and no plan yet.
macro_rules! table_class {
    ($(#[$doc:meta])* $class:ident($inner:ty) as $name:tt, scan { $($methods:tt)* }) => {
        table_class!($(#[$doc])* $class($inner) as $name {
            /// The records of `query`, the core's JSON query (see
            /// `scan_reader`). `read_ranges` supplies the file's bytes;
            /// `options` is `ScanOptions` as JSON.
            fn scan(&self, query: &str, read_ranges: Py<PyAny>, options: &str) -> PyResult<PyScan> {
                scan_reader(&self.table, query, read_ranges, options)
            }

            /// The partitions of a query (see `plan_parts`).
            fn plan<'py>(&self, py: Python<'py>, query: &str, options: &str, read_ranges: Py<PyAny>) -> PyResult<Bound<'py, PyAny>> {
                plan_parts(py, &self.table, query, options, read_ranges)
            }

            $($methods)*
        });
    };
    ($(#[$doc:meta])* $class:ident($inner:ty) as $name:tt { $($methods:tt)* }) => {
        $(#[$doc])*
        #[pyclass(name = $name, frozen, module = "oxbow._core")]
        struct $class {
            table: $inner,
        }

        impl From<$inner> for $class {
            fn from(table: $inner) -> Self {
                Self { table }
            }
        }

        #[pymethods]
        impl $class {
            /// `[(name, length), ...]`, with the length None when the file
            /// does not state it.
            fn contigs(&self) -> Vec<(String, Option<u64>)> {
                self.table.contigs()
            }

            /// Whether every record lies on a contig that `contigs` names.
            fn contigs_complete(&self) -> bool {
                self.table.contigs_complete()
            }

            fn schema(&self) -> PySchema {
                PySchema::new(self.table.schema().clone())
            }

            /// Check a declaration (`{"union": ...}`) against the contigs
            /// when it is made. A contig that `contigs`
            /// does not list raises ValueError ("unknown contig") when the
            /// list is complete, and is accepted otherwise.
            fn check_declared(&self, declared: &str) -> PyResult<()> {
                let declared: Declared = from_json(declared)?;
                declared.check_contigs(&self.table.contigs(), self.table.contigs_complete()).map_err(to_py)
            }

            /// The intervals whose overlapping records include every row a
            /// predicate on `chrom`, `start` and `end` can keep
            /// (`LocusPredicate::loci_in`), as `[(chrom, start, end), ...]`,
            /// 0-based; None when the predicate does not narrow the scan.
            fn loci(&self, predicate: &str) -> PyResult<Option<Vec<(String, i64, i64)>>> {
                let p: oxbow::locus::LocusPredicate = from_json(predicate)?;
                Ok(p.loci_in(&self.table).map(|set| {
                    set.regions()
                        .into_iter()
                        .filter_map(|r| match r {
                            Region::Locus { chrom, start, end } => Some((chrom, start, end)),
                            _ => None,
                        })
                        .collect()
                }))
            }

            $($methods)*
        }
    };
}

table_class! {
    /// A BAM opened with its index and declaration (`BamOptions` as JSON:
    /// `tags`, `tags_other`, `columns`, `coords`).
    PyBamTable(bam::BamTable) as "BamTable", scan {
        fn has_index(&self) -> bool {
            self.table.has_index()
        }

        /// The index's count of unplaced unmapped records, when it keeps one.
        fn unplaced(&self) -> Option<u64> {
            self.table.unmapped_count()
        }

        /// None: the count is `unplaced`, and a BAI records nothing else.
        fn index_metadata(&self) -> Option<()> {
            None
        }

        /// The header text as the file holds it.
        fn header_text(&self) -> String {
            self.table.header_text().to_string()
        }

        /// The parsed header in pysam's `to_dict()` layout
        /// (`sam::SamHeaderDict`).
        fn header<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
            to_object(py, &sam::SamHeaderDict(self.table.header()))
        }
    }
}

table_class! {
    /// A CRAM with its `.crai` index, or without one (`BamOptions` as JSON).
    /// The reference arrives as windows the host fetched: see
    /// `reference_windows`.
    PyCramTable(cram::CramTable) as "CramTable" {
        fn has_index(&self) -> bool {
            self.table.has_index()
        }

        /// Always None: a CRAI counts no reads.
        fn unplaced(&self) -> Option<u64> {
            None
        }

        /// None: a CRAI records nothing beyond the slices it locates.
        fn index_metadata(&self) -> Option<()> {
            None
        }

        fn header_text(&self) -> String {
            self.table.header_text().to_string()
        }

        /// The parsed header in pysam's `to_dict()` layout
        /// (`sam::SamHeaderDict`).
        fn header<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
            to_object(py, &sam::SamHeaderDict(self.table.header()))
        }

        /// The reference windows a scan of `query` needs, as 0-based
        /// half-open `(contig, start, end)`; None without an index. The
        /// query is the core's JSON (`oxbow::plan::Query`): null, `"*"`, or
        /// a `{"union": ...}` on one contig.
        fn reference_windows(&self, query: &str) -> PyResult<Option<Vec<(String, u64, u64)>>> {
            match self.cram_query(query)? {
                CramQuery::Region(region) => self.table.reference_windows(&region),
                CramQuery::Union(set) => self.table.reference_windows_of_union(&set),
            }
            .map_err(to_py)
        }

        /// The reference windows of the whole file, read from its container
        /// and slice headers: for a file without an index. One batch of
        /// `(contig, start, end)` rows.
        fn scan_file_windows(&self, read_ranges: Py<PyAny>, options: &str) -> PyResult<PyScan> {
            let opts: ScanOptions = from_json(options)?;
            let scan = self.table.scan_file_windows(&opts).map_err(to_py)?;
            Ok(PyScan::new(scan, read_ranges, &opts))
        }

        /// The records of `query`, as `reference_windows` reads it, with
        /// `reference`: `(contig, start, bases)` windows of the reference,
        /// which may be empty.
        #[pyo3(signature = (query, read_ranges, options, reference))]
        fn scan(&self, query: &str, read_ranges: Py<PyAny>, options: &str, reference: Vec<(String, u64, Vec<u8>)>) -> PyResult<PyScan> {
            let query = self.cram_query(query)?;
            let opts = from_json::<ScanOptions>(options)?.limited();
            let mut r = cram::Reference::new();
            for (contig, start, bases) in reference {
                r.insert(&contig, start, bases);
            }
            let scan = match query {
                CramQuery::Region(region) => self.table.scan_with_reference(&region, &opts, r),
                CramQuery::Union(set) => self.table.scan_union_with_reference(&set, &opts, r),
            }
            .map_err(to_py)?;
            Ok(PyScan::new(oxbow::adapt::shape(scan, &opts), read_ranges, &opts))
        }
    }
}

/// A query a CRAM scan reads: the whole file or its unplaced records, or a
/// union on one contig.
enum CramQuery {
    Region(Region),
    Union(oxbow::locus::LocusSet),
}

impl PyCramTable {
    /// `query` as the core's JSON, with its open ends resolved. A
    /// declaration or a partition is an error.
    fn cram_query(&self, query: &str) -> PyResult<CramQuery> {
        Ok(match from_json::<Query>(query)? {
            Query::All => CramQuery::Region(Region::All),
            Query::Unplaced => CramQuery::Region(Region::Unplaced),
            Query::Region(set) => CramQuery::Union(set.resolved(&self.table.contigs())),
            Query::Declared(_) | Query::Partition { .. } => {
                return Err(PyValueError::new_err("a CRAM scan reads null, \"*\" or {\"union\": ...}, not a declaration or a partition"));
            }
        })
    }
}

/// What the CRAM decoder gives that a BAM read would not
/// (`cram::DECODING`), as a new dict on each call, in its fields' order.
#[pyfunction]
fn cram_decoding(py: Python<'_>) -> PyResult<Bound<'_, PyAny>> {
    to_object(py, &cram::DECODING)
}

table_class! {
    /// A SAM text file, plain or BGZF, with an optional tabix or CSI index
    /// built with the SAM preset (`BamOptions` as JSON).
    PySamTable(sam::SamTable) as "SamTable", scan {
        fn header_text(&self) -> String {
            self.table.header_text().to_string()
        }

        /// The parsed header in pysam's `to_dict()` layout
        /// (`sam::SamHeaderDict`).
        fn header<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
            to_object(py, &sam::SamHeaderDict(self.table.header()))
        }

        fn has_index(&self) -> bool {
            self.table.has_index()
        }

        /// The index's count of unplaced unmapped records, when it keeps one.
        fn unplaced(&self) -> Option<u64> {
            self.table.tabix().and_then(|t| t.unplaced_unmapped_record_count())
        }

        /// The tabix header's fields; the unplaced count is `unplaced`.
        fn index_metadata<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyAny>>> {
            index_dict(py, self.table.tabix(), None)
        }
    }
}

table_class! {
    /// A bgzip VCF with its tabix or CSI index (`VcfOptions` as JSON).
    PyVcfTable(vcf::VcfTable) as "VcfTable", scan {
        fn has_index(&self) -> bool {
            self.table.has_index()
        }

        /// What the index records: its tabix header and unplaced count.
        fn index_metadata<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyAny>>> {
            let t = self.table.tabix();
            index_dict(py, t, t.and_then(|t| t.unplaced_unmapped_record_count()))
        }

        /// The header lines as the file holds them, through `#CHROM`.
        fn header_text(&self) -> String {
            self.table.header_text().to_string()
        }

        /// The parsed header as a dict (`vcf::VcfHeaderDict`).
        fn header<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
            to_object(py, &vcf::VcfHeaderDict(self.table.header()))
        }

        /// The selected samples, in output order: as listed by the caller,
        /// else in header order.
        fn samples(&self) -> Vec<String> {
            self.table.samples().to_vec()
        }

        /// Every sample of the header, in order.
        fn all_samples(&self) -> Vec<String> {
            self.table.all_samples().to_vec()
        }

        /// The INFO keys the table reads, in the order of the `info` struct,
        /// as a list of declarations in the common form.
        fn info_fields<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
            common(py, self.table.info_keys())
        }

        /// The FORMAT keys the table reads, as for `info_fields`; empty when
        /// no sample is selected.
        fn genotype_fields<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
            common(py, self.table.format_keys())
        }
    }
}

table_class! {
    /// A BCF with an optional CSI index (`VcfOptions` as JSON).
    PyBcfTable(bcf::BcfTable) as "BcfTable", scan {
        fn header_text(&self) -> String {
            self.table.header_text().to_string()
        }

        /// The parsed header as a dict (`vcf::VcfHeaderDict`).
        fn header<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
            to_object(py, &vcf::VcfHeaderDict(self.table.header()))
        }

        fn samples(&self) -> Vec<String> {
            self.table.samples().to_vec()
        }

        fn all_samples(&self) -> Vec<String> {
            self.table.all_samples().to_vec()
        }

        fn info_fields<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
            common(py, self.table.info_keys())
        }

        fn genotype_fields<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
            common(py, self.table.format_keys())
        }

        fn has_index(&self) -> bool {
            self.table.has_index()
        }

        /// What the CSI index records: its unplaced count, when it keeps one.
        fn index_metadata<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyAny>>> {
            index_dict(py, None, self.table.index().and_then(|i| i.unplaced_unmapped_record_count()))
        }
    }
}

table_class! {
    /// A tabix-indexed BED (`BedOptions` as JSON: `schema`, `columns`,
    /// `coords`).
    PyBedTable(bed::BedTable) as "BedTable", scan {
        fn has_index(&self) -> bool {
            self.table.has_index()
        }

        /// What the index records: its tabix header and unplaced count.
        fn index_metadata<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyAny>>> {
            let t = self.table.tabix();
            index_dict(py, t, t.and_then(|t| t.unplaced_unmapped_record_count()))
        }
    }
}

table_class! {
    /// A tabix-indexed GFF3 (`"gff3"`) or GTF (`"gtf"`) (`GxfOptions` as
    /// JSON: `attributes`, `attributes_other`, `columns`, `coords`).
    PyGxfTable(gxf::GxfTable) as "GxfTable", scan {
        fn has_index(&self) -> bool {
            self.table.has_index()
        }

        /// What the index records: its tabix header and unplaced count.
        fn index_metadata<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyAny>>> {
            let t = self.table.tabix();
            index_dict(py, t, t.and_then(|t| t.unplaced_unmapped_record_count()))
        }
    }
}

table_class! {
    /// Any tabix-indexed or plain delimited text with declared columns
    /// (`GenericOptions` as JSON: `fields`, the locus columns, `columns`).
    PyGenericTable(generic::GenericTable) as "GenericTable", scan {
        fn has_index(&self) -> bool {
            self.table.has_index()
        }

        /// The locus columns in use, 1-based, and whether starts are 0-based.
        fn layout<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
            #[derive(serde::Serialize)]
            struct Layout {
                chrom_column: usize,
                start_column: usize,
                end_column: Option<usize>,
                zero_based: bool,
                comment_prefix: char,
                skip_lines: u32,
                delimiter: char,
            }
            let l = self.table.layout();
            to_object(
                py,
                &Layout {
                    chrom_column: l.chrom + 1,
                    start_column: l.start + 1,
                    end_column: l.end.map(|e| e + 1),
                    zero_based: l.zero_based,
                    comment_prefix: l.comment as char,
                    skip_lines: l.skip,
                    delimiter: l.delimiter as char,
                },
            )
        }

        /// What the index records: its tabix header and unplaced count.
        fn index_metadata<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyAny>>> {
            let t = self.table.tabix();
            index_dict(py, t, t.and_then(|t| t.unplaced_unmapped_record_count()))
        }
    }
}

// ---------------------------------------------------------------- bigWig, bigBed

/// A bigWig or bigBed: its header and zoom list. Its tables come from
/// `Opened.table`.
#[pyclass(name = "BbiFile", frozen, module = "oxbow._core")]
struct PyBbiFile {
    file: Arc<bbi::BbiFile>,
}

#[pymethods]
impl PyBbiFile {
    /// `"bigwig"` or `"bigbed"`.
    fn kind(&self) -> &'static str {
        match &self.file.kind {
            bbi::Kind::BigWig => "bigwig",
            bbi::Kind::BigBed => "bigbed",
        }
    }

    /// The reduction (bases per summary record) of each zoom level, in file order.
    fn zoom_levels(&self) -> Vec<u32> {
        self.file.zoom_levels.iter().map(|z| z.reduction).collect()
    }

    /// The zoom level for bins of `bin_size` bases: the coarsest whose
    /// reduction is at most `bin_size / min_records_per_bin` (the core's
    /// `BbiFile::choose_zoom`), or None.
    fn level_for(&self, bin_size: f64, min_records_per_bin: f64) -> Option<usize> {
        self.file.choose_zoom(bin_size, min_records_per_bin)
    }

    /// The header's fields, the zoom list and the total summary.
    fn header<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        #[derive(serde::Serialize)]
        struct Header<'a> {
            kind: &'static str,
            version: u16,
            field_count: u16,
            defined_field_count: u16,
            uncompress_buf_size: u32,
            full_data_offset: u64,
            full_index_offset: u64,
            zoom_levels: &'a [bbi::ZoomLevel],
            total_summary: Option<bbi::TotalSummary>,
            auto_sql: Option<&'a str>,
            chrom_count: usize,
        }
        let f = &self.file;
        let header = Header {
            kind: self.kind(),
            version: f.version,
            field_count: f.field_count,
            defined_field_count: f.defined_field_count,
            uncompress_buf_size: f.uncompress_buf_size,
            full_data_offset: f.full_data_offset,
            full_index_offset: f.full_index_offset,
            zoom_levels: &f.zoom_levels,
            total_summary: f.total_summary,
            auto_sql: f.auto_sql.as_deref(),
            chrom_count: f.contigs().len(),
        };
        to_object(py, &header)
    }
}

table_class! {
    /// A bbi file at one level: the base table or one zoom level's summary
    /// table.
    PyBbiTable(bbi::BbiTable) as "BbiTable", scan {
        /// Always true: the index is inside the file.
        fn has_index(&self) -> bool {
            true
        }

        /// None: the index is inside the file, and its facts are the header's.
        fn index_metadata(&self) -> Option<()> {
            None
        }

    }
}

table_class! {
    /// An indexed FASTA (`.fai`), for slices.
    PyFastaTable(fasta::FastaTable) as "FastaTable", scan {
        fn has_index(&self) -> bool {
            self.table.has_index()
        }

        /// The `.fai` rows as dicts, in file order.
        fn records<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
            to_object(py, self.table.records())
        }

        /// A slice of `[start, end)` of `chrom`, where an `end` of None is
        /// the end of the contig: `options` is `SliceOptions` as JSON
        /// (`strand`). Past the contig, the slice is padded with `N`.
        fn slice(&self, chrom: &str, start: i64, end: Option<i64>, options: &str, read_ranges: Py<PyAny>, scan_options: &str) -> PyResult<PyScan> {
            let opts: fasta::SliceOptions = from_json(options)?;
            let so: ScanOptions = from_json(scan_options)?;
            let scan = self.table.slice(&Region::locus(chrom, start, end.unwrap_or(oxbow::options::OPEN_END)), &opts, &so).map_err(to_py)?;
            Ok(PyScan::new(scan, read_ranges, &so))
        }

        /// Slices of a zone table: one zone-form row per
        /// zone, under `BatchSliceOptions` as JSON (`orient`);
        /// `batch_size` zones are fetched per step.
        fn slice_batch(&self, queries: PyTable, options: &str, read_ranges: Py<PyAny>, scan_options: &str) -> PyResult<PyScan> {
            let opts: fasta::BatchSliceOptions = from_json(options)?;
            let so: ScanOptions = from_json(scan_options)?;
            let (batches, schema) = queries.into_inner();
            let input = concat(&schema, &batches).map_err(to_py)?;
            let scan = self.table.slice_batch(&input, &opts, &so).map_err(to_py)?;
            Ok(PyScan::new(scan, read_ranges, &so))
        }
    }
}

table_class! {
    /// A FASTQ, plain or gzip, scanned whole (`FastqOptions` as JSON).
    PyFastqTable(oxbow::fastq::FastqTable) as "FastqTable", scan {
        /// Always false: FASTQ has no index.
        fn has_index(&self) -> bool {
            false
        }

        /// None: FASTQ has no index.
        fn index_metadata(&self) -> Option<()> {
            None
        }
    }
}

// ---------------------------------------------------------------- the kernel

fn concat(schema: &SchemaRef, batches: &[RecordBatch]) -> oxbow::Result<RecordBatch> {
    Ok(arrow_select::concat::concat_batches(schema, batches)?)
}

/// A kernel operator (`raster::Operator`): an operation over a grid, set
/// up once from the request and the input's schema. `strand` is None, "+"
/// or "-": a strand dict is two operators, one per strand.
#[pyclass(name = "Operator", frozen, module = "oxbow._core")]
struct PyOperator {
    inner: raster::Operator,
}

#[pymethods]
impl PyOperator {
    #[new]
    #[pyo3(signature = (op, grid, request, schema, strand=None))]
    fn new(op: &str, grid: PyRef<'_, PyGrid>, request: &str, schema: PySchema, strand: Option<&str>) -> PyResult<Self> {
        let op = match op {
            "rasterize" => raster::Op::Rasterize,
            "resample" => raster::Op::Resample,
            "resample_summaries" => raster::Op::ResampleSummaries,
            other => return Err(PyValueError::new_err(format!("unknown operation {other:?}"))),
        };
        let strand = match strand {
            None => raster::Strand::All,
            Some("+") => raster::Strand::Plus,
            Some("-") => raster::Strand::Minus,
            Some(other) => return Err(PyValueError::new_err(format!("unknown strand {other:?}; use \"+\" or \"-\""))),
        };
        let req: raster::Request = from_json(request)?;
        let inner = raster::Operator::for_strand(op, &grid.inner, &req, schema.into_inner(), strand).map_err(|e| to_py(raster::kernel_error(e)))?;
        Ok(Self { inner })
    }

    /// The schema of every output batch, known before any data.
    fn output_schema(&self) -> PySchema {
        PySchema::new(self.inner.output_schema())
    }

    /// The intervals that `group`'s bins read, as `(chrom, start, end)`.
    fn regions(&self, group: &PyZoneGroup) -> Vec<(String, i64, i64)> {
        self.inner.regions(&group.inner).into_iter().map(|r| (r.chrom, r.start, r.end)).collect()
    }

    /// A state that computes `group`, from batches pushed to it.
    fn state(&self, group: &PyZoneGroup) -> PyState {
        PyState { inner: Some(self.inner.state(&group.inner, raster::InputOrder::Unknown)) }
    }
}

/// Some of a grid's zones (`raster::ZoneGroup`), computed by one state.
#[pyclass(name = "ZoneGroup", frozen, module = "oxbow._core")]
struct PyZoneGroup {
    inner: raster::ZoneGroup,
}

#[pymethods]
impl PyZoneGroup {
    fn __len__(&self) -> usize {
        self.inner.len()
    }
}

/// The computation of one zone group (`raster::State`).
#[pyclass(name = "State", module = "oxbow._core")]
struct PyState {
    inner: Option<raster::State>,
}

impl PyState {
    fn get(&mut self) -> PyResult<&mut raster::State> {
        self.inner.as_mut().ok_or_else(|| PyRuntimeError::new_err("the state has finished"))
    }
}

#[pymethods]
impl PyState {
    /// Pushes every batch of `data`, which has the operator's input columns.
    fn push(&mut self, py: Python<'_>, data: PyTable) -> PyResult<()> {
        let (batches, _) = data.into_inner();
        let state = self.get()?;
        py.detach(|| batches.iter().try_for_each(|b| state.push(b))).map_err(|e| to_py(raster::kernel_error(e)))
    }

    /// Computes the group: its output and its report.
    fn finish<'py>(&mut self, py: Python<'py>) -> PyResult<(PyTable, Bound<'py, PyAny>)> {
        let mut state = self.inner.take().ok_or_else(|| PyRuntimeError::new_err("the state has finished"))?;
        let out = py
            .detach(|| {
                state.finish().map_err(raster::kernel_error)?;
                Ok::<_, oxbow::Error>(state.poll().expect("a finished state has its output"))
            })
            .map_err(to_py)?;
        Ok((one_batch_table(out)?, to_object(py, &state.report())?))
    }
}

/// A merge of a run-form result into runs (`raster::Merge`): push the
/// result's batches in order; each push and `finish` give the runs closed
/// so far.
#[pyclass(name = "Merge", module = "oxbow._core")]
struct PyMerge {
    inner: Option<raster::Merge>,
}

#[pymethods]
impl PyMerge {
    #[new]
    fn new(schema: PySchema, drop_gaps: bool) -> PyResult<Self> {
        let inner = raster::Merge::new(schema.into_inner(), drop_gaps).map_err(|e| to_py(raster::kernel_error(e)))?;
        Ok(Self { inner: Some(inner) })
    }

    /// The schema of every output batch.
    fn output_schema(&self) -> PyResult<PySchema> {
        let m = self.inner.as_ref().ok_or_else(|| PyRuntimeError::new_err("the merge has finished"))?;
        Ok(PySchema::new(m.output_schema()))
    }

    /// Pushes every batch of `data`, and gives the runs closed so far.
    fn push(&mut self, py: Python<'_>, data: PyTable) -> PyResult<PyTable> {
        let (batches, _) = data.into_inner();
        let m = self.inner.as_mut().ok_or_else(|| PyRuntimeError::new_err("the merge has finished"))?;
        let out = py
            .detach(|| {
                let mut out = Vec::new();
                for b in &batches {
                    m.push(b).map_err(raster::kernel_error)?;
                    while let Some(o) = m.poll() {
                        out.push(o);
                    }
                }
                Ok::<_, oxbow::Error>(out)
            })
            .map_err(to_py)?;
        let schema = m.output_schema();
        PyTable::try_new(out, schema).map_err(|e| PyValueError::new_err(e.to_string()))
    }

    /// Closes the open run, and gives the last runs.
    fn finish(&mut self, py: Python<'_>) -> PyResult<PyTable> {
        let mut m = self.inner.take().ok_or_else(|| PyRuntimeError::new_err("the merge has finished"))?;
        let out = py
            .detach(|| {
                m.finish().map_err(raster::kernel_error)?;
                let mut out = Vec::new();
                while let Some(o) = m.poll() {
                    out.push(o);
                }
                Ok::<_, oxbow::Error>(out)
            })
            .map_err(to_py)?;
        PyTable::try_new(out, m.output_schema()).map_err(|e| PyValueError::new_err(e.to_string()))
    }
}

/// Checks that two operators are the + and - halves of one strand dict.
#[pyfunction]
fn check_strand_pair(plus: PyRef<'_, PyOperator>, minus: PyRef<'_, PyOperator>) -> PyResult<()> {
    raster::check_strand_pair(&plus.inner, &minus.inner).map_err(|e| to_py(raster::kernel_error(e)))
}

/// The outputs of a strand pair over `group`, interleaved in zone order.
#[pyfunction]
fn interleave_strands(plus_op: PyRef<'_, PyOperator>, group: PyRef<'_, PyZoneGroup>, plus: PyTable, minus: PyTable) -> PyResult<PyTable> {
    let one = |t: PyTable| -> PyResult<RecordBatch> {
        let (batches, schema) = t.into_inner();
        concat(&schema, &batches).map_err(to_py)
    };
    let (p, m) = (one(plus)?, one(minus)?);
    let out = raster::interleave_strands(&plus_op.inner, &group.inner, &p, &m).map_err(|e| to_py(raster::kernel_error(e)))?;
    one_batch_table(out)
}

/// The grid value (`raster::Grid`): immutable, and each method returns a
/// new grid that shares the zones and bins. The Python package wraps it
/// in `oxbow.Grid`.
#[pyclass(name = "Grid", frozen, module = "oxbow._core")]
struct PyGrid {
    inner: raster::Grid,
}

impl PyGrid {
    fn wrap(inner: raster::Grid) -> Self {
        Self { inner }
    }
}

#[pymethods]
impl PyGrid {
    /// A zone grid on `zones`, or a grid on the contigs without them.
    /// `params` is the JSON grid (`raster::GridJson`): the cut, and
    /// `orient` or `contigs`. A disjoin and the layout keys are refused;
    /// Python makes those with `disjoin` and the methods.
    #[staticmethod]
    #[pyo3(signature = (zones, params))]
    fn new(py: Python<'_>, zones: Option<PyTable>, params: &str) -> PyResult<Self> {
        let json: raster::GridJson = from_json(params)?;
        if json.spec.is_none() || json.has_layout_keys() {
            return Err(PyValueError::new_err("Grid.new takes the cut, orient and contigs only"));
        }
        let zones = zones.map(|z| z.into_inner());
        let grid = py
            .detach(move || {
                let zones = zones.map(|(b, s)| concat(&s, &b)).transpose()?;
                json.build(zones.as_ref(), None).map_err(raster::kernel_error)
            })
            .map_err(to_py)?;
        Ok(Self::wrap(grid))
    }

    /// A disjoin grid: each zone, or each contig without zones,
    /// cut at the starts and ends of `table`'s rows inside it.
    #[staticmethod]
    #[pyo3(signature = (table, zones, contigs, orient))]
    fn disjoin(py: Python<'_>, table: PyTable, zones: Option<PyTable>, contigs: Option<Vec<(String, Option<u64>)>>, orient: Option<String>) -> PyResult<Self> {
        let (batches, schema) = table.into_inner();
        let zones = zones.map(|z| z.into_inner());
        let grid = py
            .detach(move || {
                let zones = zones.map(|(b, s)| concat(&s, &b)).transpose()?;
                let mut b = raster::GridBuilder::new(zones.as_ref(), contigs.as_deref(), orient).map_err(raster::kernel_error)?;
                // A table with no batches is checked too.
                raster::GridBuilder::check_schema(&schema).map_err(raster::kernel_error)?;
                for batch in &batches {
                    b.push(batch).map_err(raster::kernel_error)?;
                }
                b.build().map_err(raster::kernel_error)
            })
            .map_err(to_py)?;
        Ok(Self::wrap(grid))
    }

    fn as_runs(&self) -> Self {
        Self::wrap(self.inner.as_runs())
    }

    fn as_zones(&self, coords: bool) -> Self {
        Self::wrap(self.inner.as_zones(coords))
    }

    fn with_zone_id(&self) -> Self {
        Self::wrap(self.inner.with_zone_id())
    }

    fn with_bin(&self) -> Self {
        Self::wrap(self.inner.with_bin())
    }

    /// An error when a zone lies on a contig that `contigs` lacks; else
    /// the grid, with the lengths it does not know taken from `contigs`.
    fn check_contigs(&self, contigs: Vec<(String, Option<u64>)>) -> PyResult<Self> {
        self.inner.check_contigs(&contigs).map(Self::wrap).map_err(|e| to_py(raster::kernel_error(e)))
    }

    /// The zones in at most `n` groups of consecutive zones, in zone order.
    fn groups(&self, n: usize) -> Vec<PyZoneGroup> {
        self.inner.groups(n, raster::GroupBy::ZoneOrder).into_iter().map(|inner| PyZoneGroup { inner }).collect()
    }

    /// The names in the grid's contig list.
    fn contig_names(&self) -> Vec<String> {
        self.inner.contig_names()
    }

    /// The number of zones.
    fn n_zones(&self) -> usize {
        self.inner.all_zones().len()
    }

    /// The grid as a table in its own layout: a result over it without
    /// the statistic columns.
    fn table(&self, py: Python<'_>) -> PyResult<PyTable> {
        let grid = self.inner.clone();
        let out = py.detach(move || grid.table().map_err(raster::kernel_error)).map_err(to_py)?;
        one_batch_table(out)
    }

    /// The bin size, or the smallest bin width.
    fn bin_size(&self) -> PyResult<u64> {
        self.inner.bin_size().map_err(|e| to_py(raster::kernel_error(e)))
    }

    fn __repr__(&self) -> String {
        self.inner.to_string()
    }
}

/// Members from records (`oxbow::events`) over any Arrow input under a JSON `events::EventRequest`.
#[pyfunction]
fn events(py: Python<'_>, data: PyTable, request: &str) -> PyResult<PyTable> {
    let req: evt::EventRequest = from_json(request)?;
    let (batches, schema) = data.into_inner();
    let out = py.detach(move || concat(&schema, &batches).and_then(|input| evt::run(&input, &req))).map_err(to_py)?;
    one_batch_table(out)
}

/// An accumulator of the keys in a table's catch-all column that the file
/// does not declare (`oxbow::discover`). The Python package drives the
/// scan and passes each batch to `add`.
#[pyclass(name = "Discovery", module = "oxbow._core")]
struct PyDiscovery {
    inner: oxbow::discover::Discovery,
}

#[pymethods]
impl PyDiscovery {
    #[new]
    fn new(format: &str) -> PyResult<Self> {
        Ok(Self { inner: oxbow::discover::Discovery::new(format).map_err(to_py)? })
    }

    /// The catch-all column to select, and the option that turns it on.
    #[getter]
    fn column(&self) -> &'static str {
        self.inner.column()
    }

    /// Plan which records to read (`oxbow::discover::Discovery::plan`):
    /// the first `rows` records, or every record when `rows` is None, of
    /// a table with `contigs` as `(name, length)` pairs. The core's
    /// `regions` are for JS; Python declares no regions for discovery.
    #[pyo3(signature = (contigs, rows, *, indexed, whole, unplaced))]
    fn plan(&mut self, contigs: Vec<(String, Option<u64>)>, rows: Option<u64>, indexed: bool, whole: bool, unplaced: bool) -> PyResult<()> {
        let host = oxbow::discover::ProbeHost { indexed, whole, unplaced };
        self.inner.plan(&contigs, rows, host, None).map_err(to_py)
    }

    /// The next read of the plan, as `{"kind": "locus", "chrom", "start",
    /// "end", "limit"}`, `{"kind": "unplaced", "limit"}` or `{"kind":
    /// "all", "limit"}`; None when the plan is done.
    fn next_probe<'py>(&mut self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyAny>>> {
        self.inner.next_probe().map(|p| to_object(py, &p)).transpose()
    }

    fn add(&mut self, batch: PyRecordBatch) -> PyResult<()> {
        self.inner.add(&batch.into_inner()).map_err(to_py)
    }

    /// `{"fields": [...], "conflicts": [...]}`.
    fn finish<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        to_object(py, &self.inner.finish())
    }
}

/// The rows of any Arrow input for which the expression is true.
#[pyfunction]
fn filter(py: Python<'_>, data: PyTable, expr: &str) -> PyResult<PyTable> {
    let (batches, schema) = data.into_inner();
    let out = py.detach(move || concat(&schema, &batches).and_then(|input| expr::filter_batch(&input, expr))).map_err(to_py)?;
    one_batch_table(out)
}

/// Any Arrow input with a column `name` computed by the expression: added
/// after its other columns, or replacing the column of that name.
#[pyfunction]
fn with_column(py: Python<'_>, data: PyTable, name: &str, expr: &str) -> PyResult<PyTable> {
    let (batches, schema) = data.into_inner();
    let out = py.detach(move || concat(&schema, &batches).and_then(|input| expr::with_value_column(&input, expr, name))).map_err(to_py)?;
    one_batch_table(out)
}

#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    let legacy = PyModule::new(m.py(), "_legacy")?;
    oxbow_legacy_python::register(&legacy)?;
    // Set, not added, to keep it out of the module's `__all__`.
    m.setattr("_legacy", legacy)?;
    m.add_class::<PyOpening>()?;
    m.add_class::<PyOpened>()?;
    m.add_function(wrap_pyfunction!(open_format, m)?)?;
    m.add_function(wrap_pyfunction!(reopen, m)?)?;
    m.add_function(wrap_pyfunction!(capabilities, m)?)?;
    m.add_function(wrap_pyfunction!(candidates, m)?)?;
    m.add_class::<PyBamTable>()?;
    m.add_class::<PySamTable>()?;
    m.add_class::<PyCramTable>()?;
    m.add_class::<PyVcfTable>()?;
    m.add_class::<PyBcfTable>()?;
    m.add_class::<PyBedTable>()?;
    m.add_class::<PyGxfTable>()?;
    m.add_class::<PyGenericTable>()?;
    m.add_class::<PyBbiFile>()?;
    m.add_class::<PyBbiTable>()?;
    m.add_class::<PyFastaTable>()?;
    m.add_class::<PyFastqTable>()?;
    m.add_class::<PyDiscovery>()?;
    m.add_class::<PyScan>()?;
    m.add_function(wrap_pyfunction!(cram_decoding, m)?)?;
    m.add_function(wrap_pyfunction!(region, m)?)?;
    m.add_function(wrap_pyfunction!(table_intervals, m)?)?;
    m.add_function(wrap_pyfunction!(overlapping, m)?)?;
    m.add_function(wrap_pyfunction!(check_projection, m)?)?;
    m.add_class::<PyGrid>()?;
    m.add_class::<PyOperator>()?;
    m.add_class::<PyZoneGroup>()?;
    m.add_class::<PyState>()?;
    m.add_class::<PyMerge>()?;
    m.add_function(wrap_pyfunction!(check_strand_pair, m)?)?;
    m.add_function(wrap_pyfunction!(interleave_strands, m)?)?;
    m.add_function(wrap_pyfunction!(events, m)?)?;
    m.add_function(wrap_pyfunction!(filter, m)?)?;
    m.add_function(wrap_pyfunction!(with_column, m)?)?;
    Ok(())
}
