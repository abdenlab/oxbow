//! One table function, registered once per format.
//!
//! - **bind** opens the file (see [`crate::formats`]) and declares the
//!   columns, as the Arrow schema imports into DuckDB.
//! - **filter pushdown** gathers the predicates on `chrom`, `start` and
//!   `end` as a [`LocusPredicate`], and accepts none of them, so DuckDB
//!   applies every filter to the rows (Inexact, as in the DataFusion
//!   provider).
//! - **init global** plans the work: the table's partitions within the
//!   loci, or, for a table that cannot split itself, the loci in order, a
//!   whole scan, or whole contigs; as `oxbow-datafusion`'s
//!   `OxbowTable::scan` does. The partitions go in a queue.
//! - **exec**, on each worker, takes partitions from the queue, drives their
//!   scans with positional reads, and hands DuckDB the batches as chunks.

use std::collections::VecDeque;
use std::num::NonZeroUsize;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};

use arrow_array::RecordBatch;
use duckdb_neo::Result;
use duckdb_neo::bind_arguments::BindArguments;
use duckdb_neo::connection::Context;
use duckdb_neo::data_chunk::DataChunk;
use duckdb_neo::extension::Extension;
use duckdb_neo::file::File;
use duckdb_neo::signature::{FunctionDocumentationBuilder, FunctionParameter, SignatureBuilder};
use duckdb_neo::logical_type::LogicalTypeID;
use duckdb_neo::table_function::{
    BindFunctionHandle, ExecColumnInfo, InitColumnData, PushdownData, TableFilterPushdownCallbacks, TableFunctionBuilder,
    TableFunctionCallbacks,
};
use duckdb_neo::types::Any;
use duckdb_neo::value::Value;
use duckdb_neo::vector::Unknown;
use duckdb_neo::DuckDBType;
use oxbow::locus::{LocusPredicate, LocusSet};
use oxbow::options::{Region, Table};
use oxbow::partition::Partition;
use oxbow::plan::{PlanOptions, Query, scan_partition};
use oxbow::restrict::{Declared, Restricted};
use oxbow::scan::{Scan, ScanOptions, Step};

use crate::formats::{self, Arguments, Extra, Kind};
use crate::source::Source;
use crate::{arrow, fail, filter, io};

/// The default of `min_partition_bytes`, as in the DataFusion provider.
pub const MIN_PARTITION_BYTES: u64 = 4 << 20;

pub fn register(extension: &Extension, kind: Kind) -> Result<()> {
    let mut signature = SignatureBuilder::new()
        .param(FunctionParameter::new::<String>("path"))
        .param(FunctionParameter::with_default("options", String::new()))
        .param(FunctionParameter::with_default("batch_size", 0_i64))
        .param(FunctionParameter::with_default("min_partition_bytes", -1_i64))
        .param(FunctionParameter::new::<Any>("regions").default_value(None::<String>))
        .param(FunctionParameter::with_default("partitions", -1_i64));
    for extra in kind.extras() {
        signature = match extra {
            Extra::Index => signature.param(FunctionParameter::with_default("index", String::new())),
            Extra::Gzi => signature.param(FunctionParameter::with_default("gzi", String::new())),
            Extra::Zoom => signature.param(FunctionParameter::with_default("zoom", -1_i64)),
        };
    }
    let signature = signature.documentation(
        FunctionDocumentationBuilder::new()
            .description(kind.description())
            .add_example("Example", kind.example())
            .add_category("oxbow"),
    );
    TableFunctionBuilder::new(kind.function(), signature, Function(kind))
        .with_projection_pushdown(true)
        .with_filter_pushdown()
        .with_progress()
        .register(extension)
}

struct Function(Kind);

pub struct Bind {
    source: Source,
    names: Vec<String>,
    options: ScanOptions,
    min_partition_bytes: u64,
    /// The most partitions of a query, or DuckDB's thread count when unset.
    partitions: Option<usize>,
    /// The predicates the filter callback found, combined with AND.
    filters: Mutex<Vec<LocusPredicate>>,
}

pub struct Global {
    /// The table; its scans build the queried columns first, in output
    /// order, and `start` after them when the query does not ask for it,
    /// since a part's claim reads it.
    table: Arc<dyn Table>,
    /// The bind's scan options, with the columns the query asks for.
    options: ScanOptions,
    /// How many leading columns of each batch go to the output.
    columns: usize,
    work: Mutex<VecDeque<Partition>>,
    total: usize,
    done: AtomicUsize,
    workers: usize,
}

pub struct Local {
    file: File,
    scan: Option<Box<dyn Scan>>,
    batches: VecDeque<RecordBatch>,
    chunks: VecDeque<DataChunk<'static>>,
    /// The chunk the output references, kept alive until the next call.
    current: Option<DataChunk<'static>>,
}

fn string(arguments: &BindArguments, i: usize) -> Result<String> {
    Ok(arguments.arg(i)?.resolved_value::<String>()?.flatten().unwrap_or_default())
}

fn integer(arguments: &BindArguments, i: usize) -> Result<i64> {
    Ok(arguments.arg(i)?.resolved_value::<i64>()?.flatten().unwrap_or(-1))
}

const REGIONS_FORMS: &str = "regions := takes a region string, such as 'chr1:1-1,000', \
a list of region strings, such as ['chr1:1-1,000', 'chr2'], \
or a list of 0-based half-open intervals, such as [{'chrom': 'chr1', 'start': 0, 'end': 1000}]";

/// The `regions` argument as a declaration: `None` for NULL, the one
/// interval of a `VARCHAR` region string (UR-O3), and otherwise the union
/// of the items of a `VARCHAR[]` of region strings (1-based and
/// closed, as samtools reads them) or of a `STRUCT(chrom, start, "end")[]`
/// of 0-based half-open intervals, whose `end` may be NULL for the end of
/// the contig. Items that overlap or repeat are merged. An empty list is
/// an empty union, which reads no rows.
fn declared(context: &Context, value: Option<Value>) -> Result<Option<Declared>> {
    let bad = |why: String| fail(format!("bad regions: {why}; {REGIONS_FORMS}"));
    let Some(value) = value else {
        return Err(bad("the value must be a constant".into()));
    };
    if value.is_null()? {
        return Ok(None);
    }
    // A region string, as with_regions("chr1:1-1,000") reads it.
    let locus = |text: &str| -> Result<(String, i64, i64)> {
        match Region::parse(text).map_err(|e| bad(e.to_string()))? {
            Region::Locus { chrom, start, end } => Ok((chrom, start, end)),
            _ => Err(bad(format!("{text:?} is not a region"))),
        }
    };
    let ty = value.logical_type()?;
    match ty.id()? {
        LogicalTypeID::List => {}
        LogicalTypeID::Varchar => {
            let text = value.get::<String>()?.unwrap_or_default();
            if text.trim_start().starts_with('{') {
                return Err(bad("the JSON form is gone".into()));
            }
            return Ok(Some(Declared(LocusSet::from_intervals(vec![locus(&text)?]))));
        }
        _ => return Err(bad(format!("a value of type {} is not a string or a list", ty.to_text()?))),
    }
    let mut intervals = Vec::new();
    for item in value.children()? {
        let ty = item.logical_type()?;
        match ty.id()? {
            LogicalTypeID::Varchar => {
                let text = item.get::<String>()?.ok_or_else(|| bad("a region string is NULL".into()))?;
                intervals.push(locus(&text)?);
            }
            LogicalTypeID::Struct => {
                // The fields are found by name, in any order, and other
                // fields are ignored, as a Python table of intervals is read.
                let names: Vec<String> = ty.get_params()?.into_iter().map(|(n, _)| n).collect();
                let index = |name: &str| names.iter().position(|n| n == name).ok_or_else(|| bad(format!("an interval has the fields {names:?}, with no {name:?}")));
                let (c, s, e) = (index("chrom")?, index("start")?, index("end")?);
                if item.is_null()? {
                    return Err(bad("an interval is NULL".into()));
                }
                let fields = item.children()?;
                let chrom = match fields[c].logical_type()?.id()? {
                    LogicalTypeID::Varchar => fields[c].get::<String>()?,
                    _ => None,
                };
                let chrom = chrom.ok_or_else(|| bad("an interval's chrom must be a string".into()))?;
                let start = integer_field(context, &fields[s])?.ok_or_else(|| bad(format!("the start of an interval on {chrom:?} must be an integer")))?;
                let end = match fields[e].is_null()? {
                    true => None,
                    false => Some(integer_field(context, &fields[e])?.ok_or_else(|| bad(format!("the end of an interval on {chrom:?} must be an integer or NULL")))?),
                };
                if let Region::Locus { chrom, start, end } = Region::interval(&chrom, start, end).map_err(|e| bad(e.to_string()))? {
                    intervals.push((chrom, start, end));
                }
            }
            _ => return Err(bad(format!("an item of type {} is not a region", ty.to_text()?))),
        }
    }
    Ok(Some(Declared(LocusSet::from_intervals(intervals))))
}

/// An integer field as an `i64`, or `None` for a NULL or a field of
/// another type.
fn integer_field(context: &Context, value: &Value) -> Result<Option<i64>> {
    use LogicalTypeID::*;
    let id = value.logical_type()?.id()?;
    if !matches!(id, TinyInt | SmallInt | Integer | BigInt | UTinyInt | USmallInt | UInteger | UBigInt | HugeInt | UHugeInt) || value.is_null()? {
        return Ok(None);
    }
    value.cast(context, &i64::logical_type(context)?)?.get::<i64>()
}

/// DuckDB's `threads` setting, or the cores.
fn threads(context: &Context) -> usize {
    let setting = context.config().ok().and_then(|c| c.try_get_value("threads").ok().flatten()).and_then(|(v, _)| v.get::<i64>().ok().flatten());
    match setting {
        Some(n) if n > 0 => n as usize,
        _ => std::thread::available_parallelism().map_or(4, |n| n.get()),
    }
}

impl TableFunctionCallbacks for Function {
    type BindData = Bind;
    type GlobalState = Global;
    type LocalState = Local;

    fn bind(&self, context: &Context, arguments: BindArguments, bind: BindFunctionHandle<'_>) -> Result<Self::BindData> {
        let kind = self.0;
        let path = string(&arguments, 0)?;
        if path.is_empty() {
            return Err(fail("the path is empty"));
        }
        let mut args = Arguments { path, options: string(&arguments, 1)?, index: String::new(), gzi: String::new(), zoom: None };
        let batch_size = integer(&arguments, 2)?;
        let min_partition_bytes = integer(&arguments, 3)?;
        let regions = declared(context, arguments.arg(4)?.value()?)?;
        let partitions = usize::try_from(integer(&arguments, 5)?).ok().filter(|&n| n > 0);
        for (i, extra) in kind.extras().iter().enumerate() {
            match extra {
                Extra::Index => args.index = string(&arguments, 6 + i)?,
                Extra::Gzi => args.gzi = string(&arguments, 6 + i)?,
                Extra::Zoom => args.zoom = usize::try_from(integer(&arguments, 6 + i)?).ok(),
            }
        }
        let mut source = formats::open(context, kind, &args)?;
        // `regions := [...]` limits the table to the union of the regions
        // given (see `oxbow::restrict`).
        if let Some(declared) = regions {
            source.table = Arc::new(Restricted::new(source.table.clone(), declared));
        }
        let columns = arrow::columns(context, source.table.schema())?;
        for (name, ty) in &columns {
            bind.add_result_column(name, ty)?;
        }
        let mut options = ScanOptions { file_size: Some(source.size), ..ScanOptions::default() };
        if batch_size > 0 {
            options.batch_size = batch_size as usize;
        }
        let min_partition_bytes = if min_partition_bytes < 0 { MIN_PARTITION_BYTES } else { min_partition_bytes as u64 };
        let names = columns.into_iter().map(|(n, _)| n).collect();
        Ok(Bind { source, names, options, min_partition_bytes, partitions, filters: Mutex::new(Vec::new()) })
    }

    fn init_global_state(&self, context: &Context, bind: &Self::BindData, columns: InitColumnData<'_>) -> Result<Option<Self::GlobalState>> {
        let source = &bind.source;
        let mut wanted: Vec<String> = (0..columns.count()?).map(|i| columns.get_column_index(i).map(|c| bind.names[c].clone())).collect::<Result<_>>()?;
        let output = wanted.len();
        if source.table.schema().field_with_name("start").is_ok() && !wanted.iter().any(|c| c == "start") {
            wanted.push("start".into());
        }
        let options = ScanOptions { columns: Some(wanted), ..bind.options.clone() };

        let predicate = filter::and(bind.filters.lock().unwrap_or_else(|e| e.into_inner()).clone());
        // A restricted table plans its declaration, and the filters only
        // apply to its rows.
        let loci = match source.table.restriction() {
            Some(_) => None,
            None => predicate.loci_in(&*source.table),
        };
        let threads = threads(context);
        let mut work = VecDeque::new();
        if !loci.as_ref().is_some_and(|l| l.is_empty()) {
            let file = io::open(context, &source.path)?;
            // The shared planner splits the scan by the index, or falls
            // back for a table that cannot split itself. A region the
            // table cannot read by locus is read whole: DuckDB applies
            // the filters.
            let query = match loci {
                Some(set) => Query::Region(set),
                None => Query::All,
            };
            let n = bind.partitions.unwrap_or(threads);
            let plan_options = PlanOptions { n, min_partition_bytes: bind.min_partition_bytes, exact: false };
            work.extend(source.plan(&file, &query, &plan_options)?);
        }
        let total = work.len();
        let workers = total.clamp(1, threads);
        if std::env::var_os("OXBOW_DEBUG").is_some() {
            let parts: usize = work.iter().map(|p| p.parts.len()).sum();
            eprintln!("{}: predicate {predicate:?}; {parts} parts, {workers} workers", self.0.function());
        }
        Ok(Some(Global { table: source.table.clone(), options, columns: output, work: Mutex::new(work), total, done: AtomicUsize::new(0), workers }))
    }

    fn max_threads(&self, _context: &Context, _bind: &Self::BindData, global: Option<&Self::GlobalState>, _columns: InitColumnData<'_>) -> Result<Option<NonZeroUsize>> {
        Ok(global.and_then(|g| NonZeroUsize::new(g.workers)))
    }

    fn init_local_state(&self, context: &Context, bind: &Self::BindData, _global: Option<&Self::GlobalState>, _columns: InitColumnData<'_>) -> Result<Option<Self::LocalState>> {
        let file = io::open(context, &bind.source.path)?;
        Ok(Some(Local { file, scan: None, batches: VecDeque::new(), chunks: VecDeque::new(), current: None }))
    }

    fn progress(&self, _context: &Context, _bind: &Self::BindData, global: Option<&Self::GlobalState>) -> Result<Option<f64>> {
        Ok(global.map(|g| if g.total == 0 { 1.0 } else { g.done.load(Ordering::Relaxed) as f64 / g.total as f64 }))
    }

    fn exec(
        &self,
        context: &Context,
        bind: &Self::BindData,
        local: Option<&mut Self::LocalState>,
        global: Option<&Self::GlobalState>,
        output: &mut DataChunk,
        _columns: ExecColumnInfo<'_>,
    ) -> Result<()> {
        let local = local.ok_or_else(|| fail("no local state"))?;
        let global = global.ok_or_else(|| fail("no global state"))?;
        let capacity = output.capacity()?;
        local.current = None;
        loop {
            if let Some(chunk) = local.chunks.pop_front() {
                for i in 0..global.columns {
                    let source = chunk.get_vector_at::<Unknown>(i)?;
                    let target = output.get_vector_at_mut::<Unknown>(i)?;
                    // SAFETY: `chunk` is kept in `local.current` until the
                    // next call, after DuckDB has read the output.
                    unsafe { target.reference(source)? };
                }
                local.current = Some(chunk);
                return Ok(());
            }
            if let Some(batch) = local.batches.pop_front() {
                let keep: Vec<usize> = (0..global.columns).collect();
                let batch = batch.project(&keep).map_err(fail)?;
                if batch.num_rows() > 0 {
                    arrow::import(context, batch, capacity, &mut local.chunks)?;
                }
                continue;
            }
            if let Some(scan) = local.scan.as_mut() {
                let step = scan.step().map_err(fail)?;
                local.batches.extend(scan.take());
                match step {
                    Step::Done => {
                        local.scan = None;
                        global.done.fetch_add(1, Ordering::Relaxed);
                    }
                    Step::Need(ranges) => {
                        let mut any = false;
                        for (start, end) in ranges {
                            if let Some(bytes) = io::range(&local.file, bind.source.size, start, end)? {
                                scan.add(start, bytes);
                                any = true;
                            }
                        }
                        if !any {
                            return Err(fail(format!("the scan asked only for bytes past the end of {}", bind.source.path)));
                        }
                    }
                }
                continue;
            }
            let next = global.work.lock().unwrap_or_else(|e| e.into_inner()).pop_front();
            let scan = match next {
                None => return Ok(()),
                Some(partition) => scan_partition(&*global.table, &partition, &global.options),
            };
            local.scan = Some(scan.map_err(fail)?);
        }
    }
}

impl TableFilterPushdownCallbacks for Function {
    fn pushdown_filter(&self, _context: &Context, bind: &Self::BindData, pushdown: PushdownData<'_>) -> Result<()> {
        let mut found = Vec::new();
        for i in 0..pushdown.filter_count()? {
            found.push(filter::translate(&pushdown.filter(i)?, &pushdown, &bind.names)?);
        }
        bind.filters.lock().unwrap_or_else(|e| e.into_inner()).extend(found);
        Ok(())
    }
}
