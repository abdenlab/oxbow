//! A DataFusion table over any core [`Table`], reading through
//! `object_store`.
//!
//! The core is synchronous and sans-I/O: a scan says which byte ranges it
//! needs, and is handed them. Each output partition runs its scans on a
//! blocking thread and fetches the ranges they ask for with `object_store`
//! in between, so the core never runs on a tokio worker and never learns
//! that it is in an async host.

use std::fmt;
use std::sync::Arc;

use async_trait::async_trait;
use datafusion::arrow::array::{RecordBatch, RecordBatchOptions};
use datafusion::arrow::datatypes::SchemaRef;
use datafusion::catalog::{Session, TableProvider};
use datafusion::common::tree_node::TreeNodeRecursion;
use datafusion::common::{DataFusionError, Result};
use datafusion::execution::TaskContext;
use datafusion::logical_expr::{Expr, TableProviderFilterPushDown, TableType};
use datafusion::physical_expr::{EquivalenceProperties, PhysicalExpr};
use datafusion::physical_plan::empty::EmptyExec;
use datafusion::physical_plan::execution_plan::{Boundedness, ChildrenPropertiesMode, EmissionType, ReplaceChildrenOptions};
use datafusion::physical_plan::stream::RecordBatchReceiverStreamBuilder;
use datafusion::physical_plan::{DisplayAs, DisplayFormatType, ExecutionPlan, Partitioning, PlanProperties, SendableRecordBatchStream};
use object_store::ObjectStore;
use object_store::path::Path;
use oxbow::options::Table;
use oxbow::open::{Format, Opened, Role};
use oxbow::partition::{Part, Partition};
use oxbow::plan::{PlanOptions, Query, scan_partition};
use oxbow::restrict::{Declared, Restricted};
use oxbow_io::drive::Companion;

use crate::fetch::Location;
use oxbow::scan::{Scan, ScanOptions, Step};
use oxbow::source::SparseBuffer;

use crate::filter::{locus_predicate, narrows};

/// Where a scan's decoding runs.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Decode {
    /// On tokio's blocking pool, which keeps the workers free for I/O.
    #[default]
    Blocking,
    /// Inline on the tokio worker that polls the stream, as DataFusion's
    /// own operators do their CPU work.
    Inline,
}

/// A core table, printed by its schema (the core's tables are not `Debug`).
#[derive(Clone)]
struct Handle(Arc<dyn Table>);

impl fmt::Debug for Handle {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        let names: Vec<&str> = self.0.schema().fields().iter().map(|f| f.name().as_str()).collect();
        write!(f, "Table({names:?})")
    }
}

impl std::ops::Deref for Handle {
    type Target = dyn Table;
    fn deref(&self) -> &Self::Target {
        &*self.0
    }
}

/// A file read through `object_store` as a DataFusion table.
#[derive(Debug)]
pub struct OxbowTable {
    /// The table as its options declare it; each query's scans select the
    /// columns it asks for.
    full: Handle,
    store: Arc<dyn ObjectStore>,
    path: Path,
    size: u64,
    scan_options: ScanOptions,
    decode: Decode,
    min_partition_bytes: u64,
    /// The most partitions of a query, or the session's target when unset.
    partitions: Option<usize>,
    /// The index bytes that splits have fetched (the R-tree of a bbi
    /// file), kept for later queries, and shared with the restricted
    /// tables made from this one.
    index: Arc<std::sync::Mutex<SparseBuffer>>,
}

/// The default smallest partition, in compressed bytes. A part is its own
/// scan with its own round trips, so splitting a small region costs more
/// than it saves on a remote source: on S3, ten partitions made a 100 kb
/// region of a BAM 0.7 s against 0.2 s for one.
pub const MIN_PARTITION_BYTES: u64 = 4 << 20;

pub(crate) fn core_error(e: oxbow::Error) -> DataFusionError {
    DataFusionError::External(Box::new(e))
}

impl OxbowTable {
    /// `table`, of the file at `path`, `size` bytes long.
    pub fn new(table: Arc<dyn Table>, store: Arc<dyn ObjectStore>, path: Path, size: u64) -> Self {
        let scan_options = ScanOptions { file_size: Some(size), ..ScanOptions::default() };
        Self { full: Handle(table), store, path, size, scan_options, decode: Decode::default(), min_partition_bytes: MIN_PARTITION_BYTES, partitions: None, index: Default::default() }
    }

    /// The file at `main` opened as `format`, through the open protocol,
    /// and its table as `options` (the format's options JSON) declares it.
    /// `companion` says where each companion is found.
    pub async fn open(format: &dyn Format, main: Location, companion: impl Fn(Role) -> Companion, options: &str) -> Result<Self> {
        let opened = open_file(format, &main, companion).await?;
        Self::from_opened(opened.as_ref(), main, options)
    }

    /// A table of a file already opened.
    pub fn from_opened(opened: &dyn Opened, main: Location, options: &str) -> Result<Self> {
        let table = opened.table(options).map_err(core_error)?;
        let size = opened.size().ok_or_else(|| DataFusionError::Internal("the opening learned no size".into()))?;
        Ok(Self::new(table, main.store, main.path, size))
    }

    /// Replace the scan options (batch size, range shaping). The file size
    /// is kept.
    pub fn with_scan_options(mut self, opts: ScanOptions) -> Self {
        self.scan_options = ScanOptions { file_size: Some(self.size), ..opts };
        self
    }

    /// Choose where decoding runs.
    pub fn with_decode(mut self, decode: Decode) -> Self {
        self.decode = decode;
        self
    }

    /// The smallest partition worth making, in compressed bytes as the
    /// index estimates them ([`MIN_PARTITION_BYTES`] by default). A query
    /// gets no more partitions than its bytes divided by this, and at least
    /// one. A local source can afford a lower value.
    pub fn with_min_partition_bytes(mut self, bytes: u64) -> Self {
        self.min_partition_bytes = bytes;
        self
    }

    /// The most partitions of a query, in place of the session's
    /// `target_partitions`.
    pub fn with_partitions(mut self, n: usize) -> Self {
        self.partitions = Some(n.max(1));
        self
    }

    /// The same file limited to `declared` (see [`oxbow::restrict`]). The
    /// new table shares the store, the options and the index bytes fetched
    /// so far, so making one per batch of windows fetches nothing again.
    ///
    /// A query of the restricted table reads the declaration. Its filters
    /// on the locus do not narrow the plan: DataFusion applies them to the
    /// rows afterward.
    pub fn restricted(&self, declared: Declared) -> Self {
        let inner = match self.full.restriction() {
            Some(_) => panic!("a restricted table cannot be restricted again"),
            None => self.full.0.clone(),
        };
        Self {
            full: Handle(Arc::new(Restricted::new(inner, declared))),
            store: self.store.clone(),
            path: self.path.clone(),
            size: self.size,
            scan_options: self.scan_options.clone(),
            decode: self.decode,
            min_partition_bytes: self.min_partition_bytes,
            partitions: self.partitions,
            index: self.index.clone(),
        }
    }
}

#[async_trait]
impl TableProvider for OxbowTable {
    fn schema(&self) -> SchemaRef {
        self.full.schema().clone()
    }

    fn table_type(&self) -> TableType {
        TableType::Base
    }

    fn supports_filters_pushdown(&self, filters: &[&Expr]) -> Result<Vec<TableProviderFilterPushDown>> {
        Ok(filters.iter().map(|f| if narrows(f) { TableProviderFilterPushDown::Inexact } else { TableProviderFilterPushDown::Unsupported }).collect())
    }

    async fn scan(&self, state: &dyn Session, projection: Option<&[usize]>, filters: &[Expr], limit: Option<usize>) -> Result<Arc<dyn ExecutionPlan>> {
        let full = self.full.schema();
        let output: SchemaRef = match projection {
            Some(p) => Arc::new(full.project(p)?),
            None => full.clone(),
        };
        // A restricted table plans its declaration, and the filters only
        // apply to its rows.
        let loci = match self.full.restriction() {
            Some(_) => None,
            None => locus_predicate(filters).loci_in(self.full.0.as_ref()),
        };
        if loci.as_ref().is_some_and(|l| l.is_empty()) {
            return Ok(Arc::new(EmptyExec::new(output)));
        }
        // The shared planner splits the scan by the index, or falls back
        // for a table that cannot split itself. A region the table cannot
        // read by locus is read whole: DataFusion applies the filters.
        let query = match loci {
            Some(set) => Query::Region(set),
            None => Query::All,
        };
        let n = self.partitions.unwrap_or_else(|| state.config().target_partitions());
        let plan_options = PlanOptions { n, min_partition_bytes: self.min_partition_bytes, exact: false };
        let main = oxbow_io::Location::new(self.store.clone(), self.path.clone());
        let planned = oxbow_io::drive::plan(&main, self.size, self.full.0.as_ref(), &query, &plan_options, &self.index).await.map_err(crate::fetch::io_error)?;
        let work: Vec<Vec<Part>> = planned.into_iter().map(|p| p.parts).filter(|p| !p.is_empty()).collect();
        if work.is_empty() {
            return Ok(Arc::new(EmptyExec::new(output)));
        }
        // The claim of a part reads `start`, so the scans build it even
        // when the query does not ask for it.
        let mut columns: Vec<String> = output.fields().iter().map(|f| f.name().clone()).collect();
        if full.field_with_name("start").is_ok() && !columns.iter().any(|c| c == "start") {
            columns.push("start".into());
        }
        // Each scan also stops at the limit, so that a small one makes
        // small steps; the task's counter carries it across parts.
        let mut scan_options = ScanOptions { limit, ..self.scan_options.clone() };
        let built: Vec<String> = match projection {
            None => full.fields().iter().map(|f| f.name().clone()).collect(),
            Some(_) => {
                scan_options.columns = Some(columns.clone());
                columns
            }
        };
        let indices = output.fields().iter().map(|f| built.iter().position(|c| c == f.name()).ok_or_else(|| DataFusionError::Internal(format!("no column {}", f.name())))).collect::<Result<Vec<_>>>()?;
        Ok(Arc::new(OxbowExec::new(self.full.clone(), output, indices, work, self.store.clone(), self.path.clone(), self.size, scan_options, self.decode, limit)))
    }
}

/// The scan of an [`OxbowTable`]: one output partition per list of work.
#[derive(Debug)]
pub struct OxbowExec {
    table: Handle,
    schema: SchemaRef,
    indices: Vec<usize>,
    work: Vec<Vec<Part>>,
    store: Arc<dyn ObjectStore>,
    path: Path,
    size: u64,
    scan_options: ScanOptions,
    decode: Decode,
    limit: Option<usize>,
    properties: Arc<PlanProperties>,
}

impl OxbowExec {
    #[allow(clippy::too_many_arguments)]
    fn new(table: Handle, schema: SchemaRef, indices: Vec<usize>, work: Vec<Vec<Part>>, store: Arc<dyn ObjectStore>, path: Path, size: u64, scan_options: ScanOptions, decode: Decode, limit: Option<usize>) -> Self {
        let properties = PlanProperties::new(EquivalenceProperties::new(schema.clone()), Partitioning::UnknownPartitioning(work.len()), EmissionType::Incremental, Boundedness::Bounded);
        Self { table, schema, indices, work, store, path, size, scan_options, decode, limit, properties: Arc::new(properties) }
    }

    /// What each output partition reads: `chrom:start-end` for a locus,
    /// `*` for the unplaced records, `bytes start-end` for a run of whole
    /// records, `all` for a whole scan.
    pub fn parts(&self) -> Vec<Vec<String>> {
        self.work
            .iter()
            .map(|w| {
                w.iter()
                    .map(|w| match w {
                        Part::Locus { chrom, start, end, .. } => format!("{chrom}:{start}-{end}"),
                        Part::Unplaced => "*".into(),
                        Part::Records { start, end } if *end == u64::MAX => format!("bytes {start}-"),
                        Part::Records { start, end } => format!("bytes {start}-{end}"),
                        Part::All => "all".into(),
                    })
                    .collect()
            })
            .collect()
    }
}

impl DisplayAs for OxbowExec {
    fn fmt_as(&self, t: DisplayFormatType, f: &mut fmt::Formatter) -> fmt::Result {
        match t {
            DisplayFormatType::Default | DisplayFormatType::Verbose => {
                write!(f, "OxbowExec: path={}, partitions={}, parts={}", self.path, self.work.len(), self.work.iter().map(Vec::len).sum::<usize>())?;
                if let Some(l) = self.limit {
                    write!(f, ", limit={l}")?;
                }
                Ok(())
            }
            DisplayFormatType::TreeRender => write!(f, "path={}", self.path),
        }
    }
}

impl ExecutionPlan for OxbowExec {
    fn name(&self) -> &'static str {
        "OxbowExec"
    }

    fn properties(&self) -> &Arc<PlanProperties> {
        &self.properties
    }

    fn children(&self) -> Vec<&Arc<dyn ExecutionPlan>> {
        vec![]
    }

    fn apply_expressions(&self, _f: &mut dyn FnMut(&Arc<dyn PhysicalExpr>) -> Result<TreeNodeRecursion>) -> Result<TreeNodeRecursion> {
        Ok(TreeNodeRecursion::Continue)
    }

    fn replace_children(self: Arc<Self>, _: Vec<Arc<dyn ExecutionPlan>>, _: ReplaceChildrenOptions) -> Result<Arc<dyn ExecutionPlan>> {
        Ok(self)
    }

    fn with_new_children(self: Arc<Self>, children: Vec<Arc<dyn ExecutionPlan>>) -> Result<Arc<dyn ExecutionPlan>> {
        self.replace_children(children, ReplaceChildrenOptions::new(ChildrenPropertiesMode::Recompute))
    }

    fn execute(&self, partition: usize, _context: Arc<TaskContext>) -> Result<SendableRecordBatchStream> {
        let work = self.work.get(partition).cloned().ok_or_else(|| DataFusionError::Internal(format!("OxbowExec has no partition {partition}")))?;
        let mut builder = RecordBatchReceiverStreamBuilder::new(self.schema.clone(), 2);
        let tx = builder.tx();
        let reader = Reader {
            table: self.table.clone(),
            schema: self.schema.clone(),
            indices: self.indices.clone(),
            store: self.store.clone(),
            path: self.path.clone(),
            size: self.size,
            scan_options: self.scan_options.clone(),
            decode: self.decode,
        };
        let limit = self.limit;
        builder.spawn(async move {
            let mut left = limit.unwrap_or(usize::MAX);
            if left > 0 {
                let scan = reader.open(work)?;
                reader.drive(scan, &tx, &mut left).await?;
            }
            Ok(())
        });
        Ok(builder.build())
    }
}

/// What a partition's task needs to scan and fetch.
struct Reader {
    table: Handle,
    schema: SchemaRef,
    indices: Vec<usize>,
    store: Arc<dyn ObjectStore>,
    path: Path,
    size: u64,
    scan_options: ScanOptions,
    decode: Decode,
}

impl Reader {
    fn open(&self, parts: Vec<Part>) -> Result<Box<dyn Scan>> {
        let opts = self.scan_options.limited();
        let scan = scan_partition(&*self.table.0, &Partition { parts, bytes: 0 }, &opts).map_err(core_error)?;
        Ok(oxbow::adapt::with_limit(scan, opts.limit))
    }

    /// The batch with the query's columns. A query that asks for no column
    /// (`count(*)`) still gets the row count.
    fn project(&self, b: RecordBatch) -> Result<RecordBatch> {
        if self.indices.is_empty() {
            let opts = RecordBatchOptions::new().with_row_count(Some(b.num_rows()));
            return Ok(RecordBatch::try_new_with_options(self.schema.clone(), vec![], &opts)?);
        }
        Ok(b.project(&self.indices)?.with_schema(self.schema.clone())?)
    }

    /// Run one scan to the end, sending its batches. Returns false when the
    /// consumer has gone or the limit is reached.
    async fn drive(&self, mut scan: Box<dyn Scan>, tx: &tokio::sync::mpsc::Sender<Result<RecordBatch>>, left: &mut usize) -> Result<bool> {
        loop {
            let step = match self.decode {
                Decode::Inline => scan.step(),
                Decode::Blocking => {
                    let (s, step) = tokio::task::spawn_blocking(move || {
                        let step = scan.step();
                        (scan, step)
                    })
                    .await
                    .map_err(|e| DataFusionError::External(Box::new(e)))?;
                    scan = s;
                    step
                }
            };
            let step = step.map_err(core_error)?;
            for b in scan.take() {
                let b = self.project(b)?;
                let b = if b.num_rows() > *left { b.slice(0, *left) } else { b };
                *left -= b.num_rows();
                if tx.send(Ok(b)).await.is_err() {
                    return Ok(false);
                }
                if *left == 0 {
                    return Ok(false);
                }
            }
            match step {
                Step::Done => return Ok(true),
                Step::Need(ranges) => {
                    let main = oxbow_io::Location::new(self.store.clone(), self.path.clone());
                    oxbow_io::drive::fill(&main, self.size, scan.as_mut(), &ranges).await.map_err(crate::fetch::io_error)?;
                }
            }
        }
    }
}

/// Open the file at `main` as `format` through the open protocol.
pub async fn open_file(format: &dyn Format, main: &Location, companion: impl Fn(Role) -> Companion) -> Result<Arc<dyn Opened>> {
    oxbow_io::drive::open(main, format, companion).await.map_err(crate::fetch::io_error)
}

/// The companion found beside `main` by the names `format` derives from
/// its path, in the same store; none for a path that gives no names (the
/// whole URL of an HTTP store, say).
pub fn beside(main: &Location, format: &dyn Format, role: Role) -> Companion {
    let Some(spec) = format.companions().iter().find(|c| c.role == role) else { return Companion::Off };
    Companion::Candidates(oxbow::open::candidates(main.path.as_ref(), spec).into_iter().map(|p| Location::new(main.store.clone(), p)).collect())
}
