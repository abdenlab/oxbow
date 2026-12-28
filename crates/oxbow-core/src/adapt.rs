//! Scan adapters: scans that wrap another and reshape its batches as they
//! come out. They project columns, label positions 1-based, and narrow
//! positions to `Int32`. Every table's `scan` and every host's
//! [`scan_table`] build on them.

use std::sync::Arc;

use arrow_array::RecordBatch;
use arrow_schema::{Field, Schema, SchemaRef};

use crate::options::{Region, Table};
use crate::scan::{PositionType, Scan, ScanOptions, Step};
use crate::{Error, Result};

/// Every top-level column that a format's schema defines as a start, an end or
/// a single position, across all formats. Only these are narrowed to
/// `Int32`. A column the source or the caller named is never touched,
/// whatever its name.
const DEFINED_POSITIONS: &[&str] = &["start", "end", "pos", "mate_start", "thick_start", "thick_end"];

fn position_columns(schema: &Schema, positions: &[&str]) -> Vec<usize> {
    schema
        .fields()
        .iter()
        .enumerate()
        .filter(|(_, f)| positions.contains(&f.name().as_str()) && matches!(f.data_type(), arrow_schema::DataType::Int32 | arrow_schema::DataType::Int64))
        .map(|(i, _)| i)
        .collect()
}

pub(crate) fn one_based_schema(schema: &Schema, positions: &[&str]) -> Schema {
    let positions = position_columns(schema, positions);
    let fields: Vec<Field> = schema
        .fields()
        .iter()
        .enumerate()
        .map(|(i, f)| {
            let f = f.as_ref().clone();
            if positions.contains(&i) {
                let mut metadata = f.metadata().clone();
                metadata.insert("composeq:base".to_string(), "1".to_string());
                f.with_metadata(metadata)
            } else {
                f
            }
        })
        .collect();
    Schema::new(fields).with_metadata(schema.metadata().clone())
}

/// A scan of a table as the scan options ask: what every host calls, so
/// that options which reshape the output (the position type, the limit)
/// apply to every format alike.
pub fn scan_table(table: &dyn Table, region: &Region, opts: &ScanOptions) -> Result<Box<dyn Scan>> {
    let opts = opts.limited();
    Ok(shape(table.scan(region, &opts)?, &opts))
}

/// A scan made other than through [`scan_table`] (a partition's, CRAM's
/// with reference bases), shaped as `opts` asks: positions in the type
/// asked for, and no more rows than the limit. Build the scan with
/// [`ScanOptions::limited`] options, so that a small limit also makes
/// small steps.
pub fn shape(scan: Box<dyn Scan>, opts: &ScanOptions) -> Box<dyn Scan> {
    with_limit(with_positions(scan, opts), opts.limit)
}

/// A scan that stops once it has produced `limit` rows, cutting the batch
/// that reaches it.
pub fn with_limit(scan: Box<dyn Scan>, limit: Option<usize>) -> Box<dyn Scan> {
    match limit {
        None => scan,
        Some(left) => Box::new(Limited { inner: scan, left, ready: Vec::new() }),
    }
}

struct Limited {
    inner: Box<dyn Scan>,
    /// The rows still to produce.
    left: usize,
    ready: Vec<RecordBatch>,
}

impl Scan for Limited {
    fn schema(&self) -> &SchemaRef {
        self.inner.schema()
    }
    // The batches a step produced are counted as it returns, so that the
    // step that reaches the limit reports `Done` and nothing more is
    // fetched.
    fn step(&mut self) -> Result<Step> {
        if self.left == 0 {
            return Ok(Step::Done);
        }
        let step = self.inner.step()?;
        for b in self.inner.take() {
            if self.left == 0 {
                break;
            }
            let b = if b.num_rows() > self.left { b.slice(0, self.left) } else { b };
            self.left -= b.num_rows();
            self.ready.push(b);
        }
        Ok(if self.left == 0 { Step::Done } else { step })
    }
    fn add(&mut self, offset: u64, bytes: Vec<u8>) {
        self.inner.add(offset, bytes)
    }
    fn take(&mut self) -> Vec<RecordBatch> {
        std::mem::take(&mut self.ready)
    }
}

/// A scan with its position columns in the type `opts` asks for: for scans
/// made other than through [`scan_table`], such as CRAM's with reference
/// bases.
pub fn with_positions(scan: Box<dyn Scan>, opts: &ScanOptions) -> Box<dyn Scan> {
    match opts.positions {
        PositionType::Int64 => scan,
        PositionType::Int32 => Box::new(Int32Positions::new(scan)),
    }
}

/// A scan whose `Int64` position columns come out as `Int32`.
struct Int32Positions {
    inner: Box<dyn Scan>,
    schema: SchemaRef,
    columns: Vec<usize>,
    ready: Vec<RecordBatch>,
}

impl Int32Positions {
    fn new(inner: Box<dyn Scan>) -> Self {
        let s = inner.schema();
        let columns: Vec<usize> = s
            .fields()
            .iter()
            .enumerate()
            .filter(|(_, f)| DEFINED_POSITIONS.contains(&f.name().as_str()) && f.data_type() == &arrow_schema::DataType::Int64)
            .map(|(i, _)| i)
            .collect();
        let fields: Vec<Field> = s
            .fields()
            .iter()
            .enumerate()
            .map(|(i, f)| if columns.contains(&i) { f.as_ref().clone().with_data_type(arrow_schema::DataType::Int32) } else { f.as_ref().clone() })
            .collect();
        let schema = Arc::new(Schema::new(fields).with_metadata(s.metadata().clone()));
        Self { inner, schema, columns, ready: Vec::new() }
    }

    fn narrow(&self, b: RecordBatch) -> Result<RecordBatch> {
        use arrow_array::cast::AsArray;
        use arrow_array::types::{Int32Type, Int64Type};
        let mut columns = b.columns().to_vec();
        for &i in &self.columns {
            let a = columns[i].as_primitive::<Int64Type>().try_unary::<_, Int32Type, _>(|v| {
                i32::try_from(v).map_err(|_| arrow_schema::ArrowError::InvalidArgumentError(format!("position {v} does not fit Int32; read with Int64 positions")))
            })?;
            columns[i] = Arc::new(a);
        }
        Ok(RecordBatch::try_new_with_options(self.schema.clone(), columns, &arrow_array::RecordBatchOptions::new().with_row_count(Some(b.num_rows())))?)
    }
}

impl Scan for Int32Positions {
    fn schema(&self) -> &SchemaRef {
        &self.schema
    }
    // Batches are narrowed as they are produced, so that a position that
    // does not fit is an error from `step`, not a panic in `take`.
    fn step(&mut self) -> Result<Step> {
        let step = self.inner.step()?;
        for b in self.inner.take() {
            let b = self.narrow(b)?;
            self.ready.push(b);
        }
        Ok(step)
    }
    fn add(&mut self, offset: u64, bytes: Vec<u8>) {
        self.inner.add(offset, bytes)
    }
    fn take(&mut self) -> Vec<RecordBatch> {
        std::mem::take(&mut self.ready)
    }
}

/// The scan with the named position columns one greater and labeled
/// 1-based. The caller names the columns that its
/// schema defines as positions.
pub(crate) fn one_based(scan: Box<dyn Scan>, positions: &[&str]) -> Box<dyn Scan> {
    let schema = Arc::new(one_based_schema(scan.schema(), positions));
    let columns = position_columns(scan.schema(), positions);
    Box::new(OneBasedScan { inner: scan, schema, columns })
}

/// A scan whose position columns come out 1-based.
struct OneBasedScan {
    inner: Box<dyn Scan>,
    schema: SchemaRef,
    columns: Vec<usize>,
}

impl Scan for OneBasedScan {
    fn schema(&self) -> &SchemaRef {
        &self.schema
    }
    fn step(&mut self) -> Result<Step> {
        self.inner.step()
    }
    fn add(&mut self, offset: u64, bytes: Vec<u8>) {
        self.inner.add(offset, bytes)
    }
    fn take(&mut self) -> Vec<RecordBatch> {
        self.inner
            .take()
            .into_iter()
            .map(|b| {
                let mut columns = b.columns().to_vec();
                for &i in &self.columns {
                    columns[i] = plus_one(&columns[i]);
                }
                // The row count is given for a batch of no columns.
                let rows = arrow_array::RecordBatchOptions::new().with_row_count(Some(b.num_rows()));
                RecordBatch::try_new_with_options(self.schema.clone(), columns, &rows).expect("same columns, relabeled")
            })
            .collect()
    }
}

fn plus_one(a: &arrow_array::ArrayRef) -> arrow_array::ArrayRef {
    use arrow_array::cast::AsArray;
    use arrow_array::types::{Int32Type, Int64Type};
    match a.data_type() {
        arrow_schema::DataType::Int64 => Arc::new(a.as_primitive::<Int64Type>().unary::<_, Int64Type>(|v| v + 1)),
        arrow_schema::DataType::Int32 => Arc::new(a.as_primitive::<Int32Type>().unary::<_, Int32Type>(|v| v + 1)),
        _ => unreachable!("only integer position columns are selected"),
    }
}

/// The projected schema for `columns`: those fields of `full`, in the
/// order asked; an unknown or repeated name is an error.
pub fn project_schema(full: &Schema, columns: &[String]) -> Result<(SchemaRef, Vec<usize>)> {
    let mut indices = Vec::with_capacity(columns.len());
    let mut fields: Vec<Field> = Vec::with_capacity(columns.len());
    for c in columns {
        let i = full.index_of(c).map_err(|_| Error::InvalidInput(format!("no column {c:?} to project")))?;
        if indices.contains(&i) {
            return Err(Error::InvalidInput(format!("column {c:?} is projected twice")));
        }
        indices.push(i);
        fields.push(full.field(i).clone());
    }
    // A projection keeps the schema's metadata, its identity included.
    Ok((Arc::new(Schema::new(fields).with_metadata(full.metadata().clone())), indices))
}

/// A scan whose batches are projected to `columns` as they come out, for
/// tables whose builders do not skip the work themselves.
pub struct ProjectedScan {
    inner: Box<dyn Scan>,
    schema: SchemaRef,
    indices: Vec<usize>,
}

impl ProjectedScan {
    pub fn new(inner: Box<dyn Scan>, schema: SchemaRef, indices: Vec<usize>) -> Self {
        Self { inner, schema, indices }
    }
}

impl Scan for ProjectedScan {
    fn schema(&self) -> &SchemaRef {
        &self.schema
    }
    fn step(&mut self) -> Result<Step> {
        self.inner.step()
    }
    fn add(&mut self, offset: u64, bytes: Vec<u8>) {
        self.inner.add(offset, bytes)
    }
    fn take(&mut self) -> Vec<RecordBatch> {
        self.inner.take().into_iter().map(|b| b.project(&self.indices).expect("projection indices are valid")).collect()
    }
}

/// Wrap a scan in the projection `columns` asks for, if any.
pub fn maybe_project(scan: Box<dyn Scan>, full: &Schema, columns: &Option<Vec<String>>) -> Result<Box<dyn Scan>> {
    match columns {
        None => Ok(scan),
        Some(cols) => {
            let (schema, indices) = project_schema(full, cols)?;
            Ok(Box::new(ProjectedScan::new(scan, schema, indices)))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A scan that has one batch ready.
    struct OneBatch(Option<RecordBatch>);
    impl Scan for OneBatch {
        fn schema(&self) -> &SchemaRef {
            unreachable!()
        }
        fn step(&mut self) -> Result<Step> {
            Ok(Step::Done)
        }
        fn add(&mut self, _: u64, _: Vec<u8>) {}
        fn take(&mut self) -> Vec<RecordBatch> {
            self.0.take().into_iter().collect()
        }
    }

    #[test]
    fn int32_positions_narrow_or_fail() {
        use arrow_array::{Int64Array, StringArray};
        let schema = Arc::new(Schema::new(vec![
            Field::new("chrom", arrow_schema::DataType::Utf8, false),
            Field::new("start", arrow_schema::DataType::Int64, false),
            Field::new("end", arrow_schema::DataType::Int64, false),
            Field::new("count", arrow_schema::DataType::Int64, false),
        ]));
        let batch = |end: i64| {
            RecordBatch::try_new(schema.clone(), vec![
                Arc::new(StringArray::from(vec!["c"])),
                Arc::new(Int64Array::from(vec![5])),
                Arc::new(Int64Array::from(vec![end])),
                Arc::new(Int64Array::from(vec![7])),
            ])
            .unwrap()
        };
        let mut ok = Int32Positions { inner: Box::new(OneBatch(Some(batch(10)))), schema: schema.clone(), columns: vec![], ready: vec![] };
        // Built by hand around a scan without a schema: choose the columns as `new` would.
        ok.columns = vec![1, 2];
        ok.schema = Arc::new(Schema::new(vec![
            schema.field(0).clone(),
            schema.field(1).clone().with_data_type(arrow_schema::DataType::Int32),
            schema.field(2).clone().with_data_type(arrow_schema::DataType::Int32),
            schema.field(3).clone(),
        ]));
        ok.step().unwrap();
        let out = ok.take().remove(0);
        assert_eq!(out.column(1).data_type(), &arrow_schema::DataType::Int32);
        assert_eq!(out.column(3).data_type(), &arrow_schema::DataType::Int64, "a count is not a position");
        let mut big = Int32Positions { inner: Box::new(OneBatch(Some(batch(1 << 40)))), schema: ok.schema.clone(), columns: vec![1, 2], ready: vec![] };
        assert!(big.step().is_err(), "a position past Int32 is an error, not wrapped");
        assert!(DEFINED_POSITIONS.contains(&"thick_end") && !DEFINED_POSITIONS.contains(&"block_starts"));
    }
}
