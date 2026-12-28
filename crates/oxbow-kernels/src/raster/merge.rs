//! Merging bins into runs: adjacent bins of one zone whose
//! statistics are all equal become one row, and with `drop_gaps` the bins
//! whose statistics are all 0 or null are dropped first. The input is a run
//! form result, in order; the merge reads it batch by batch and carries the
//! open run across batches.

use arrow_cmp::{make_comparator, DynComparator};
use arrow_schema::SortOptions;

use super::*;

/// A merge of a run-form result. Push batches in the result's order, poll
/// after each push, then call `finish` and poll again.
pub struct Merge {
    drop_gaps: bool,
    input: SchemaRef,
    output: SchemaRef,
    /// Input column positions: `chrom`, `start`, `end`, `zone_id` (if any),
    /// and the statistic columns, in input order.
    chrom: usize,
    start: usize,
    end: usize,
    zone_id: Option<usize>,
    stats: Vec<usize>,
    /// The output's columns, as positions in the input.
    out_cols: Vec<usize>,
    /// The batches that closed or open runs still point into.
    batches: Vec<RecordBatch>,
    /// Closed runs not yet emitted: (batch, row, end).
    closed: Vec<(usize, usize, i64)>,
    /// The open run: (batch, row, end).
    open: Option<(usize, usize, i64)>,
    ready: Vec<RecordBatch>,
    finished: bool,
}

impl Merge {
    /// A merge of results with schema `input`. The input must be in run
    /// form: `chrom`, `start` and `end`, with `zone_id` and `bin` when the
    /// grid had them, then the statistic columns. `bin` is left out of the
    /// output, since a merged row spans several bins.
    pub fn new(input: SchemaRef, drop_gaps: bool) -> Result<Merge> {
        let idx = |n: &str| input.index_of(n).map_err(|_| Error::InvalidInput(format!("merge takes a run-form result, with chrom, start and end; the input has no column {n:?}")));
        let (chrom, start, end) = (idx("chrom")?, idx("start")?, idx("end")?);
        let zone_id = input.index_of("zone_id").ok();
        let bin = input.index_of("bin").ok();
        for f in input.fields() {
            let zone_form = matches!(f.name().as_str(), "starts" | "ends" | "bin_size" | "reversed")
                || matches!(f.data_type(), DataType::List(_) | DataType::LargeList(_) | DataType::FixedSizeList(_, _));
            if zone_form {
                return Err(Error::InvalidInput(format!("merge takes a run-form result, one row per bin; the column {:?} is zone form: use a grid in run form", f.name())));
            }
        }
        for (name, i) in [("start", start), ("end", end)] {
            if input.field(i).data_type() != &DataType::Int64 {
                return Err(Error::InvalidInput(format!("{name} must be Int64, not {}", input.field(i).data_type())));
            }
        }
        let keys = [Some(chrom), Some(start), Some(end), zone_id, bin];
        let stats: Vec<usize> = (0..input.fields().len()).filter(|i| !keys.contains(&Some(*i))).collect();
        let out_cols: Vec<usize> = (0..input.fields().len()).filter(|&i| Some(i) != bin).collect();
        let output = Arc::new(Schema::new(input.project(&out_cols)?.fields));
        Ok(Merge { drop_gaps, input, output, chrom, start, end, zone_id, stats, out_cols, batches: Vec::new(), closed: Vec::new(), open: None, ready: Vec::new(), finished: false })
    }

    /// The schema of every output batch: the input's, without `bin`,
    /// and like every result it has no table metadata.
    pub fn output_schema(&self) -> SchemaRef {
        self.output.clone()
    }

    /// Takes a batch of the result, in order.
    pub fn push(&mut self, batch: &RecordBatch) -> Result<()> {
        if self.finished {
            return Err(Error::InvalidInput("a batch was pushed after finish".into()));
        }
        if batch.schema().fields() != self.input.fields() {
            return Err(Error::InvalidInput("a pushed batch's columns differ from the merge's input schema".into()));
        }
        if batch.num_rows() == 0 {
            return Ok(());
        }
        let b = self.batches.len();
        self.batches.push(batch.clone());
        let starts = batch.column(self.start).as_primitive::<Int64Type>();
        let ends = batch.column(self.end).as_primitive::<Int64Type>();
        let gap = if self.drop_gaps { Some(gaps(batch, &self.stats)?) } else { None };
        // Comparators of this batch's rows against the open run's batch,
        // and against this batch, made once.
        let mut cmp_open: Option<(usize, Vec<DynComparator>)> = None;
        let same = self.comparators(batch, batch)?;
        for r in 0..batch.num_rows() {
            if gap.as_ref().is_some_and(|g| g[r]) {
                if let Some(o) = self.open.take() {
                    self.closed.push(o);
                }
                continue;
            }
            let (s, e) = (starts.value(r), ends.value(r));
            let joins = match self.open {
                Some((ob, or, oe)) if oe == s => {
                    let cmps: &Vec<DynComparator> = if ob == b {
                        &same
                    } else {
                        if cmp_open.as_ref().is_none_or(|(k, _)| *k != ob) {
                            cmp_open = Some((ob, self.comparators(&self.batches[ob], batch)?));
                        }
                        &cmp_open.as_ref().expect("made above").1
                    };
                    cmps.iter().all(|c| c(or, r).is_eq())
                }
                _ => false,
            };
            if joins {
                if let Some(o) = self.open.as_mut() {
                    o.2 = e;
                }
            } else {
                if let Some(o) = self.open.take() {
                    self.closed.push(o);
                }
                self.open = Some((b, r, e));
            }
        }
        self.flush()
    }

    /// Comparators of `left`'s rows against `right`'s, over the columns that
    /// must be equal for two touching bins to join: `chrom`, `zone_id` when
    /// present, and every statistic.
    fn comparators(&self, left: &RecordBatch, right: &RecordBatch) -> Result<Vec<DynComparator>> {
        let opts = SortOptions::default();
        let mut cols = vec![self.chrom];
        cols.extend(self.zone_id);
        cols.extend(&self.stats);
        cols.iter().map(|&c| Ok(make_comparator(left.column(c), right.column(c), opts)?)).collect()
    }

    /// Emits the closed runs, and drops the batches that no run points into.
    fn flush(&mut self) -> Result<()> {
        if self.closed.is_empty() {
            return Ok(());
        }
        let runs = std::mem::take(&mut self.closed);
        let batches: Vec<&RecordBatch> = self.batches.iter().collect();
        let indices: Vec<(usize, usize)> = runs.iter().map(|&(b, r, _)| (b, r)).collect();
        let picked = arrow_select::interleave::interleave_record_batch(&batches, &indices)?;
        let mut columns: Vec<ArrayRef> = Vec::with_capacity(self.out_cols.len());
        for &c in &self.out_cols {
            if c == self.end {
                columns.push(Arc::new(Int64Array::from(runs.iter().map(|r| r.2).collect::<Vec<_>>())));
            } else {
                columns.push(picked.column(c).clone());
            }
        }
        self.ready.push(RecordBatch::try_new(self.output.clone(), columns)?);
        // Only the open run's batch is still needed.
        match self.open {
            Some((ob, or, oe)) => {
                let kept = self.batches.swap_remove(ob);
                self.batches.clear();
                self.batches.push(kept);
                self.open = Some((0, or, oe));
            }
            None => self.batches.clear(),
        }
        Ok(())
    }

    /// A batch of merged runs, when one is ready.
    pub fn poll(&mut self) -> Option<RecordBatch> {
        if self.ready.is_empty() { None } else { Some(self.ready.remove(0)) }
    }

    /// The input is complete: closes the open run.
    pub fn finish(&mut self) -> Result<()> {
        if self.finished {
            return Ok(());
        }
        self.finished = true;
        if let Some(o) = self.open.take() {
            self.closed.push(o);
        }
        self.flush()
    }
}

/// Whether each row of `batch` is a gap: every statistic, every field of a
/// struct included, is 0 or null.
fn gaps(batch: &RecordBatch, stats: &[usize]) -> Result<Vec<bool>> {
    let mut out = vec![true; batch.num_rows()];
    for &c in stats {
        empty_rows(batch.column(c), &mut out)?;
    }
    Ok(out)
}

/// Clears `out[i]` where row `i` of `a` is neither 0 nor null.
fn empty_rows(a: &ArrayRef, out: &mut [bool]) -> Result<()> {
    macro_rules! zero {
        ($t:ty) => {{
            let p = a.as_primitive::<$t>();
            for (i, o) in out.iter_mut().enumerate() {
                if *o && p.is_valid(i) && p.value(i) != <<$t as arrow_array::ArrowPrimitiveType>::Native as Default>::default() {
                    *o = false;
                }
            }
        }};
    }
    match a.data_type() {
        DataType::Struct(_) => {
            // A null struct row is empty; otherwise every field must be.
            let s = a.as_struct();
            let mut inner = out.to_vec();
            for f in s.columns() {
                empty_rows(f, &mut inner)?;
            }
            for (i, o) in out.iter_mut().enumerate() {
                *o = *o && (s.is_null(i) || inner[i]);
            }
        }
        DataType::Int8 => zero!(Int8Type),
        DataType::Int16 => zero!(Int16Type),
        DataType::Int32 => zero!(Int32Type),
        DataType::Int64 => zero!(Int64Type),
        DataType::UInt8 => zero!(UInt8Type),
        DataType::UInt16 => zero!(UInt16Type),
        DataType::UInt32 => zero!(UInt32Type),
        DataType::UInt64 => zero!(UInt64Type),
        DataType::Float32 => zero!(Float32Type),
        DataType::Float64 => zero!(Float64Type),
        DataType::Boolean => {
            let b = a.as_boolean();
            for (i, o) in out.iter_mut().enumerate() {
                if *o && b.is_valid(i) && b.value(i) {
                    *o = false;
                }
            }
        }
        _ => {
            // A column of another type is empty only where it is null.
            for (i, o) in out.iter_mut().enumerate() {
                if *o && a.is_valid(i) {
                    *o = false;
                }
            }
        }
    }
    Ok(())
}
