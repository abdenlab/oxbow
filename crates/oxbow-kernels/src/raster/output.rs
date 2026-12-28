//! Output columns and the assembly of the output batch.

use super::*;

/// What one output leaf holds, per cell.
pub(super) enum Leaf {
    Int(Vec<Option<i64>>),
    Float(Vec<Option<f64>>),
    /// A member aggregate, which has a value in every cell.
    Ints(Vec<i64>),
    Floats(Vec<f64>),
    /// (column, row) of the input to gather per cell; `None` is null.
    Gather(Vec<Option<(usize, u64)>>),
}

pub(super) struct OutColumn {
    pub(super) name: String,
    pub(super) leaf: Leaf,
    /// A gathered leaf's column, whose type and metadata it keeps.
    pub(super) source: Option<usize>,
}

/// A struct of leaves (several value columns), or a single leaf.
pub(super) enum OutTop {
    Leaf(OutColumn),
    Struct { name: String, fields: Vec<OutColumn> },
}

impl OutColumn {
    pub(super) fn new_int(name: &str) -> Self {
        Self { name: name.to_string(), leaf: Leaf::Int(Vec::new()), source: None }
    }
    pub(super) fn new_float(name: &str) -> Self {
        Self { name: name.to_string(), leaf: Leaf::Float(Vec::new()), source: None }
    }
    pub(super) fn new_ints(name: &str) -> Self {
        Self { name: name.to_string(), leaf: Leaf::Ints(Vec::new()), source: None }
    }
    pub(super) fn new_floats(name: &str) -> Self {
        Self { name: name.to_string(), leaf: Leaf::Floats(Vec::new()), source: None }
    }
    /// `n` more cells of a member aggregate, each 0, to be filled in.
    pub(super) fn grow_ints(&mut self, n: usize) -> &mut [i64] {
        let Leaf::Ints(v) = &mut self.leaf else { unreachable!() };
        let len = v.len();
        v.resize(len + n, 0);
        &mut v[len..]
    }
    pub(super) fn grow_floats(&mut self, n: usize) -> &mut [f64] {
        let Leaf::Floats(v) = &mut self.leaf else { unreachable!() };
        let len = v.len();
        v.resize(len + n, 0.0);
        &mut v[len..]
    }
    pub(super) fn push(&mut self, x: Option<f64>) {
        match &mut self.leaf {
            Leaf::Int(v) => v.push(x.map(|x| x as i64)),
            Leaf::Float(v) => v.push(x),
            _ => unreachable!(),
        }
    }
    pub(super) fn len(&self) -> usize {
        match &self.leaf {
            Leaf::Int(v) => v.len(),
            Leaf::Float(v) => v.len(),
            Leaf::Ints(v) => v.len(),
            Leaf::Floats(v) => v.len(),
            Leaf::Gather(v) => v.len(),
        }
    }
    /// Reverse the values pushed since `from` (an oriented `-` row).
    pub(super) fn reverse_from(&mut self, from: usize) {
        match &mut self.leaf {
            Leaf::Int(v) => v[from..].reverse(),
            Leaf::Float(v) => v[from..].reverse(),
            Leaf::Ints(v) => v[from..].reverse(),
            Leaf::Floats(v) => v[from..].reverse(),
            Leaf::Gather(v) => v[from..].reverse(),
        }
    }
    pub(super) fn push_row(&mut self, r: Option<(usize, u64)>) {
        match &mut self.leaf {
            Leaf::Gather(rows) => rows.push(r),
            _ => unreachable!(),
        }
    }
    /// The leaf's output field. A gathered leaf keeps its input field's
    /// type and metadata, but not a fill, which need not describe the
    /// output's empty bins.
    pub(super) fn field(&self, input: &Schema) -> Field {
        match &self.leaf {
            Leaf::Int(_) | Leaf::Ints(_) => Field::new(&self.name, DataType::Int64, true),
            Leaf::Float(_) | Leaf::Floats(_) => Field::new(&self.name, DataType::Float64, true),
            Leaf::Gather(_) => {
                let f = input.field(self.source.expect("a gathered leaf names its column"));
                let mut meta = f.metadata().clone();
                meta.remove("composeq:fill");
                meta.remove("composeq:fill_oob");
                Field::new(&self.name, f.data_type().clone(), true).with_metadata(meta)
            }
        }
    }

    pub(super) fn finish(self, input: &RecordBatch) -> Result<ArrayRef> {
        Ok(match self.leaf {
            Leaf::Int(v) => Arc::new(Int64Array::from(v)),
            Leaf::Float(v) => Arc::new(Float64Array::from(v)),
            Leaf::Ints(v) => Arc::new(Int64Array::from(v)),
            Leaf::Floats(v) => Arc::new(Float64Array::from(v)),
            Leaf::Gather(rows) => {
                let source = self.source.expect("a gathered leaf names its column");
                let idx: Vec<Option<usize>> = rows.iter().map(|r| r.map(|(c, row)| {
                    debug_assert_eq!(c, source);
                    row as usize
                })).collect();
                gather_rows(input.column(source).as_ref(), &idx)?
            }
        })
    }
}

/// Rows of `arrays` gathered in order: `(array, row)` per output row, null
/// for `None`. Built with `MutableArrayData`, which `concat` already uses,
/// rather than `take`, whose run-end path pulls all of `arrow_cmp` into the
/// wasm build.
pub(super) fn gather(arrays: &[&dyn Array], rows: &[Option<(usize, usize)>]) -> Result<ArrayRef> {
    let data: Vec<arrow_data::ArrayData> = arrays.iter().map(|a| a.to_data()).collect();
    let mut m = arrow_data::transform::MutableArrayData::new(data.iter().collect(), true, rows.len());
    let mut i = 0;
    while i < rows.len() {
        match rows[i] {
            None => {
                let mut j = i + 1;
                while j < rows.len() && rows[j].is_none() {
                    j += 1;
                }
                m.try_extend_nulls(j - i)?;
                i = j;
            }
            Some((a, r)) => {
                // A run of consecutive rows of one array is one extend.
                let mut j = i + 1;
                while j < rows.len() && rows[j] == Some((a, r + (j - i))) {
                    j += 1;
                }
                m.try_extend(a, r, r + (j - i))?;
                i = j;
            }
        }
    }
    Ok(arrow_array::make_array(m.freeze()))
}

/// One column's rows gathered by optional row index.
pub(super) fn gather_rows(a: &dyn Array, rows: &[Option<usize>]) -> Result<ArrayRef> {
    gather(&[a], &rows.iter().map(|r| r.map(|r| (0, r))).collect::<Vec<_>>())
}

pub(super) fn chrom_type() -> DataType {
    DataType::Dictionary(Box::new(DataType::Int32), Box::new(DataType::Utf8))
}

/// A contig's end, to cut members to: its length, or no bound when the
/// length is unknown.
pub(crate) fn contig_end(contig: &(String, Option<u64>)) -> i64 {
    contig.1.map_or(i64::MAX, |l| l as i64)
}

pub(super) fn chrom_array(contigs: &[(String, Option<u64>)], ids: &[usize]) -> Result<ArrayRef> {
    let names = StringArray::from(contigs.iter().map(|(n, _)| n.as_str()).collect::<Vec<_>>());
    let keys = arrow_array::Int32Array::from(ids.iter().map(|&i| i as i32).collect::<Vec<_>>());
    Ok(Arc::new(arrow_array::DictionaryArray::<Int32Type>::try_new(keys, Arc::new(names))?))
}

/// The fixed list length of zone-form output, decided by the grid alone:
/// `N` for a `bins = N` grid. `None` is the ragged form.
pub(super) fn fixed_length(cut: &Cut) -> Option<usize> {
    match cut {
        Cut::Bins(n) => Some(*n as usize),
        _ => None,
    }
}

/// A zone-form list type of `item`.
fn list_type(item: Field, fixed: Option<usize>) -> DataType {
    let item = Arc::new(item);
    match fixed {
        Some(l) => DataType::FixedSizeList(item, l as i32),
        None => DataType::LargeList(item),
    }
}

/// A list type's item field.
fn item_of(t: &DataType) -> Field {
    match t {
        DataType::FixedSizeList(f, _) | DataType::LargeList(f) => f.as_ref().clone(),
        other => unreachable!("not a zone-form list: {other}"),
    }
}

pub(super) fn list_of(values: ArrayRef, item: Field, lengths: &[usize], fixed: Option<usize>) -> Result<(DataType, ArrayRef)> {
    let item = Arc::new(item);
    Ok(match fixed {
        Some(l) => (DataType::FixedSizeList(item.clone(), l as i32), Arc::new(FixedSizeListArray::try_new(item, l as i32, values, None)?)),
        None => (DataType::LargeList(item.clone()), Arc::new(LargeListArray::try_new(item, OffsetBuffer::<i64>::from_lengths(lengths.iter().copied()), values, None)?)),
    })
}

/// Output column names must be unique: an output name given with `as` must
/// not take the name of a coordinate column (Arrow would allow it, and a
/// reader could not tell the two apart).
pub(super) fn check_unique(fields: &[Field]) -> Result<()> {
    for (i, f) in fields.iter().enumerate() {
        if fields[..i].iter().any(|g| g.name() == f.name()) {
            return Err(Error::InvalidInput(format!("two output columns are named {:?}: give the aggregate another name", f.name())));
        }
    }
    Ok(())
}

/// The output schema: the grid's layout and key
/// columns, then the statistic columns. It has no metadata of its own.
pub(super) fn schema_of(input: &Schema, grid: &Grid, tops: &[OutTop]) -> Result<SchemaRef> {
    let core = &grid.core;
    let mut fields: Vec<Field> = Vec::new();
    if grid.zone_id {
        fields.push(Field::new("zone_id", DataType::Int64, false));
    }
    // `bin` follows `zone_id`, and is a run-form column only.
    if grid.bin && matches!(grid.form, Form::Runs) {
        fields.push(Field::new("bin", DataType::Int64, false));
    }
    fields.push(Field::new("chrom", chrom_type(), false));
    fields.push(Field::new("start", DataType::Int64, false));
    fields.push(Field::new("end", DataType::Int64, false));
    match grid.form {
        Form::Runs => {
            for t in tops {
                fields.push(match t {
                    OutTop::Leaf(c) => c.field(input),
                    OutTop::Struct { name, fields: fs } => Field::new(name, DataType::Struct(Fields::from(fs.iter().map(|c| c.field(input)).collect::<Vec<_>>())), false),
                });
            }
        }
        Form::Zones { coords } => {
            let fixed = fixed_length(&core.cut);
            if core.oriented() {
                fields.push(Field::new("reversed", DataType::Boolean, false));
            }
            // The bins, described one way only.
            if coords {
                for n in ["starts", "ends"] {
                    fields.push(Field::new(n, list_type(Field::new("item", DataType::Int64, false), fixed), false));
                }
            } else if let Cut::BinSize(_) = core.cut {
                fields.push(Field::new("bin_size", DataType::Int64, false));
            }
            let listed = |c: &OutColumn| {
                let f = c.field(input);
                Field::new(f.name(), list_type(Field::new("item", f.data_type().clone(), true), fixed), false)
            };
            for t in tops {
                fields.push(match t {
                    OutTop::Leaf(c) => listed(c),
                    OutTop::Struct { name, fields: fs } => Field::new(name, DataType::Struct(Fields::from(fs.iter().map(listed).collect::<Vec<_>>())), false),
                });
            }
        }
    }
    check_unique(&fields)?;
    Ok(Arc::new(Schema::new(fields)))
}

/// The output batch: the arrays of `schema`, from the rows and the computed
/// statistic columns. The bins' coordinates are laid only where the output
/// has them.
pub(super) fn assemble(input: &RecordBatch, grid: &Grid, schema: SchemaRef, rows: Vec<OutRow>, tops: Vec<OutTop>) -> Result<RecordBatch> {
    let core = &grid.core;
    let zs = &core.zones;
    let mut arrays: Vec<ArrayRef> = Vec::new();
    let lengths: Vec<usize> = rows.iter().map(|r| r.n_cells).collect();
    let total: usize = lengths.iter().sum();
    // One edge of every bin, in output order.
    let edges = |pick: fn((i64, i64)) -> i64| -> ArrayRef {
        let mut v: Vec<i64> = Vec::with_capacity(total);
        for r in &rows {
            let from = v.len();
            v.extend(core.bins_of(&zs[r.zone]).map(pick));
            if r.reversed {
                v[from..].reverse();
            }
        }
        Arc::new(Int64Array::from(v))
    };
    let field = |name: &str| schema.field_with_name(name).expect("the column is in the schema").clone();

    // The leaves, finished once over every bin.
    let mut finished: Vec<(Option<String>, Vec<ArrayRef>)> = Vec::new();
    for t in tops {
        match t {
            OutTop::Leaf(c) => finished.push((None, vec![c.finish(input)?])),
            OutTop::Struct { name, fields: fs } => {
                let v = fs.into_iter().map(|c| c.finish(input)).collect::<Result<Vec<_>>>()?;
                finished.push((Some(name), v));
            }
        }
    }
    debug_assert!(finished.iter().all(|(_, v)| v.iter().all(|a| a.len() == total)));
    let n_rows = match grid.form {
        Form::Runs => {
            // One row per bin.
            if grid.zone_id {
                arrays.push(Arc::new(Int64Array::from(rows.iter().flat_map(|r| std::iter::repeat_n(zs[r.zone].id as i64, r.n_cells)).collect::<Vec<_>>())));
            }
            if grid.bin {
                arrays.push(Arc::new(Int64Array::from(rows.iter().flat_map(|r| 0..r.n_cells as i64).collect::<Vec<_>>())));
            }
            let chrom: Vec<usize> = rows.iter().flat_map(|r| std::iter::repeat_n(zs[r.zone].contig, r.n_cells)).collect();
            arrays.push(chrom_array(&core.contigs, &chrom)?);
            arrays.push(edges(|b| b.0));
            arrays.push(edges(|b| b.1));
            for (name, leaves) in finished {
                match name {
                    None => arrays.extend(leaves),
                    Some(n) => {
                        let DataType::Struct(fs) = field(&n).data_type().clone() else { unreachable!() };
                        arrays.push(Arc::new(StructArray::try_new(fs, leaves, None)?));
                    }
                }
            }
            total
        }
        Form::Zones { coords } => {
            let fixed = fixed_length(&core.cut);
            // A zone is laid as given, so a `bins = N` grid gives N bins on
            // every zone.
            debug_assert!(fixed.is_none_or(|l| lengths.iter().all(|&x| x == l)));
            let n = rows.len();
            if grid.zone_id {
                arrays.push(Arc::new(Int64Array::from(rows.iter().map(|r| zs[r.zone].id as i64).collect::<Vec<_>>())));
            }
            arrays.push(chrom_array(&core.contigs, &rows.iter().map(|r| zs[r.zone].contig).collect::<Vec<_>>())?);
            arrays.push(Arc::new(Int64Array::from(rows.iter().map(|r| zs[r.zone].start).collect::<Vec<_>>())));
            arrays.push(Arc::new(Int64Array::from(rows.iter().map(|r| zs[r.zone].end).collect::<Vec<_>>())));
            if core.oriented() {
                arrays.push(Arc::new(BooleanArray::from(rows.iter().map(|r| r.reversed).collect::<Vec<_>>())));
            }
            let listed = |f: &Field, a: ArrayRef| -> Result<ArrayRef> { Ok(list_of(a, item_of(f.data_type()), &lengths, fixed)?.1) };
            if coords {
                arrays.push(listed(&field("starts"), edges(|b| b.0))?);
                arrays.push(listed(&field("ends"), edges(|b| b.1))?);
            } else if let Cut::BinSize(b) = core.cut {
                arrays.push(Arc::new(Int64Array::from(vec![b as i64; n])));
            }
            for (name, leaves) in finished {
                match name {
                    None => {
                        let f = schema.field(arrays.len()).clone();
                        arrays.push(listed(&f, leaves.into_iter().next().unwrap())?);
                    }
                    Some(nm) => {
                        let DataType::Struct(fs) = field(&nm).data_type().clone() else { unreachable!() };
                        let arrs = fs.iter().zip(leaves).map(|(f, a)| listed(f, a)).collect::<Result<Vec<_>>>()?;
                        arrays.push(Arc::new(StructArray::try_new(fs, arrs, None)?));
                    }
                }
            }
            n
        }
    };
    Ok(RecordBatch::try_new_with_options(schema, arrays, &arrow_array::RecordBatchOptions::new().with_row_count(Some(n_rows)))?)
}
