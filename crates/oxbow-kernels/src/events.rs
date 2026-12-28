//! Members from records: a transform that prepares the input of
//! `rasterize`.
//!
//! Each record becomes one or more members under one position rule:
//! `five_prime`, `three_prime` and `midpoint` give a one-base member, and
//! `span` gives the reference segments the record covers. The output is a
//! member table, `chrom, start, end[, strand][, weight]`, in input order.
//! Depth, cut-site counts and weighted sums come from rasterizing it, for
//! example with a disjoin grid and `count`, one strand at a
//! time when the output is stranded. Members past the ends of a contig are left for the
//! kernel to clip, drop and report.

use std::sync::Arc;

use arrow_array::cast::AsArray;
use arrow_array::{Array, ArrayRef, DictionaryArray, Float64Array, Int8Array, Int64Array, RecordBatch, StringArray, UInt32Array};
use arrow_array::types::Int8Type;
use arrow_schema::{DataType, Field, Schema};

use crate::columns::{floats, ints, map_strings, strings};
use crate::{Error, Result};

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Deserialize, serde::Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Position {
    FivePrime,
    ThreePrime,
    Midpoint,
    Span,
}

/// The parameters of the transform, as JSON. `weight` is an expression over
/// the input (a column name is one), and `stranded` defaults to true except
/// under `midpoint`.
#[derive(Debug, Clone, serde::Deserialize, serde::Serialize)]
#[serde(deny_unknown_fields)]
pub struct EventRequest {
    pub position: Position,
    #[serde(default)]
    pub start_shift: i64,
    #[serde(default)]
    pub end_shift: i64,
    #[serde(default)]
    pub weight: Option<String>,
    #[serde(default)]
    pub spliced: bool,
    #[serde(default)]
    pub stranded: Option<bool>,
}

/// Columns of the input read once.
struct Input {
    n: usize,
    placed: Vec<bool>,
    start: Vec<Option<i64>>,
    end: Vec<Option<i64>>,
    reverse: Vec<bool>,
    unmapped: Vec<bool>,
    tlen: Option<Vec<Option<i64>>>,
    cigar: Option<Cigars>,
    weight: Option<Vec<Option<f64>>>,
    name: Option<ArrayRef>,
}

/// CIGAR operations flattened: `ops[j]` is the operation character and
/// `lens[j]` its length, for elements `offsets[i]..offsets[i + 1]` of
/// record `i`; `null[i]` when the record has no CIGAR.
struct Cigars {
    offsets: Vec<usize>,
    null: Vec<bool>,
    ops: Vec<u8>,
    lens: Vec<u32>,
}

fn read_cigars(a: &ArrayRef) -> Result<Cigars> {
    let list = match a.data_type() {
        DataType::List(_) => a.as_list::<i32>(),
        other => return Err(Error::InvalidInput(format!("cigar has type {other}, not a list"))),
    };
    let offsets: Vec<usize> = list.value_offsets().iter().map(|&o| o as usize).collect();
    let null: Vec<bool> = (0..list.len()).map(|i| list.is_null(i)).collect();
    let items = list.values().as_struct();
    let op = items.column_by_name("op").ok_or_else(|| Error::InvalidInput("cigar elements have no `op` field".into()))?;
    let len = items.column_by_name("len").ok_or_else(|| Error::InvalidInput("cigar elements have no `len` field".into()))?;
    let ops: Vec<u8> = map_strings(op, "cigar op", |s| s.bytes().next().unwrap_or(b'?'))?.into_iter().map(|o| o.unwrap_or(b'?')).collect();
    let lens: Vec<u32> = ints(len, "cigar len")?.into_iter().map(|l| l.unwrap_or(0) as u32).collect();
    Ok(Cigars { offsets, null, ops, lens })
}

fn read_input(batch: &RecordBatch, weight: Option<&str>) -> Result<Input> {
    let col = |name: &str| batch.column_by_name(name).ok_or_else(|| Error::InvalidInput(format!("input has no column {name:?}")));
    let n = batch.num_rows();
    let chrom = col("chrom")?;
    let placed = (0..n).map(|i| chrom.is_valid(i)).collect();
    let start = ints(col("start")?, "start")?;
    let end = ints(col("end")?, "end")?;
    let flags: Option<Vec<Option<i64>>> = batch.column_by_name("flags").map(|f| ints(f, "flags")).transpose()?;
    let strand: Option<Vec<Option<bool>>> = batch.column_by_name("strand").map(|s| map_strings(s, "strand", |s| s == "-")).transpose()?;
    // Reverse is `strand = "-"`, or flag 0x10 when the table has no strand column.
    let reverse: Vec<bool> = (0..n)
        .map(|i| match strand.as_ref().and_then(|s| s[i]) {
            Some(minus) => minus,
            None => flags.as_ref().and_then(|f| f[i]).map(|f| f & 0x10 != 0).unwrap_or(false),
        })
        .collect();
    // An unmapped record (0x4) contributes nothing under any rule.
    let unmapped: Vec<bool> = (0..n).map(|i| flags.as_ref().and_then(|f| f[i]).map(|f| f & 0x4 != 0).unwrap_or(false)).collect();
    let tlen = batch.column_by_name("template_length").map(|t| ints(t, "template_length")).transpose()?;
    let cigar = batch.column_by_name("cigar").map(read_cigars).transpose()?;
    let weight = weight.map(|w| floats(col(w)?, w)).transpose()?;
    // Read only for an error message, so kept as the column.
    let name = batch.column_by_name("name").cloned();
    Ok(Input { n, placed, start, end, reverse, unmapped, tlen, cigar, weight, name })
}

/// The reference segments a record covers under `span`: its
/// whole extent, or, with a CIGAR, the bases its `M`, `=`, `X` and `D`
/// operations consume, split at `N` runs when `spliced`.
fn span_segments(input: &Input, i: usize, spliced: bool) -> Result<Vec<(i64, i64)>> {
    let (Some(s), Some(e)) = (input.start[i], input.end[i]) else { return Ok(Vec::new()) };
    let Some(c) = input.cigar.as_ref().filter(|c| !c.null[i]) else { return Ok(vec![(s, e)]) };
    let mut segments = Vec::new();
    let mut pos = s;
    let mut open: Option<i64> = None;
    for j in c.offsets[i]..c.offsets[i + 1] {
        let len = c.lens[j] as i64;
        match c.ops[j] {
            b'M' | b'=' | b'X' | b'D' => {
                open.get_or_insert(pos);
                pos += len;
            }
            b'N' => {
                if !spliced {
                    let who = input.name.as_ref().and_then(|n| strings(&n.slice(i, 1), "name").ok()).and_then(|v| v.into_iter().next().flatten()).unwrap_or_else(|| format!("record {i}"));
                    return Err(Error::InvalidInput(format!("{who} has a skipped reference region (N) in its CIGAR; set spliced to true to leave the skipped regions uncovered")));
                }
                if let Some(o) = open.take() {
                    segments.push((o, pos));
                }
                pos += len;
            }
            _ => {} // I, S, H, P consume no reference
        }
    }
    if let Some(o) = open {
        segments.push((o, pos));
    }
    Ok(segments)
}

/// The members of a batch of records: one row per member, in input order.
pub fn run(batch: &RecordBatch, req: &EventRequest) -> Result<RecordBatch> {
    crate::columns::require_canonical(batch, "input")?;
    let position = req.position;
    if matches!(position, Position::Midpoint | Position::Span) && (req.start_shift != 0 || req.end_shift != 0) {
        return Err(Error::InvalidInput("shifts are permitted under five_prime and three_prime only".into()));
    }
    let stranded = match (req.stranded, position) {
        (Some(true), Position::Midpoint) => return Err(Error::InvalidInput("midpoint is always unstranded".into())),
        (None, Position::Midpoint) => false,
        (None, _) => true,
        (Some(s), _) => s,
    };
    if position == Position::Midpoint && batch.column_by_name("template_length").is_none() {
        return Err(Error::InvalidInput("input has no column \"template_length\", which midpoint needs".into()));
    }
    let batch = match &req.weight {
        Some(w) => crate::expr::with_value_column(batch, w, "__weight")?,
        None => batch.clone(),
    };
    let input = read_input(&batch, req.weight.as_ref().map(|_| "__weight"))?;

    let mut rows: Vec<u32> = Vec::with_capacity(input.n);
    let mut starts: Vec<i64> = Vec::with_capacity(input.n);
    let mut ends: Vec<i64> = Vec::with_capacity(input.n);
    for i in 0..input.n {
        if input.unmapped[i] || !input.placed[i] {
            continue;
        }
        if input.weight.as_ref().is_some_and(|w| w[i].is_none()) {
            continue; // a null weight contributes nothing
        }
        let mut member = |s: i64, e: i64| {
            rows.push(i as u32);
            starts.push(s);
            ends.push(e);
        };
        let (Some(s), Some(e)) = (input.start[i], input.end[i]) else { continue };
        match position {
            Position::FivePrime | Position::ThreePrime => {
                let (s, e) = (s + req.start_shift, e + req.end_shift);
                let five = if input.reverse[i] { e - 1 } else { s };
                let three = if input.reverse[i] { s } else { e - 1 };
                let p = if position == Position::FivePrime { five } else { three };
                member(p, p + 1);
            }
            Position::Midpoint => {
                let Some(Some(tlen)) = input.tlen.as_ref().map(|t| t[i]) else { continue };
                if tlen <= 0 {
                    continue;
                }
                let left = if input.reverse[i] { e - tlen } else { s };
                let p = left + (tlen - 1) / 2;
                member(p, p + 1);
            }
            Position::Span => {
                for (s, e) in span_segments(&input, i, req.spliced)? {
                    member(s, e);
                }
            }
        }
    }

    let rows = UInt32Array::from(rows);
    let chrom = batch.column_by_name("chrom").expect("read_input found chrom");
    let mut fields = vec![
        Field::new("chrom", chrom.data_type().clone(), false),
        Field::new("start", DataType::Int64, false),
        Field::new("end", DataType::Int64, false),
    ];
    let mut columns: Vec<ArrayRef> = vec![
        arrow_select::take::take(chrom.as_ref(), &rows, None)?,
        Arc::new(Int64Array::from(starts)),
        Arc::new(Int64Array::from(ends)),
    ];
    if stranded {
        let keys: Int8Array = rows.values().iter().map(|&i| Some(input.reverse[i as usize] as i8)).collect();
        fields.push(Field::new("strand", DataType::Dictionary(Box::new(DataType::Int8), Box::new(DataType::Utf8)), false));
        columns.push(Arc::new(DictionaryArray::<Int8Type>::try_new(keys, Arc::new(StringArray::from(vec!["+", "-"])))?));
    }
    if let Some(w) = &input.weight {
        fields.push(Field::new("weight", DataType::Float64, false));
        columns.push(Arc::new(rows.values().iter().map(|&i| w[i as usize]).collect::<Float64Array>()));
    }
    Ok(RecordBatch::try_new(Arc::new(Schema::new(fields)), columns)?)
}
