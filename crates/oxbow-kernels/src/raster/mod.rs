//! Rasterization: `rasterize` (member aggregates),
//! `resample` (statistics of a raster) and `resample_summaries`
//! (statistics of a table of statistics, for zoom-level
//! pyramids). A slice is `resample` under `value` on a one-base
//! grid in zone form.
//!
//! Every operation takes a [`Grid`]: the bins laid on each zone, the
//! layout of the output, and its key columns. A zone may extend
//! past its contig; its bins there are empty. The [`Request`]
//! names what each call computes: the aggregates, or the value columns and
//! statistics. Nothing is inferred from the columns an input happens to
//! have.

use std::collections::HashMap;
use std::sync::Arc;

use arrow_array::cast::AsArray;
use arrow_array::types::{Float32Type, Float64Type, Int16Type, Int32Type, Int64Type, Int8Type, UInt16Type, UInt32Type, UInt64Type, UInt8Type};
use arrow_array::{Array, ArrayRef, BooleanArray, FixedSizeListArray, Float64Array, Int64Array, LargeListArray, RecordBatch, StringArray, StructArray};
use arrow_buffer::OffsetBuffer;
use arrow_schema::{DataType, Field, Fields, Schema, SchemaRef};
use serde::Deserialize;

use crate::{Error, Result};

// Each submodule opens with `use super::*`, so the imports above and the
// items of its siblings, gathered by the globs below, are in scope there.
mod stats;
mod input;
mod zones;
mod grid;
mod output;
mod driver;
mod sweep;
mod operator;
mod merge;
#[cfg(test)]
mod tests;
#[cfg(test)]
mod operator_tests;
#[cfg(test)]
mod merge_tests;
#[cfg(test)]
mod sweep_tests;

use stats::*;
pub use stats::mergeable;
use input::*;
use zones::*;
pub use grid::{BinBatches, Grid, GridBuilder, GridJson, GridParams, GridSpec};
pub use merge::Merge;
pub use operator::{check_strand_pair, interleave_strands, GroupBy, InputOrder, Op, Operator, Region, State, Strand, ZoneGroup};
use grid::{Cut, Form, GridCore};
use output::*;
pub(crate) use output::contig_end;
use driver::*;
use sweep::rasterize_zone;

/// What a call computes over a grid, as the bindings receive it in JSON.
/// One struct serves every operation; each operation refuses the fields
/// that are not its own.
#[derive(Debug, Clone, Default, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Request {
    /// `rasterize`: the member aggregates.
    #[serde(default)]
    pub aggregates: Option<Vec<AggSpec>>,
    /// `resample`: the signal, the names of the input's value columns.
    #[serde(default)]
    pub signal: Option<Vec<String>>,
    /// `resample` and `resample_summaries`: the statistics.
    #[serde(default)]
    pub statistics: Option<Vec<String>>,
    /// `resample_summaries` only: true asks for the exact merge, which
    /// refuses input bins that cross output bins. Absent or false is the
    /// overlap-weighted merge. The other operations refuse it when present.
    #[serde(default)]
    pub exact: Option<bool>,
}

/// A member aggregate: a name such as `"count"`, a `[name, column]` pair,
/// or an object with a `name`, the `column` that `sum` reduces, and an
/// optional output name `as`.
#[derive(Debug, Clone)]
pub enum AggSpec {
    Name(String),
    Full {
        name: String,
        column: Option<String>,
        alias: Option<String>,
    },
}

impl<'de> Deserialize<'de> for AggSpec {
    fn deserialize<D: serde::Deserializer<'de>>(d: D) -> std::result::Result<Self, D::Error> {
        use serde::de::Error as _;
        use serde_json::Value;
        let v = Value::deserialize(d)?;
        let text = |v: Option<&Value>| match v {
            None | Some(Value::Null) => Some(None),
            Some(Value::String(s)) => Some(Some(s.clone())),
            Some(_) => None,
        };
        match &v {
            Value::String(s) => return Ok(Self::Name(s.clone())),
            Value::Array(a) if a.len() == 2 => {
                if let (Value::String(name), Value::String(column)) = (&a[0], &a[1]) {
                    return Ok(Self::Full { name: name.clone(), column: Some(column.clone()), alias: None });
                }
            }
            Value::Object(m) => {
                let known = m.keys().all(|k| matches!(k.as_str(), "name" | "column" | "as"));
                if let (true, Some(Value::String(name)), Some(column), Some(alias)) = (known, m.get("name"), text(m.get("column")), text(m.get("as"))) {
                    return Ok(Self::Full { name: name.clone(), column, alias });
                }
                return Err(D::Error::custom(format!("{v} is not an aggregate; an object has a \"name\" and, optionally, a \"column\" and an \"as\"")));
            }
            _ => {}
        }
        Err(D::Error::custom(format!("{v} is not an aggregate; write a name such as \"count\", a [name, column] pair such as [\"sum\", \"score\"], or an object")))
    }
}

/// What the output has no place for.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, serde::Serialize)]
pub struct Report {
    /// Input rows on a contig not in the grid's given contigs, dropped.
    pub unknown_contig: u64,
    /// Input rows that extend past their contig, cut to it.
    pub clipped: u64,
    /// Input rows with a null `chrom`, `start` or `end`, dropped: such a row
    /// has no place on the genome.
    pub null_locus: u64,
}

/// Member aggregates over a member table.
pub fn rasterize(members: &RecordBatch, grid: &Grid, req: &Request) -> Result<(RecordBatch, Report)> {
    Operator::new(Op::Rasterize, grid, req, members.schema())?.run(members)
}

/// Statistics of a raster's value columns.
pub fn resample(raster: &RecordBatch, grid: &Grid, req: &Request) -> Result<(RecordBatch, Report)> {
    Operator::new(Op::Resample, grid, req, raster.schema())?.run(raster)
}

/// Rule 8's merge rules over a table of the six base statistics (a bigWig
/// zoom level, or an earlier `resample`).
///
/// With `exact` absent or false, an input bin `[s, e)` that crosses the
/// output bin `[a, b)` contributes the fraction
/// `f = (min(e, b) - max(s, a)) / (e - s)` of its `bases_covered`,
/// `nan_count`, `sum` and `sum_squares`, as if its values were spread
/// evenly over it. Its `min` and `max` are taken whole.
/// In an output bin that such a split bin reaches, the weighted count of
/// numeric bases `n = bases_covered - nan_count` is rounded up, and `sum`
/// and `sum_squares` are multiplied by `ceil(n) / n`, as kent and
/// pybigtools do for `bases_covered`. `bases_covered` is the weighted count
/// rounded up, and `nan_count` is `bases_covered - ceil(n)`, which lies
/// between the weighted `nan_count` rounded down and rounded up. With a
/// null `nan_count`, as in every bbi zoom level, `n` equals the weighted
/// `bases_covered`.
/// `mean` and `std` keep their unrounded values. Each output bin gains
/// less than one base: `bases_covered` less than 1, `coverage_frac` less
/// than `1 / width`, and `sum` and `sum_squares` less than one base's worth
/// (`sum` moves away from 0 by less than `|mean|`). With a null
/// `nan_count`, `mean0` moves the same way by less than `|mean| / width`;
/// with a counted one, the rounding of `nan_count` changes its denominator
/// too, and `mean0` can move further. Totals over the output bins are
/// therefore not conserved. Input bins that each lie inside one output
/// bin give the exact merge.
///
/// With `exact` true, each input bin must lie inside one output bin, or
/// the call fails with [`Error::Misaligned`].
pub fn resample_summaries(summaries: &RecordBatch, grid: &Grid, req: &Request) -> Result<(RecordBatch, Report)> {
    Operator::new(Op::ResampleSummaries, grid, req, summaries.schema())?.run(summaries)
}

