//! Readers of input columns of any integer or string type, and checks on
//! input tables, shared by the kernels and by `events` and `expr`.

use arrow_array::cast::AsArray;
use arrow_array::types::{Float32Type, Float64Type, Int16Type, Int32Type, Int64Type, UInt8Type, UInt16Type, UInt32Type};
use arrow_array::{Array, ArrayRef, RecordBatch};
use arrow_schema::DataType;

use crate::{Error, Result};

pub fn ints(a: &ArrayRef, what: &str) -> Result<Vec<Option<i64>>> {
    Ok(match a.data_type() {
        DataType::Int64 => a.as_primitive::<Int64Type>().iter().collect(),
        DataType::Int32 => a.as_primitive::<Int32Type>().iter().map(|v| v.map(i64::from)).collect(),
        DataType::Int16 => a.as_primitive::<Int16Type>().iter().map(|v| v.map(i64::from)).collect(),
        DataType::UInt32 => a.as_primitive::<UInt32Type>().iter().map(|v| v.map(i64::from)).collect(),
        DataType::UInt16 => a.as_primitive::<UInt16Type>().iter().map(|v| v.map(i64::from)).collect(),
        DataType::UInt8 => a.as_primitive::<UInt8Type>().iter().map(|v| v.map(i64::from)).collect(),
        // An untyped column (an empty table's, as pyarrow infers it) holds nothing.
        DataType::Null => vec![None; a.len()],
        other => return Err(Error::InvalidInput(format!("{what} has type {other}, not an integer"))),
    })
}

pub(crate) fn floats(a: &ArrayRef, what: &str) -> Result<Vec<Option<f64>>> {
    Ok(match a.data_type() {
        DataType::Float64 => a.as_primitive::<Float64Type>().iter().collect(),
        DataType::Float32 => a.as_primitive::<Float32Type>().iter().map(|x| x.map(f64::from)).collect(),
        _ => ints(a, what)?.into_iter().map(|x| x.map(|x| x as f64)).collect(),
    })
}

/// Strings of a string column (`Utf8`, `LargeUtf8`, `Utf8View`, or a
/// dictionary with values of any of those types), per row.
pub fn strings(a: &ArrayRef, what: &str) -> Result<Vec<Option<String>>> {
    map_strings(a, what, str::to_string)
}

/// The values of a plain string column mapped through `f`, or `None` when
/// the column is not a plain string type.
fn map_plain<T>(a: &dyn Array, f: &impl Fn(&str) -> T) -> Option<Vec<Option<T>>> {
    let n = a.len();
    Some(match a.data_type() {
        DataType::Utf8 => {
            let v = a.as_string::<i32>();
            (0..n).map(|i| (!v.is_null(i)).then(|| f(v.value(i)))).collect()
        }
        DataType::LargeUtf8 => {
            let v = a.as_string::<i64>();
            (0..n).map(|i| (!v.is_null(i)).then(|| f(v.value(i)))).collect()
        }
        DataType::Utf8View => {
            let v = a.as_string_view();
            (0..n).map(|i| (!v.is_null(i)).then(|| f(v.value(i)))).collect()
        }
        _ => return None,
    })
}

/// A string column mapped through `f`, without a string per row: a
/// dictionary's values are mapped once and its keys looked up.
pub(crate) fn map_strings<T: Clone>(a: &ArrayRef, what: &str, f: impl Fn(&str) -> T) -> Result<Vec<Option<T>>> {
    let n = a.len();
    if n == 0 {
        // Nothing to read, and arrow refuses to normalize an empty dictionary's keys.
        return Ok(Vec::new());
    }
    if let Some(out) = map_plain(a.as_ref(), &f) {
        return Ok(out);
    }
    Ok(match a.data_type() {
        DataType::Dictionary(_, _) => {
            let d = a.as_any_dictionary();
            let values = map_plain(d.values().as_ref(), &f).ok_or_else(|| {
                Error::InvalidInput(format!("{what} has dictionary values of type {}, not strings", d.values().data_type()))
            })?;
            let keys = dict_keys(d);
            (0..n).map(|i| if d.is_null(i) { None } else { values[keys[i]].clone() }).collect()
        }
        DataType::Null => vec![None; n],
        other => return Err(Error::InvalidInput(format!("{what} has type {other}, not a string"))),
    })
}

/// The value index of each row of a dictionary array. Arrow's
/// `normalized_keys` panics on a dictionary with no values, which every
/// dictionary column of an empty batch has; such an array has no valid
/// rows, so every index is 0 and is never read.
pub(crate) fn dict_keys(d: &dyn arrow_array::AnyDictionaryArray) -> Vec<usize> {
    if d.values().is_empty() { vec![0; d.len()] } else { d.normalized_keys() }
}

/// Refuse a table whose positions are labeled 1-based:
/// an operation that computes on positions reads them as canonical, and
/// 1-based output is for display, not computation.
pub fn require_canonical(batch: &RecordBatch, what: &str) -> Result<()> {
    for f in batch.schema().fields() {
        if f.metadata().get("composeq:base").map(String::as_str) == Some("1") {
            return Err(Error::InvalidInput(format!(
                "the {what}'s {:?} column is labeled 1-based (composeq:base = \"1\"); positions must be canonical: read the source without coords \"11\"",
                f.name()
            )));
        }
    }
    Ok(())
}
