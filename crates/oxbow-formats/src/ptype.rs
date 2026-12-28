//! Exact types for positional text fields (BED, bigBed, generic tabix): one
//! parser for the type strings a declaration may use, and a column builder
//! that decodes a field's text into the declared type.
//!
//! A type string comes from any of three vocabularies, all naming the same
//! Arrow types: Arrow names (`Int32`, `int32`), Rust-style (`i32`) and
//! autoSql (`uint`, `double`, `lstring`). The bare words `int` and `float`
//! are refused: autoSql reads them as 32 bits, the common declaration form
//! as the format's default width. A suffix makes a list: `T[]` (any length),
//! `T[N]` (exactly `N`), `T[field]` (autoSql: a length another column gives,
//! read as `T[]`).

use std::sync::Arc;

use arrow_array::builder::BooleanBufferBuilder;
use arrow_array::{ArrayRef, FixedSizeListArray, LargeStringArray, ListArray, PrimitiveArray, StringArray};
use arrow_buffer::{NullBuffer, OffsetBuffer, ScalarBuffer};
use arrow_schema::{DataType, Field};

use crate::declare::{CommonType, FieldSpec};
use crate::{Error, Result};

/// The element type of a positional field.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Scalar {
    I8,
    I16,
    I32,
    I64,
    U8,
    U16,
    U32,
    U64,
    F32,
    F64,
    Utf8,
    LargeUtf8,
    /// autoSql's `enum(...)`: a string from a fixed set, as `Dictionary<Int32, Utf8>`.
    Enum,
}

/// One value, a list of any length, or a list of exactly `N`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Shape {
    One,
    List,
    Fixed(i32),
}

/// A positional field's exact type.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PType {
    pub scalar: Scalar,
    pub shape: Shape,
}

impl Scalar {
    fn parse(word: &str) -> Result<Self> {
        Ok(match word {
            "Int8" | "int8" | "i8" | "byte" => Self::I8,
            "Int16" | "int16" | "i16" | "short" => Self::I16,
            "Int32" | "int32" | "i32" => Self::I32,
            "Int64" | "int64" | "i64" | "bigint" => Self::I64,
            "UInt8" | "uint8" | "u8" | "ubyte" => Self::U8,
            "UInt16" | "uint16" | "u16" | "ushort" => Self::U16,
            "UInt32" | "uint32" | "u32" | "uint" => Self::U32,
            "UInt64" | "uint64" | "u64" => Self::U64,
            "Float32" | "float32" | "f32" => Self::F32,
            "Float64" | "float64" | "f64" | "double" => Self::F64,
            "Utf8" | "utf8" | "str" | "string" | "char" => Self::Utf8,
            "LargeUtf8" | "large_utf8" | "lstring" => Self::LargeUtf8,
            "int" | "integer" => return Err(Error::InvalidInput(format!("{word:?} has no width here: write int32 (or i32, Int32), int64, or another exact type"))),
            "float" | "number" => return Err(Error::InvalidInput(format!("{word:?} has no width here: write float32 (or f32, Float32) or float64 (f64, double)"))),
            other => return Err(Error::InvalidInput(format!("unknown field type {other:?}: an Arrow name (Int32), a Rust-style name (i32) or an autoSql type (uint)"))),
        })
    }

    fn data_type(self) -> DataType {
        match self {
            Self::I8 => DataType::Int8,
            Self::I16 => DataType::Int16,
            Self::I32 => DataType::Int32,
            Self::I64 => DataType::Int64,
            Self::U8 => DataType::UInt8,
            Self::U16 => DataType::UInt16,
            Self::U32 => DataType::UInt32,
            Self::U64 => DataType::UInt64,
            Self::F32 => DataType::Float32,
            Self::F64 => DataType::Float64,
            Self::Utf8 => DataType::Utf8,
            Self::LargeUtf8 => DataType::LargeUtf8,
            Self::Enum => DataType::Dictionary(Box::new(DataType::Int32), Box::new(DataType::Utf8)),
        }
    }

    /// An autoSql type word, with autoSql's meanings:
    /// `int` is 32 bits and `float` is `Float32`, as a file's own `.as`
    /// declares them.
    fn parse_autosql(word: &str) -> Result<Self> {
        Ok(match word {
            "int" => Self::I32,
            "float" => Self::F32,
            w if w.starts_with("enum(") => Self::Enum,
            "object" | "table" | "simple" => return Err(Error::InvalidInput(format!("autoSql {word} composites are not supported"))),
            w => Self::parse(w)?,
        })
    }
}

impl PType {
    /// A type string with an optional list suffix.
    pub fn parse(s: &str) -> Result<Self> {
        let s = s.trim();
        let Some(open) = s.find('[') else {
            return Ok(Self { scalar: Scalar::parse(s)?, shape: Shape::One });
        };
        let (word, suffix) = s.split_at(open);
        let inner = suffix.strip_prefix('[').and_then(|x| x.strip_suffix(']')).ok_or_else(|| Error::InvalidInput(format!("bad list suffix in {s:?}: write T[], T[N] or T[field]")))?;
        // autoSql's `char[N]` is a fixed-width string, not a list.
        if word == "char" {
            return Ok(Self { scalar: Scalar::Utf8, shape: Shape::One });
        }
        let scalar = Scalar::parse(word)?;
        let shape = match inner {
            "" => Shape::List,
            n if n.bytes().all(|b| b.is_ascii_digit()) => Shape::Fixed(n.parse().map_err(|_| Error::InvalidInput(format!("bad list length in {s:?}")))?),
            _ => Shape::List, // T[field]: the length is another column's, not checked
        };
        Ok(Self { scalar, shape })
    }

    /// An autoSql field type, with autoSql's meanings:
    /// `int` is `Int32`, `float` `Float32`, `enum(...)` a dictionary and
    /// `set(...)` a list of one, `char[N]` a string.
    pub fn parse_autosql(s: &str) -> Result<Self> {
        let s = s.trim();
        if s.starts_with("set(") {
            return Ok(Self { scalar: Scalar::Enum, shape: Shape::List });
        }
        if s.starts_with("enum(") {
            return Ok(Self { scalar: Scalar::Enum, shape: Shape::One });
        }
        let Some(open) = s.find('[') else {
            return Ok(Self { scalar: Scalar::parse_autosql(s)?, shape: Shape::One });
        };
        let (word, suffix) = s.split_at(open);
        if word == "char" {
            return Ok(Self { scalar: Scalar::Utf8, shape: Shape::One });
        }
        let inner = suffix.strip_prefix('[').and_then(|x| x.strip_suffix(']')).ok_or_else(|| Error::InvalidInput(format!("bad autoSql array in {s:?}")))?;
        let scalar = Scalar::parse_autosql(word)?;
        let shape = match inner.parse::<i32>() {
            Ok(n) => Shape::Fixed(n),
            Err(_) => Shape::List,
        };
        Ok(Self { scalar, shape })
    }

    /// The common declaration form at a text format's default widths:
    /// `int` is `Int64`, `float` `Float64`, `string` `Utf8`.
    pub fn from_common(spec: &FieldSpec, format: &str) -> Result<Self> {
        let scalar = match spec.ty {
            CommonType::String => Scalar::Utf8,
            CommonType::Int => Scalar::I64,
            CommonType::Float => Scalar::F64,
            CommonType::Bool | CommonType::Bytes => {
                return Err(Error::InvalidInput(format!("{format} cannot hold {:?} as {}", spec.name, if spec.ty == CommonType::Bool { "a boolean" } else { "bytes" })))
            }
        };
        Ok(Self { scalar, shape: if spec.list { Shape::List } else { Shape::One } })
    }

    pub fn data_type(self) -> DataType {
        let item = || Arc::new(Field::new("item", self.scalar.data_type(), false));
        match self.shape {
            Shape::One => self.scalar.data_type(),
            Shape::List => DataType::List(item()),
            Shape::Fixed(n) => DataType::FixedSizeList(item(), n),
        }
    }
}

/// The parsed elements of one column, flat across rows.
enum Values {
    I8(Vec<i8>),
    I16(Vec<i16>),
    I32(Vec<i32>),
    I64(Vec<i64>),
    U8(Vec<u8>),
    U16(Vec<u16>),
    U32(Vec<u32>),
    U64(Vec<u64>),
    F32(Vec<f32>),
    F64(Vec<f64>),
    Str(Vec<String>),
}

/// Builds one positional column from its fields' text. A field that is
/// empty or `.` is null; a list's elements are comma-separated, with a
/// trailing comma ignored.
pub struct ColumnBuilder {
    name: String,
    ty: PType,
    values: Values,
    /// Per row: whether the row has a value.
    valid: BooleanBufferBuilder,
    /// For lists: where each row's elements end in `values`.
    offsets: Vec<i32>,
    /// Whether a placeholder (`.` or an empty field) in a string field is
    /// the value itself, or null as in every other type.
    dot_is_text: bool,
    rows: usize,
}

impl ColumnBuilder {
    pub fn new(name: &str, ty: PType) -> Self {
        let values = match ty.scalar {
            Scalar::I8 => Values::I8(Vec::new()),
            Scalar::I16 => Values::I16(Vec::new()),
            Scalar::I32 => Values::I32(Vec::new()),
            Scalar::I64 => Values::I64(Vec::new()),
            Scalar::U8 => Values::U8(Vec::new()),
            Scalar::U16 => Values::U16(Vec::new()),
            Scalar::U32 => Values::U32(Vec::new()),
            Scalar::U64 => Values::U64(Vec::new()),
            Scalar::F32 => Values::F32(Vec::new()),
            Scalar::F64 => Values::F64(Vec::new()),
            Scalar::Utf8 | Scalar::LargeUtf8 | Scalar::Enum => Values::Str(Vec::new()),
        };
        Self { name: name.to_string(), ty, values, valid: BooleanBufferBuilder::new(0), offsets: vec![0], dot_is_text: false, rows: 0 }
    }

    /// Keep a placeholder (`.` or an empty field) as a string field's value,
    /// as a BED attribute does.
    pub fn dot_is_text(mut self) -> Self {
        self.dot_is_text = true;
        self
    }

    fn len(&self) -> usize {
        match &self.values {
            Values::I8(v) => v.len(),
            Values::I16(v) => v.len(),
            Values::I32(v) => v.len(),
            Values::I64(v) => v.len(),
            Values::U8(v) => v.len(),
            Values::U16(v) => v.len(),
            Values::U32(v) => v.len(),
            Values::U64(v) => v.len(),
            Values::F32(v) => v.len(),
            Values::F64(v) => v.len(),
            Values::Str(v) => v.len(),
        }
    }

    /// The default for a null row's slots: a scalar or fixed list needs
    /// placeholders, which the validity bitmap masks.
    fn push_default(&mut self, n: usize) {
        for _ in 0..n {
            match &mut self.values {
                Values::I8(v) => v.push(0),
                Values::I16(v) => v.push(0),
                Values::I32(v) => v.push(0),
                Values::I64(v) => v.push(0),
                Values::U8(v) => v.push(0),
                Values::U16(v) => v.push(0),
                Values::U32(v) => v.push(0),
                Values::U64(v) => v.push(0),
                Values::F32(v) => v.push(0.0),
                Values::F64(v) => v.push(0.0),
                Values::Str(v) => v.push(String::new()),
            }
        }
    }

    fn push_one(&mut self, text: &str) -> Result<()> {
        let bad = |what: &str| Error::InvalidData(format!("{} is not {what}: {text:?}", self.name));
        let t = text.trim();
        match &mut self.values {
            Values::I8(v) => v.push(t.parse().map_err(|_| bad("an Int8"))?),
            Values::I16(v) => v.push(t.parse().map_err(|_| bad("an Int16"))?),
            Values::I32(v) => v.push(t.parse().map_err(|_| bad("an Int32"))?),
            Values::I64(v) => v.push(t.parse().map_err(|_| bad("an Int64"))?),
            Values::U8(v) => v.push(t.parse().map_err(|_| bad("a UInt8"))?),
            Values::U16(v) => v.push(t.parse().map_err(|_| bad("a UInt16"))?),
            Values::U32(v) => v.push(t.parse().map_err(|_| bad("a UInt32"))?),
            Values::U64(v) => v.push(t.parse().map_err(|_| bad("a UInt64"))?),
            Values::F32(v) => v.push(t.parse().map_err(|_| bad("a Float32"))?),
            Values::F64(v) => v.push(t.parse().map_err(|_| bad("a Float64"))?),
            Values::Str(v) => v.push(text.to_string()),
        }
        Ok(())
    }

    /// Append one row's field.
    pub fn push(&mut self, field: &[u8]) -> Result<()> {
        let text = std::str::from_utf8(field).map_err(|_| Error::InvalidData(format!("{} is not UTF-8", self.name)))?;
        let is_text = matches!(self.ty.scalar, Scalar::Utf8 | Scalar::LargeUtf8 | Scalar::Enum) && self.ty.shape == Shape::One;
        let missing = (text.is_empty() || text == ".") && !(self.dot_is_text && is_text);
        match self.ty.shape {
            Shape::One => {
                if missing {
                    self.push_default(1);
                } else {
                    self.push_one(text)?;
                }
            }
            Shape::List | Shape::Fixed(_) => {
                if !missing {
                    let body = text.strip_suffix(',').unwrap_or(text);
                    let before = self.len();
                    for part in body.split(',') {
                        self.push_one(part)?;
                    }
                    if let Shape::Fixed(n) = self.ty.shape {
                        let got = self.len() - before;
                        if got != n as usize {
                            return Err(Error::InvalidData(format!("{} has {got} elements, not the {n} its type fixes", self.name)));
                        }
                    }
                } else if let Shape::Fixed(n) = self.ty.shape {
                    self.push_default(n as usize);
                }
                self.offsets.push(self.len() as i32);
            }
        }
        self.valid.append(!missing);
        self.rows += 1;
        Ok(())
    }

    pub fn finish(&mut self) -> Result<ArrayRef> {
        let values: ArrayRef = match std::mem::replace(&mut self.values, Values::I64(Vec::new())) {
            Values::I8(v) => Arc::new(PrimitiveArray::<arrow_array::types::Int8Type>::from(v)),
            Values::I16(v) => Arc::new(PrimitiveArray::<arrow_array::types::Int16Type>::from(v)),
            Values::I32(v) => Arc::new(PrimitiveArray::<arrow_array::types::Int32Type>::from(v)),
            Values::I64(v) => Arc::new(PrimitiveArray::<arrow_array::types::Int64Type>::from(v)),
            Values::U8(v) => Arc::new(PrimitiveArray::<arrow_array::types::UInt8Type>::from(v)),
            Values::U16(v) => Arc::new(PrimitiveArray::<arrow_array::types::UInt16Type>::from(v)),
            Values::U32(v) => Arc::new(PrimitiveArray::<arrow_array::types::UInt32Type>::from(v)),
            Values::U64(v) => Arc::new(PrimitiveArray::<arrow_array::types::UInt64Type>::from(v)),
            Values::F32(v) => Arc::new(PrimitiveArray::<arrow_array::types::Float32Type>::from(v)),
            Values::F64(v) => Arc::new(PrimitiveArray::<arrow_array::types::Float64Type>::from(v)),
            Values::Str(v) if self.ty.scalar == Scalar::LargeUtf8 => Arc::new(LargeStringArray::from(v)),
            Values::Str(v) if self.ty.scalar == Scalar::Enum => {
                let mut b = arrow_array::builder::StringDictionaryBuilder::<arrow_array::types::Int32Type>::new();
                for x in &v {
                    b.append_value(x);
                }
                Arc::new(b.finish())
            }
            Values::Str(v) => Arc::new(StringArray::from(v)),
        };
        // Leave the builder ready for the next batch, with the right kind of values.
        let fresh = ColumnBuilder::new(&self.name, self.ty);
        self.values = fresh.values;
        let nulls = NullBuffer::new(self.valid.finish());
        let nulls = (nulls.null_count() > 0).then_some(nulls);
        let offsets = std::mem::replace(&mut self.offsets, vec![0]);
        self.rows = 0;
        let item = Arc::new(Field::new("item", self.ty.scalar.data_type(), false));
        Ok(match self.ty.shape {
            Shape::One => arrow_array::make_array(values.to_data().into_builder().nulls(nulls).build()?),
            Shape::List => Arc::new(ListArray::try_new(item, OffsetBuffer::new(ScalarBuffer::from(offsets)), values, nulls)?),
            Shape::Fixed(n) => Arc::new(FixedSizeListArray::try_new(item, n, values, nulls)?),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use arrow_array::Array;

    #[test]
    fn three_vocabularies_one_type() {
        for s in ["Int32", "int32", "i32"] {
            assert_eq!(PType::parse(s).unwrap().data_type(), DataType::Int32);
        }
        for (s, t) in [("ushort", DataType::UInt16), ("bigint", DataType::Int64), ("double", DataType::Float64), ("lstring", DataType::LargeUtf8), ("char[2]", DataType::Utf8)] {
            assert_eq!(PType::parse(s).unwrap().data_type(), t, "{s}");
        }
        assert!(matches!(PType::parse("i32[]").unwrap().data_type(), DataType::List(_)));
        assert!(matches!(PType::parse("f32[3]").unwrap().data_type(), DataType::FixedSizeList(_, 3)));
        assert!(matches!(PType::parse("int[blockCount]"), Err(_)), "bare int is refused even with a suffix");
        assert!(matches!(PType::parse("uint[blockCount]").unwrap().data_type(), DataType::List(_)));
        let err = PType::parse("int").unwrap_err().to_string();
        assert!(err.contains("int32"), "{err}");
    }

    #[test]
    fn builds_scalars_lists_and_nulls() {
        let mut b = ColumnBuilder::new("sizes", PType::parse("u32[]").unwrap());
        for f in [&b"10,20,30,"[..], b".", b"5"] {
            b.push(f).unwrap();
        }
        let a = b.finish().unwrap();
        let l = a.as_any().downcast_ref::<ListArray>().unwrap();
        assert_eq!(l.value_length(0), 3);
        assert!(l.is_null(1));
        assert_eq!(l.value_length(2), 1);
        let mut f = ColumnBuilder::new("xyz", PType::parse("f32[3]").unwrap());
        f.push(b"1,2,3").unwrap();
        assert!(f.push(b"1,2").is_err(), "a fixed list holds exactly N");
        let mut s = ColumnBuilder::new("score", PType::parse("ushort").unwrap());
        s.push(b"7").unwrap();
        s.push(b".").unwrap();
        assert!(s.push(b"-1").is_err(), "a negative is not a UInt16");
        let a = s.finish().unwrap();
        assert_eq!(a.data_type(), &DataType::UInt16);
        assert!(a.is_null(1));
    }
}
