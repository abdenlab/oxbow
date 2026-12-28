//! A small expression language over the rows of a record batch, for the
//! `filter` predicate and the values of `with_column` and the `events`
//! weight: column references (dotted for struct fields, and each part
//! optionally quoted in backticks, as in ``info.`ExAC.Info.AN` ``),
//! literals, comparisons, boolean and bit operators, arithmetic, and null
//! tests. `and` and `or` follow three-valued logic. Integers are exact:
//! their range is that of `i128`, which holds every `int64` and `uint64`
//! value. A value that fits `i64` is held as one, which is the fast path;
//! only a value beyond it is held as `i128`.
//!
//! The Python module docstring of `oxbow.kernel`, section "Expressions",
//! describes the language for users.
//!
//! Precedence, loosest first: `||`; `&&`; `!`; comparisons
//! (`== != < <= > >=`); bit `|`; bit `&`; `+ -`; `* / %`; unary `-`;
//! postfix `is null` / `is not null`; primaries.

use std::sync::Arc;

use arrow_array::cast::AsArray;
use arrow_array::types::{Float32Type, Float64Type, Int8Type, Int16Type, Int32Type, Int64Type, UInt8Type, UInt16Type, UInt32Type, UInt64Type};
use arrow_array::{Array, ArrayRef, BooleanArray, Float64Array, RecordBatch};
use arrow_buffer::NullBuffer;
use arrow_schema::{DataType, Field};

use crate::{Error, Result};

#[derive(Debug, Clone, PartialEq)]
pub enum Value {
    Null,
    Bool(bool),
    /// An integer. `i128` holds every `int64` and every `uint64` value
    /// exactly.
    Int(i128),
    Float(f64),
    Str(String),
}

#[derive(Debug, Clone, PartialEq)]
enum Expr {
    Lit(Value),
    /// A column reference: its path of field names, and its text as the
    /// expression wrote it, for messages.
    Col(Vec<String>, String),
    Unary(char, Box<Expr>),
    Binary(String, Box<Expr>, Box<Expr>),
    IsNull(Box<Expr>, bool),
}

#[derive(Debug, Clone, PartialEq)]
enum Tok {
    Int(i128),
    Float(f64),
    Str(String),
    /// A name with no quoted part. It may be a literal or operator word.
    Ident(String),
    /// A name with at least one quoted part: its path and its source text.
    /// It is always a name.
    Name(Vec<String>, String),
    Op(String),
    LParen,
    RParen,
}

/// Text in double quotes for a message, as Python's `repr` would show it:
/// a character that is not printable is escaped as `\xNN`, `\uNNNN` or
/// `\UNNNNNNNN`, not in Rust's `\u{NN}` form.
struct Q<'a>(&'a str);

impl std::fmt::Display for Q<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        use std::fmt::Write;
        f.write_char('"')?;
        for c in self.0.chars() {
            match c {
                '"' => f.write_str("\\\"")?,
                '\\' => f.write_str("\\\\")?,
                '\n' => f.write_str("\\n")?,
                '\r' => f.write_str("\\r")?,
                '\t' => f.write_str("\\t")?,
                '\'' => f.write_char('\'')?,
                c if c.escape_debug().next() == Some('\\') => match u32::from(c) {
                    n @ 0..=0xff => write!(f, "\\x{n:02x}")?,
                    n @ 0x100..=0xffff => write!(f, "\\u{n:04x}")?,
                    n => write!(f, "\\U{n:08x}")?,
                },
                c => f.write_char(c)?,
            }
        }
        f.write_char('"')
    }
}

fn lex(src: &str) -> Result<Vec<Tok>> {
    let b = src.as_bytes();
    let mut i = 0;
    let mut out = Vec::new();
    let q = Q(src);
    // A position in a message counts characters, not bytes.
    let at = |i: usize| src[..i].chars().count();
    let bad = |i: usize| Error::InvalidInput(format!("bad character at {} in expression {q}", at(i)));
    let bare = |c: u8| c.is_ascii_alphanumeric() || c == b'_';
    while i < b.len() {
        let c = b[i];
        if c.is_ascii_whitespace() {
            i += 1;
        } else if c.is_ascii_digit() || (c == b'.' && b.get(i + 1).is_some_and(u8::is_ascii_digit)) {
            let s = i;
            let mut float = false;
            while i < b.len() && (b[i].is_ascii_digit() || b[i] == b'.' || b[i] == b'e' || b[i] == b'E' || ((b[i] == b'-' || b[i] == b'+') && matches!(b[i - 1], b'e' | b'E'))) {
                float |= matches!(b[i], b'.' | b'e' | b'E');
                i += 1;
            }
            let text = &src[s..i];
            if float {
                out.push(Tok::Float(text.parse().map_err(|_| bad(s))?));
            } else {
                // The text is digits only, so the parse fails only when the
                // literal is too large.
                match text.parse::<u64>() {
                    Ok(v) => out.push(Tok::Int(i128::from(v))),
                    Err(_) => return Err(Error::InvalidInput(format!("integer literal at {} is too large in expression {q}", at(s)))),
                }
            }
        } else if c.is_ascii_alphabetic() || c == b'_' || c == b'`' {
            // A name: parts joined by `.`. A part is bare (ASCII letters,
            // digits and `_`; the first part starts with a letter or `_`,
            // and a later one may be empty) or quoted in backticks.
            let s = i;
            let mut parts = Vec::new();
            let mut quoted = false;
            loop {
                if b.get(i) == Some(&b'`') {
                    let close = src[i + 1..].find('`').ok_or_else(|| Error::InvalidInput(format!("unterminated quoted name at {} in expression {q}", at(i))))?;
                    parts.push(src[i + 1..i + 1 + close].to_string());
                    i += close + 2;
                    quoted = true;
                } else {
                    let p = i;
                    while i < b.len() && bare(b[i]) {
                        i += 1;
                    }
                    parts.push(src[p..i].to_string());
                }
                if b.get(i) == Some(&b'.') {
                    i += 1;
                } else {
                    break;
                }
            }
            let text = src[s..i].to_string();
            out.push(if quoted { Tok::Name(parts, text) } else { Tok::Ident(text) });
        } else if c == b'\'' || c == b'"' {
            let s = i + 1;
            i += 1;
            while i < b.len() && b[i] != c {
                i += 1;
            }
            if i >= b.len() {
                return Err(Error::InvalidInput(format!("unterminated string in expression {q}")));
            }
            out.push(Tok::Str(src[s..i].to_string()));
            i += 1;
        } else if c == b'(' {
            out.push(Tok::LParen);
            i += 1;
        } else if c == b')' {
            out.push(Tok::RParen);
            i += 1;
        } else {
            let two = src.get(i..i + 2).unwrap_or("");
            if matches!(two, "==" | "!=" | "<=" | ">=" | "&&" | "||") {
                out.push(Tok::Op(two.to_string()));
                i += 2;
            } else if matches!(c, b'<' | b'>' | b'+' | b'-' | b'*' | b'/' | b'%' | b'&' | b'|' | b'!' | b'=') {
                out.push(Tok::Op((c as char).to_string()));
                i += 1;
            } else {
                return Err(bad(i));
            }
        }
    }
    Ok(out)
}

struct Parser<'s> {
    src: &'s str,
    toks: Vec<Tok>,
    pos: usize,
}

impl Parser<'_> {
    fn peek(&self) -> Option<&Tok> {
        self.toks.get(self.pos)
    }
    fn next(&mut self) -> Option<Tok> {
        let t = self.toks.get(self.pos).cloned();
        self.pos += 1;
        t
    }
    fn op(&mut self, ops: &[&str]) -> Option<String> {
        if let Some(Tok::Op(o)) = self.peek() {
            if ops.contains(&o.as_str()) {
                let o = o.clone();
                self.pos += 1;
                return Some(o);
            }
        }
        None
    }
    fn ident(&mut self, word: &str) -> bool {
        if matches!(self.peek(), Some(Tok::Ident(w)) if w == word) {
            self.pos += 1;
            true
        } else {
            false
        }
    }

    fn expr(&mut self) -> Result<Expr> {
        self.or()
    }
    fn or(&mut self) -> Result<Expr> {
        let mut l = self.and()?;
        while self.op(&["||"]).is_some() || self.ident("or") {
            l = Expr::Binary("||".into(), Box::new(l), Box::new(self.and()?));
        }
        Ok(l)
    }
    fn and(&mut self) -> Result<Expr> {
        let mut l = self.not()?;
        while self.op(&["&&"]).is_some() || self.ident("and") {
            l = Expr::Binary("&&".into(), Box::new(l), Box::new(self.not()?));
        }
        Ok(l)
    }
    fn not(&mut self) -> Result<Expr> {
        if self.op(&["!"]).is_some() || self.ident("not") {
            return Ok(Expr::Unary('!', Box::new(self.not()?)));
        }
        self.cmp()
    }
    fn cmp(&mut self) -> Result<Expr> {
        let l = self.bitor()?;
        if let Some(o) = self.op(&["==", "!=", "<", "<=", ">", ">=", "="]) {
            let o = if o == "=" { "==".to_string() } else { o };
            return Ok(Expr::Binary(o, Box::new(l), Box::new(self.bitor()?)));
        }
        Ok(l)
    }
    fn bitor(&mut self) -> Result<Expr> {
        let mut l = self.bitand()?;
        while self.op(&["|"]).is_some() {
            l = Expr::Binary("|".into(), Box::new(l), Box::new(self.bitand()?));
        }
        Ok(l)
    }
    fn bitand(&mut self) -> Result<Expr> {
        let mut l = self.add()?;
        while self.op(&["&"]).is_some() {
            l = Expr::Binary("&".into(), Box::new(l), Box::new(self.add()?));
        }
        Ok(l)
    }
    fn add(&mut self) -> Result<Expr> {
        let mut l = self.mul()?;
        while let Some(o) = self.op(&["+", "-"]) {
            l = Expr::Binary(o, Box::new(l), Box::new(self.mul()?));
        }
        Ok(l)
    }
    fn mul(&mut self) -> Result<Expr> {
        let mut l = self.unary()?;
        while let Some(o) = self.op(&["*", "/", "%"]) {
            l = Expr::Binary(o, Box::new(l), Box::new(self.unary()?));
        }
        Ok(l)
    }
    fn unary(&mut self) -> Result<Expr> {
        if self.op(&["-"]).is_some() {
            return Ok(Expr::Unary('-', Box::new(self.unary()?)));
        }
        self.postfix()
    }
    fn postfix(&mut self) -> Result<Expr> {
        let e = self.primary()?;
        if self.ident("is") {
            let negated = self.ident("not");
            if !self.ident("null") {
                return Err(Error::InvalidInput(format!("expected `null` after `is` in expression {}", Q(self.src))));
            }
            return Ok(Expr::IsNull(Box::new(e), negated));
        }
        Ok(e)
    }
    fn primary(&mut self) -> Result<Expr> {
        match self.next() {
            Some(Tok::Int(v)) => Ok(Expr::Lit(Value::Int(v))),
            Some(Tok::Float(v)) => Ok(Expr::Lit(Value::Float(v))),
            Some(Tok::Str(s)) => Ok(Expr::Lit(Value::Str(s))),
            Some(Tok::Ident(w)) => Ok(match w.as_str() {
                "null" | "NULL" => Expr::Lit(Value::Null),
                "true" | "TRUE" => Expr::Lit(Value::Bool(true)),
                "false" | "FALSE" => Expr::Lit(Value::Bool(false)),
                "nan" | "NaN" => Expr::Lit(Value::Float(f64::NAN)),
                _ => Expr::Col(w.split('.').map(String::from).collect(), w),
            }),
            Some(Tok::Name(path, text)) => Ok(Expr::Col(path, text)),
            Some(Tok::LParen) => {
                let e = self.expr()?;
                match self.next() {
                    Some(Tok::RParen) => Ok(e),
                    _ => Err(Error::InvalidInput(format!("expected `)` in expression {}", Q(self.src)))),
                }
            }
            None => Err(Error::InvalidInput(format!("unexpected end of expression {}", Q(self.src)))),
            Some(Tok::Op(o)) => Err(Error::InvalidInput(format!("unexpected `{o}` in expression {}", Q(self.src)))),
            Some(Tok::RParen) => Err(Error::InvalidInput(format!("unexpected `)` in expression {}", Q(self.src)))),
        }
    }
}

/// An integer beyond `i64`, kept as two halves so that [`V`] keeps an
/// alignment of 8 and a size of 24 bytes (an `i128` would make it 32).
#[derive(Debug, Clone, Copy, PartialEq)]
struct Wide {
    hi: i64,
    lo: u64,
}

impl Wide {
    fn get(self) -> i128 {
        (i128::from(self.hi) << 64) | i128::from(self.lo)
    }
    /// The value as `f64`. Out of line, since converting an `i128` is a
    /// library call whose code would slow down the callers' common paths.
    #[cold]
    #[inline(never)]
    fn to_f64(self) -> f64 {
        self.get() as f64
    }
}

/// A value during evaluation: strings borrow from the batch or from the
/// expression's literals. An integer is `Int` when it fits `i64` and
/// `Wide` only when it does not, so each integer has one form and the
/// derived `PartialEq` is exact.
#[derive(Debug, Clone, Copy, PartialEq)]
enum V<'a> {
    Null,
    Bool(bool),
    Int(i64),
    Wide(Wide),
    Float(f64),
    Str(&'a str),
}

const _: () = assert!(std::mem::size_of::<V<'static>>() == 24);

/// An integer as a value, in its one form.
fn int(v: i128) -> V<'static> {
    match i64::try_from(v) {
        Ok(i) => V::Int(i),
        Err(_) => V::Wide(Wide { hi: (v >> 64) as i64, lo: v as u64 }),
    }
}

impl V<'_> {
    // Always inlined: with the `Wide` arm, the compiler otherwise leaves it
    // out of line, which costs about 10% on `with_column`.
    #[inline(always)]
    fn as_f64(self) -> Option<f64> {
        match self {
            V::Float(f) => Some(f),
            V::Int(i) => Some(i as f64),
            V::Null | V::Str(_) => None,
            V::Bool(b) => Some(if b { 1.0 } else { 0.0 }),
            V::Wide(w) => Some(w.to_f64()),
        }
    }
    /// An integer value as `i128`.
    fn wide(self) -> Option<i128> {
        match self {
            V::Int(i) => Some(i128::from(i)),
            V::Wide(w) => Some(w.get()),
            _ => None,
        }
    }
    /// The kind of value, for messages.
    fn kind(self) -> &'static str {
        match self {
            V::Null => "null",
            V::Bool(_) => "a bool",
            V::Int(_) | V::Wide(_) => "an integer",
            V::Float(_) => "a float",
            V::Str(_) => "a string",
        }
    }
    fn truthy(self) -> bool {
        match self {
            V::Bool(b) => b,
            V::Int(i) => i != 0,
            V::Wide(_) => true,
            V::Float(f) => f != 0.0 && !f.is_nan(),
            V::Str(s) => !s.is_empty(),
            V::Null => false,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Op {
    Or,
    And,
    Eq,
    Ne,
    Lt,
    Le,
    Gt,
    Ge,
    BitOr,
    BitAnd,
    Add,
    Sub,
    Mul,
    Div,
    Rem,
}

impl Op {
    fn parse(op: &str) -> Result<Self> {
        Ok(match op {
            "||" => Op::Or,
            "&&" => Op::And,
            "==" => Op::Eq,
            "!=" => Op::Ne,
            "<" => Op::Lt,
            "<=" => Op::Le,
            ">" => Op::Gt,
            ">=" => Op::Ge,
            "|" => Op::BitOr,
            "&" => Op::BitAnd,
            "+" => Op::Add,
            "-" => Op::Sub,
            "*" => Op::Mul,
            "/" => Op::Div,
            "%" => Op::Rem,
            other => return Err(Error::InvalidInput(format!("unknown operator {other}"))),
        })
    }
    fn name(self) -> &'static str {
        match self {
            Op::Or => "||",
            Op::And => "&&",
            Op::Eq => "==",
            Op::Ne => "!=",
            Op::Lt => "<",
            Op::Le => "<=",
            Op::Gt => ">",
            Op::Ge => ">=",
            Op::BitOr => "|",
            Op::BitAnd => "&",
            Op::Add => "+",
            Op::Sub => "-",
            Op::Mul => "*",
            Op::Div => "/",
            Op::Rem => "%",
        }
    }
}

/// An expression with operators decoded and column references resolved to
/// positions in [`Compiled::columns`].
enum Node {
    /// A literal other than a string, in its evaluated form.
    Const(V<'static>),
    Str(String),
    Col(usize),
    Not(Box<Node>),
    Neg(Box<Node>),
    IsNull(Box<Node>, bool),
    Bin(Op, Box<Node>, Box<Node>),
}

/// A column resolved against a batch, readable per row without copying
/// strings: numbers are widened once, strings and dictionary values are
/// borrowed.
enum Column<'a> {
    Int(arrow_array::Int64Array),
    UInt(&'a arrow_array::UInt64Array),
    Float(Float64Array),
    Bool(&'a BooleanArray),
    Str(&'a arrow_array::StringArray),
    LargeStr(&'a arrow_array::LargeStringArray),
    StrView(&'a arrow_array::StringViewArray),
    /// A dictionary: the null test is on `array`, and a row's value is
    /// `values` at its key.
    Dict { array: &'a dyn Array, values: Box<Column<'a>>, keys: Vec<usize> },
    /// A struct field: null where a struct on its path is null.
    Masked { nulls: NullBuffer, inner: Box<Column<'a>> },
}

impl<'a> Column<'a> {
    fn get(&self, row: usize) -> V<'a> {
        match self {
            Column::Int(a) => if a.is_null(row) { V::Null } else { V::Int(a.value(row)) },
            Column::UInt(a) => if a.is_null(row) { V::Null } else { int(i128::from(a.value(row))) },
            Column::Float(a) => if a.is_null(row) { V::Null } else { V::Float(a.value(row)) },
            Column::Bool(a) => if a.is_null(row) { V::Null } else { V::Bool(a.value(row)) },
            Column::Str(a) => if a.is_null(row) { V::Null } else { V::Str(a.value(row)) },
            Column::LargeStr(a) => if a.is_null(row) { V::Null } else { V::Str(a.value(row)) },
            Column::StrView(a) => if a.is_null(row) { V::Null } else { V::Str(a.value(row)) },
            Column::Dict { array, values, keys } => if array.is_null(row) { V::Null } else { values.get(keys[row]) },
            Column::Masked { nulls, inner } => if nulls.is_null(row) { V::Null } else { inner.get(row) },
        }
    }
}

/// Resolve a column reference: `path` is its field names, and `text` is the
/// reference as the expression wrote it.
fn resolve<'a>(batch: &'a RecordBatch, path: &[String], text: &str) -> Result<Column<'a>> {
    let (first, rest) = path.split_first().expect("a name has at least one part");
    let mut array: &'a ArrayRef = batch.column_by_name(first).ok_or_else(|| Error::InvalidInput(format!("no column {}", Q(first))))?;
    // A field of a null struct row is null, whatever the child array holds
    // there, so the nulls of each struct on the path are kept.
    let mut nulls: Option<NullBuffer> = None;
    for part in rest {
        let s = array.as_struct_opt().ok_or_else(|| Error::InvalidInput(format!("{}: not a struct", Q(text))))?;
        nulls = NullBuffer::union(nulls.as_ref(), s.nulls());
        array = s.column_by_name(part).ok_or_else(|| Error::InvalidInput(format!("no field {} in {}", Q(part), Q(text))))?;
    }
    let column = column_of(array, text)?;
    Ok(match nulls {
        Some(nulls) if nulls.null_count() > 0 => Column::Masked { nulls, inner: Box::new(column) },
        _ => column,
    })
}

/// Read `array` as a column of an expression, or refuse its type.
fn column_of<'a>(array: &'a ArrayRef, text: &str) -> Result<Column<'a>> {
    use arrow_array::types::Int64Type as I;
    Ok(match array.data_type() {
        DataType::Int8 => Column::Int(array.as_primitive::<Int8Type>().unary::<_, I>(i64::from)),
        DataType::Int16 => Column::Int(array.as_primitive::<Int16Type>().unary::<_, I>(i64::from)),
        DataType::Int32 => Column::Int(array.as_primitive::<Int32Type>().unary::<_, I>(i64::from)),
        DataType::Int64 => Column::Int(array.as_primitive::<Int64Type>().clone()),
        DataType::UInt8 => Column::Int(array.as_primitive::<UInt8Type>().unary::<_, I>(i64::from)),
        DataType::UInt16 => Column::Int(array.as_primitive::<UInt16Type>().unary::<_, I>(i64::from)),
        DataType::UInt32 => Column::Int(array.as_primitive::<UInt32Type>().unary::<_, I>(i64::from)),
        DataType::UInt64 => Column::UInt(array.as_primitive::<UInt64Type>()),
        DataType::Float32 => Column::Float(array.as_primitive::<Float32Type>().unary::<_, Float64Type>(f64::from)),
        DataType::Float64 => Column::Float(array.as_primitive::<Float64Type>().clone()),
        DataType::Boolean => Column::Bool(array.as_boolean()),
        DataType::Utf8 => Column::Str(array.as_string::<i32>()),
        DataType::LargeUtf8 => Column::LargeStr(array.as_string::<i64>()),
        DataType::Utf8View => Column::StrView(array.as_string_view()),
        DataType::Dictionary(..) => {
            let d = array.as_any_dictionary();
            // A dictionary of a type that expressions do not read is refused
            // with the dictionary's own type in the message.
            let values = column_of(d.values(), text).map_err(|_| unsupported(text, array.data_type()))?;
            Column::Dict { array: array.as_ref(), values: Box::new(values), keys: crate::columns::dict_keys(d) }
        }
        other => return Err(unsupported(text, other)),
    })
}
fn unsupported(text: &str, t: &DataType) -> Error {
    Error::InvalidInput(format!("{} has type {t}, which expressions do not support", Q(text)))
}

/// A parsed expression bound to a batch's columns.
pub struct Compiled<'a> {
    src: String,
    node: Node,
    columns: Vec<Column<'a>>,
}

impl<'a> Compiled<'a> {
    pub fn new(src: &str, batch: &'a RecordBatch) -> Result<Self> {
        let toks = lex(src)?;
        let mut p = Parser { src, toks, pos: 0 };
        let expr = p.expr()?;
        if p.pos < p.toks.len() {
            return Err(Error::InvalidInput(format!("trailing input in expression {}", Q(src))));
        }
        let mut names = Vec::new();
        let node = compile(expr, &mut names)?;
        let columns = names.iter().map(|(path, text)| resolve(batch, path, text)).collect::<Result<Vec<_>>>()?;
        Ok(Self { src: src.to_string(), node, columns })
    }

    /// The expression as a predicate over every row.
    pub fn mask(&self, n: usize) -> Result<BooleanArray> {
        (0..n).map(|r| eval(&self.node, r, &self.columns).map(|v| Some(v.truthy()))).collect::<Result<BooleanArray>>().map_err(|e| self.context(e))
    }

    /// The expression as a numeric column over every row (null where it is
    /// null or not numeric).
    pub fn numbers(&self, n: usize) -> Result<Float64Array> {
        (0..n).map(|r| eval(&self.node, r, &self.columns).map(|v| v.as_f64())).collect::<Result<Float64Array>>().map_err(|e| self.context(e))
    }

    /// An evaluation error, with the expression in its message as the
    /// parser's messages have it.
    fn context(&self, e: Error) -> Error {
        match e {
            Error::InvalidInput(m) => Error::InvalidInput(format!("{m} in expression {}", Q(&self.src))),
            e => e,
        }
    }
}

/// Decode operators and number the columns an expression references, in
/// order of first use.
fn compile(e: Expr, names: &mut Vec<(Vec<String>, String)>) -> Result<Node> {
    Ok(match e {
        Expr::Lit(v) => match v {
            Value::Null => Node::Const(V::Null),
            Value::Bool(b) => Node::Const(V::Bool(b)),
            Value::Int(i) => Node::Const(int(i)),
            Value::Float(f) => Node::Const(V::Float(f)),
            Value::Str(s) => Node::Str(s),
        },
        Expr::Col(path, text) => Node::Col(match names.iter().position(|(m, _)| *m == path) {
            Some(i) => i,
            None => {
                names.push((path, text));
                names.len() - 1
            }
        }),
        Expr::Unary('!', a) => Node::Not(Box::new(compile(*a, names)?)),
        Expr::Unary('-', a) => Node::Neg(Box::new(compile(*a, names)?)),
        Expr::Unary(op, _) => return Err(Error::InvalidInput(format!("unknown unary {op}"))),
        Expr::IsNull(a, negated) => Node::IsNull(Box::new(compile(*a, names)?), negated),
        Expr::Binary(op, a, b) => Node::Bin(Op::parse(&op)?, Box::new(compile(*a, names)?), Box::new(compile(*b, names)?)),
    })
}

/// `op` on two integers that fit `i64`: the common case, kept out of
/// `i128`. `None` for an operator that integers do not keep exact (`/`).
fn int64(op: Op, x: i64, y: i64) -> Option<V<'static>> {
    Some(match op {
        Op::Eq => V::Bool(x == y),
        Op::Ne => V::Bool(x != y),
        Op::Lt => V::Bool(x < y),
        Op::Le => V::Bool(x <= y),
        Op::Gt => V::Bool(x > y),
        Op::Ge => V::Bool(x >= y),
        Op::BitAnd => V::Int(x & y),
        Op::BitOr => V::Int(x | y),
        Op::Rem if y == 0 => V::Null,
        // Only `i64::MIN % -1` overflows, and its result is 0.
        Op::Rem => V::Int(x.checked_rem(y).unwrap_or(0)),
        Op::Add => match x.checked_add(y) {
            Some(v) => V::Int(v),
            None => beyond_i64(op, x, y),
        },
        Op::Sub => match x.checked_sub(y) {
            Some(v) => V::Int(v),
            None => beyond_i64(op, x, y),
        },
        Op::Mul => match x.checked_mul(y) {
            Some(v) => V::Int(v),
            None => beyond_i64(op, x, y),
        },
        _ => return None,
    })
}

/// `+`, `-` or `*` of two `i64` integers whose result is beyond `i64`; it
/// always fits `i128`. Out of line, so that the common path stays small.
#[cold]
#[inline(never)]
fn beyond_i64(op: Op, x: i64, y: i64) -> V<'static> {
    let (x, y) = (i128::from(x), i128::from(y));
    int(match op {
        Op::Add => x + y,
        Op::Sub => x - y,
        _ => x * y,
    })
}

/// `op` on two integers when either is beyond `i64`. A result beyond `i128`
/// is computed as floating point instead, so it never wraps.
fn int128(op: Op, x: i128, y: i128) -> Option<V<'static>> {
    let float = |f: fn(f64, f64) -> f64| V::Float(f(x as f64, y as f64));
    Some(match op {
        Op::Eq => V::Bool(x == y),
        Op::Ne => V::Bool(x != y),
        Op::Lt => V::Bool(x < y),
        Op::Le => V::Bool(x <= y),
        Op::Gt => V::Bool(x > y),
        Op::Ge => V::Bool(x >= y),
        Op::BitAnd => int(x & y),
        Op::BitOr => int(x | y),
        Op::Rem if y == 0 => V::Null,
        Op::Rem => x.checked_rem(y).map_or_else(|| float(|a, b| a % b), int),
        Op::Add => x.checked_add(y).map_or_else(|| float(|a, b| a + b), int),
        Op::Sub => x.checked_sub(y).map_or_else(|| float(|a, b| a - b), int),
        Op::Mul => x.checked_mul(y).map_or_else(|| float(|a, b| a * b), int),
        _ => return None,
    })
}

fn eval<'s>(e: &'s Node, row: usize, cols: &[Column<'s>]) -> Result<V<'s>> {
    Ok(match e {
        Node::Const(v) => *v,
        Node::Str(s) => V::Str(s),
        Node::Col(i) => cols[*i].get(row),
        Node::IsNull(a, negated) => V::Bool((eval(a, row, cols)? == V::Null) != *negated),
        Node::Not(a) => match eval(a, row, cols)? {
            V::Null => V::Null,
            v => V::Bool(!v.truthy()),
        },
        Node::Neg(a) => match eval(a, row, cols)? {
            V::Int(i) => i.checked_neg().map_or_else(|| int(-i128::from(i)), V::Int),
            V::Wide(w) => w.get().checked_neg().map_or_else(|| V::Float(-w.to_f64()), int),
            V::Float(f) => V::Float(-f),
            V::Null => V::Null,
            v => return Err(Error::InvalidInput(format!("cannot negate {}", v.kind()))),
        },
        Node::Bin(Op::And, a, b) => {
            let l = eval(a, row, cols)?;
            if l != V::Null && !l.truthy() {
                V::Bool(false)
            } else {
                let r = eval(b, row, cols)?;
                if r != V::Null && !r.truthy() { V::Bool(false) } else if r == V::Null || l == V::Null { V::Null } else { V::Bool(true) }
            }
        }
        Node::Bin(Op::Or, a, b) => {
            let l = eval(a, row, cols)?;
            if l != V::Null && l.truthy() {
                V::Bool(true)
            } else {
                let r = eval(b, row, cols)?;
                if r != V::Null && r.truthy() { V::Bool(true) } else if r == V::Null || l == V::Null { V::Null } else { V::Bool(false) }
            }
        }
        Node::Bin(op, a, b) => {
            let op = *op;
            let l = eval(a, row, cols)?;
            let r = eval(b, row, cols)?;
            // The common cases come first and stay small; the rest is in
            // `mixed`.
            let (x, y) = match (l, r) {
                (V::Int(x), V::Int(y)) => match int64(op, x, y) {
                    Some(v) => return Ok(v),
                    None => (x as f64, y as f64),
                },
                (V::Float(x), V::Float(y)) => (x, y),
                (V::Float(x), V::Int(y)) => (x, y as f64),
                (V::Int(x), V::Float(y)) => (x as f64, y),
                (V::Null, _) | (_, V::Null) => return Ok(V::Null),
                _ => return mixed(op, l, r),
            };
            float(op, x, y, l, r)?
        }
    })
}

/// `op` on two values that are not both numbers of the fast path in
/// `eval`: strings, bools, and integers beyond `i64`. Out of line, so that
/// the fast path stays small.
#[inline(never)]
fn mixed<'s>(op: Op, l: V<'s>, r: V<'s>) -> Result<V<'s>> {
    if let (Some(x), Some(y)) = (l.wide(), r.wide())
        && let Some(v) = int128(op, x, y)
    {
        return Ok(v);
    }
    Ok(match (op, l, r) {
        (Op::Eq, V::Str(x), V::Str(y)) => V::Bool(x == y),
        (Op::Ne, V::Str(x), V::Str(y)) => V::Bool(x != y),
        (Op::Lt, V::Str(x), V::Str(y)) => V::Bool(x < y),
        (Op::Le, V::Str(x), V::Str(y)) => V::Bool(x <= y),
        (Op::Gt, V::Str(x), V::Str(y)) => V::Bool(x > y),
        (Op::Ge, V::Str(x), V::Str(y)) => V::Bool(x >= y),
        _ => match (l.as_f64(), r.as_f64()) {
            (Some(x), Some(y)) => float(op, x, y, l, r)?,
            _ => return Err(Error::InvalidInput(format!("cannot apply {} to {} and {}", op.name(), l.kind(), r.kind()))),
        },
    })
}

/// `op` in floating point. `l` and `r` are the operands as they were, for
/// the message when `op` takes integers only.
#[inline]
fn float<'s>(op: Op, x: f64, y: f64, l: V<'s>, r: V<'s>) -> Result<V<'s>> {
    Ok(match op {
        Op::Eq => V::Bool(x == y),
        Op::Ne => V::Bool(x != y),
        Op::Lt => V::Bool(x < y),
        Op::Le => V::Bool(x <= y),
        Op::Gt => V::Bool(x > y),
        Op::Ge => V::Bool(x >= y),
        Op::Add => V::Float(x + y),
        Op::Sub => V::Float(x - y),
        Op::Mul => V::Float(x * y),
        Op::Div => V::Float(x / y),
        Op::Rem => V::Float(x % y),
        Op::BitAnd | Op::BitOr => return Err(integers_only(op, l, r)),
        Op::And | Op::Or => unreachable!("`and` and `or` are evaluated in `eval`"),
    })
}

#[cold]
fn integers_only(op: Op, l: V<'_>, r: V<'_>) -> Error {
    Error::InvalidInput(format!("{} takes two integers, not {} and {}", op.name(), l.kind(), r.kind()))
}

/// Keep the rows for which `filter` is true.
pub fn filter_batch(batch: &RecordBatch, filter: &str) -> Result<RecordBatch> {
    let mask = Compiled::new(filter, batch)?.mask(batch.num_rows())?;
    Ok(arrow_select::filter::filter_record_batch(batch, &mask)?)
}

/// Evaluate `expr` per row as a `Float64` column named `name`. The column
/// is added after the input's columns, or, if the input has a column of
/// that name, replaces it in the same position. The expression reads the
/// input, so it can read the column it replaces.
pub fn with_value_column(batch: &RecordBatch, expr: &str, name: &str) -> Result<RecordBatch> {
    let values: ArrayRef = Arc::new(Compiled::new(expr, batch)?.numbers(batch.num_rows())?);
    let field = Arc::new(Field::new(name, DataType::Float64, true));
    let mut fields: Vec<Arc<Field>> = batch.schema().fields().iter().cloned().collect();
    let mut columns: Vec<ArrayRef> = batch.columns().to_vec();
    match batch.schema().index_of(name) {
        Ok(i) => {
            fields[i] = field;
            columns[i] = values;
        }
        Err(_) => {
            fields.push(field);
            columns.push(values);
        }
    }
    // The input's schema metadata is kept, as `filter` keeps it.
    let schema = arrow_schema::Schema::new_with_metadata(fields, batch.schema().metadata().clone());
    Ok(RecordBatch::try_new(Arc::new(schema), columns)?)
}

#[cfg(test)]
mod tests {
    use super::*;
    use arrow_array::{Int64Array, StringArray, UInt16Array};

    fn batch() -> RecordBatch {
        RecordBatch::try_from_iter(vec![
            ("flags", Arc::new(UInt16Array::from(vec![0, 4, 16, 1024])) as ArrayRef),
            ("mapq", Arc::new(Int64Array::from(vec![Some(60), Some(0), None, Some(30)])) as ArrayRef),
            ("chrom", Arc::new(StringArray::from(vec!["chr1", "chr1", "chr2", "chr2"])) as ArrayRef),
        ])
        .unwrap()
    }

    #[test]
    fn predicates_and_values() {
        let b = batch();
        let m = Compiled::new("flags & 4 == 0 && mapq >= 30", &b).unwrap().mask(4).unwrap();
        assert_eq!(m.iter().map(|v| v.unwrap()).collect::<Vec<_>>(), [true, false, false, true]);
        let m = Compiled::new("mapq is null or chrom == 'chr2'", &b).unwrap().mask(4).unwrap();
        assert_eq!(m.iter().map(|v| v.unwrap()).collect::<Vec<_>>(), [false, false, true, true]);
        let v = Compiled::new("(mapq + 1) * 2 / 4", &b).unwrap().numbers(4).unwrap();
        assert_eq!(v.iter().collect::<Vec<_>>(), [Some(30.5), Some(0.5), None, Some(15.5)]);
        let v = Compiled::new("!(flags & 1024) ", &b).unwrap().mask(4).unwrap();
        assert_eq!(v.iter().map(|v| v.unwrap()).collect::<Vec<_>>(), [true, true, true, false]);
        assert_eq!(filter_batch(&b, "chrom == 'chr1'").unwrap().num_rows(), 2);
        assert!(Compiled::new("nope > 1", &b).is_err());
        assert!(Compiled::new("mapq >", &b).is_err());
    }

    fn one_row() -> RecordBatch {
        RecordBatch::try_from_iter(vec![("x", Arc::new(Int64Array::from(vec![1])) as ArrayRef)]).unwrap()
    }

    fn kept(expr: &str, b: &RecordBatch) -> Vec<bool> {
        Compiled::new(expr, b).unwrap().mask(b.num_rows()).unwrap().iter().map(Option::unwrap).collect()
    }

    fn values(expr: &str, b: &RecordBatch) -> Vec<Option<f64>> {
        Compiled::new(expr, b).unwrap().numbers(b.num_rows()).unwrap().iter().collect()
    }

    fn error(expr: &str, b: &RecordBatch) -> String {
        match Compiled::new(expr, b) {
            Err(Error::InvalidInput(m)) => m,
            Err(e) => panic!("{expr}: unexpected error {e}"),
            Ok(_) => panic!("{expr}: no error"),
        }
    }

    /// The value of a condition, read through `is null` so that null is seen.
    fn truth(expr: &str) -> Option<bool> {
        let b = one_row();
        if kept(&format!("({expr}) is null"), &b)[0] { None } else { Some(kept(expr, &b)[0]) }
    }

    #[test]
    fn three_valued_and_or() {
        // `and` follows three-valued logic, as `or` does.
        let words = [("true", Some(true)), ("false", Some(false)), ("null", None)];
        for (l, lv) in words {
            for (r, rv) in words {
                let and = match (lv, rv) {
                    (Some(false), _) | (_, Some(false)) => Some(false),
                    (Some(true), Some(true)) => Some(true),
                    _ => None,
                };
                let or = match (lv, rv) {
                    (Some(true), _) | (_, Some(true)) => Some(true),
                    (Some(false), Some(false)) => Some(false),
                    _ => None,
                };
                assert_eq!(truth(&format!("{l} and {r}")), and, "{l} and {r}");
                assert_eq!(truth(&format!("{l} or {r}")), or, "{l} or {r}");
            }
        }
        // The right side is still not evaluated when the left side decides.
        assert_eq!(kept("false and 'a' + 1", &one_row()), [false]);
    }

    #[test]
    fn exact_integers() {
        use arrow_array::UInt64Array;
        // A uint64 value above the largest int64 does not wrap.
        let u = RecordBatch::try_from_iter(vec![("u", Arc::new(UInt64Array::from(vec![u64::MAX, 1u64 << 63, 5])) as ArrayRef)]).unwrap();
        assert_eq!(kept("u > 0", &u), [true, true, true]);
        assert_eq!(kept("u == 18446744073709551615", &u), [true, false, false]);
        assert_eq!(kept("u - 1 > 18446744073709551613", &u), [true, false, false]);
        assert_eq!(values("u & 9223372036854775808", &u), [Some(9223372036854775808.0), Some(9223372036854775808.0), Some(0.0)]);
        assert_eq!(values("u", &u)[0], Some(u64::MAX as f64));
        // An integer literal is exact, and so is a comparison of two
        // integers.
        let b = one_row();
        assert_eq!(values("9007199254740993 - 9007199254740992", &b), [Some(1.0)]);
        let a = RecordBatch::try_from_iter(vec![
            ("a", Arc::new(Int64Array::from(vec![(1i64 << 53) + 1, i64::MAX, i64::MIN])) as ArrayRef),
            ("b", Arc::new(Int64Array::from(vec![1i64 << 53, 0, 0])) as ArrayRef),
        ])
        .unwrap();
        assert_eq!(kept("a == 9007199254740993", &a), [true, false, false]);
        assert_eq!(kept("a == 9007199254740992", &a), [false, false, false]);
        assert_eq!(kept("a == b", &a), [false, false, false]);
        // Arithmetic at the int64 limits does not wrap.
        assert_eq!(kept("a + 1 > a", &a), [true, true, true]);
        assert_eq!(values("a + 1", &a)[1], Some(9223372036854775808.0));
        assert_eq!(values("-a", &a)[2], Some(9223372036854775808.0));
        assert_eq!(values("a % -1", &a), [Some(0.0), Some(0.0), Some(0.0)]);
        assert_eq!(kept("-a == 9223372036854775808", &a), [false, false, true]);
        // A product beyond i128 is computed as floating point.
        let big = values("18446744073709551615 * 18446744073709551615 * 18446744073709551615", &b)[0].unwrap();
        assert!((big / (u64::MAX as f64).powi(3) - 1.0).abs() < 1e-12);
        // A literal above the largest uint64 is an error with its position.
        assert_eq!(error("x + 18446744073709551616", &b), "integer literal at 4 is too large in expression \"x + 18446744073709551616\"");
        // Floats are unchanged: a mix with a float, and `/`, are floating
        // point.
        assert_eq!(values("7 / 2", &b), [Some(3.5)]);
        assert_eq!(kept("9007199254740993 == 9007199254740992.0", &b), [true]);
    }

    #[test]
    fn string_views_and_dictionaries() {
        use arrow_array::types::Int32Type;
        use arrow_array::{DictionaryArray, LargeStringArray, StringViewArray};
        let view = StringViewArray::from(vec![Some("x"), None, Some("y")]);
        let dict_view = DictionaryArray::<Int32Type>::try_new(arrow_array::Int32Array::from(vec![Some(1), Some(0), None]), Arc::new(StringViewArray::from(vec!["x", "y"]))).unwrap();
        let dict_large = DictionaryArray::<Int32Type>::try_new(arrow_array::Int32Array::from(vec![Some(1), Some(0), Some(1)]), Arc::new(LargeStringArray::from(vec!["x", "y"]))).unwrap();
        let dict_int = DictionaryArray::<Int32Type>::try_new(arrow_array::Int32Array::from(vec![Some(1), None, Some(0)]), Arc::new(Int64Array::from(vec![10, 20]))).unwrap();
        let b = RecordBatch::try_from_iter(vec![
            ("v", Arc::new(view) as ArrayRef),
            ("dv", Arc::new(dict_view) as ArrayRef),
            ("dl", Arc::new(dict_large) as ArrayRef),
            ("di", Arc::new(dict_int) as ArrayRef),
        ])
        .unwrap();
        assert_eq!(kept("v == 'y'", &b), [false, false, true]);
        assert_eq!(kept("v is null", &b), [false, true, false]);
        assert_eq!(kept("dv == 'y'", &b), [true, false, false]);
        assert_eq!(kept("dv is null", &b), [false, false, true]);
        assert_eq!(kept("dl == 'y'", &b), [true, false, true]);
        assert_eq!(values("di + 1", &b), [Some(21.0), None, Some(11.0)]);
        // A dictionary of a type that expressions do not read is refused.
        let bin = DictionaryArray::<Int32Type>::try_new(arrow_array::Int32Array::from(vec![0]), Arc::new(arrow_array::BinaryArray::from(vec![b"x".as_ref()]))).unwrap();
        let b = RecordBatch::try_from_iter(vec![("d", Arc::new(bin) as ArrayRef)]).unwrap();
        assert_eq!(error("d", &b), "\"d\" has type Dictionary(Int32, Binary), which expressions do not support");
    }

    #[test]
    fn quoted_names() {
        use arrow_array::StructArray;
        let inner = StructArray::from(vec![
            (Arc::new(Field::new("x.y", DataType::Int64, true)), Arc::new(Int64Array::from(vec![1, 2])) as ArrayRef),
            (Arc::new(Field::new("a", DataType::Int64, true)), Arc::new(Int64Array::from(vec![3, 4])) as ArrayRef),
        ]);
        let b = RecordBatch::try_from_iter(vec![
            ("a-b", Arc::new(Int64Array::from(vec![0, 1])) as ArrayRef),
            ("s", Arc::new(inner) as ArrayRef),
            ("null", Arc::new(Int64Array::from(vec![1, 0])) as ArrayRef),
            ("not", Arc::new(Int64Array::from(vec![1, 0])) as ArrayRef),
            ("é and ü", Arc::new(Int64Array::from(vec![0, 7])) as ArrayRef),
            ("", Arc::new(Int64Array::from(vec![5, 0])) as ArrayRef),
        ])
        .unwrap();
        assert_eq!(kept("`a-b` > 0", &b), [false, true]);
        assert_eq!(kept("s.`a` == 4", &b), [false, true]);
        assert_eq!(kept("`s`.a == 4", &b), [false, true]);
        assert_eq!(kept("`s`.`a` == 4", &b), [false, true]);
        assert_eq!(kept("s.`x.y` == 2", &b), [false, true]);
        // A quoted literal or operator word is a name.
        assert_eq!(kept("`null`", &b), [true, false]);
        assert_eq!(kept("null", &b), [false, false]);
        assert_eq!(kept("`not` > 0", &b), [true, false]);
        assert_eq!(kept("`é and ü` == 7", &b), [false, true]);
        // An empty quoted name names the column "".
        assert_eq!(kept("`` == 5", &b), [true, false]);
        // A name is shown in a message as the expression wrote it.
        assert_eq!(error("s.`x.y`.z", &b), "\"s.`x.y`.z\": not a struct");
        assert_eq!(error("s.`q`", &b), "no field \"q\" in \"s.`q`\"");
        assert_eq!(error("`nope` > 1", &b), "no column \"nope\"");
        assert_eq!(error("s.b", &b), "no field \"b\" in \"s.b\"");
        // An unterminated backtick gives its position.
        assert_eq!(error("a`", &b), "unterminated quoted name at 1 in expression \"a`\"");
        assert_eq!(error("s.`a", &b), "unterminated quoted name at 2 in expression \"s.`a\"");
        // A quoted part not joined by `.` starts a new name.
        assert_eq!(error("a`b`", &b), "trailing input in expression \"a`b`\"");
        // An unquoted name keeps its rules: ASCII only.
        assert_eq!(error("é > 1", &b), "bad character at 0 in expression \"é > 1\"");
    }

    #[test]
    fn parser_messages() {
        // The parser names the token, not its Rust form.
        let b = one_row();
        assert_eq!(error("x >", &b), "unexpected end of expression \"x >\"");
        assert_eq!(error("", &b), "unexpected end of expression \"\"");
        assert_eq!(error(")", &b), "unexpected `)` in expression \")\"");
        assert_eq!(error("not > 0", &b), "unexpected `>` in expression \"not > 0\"");
    }

    #[test]
    fn integers_beyond_i64() {
        // Values beyond `i64` are exact in every operation, and a result
        // that comes back into `i64` is the same value as any other.
        use arrow_array::UInt64Array;
        let u = RecordBatch::try_from_iter(vec![("u", Arc::new(UInt64Array::from(vec![u64::MAX, 5])) as ArrayRef)]).unwrap();
        assert_eq!(kept("u - 18446744073709551610 == 5", &u), [true, false]);
        assert_eq!(kept("u % 10 == 5", &u), [true, true]);
        assert_eq!(kept("u | 1 == u", &u), [true, true]);
        assert_eq!(kept("-u < 0", &u), [true, true]);
        assert_eq!(kept("u * 2 > u", &u), [true, true]);
        assert_eq!(kept("u > 5.0", &u), [true, false]);
        assert_eq!(values("u / 5", &u), [Some(u64::MAX as f64 / 5.0), Some(1.0)]);
        let b = one_row();
        assert_eq!(kept("18446744073709551615 * 18446744073709551615 / 18446744073709551615 == 18446744073709551615", &b), [true]);
        assert_eq!(values("(18446744073709551615 * 4) % 7", &b), [Some(((u64::MAX as i128 * 4) % 7) as f64)]);
    }

    #[test]
    fn a_null_struct_row_has_null_fields() {
        use arrow_array::StructArray;
        use arrow_buffer::NullBuffer;
        // The child array holds 2 in the null row; the expression sees null.
        let inner = StructArray::new(
            vec![Arc::new(Field::new("a", DataType::Int64, true))].into(),
            vec![Arc::new(Int64Array::from(vec![1, 2])) as ArrayRef],
            Some(NullBuffer::from(vec![true, false])),
        );
        let outer = StructArray::new(vec![Arc::new(Field::new("s", inner.data_type().clone(), true))].into(), vec![Arc::new(inner) as ArrayRef], None);
        let b = RecordBatch::try_from_iter(vec![("info", Arc::new(outer) as ArrayRef)]).unwrap();
        assert_eq!(kept("info.s.a is null", &b), [false, true]);
        assert_eq!(kept("info.s.`a` == 2", &b), [false, false]);
        assert_eq!(values("info.s.a", &b), [Some(1.0), None]);
    }

    #[test]
    fn evaluation_messages() {
        // A message names kinds of values, not their Rust form, and
        // gives the expression.
        let b = RecordBatch::try_from_iter(vec![
            ("s", Arc::new(StringArray::from(vec!["a"])) as ArrayRef),
            ("x", Arc::new(Int64Array::from(vec![1])) as ArrayRef),
            ("f", Arc::new(arrow_array::BooleanArray::from(vec![true])) as ArrayRef),
        ])
        .unwrap();
        let eval_error = |expr: &str| match Compiled::new(expr, &b).unwrap().numbers(1) {
            Err(Error::InvalidInput(m)) => m,
            other => panic!("{expr}: {other:?}"),
        };
        assert_eq!(eval_error("s + 1"), "cannot apply + to a string and an integer in expression \"s + 1\"");
        assert_eq!(eval_error("x > 's'"), "cannot apply > to an integer and a string in expression \"x > 's'\"");
        assert_eq!(eval_error("-true"), "cannot negate a bool in expression \"-true\"");
        assert_eq!(eval_error("f & 1"), "& takes two integers, not a bool and an integer in expression \"f & 1\"");
        assert_eq!(eval_error("1 | 1.5"), "| takes two integers, not an integer and a float in expression \"1 | 1.5\"");
        // The parser's messages give the expression too, and show a
        // character that is not printable as Python does.
        assert_eq!(error("x is `null`", &b), "expected `null` after `is` in expression \"x is `null`\"");
        assert_eq!(error("(x", &b), "expected `)` in expression \"(x\"");
        assert_eq!(error("\u{a0}x", &b), "bad character at 0 in expression \"\\xa0x\"");
        // A position counts characters, not bytes.
        assert_eq!(error("`é` + `ü", &b), "unterminated quoted name at 6 in expression \"`é` + `ü\"");
    }

    #[test]
    fn with_value_column_keeps_the_schema_metadata() {
        // As `filter` does.
        let b = batch();
        let meta = std::collections::HashMap::from([("composeq:schema".to_string(), "alignment/0.1".to_string())]);
        let schema = Arc::new(b.schema().as_ref().clone().with_metadata(meta.clone()));
        let b = b.with_schema(schema).unwrap();
        assert_eq!(with_value_column(&b, "mapq * 2", "v").unwrap().schema().metadata(), &meta);
        assert_eq!(with_value_column(&b, "mapq * 2", "mapq").unwrap().schema().metadata(), &meta);
    }

    #[test]
    fn with_value_column_replaces_a_column_of_its_name() {
        // A name the input has replaces that column, in place.
        let b = batch();
        let out = with_value_column(&b, "mapq * 2", "mapq").unwrap();
        let names: Vec<_> = out.schema().fields().iter().map(|f| f.name().clone()).collect();
        assert_eq!(names, ["flags", "mapq", "chrom"]);
        assert_eq!(out.schema().field(1).data_type(), &DataType::Float64);
        let v = out.column(1).as_primitive::<Float64Type>();
        assert_eq!(v.iter().collect::<Vec<_>>(), [Some(120.0), Some(0.0), None, Some(60.0)]);
        // A new name is added after the input's columns.
        let out = with_value_column(&b, "flags", "f").unwrap();
        let names: Vec<_> = out.schema().fields().iter().map(|f| f.name().clone()).collect();
        assert_eq!(names, ["flags", "mapq", "chrom", "f"]);
    }
}
