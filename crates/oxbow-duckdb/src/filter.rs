//! DuckDB filter expressions to the core's [`LocusPredicate`], as
//! `oxbow-datafusion`'s `filter.rs` does for DataFusion.
//!
//! Only comparisons of `chrom`, `start` and `end` with constants are
//! followed, combined with AND and OR, along with `IN` lists and `BETWEEN`.
//! Anything else is [`LocusPredicate::Any`], which narrows nothing. No
//! filter is accepted, so DuckDB applies every one of them again to the
//! rows the scans return; the predicate only prunes partitions. That is
//! also why a `BETWEEN`, whose bounds DuckDB does not say are inclusive
//! (duckdb/duckdb#25391), can be taken as inclusive at both ends.

use duckdb_neo::Result;
use duckdb_neo::expression::{Expression, ExpressionType as E};
use duckdb_neo::table_function::PushdownData;
use oxbow::locus::{Cmp, LocusPredicate};

/// The predicate that one filter implies. `names` are the declared column
/// names, which `pushdown` maps a column reference to.
pub fn translate(e: &Expression<'_>, pushdown: &PushdownData<'_>, names: &[String]) -> Result<LocusPredicate> {
    let ty = e.expression_type()?;
    let children = || (0..e.child_count()?).map(|i| e.child(i)).collect::<Result<Vec<_>>>();
    Ok(match ty {
        E::ConjunctionAnd => and(children()?.iter().map(|c| translate(c, pushdown, names)).collect::<Result<_>>()?),
        E::ConjunctionOr => or(children()?.iter().map(|c| translate(c, pushdown, names)).collect::<Result<_>>()?),
        E::CompareEqual | E::CompareLessThan | E::CompareLessThanOrEqualTo | E::CompareGreaterThan | E::CompareGreaterThanOrEqualTo => {
            let c = children()?;
            let [a, b] = c.as_slice() else { return Ok(LocusPredicate::Any) };
            let cmp = match ty {
                E::CompareEqual => Cmp::Eq,
                E::CompareLessThan => Cmp::Lt,
                E::CompareLessThanOrEqualTo => Cmp::Le,
                E::CompareGreaterThan => Cmp::Gt,
                _ => Cmp::Ge,
            };
            match (column(a, pushdown, names)?, column(b, pushdown, names)?) {
                (Some(col), _) => constant(b, col)?.map_or(LocusPredicate::Any, |lit| compare(col, cmp, lit)),
                (_, Some(col)) => constant(a, col)?.map_or(LocusPredicate::Any, |lit| compare(col, flip(cmp), lit)),
                _ => LocusPredicate::Any,
            }
        }
        E::CompareBetween => {
            let c = children()?;
            let [x, lo, hi] = c.as_slice() else { return Ok(LocusPredicate::Any) };
            let Some(col) = column(x, pushdown, names)? else { return Ok(LocusPredicate::Any) };
            match (constant(lo, col)?, constant(hi, col)?) {
                (Some(lo), Some(hi)) => and(vec![compare(col, Cmp::Ge, lo), compare(col, Cmp::Le, hi)]),
                _ => LocusPredicate::Any,
            }
        }
        E::CompareIn => {
            let c = children()?;
            let Some((x, values)) = c.split_first() else { return Ok(LocusPredicate::Any) };
            let Some(col) = column(x, pushdown, names)? else { return Ok(LocusPredicate::Any) };
            let mut ps = Vec::new();
            for v in values {
                match constant(v, col)? {
                    Some(lit) => ps.push(compare(col, Cmp::Eq, lit)),
                    None => return Ok(LocusPredicate::Any),
                }
            }
            or(ps)
        }
        _ => LocusPredicate::Any,
    })
}

/// A conjunction without its members that say nothing.
pub fn and(ps: Vec<LocusPredicate>) -> LocusPredicate {
    let ps: Vec<_> = ps.into_iter().filter(|p| *p != LocusPredicate::Any).collect();
    if ps.is_empty() { LocusPredicate::Any } else { LocusPredicate::And(ps) }
}

/// A disjunction, which says nothing when any member says nothing.
fn or(ps: Vec<LocusPredicate>) -> LocusPredicate {
    if ps.is_empty() || ps.contains(&LocusPredicate::Any) { LocusPredicate::Any } else { LocusPredicate::Or(ps) }
}

#[derive(Clone, Copy)]
enum Column {
    Chrom,
    Start,
    End,
}

enum Literal {
    Int(i64),
    Str(String),
}

fn flip(c: Cmp) -> Cmp {
    match c {
        Cmp::Lt => Cmp::Gt,
        Cmp::Le => Cmp::Ge,
        Cmp::Gt => Cmp::Lt,
        Cmp::Ge => Cmp::Le,
        Cmp::Eq => Cmp::Eq,
    }
}

fn compare(col: Column, cmp: Cmp, lit: Literal) -> LocusPredicate {
    match (col, lit) {
        (Column::Chrom, Literal::Str(s)) if cmp == Cmp::Eq => LocusPredicate::Chrom(vec![s]),
        (Column::Start, Literal::Int(v)) => LocusPredicate::Start(cmp, v),
        (Column::End, Literal::Int(v)) => LocusPredicate::End(cmp, v),
        _ => LocusPredicate::Any,
    }
}

/// The locus column an expression reads, looking through casts.
fn column(e: &Expression<'_>, pushdown: &PushdownData<'_>, names: &[String]) -> Result<Option<Column>> {
    Ok(match e.expression_type()? {
        E::BoundColumnRef => {
            let declared = pushdown.get_column_index(e.reference_index()?)?;
            match names.get(declared).map(String::as_str) {
                Some("chrom") => Some(Column::Chrom),
                Some("start") => Some(Column::Start),
                Some("end") => Some(Column::End),
                _ => None,
            }
        }
        E::OperatorCast if e.child_count()? == 1 => column(&e.child(0)?, pushdown, names)?,
        _ => None,
    })
}

/// A constant's value, read as the column it is compared with reads:
/// a string for `chrom`, an integer for `start` and `end`. Reading by the
/// column matters, since DuckDB converts a value on request, and would
/// read the string '20' as the integer 20. Casts are looked through.
fn constant(e: &Expression<'_>, col: Column) -> Result<Option<Literal>> {
    Ok(match e.expression_type()? {
        E::ValueConstant => {
            let v = e.get_constant_value()?;
            match col {
                Column::Chrom => v.get::<String>().ok().flatten().map(Literal::Str),
                Column::Start | Column::End => v.get::<i64>().ok().flatten().map(Literal::Int),
            }
        }
        E::OperatorCast if e.child_count()? == 1 => constant(&e.child(0)?, col)?,
        _ => None,
    })
}
