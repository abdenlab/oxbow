//! DataFusion filter expressions to the core's [`LocusPredicate`].
//!
//! Only comparisons of `chrom`, `start` and `end` with literals are
//! followed, combined with AND and OR, along with `IN` lists and `BETWEEN`.
//! Anything else becomes [`LocusPredicate::Any`], which narrows nothing.
//! The provider reports every filter it follows as Inexact, so DataFusion
//! applies each one again to the rows the scans return.

use datafusion::common::ScalarValue;
use datafusion::logical_expr::{Between, BinaryExpr, Expr, Operator};
use oxbow::locus::{Cmp, LocusPredicate};

/// The locus predicate that `filters`, combined with AND, imply.
pub fn locus_predicate(filters: &[Expr]) -> LocusPredicate {
    and(filters.iter().map(translate).collect())
}

/// A conjunction without its members that say nothing.
fn and(ps: Vec<LocusPredicate>) -> LocusPredicate {
    let ps: Vec<_> = ps.into_iter().filter(|p| *p != LocusPredicate::Any).collect();
    if ps.is_empty() { LocusPredicate::Any } else { LocusPredicate::And(ps) }
}

/// A disjunction, which says nothing when any member says nothing.
fn or(ps: Vec<LocusPredicate>) -> LocusPredicate {
    if ps.contains(&LocusPredicate::Any) { LocusPredicate::Any } else { LocusPredicate::Or(ps) }
}

/// Whether a filter says anything about the locus.
pub fn narrows(filter: &Expr) -> bool {
    !matches!(translate(filter), LocusPredicate::Any)
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Column {
    Chrom,
    Start,
    End,
}

fn column(e: &Expr) -> Option<Column> {
    match e {
        Expr::Column(c) => match c.name.as_str() {
            "chrom" => Some(Column::Chrom),
            "start" => Some(Column::Start),
            "end" => Some(Column::End),
            _ => None,
        },
        // Type coercion may cast the column to the literal's type, such as
        // a dictionary-encoded `chrom` to a string.
        Expr::Cast(c) => column(&c.expr),
        Expr::TryCast(c) => column(&c.expr),
        _ => None,
    }
}

enum Literal {
    Int(i64),
    Str(String),
}

fn literal(e: &Expr) -> Option<Literal> {
    let v = match e {
        Expr::Literal(v, _) => v,
        Expr::Cast(c) => return literal(&c.expr),
        Expr::TryCast(c) => return literal(&c.expr),
        _ => return None,
    };
    scalar(v)
}

fn scalar(v: &ScalarValue) -> Option<Literal> {
    Some(match v {
        ScalarValue::Int8(Some(x)) => Literal::Int(i64::from(*x)),
        ScalarValue::Int16(Some(x)) => Literal::Int(i64::from(*x)),
        ScalarValue::Int32(Some(x)) => Literal::Int(i64::from(*x)),
        ScalarValue::Int64(Some(x)) => Literal::Int(*x),
        ScalarValue::UInt8(Some(x)) => Literal::Int(i64::from(*x)),
        ScalarValue::UInt16(Some(x)) => Literal::Int(i64::from(*x)),
        ScalarValue::UInt32(Some(x)) => Literal::Int(i64::from(*x)),
        ScalarValue::UInt64(Some(x)) => Literal::Int(i64::try_from(*x).ok()?),
        ScalarValue::Utf8(Some(s)) | ScalarValue::LargeUtf8(Some(s)) | ScalarValue::Utf8View(Some(s)) => Literal::Str(s.clone()),
        ScalarValue::Dictionary(_, inner) => return scalar(inner),
        _ => return None,
    })
}

fn compare(c: Column, op: Operator, v: Literal) -> LocusPredicate {
    let cmp = match op {
        Operator::Eq => Cmp::Eq,
        Operator::Lt => Cmp::Lt,
        Operator::LtEq => Cmp::Le,
        Operator::Gt => Cmp::Gt,
        Operator::GtEq => Cmp::Ge,
        _ => return LocusPredicate::Any,
    };
    match (c, v) {
        (Column::Chrom, Literal::Str(s)) if cmp == Cmp::Eq => LocusPredicate::Chrom(vec![s]),
        (Column::Start, Literal::Int(x)) => LocusPredicate::Start(cmp, x),
        (Column::End, Literal::Int(x)) => LocusPredicate::End(cmp, x),
        _ => LocusPredicate::Any,
    }
}

/// `a op b` read as `b op' a`.
fn flip(op: Operator) -> Operator {
    match op {
        Operator::Lt => Operator::Gt,
        Operator::LtEq => Operator::GtEq,
        Operator::Gt => Operator::Lt,
        Operator::GtEq => Operator::LtEq,
        other => other,
    }
}

fn translate(e: &Expr) -> LocusPredicate {
    match e {
        Expr::BinaryExpr(BinaryExpr { left, op: Operator::And, right }) => and(vec![translate(left), translate(right)]),
        Expr::BinaryExpr(BinaryExpr { left, op: Operator::Or, right }) => or(vec![translate(left), translate(right)]),
        Expr::BinaryExpr(BinaryExpr { left, op, right }) => match (column(left), literal(right), column(right), literal(left)) {
            (Some(c), Some(v), _, _) => compare(c, *op, v),
            (_, _, Some(c), Some(v)) => compare(c, flip(*op), v),
            _ => LocusPredicate::Any,
        },
        Expr::InList(list) if !list.negated => {
            let Some(c) = column(&list.expr) else { return LocusPredicate::Any };
            let mut names = Vec::new();
            let mut alternatives = Vec::new();
            for item in &list.list {
                match (c, literal(item)) {
                    (Column::Chrom, Some(Literal::Str(s))) => names.push(s),
                    (_, Some(v)) => alternatives.push(compare(c, Operator::Eq, v)),
                    _ => return LocusPredicate::Any,
                }
            }
            if c == Column::Chrom { LocusPredicate::Chrom(names) } else { or(alternatives) }
        }
        Expr::Between(Between { expr, negated: false, low, high }) => match (column(expr), literal(low), literal(high)) {
            (Some(c), Some(lo), Some(hi)) => and(vec![compare(c, Operator::GtEq, lo), compare(c, Operator::LtEq, hi)]),
            _ => LocusPredicate::Any,
        },
        Expr::Alias(a) => translate(&a.expr),
        _ => LocusPredicate::Any,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use datafusion::prelude::{col, lit};

    #[test]
    fn comparisons_on_the_locus_columns() {
        let e = col("chrom").eq(lit("chr1")).and(col("start").lt(lit(100i64))).and(lit(50i64).lt(col("end")));
        assert!(narrows(&e));
        let p = locus_predicate(&[e]);
        let contigs = vec![("chr1".to_string(), Some(1000)), ("chr2".to_string(), Some(1000))];
        let regions = p.loci(Some(&contigs[..]), false).unwrap().regions();
        assert_eq!(regions, vec![oxbow::options::Region::locus("chr1", 50, 100)]);
    }

    #[test]
    fn other_columns_and_operators_say_nothing() {
        assert!(!narrows(&col("mapq").gt(lit(30i64))));
        assert!(!narrows(&col("start").not_eq(lit(5i64))));
        assert!(!narrows(&col("chrom").eq(lit("chr1")).or(col("mapq").gt(lit(3i64)))));
    }

    #[test]
    fn in_lists_and_between() {
        let contigs = vec![("chr1".to_string(), Some(1000)), ("chr2".to_string(), Some(1000)), ("chr3".to_string(), Some(1000))];
        let e = col("chrom").in_list(vec![lit("chr1"), lit("chr3")], false).and(col("start").between(lit(10i64), lit(20i64)));
        let regions = locus_predicate(&[e]).loci(Some(&contigs[..]), false).unwrap().regions();
        assert_eq!(regions, vec![oxbow::options::Region::locus("chr1", 10, 21), oxbow::options::Region::locus("chr3", 10, 21)]);
        assert!(!narrows(&col("chrom").in_list(vec![lit("chr1")], true)));
    }
}
