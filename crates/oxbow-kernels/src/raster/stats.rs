//! Statistics: the statistic names and the running summary of a cell.

use super::*;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Stat {
    Value,
    BasesCovered,
    NanCount,
    Sum,
    SumSquares,
    Min,
    Max,
    Mean,
    Mean0,
    Std,
    CoverageFrac,
}

impl Stat {
    pub(super) fn parse(name: &str) -> Result<Vec<Self>> {
        Ok(match name {
            "value" => vec![Self::Value],
            "bases_covered" => vec![Self::BasesCovered],
            "nan_count" => vec![Self::NanCount],
            "sum" => vec![Self::Sum],
            "sum_squares" => vec![Self::SumSquares],
            "min" => vec![Self::Min],
            "max" => vec![Self::Max],
            "mean" => vec![Self::Mean],
            "mean0" => vec![Self::Mean0],
            "std" => vec![Self::Std],
            "coverage_frac" => vec![Self::CoverageFrac],
            "summary" => vec![Self::BasesCovered, Self::NanCount, Self::Sum, Self::SumSquares, Self::Min, Self::Max],
            other => return Err(Error::InvalidInput(format!("unknown statistic {other:?}"))),
        })
    }

    pub(super) fn name(self) -> &'static str {
        match self {
            Self::Value => "value",
            Self::BasesCovered => "bases_covered",
            Self::NanCount => "nan_count",
            Self::Sum => "sum",
            Self::SumSquares => "sum_squares",
            Self::Min => "min",
            Self::Max => "max",
            Self::Mean => "mean",
            Self::Mean0 => "mean0",
            Self::Std => "std",
            Self::CoverageFrac => "coverage_frac",
        }
    }

    pub(super) fn integer(self) -> bool {
        matches!(self, Self::BasesCovered | Self::NanCount)
    }
}

/// True when every name is a statistic that zoom summaries can give by the
/// merge rules: any statistic but `value`. An empty list is
/// mergeable.
pub fn mergeable(statistics: &[String]) -> bool {
    statistics.iter().all(|n| Stat::parse(n).is_ok_and(|s| !s.contains(&Stat::Value)))
}

pub(super) fn parse_stats(names: &[String]) -> Result<Vec<Stat>> {
    let mut out: Vec<Stat> = Vec::new();
    for n in names {
        for s in Stat::parse(n)? {
            if out.contains(&s) {
                return Err(Error::InvalidInput(format!("statistic {:?} requested twice", s.name())));
            }
            out.push(s);
        }
    }
    if out.is_empty() {
        return Err(Error::InvalidInput("no statistics requested".into()));
    }
    Ok(out)
}

/// The six base statistics of one cell and one track.
#[derive(Debug, Clone, Copy, Default)]
pub(super) struct Summary {
    pub(super) bases_covered: i64,
    pub(super) nan_count: Option<i64>,
    pub(super) sum: f64,
    pub(super) sum_squares: f64,
    pub(super) min: Option<f64>,
    pub(super) max: Option<f64>,
}

impl Summary {
    pub(super) fn new() -> Self {
        Self { nan_count: Some(0), ..Self::default() }
    }

    pub(super) fn add_run(&mut self, v: f64, len: i64) {
        self.bases_covered += len;
        if v.is_nan() {
            if let Some(k) = self.nan_count.as_mut() {
                *k += len;
            }
        } else {
            self.sum += v * len as f64;
            self.sum_squares += v * v * len as f64;
            self.min = Some(self.min.map_or(v, |x| x.min(v)));
            self.max = Some(self.max.map_or(v, |x| x.max(v)));
        }
    }

    /// Rule 8's merge rules.
    pub(super) fn merge(&mut self, o: &Summary) {
        self.bases_covered += o.bases_covered;
        self.nan_count = match (self.nan_count, o.nan_count) {
            (Some(a), Some(b)) => Some(a + b),
            _ => None,
        };
        self.sum += o.sum;
        self.sum_squares += o.sum_squares;
        if let Some(v) = o.min {
            self.min = Some(self.min.map_or(v, |x| x.min(v)));
        }
        if let Some(v) = o.max {
            self.max = Some(self.max.map_or(v, |x| x.max(v)));
        }
    }

    /// The overlap-weighted merge: adds the weighted parts of the input
    /// cells that cross this cell, `c` bases covered of which `k` are NaN,
    /// with their `sum` and `sum_squares`.
    ///
    /// With `C` the cell's weighted `bases_covered` and `K` its weighted
    /// `nan_count` (0 when the `nan_count` is null), the count of numeric
    /// bases `N = C - K` is rounded up to `N'`, and both sums are multiplied
    /// by `N' / N`. `bases_covered` becomes `C` rounded up, `C'`, and
    /// `nan_count` becomes `C' - N'`, which lies between `K` rounded down and
    /// `K` rounded up. So `bases_covered - nan_count` is `N'`, and `mean`
    /// and `std` keep their unrounded values; `nan_count` is never negative
    /// and never more than `bases_covered`; and `bases_covered` is at most
    /// the cell's width. With a null `nan_count`, `N` is `C` and the rule is
    /// kent's: round the count up and rescale. A count within `1e-9` of a
    /// whole number (relative to `C`) is taken as that number, not rounded
    /// up past it. A total count of 0, or a numeric count that rounds to 0,
    /// is not rescaled.
    pub(super) fn add_weighted(&mut self, c: f64, k: f64, sum: f64, sum_squares: f64) {
        let total = self.bases_covered as f64 + c;
        self.sum += sum;
        self.sum_squares += sum_squares;
        if total > 0.0 {
            let nan = self.nan_count.map_or(0.0, |w| w as f64 + k);
            let numeric = (total - nan).max(0.0);
            // A count that is whole but for rounding error in the
            // fractions is taken as whole, not rounded up past it. The
            // tolerance is the same for both counts, so that the rounding
            // keeps their order.
            let tol = 1e-9 * total.round();
            let whole = |x: f64| {
                let near = x.round();
                if (x - near).abs() <= tol { near } else { x.ceil() }
            };
            let total_r = whole(total);
            let numeric_r = whole(numeric);
            if numeric_r > 0.0 {
                let factor = numeric_r / numeric;
                self.sum *= factor;
                self.sum_squares *= factor;
            }
            self.bases_covered = total_r as i64;
            if let Some(w) = self.nan_count.as_mut() {
                *w = (total_r - numeric_r) as i64;
            }
        }
    }

    pub(super) fn stat(&self, s: Stat, width: i64) -> Option<f64> {
        // A null `nan_count` (NaN bases not counted, as in a
        // bigWig zoom level) is taken as 0.
        let k = self.nan_count.unwrap_or(0);
        let n = Some((self.bases_covered - k) as f64);
        match s {
            Stat::Value => unreachable!("value is gathered, not computed"),
            Stat::BasesCovered => Some(self.bases_covered as f64),
            Stat::NanCount => self.nan_count.map(|k| k as f64),
            Stat::Sum => Some(self.sum),
            Stat::SumSquares => Some(self.sum_squares),
            Stat::Min => self.min,
            Stat::Max => self.max,
            Stat::Mean => n.filter(|n| *n > 0.0).map(|n| self.sum / n),
            Stat::Mean0 => {
                let d = (width - k) as f64;
                (d > 0.0).then(|| self.sum / d)
            }
            Stat::Std => n.filter(|n| *n > 0.0).map(|n| {
                let m = self.sum / n;
                (self.sum_squares / n - m * m).max(0.0).sqrt()
            }),
            // Defensive: the driver reads a zero-width cell as width 1, so no operator passes a width of 0.
            Stat::CoverageFrac => (width > 0).then(|| self.bases_covered as f64 / width as f64),
        }
    }
}
