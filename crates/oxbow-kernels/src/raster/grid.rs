//! The grid as a value. A [`Grid`] holds its
//! zones, the bins laid on each, and the shape of every result over it: the
//! layout (run form or zone form) and the optional key columns `zone_id`
//! and `bin`. It is immutable; each method returns a new grid that shares
//! the same zones and bins.

use std::fmt;

use super::*;

/// How a zone grid or a grid on the contigs cuts each zone. A disjoin is
/// made by [`GridBuilder`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum GridSpec {
    /// Bins of this many bases from each zone's start; the last may be shorter.
    BinSize(u64),
    /// This many bins per zone, of near-equal width.
    Bins(u64),
    /// Edges from a list column of the zone table.
    Edges(String),
}

/// What [`Grid::new`] needs besides the zone table.
#[derive(Debug, Clone)]
pub struct GridParams {
    pub grid: GridSpec,
    /// The contigs and their lengths, for a grid on the contigs only: each
    /// contig is one zone `[0, length)`.
    pub contigs: Option<Vec<(String, Option<u64>)>>,
    /// The zone table's strand column, for orientation.
    pub orient: Option<String>,
}

impl GridParams {
    pub fn new(grid: GridSpec) -> Self {
        Self { grid, contigs: None, orient: None }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) enum Cut {
    BinSize(u64),
    Bins(u64),
    Edges(String),
    Disjoin,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Form {
    Runs,
    Zones { coords: bool },
}

pub(super) struct GridCore {
    pub(super) cut: Cut,
    /// The output's `chrom` dictionary, with each contig's length when
    /// known. Members are cut to a known length.
    pub(super) contigs: Vec<(String, Option<u64>)>,
    /// The list was given (a grid on the contigs, or a disjoin given
    /// contigs without zones): input rows on other contigs are counted as
    /// `unknown_contig`. Otherwise it came from the zones or the defining
    /// table, and such rows lie in no zone.
    pub(super) contigs_given: bool,
    /// The zones are whole contigs, so run form is a signal table without a
    /// zone key.
    pub(super) whole_contigs: bool,
    pub(super) orient: Option<String>,
    pub(super) zones: Vec<Zone>,
}

impl GridCore {
    pub(super) fn oriented(&self) -> bool {
        self.orient.is_some()
    }

    /// A `-` zone of an oriented grid: its bins are numbered from its
    /// genomic end, in either layout.
    pub(super) fn reversed(&self, z: &Zone) -> bool {
        self.oriented() && z.strand == ZoneStrand::Minus
    }

    pub(super) fn n_bins(&self, z: &Zone) -> usize {
        let w = z.end - z.start;
        match self.cut {
            Cut::BinSize(b) => {
                let b = b as i64;
                if w <= 0 { 0 } else { ((w - 1) / b + 1) as usize }
            }
            Cut::Bins(n) => n as usize,
            Cut::Edges(_) | Cut::Disjoin => z.edges.as_ref().map_or(0, |e| e.len().saturating_sub(1)),
        }
    }

    /// Bin `i` of a zone, counted in genomic order.
    pub(super) fn bin(&self, z: &Zone, i: usize) -> (i64, i64) {
        let (s, e) = (z.start, z.end);
        let i = i as i64;
        match self.cut {
            Cut::BinSize(b) => {
                let b = b as i64;
                (s + i * b, s.saturating_add((i + 1).saturating_mul(b)).min(e))
            }
            Cut::Bins(n) => {
                let w = e - s;
                (s + mul_div(i, w, n as i64), s + mul_div(i + 1, w, n as i64))
            }
            Cut::Edges(_) | Cut::Disjoin => {
                let edges = z.edges.as_ref().expect("an edges or disjoin zone with bins has edges");
                (edges[i as usize], edges[i as usize + 1])
            }
        }
    }

    /// A zone's bins in genomic order.
    pub(super) fn bins_of(&self, z: &Zone) -> impl Iterator<Item = (i64, i64)> {
        (0..self.n_bins(z)).map(|i| self.bin(z, i))
    }

    /// The bins that share a base with `[a, b)`, as the first and one past
    /// the last, in genomic order. `[a, b)` has a base and lies inside the
    /// zone. A zero-width bin is read as its first base.
    pub(super) fn bins_overlapping(&self, z: &Zone, a: i64, b: i64) -> (usize, usize) {
        debug_assert!(z.start <= a && a < b && b <= z.end);
        let (first, last) = (a - z.start, b - 1 - z.start);
        match self.cut {
            Cut::BinSize(1) => (first as usize, last as usize + 1),
            Cut::BinSize(size) => {
                let size = size as i64;
                ((first / size) as usize, (last / size) as usize + 1)
            }
            Cut::Bins(n) => {
                let (n, w) = (n as i64, z.end - z.start);
                if n == w {
                    return (first as usize, last as usize + 1);
                }
                // Bin `i` starts at `floor(i * w / n)`. The last to start at
                // or before base `x` is the greatest `i` with
                // `i * w < (x + 1) * n`.
                let holding = |x: i64| (mul_div_ceil(x + 1, n, w) - 1) as usize;
                // With more bins than bases, several start at `first`.
                let from = if n > w { mul_div_ceil(first, n, w) as usize } else { holding(first) };
                (from, holding(last) + 1)
            }
            Cut::Edges(_) | Cut::Disjoin => {
                let edges = z.edges.as_ref().expect("an edges or disjoin zone with bins has edges");
                (edges.partition_point(|&e| e <= a) - 1, edges.partition_point(|&e| e < b))
            }
        }
    }
}

/// `floor(a * b / c)` of numbers at or above 0, `c` above 0. In i128 only
/// when `a * b` passes i64::MAX, since that division is slow.
fn mul_div(a: i64, b: i64, c: i64) -> i64 {
    match a.checked_mul(b) {
        Some(p) => p / c,
        None => (a as i128 * b as i128 / c as i128) as i64,
    }
}

/// `ceil(a * b / c)`, as [`mul_div`].
fn mul_div_ceil(a: i64, b: i64, c: i64) -> i64 {
    match a.checked_mul(b) {
        Some(p) => p / c + (p % c != 0) as i64,
        None => {
            let (p, c) = (a as i128 * b as i128, c as i128);
            (p / c + (p % c != 0) as i128) as i64
        }
    }
}

/// A grid laid on its zones, and the shape of every result over it.
/// Immutable, `Send` and `Sync`; a clone shares the zones.
#[derive(Clone)]
pub struct Grid {
    pub(super) core: Arc<GridCore>,
    pub(super) form: Form,
    pub(super) zone_id: bool,
    /// Kept across layouts; a column in run form only.
    pub(super) bin: bool,
}

impl Grid {
    fn from_core(core: GridCore) -> Self {
        Self { core: Arc::new(core), form: Form::Runs, zone_id: false, bin: false }
    }

    /// A grid on the rows of a zone table, or, without one, on the contigs
    /// of `params.contigs`, each contig one zone. A zone grid takes no
    /// contigs: its `chrom` dictionary is the zones' contigs in order of
    /// first appearance, and an input's contigs are checked with
    /// [`Grid::check_contigs`]. Every zone is checked here, and each error
    /// names the zone's row in the table.
    pub fn new(zones: Option<&RecordBatch>, params: &GridParams) -> Result<Grid> {
        let positive = |n: u64, what: &str, max: u64| match n {
            0 => Err(Error::InvalidInput(format!("{what} must be a positive integer"))),
            n if n > max => Err(Error::InvalidInput(format!("{what} must be at most {max}"))),
            n => Ok(n),
        };
        let cut = match &params.grid {
            GridSpec::BinSize(b) => Cut::BinSize(positive(*b, "bin_size", i64::MAX as u64)?),
            // A zone-form list of `n` bins is a FixedSizeList, whose length
            // is an i32.
            GridSpec::Bins(n) => Cut::Bins(positive(*n, "bins", i32::MAX as u64)?),
            GridSpec::Edges(c) => Cut::Edges(c.clone()),
        };
        let orient = params.orient.clone();
        let core = match zones {
            Some(t) => {
                if params.contigs.is_some() {
                    return Err(Error::InvalidInput("a zone grid takes no contigs; check the input's contigs with check_contigs".into()));
                }
                crate::columns::require_canonical(t, "zone table")?;
                let (zones, contigs) = resolve_zones(t, &cut, orient.as_deref())?;
                GridCore { cut, contigs, contigs_given: false, whole_contigs: false, orient, zones }
            }
            None => {
                let Some(contigs) = params.contigs.clone() else {
                    return Err(Error::InvalidInput("a grid on the contigs needs contigs: give the contigs, or a zone table".into()));
                };
                if matches!(cut, Cut::Edges(_)) {
                    return Err(Error::InvalidInput("explicit edges are a column of a zone table; give one, with a row per contig to cut whole contigs".into()));
                }
                if orient.is_some() {
                    return Err(Error::InvalidInput("orientation reads the strand of a zone table's rows; the contigs have none".into()));
                }
                let zones = contig_zones(&contigs)?;
                GridCore { cut, contigs, contigs_given: true, whole_contigs: true, orient, zones }
            }
        };
        Ok(Self::from_core(core))
    }

    /// The same bins in run form: one row per bin.
    pub fn as_runs(&self) -> Grid {
        Grid { form: Form::Runs, ..self.clone() }
    }

    /// The same bins in zone form: one row per zone, with a list per
    /// statistic, and the bins' `starts` and `ends` under `coords`.
    pub fn as_zones(&self, coords: bool) -> Grid {
        Grid { form: Form::Zones { coords }, ..self.clone() }
    }

    /// The same grid with a `zone_id` column, in either layout.
    pub fn with_zone_id(&self) -> Grid {
        Grid { zone_id: true, ..self.clone() }
    }

    /// The same grid with a `bin` column in run form: the bin's number
    /// within its zone, from 0, in the zone's orientation.
    pub fn with_bin(&self) -> Grid {
        Grid { bin: true, ..self.clone() }
    }

    /// The one contig check: an error when a zone lies on a contig the
    /// input's list lacks, so a caller that knows the input's contigs fails
    /// before any read. Otherwise the grid, with each contig length it does
    /// not know taken from the input's list, so members are cut to their
    /// contig. The bins, layout and key columns are unchanged.
    pub fn check_contigs(&self, input: &[(String, Option<u64>)]) -> Result<Grid> {
        let lengths: HashMap<&str, Option<u64>> = input.iter().map(|(n, l)| (n.as_str(), *l)).collect();
        for z in &self.core.zones {
            let chrom = &self.core.contigs[z.contig].0;
            if !lengths.contains_key(chrom.as_str()) {
                return Err(Error::InvalidInput(format!("zone {}: unknown contig {chrom:?}; the input's contigs do not include it", z.id)));
            }
        }
        let filled: Vec<(String, Option<u64>)> = self.core.contigs.iter().map(|(n, l)| (n.clone(), l.or_else(|| lengths.get(n.as_str()).copied().flatten()))).collect();
        if filled == self.core.contigs {
            return Ok(self.clone());
        }
        let c = &self.core;
        let core = GridCore { cut: c.cut.clone(), contigs: filled, contigs_given: c.contigs_given, whole_contigs: c.whole_contigs, orient: c.orient.clone(), zones: c.zones.clone() };
        Ok(Grid { core: Arc::new(core), ..self.clone() })
    }

    /// The grid's bins in run form, `batch_rows` to a batch: `zone_id` and
    /// `bin` when the grid has them, then `chrom`, `start` and `end`, in
    /// zone order, then bin order, whatever the grid's layout. There are no
    /// statistics.
    pub fn bins(&self, batch_rows: usize) -> Result<BinBatches> {
        let mut fields = Vec::new();
        if self.zone_id {
            fields.push(Field::new("zone_id", DataType::Int64, false));
        }
        if self.bin {
            fields.push(Field::new("bin", DataType::Int64, false));
        }
        fields.push(Field::new("chrom", chrom_type(), false));
        fields.push(Field::new("start", DataType::Int64, false));
        fields.push(Field::new("end", DataType::Int64, false));
        Ok(BinBatches { grid: self.clone(), schema: Arc::new(Schema::new(fields)), batch_rows: batch_rows.max(1), zone: 0, next: 0 })
    }

    /// The grid as a table in its own layout: the rows and columns of any
    /// result over the grid without its statistic columns. It is
    /// built by the same code as a result, so the two cannot differ.
    pub fn table(&self) -> Result<RecordBatch> {
        let input = RecordBatch::new_empty(Arc::new(Schema::empty()));
        let schema = output::schema_of(&input.schema(), self, &[])?;
        let core = &self.core;
        output::assemble(&input, self, schema, driver::out_rows(core), Vec::new())
    }

    /// The bin size: `w` on a `bin_size = w` grid, else the
    /// smallest bin width. An error on a disjoin grid, and on a grid with
    /// no bins.
    pub fn bin_size(&self) -> Result<u64> {
        let core = &self.core;
        let smallest = match &core.cut {
            Cut::BinSize(b) => return Ok(*b),
            Cut::Disjoin => return Err(Error::InvalidInput("a disjoin grid has no bin size".into())),
            Cut::Bins(n) => core.zones.iter().map(|z| (z.end - z.start) / *n as i64).min(),
            Cut::Edges(_) => core.zones.iter().filter_map(|z| z.edges.as_ref()?.windows(2).map(|p| p[1] - p[0]).min()).min(),
        };
        smallest.map(|w| w.max(0) as u64).ok_or_else(|| Error::InvalidInput("the grid has no bins".into()))
    }
}

impl fmt::Display for Grid {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let core = &self.core;
        let mut parts: Vec<String> = vec![match &core.cut {
            Cut::BinSize(b) => format!("bin_size={b}"),
            Cut::Bins(n) => format!("bins={n}"),
            Cut::Edges(c) => format!("edges={c:?}"),
            Cut::Disjoin => "disjoin".into(),
        }];
        let n = core.zones.len();
        let what = if core.whole_contigs { "contig" } else { "zone" };
        parts.push(format!("{n} {what}{}", if n == 1 { "" } else { "s" }));
        if let Some(o) = &core.orient {
            parts.push(format!("orient={o:?}"));
        }
        parts.push(match self.form {
            Form::Runs => "runs".into(),
            Form::Zones { coords: false } => "zones".into(),
            Form::Zones { coords: true } => "zones(coords)".into(),
        });
        if self.zone_id {
            parts.push("zone_id".into());
        }
        if self.bin {
            parts.push("bin".into());
        }
        write!(f, "Grid({})", parts.join(", "))
    }
}

impl fmt::Debug for Grid {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Display::fmt(self, f)
    }
}

/// The bins of a grid as run-form batches; see [`Grid::bins`].
pub struct BinBatches {
    grid: Grid,
    schema: SchemaRef,
    batch_rows: usize,
    /// The zone, and the bin within it in output order, that come next.
    zone: usize,
    next: usize,
}

impl BinBatches {
    pub fn schema(&self) -> SchemaRef {
        self.schema.clone()
    }
}

impl Iterator for BinBatches {
    type Item = Result<RecordBatch>;

    fn next(&mut self) -> Option<Self::Item> {
        let core = &self.grid.core;
        let (mut ids, mut chrom, mut start, mut end, mut bin) = (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
        while start.len() < self.batch_rows && self.zone < core.zones.len() {
            let z = &core.zones[self.zone];
            let n = core.n_bins(z);
            if self.next >= n {
                self.zone += 1;
                self.next = 0;
                continue;
            }
            let k = (n - self.next).min(self.batch_rows - start.len());
            let reversed = core.reversed(z);
            for i in self.next..self.next + k {
                let (a, b) = core.bin(z, if reversed { n - 1 - i } else { i });
                ids.push(z.id as i64);
                chrom.push(z.contig);
                start.push(a);
                end.push(b);
                bin.push(i as i64);
            }
            self.next += k;
        }
        if start.is_empty() {
            return None;
        }
        let build = || -> Result<RecordBatch> {
            let mut cols: Vec<ArrayRef> = Vec::new();
            if self.grid.zone_id {
                cols.push(Arc::new(Int64Array::from(ids)));
            }
            if self.grid.bin {
                cols.push(Arc::new(Int64Array::from(bin)));
            }
            cols.push(chrom_array(&core.contigs, &chrom)?);
            cols.push(Arc::new(Int64Array::from(start)));
            cols.push(Arc::new(Int64Array::from(end)));
            Ok(RecordBatch::try_new(self.schema.clone(), cols)?)
        };
        Some(build())
    }
}

/// A disjoin grid: each zone is cut at the starts and ends
/// of the defining table's rows inside it. Push the defining table in any
/// number of batches, then build.
pub struct GridBuilder {
    zones: Option<Vec<Zone>>,
    orient: Option<String>,
    /// The contigs the defining rows are read against.
    contigs: Vec<(String, Option<u64>)>,
    by_name: HashMap<String, usize>,
    /// The list is closed (zones, or given contigs): rows on other contigs
    /// are dropped. Otherwise each new contig joins it.
    closed: bool,
    contigs_given: bool,
    breakpoints: Vec<Vec<i64>>,
    last_end: Vec<Option<i64>>,
    /// The rows pushed so far, so that an error names the row in the table.
    rows: usize,
}

impl GridBuilder {
    /// With zones, `contigs` gives lengths to cut the defining rows to, and
    /// each zone's contig must be in it. Without zones, each contig is a
    /// zone: the contigs of `contigs`, or else the defining table's in order
    /// of first appearance. A zone ends at its contig's known length, or
    /// else at the defining table's last end on it.
    pub fn new(zones: Option<&RecordBatch>, contigs: Option<&[(String, Option<u64>)]>, orient: Option<String>) -> Result<GridBuilder> {
        let (zones, list, closed, contigs_given) = match zones {
            Some(t) => {
                crate::columns::require_canonical(t, "zone table")?;
                let (zs, mut list) = resolve_zones(t, &Cut::Disjoin, orient.as_deref())?;
                if let Some(given) = contigs {
                    let lengths: HashMap<&str, Option<u64>> = given.iter().map(|(n, l)| (n.as_str(), *l)).collect();
                    for z in &zs {
                        if !lengths.contains_key(list[z.contig].0.as_str()) {
                            return Err(Error::InvalidInput(format!("zone {}: unknown contig {:?}; the contigs do not include it", z.id, list[z.contig].0)));
                        }
                    }
                    for (name, len) in &mut list {
                        *len = lengths[name.as_str()];
                    }
                }
                (Some(zs), list, true, false)
            }
            None => {
                if orient.is_some() {
                    return Err(Error::InvalidInput("orientation reads the strand of a zone table's rows; the contigs have none".into()));
                }
                match contigs {
                    Some(c) => (None, c.to_vec(), true, true),
                    None => (None, Vec::new(), false, false),
                }
            }
        };
        let n = list.len();
        Ok(GridBuilder {
            zones,
            orient,
            by_name: list.iter().enumerate().map(|(i, (c, _))| (c.clone(), i)).collect(),
            contigs: list,
            closed,
            contigs_given,
            breakpoints: vec![Vec::new(); n],
            last_end: vec![None; n],
            rows: 0,
        })
    }

    fn intern(&mut self, name: &str) -> Option<usize> {
        if let Some(&i) = self.by_name.get(name) {
            return Some(i);
        }
        if self.closed {
            return None;
        }
        let i = self.contigs.len();
        self.by_name.insert(name.to_string(), i);
        self.contigs.push((name.to_string(), None));
        self.breakpoints.push(Vec::new());
        self.last_end.push(None);
        Some(i)
    }

    /// Each row's contig, interned in order of first appearance; `None` for
    /// a null or a contig outside a closed list.
    fn contig_ids(&mut self, a: &ArrayRef) -> Result<Vec<Option<usize>>> {
        let n = a.len();
        let mut out = Vec::with_capacity(n);
        match a.data_type() {
            DataType::Dictionary(_, _) if n > 0 => {
                let d = a.as_any_dictionary();
                let values = strings(d.values(), "chrom")?;
                let keys = crate::columns::dict_keys(d);
                let mut seen: Vec<Option<Option<usize>>> = vec![None; values.len()];
                for (i, &k) in keys.iter().enumerate() {
                    if d.is_null(i) {
                        out.push(None);
                        continue;
                    }
                    let id = match seen[k] {
                        Some(id) => id,
                        None => {
                            let id = values[k].as_deref().and_then(|v| self.intern(v));
                            seen[k] = Some(id);
                            id
                        }
                    };
                    out.push(id);
                }
            }
            DataType::Utf8 => {
                let s = a.as_string::<i32>();
                for i in 0..n {
                    out.push(if s.is_null(i) { None } else { self.intern(s.value(i)) });
                }
            }
            DataType::LargeUtf8 => {
                let s = a.as_string::<i64>();
                for i in 0..n {
                    out.push(if s.is_null(i) { None } else { self.intern(s.value(i)) });
                }
            }
            _ => {
                for v in strings(a, "chrom")? {
                    out.push(v.and_then(|v| self.intern(&v)));
                }
            }
        }
        Ok(out)
    }

    /// Check a defining table's schema: canonical positions, and the
    /// `chrom`, `start` and `end` columns. [`GridBuilder::push`] checks
    /// each batch; a caller whose table may have no batches calls this.
    pub fn check_schema(schema: &SchemaRef) -> Result<()> {
        crate::columns::require_canonical(&RecordBatch::new_empty(schema.clone()), "defining table")?;
        for name in ["chrom", "start", "end"] {
            if schema.field_with_name(name).is_err() {
                return Err(Error::InvalidInput(format!("the defining table has no column {name:?}")));
            }
        }
        Ok(())
    }

    /// Read one batch of the defining table. Its rows are read as a
    /// kernel input's members are: a row with a null locus is skipped, a
    /// row is cut to its contig's known length, and an empty row has no
    /// edges.
    pub fn push(&mut self, defining: &RecordBatch) -> Result<()> {
        Self::check_schema(&defining.schema())?;
        let chroms = self.contig_ids(column(defining, "chrom", "defining table")?)?;
        let starts = ints(column(defining, "start", "defining table")?, "start")?;
        let ends = ints(column(defining, "end", "defining table")?, "end")?;
        for i in 0..defining.num_rows() {
            let (Some(c), Some(s), Some(e)) = (chroms[i], starts[i], ends[i]) else { continue };
            if e < s {
                return Err(Error::InvalidInput(format!("defining table row {}: end {e} is before start {s}", self.rows + i)));
            }
            let (cs, ce) = (s.max(0), e.min(contig_end(&self.contigs[c])));
            if cs < ce {
                self.breakpoints[c].extend([cs, ce]);
                self.last_end[c] = Some(self.last_end[c].map_or(ce, |x| x.max(ce)));
            }
        }
        self.rows += defining.num_rows();
        Ok(())
    }

    pub fn build(self) -> Result<Grid> {
        let GridBuilder { zones, orient, contigs, contigs_given, mut breakpoints, last_end, .. } = self;
        for b in &mut breakpoints {
            b.sort_unstable();
            b.dedup();
        }
        let whole_contigs = zones.is_none();
        let mut zones = zones.unwrap_or_else(|| {
            contigs
                .iter()
                .enumerate()
                .map(|(i, (_, len))| {
                    let end = len.map_or_else(|| last_end[i].unwrap_or(0), |l| l as i64);
                    Zone { id: i, contig: i, start: 0, end, strand: ZoneStrand::Unknown, edges: None }
                })
                .collect()
        });
        for z in &mut zones {
            let mut e = Vec::new();
            if z.start < z.end {
                let b = &breakpoints[z.contig];
                let (lo, hi) = (b.partition_point(|&x| x <= z.start), b.partition_point(|&x| x < z.end));
                e.reserve(hi - lo + 2);
                e.push(z.start);
                e.extend_from_slice(&b[lo..hi]);
                e.push(z.end);
            }
            z.edges = Some(e);
        }
        Ok(Grid::from_core(GridCore { cut: Cut::Disjoin, contigs, contigs_given, whole_contigs, orient, zones }))
    }
}

/// The grid as the bindings receive it in JSON: one of `{"bin_size": w}`,
/// `{"bins": n}`, `{"edges": column}`, `{"disjoin": true}` (or the string
/// `"disjoin"`), with the optional keys `orient`, `contigs` (a grid on the
/// contigs, or the lengths of a disjoin), `layout` (`"runs"` or `"zones"`),
/// `coords`, `zone_id` and `bin`. The zone table is never in the JSON.
#[derive(Debug, Clone, PartialEq)]
pub struct GridJson {
    /// `None` is a disjoin.
    pub spec: Option<GridSpec>,
    pub orient: Option<String>,
    pub contigs: Option<Vec<(String, Option<u64>)>>,
    /// Zone form; `coords` adds the bins' coordinates.
    pub zones: bool,
    pub coords: bool,
    pub zone_id: bool,
    pub bin: bool,
}

impl GridJson {
    /// The keys that set the layout and the key columns, which a binding
    /// with grid methods may refuse.
    pub fn has_layout_keys(&self) -> bool {
        self.zones || self.coords || self.zone_id || self.bin
    }

    /// The grid on `zones`; a disjoin reads `defining`.
    pub fn build(&self, zones: Option<&RecordBatch>, defining: Option<&RecordBatch>) -> Result<Grid> {
        let g = match &self.spec {
            Some(spec) => Grid::new(zones, &GridParams { grid: spec.clone(), contigs: self.contigs.clone(), orient: self.orient.clone() })?,
            None => {
                let defining = defining.ok_or_else(|| Error::InvalidInput("a disjoin grid needs its defining table".into()))?;
                let mut b = GridBuilder::new(zones, self.contigs.as_deref(), self.orient.clone())?;
                b.push(defining)?;
                b.build()?
            }
        };
        Ok(self.shape(&g))
    }

    /// `g` with this JSON's layout and key columns.
    pub fn shape(&self, g: &Grid) -> Grid {
        let mut g = if self.zones { g.as_zones(self.coords) } else { g.as_runs() };
        if self.zone_id {
            g = g.with_zone_id();
        }
        if self.bin {
            g = g.with_bin();
        }
        g
    }
}

impl<'de> Deserialize<'de> for GridJson {
    fn deserialize<D: serde::Deserializer<'de>>(d: D) -> std::result::Result<Self, D::Error> {
        use serde::de::Error as _;
        use serde_json::Value;
        const FORMS: &str = "a grid is \"disjoin\", {\"disjoin\": true}, {\"bin_size\": n}, {\"bins\": n} or {\"edges\": column}, with optional orient, contigs, layout, coords, zone_id and bin";
        let mut out = GridJson { spec: None, orient: None, contigs: None, zones: false, coords: false, zone_id: false, bin: false };
        let map = match Value::deserialize(d)? {
            Value::String(s) if s == "disjoin" => return Ok(out),
            Value::Object(map) => map,
            _ => return Err(D::Error::custom(FORMS)),
        };
        let positive = |v: &Value, what: &str| match v.as_u64() {
            Some(n) if n > 0 => Ok(n),
            _ => Err(D::Error::custom(format!("{what} must be a positive integer"))),
        };
        let flag = |v: &Value, what: &str| v.as_bool().ok_or_else(|| D::Error::custom(format!("{what} is true or false")));
        let mut cuts = 0;
        for (k, v) in &map {
            match k.as_str() {
                "bin_size" => {
                    cuts += 1;
                    out.spec = Some(GridSpec::BinSize(positive(v, "bin_size")?));
                }
                "bins" => {
                    cuts += 1;
                    out.spec = Some(GridSpec::Bins(positive(v, "bins")?));
                }
                "edges" => {
                    cuts += 1;
                    out.spec = Some(GridSpec::Edges(v.as_str().ok_or_else(|| D::Error::custom("edges names a list column of the zone table"))?.to_string()));
                }
                "disjoin" if *v == Value::Bool(true) => cuts += 1,
                "orient" => out.orient = Some(v.as_str().ok_or_else(|| D::Error::custom("orient names the zone table's strand column"))?.to_string()),
                "contigs" => out.contigs = Some(serde_json::from_value(v.clone()).map_err(|e| D::Error::custom(format!("contigs: {e}")))?),
                "layout" => {
                    out.zones = match v.as_str() {
                        Some("runs") => false,
                        Some("zones") => true,
                        _ => return Err(D::Error::custom("layout is \"runs\" or \"zones\"")),
                    }
                }
                "coords" => out.coords = flag(v, "coords")?,
                "zone_id" => out.zone_id = flag(v, "zone_id")?,
                "bin" => out.bin = flag(v, "bin")?,
                _ => return Err(D::Error::custom(FORMS)),
            }
        }
        if cuts != 1 {
            return Err(D::Error::custom(FORMS));
        }
        if out.coords && !out.zones {
            return Err(D::Error::custom("coords applies to the zone layout: give layout \"zones\""));
        }
        Ok(out)
    }
}
