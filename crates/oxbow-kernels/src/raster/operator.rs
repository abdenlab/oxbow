//! The operator contract: an [`Operator`] is set up once
//! from a grid, a request and the input's schema, and is shared across
//! threads. A [`State`] computes one [`ZoneGroup`] of the grid from input
//! batches pushed to it. The whole-table functions ([`rasterize`],
//! [`resample`], [`resample_summaries`]) are one state over every zone.

use super::*;

/// The operation an [`Operator`] runs.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Op {
    Rasterize,
    Resample,
    ResampleSummaries,
}

impl Op {
    fn mode(self) -> Mode {
        match self {
            Op::Rasterize => Mode::Rasterize,
            Op::Resample => Mode::Resample,
            Op::ResampleSummaries => Mode::Summaries,
        }
    }
}

/// How [`Grid::groups`] splits the zones.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GroupBy {
    /// Zones sorted by contig and start, then cut into runs: each group's
    /// zones lie together on the genome. For engines.
    Genomic,
    /// Runs of consecutive zones, in zone order, so the groups' outputs in
    /// order are the result in zone order. For Python and JS.
    ZoneOrder,
}

/// The zones an operator computes. A strand dict (`{"+": a, "-": b}`) is
/// two operators over one oriented grid: one on the `+` zones reading `a`,
/// one on the `-` zones reading `b`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Strand {
    /// Every zone.
    All,
    /// The `+` zones only.
    Plus,
    /// The `-` zones only.
    Minus,
}

/// What a host promises about the order of the input it pushes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum InputOrder {
    /// No order: a state keeps its input and computes at `finish`.
    Unknown,
}

/// An interval of a contig that a group reads, 0-based and half-open.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Region {
    pub chrom: String,
    pub start: i64,
    pub end: i64,
}

/// Some of a grid's zones, computed by one [`State`]. A zone is never
/// split between groups, so a group's output is final.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ZoneGroup {
    /// Positions in the grid's zone list, in the order the group emits them.
    pub(super) zones: Vec<usize>,
}

impl ZoneGroup {
    pub fn len(&self) -> usize {
        self.zones.len()
    }

    pub fn is_empty(&self) -> bool {
        self.zones.is_empty()
    }
}

impl GridCore {
    /// The intervals that the bins of `zones` read, per contig index,
    /// sorted and merged: each zone from its start, without the part before
    /// 0, to its end. A zero-width bin reads its first base, so a
    /// zone whose last bin has no width reads one base past it. A zone with
    /// no bins reads nothing.
    pub(super) fn regions_of(&self, zones: impl Iterator<Item = usize>) -> Vec<Vec<(i64, i64)>> {
        let mut out: Vec<Vec<(i64, i64)>> = vec![Vec::new(); self.contigs.len()];
        for i in zones {
            let z = &self.zones[i];
            let n = self.n_bins(z);
            if n == 0 {
                continue;
            }
            let (a, b) = self.bin(z, n - 1);
            let end = z.end.max(if b > a { b } else { a.saturating_add(1) });
            let start = z.start.max(0);
            if start < end {
                out[z.contig].push((start, end));
            }
        }
        for r in &mut out {
            r.sort_unstable();
            let mut merged: Vec<(i64, i64)> = Vec::with_capacity(r.len());
            for &(s, e) in r.iter() {
                match merged.last_mut() {
                    Some(last) if s <= last.1 => last.1 = last.1.max(e),
                    _ => merged.push((s, e)),
                }
            }
            *r = merged;
        }
        out
    }
}

impl Grid {
    /// The zones split into at most `n` groups of near-equal zone counts.
    /// Every zone is in exactly one group, and no group is empty. A grid
    /// with no zones gives one empty group, so a host still learns the
    /// output's schema from it.
    pub fn groups(&self, n: usize, by: GroupBy) -> Vec<ZoneGroup> {
        let zones = &self.core.zones;
        let mut order: Vec<usize> = (0..zones.len()).collect();
        if by == GroupBy::Genomic {
            order.sort_by_key(|&i| (zones[i].contig, zones[i].start, zones[i].end, i));
        }
        if order.is_empty() {
            return vec![ZoneGroup { zones: Vec::new() }];
        }
        let n = n.clamp(1, order.len());
        let (q, r) = (order.len() / n, order.len() % n);
        let mut out = Vec::with_capacity(n);
        let mut at = 0;
        for k in 0..n {
            let len = q + usize::from(k < r);
            out.push(ZoneGroup { zones: order[at..at + len].to_vec() });
            at += len;
        }
        out
    }

    /// The names in the grid's contig list: the zones' contigs on a zone
    /// grid, and the given contigs on a grid on the contigs.
    pub fn contig_names(&self) -> Vec<String> {
        self.core.contigs.iter().map(|(n, _)| n.clone()).collect()
    }

    /// Every zone, in zone order, as one group.
    pub fn all_zones(&self) -> ZoneGroup {
        ZoneGroup { zones: (0..self.core.zones.len()).collect() }
    }

    /// The same grid on the zones of `group` only, in the group's order.
    /// Zone ids, bins, the contig list and the output schema are unchanged.
    fn restrict(&self, group: &ZoneGroup) -> Grid {
        let core = &self.core;
        if group.zones.len() == core.zones.len() && group.zones.iter().enumerate().all(|(k, &i)| k == i) {
            return self.clone();
        }
        let sub = GridCore {
            cut: core.cut.clone(),
            contigs: core.contigs.clone(),
            contigs_given: core.contigs_given,
            whole_contigs: core.whole_contigs,
            orient: core.orient.clone(),
            zones: group.zones.iter().map(|&i| core.zones[i].clone()).collect(),
        };
        Grid { core: Arc::new(sub), ..self.clone() }
    }
}

/// An operation over a grid, set up once from the request and the input's
/// schema. Immutable, `Send` and `Sync`; states made from it share it.
#[derive(Clone)]
pub struct Operator {
    inner: Arc<OperatorInner>,
}

struct OperatorInner {
    op: Op,
    strand: Strand,
    grid: Grid,
    req: Request,
    input: SchemaRef,
    output: SchemaRef,
}

impl Operator {
    /// Checks the request against the input's schema, and fixes the output
    /// schema, before any data is seen.
    pub fn new(op: Op, grid: &Grid, req: &Request, input: SchemaRef) -> Result<Operator> {
        Self::for_strand(op, grid, req, input, Strand::All)
    }

    /// An operator on the zones of one strand, for one half of a strand
    /// dict. The grid must be oriented, and every zone must be on `+` or
    /// `-`.
    pub fn for_strand(op: Op, grid: &Grid, req: &Request, input: SchemaRef, strand: Strand) -> Result<Operator> {
        if strand != Strand::All {
            let core = &grid.core;
            if !core.oriented() {
                return Err(Error::InvalidInput("a strand dict needs an oriented grid: make it with orient=".into()));
            }
            if let Some(z) = core.zones.iter().find(|z| z.strand == ZoneStrand::Unknown) {
                return Err(Error::InvalidInput(format!("zone {}: a strand dict needs every zone on + or -, and this zone's strand is ?, . or null", z.id)));
            }
        }
        let output = output_schema(&input, grid, req, op.mode())?;
        Ok(Operator { inner: Arc::new(OperatorInner { op, strand, grid: grid.clone(), req: req.clone(), input, output }) })
    }

    /// The zones of `group` that this operator computes, in the group's
    /// order.
    fn select(&self, group: &ZoneGroup) -> ZoneGroup {
        let want = match self.inner.strand {
            Strand::All => return group.clone(),
            Strand::Plus => ZoneStrand::Plus,
            Strand::Minus => ZoneStrand::Minus,
        };
        let zones = &self.inner.grid.core.zones;
        ZoneGroup { zones: group.zones.iter().copied().filter(|&i| zones[i].strand == want).collect() }
    }

    /// The schema of every batch that a state emits.
    pub fn output_schema(&self) -> SchemaRef {
        self.inner.output.clone()
    }

    pub fn grid(&self) -> &Grid {
        &self.inner.grid
    }

    /// The intervals that `group`'s bins read, sorted by contig and start
    /// and merged per contig. A host may read only these; it must push every
    /// input row that overlaps one, and may push others. A zone past its
    /// contig's end gives its whole interval, which the host may clip.
    pub fn regions(&self, group: &ZoneGroup) -> Vec<Region> {
        let core = &self.inner.grid.core;
        let mut out = Vec::new();
        for (c, rs) in core.regions_of(self.select(group).zones.into_iter()).into_iter().enumerate() {
            for (start, end) in rs {
                out.push(Region { chrom: core.contigs[c].0.clone(), start, end });
            }
        }
        out.sort_by(|a, b| (&a.chrom, a.start).cmp(&(&b.chrom, b.start)));
        out
    }

    /// A state that computes `group`.
    pub fn state(&self, group: &ZoneGroup, order: InputOrder) -> State {
        let InputOrder::Unknown = order;
        State { op: self.clone(), grid: self.inner.grid.restrict(&self.select(group)), input: Vec::new(), output: None, report: Report::default(), finished: false }
    }

    /// One state over every zone, given the whole input at once.
    pub fn run(&self, input: &RecordBatch) -> Result<(RecordBatch, Report)> {
        let mut s = self.state(&self.inner.grid.all_zones(), InputOrder::Unknown);
        s.push(input)?;
        s.finish()?;
        let out = s.poll().expect("a finished state has its output");
        Ok((out, s.report()))
    }
}

/// Checks that two operators are the halves of one strand dict: the `+`
/// and the `-` operator over the same grid, whose outputs have the same
/// columns. A host calls it before reading either input.
pub fn check_strand_pair(plus: &Operator, minus: &Operator) -> Result<()> {
    let (p, m) = (&plus.inner, &minus.inner);
    if p.strand != Strand::Plus || m.strand != Strand::Minus || !Arc::ptr_eq(&p.grid.core, &m.grid.core) || p.op != m.op {
        return Err(Error::InvalidInput("a strand pair is a + and a - operator of one operation over one grid".into()));
    }
    if p.output != m.output {
        return Err(Error::InvalidInput("the inputs for + and - give different output columns: their value columns must have the same names and types".into()));
    }
    Ok(())
}

/// The output of a strand pair over `group`, in zone order: the rows of
/// each `+` zone from `plus`, the `+` operator's output over the group, and
/// of each `-` zone from `minus`.
pub fn interleave_strands(op: &Operator, group: &ZoneGroup, plus: &RecordBatch, minus: &RecordBatch) -> Result<RecordBatch> {
    let core = &op.inner.grid.core;
    let rows = |i: usize| match op.inner.grid.form {
        Form::Runs => core.n_bins(&core.zones[i]),
        Form::Zones { .. } => 1,
    };
    let mut at = [0usize, 0usize];
    let mut indices = Vec::with_capacity(plus.num_rows() + minus.num_rows());
    for &i in &group.zones {
        let side = usize::from(core.zones[i].strand == ZoneStrand::Minus);
        for _ in 0..rows(i) {
            indices.push((side, at[side]));
            at[side] += 1;
        }
    }
    if at != [plus.num_rows(), minus.num_rows()] {
        return Err(Error::InvalidInput("the strand outputs are not the + and - zones of this group".into()));
    }
    Ok(arrow_select::interleave::interleave_record_batch(&[plus, minus], &indices)?)
}

/// The computation of one zone group. Push input batches, poll after each
/// push, then call `finish` and poll until it gives `None`.
pub struct State {
    op: Operator,
    grid: Grid,
    input: Vec<RecordBatch>,
    output: Option<RecordBatch>,
    report: Report,
    finished: bool,
}

impl State {
    /// Takes a batch of input. Its columns must be the operator's input
    /// columns.
    pub fn push(&mut self, batch: &RecordBatch) -> Result<()> {
        if self.finished {
            return Err(Error::InvalidInput("a batch was pushed after finish".into()));
        }
        let want = &self.op.inner.input;
        if batch.schema().fields() != want.fields() {
            return Err(Error::InvalidInput("a pushed batch's columns differ from the operator's input schema".into()));
        }
        if batch.num_rows() > 0 {
            self.input.push(batch.clone());
        }
        Ok(())
    }

    /// A batch of output, when one is ready. In the `Unknown` order, the
    /// group's output is ready after `finish`, as one batch.
    pub fn poll(&mut self) -> Option<RecordBatch> {
        self.output.take()
    }

    /// The input is complete: computes the group's output.
    pub fn finish(&mut self) -> Result<()> {
        if self.finished {
            return Ok(());
        }
        self.finished = true;
        let inner = &self.op.inner;
        let input = match self.input.len() {
            0 => RecordBatch::new_empty(inner.input.clone()),
            1 => self.input.pop().expect("one batch"),
            _ => arrow_select::concat::concat_batches(&inner.input, &self.input)?,
        };
        self.input.clear();
        let (out, report) = run(&input, &self.grid, &inner.req, inner.op.mode())?;
        debug_assert_eq!(out.schema(), inner.output);
        self.output = Some(out);
        self.report = report;
        Ok(())
    }

    /// The counts of input rows that the output has no place for. Summed
    /// over groups, a count is at least the whole input's: a row in two
    /// groups' regions is pushed to both.
    pub fn report(&self) -> Report {
        self.report
    }
}

impl std::ops::AddAssign for Report {
    fn add_assign(&mut self, o: Report) {
        self.unknown_contig += o.unknown_contig;
        self.clipped += o.clipped;
        self.null_locus += o.null_locus;
    }
}
