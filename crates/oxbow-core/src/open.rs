//! Opening a file without I/O: the protocol by which a format says what it
//! needs, a host fetches it, and the opening goes on until the file is
//! parsed.
//!
//! A host drives an [`Opening`] in a loop: call `step`; on
//! [`Step::Need`], fetch each request and report it through
//! [`Receive`] (`add`, `size`, `eof`, `absent`), then call `step` again; on
//! [`Step::Done`], keep the result. [`drive`] is that loop over one
//! synchronous fetch function.
//!
//! The rules for the host, which `Opening::step` checks for every format:
//!
//! 1. **Covering a request.** Call the object's end `E`: its size, or the
//!    smallest `at` given to `eof`, when either is known. A `Span(start,
//!    end)` is covered when the opening has the bytes `[start, min(end,
//!    E))`. A `Whole` request is covered when the opening has every byte
//!    before `E`. A request that starts at or past `E` needs no bytes. An
//!    absent object covers every request for it.
//! 2. **Every request is covered before the next `step`.** The host may
//!    give more than was asked, in any order and in any number of pieces.
//!    If a request is still uncovered at the next `step`, `step` reports an
//!    error that names it. The opening does not ask again.
//! 3. **Ends.** A short read is not, by itself, an end: the host must say
//!    where the object ends, with `size` when it learns the size, or with
//!    `eof` when a response came back shorter than asked (for an HTTP 416,
//!    at the start of the range). A host that splits a range into pieces
//!    must not call `eof` for a short piece.
//! 4. **Absent, and why.** `NotFound` when the host looked and the object
//!    does not exist; `Denied` when a derived companion name was refused;
//!    `NotLooked` when the caller turned the companion off or [`derivable`]
//!    says no. For the main file, or a companion the caller named, any
//!    failure stops the host's loop with its own error, as does a network
//!    error for any object.
//! 5. **`add`, `size`, `eof` and `absent` only store.** Problems are
//!    reported by the next `step`.
//! 6. **Openings batch.** A format puts every request it can make at once
//!    into one `Need`; only requests that depend on earlier answers wait
//!    for a later round.

use std::any::Any;
use std::sync::Arc;

use crate::options::Table;
pub use crate::request::{Absence, Fetched, Object, Range, Receive, Request, Role, Step};
use crate::{Error, Result};

/// The most rounds an opening may ask for. The header loop needs at most 7
/// (64 KiB growing ×4 up to 256 MiB), plus one or two for companions; the
/// limit only catches a format that never stops asking.
pub const MAX_ROUNDS: usize = 32;

/// The first read of a header whose length is not known in advance.
pub const FIRST_READ: u64 = 64 * 1024;

/// The longest header an opening reads before it gives up.
pub const HEADER_LIMIT: u64 = 256 << 20;

/// The next read of a header that runs past `have` bytes: four times as
/// many, or an error past [`HEADER_LIMIT`].
pub fn grow_header(have: u64) -> Result<u64> {
    let next = have.saturating_mul(4).max(FIRST_READ);
    if have >= HEADER_LIMIT {
        return Err(Error::InvalidData(format!("the header runs past {HEADER_LIMIT} bytes")));
    }
    Ok(next.min(HEADER_LIMIT))
}

/// What one round of the header loop found: the parsed header, or the
/// request for more of the file.
pub enum Header<P> {
    Parsed(P),
    Need(Request),
}

/// One round of the header loop over the main file. `parse` is given the
/// bytes held from the file's start and whether they are the whole file.
/// When it fails for want of bytes (`Error::is_unexpected_eof`) and the
/// file goes on, the next request is the bytes after those held, up to
/// four times as many ([`grow_header`]); `have` records how far the loop
/// has asked. When it runs out at the file's end, the file ends inside its
/// header, and the error is `InvalidData`. Any other failure is the
/// parser's error.
pub fn read_header<P>(fetched: &Fetched, have: &mut u64, parse: impl FnOnce(&[u8], bool) -> Result<P>) -> Result<Header<P>> {
    if let Some(why) = fetched.absence(&Object::Main) {
        return Err(Error::InvalidInput(format!("the file to open is {}", why.as_str())));
    }
    let (bytes, complete) = fetched.prefix(&Object::Main);
    match parse(bytes, complete) {
        Ok(p) => Ok(Header::Parsed(p)),
        Err(e) if e.is_unexpected_eof() && !complete => {
            let held = bytes.len() as u64;
            let next = grow_header((*have).max(held))?;
            *have = next;
            Ok(Header::Need(Request::span(Object::Main, held, next)))
        }
        Err(Error::Io(e)) if e.kind() == std::io::ErrorKind::UnexpectedEof => {
            Err(Error::InvalidData(format!("the file ends inside its header ({e})")))
        }
        Err(e) => Err(e),
    }
}

/// A format's options from their JSON: the defaults for an empty string.
/// `columns` is refused: a table declares its columns, and a scan selects
/// them (`ScanOptions::columns`).
pub fn parse_options<T: serde::de::DeserializeOwned + Default>(json: &str, what: &str) -> Result<T> {
    if json.trim().is_empty() {
        return Ok(T::default());
    }
    let value: serde_json::Value = serde_json::from_str(json).map_err(|e| Error::InvalidInput(format!("bad {what} options: {e}")))?;
    if value.get("columns").is_some_and(|c| !c.is_null()) {
        return Err(Error::InvalidInput(format!("bad {what} options: columns is not a table option; a scan selects its columns")));
    }
    serde_json::from_value(value).map_err(|e| Error::InvalidInput(format!("bad {what} options: {e}")))
}

/// The first request of an opening that reads a header from the file's
/// start and may use companions: the first read of the header, and the
/// whole of each companion, in one round.
pub fn first_round(companions: &[Role]) -> Step<Arc<dyn Opened>> {
    let mut need = vec![Request::span(Object::Main, 0, FIRST_READ)];
    need.extend(companions.iter().map(|r| Request::whole(Object::Companion(*r))));
    Step::Need(need)
}

/// What a format writes: the steps of one opening, over what has been
/// received. It never sees the host and never checks the host rules.
pub trait OpenState<T>: Send {
    fn step(&mut self, fetched: &Fetched) -> Result<Step<T>>;
}

/// An opening in progress: a format's [`OpenState`] with the bytes
/// received so far. The host rules are checked here, once for every
/// format. Dropping it cancels the opening.
pub struct Opening<T> {
    state: Box<dyn OpenState<T>>,
    fetched: Fetched,
    /// The last `Need`, checked for coverage at the next `step`.
    pending: Vec<Request>,
    rounds: usize,
    done: bool,
}

impl<T> Opening<T> {
    /// An opening of `state`. `size` is the main file's size, when the host
    /// knows it; it counts as if the host had reported it.
    pub fn new(state: Box<dyn OpenState<T>>, size: Option<u64>) -> Self {
        let mut fetched = Fetched::default();
        if let Some(s) = size {
            fetched.size(&Object::Main, s);
        }
        Self { state, fetched, pending: Vec::new(), rounds: 0, done: false }
    }

    /// What the opening wants next, or its result.
    pub fn step(&mut self) -> Result<Step<T>> {
        if self.done {
            return Err(Error::InvalidInput("the opening has finished; step was called again".into()));
        }
        self.fetched.settle();
        if let Some(conflict) = self.fetched.conflicts() {
            return Err(Error::InvalidData(conflict));
        }
        if let Some(r) = self.pending.iter().find(|r| !self.fetched.covers(r)) {
            return Err(Error::InvalidInput(format!(
                "the host stepped without covering {:?} {:?}: it must add the bytes up to the object's end, and report the end with size or eof, or report the object absent",
                r.object, r.range
            )));
        }
        self.pending.clear();
        match self.state.step(&self.fetched)? {
            Step::Need(requests) => {
                if requests.is_empty() {
                    return Err(Error::InvalidData("the opening asked for nothing and did not finish".into()));
                }
                self.rounds += 1;
                if self.rounds > MAX_ROUNDS {
                    return Err(Error::InvalidData(format!("the opening asked for more after {MAX_ROUNDS} rounds")));
                }
                self.pending = requests.clone();
                Ok(Step::Need(requests))
            }
            Step::Done(t) => {
                self.done = true;
                Ok(Step::Done(t))
            }
        }
    }
}

impl<T: 'static> Opening<T> {
    /// The same opening, whose result is `f` of this one's. The bytes
    /// received, the coverage checks and the snapshot are unchanged.
    pub fn map<U>(self, f: impl FnOnce(T) -> U + Send + 'static) -> Opening<U> {
        struct Mapped<T, F> {
            inner: Box<dyn OpenState<T>>,
            f: Option<F>,
        }
        impl<T, U, F: FnOnce(T) -> U + Send> OpenState<U> for Mapped<T, F> {
            fn step(&mut self, fetched: &Fetched) -> Result<Step<U>> {
                Ok(match self.inner.step(fetched)? {
                    Step::Need(r) => Step::Need(r),
                    Step::Done(t) => Step::Done((self.f.take().expect("an opening finishes once"))(t)),
                })
            }
        }
        Opening { state: Box::new(Mapped { inner: self.state, f: Some(f) }), fetched: self.fetched, pending: self.pending, rounds: self.rounds, done: self.done }
    }
}

/// What a host's opening produces: a file, or a follow-up's result. A
/// binding that drives every kind of opening through one type holds an
/// `Opening<Outcome>` ([`Opening::map`]).
pub enum Outcome {
    File(Arc<dyn Opened>),
    /// A GFF3 file's directives.
    Directives(Vec<String>),
    /// The record count of each zoom level of a bbi file.
    ZoomCounts(Vec<u32>),
}

impl<T> Opening<T> {
    /// What the opening received, once `step` has returned `Done`, for a
    /// file of `format`. [`crate::snapshot::reopen`] opens the file again
    /// from it, without I/O.
    pub fn snapshot(&self, format: &str) -> Result<crate::snapshot::Snapshot> {
        if !self.done {
            return Err(Error::InvalidInput("a snapshot is taken once the opening has finished".into()));
        }
        Ok(crate::snapshot::Snapshot::of(format, &self.fetched))
    }
}

impl<T> Receive for Opening<T> {
    fn add(&mut self, object: &Object, offset: u64, bytes: Vec<u8>) {
        self.fetched.add(object, offset, bytes);
    }
    fn size(&mut self, object: &Object, size: u64) {
        self.fetched.size(object, size);
    }
    fn eof(&mut self, object: &Object, at: u64) {
        self.fetched.eof(object, at);
    }
    fn absent(&mut self, object: &Object, why: Absence) {
        self.fetched.absent(object, why);
    }
}

/// Drive an opening with one synchronous fetch function: local files,
/// bytes in memory, tests. `fetch` covers one request at a time.
pub fn drive<T>(mut opening: Opening<T>, mut fetch: impl FnMut(&Request, &mut dyn Receive) -> Result<()>) -> Result<T> {
    loop {
        match opening.step()? {
            Step::Need(requests) => {
                for r in &requests {
                    fetch(r, &mut opening)?;
                }
            }
            Step::Done(t) => return Ok(t),
        }
    }
}

/// [`drive`], also giving the opening's snapshot (see
/// [`crate::snapshot`]), for a file of `format`.
pub fn drive_with_snapshot<T>(mut opening: Opening<T>, format: &str, mut fetch: impl FnMut(&Request, &mut dyn Receive) -> Result<()>) -> Result<(T, crate::snapshot::Snapshot)> {
    loop {
        match opening.step()? {
            Step::Need(requests) => {
                for r in &requests {
                    fetch(r, &mut opening)?;
                }
            }
            Step::Done(t) => {
                let snapshot = opening.snapshot(format)?;
                return Ok((t, snapshot));
            }
        }
    }
}

/// One file, opened: its parsed header and index, shared by every table
/// made from it.
pub trait Opened: Send + Sync {
    /// The format's canonical name.
    fn format(&self) -> &'static str;
    /// The main file's size: learned while opening, or given to `open`.
    /// `None` when neither is known.
    fn size(&self) -> Option<u64>;
    /// Small facts known at open, as JSON, built once.
    fn info(&self) -> &serde_json::Value;
    /// A table, as the caller declares it. `options` is the format's
    /// options JSON (empty for the defaults).
    fn table(&self, options: &str) -> Result<Arc<dyn Table>>;
    /// The format's own type, for its own methods.
    fn as_any(&self) -> &dyn Any;
}

/// A companion file a format can read, and the names to try, in order.
#[derive(Debug, Clone, Copy)]
pub struct CompanionSpec {
    pub role: Role,
    pub names: &'static [Name],
}

/// One way to derive a companion's name from the main file's.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Name {
    /// The main name with this suffix: `x.bam` -> `x.bam.bai`.
    Append(&'static str),
    /// The main name with its extension replaced: `x.bam` -> `x.bai`.
    Replace { extension: &'static str, with: &'static str },
}

/// The path part of a location and the rest (`?query` or `#fragment`).
fn split_query(main: &str) -> (&str, &str) {
    match main.find(['?', '#']) {
        Some(i) => main.split_at(i),
        None => (main, ""),
    }
}

impl Name {
    /// The companion's location: the name applied to the path part of
    /// `main`, keeping any query string (`x.bam?download=1` ->
    /// `x.bam.bai?download=1`). `None` when the name does not apply, such
    /// as a `Replace` whose extension is not there.
    pub fn apply(&self, main: &str) -> Option<String> {
        let (path, rest) = split_query(main);
        self.apply_split(path, rest)
    }

    /// The name applied to `path`, with `rest` put back after it.
    fn apply_split(&self, path: &str, rest: &str) -> Option<String> {
        match self {
            Name::Append(suffix) => Some(format!("{path}{suffix}{rest}")),
            Name::Replace { extension, with } => {
                let stem = path.strip_suffix(extension)?;
                if stem.is_empty() || stem.ends_with('/') {
                    return None;
                }
                Some(format!("{stem}{with}{rest}"))
            }
        }
    }
}

/// The locations a host tries for a companion, in order: each of the
/// spec's names applied to `main`, without repeats. None when names cannot
/// be derived from `main` ([`derivable`]); the host then answers
/// `absent(NotLooked)`. The host fetches each in turn and uses the first
/// that exists.
pub fn candidates(main: &str, spec: &CompanionSpec) -> Vec<String> {
    if !derivable(main) {
        return Vec::new();
    }
    let mut out: Vec<String> = Vec::new();
    for name in spec.names {
        if let Some(c) = name.apply(main) {
            if !out.contains(&c) {
                out.push(c);
            }
        }
    }
    out
}

/// The locations a host tries for a companion of a file named by a local
/// path, in order. Unlike [`candidates`], `main` is not read as a URL: a
/// `?` or `#` is part of the file name (`a?b.bam` -> `a?b.bam.bai`), and
/// no name is refused as signed.
pub fn path_candidates(main: &str, spec: &CompanionSpec) -> Vec<String> {
    let mut out: Vec<String> = Vec::new();
    for name in spec.names {
        if let Some(c) = name.apply_split(main, "") {
            if !out.contains(&c) {
                out.push(c);
            }
        }
    }
    out
}

/// Whether names can be derived from `main` at all. False for a URL that
/// carries a known signature parameter (`X-Amz-Signature`,
/// `X-Goog-Signature`, an Azure SAS `sig`), since changing its path breaks
/// the signature.
pub fn derivable(main: &str) -> bool {
    let Some((_, query)) = main.split_once('?') else { return true };
    let query = query.split('#').next().unwrap_or("");
    !query.split('&').any(|pair| {
        let key = pair.split('=').next().unwrap_or("");
        key.eq_ignore_ascii_case("x-amz-signature") || key.eq_ignore_ascii_case("x-goog-signature") || key == "sig"
    })
}

/// A file format, as the registry lists it.
/// What a format's records allow, the same for every host.
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize)]
pub struct Capabilities {
    /// The records have a locus, so a host can read regions of the file.
    pub regions: bool,
    /// Some records have no position, as an alignment file's unplaced
    /// reads, which a host can read on their own.
    pub unplaced: bool,
}

impl Capabilities {
    /// Records with a locus, every one placed.
    pub const LOCI: Self = Self { regions: true, unplaced: false };
    /// Records with a locus, and some without a position.
    pub const ALIGNMENTS: Self = Self { regions: true, unplaced: true };
    /// Records without a locus.
    pub const RECORDS: Self = Self { regions: false, unplaced: false };
}

pub trait Format: Send + Sync {
    /// The canonical name: `"bam"`, `"gff"`, `"bigwig"`.
    fn name(&self) -> &'static str;
    /// What the format's records allow.
    fn capabilities(&self) -> Capabilities;
    /// Other names hosts use: `"gff3"` for `"gff"`, `"generic"` for
    /// `"tabix"`.
    fn aliases(&self) -> &'static [&'static str] {
        &[]
    }
    /// The companions the format may ask for, with their names in the
    /// order a host tries them.
    fn companions(&self) -> &'static [CompanionSpec] {
        &[]
    }
    /// Start opening. `size` is the main file's size, when the host knows
    /// it.
    fn open(&self, size: Option<u64>) -> Result<Opening<Arc<dyn Opened>>>;
}

/// The formats a build knows, assembled by the facade from each format
/// crate's `formats()`.
pub struct Registry {
    formats: Vec<&'static dyn Format>,
}

impl Registry {
    /// An error on a name or alias used twice.
    pub fn new(formats: impl IntoIterator<Item = &'static dyn Format>) -> Result<Self> {
        let formats: Vec<_> = formats.into_iter().collect();
        let mut seen: Vec<&str> = Vec::new();
        for f in &formats {
            for name in std::iter::once(f.name()).chain(f.aliases().iter().copied()) {
                if seen.contains(&name) {
                    return Err(Error::InvalidInput(format!("two formats are named {name:?}")));
                }
                seen.push(name);
            }
        }
        Ok(Self { formats })
    }

    /// The format with this name or alias.
    pub fn by_name(&self, name: &str) -> Option<&'static dyn Format> {
        self.formats.iter().copied().find(|f| f.name() == name || f.aliases().contains(&name))
    }

    pub fn iter(&self) -> impl Iterator<Item = &'static dyn Format> + '_ {
        self.formats.iter().copied()
    }
}

/// The outcome for a companion, as `info()` records it: `"found"`, or why
/// it is absent; `None` when the opening never asked for it.
pub fn companion_outcome(fetched: &Fetched, role: Role) -> Option<&'static str> {
    let object = Object::Companion(role);
    match fetched.absence(&object) {
        Some(why) => Some(why.as_str()),
        None => fetched.end(&object).map(|_| "found"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Asks for `[0, 100)` of the main file and the whole index, then for
    /// `[100, 200)` when the main file is longer, then returns what it has.
    struct Toy {
        round: usize,
    }

    impl OpenState<(Vec<u8>, Option<Vec<u8>>)> for Toy {
        fn step(&mut self, fetched: &Fetched) -> Result<Step<(Vec<u8>, Option<Vec<u8>>)>> {
            self.round += 1;
            let index = Object::Companion(Role::Index);
            match self.round {
                1 => Ok(Step::Need(vec![Request::span(Object::Main, 0, 100), Request::whole(index)])),
                2 if fetched.end(&Object::Main).is_none_or(|e| e > 100) => Ok(Step::Need(vec![Request::span(Object::Main, 100, 200)])),
                _ => {
                    let (main, _) = fetched.prefix(&Object::Main);
                    Ok(Step::Done((main.to_vec(), fetched.whole(&index).map(<[u8]>::to_vec))))
                }
            }
        }
    }

    fn toy(size: Option<u64>) -> Opening<(Vec<u8>, Option<Vec<u8>>)> {
        Opening::new(Box::new(Toy { round: 0 }), size)
    }

    fn bytes(n: usize) -> Vec<u8> {
        (0..n).map(|i| i as u8).collect()
    }

    /// A host over `main` and an optional index, answering each request in
    /// `pieces` pieces, last first, reporting ends with `size` or `eof`.
    fn host(main: Vec<u8>, index: Option<Vec<u8>>, pieces: usize, sizes: bool) -> impl FnMut(&Request, &mut dyn Receive) -> Result<()> {
        move |r, rx| {
            let file = match &r.object {
                Object::Main => &main,
                Object::Companion(Role::Index) => match &index {
                    Some(i) => i,
                    None => {
                        rx.absent(&r.object, Absence::NotFound);
                        return Ok(());
                    }
                },
                _ => unreachable!(),
            };
            let len = file.len() as u64;
            let (s, e) = match r.range {
                Range::Whole => (0, len),
                Range::Span(s, e) => (s, e),
            };
            let (s, e) = (s.min(len), e.min(len));
            let step = ((e - s) as usize).div_ceil(pieces).max(1);
            let mut cuts: Vec<_> = (s as usize..e as usize).step_by(step).map(|a| (a, (a + step).min(e as usize))).collect();
            cuts.reverse();
            for (a, b) in cuts {
                rx.add(&r.object, a as u64, file[a..b].to_vec());
            }
            if sizes {
                rx.size(&r.object, len);
            } else if e < match r.range { Range::Whole => u64::MAX, Range::Span(_, e) => e } {
                rx.eof(&r.object, e);
            }
            Ok(())
        }
    }

    #[test]
    fn pieces_in_any_order_with_sizes_or_ends() {
        for sizes in [true, false] {
            for pieces in [1, 3] {
                let (main, index) = drive(toy(None), host(bytes(150), Some(bytes(10)), pieces, sizes)).unwrap();
                assert_eq!(main, bytes(150), "sizes {sizes}, {pieces} pieces");
                assert_eq!(index, Some(bytes(10)));
            }
        }
    }

    #[test]
    fn a_short_file_finishes_in_one_round_and_an_absent_index_is_none() {
        let mut rounds = 0;
        let mut h = host(bytes(40), None, 1, false);
        let (main, index) = drive(toy(None), |r, rx| {
            rounds += 1;
            h(r, rx)
        })
        .unwrap();
        assert_eq!((main, index, rounds), (bytes(40), None, 2), "two requests in one round");
    }

    #[test]
    fn a_size_given_to_open_counts_as_reported() {
        // The host reports no end; the size given to `open` covers the
        // short read of the main file.
        let main = bytes(40);
        let out = drive(toy(Some(40)), |r, rx| {
            match &r.object {
                Object::Main => rx.add(&r.object, 0, main.clone()),
                _ => rx.absent(&r.object, Absence::NotLooked),
            }
            Ok(())
        })
        .unwrap();
        assert_eq!(out.0, main);
    }

    #[test]
    fn a_short_read_without_an_end_is_reported_by_name() {
        let err = drive(toy(None), |r, rx| {
            if r.object == Object::Main {
                rx.add(&r.object, 0, bytes(40));
            } else {
                rx.absent(&r.object, Absence::NotFound);
            }
            Ok(())
        })
        .unwrap_err()
        .to_string();
        assert!(err.contains("Main") && err.contains("Span(0, 100)"), "{err}");
    }

    #[test]
    fn conflicting_sizes_and_bytes_past_the_end_are_errors() {
        let mut o = toy(None);
        let Step::Need(_) = o.step().unwrap() else { panic!() };
        o.add(&Object::Main, 0, bytes(100));
        o.size(&Object::Main, 300);
        o.size(&Object::Main, 400);
        o.absent(&Object::Companion(Role::Index), Absence::NotFound);
        assert!(o.step().unwrap_err().to_string().contains("two sizes"));

        let mut o = toy(None);
        let Step::Need(_) = o.step().unwrap() else { panic!() };
        o.add(&Object::Main, 0, bytes(100));
        o.eof(&Object::Main, 50);
        o.absent(&Object::Companion(Role::Index), Absence::NotFound);
        assert!(o.step().unwrap_err().to_string().contains("past its end"));
    }

    #[test]
    fn a_request_past_the_end_is_covered_by_the_end_alone() {
        let mut o = toy(None);
        let Step::Need(_) = o.step().unwrap() else { panic!() };
        o.add(&Object::Main, 0, bytes(100));
        o.absent(&Object::Companion(Role::Index), Absence::NotFound);
        let Step::Need(r) = o.step().unwrap() else { panic!() };
        assert_eq!(r, vec![Request::span(Object::Main, 100, 200)]);
        // An HTTP 416: no bytes, an end at the range's start.
        o.eof(&Object::Main, 100);
        let Step::Done((main, _)) = o.step().unwrap() else { panic!() };
        assert_eq!(main, bytes(100));
        assert!(o.step().is_err(), "step after Done");
    }

    #[test]
    fn a_mapped_opening_keeps_the_checks_and_the_snapshot() {
        let (main, index) = drive(toy(None).map(|(m, i)| (m.len(), i.map(|i| i.len()))), host(bytes(150), Some(bytes(10)), 3, false)).unwrap();
        assert_eq!((main, index), (150, Some(10)));

        // A short read without an end is still refused.
        let mut o = toy(None).map(|(m, _)| m.len());
        let Step::Need(_) = o.step().unwrap() else { panic!() };
        o.add(&Object::Main, 0, bytes(40));
        o.absent(&Object::Companion(Role::Index), Absence::NotFound);
        assert!(o.step().unwrap_err().to_string().contains("Span(0, 100)"));

        // The snapshot is the unmapped opening's.
        let (n, snapshot) = drive_with_snapshot(toy(Some(40)).map(|(m, _)| m.len()), "toy", host(bytes(40), None, 1, true)).unwrap();
        let (_, expected) = drive_with_snapshot(toy(Some(40)), "toy", host(bytes(40), None, 1, true)).unwrap();
        assert_eq!(n, 40);
        assert_eq!(snapshot.to_bytes(), expected.to_bytes());
    }

    #[test]
    fn the_round_limit_stops_a_format_that_never_finishes() {
        struct Forever;
        impl OpenState<()> for Forever {
            fn step(&mut self, _: &Fetched) -> Result<Step<()>> {
                Ok(Step::Need(vec![Request::span(Object::Main, 0, 1)]))
            }
        }
        let err = drive(Opening::new(Box::new(Forever), Some(1)), |r, rx| {
            rx.add(&r.object, 0, vec![0]);
            Ok(())
        })
        .unwrap_err()
        .to_string();
        assert!(err.contains("32 rounds"), "{err}");
    }

    #[test]
    fn the_header_grows_by_four_up_to_its_limit() {
        let mut n = FIRST_READ;
        let mut reads = vec![n];
        while let Ok(next) = grow_header(n) {
            n = next;
            reads.push(n);
        }
        assert_eq!(reads.len(), 7, "{reads:?}");
        assert_eq!(*reads.last().unwrap(), HEADER_LIMIT);
    }

    #[test]
    fn names_apply_to_the_path_and_keep_the_query() {
        let bai = Name::Append(".bai");
        let stem = Name::Replace { extension: ".bam", with: ".bai" };
        assert_eq!(bai.apply("x.bam").as_deref(), Some("x.bam.bai"));
        assert_eq!(stem.apply("dir/x.bam").as_deref(), Some("dir/x.bai"));
        assert_eq!(bai.apply("https://h/x.bam?download=1").as_deref(), Some("https://h/x.bam.bai?download=1"));
        assert_eq!(stem.apply("https://h/x.bam?download=1").as_deref(), Some("https://h/x.bai?download=1"));
        assert_eq!(stem.apply("x.cram"), None);
        assert_eq!(stem.apply("dir/.bam"), None);
        assert!(derivable("s3://b/x.bam"));
        assert!(derivable("https://h/x.bam?download=1"));
        assert!(!derivable("https://h/x.bam?X-Amz-Algorithm=a&X-Amz-Signature=abc"));
        assert!(!derivable("https://h/x.bam?x-goog-signature=abc"));
        assert!(!derivable("https://acct.blob.core.windows.net/c/x.bam?sv=1&sig=abc"));
    }

    #[test]
    fn the_registry_refuses_a_name_used_twice() {
        struct F(&'static str, &'static [&'static str]);
        impl Format for F {
            fn name(&self) -> &'static str {
                self.0
            }
            fn capabilities(&self) -> Capabilities {
                Capabilities::RECORDS
            }
            fn aliases(&self) -> &'static [&'static str] {
                self.1
            }
            fn open(&self, _: Option<u64>) -> Result<Opening<Arc<dyn Opened>>> {
                unimplemented!()
            }
        }
        static GFF: F = F("gff", &["gff3"]);
        static GTF: F = F("gtf", &[]);
        static CLASH: F = F("gff3", &[]);
        let r = Registry::new([&GFF as &dyn Format, &GTF]).unwrap();
        assert_eq!(r.by_name("gff3").unwrap().name(), "gff");
        assert!(r.by_name("vcf").is_none());
        assert!(Registry::new([&GFF as &dyn Format, &CLASH]).is_err());
    }
}
