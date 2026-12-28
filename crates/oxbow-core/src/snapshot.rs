//! Opening a file again from what its opening fetched.
//!
//! An opening asks for bytes of the main file and its companions, and
//! parses what the host gives it. A format's requests depend only on the
//! bytes it has received, so the opened file is determined by them. A
//! [`Snapshot`] keeps what a finished opening received, and [`reopen`] runs
//! the format's opening again, served from the snapshot in place of a
//! host. It fetches nothing.
//!
//! A snapshot encodes to bytes, so a host can send it to another process
//! or keep it. It is not portable across versions of oxbow: when a
//! format's opening asks for something the snapshot does not hold, or the
//! encoding changes, reopening fails, and the caller opens the file again.

use std::sync::Arc;

use crate::open::{Format, Opened, Opening, Step};
use crate::request::{Absence, Fetched, Object, Receive, Role};
use crate::{Error, Result};

/// What one object's opening received.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Entry {
    object: Object,
    size: Option<u64>,
    /// The end the host reported with `eof`.
    eof: Option<u64>,
    absent: Option<Absence>,
    /// The bytes held, as `(offset, bytes)`, sorted by offset.
    pieces: Vec<(u64, Vec<u8>)>,
}

/// What a finished opening received, for each object: its bytes, its size
/// or end, or why it was absent. Reopening the file from it gives the same
/// opened file without fetching anything.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Snapshot {
    format: String,
    /// Sorted by object, so that one opening always encodes the same way.
    entries: Vec<Entry>,
}

impl Snapshot {
    /// The snapshot of what `fetched` holds, for a file of `format`.
    pub(crate) fn of(format: &str, fetched: &Fetched) -> Self {
        let mut entries: Vec<Entry> = fetched
            .objects()
            .map(|(object, bytes, size, eof, absent)| Entry { object: object.clone(), size, eof, absent, pieces: bytes.blocks().map(|(o, b)| (o, b.to_vec())).collect() })
            .collect();
        entries.sort_by_key(|e| object_order(&e.object));
        Self { format: format.to_string(), entries }
    }

    /// The name of the format that opened the file.
    pub fn format(&self) -> &str {
        &self.format
    }

    /// The main file's size, when the opening learned it.
    pub fn size(&self) -> Option<u64> {
        self.entries.iter().find(|e| e.object == Object::Main).and_then(|e| e.size)
    }

    /// The number of bytes held, over every object.
    pub fn bytes_held(&self) -> usize {
        self.entries.iter().flat_map(|e| &e.pieces).map(|(_, b)| b.len()).sum()
    }

    /// What the snapshot holds, as an opening's [`Fetched`].
    fn fetched(&self) -> Fetched {
        let mut f = Fetched::default();
        for e in &self.entries {
            e.give(&mut f);
        }
        f.settle();
        f
    }
}

impl Entry {
    /// Hand what this entry holds to a receiver.
    fn give(&self, rx: &mut impl ReceiveInto) {
        if let Some(why) = self.absent {
            rx.absent(&self.object, why);
        }
        if let Some(s) = self.size {
            rx.size(&self.object, s);
        }
        if let Some(at) = self.eof {
            rx.eof(&self.object, at);
        }
        for (offset, bytes) in &self.pieces {
            rx.add(&self.object, *offset, bytes.clone());
        }
    }
}

/// What can receive an entry: an opening, or a [`Fetched`] built to check
/// coverage.
trait ReceiveInto {
    fn add(&mut self, object: &Object, offset: u64, bytes: Vec<u8>);
    fn size(&mut self, object: &Object, size: u64);
    fn eof(&mut self, object: &Object, at: u64);
    fn absent(&mut self, object: &Object, why: Absence);
}

impl ReceiveInto for Fetched {
    fn add(&mut self, object: &Object, offset: u64, bytes: Vec<u8>) {
        Fetched::add(self, object, offset, bytes)
    }
    fn size(&mut self, object: &Object, size: u64) {
        Fetched::size(self, object, size)
    }
    fn eof(&mut self, object: &Object, at: u64) {
        Fetched::eof(self, object, at)
    }
    fn absent(&mut self, object: &Object, why: Absence) {
        Fetched::absent(self, object, why)
    }
}

impl<T> ReceiveInto for Opening<T> {
    fn add(&mut self, object: &Object, offset: u64, bytes: Vec<u8>) {
        Receive::add(self, object, offset, bytes)
    }
    fn size(&mut self, object: &Object, size: u64) {
        Receive::size(self, object, size)
    }
    fn eof(&mut self, object: &Object, at: u64) {
        Receive::eof(self, object, at)
    }
    fn absent(&mut self, object: &Object, why: Absence) {
        Receive::absent(self, object, why)
    }
}

/// The file opened again from `snapshot`, as `format` opens it, without
/// I/O. A snapshot of another format, or one that does not hold what the
/// opening asks for, is an error.
pub fn reopen(format: &dyn Format, snapshot: &Snapshot) -> Result<Arc<dyn Opened>> {
    if snapshot.format != format.name() {
        return Err(Error::InvalidInput(format!("this snapshot is of a {} file, not a {} file", snapshot.format, format.name())));
    }
    let held = snapshot.fetched();
    let mut opening = format.open(snapshot.size())?;
    let mut given = Vec::new();
    loop {
        match opening.step()? {
            Step::Done(opened) => return Ok(opened),
            Step::Need(requests) => {
                for r in &requests {
                    if !held.covers(r) {
                        return Err(Error::InvalidInput(format!(
                            "this snapshot does not hold {:?} {:?}, which the opening asks for; it was taken by another version of oxbow, so open the file again",
                            r.object, r.range
                        )));
                    }
                    // Each object is handed over whole, once.
                    if !given.contains(&r.object) {
                        if let Some(e) = snapshot.entries.iter().find(|e| e.object == r.object) {
                            e.give(&mut opening);
                        }
                        given.push(r.object.clone());
                    }
                }
            }
        }
    }
}

// The encoding: the tag, the version, the format name, then each object.
// Integers are little-endian; a string or byte run is its u64 length, then
// its bytes; an optional value is a byte, 0 or 1, then the value.

const TAG: &[u8; 6] = b"OXSNAP";
const VERSION: u32 = 1;

impl Snapshot {
    /// The snapshot as bytes.
    pub fn to_bytes(&self) -> Vec<u8> {
        let mut out = Vec::with_capacity(self.bytes_held() + 64);
        out.extend_from_slice(TAG);
        out.extend_from_slice(&VERSION.to_le_bytes());
        put_bytes(&mut out, self.format.as_bytes());
        put_u64(&mut out, self.entries.len() as u64);
        for e in &self.entries {
            match &e.object {
                Object::Main => out.push(0),
                Object::Companion(role) => {
                    out.push(1);
                    out.push(match role {
                        Role::Index => 0,
                        Role::Fai => 1,
                        Role::Gzi => 2,
                    });
                }
                Object::Key(key) => {
                    out.push(2);
                    put_bytes(&mut out, key.as_bytes());
                }
            }
            put_option(&mut out, e.size);
            put_option(&mut out, e.eof);
            out.push(match e.absent {
                None => 0,
                Some(Absence::NotFound) => 1,
                Some(Absence::Denied) => 2,
                Some(Absence::NotLooked) => 3,
            });
            put_u64(&mut out, e.pieces.len() as u64);
            for (offset, bytes) in &e.pieces {
                put_u64(&mut out, *offset);
                put_bytes(&mut out, bytes);
            }
        }
        out
    }

    /// A snapshot from [`Snapshot::to_bytes`].
    pub fn from_bytes(bytes: &[u8]) -> Result<Self> {
        let mut r = Reader { bytes, at: 0 };
        if r.take(TAG.len())? != TAG {
            return Err(Error::InvalidInput("not a snapshot: it does not start with OXSNAP".into()));
        }
        let version = u32::from_le_bytes(r.take(4)?.try_into().unwrap());
        if version != VERSION {
            return Err(Error::InvalidInput(format!("a snapshot of encoding version {version}, which this version of oxbow does not read; open the file again")));
        }
        let format = String::from_utf8(r.run()?.to_vec()).map_err(|_| Error::InvalidInput("a snapshot's format name is not UTF-8".into()))?;
        let count = r.u64()?;
        let mut entries = Vec::new();
        for _ in 0..count {
            let object = match r.byte()? {
                0 => Object::Main,
                1 => Object::Companion(match r.byte()? {
                    0 => Role::Index,
                    1 => Role::Fai,
                    2 => Role::Gzi,
                    b => return Err(bad(format!("companion role {b}"))),
                }),
                2 => Object::Key(String::from_utf8(r.run()?.to_vec()).map_err(|_| bad("a key that is not UTF-8".into()))?),
                b => return Err(bad(format!("object kind {b}"))),
            };
            let size = r.option()?;
            let eof = r.option()?;
            let absent = match r.byte()? {
                0 => None,
                1 => Some(Absence::NotFound),
                2 => Some(Absence::Denied),
                3 => Some(Absence::NotLooked),
                b => return Err(bad(format!("absence {b}"))),
            };
            let n = r.u64()?;
            let mut pieces = Vec::new();
            for _ in 0..n {
                let offset = r.u64()?;
                pieces.push((offset, r.run()?.to_vec()));
            }
            entries.push(Entry { object, size, eof, absent, pieces });
        }
        if r.at != bytes.len() {
            return Err(bad(format!("{} bytes after its end", bytes.len() - r.at)));
        }
        Ok(Self { format, entries })
    }
}

fn bad(what: String) -> Error {
    Error::InvalidInput(format!("a corrupt snapshot: {what}"))
}

fn object_order(o: &Object) -> (u8, u8, String) {
    match o {
        Object::Main => (0, 0, String::new()),
        Object::Companion(r) => (1, *r as u8, String::new()),
        Object::Key(k) => (2, 0, k.clone()),
    }
}

fn put_u64(out: &mut Vec<u8>, v: u64) {
    out.extend_from_slice(&v.to_le_bytes());
}

fn put_bytes(out: &mut Vec<u8>, b: &[u8]) {
    put_u64(out, b.len() as u64);
    out.extend_from_slice(b);
}

fn put_option(out: &mut Vec<u8>, v: Option<u64>) {
    match v {
        None => out.push(0),
        Some(v) => {
            out.push(1);
            put_u64(out, v);
        }
    }
}

struct Reader<'a> {
    bytes: &'a [u8],
    at: usize,
}

impl<'a> Reader<'a> {
    fn take(&mut self, n: usize) -> Result<&'a [u8]> {
        let end = self.at.checked_add(n).filter(|&e| e <= self.bytes.len()).ok_or_else(|| Error::InvalidInput("a truncated snapshot".into()))?;
        let out = &self.bytes[self.at..end];
        self.at = end;
        Ok(out)
    }
    fn byte(&mut self) -> Result<u8> {
        Ok(self.take(1)?[0])
    }
    fn u64(&mut self) -> Result<u64> {
        Ok(u64::from_le_bytes(self.take(8)?.try_into().unwrap()))
    }
    fn run(&mut self) -> Result<&'a [u8]> {
        let n = usize::try_from(self.u64()?).map_err(|_| Error::InvalidInput("a truncated snapshot".into()))?;
        self.take(n)
    }
    fn option(&mut self) -> Result<Option<u64>> {
        match self.byte()? {
            0 => Ok(None),
            1 => Ok(Some(self.u64()?)),
            b => Err(bad(format!("optional flag {b}"))),
        }
    }
}
