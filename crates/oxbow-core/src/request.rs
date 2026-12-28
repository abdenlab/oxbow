//! What an opening asks a host for, and how the host hands it over.
//!
//! Opening a file takes one or more rounds of fetching: the header, the
//! index, and for some formats a few more pieces. The core never fetches.
//! An opening says which objects and byte ranges it needs ([`Request`]),
//! the host fetches them and reports what it got through [`Receive`], and
//! the opening goes on. [`Fetched`] holds what has been received.
//! [`crate::open`] has the openings and the rules a host follows.

use std::collections::HashMap;

use crate::source::SparseBuffer;

/// A file that sits beside the main one, by what it is for. The host
/// resolves it to a location (see [`crate::open::CompanionSpec`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Role {
    /// A BAI, CSI, TBI or CRAI index.
    Index,
    /// A FASTA's `.fai`.
    Fai,
    /// A bgzipped FASTA's `.gzi`.
    Gzi,
}

/// An object that an opening reads. The host resolves it to a location in
/// its own file system; the core never sees a path.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub enum Object {
    /// The file the caller named.
    Main,
    /// A file beside the main one, by role.
    Companion(Role),
    /// An object inside the main location, by a key relative to it.
    /// Reserved for Zarr stores; no format uses it yet.
    Key(String),
}

/// The names hosts give objects, one table for [`Object::as_str`] and
/// its `FromStr`. A key has no name of its own here: it is named by its
/// key.
const OBJECT_NAMES: [(&str, Object); 4] = [("main", Object::Main), ("index", Object::Companion(Role::Index)), ("fai", Object::Companion(Role::Fai)), ("gzi", Object::Companion(Role::Gzi))];

impl Object {
    /// The name a host gives the object in the open protocol: `"main"`,
    /// `"index"`, `"fai"`, `"gzi"`, or `"key"` for a key.
    pub fn as_str(&self) -> &'static str {
        OBJECT_NAMES.iter().find(|(_, o)| o == self).map_or("key", |(name, _)| name)
    }
}

/// An object by the name a host gives it ([`Object::as_str`]). A key is
/// refused, since it needs its key.
impl std::str::FromStr for Object {
    type Err = crate::Error;
    fn from_str(name: &str) -> crate::Result<Self> {
        match OBJECT_NAMES.iter().find(|(n, _)| *n == name) {
            Some((_, o)) => Ok(o.clone()),
            None => Err(crate::Error::InvalidInput(format!("no object {name:?}: main, index, fai or gzi"))),
        }
    }
}

/// Which bytes of an object a request covers.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Range {
    /// The whole object.
    Whole,
    /// Bytes `[start, end)`.
    Span(u64, u64),
}

/// One object, or a range of it, that an opening needs.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Request {
    pub object: Object,
    pub range: Range,
}

impl Request {
    pub fn whole(object: Object) -> Self {
        Self { object, range: Range::Whole }
    }

    pub fn span(object: Object, start: u64, end: u64) -> Self {
        Self { object, range: Range::Span(start, end) }
    }
}

/// Why an object is absent.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Absence {
    /// The host looked, and it does not exist.
    NotFound,
    /// The host looked at a derived companion name and was refused, as S3
    /// refuses a missing key to a caller that cannot list the bucket.
    Denied,
    /// The host did not look: the caller turned the companion off, or the
    /// location gives no names to derive.
    NotLooked,
}

impl Absence {
    /// The word `info()` and the opening's messages record for it:
    /// `"absent"`, `"denied"` or `"not looked for"`. A host reports an
    /// absence with other words, which `FromStr` reads.
    pub fn as_str(self) -> &'static str {
        match self {
            Absence::NotFound => "absent",
            Absence::Denied => "denied",
            Absence::NotLooked => "not looked for",
        }
    }
}

/// An absence as a host reports it: `"not found"`, `"denied"` or `"not
/// looked"`. These are not the words of [`Absence::as_str`].
impl std::str::FromStr for Absence {
    type Err = crate::Error;
    fn from_str(why: &str) -> crate::Result<Self> {
        match why {
            "not found" => Ok(Absence::NotFound),
            "denied" => Ok(Absence::Denied),
            "not looked" => Ok(Absence::NotLooked),
            other => Err(crate::Error::InvalidInput(format!("an absence is \"not found\", \"denied\" or \"not looked\", not {other:?}"))),
        }
    }
}

/// How the host hands over what it fetched. The methods only store: they
/// never parse and never fail. Problems, such as two different sizes for
/// one object, are reported by the next `step`.
pub trait Receive {
    /// Bytes of `object` starting at `offset`, in any order and in as many
    /// pieces as the host likes.
    fn add(&mut self, object: &Object, offset: u64, bytes: Vec<u8>);
    /// The exact size of `object`.
    fn size(&mut self, object: &Object, size: u64);
    /// `object` has no bytes at or past `at`. For a host that learns where
    /// an object ends without learning its size: a response shorter than
    /// the range asked for, or an HTTP 416 (`at` is then the range's start).
    fn eof(&mut self, object: &Object, at: u64);
    /// `object` is absent, and why.
    fn absent(&mut self, object: &Object, why: Absence);
}

/// What an opening, or a follow-up opening, wants next or produced.
#[derive(Debug)]
pub enum Step<T> {
    /// Cover these requests, then call `step` again.
    Need(Vec<Request>),
    /// Finished. Calling `step` again is an error.
    Done(T),
}

/// What has been received for one object.
#[derive(Debug, Default)]
struct Held {
    bytes: SparseBuffer,
    /// Pieces added since the buffer was last merged.
    dirty: bool,
    size: Option<u64>,
    /// The smallest `at` given to `eof`.
    eof: Option<u64>,
    absent: Option<Absence>,
    /// What the host reported that cannot all be true, for `step` to name.
    conflicts: Vec<String>,
}

impl Held {
    /// The object's end: its size, or the smallest `eof`, when known.
    fn end(&self) -> Option<u64> {
        match (self.size, self.eof) {
            (Some(s), Some(e)) => Some(s.min(e)),
            (s, e) => s.or(e),
        }
    }
}

/// The bytes received so far: one sparse buffer per object, the known ends
/// and sizes, and the absent objects with their reasons.
#[derive(Debug, Default)]
pub struct Fetched {
    objects: HashMap<Object, Held>,
}

impl Fetched {
    pub(crate) fn add(&mut self, object: &Object, offset: u64, bytes: Vec<u8>) {
        if bytes.is_empty() {
            return;
        }
        let h = self.objects.entry(object.clone()).or_default();
        h.bytes.insert(offset, bytes);
        h.dirty = true;
    }

    pub(crate) fn size(&mut self, object: &Object, size: u64) {
        let h = self.objects.entry(object.clone()).or_default();
        match h.size {
            Some(s) if s != size => h.conflicts.push(format!("two sizes, {s} and {size}")),
            _ => h.size = Some(size),
        }
    }

    pub(crate) fn eof(&mut self, object: &Object, at: u64) {
        let h = self.objects.entry(object.clone()).or_default();
        h.eof = Some(h.eof.map_or(at, |e| e.min(at)));
    }

    pub(crate) fn absent(&mut self, object: &Object, why: Absence) {
        self.objects.entry(object.clone()).or_default().absent = Some(why);
    }

    /// Merge each buffer's pieces, so that a range spanning two of them is
    /// one slice.
    pub(crate) fn settle(&mut self) {
        for h in self.objects.values_mut() {
            if h.dirty {
                h.bytes.merge_adjacent();
                h.dirty = false;
            }
        }
    }

    /// What the host reported that cannot all be true: two sizes, an end
    /// before bytes that were added, bytes for an absent object.
    pub(crate) fn conflicts(&self) -> Option<String> {
        for (object, h) in &self.objects {
            let mut found = h.conflicts.clone();
            if let (Some(end), Some(last)) = (h.end(), h.bytes.last_end()) {
                if last > end {
                    found.push(format!("bytes up to {last} past its end at {end}"));
                }
            }
            if h.absent.is_some() && !h.bytes.is_empty() {
                found.push("bytes, and also reported absent".to_string());
            }
            if let Some(f) = found.first() {
                return Some(format!("the host reported {object:?} with {f}"));
            }
        }
        None
    }

    /// Whether `request` is covered: its bytes
    /// are held up to the object's end, or the object is absent.
    pub(crate) fn covers(&self, request: &Request) -> bool {
        let Some(h) = self.objects.get(&request.object) else { return false };
        if h.absent.is_some() {
            return true;
        }
        let end = h.end();
        let (start, stop) = match (request.range, end) {
            (Range::Whole, None) => return false,
            (Range::Whole, Some(e)) => (0, e),
            (Range::Span(s, e), Some(end)) => (s, e.min(end)),
            (Range::Span(s, e), None) => (s, e),
        };
        start >= stop || h.bytes.slice(start, stop).is_some()
    }

    /// The object's end, its size or the smallest `eof`, when known.
    pub fn end(&self, object: &Object) -> Option<u64> {
        self.objects.get(object).and_then(Held::end)
    }

    /// The object's size, when the host reported one.
    pub fn size_of(&self, object: &Object) -> Option<u64> {
        self.objects.get(object).and_then(|h| h.size)
    }

    /// Why the object is absent, if it is.
    pub fn absence(&self, object: &Object) -> Option<Absence> {
        self.objects.get(object).and_then(|h| h.absent)
    }

    /// The bytes `[start, end)` of the object, clipped to its end, when
    /// they are held in one piece.
    pub fn slice(&self, object: &Object, start: u64, end: u64) -> Option<&[u8]> {
        let h = self.objects.get(object)?;
        let end = h.end().map_or(end, |e| end.min(e));
        if start >= end {
            return Some(&[]);
        }
        h.bytes.slice(start, end)
    }

    /// The whole object, when its end is known and every byte is held.
    pub fn whole(&self, object: &Object) -> Option<&[u8]> {
        let end = self.end(object)?;
        self.slice(object, 0, end)
    }

    /// The held bytes from the object's start, as far as they run without
    /// a gap, and whether they reach its end.
    pub fn prefix(&self, object: &Object) -> (&[u8], bool) {
        let Some(h) = self.objects.get(object) else { return (&[], false) };
        let bytes = h.bytes.slice_up_to(0, u64::MAX).unwrap_or(&[]);
        let complete = h.end().is_some_and(|e| bytes.len() as u64 >= e);
        let bytes = match h.end() {
            Some(e) if (bytes.len() as u64) > e => &bytes[..e as usize],
            _ => bytes,
        };
        (bytes, complete)
    }

    /// Every object, with its bytes, size, end as reported by `eof`, and
    /// absence, for a snapshot.
    pub(crate) fn objects(&self) -> impl Iterator<Item = (&Object, &SparseBuffer, Option<u64>, Option<u64>, Option<Absence>)> {
        self.objects.iter().map(|(o, h)| (o, &h.bytes, h.size, h.eof, h.absent))
    }

    /// The object's sparse buffer, for parsers that read through a
    /// [`crate::source::SparseReader`].
    pub fn buffer(&self, object: &Object) -> Option<&SparseBuffer> {
        self.objects.get(object).map(|h| &h.bytes)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn object_names_round_trip() {
        for name in ["main", "index", "fai", "gzi"] {
            let o: Object = name.parse().unwrap();
            assert_eq!(o.as_str(), name);
        }
        assert_eq!(Object::Key("a/b".into()).as_str(), "key");
        assert_eq!("key".parse::<Object>().unwrap_err().message(), r#"no object "key": main, index, fai or gzi"#);
        assert_eq!("bai".parse::<Object>().unwrap_err().message(), r#"no object "bai": main, index, fai or gzi"#);
    }

    #[test]
    fn absences_read_the_host_words_and_show_the_report_words() {
        let read = |w: &str| w.parse::<Absence>().unwrap();
        assert_eq!([read("not found"), read("denied"), read("not looked")], [Absence::NotFound, Absence::Denied, Absence::NotLooked]);
        assert_eq!([Absence::NotFound, Absence::Denied, Absence::NotLooked].map(Absence::as_str), ["absent", "denied", "not looked for"]);
        assert_eq!("absent".parse::<Absence>().unwrap_err().message(), r#"an absence is "not found", "denied" or "not looked", not "absent""#);
    }
}
