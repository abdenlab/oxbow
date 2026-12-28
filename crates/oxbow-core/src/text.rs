//! Helpers shared by the text formats.

use std::borrow::Cow;

use crate::{Error, Result};

/// How a text file is encoded, as its first bytes show.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Encoding {
    Plain,
    /// gzip that is not BGZF: it can only be read whole.
    Gzip,
    /// BGZF (bgzip): it can be indexed.
    Bgzf,
}

/// The encoding of a file from its first bytes. `complete` says the bytes
/// are the whole file. A file that does not start with gzip's magic is
/// plain (text cannot start with it), and so is an empty file. A gzip file
/// is BGZF when its first 18 bytes pass noodles' own BGZF header check
/// (`noodles-bgzf`, `io/reader/frame.rs`), so that a file classed as BGZF
/// is one noodles reads. Fewer than 18 bytes after gzip's magic is an
/// error at the file's end, and needs more bytes before it.
pub fn encoding(head: &[u8], complete: bool) -> Result<Encoding> {
    if !is_gzip(head) {
        if head.len() < 2 && !complete {
            return Err(Error::Io(std::io::Error::new(std::io::ErrorKind::UnexpectedEof, "too few bytes to tell the encoding")));
        }
        return Ok(Encoding::Plain);
    }
    if head.len() < 18 {
        return Err(if complete {
            Error::InvalidData("the file starts like gzip but is too short to be one".into())
        } else {
            Error::Io(std::io::Error::new(std::io::ErrorKind::UnexpectedEof, "too few bytes to tell gzip from BGZF"))
        });
    }
    Ok(if is_bgzf(head) { Encoding::Bgzf } else { Encoding::Gzip })
}

/// Whether the bytes start a BGZF block, by noodles' own header check.
pub fn is_bgzf(head: &[u8]) -> bool {
    head.len() >= 18 && is_gzip(head) && head[2] == 0x08 && head[3] == 0x04 && head[10..12] == [6, 0] && head[12..14] == *b"BC" && head[14..16] == [2, 0]
}

/// A reader of the decoded bytes at the start of a file, whatever its
/// encoding: BGZF, plain gzip (one member or several), or plain. When
/// `bytes` is only a prefix of a compressed file, reading past its end
/// gives an `UnexpectedEof` error.
pub fn decoded(bytes: &[u8]) -> Box<dyn std::io::BufRead + '_> {
    use std::io::{BufReader, Cursor};
    if is_bgzf(bytes) {
        Box::new(BufReader::new(noodles::bgzf::io::Reader::new(Cursor::new(bytes))))
    } else if is_gzip(bytes) {
        Box::new(BufReader::new(flate2::read::MultiGzDecoder::new(Cursor::new(bytes))))
    } else {
        Box::new(Cursor::new(bytes))
    }
}

/// Whether the bytes start a gzip member (BGZF included).
pub fn is_gzip(bytes: &[u8]) -> bool {
    bytes.len() >= 2 && bytes[0] == 0x1f && bytes[1] == 0x8b
}

/// Undo `%XX` escapes, as GFF3 and VCF 4.3 write them. A `%` not followed
/// by two hex digits is kept as written, since some files
/// never encode `%`. The result must be UTF-8.
/// Text without `%` is borrowed.
pub fn percent_decode(s: &[u8]) -> Result<Cow<'_, str>> {
    if !s.contains(&b'%') {
        return utf8(s);
    }
    let mut out = Vec::with_capacity(s.len());
    let mut i = 0;
    while i < s.len() {
        if s[i] == b'%' {
            let hex = s
                .get(i + 1..i + 3)
                .filter(|h| h.iter().all(u8::is_ascii_hexdigit))
                .and_then(|h| u8::from_str_radix(std::str::from_utf8(h).ok()?, 16).ok());
            match hex {
                Some(b) => {
                    out.push(b);
                    i += 3;
                }
                None => {
                    out.push(b'%');
                    i += 1;
                }
            }
        } else {
            out.push(s[i]);
            i += 1;
        }
    }
    String::from_utf8(out).map(Cow::Owned).map_err(|_| Error::InvalidData("invalid UTF-8".into()))
}

/// A field as UTF-8; invalid UTF-8 is an error, not replaced.
pub fn utf8(s: &[u8]) -> Result<Cow<'_, str>> {
    std::str::from_utf8(s).map(Cow::Borrowed).map_err(|_| Error::InvalidData("invalid UTF-8".into()))
}
