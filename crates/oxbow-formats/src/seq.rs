//! Sequence records: the schema, the batch builder, and the
//! stream readers over FASTA and FASTQ text, which `fasta.rs` and
//! `fastq.rs` drive. One row per record, `name` and `description` from the
//! header line, the sequence as the file has it, quality
//! scores decoded to Phred.

use std::sync::Arc;

use arrow_array::builder::{LargeStringBuilder, ListBuilder, StringBuilder, UInt8Builder};
use arrow_array::{ArrayRef, RecordBatch};
use arrow_schema::{DataType, Field, Schema, SchemaRef};

use crate::scan::{StreamReader, line_at};
use crate::{Error, Result};

/// A batch ends early when its text would near the 32-bit offset limit,
/// whatever the row budget says.
const BATCH_BYTES: usize = 1 << 30;

/// `name` and `description` of a header: the text after the
/// leading `>` or `@`, split at the first space or tab, the description
/// trimmed and null when empty. A header that is not UTF-8 is an error.
pub fn header_parts(header: &[u8]) -> Result<(String, Option<String>)> {
    let text = std::str::from_utf8(header).map_err(|_| Error::InvalidData(format!("the header {:?} is not UTF-8", snippet(header))))?;
    Ok(match text.find([' ', '\t']) {
        Some(i) => {
            let d = text[i + 1..].trim();
            (text[..i].to_string(), (!d.is_empty()).then(|| d.to_string()))
        }
        None => (text.to_string(), None),
    })
}

/// The sequence schema: a FASTA sequence is `LargeUtf8`, a FASTQ one
/// `Utf8`; `quality_scores` only when asked, with its nullability.
pub fn seq_schema(large: bool, quality: Option<bool>) -> Schema {
    let mut fields = vec![
        Field::new("name", DataType::Utf8, false),
        Field::new("description", DataType::Utf8, true),
        Field::new("sequence", if large { DataType::LargeUtf8 } else { DataType::Utf8 }, false),
    ];
    if let Some(nullable) = quality {
        fields.push(Field::new("quality_scores", DataType::List(Arc::new(Field::new("item", DataType::UInt8, false))), nullable));
    }
    crate::options::schema_id(Schema::new(fields), "sequence/0.1")
}

enum SeqText {
    Small(StringBuilder),
    Large(LargeStringBuilder),
}

/// Builds sequence batches.
struct SeqBuilder {
    schema: SchemaRef,
    name: StringBuilder,
    description: StringBuilder,
    sequence: SeqText,
    quality: Option<ListBuilder<UInt8Builder>>,
    rows: usize,
    bytes: usize,
}

impl SeqBuilder {
    fn new(schema: SchemaRef) -> Self {
        let large = schema.field(2).data_type() == &DataType::LargeUtf8;
        let quality = schema.fields().len() > 3;
        Self {
            schema,
            name: StringBuilder::new(),
            description: StringBuilder::new(),
            sequence: if large { SeqText::Large(LargeStringBuilder::new()) } else { SeqText::Small(StringBuilder::new()) },
            quality: quality.then(|| ListBuilder::new(UInt8Builder::new()).with_field(Field::new("item", DataType::UInt8, false))),
            rows: 0,
            bytes: 0,
        }
    }

    fn push(&mut self, header: &[u8], sequence: &[u8], quality: Option<&[u8]>, offset: u8) -> Result<()> {
        let (name, description) = header_parts(header)?;
        let seq = std::str::from_utf8(sequence).map_err(|_| Error::InvalidData(format!("the sequence of {name:?} is not UTF-8")))?;
        if let Some(q) = &mut self.quality {
            match quality {
                Some(text) => {
                    if text.len() != sequence.len() {
                        return Err(Error::InvalidData(format!("{name:?} has {} quality scores for {} bases", text.len(), sequence.len())));
                    }
                    for &c in text {
                        if c < offset {
                            return Err(Error::InvalidData(format!("{name:?}: quality character {:?} is below Phred+{offset}", c as char)));
                        }
                        q.values().append_value(c - offset);
                    }
                    q.append(true);
                    self.bytes += text.len();
                }
                None => q.append(false),
            }
        }
        match &mut self.sequence {
            SeqText::Small(b) => b.append_value(seq),
            SeqText::Large(b) => b.append_value(seq),
        }
        self.bytes += seq.len();
        self.name.append_value(name);
        self.description.append_option(description);
        self.rows += 1;
        Ok(())
    }

    fn full(&self, batch_size: usize) -> bool {
        self.rows >= batch_size || self.bytes >= BATCH_BYTES
    }

    fn finish(&mut self) -> Result<RecordBatch> {
        let mut columns: Vec<ArrayRef> = vec![
            Arc::new(self.name.finish()),
            Arc::new(self.description.finish()),
            match &mut self.sequence {
                SeqText::Small(b) => Arc::new(b.finish()),
                SeqText::Large(b) => Arc::new(b.finish()),
            },
        ];
        if let Some(q) = &mut self.quality {
            columns.push(Arc::new(q.finish()));
        }
        self.rows = 0;
        self.bytes = 0;
        Ok(RecordBatch::try_new(self.schema.clone(), columns)?)
    }
}

fn snippet(bytes: &[u8]) -> String {
    String::from_utf8_lossy(&bytes[..bytes.len().min(40)]).into_owned()
}

// ---------------------------------------------------------------- FASTQ

/// Four lines per record, blank lines between records allowed.
pub struct FastqReader {
    builder: SeqBuilder,
    offset: u8,
}

impl FastqReader {
    /// Over the sequence schema `schema`, decoding quality characters at `offset`.
    pub fn new(schema: SchemaRef, offset: u8) -> Self {
        Self { builder: SeqBuilder::new(schema), offset }
    }
}

impl StreamReader for FastqReader {
    fn schema(&self) -> &SchemaRef {
        &self.builder.schema
    }

    fn consume(&mut self, bytes: &[u8], eof: bool, batch_size: usize, batches: &mut Vec<RecordBatch>) -> Result<usize> {
        let mut i = 0;
        loop {
            let Some((header, n1)) = line_at(bytes, i, eof) else { break };
            if header.is_empty() {
                i += n1;
                continue;
            }
            let Some((sequence, n2)) = line_at(bytes, i + n1, eof) else { break };
            let Some((plus, n3)) = line_at(bytes, i + n1 + n2, eof) else { break };
            let Some((quality, n4)) = line_at(bytes, i + n1 + n2 + n3, eof) else { break };
            if header.first() != Some(&b'@') {
                return Err(Error::InvalidData(format!("expected a '@' header line, got {:?}", snippet(header))));
            }
            if plus.first() != Some(&b'+') {
                return Err(Error::InvalidData(format!("expected a '+' line after the sequence of {:?} (multi-line FASTQ is not supported)", snippet(&header[1..]))));
            }
            self.builder.push(&header[1..], sequence, Some(quality), self.offset)?;
            i += n1 + n2 + n3 + n4;
            if self.builder.full(batch_size) {
                batches.push(self.builder.finish()?);
            }
        }
        if eof && bytes[i..].iter().any(|&b| !b.is_ascii_whitespace()) {
            return Err(Error::InvalidData(format!("a truncated record at the end: {:?}", snippet(&bytes[i..]))));
        }
        Ok(if eof { bytes.len() } else { i })
    }

    fn finish(&mut self, batches: &mut Vec<RecordBatch>) -> Result<()> {
        if self.builder.rows > 0 {
            batches.push(self.builder.finish()?);
        }
        Ok(())
    }
}

// ---------------------------------------------------------------- FASTA records

/// A FASTA's records: a `>` line starts one, the sequence lines that
/// follow are joined. A record is complete at the next `>` line
/// or at the end of the file.
pub struct FastaRecordsReader {
    builder: SeqBuilder,
    current: Option<(Vec<u8>, Vec<u8>)>,
}

impl FastaRecordsReader {
    pub fn new(schema: SchemaRef) -> Self {
        Self { builder: SeqBuilder::new(schema), current: None }
    }

    fn flush_record(&mut self) -> Result<()> {
        if let Some((header, sequence)) = self.current.take() {
            self.builder.push(&header, &sequence, None, 0)?;
        }
        Ok(())
    }
}

impl StreamReader for FastaRecordsReader {
    fn schema(&self) -> &SchemaRef {
        &self.builder.schema
    }

    fn consume(&mut self, bytes: &[u8], eof: bool, batch_size: usize, batches: &mut Vec<RecordBatch>) -> Result<usize> {
        let mut i = 0;
        while let Some((line, n)) = line_at(bytes, i, eof) {
            i += n;
            if line.first() == Some(&b'>') {
                self.flush_record()?;
                if self.builder.full(batch_size) {
                    batches.push(self.builder.finish()?);
                }
                self.current = Some((line[1..].to_vec(), Vec::new()));
            } else if line.first() == Some(&b';') {
                // A `;` comment line, which old FASTA files carry before or
                // inside a record, is not part of any sequence.
            } else if let Some((_, sequence)) = &mut self.current {
                sequence.extend_from_slice(line);
            } else if !line.is_empty() {
                return Err(Error::InvalidData(format!("expected a '>' header line, got {:?}", snippet(line))));
            }
        }
        Ok(i)
    }

    fn finish(&mut self, batches: &mut Vec<RecordBatch>) -> Result<()> {
        self.flush_record()?;
        if self.builder.rows > 0 {
            batches.push(self.builder.finish()?);
        }
        Ok(())
    }
}
