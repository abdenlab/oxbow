//! BCF: the binary form of VCF, over the VCF builder. The
//! builder reads a BCF record's typed values through the record trait VCF
//! records share, so the two forms give one schema; only the catch-alls
//! differ, holding values rendered as VCF text.

use std::io::{Cursor, Read};
use std::sync::Arc;

use arrow_array::RecordBatch;
use arrow_schema::SchemaRef;
use noodles::bgzf::VirtualPosition;

use crate::scan::ScanStatus;
use crate::index::{BgzfChunkReader, IndexType, Placed, UnionPlan, chunk_byte_ranges};
use crate::adapt::maybe_project;
use crate::options::{Region, Table};
use crate::scan::{ChunkScan, ChunkScanner, Compression, Scan, ScanOptions, SequentialScan, StreamReader};
use crate::source::{ByteRange, SparseBuffer};
use crate::text::{Encoding, decoded, is_bgzf, is_gzip};
use crate::vcf::{VcfBuilder, VcfInner, VcfOptions, VcfParts};
use crate::open::{CompanionSpec, Fetched, Format, Header, Name, Object, OpenState, Opened, Opening, Role, Step as OpenStep, companion_outcome, first_round, parse_options, read_header, FIRST_READ};
use crate::{Error, Result};

/// A BCF with its CSI index (optional: then only a whole scan works).
#[derive(Clone)]
pub struct BcfTable {
    inner: Arc<VcfInner>,
    index: Option<Arc<IndexType>>,
    /// How a whole scan decodes the file: gzip for BGZF, none for an
    /// uncompressed BCF.
    compression: Compression,
}

/// The header's VCF text as the file holds it: after the magic and
/// `l_text`, trailing NULs dropped. The file is BGZF or uncompressed. An
/// `UnexpectedEof` means `bytes` ends inside it.
pub fn header_text_from_bytes(bytes: &[u8]) -> Result<String> {
    let mut reader = decoded(bytes);
    let mut magic = [0u8; 5];
    reader.read_exact(&mut magic)?;
    if &magic[..3] != b"BCF" || magic[3] != 2 {
        return Err(Error::InvalidData("not a BCF 2 file (bad magic)".into()));
    }
    let mut len = [0u8; 4];
    reader.read_exact(&mut len)?;
    let mut text = vec![0u8; u32::from_le_bytes(len) as usize];
    reader.read_exact(&mut text)?;
    Ok(String::from_utf8_lossy(&text).trim_end_matches('\0').to_string())
}

impl BcfTable {
    /// `header_bytes` is the start of the file through the header.
    pub fn open(header_bytes: &[u8], index_bytes: Option<&[u8]>, options: VcfOptions) -> Result<Self> {
        Self::open_with_index(header_bytes, index_bytes.map(crate::bai::read_index).transpose()?.map(Arc::new), options)
    }

    /// Open over an index already parsed, shared with other handles on the
    /// file, or over none.
    pub fn open_with_index(header_bytes: &[u8], index: Option<Arc<IndexType>>, options: VcfOptions) -> Result<Self> {
        Self::from_parsed(&Self::parse_header(header_bytes)?, index, options)
    }

    /// The header of a BCF, BGZF or uncompressed, from the file's start.
    /// An `UnexpectedEof` error means `header_bytes` ends inside the
    /// header.
    pub fn parse_header(header_bytes: &[u8]) -> Result<VcfParts> {
        if is_gzip(header_bytes) && !is_bgzf(header_bytes) {
            return Err(Error::InvalidInput("this BCF is gzip but not BGZF; recompress it with bgzip, or write it with bcftools".into()));
        }
        let header_text = header_text_from_bytes(header_bytes)?;
        let (header, data_start, encoding) = if is_bgzf(header_bytes) {
            let mut reader = noodles::bcf::io::Reader::from(noodles::bgzf::io::Reader::new(Cursor::new(header_bytes)));
            let header = reader.read_header()?;
            let v = reader.get_ref().virtual_position();
            (header, (v.compressed(), v.uncompressed() as usize), Encoding::Bgzf)
        } else {
            let mut reader = noodles::bcf::io::Reader::from(Cursor::new(header_bytes));
            let header = reader.read_header()?;
            (header, (reader.get_ref().position(), 0), Encoding::Plain)
        };
        Ok(VcfParts { header: Arc::new(header), header_text: header_text.into(), data_start, encoding })
    }

    /// A table over a file already parsed: its header and the CSI index,
    /// shared, with the declaration in `options`.
    pub fn from_parsed(parts: &VcfParts, index: Option<Arc<IndexType>>, options: VcfOptions) -> Result<Self> {
        let compression = if parts.encoding == Encoding::Plain { Compression::None } else { Compression::Gzip };
        Ok(Self { inner: Arc::new(VcfInner::from_parts(None, parts, options)?), index, compression })
    }

    pub fn header(&self) -> &noodles::vcf::Header {
        self.inner.header()
    }

    pub fn header_text(&self) -> &str {
        self.inner.header_text()
    }

    pub fn samples(&self) -> &[String] {
        self.inner.samples()
    }

    pub fn all_samples(&self) -> &[String] {
        self.inner.all_samples()
    }

    pub fn info_keys(&self) -> &[crate::declare::KeyDef] {
        self.inner.info_keys()
    }

    pub fn format_keys(&self) -> &[crate::declare::KeyDef] {
        self.inner.format_keys()
    }

    pub fn has_index(&self) -> bool {
        self.index.is_some()
    }

    pub fn index(&self) -> Option<&Arc<IndexType>> {
        self.index.as_ref()
    }

    fn index_required(&self) -> Result<&Arc<IndexType>> {
        self.index.as_ref().ok_or_else(|| Error::InvalidInput("a region query needs the CSI index; without one the file can only be scanned whole".into()))
    }

    /// The header's string-map id of a contig.
    fn contig_id(&self, chrom: &str) -> Result<usize> {
        self.inner.header().string_maps().contigs().get_index_of(chrom).ok_or_else(|| Error::InvalidInput(format!("unknown contig {chrom:?}")))
    }
}

impl Table for BcfTable {
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn schema(&self) -> &SchemaRef {
        self.inner.view()
    }

    fn contigs(&self) -> Vec<(String, Option<u64>)> {
        self.inner.header_contigs()
    }

    /// Each record names its contig by an ID into the header's dictionary.
    fn contigs_complete(&self) -> bool {
        true
    }

    fn scan(&self, region: &Region, opts: &ScanOptions) -> Result<Box<dyn Scan>> {
        let scan = match region {
            Region::Locus { chrom, start, end } => return self.scan_union(chrom, &[(*start, *end)], opts),
            Region::All => {
                let (offset, skip) = self.inner.data_start();
                let reader = BcfStreamReader { table: self.inner.clone() };
                Box::new(SequentialScan::new(Box::new(reader), self.compression, offset, skip, opts)) as Box<dyn Scan>
            }
            Region::Unplaced => return Err(Error::InvalidInput("a BCF has no unplaced records".into())),
        };
        Ok(self.inner.options().coords.apply(maybe_project(scan, self.inner.schema(), &opts.columns)?, crate::options::LOCUS_START))
    }

    fn scan_union(&self, chrom: &str, intervals: &[(i64, i64)], opts: &ScanOptions) -> Result<Box<dyn Scan>> {
        let index = self.index_required()?;
        let id = self.contig_id(chrom)?;
        let plan = index.plan_union(id, crate::options::indexed_union(chrom, intervals)?, opts)?;
        let scan = Box::new(ChunkScan::new(BcfScanner { table: self.inner.clone(), id, plan }, opts.clone()));
        Ok(self.inner.options().coords.apply(maybe_project(scan, self.inner.schema(), &opts.columns)?, crate::options::LOCUS_START))
    }

    /// Contig ids are positions in the header's string map, which the
    /// index uses as reference sequence ids.
    fn partitions(&self, n: usize, within: Option<&crate::locus::LocusSet>) -> Result<Option<Vec<crate::partition::Partition>>> {
        let Some(index) = self.index.as_ref() else { return Ok(None) };
        let declared = self.contigs();
        let contigs: Vec<_> = declared
            .iter()
            .filter_map(|(name, length)| self.contig_id(name).ok().map(|id| crate::partition::IndexedContig { name, length: *length, id }))
            .collect();
        Ok(Some(crate::partition::split_by_index(index, &contigs, n, within)))
    }

    fn estimate_bytes(&self, region: &Region) -> Result<Option<u64>> {
        let (Region::Locus { .. }, Some(index)) = (region, self.index.as_ref()) else { return Ok(None) };
        let (chrom, start, end) = region.indexed()?;
        let id = self.contig_id(chrom)?;
        let chunks = index.query(id, start, end)?;
        Ok(Some(crate::index::union_size(chunk_byte_ranges(&chunks, &index.block_starts(id)))))
    }
}

/// The chunk scanner behind a BCF region query.
struct BcfScanner {
    table: Arc<VcfInner>,
    id: usize,
    plan: UnionPlan,
}

impl ChunkScanner for BcfScanner {
    fn schema(&self) -> &SchemaRef {
        self.table.schema()
    }

    fn ranges(&self) -> &[ByteRange] {
        &self.plan.ranges
    }

    fn scan_group(&mut self, source: &SparseBuffer, first: usize, count: usize, batch_size: usize, batches: &mut Vec<RecordBatch>) -> Result<ScanStatus> {
        let chunks = &self.plan.chunks;
        let last = chunks.len().min(first + count);
        let mut builder = VcfBuilder::new(&self.table, batch_size);
        let mut record = noodles::bcf::Record::default();
        let mut scanned = 0;
        let mut done = last >= chunks.len();
        'chunks: for chunk in &chunks[first..last] {
            scanned += 1;
            let bgzf = noodles::bgzf::io::Reader::new(source.reader());
            let mut reader = noodles::bcf::io::Reader::from(BgzfChunkReader::new(bgzf, vec![chunk.range]));
            loop {
                if reader.read_record(&mut record)? == 0 {
                    break;
                }
                let Some(pos) = record.variant_start().transpose()? else { continue };
                let rstart = pos.get() as u64 - 1;
                if record.reference_sequence_id()? != self.id {
                    continue;
                }
                match self.plan.place(chunk, rstart, || Ok(record.end()?.get() as u64))? {
                    Placed::Keep => {}
                    Placed::Skip => continue,
                    Placed::ChunkDone => break,
                    Placed::Done => {
                        done = true;
                        break 'chunks;
                    }
                }
                builder.push_bcf(&record)?;
                if builder.rows >= batch_size {
                    batches.push(builder.finish()?);
                }
            }
        }
        if builder.rows > 0 || (done && batches.is_empty()) {
            batches.push(builder.finish()?);
        }
        Ok(ScanStatus { scanned, done })
    }
}

/// The sequential shape over BCF records: `l_shared`, `l_indiv`, then the
/// record, carried across windows until complete.
struct BcfStreamReader {
    table: Arc<VcfInner>,
}

impl StreamReader for BcfStreamReader {
    fn schema(&self) -> &SchemaRef {
        self.table.schema()
    }

    fn consume(&mut self, bytes: &[u8], eof: bool, batch_size: usize, batches: &mut Vec<RecordBatch>) -> Result<usize> {
        let mut builder = VcfBuilder::new(&self.table, batch_size);
        let mut record = noodles::bcf::Record::default();
        let mut i = 0;
        while bytes.len() - i >= 8 {
            let l_shared = u32::from_le_bytes(bytes[i..i + 4].try_into().unwrap()) as usize;
            let l_indiv = u32::from_le_bytes(bytes[i + 4..i + 8].try_into().unwrap()) as usize;
            let total = 8 + l_shared + l_indiv;
            if bytes.len() - i < total {
                break;
            }
            let mut reader = noodles::bcf::io::Reader::from(Cursor::new(&bytes[i..i + total]));
            if reader.read_record(&mut record)? == 0 {
                break;
            }
            i += total;
            builder.push_bcf(&record)?;
            if builder.rows >= batch_size {
                batches.push(builder.finish()?);
            }
        }
        if builder.rows > 0 {
            batches.push(builder.finish()?);
        }
        if eof && i < bytes.len() {
            return Err(Error::InvalidData(format!("{} bytes of a truncated record at the end", bytes.len() - i)));
        }
        Ok(i)
    }

    fn finish(&mut self, _batches: &mut Vec<RecordBatch>) -> Result<()> {
        Ok(())
    }
}

#[allow(dead_code)]
fn _virtual(v: VirtualPosition) -> (u64, usize) {
    (v.compressed(), v.uncompressed() as usize)
}

// ------------------------------------------------------------ opening

/// BCF through the open protocol: the header from the file's start and the
/// CSI index beside it, in one round.
pub struct BcfFormat;

static BCF_COMPANIONS: &[CompanionSpec] = &[CompanionSpec { role: Role::Index, names: &[Name::Append(".csi")] }];

impl Format for BcfFormat {
    fn capabilities(&self) -> crate::open::Capabilities {
        crate::open::Capabilities::LOCI
    }

    fn name(&self) -> &'static str {
        "bcf"
    }
    fn companions(&self) -> &'static [CompanionSpec] {
        BCF_COMPANIONS
    }
    fn open(&self, size: Option<u64>) -> Result<Opening<Arc<dyn Opened>>> {
        Ok(Opening::new(Box::new(BcfOpening { have: FIRST_READ, asked: false }), size))
    }
}

struct BcfOpening {
    have: u64,
    asked: bool,
}

impl OpenState<Arc<dyn Opened>> for BcfOpening {
    fn step(&mut self, fetched: &Fetched) -> Result<OpenStep<Arc<dyn Opened>>> {
        if !std::mem::replace(&mut self.asked, true) {
            return Ok(first_round(&[Role::Index]));
        }
        let parts = match read_header(fetched, &mut self.have, |b, _| BcfTable::parse_header(b))? {
            Header::Need(r) => return Ok(OpenStep::Need(vec![r])),
            Header::Parsed(p) => p,
        };
        // An uncompressed BCF has no BGZF blocks for an index to address.
        let (index, outcome) = if parts.encoding == Encoding::Bgzf {
            (fetched.whole(&Object::Companion(Role::Index)).map(crate::bai::read_index).transpose()?.map(Arc::new), companion_outcome(fetched, Role::Index))
        } else {
            (None, Some("not used: the file is not BGZF"))
        };
        let info = crate::vcf::vcf_info("bcf", &parts, outcome);
        Ok(OpenStep::Done(Arc::new(BcfOpened { parts, index, size: fetched.end(&Object::Main), info })))
    }
}

/// An opened BCF: its parsed header and index, shared by its tables.
pub struct BcfOpened {
    parts: VcfParts,
    index: Option<Arc<IndexType>>,
    size: Option<u64>,
    info: serde_json::Value,
}

impl BcfOpened {
    pub fn parts(&self) -> &VcfParts {
        &self.parts
    }

    /// A table with the declaration in `options`.
    pub fn bcf_table(&self, options: VcfOptions) -> Result<BcfTable> {
        BcfTable::from_parsed(&self.parts, self.index.clone(), options)
    }
}

impl Opened for BcfOpened {
    fn format(&self) -> &'static str {
        "bcf"
    }
    fn size(&self) -> Option<u64> {
        self.size
    }
    fn info(&self) -> &serde_json::Value {
        &self.info
    }
    fn table(&self, options: &str) -> Result<Arc<dyn Table>> {
        Ok(Arc::new(self.bcf_table(parse_options(options, "BCF")?)?))
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}
