//! The formats this crate reads, for the registry: their canonical names,
//! aliases and companion name lists come from each format's `Format`
//! implementation. The facade builds the registry from `formats()` and
//! any other format crate it enables.

use crate::bam::BamFormat;
use crate::bcf::BcfFormat;
use crate::cram::CramFormat;
use crate::fasta::FastaFormat;
use crate::fastq::FastqFormat;
use crate::open::Format;
use crate::sam::SamFormat;
use crate::vcf::VcfFormat;

static BAM: BamFormat = BamFormat;
static SAM: SamFormat = SamFormat;
static CRAM: CramFormat = CramFormat;
static VCF: VcfFormat = VcfFormat;
static BCF: BcfFormat = BcfFormat;
static FASTA: FastaFormat = FastaFormat;
static FASTQ: FastqFormat = FastqFormat;

/// Every format of this crate, in a stable order.
pub fn formats() -> Vec<&'static dyn Format> {
    vec![
        &BAM,
        &SAM,
        &CRAM,
        &VCF,
        &BCF,
        &crate::lines::BED,
        &crate::lines::GFF,
        &crate::lines::GTF,
        &crate::lines::TABIX,
        &crate::bbi::BIGWIG,
        &crate::bbi::BIGBED,
        &crate::bbi::BBI,
        &FASTA,
        &FASTQ,
    ]
}
