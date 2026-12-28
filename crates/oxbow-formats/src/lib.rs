//! oxbow's file formats, each a table over the core's scans and, through
//! the open protocol, an opening: BAM, SAM and CRAM ([`bam`], [`sam`],
//! [`cram`]), VCF and BCF ([`vcf`], [`bcf`]), BED, GFF3, GTF and any
//! delimited text of loci ([`bed`], [`gxf`], [`generic`], [`lines`]),
//! bigWig and bigBed ([`bbi`]), FASTA and FASTQ ([`fasta`], [`fastq`]).
//! [`formats::formats`] lists them for the registry, and [`discover`]
//! finds the keys a file uses but does not declare.

pub mod bai;
pub mod bam;
pub mod bbi;
pub mod bcf;
pub mod bed;
pub mod cram;
pub mod declare;
pub mod discover;
pub mod fasta;
pub mod fastq;
pub mod formats;
pub mod generic;
pub mod gxf;
pub mod lines;
pub mod ptype;
pub mod sam;
pub mod seq;
pub mod vcf;

// The core's modules under the paths the formats were written against.
pub(crate) use oxbow_core::{adapt, index, locus, open, options, partition, scan, source, tabix, text};
pub use oxbow_core::{Error, Result};

/// A kernel's error as the core's, variant for variant. The orphan rule
/// keeps this a function: neither the core nor the kernels may implement
/// `From` for the other's error.
pub fn kernel_error(e: oxbow_kernels::Error) -> Error {
    match e {
        oxbow_kernels::Error::Arrow(e) => Error::Arrow(e),
        oxbow_kernels::Error::InvalidInput(m) => Error::InvalidInput(m),
        oxbow_kernels::Error::Misaligned(m) => Error::Misaligned(m),
    }
}
