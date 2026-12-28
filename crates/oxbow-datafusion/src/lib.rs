//! DataFusion table providers over the oxbow core.
//!
//! A table splits itself into partitions along its index, pushes
//! predicates on `chrom`, `start` and `end` down to region scans (Inexact:
//! DataFusion applies them again), and decodes only the projected columns.
//! Bytes come from any `object_store`.

pub mod bam;
pub mod bbi;
mod fetch;
pub mod fasta;
pub mod fastq;
pub mod filter;
pub mod provider;
pub mod tabix;
pub mod vcf;

pub use bam::bam_table;
pub use bbi::{BbiSource, bbi_table, bbi_zoom_table};
pub use fasta::fasta_table;
pub use fetch::{Location, io_error};
pub use fastq::fastq_table;
pub use tabix::{bed_table, generic_table, gxf_table};
pub use vcf::{bcf_table, vcf_table};
pub use oxbow_io::drive::Companion;
pub use provider::{Decode, MIN_PARTITION_BYTES, OxbowExec, OxbowTable, beside, open_file};
