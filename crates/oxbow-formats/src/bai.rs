//! Index bytes of any kind, BAI included. The core reads CSI and TBI
//! (`IndexType::from_csi_or_tbi`); a BAI needs noodles' BAM support, which
//! the formats carry.

use std::io::{self, Read};

use noodles::bam::bai;

use crate::index::IndexType;
use crate::Result;

/// A BAI, CSI or TBI index from its bytes, sniffing the format.
pub fn read_index(bytes: &[u8]) -> Result<IndexType> {
    let mut magic = [0; 4];
    io::Cursor::new(bytes).read_exact(&mut magic)?;
    if magic == *b"BAI\x01" {
        return Ok(IndexType::Linear(bai::io::Reader::new(bytes).read_index()?));
    }
    IndexType::from_csi_or_tbi(bytes)
}
