//! Print the index chunks and planned byte ranges for a region.
//! Usage: chunks <header.bam-prefix> <index> <chrom> <start> <end>
use oxbow::bam::{BamOptions, BamTable};
use oxbow::index::chunk_byte_ranges;
use oxbow::source::coalesce;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let head = std::fs::read(&args[1]).unwrap();
    let bai = std::fs::read(&args[2]).unwrap();
    let (chrom, start, end) = (&args[3], args[4].parse::<u64>().unwrap(), args[5].parse::<u64>().unwrap());
    let table = BamTable::open(&head, Some(&bai), BamOptions::default()).unwrap();
    let chunks = table.chunks(chrom, start, end).unwrap();
    println!("{} chunks:", chunks.len());
    for (s, e) in &chunks {
        println!("  {:>14}/{:<6} -> {:>14}/{:<6}  ({} KB)", s.compressed(), s.uncompressed(), e.compressed(), e.uncompressed(), (e.compressed() - s.compressed()) / 1024);
    }
    let id = table.header().reference_sequences().get_index_of(chrom.as_bytes()).unwrap();
    let bounds = table.index().unwrap().block_starts(id);
    println!("{} known block starts for this reference sequence", bounds.len());
    for (_, e) in &chunks {
        let b = e.compressed();
        let i = bounds.partition_point(|&x| x <= b);
        println!("  end block {b}: next known {:?} (gap {:?})", bounds.get(i), bounds.get(i).map(|n| n - b));
    }
    let ranges = coalesce(chunk_byte_ranges(&chunks, &bounds), 65536);
    println!("{} planned ranges after 64K coalescing, {} KB total", ranges.len(), ranges.iter().map(|(s, e)| e - s).sum::<u64>() / 1024);
}
