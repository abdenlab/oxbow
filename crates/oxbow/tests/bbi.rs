use arrow_array::Array;
use arrow_array::cast::AsArray;
use arrow_array::types::{Float32Type, Float64Type, Int64Type};
use oxbow::bbi::{BbiFile, Kind, Plan, data_offset, header_ranges, zoom_record_count};
use oxbow::source::SparseBuffer;

const BW: &[u8] = include_bytes!("../../../fixtures/sample.bw");
const BB: &[u8] = include_bytes!("../../../fixtures/sample.bb");

/// Serve a file through plan/fetch/scan with a block cache of 4 KiB blocks,
/// counting what gets fetched.
struct Fake<'a> {
    file: &'a [u8],
    src: SparseBuffer,
    fetched: usize,
}

impl<'a> Fake<'a> {
    fn new(file: &'a [u8]) -> Self {
        Self { file, src: SparseBuffer::new(), fetched: 0 }
    }
    fn fetch(&mut self, ranges: &[(u64, u64)]) {
        for r in oxbow::source::coalesce(ranges.to_vec(), 4096) {
            let (s, e) = (r.0 as usize, (r.1 as usize).min(self.file.len()));
            if s < e {
                self.src.insert(s as u64, self.file[s..e].to_vec());
                self.fetched += e - s;
            }
        }
        self.src.merge_adjacent();
    }
    fn query(&mut self, f: &BbiFile, level: Option<usize>, chrom: &str, start: u64, end: u64) -> Vec<arrow_array::RecordBatch> {
        self.query_sized(f, level, chrom, start, end, 1024)
    }
    fn query_sized(&mut self, f: &BbiFile, level: Option<usize>, chrom: &str, start: u64, end: u64, batch_size: usize) -> Vec<arrow_array::RecordBatch> {
        let blocks = loop {
            match f.plan(&self.src, level, chrom, start, end).unwrap() {
                Plan::Need(ranges) => self.fetch(&ranges),
                Plan::Blocks(b) => break b,
            }
        };
        self.fetch(&blocks);
        f.scan(&self.src, level, chrom, start, end, &blocks, batch_size).unwrap()
    }
}

fn open(file: &[u8]) -> BbiFile {
    let off = data_offset(&file[..64]).unwrap() as usize;
    BbiFile::open(&file[..off]).unwrap()
}

#[test]
fn bigwig_header_and_contigs() {
    let f = open(BW);
    assert_eq!(f.kind, Kind::BigWig);
    assert_eq!(f.version, 4);
    assert_eq!(f.contigs(), &[("chr21".to_string(), 48_129_895)]);
    assert_eq!(f.zoom_levels.iter().map(|z| z.reduction).collect::<Vec<_>>(), [2_621_440, 10_485_760, 41_943_040]);
    let s = f.total_summary.unwrap();
    assert_eq!((s.bases_covered, s.min, s.max, s.sum, s.sum_squares), (705, 0.0, 80.0, 30900.0, 1_690_000.0));
}

#[test]
fn bigwig_intervals_match_pybigwig() {
    let f = open(BW);
    let mut fake = Fake::new(BW);
    let batches = fake.query(&f, None, "chr21", 9_000_000, 11_000_000);
    let b = &batches[0];
    assert_eq!(b.num_rows(), 3);
    let start = b.column_by_name("start").unwrap().as_primitive::<Int64Type>();
    let end = b.column_by_name("end").unwrap().as_primitive::<Int64Type>();
    let value = b.column_by_name("value").unwrap().as_primitive::<Float32Type>();
    assert_eq!(start.values(), &[9_486_505, 10_392_615, 10_971_770]);
    assert_eq!(end.values(), &[9_486_520, 10_392_620, 10_971_775]);
    assert_eq!(value.values(), &[40.0, 20.0, 40.0]);
    assert!(fake.fetched < BW.len(), "fetched {} of {}", fake.fetched, BW.len());

    let all: usize = fake.query(&f, None, "chr21", 0, 48_129_895).iter().map(|b| b.num_rows()).sum();
    assert_eq!(all, 100);
}

#[test]
fn bigwig_zoom_totals_match_summary() {
    let f = open(BW);
    let mut fake = Fake::new(BW);
    for level in 0..f.zoom_levels.len() {
        let batches = fake.query(&f, Some(level), "chr21", 0, 48_129_895);
        let (mut covered, mut sum, mut sq) = (0i64, 0f64, 0f64);
        for b in &batches {
            assert_eq!(b.schema().fields().len(), 9);
            // `nan_count` all null, `min`/`max` as Float64.
            assert_eq!(b.column_by_name("nan_count").unwrap().null_count(), b.num_rows());
            assert_eq!(b.column_by_name("max").unwrap().data_type(), &arrow_schema::DataType::Float64);
            covered += b.column_by_name("bases_covered").unwrap().as_primitive::<Int64Type>().values().iter().sum::<i64>();
            sum += b.column_by_name("sum").unwrap().as_primitive::<Float64Type>().values().iter().sum::<f64>();
            sq += b.column_by_name("sum_squares").unwrap().as_primitive::<Float64Type>().values().iter().sum::<f64>();
            assert_eq!(b.column_by_name("min").unwrap().null_count(), 0);
        }
        assert_eq!(covered, 705, "level {level}");
        assert_eq!(sum, 30_900.0, "level {level}");
        assert_eq!(sq, 1_690_000.0, "level {level}");
    }
    assert_eq!(f.choose_zoom(100.0, 2.0), None);
    assert_eq!(f.choose_zoom(6_000_000.0, 2.0), Some(0));
    assert_eq!(f.choose_zoom(100_000_000.0, 2.0), Some(2));
}

#[test]
fn bigbed_entries_match_pybigwig() {
    let f = open(BB);
    assert_eq!(f.kind, Kind::BigBed);
    assert!(f.auto_sql.as_deref().unwrap_or("").starts_with("table bed"));
    let mut fake = Fake::new(BB);
    let batches = fake.query(&f, None, "chr21", 0, 48_129_895);
    let n: usize = batches.iter().map(|b| b.num_rows()).sum();
    assert_eq!(n, 100);
    let b = &batches[0];
    let start = b.column_by_name("start").unwrap().as_primitive::<Int64Type>();
    let end = b.column_by_name("end").unwrap().as_primitive::<Int64Type>();
    assert_eq!((start.value(0), end.value(0)), (14_797_911, 14_798_156));
    assert_eq!((start.value(1), end.value(1)), (17_878_425, 17_878_829));
    assert_eq!(b.schema().fields().len(), 4, "bed3 + rest");
    let rest = b.column_by_name("rest").unwrap().as_string::<i32>();
    assert_eq!(rest.value(0), "", "BED3 has no extra fields: an empty string, never null");
}

/// The walk scan: index nodes first, then data blocks, under one protocol.
#[test]
fn scan_region_walks_the_tree_then_reads_blocks() {
    use oxbow::scan::{ScanOptions, Step, drive};
    use std::sync::Arc;
    let file = Arc::new(BbiFile::open(&BW[..data_offset(BW).unwrap() as usize]).unwrap());
    let mut scan = file.scan_region(None, "chr21", 9_000_000, 11_000_000, ScanOptions::default()).unwrap();
    let mut steps = 0;
    loop {
        match scan.step().unwrap() {
            Step::Need(r) => { steps += 1; for (s, e) in r { scan.add(s, BW[s as usize..(e as usize).min(BW.len())].to_vec()) } }
            Step::Done => break,
        }
    }
    assert!(steps >= 2, "at least one index step and one data step, got {steps}");
    assert_eq!(scan.take().iter().map(|b| b.num_rows()).sum::<usize>(), 3);
    let mut zoom = file.scan_region(Some(0), "chr21", 0, 48_129_895, ScanOptions::default()).unwrap();
    let batches = drive(zoom.as_mut(), |(s, e)| Ok(BW[s as usize..(e as usize).min(BW.len())].to_vec())).unwrap();
    assert!(batches.iter().map(|b| b.num_rows()).sum::<usize>() > 0);
}

#[test]
fn a_small_index_is_walked_in_one_round_trip() {
    // Every index in these files is a few KB, so the first fetch of a level
    // brings its whole R-tree and planning needs no second index trip. The
    // last zoom level's index ends the file, so the header gives no end for
    // it and it is walked as before.
    for (file, chrom, levels) in [(BW, "chr21", vec![None, Some(0), Some(1)]), (BB, "chr21", vec![None])] {
        let f = open(file);
        for level in levels {
            let Plan::Need(first) = f.plan(&SparseBuffer::new(), level, chrom, 9_000_000, 11_000_000).unwrap() else { panic!("a cold plan needs the index") };
            // Exactly the bytes asked for, with no block rounding, so the
            // test sees what the plan requested.
            let mut src = SparseBuffer::new();
            for (s, e) in first {
                src.insert(s, file[s as usize..(e as usize).min(file.len())].to_vec());
            }
            assert!(matches!(f.plan(&src, level, chrom, 9_000_000, 11_000_000).unwrap(), Plan::Blocks(_)), "level {level:?}: one index trip");
        }
    }
}

#[test]
fn zoom_record_counts_match_the_rows_read() {
    for file in [BW, BB] {
        let f = open(file);
        let mut fake = Fake::new(file);
        let counts: Vec<u32> = f.zoom_count_ranges().iter().map(|&(s, e)| zoom_record_count(&file[s as usize..e as usize]).unwrap()).collect();
        assert_eq!(counts.len(), f.zoom_levels.len());
        for (level, &count) in counts.iter().enumerate() {
            let rows: usize = f.contigs().iter().flat_map(|(chrom, len)| fake.query(&f, Some(level), chrom, 0, *len)).map(|b| b.num_rows()).sum();
            assert_eq!(rows, count as usize, "level {level}");
        }
    }
    assert!(zoom_record_count(&[1, 0]).is_err());
}

#[test]
fn batches_are_at_most_batch_size() {
    // A data block decodes whole, so one block can hold more rows than
    // `batch_size`; the scan cuts it into slices.
    for (file, levels) in [(BW, vec![None, Some(0)]), (BB, vec![None, Some(0)])] {
        let f = open(file);
        for level in levels {
            let mut fake = Fake::new(file);
            let small = fake.query_sized(&f, level, "chr21", 0, 48_129_895, 3);
            let whole = fake.query_sized(&f, level, "chr21", 0, 48_129_895, 4096);
            assert!(small.len() > 1, "level {level:?}: more than one batch");
            assert!(small.iter().all(|b| b.num_rows() <= 3), "level {level:?}: a batch over 3 rows");
            let schema = whole[0].schema();
            let a = arrow_select::concat::concat_batches(&schema, &small).unwrap();
            let b = arrow_select::concat::concat_batches(&schema, &whole).unwrap();
            assert_eq!(a, b, "level {level:?}");
        }
    }
}

/// Drive `scan` with a host that answers the first `whole` bytes of the
/// file in full and half of every other range, as a truncating server
/// with no file size; at most 50 steps, so a walk that asks again without
/// end fails the test rather than hanging it.
fn drive_halving(scan: &mut dyn oxbow::scan::Scan, file: &[u8]) -> oxbow::Result<usize> {
    for _ in 0..50 {
        match scan.step()? {
            oxbow::scan::Step::Done => return Ok(scan.take().iter().map(|b| b.num_rows()).sum()),
            oxbow::scan::Step::Need(ranges) => {
                for (s, e) in ranges {
                    let e = (s + (e - s) / 2).min(file.len() as u64);
                    if s < e {
                        scan.add(s, file[s as usize..e as usize].to_vec());
                    }
                }
            }
        }
    }
    panic!("the scan asked more than 50 times");
}

/// A whole bbi read over a host that answers half of each range, with no
/// file size, fails rather than asking without end: in the R-tree walk once
/// it needs bytes past the short answer, or in the data blocks.
#[test]
fn a_whole_read_given_half_answers_fails_rather_than_looping() {
    let multi = std::fs::read(concat!(env!("CARGO_MANIFEST_DIR"), "/../../fixtures/partition/multi.bw")).unwrap();
    // Unaligned requests, so that the halving falls inside the R-tree of
    // a small file too, not only in the data after it.
    let opts = oxbow::scan::ScanOptions { block_size: 1, merge_gap: 0, ..Default::default() };
    assert_eq!(opts.file_size, None);
    for (name, file, level) in [("multi.bw", &multi[..], None), ("sample.bw", BW, None), ("sample.bw zoom 0", BW, Some(0)), ("sample.bb", BB, None)] {
        let f = std::sync::Arc::new(open(file));
        let mut scan = f.scan_all(level, opts.clone());
        let err = drive_halving(scan.as_mut(), file).expect_err(name);
        // The R-tree of multi.bw spans more than one request, so the walk
        // meets the short answer; the small files' walks are answered
        // whole, and their data blocks are short instead.
        let expected = if name == "multi.bw" { "the file ends at byte" } else { "not enough bytes for data block" };
        assert!(err.to_string().contains(expected), "{name}: {err}");
        // The same scan over a host that answers in full reads rows.
        let mut scan = f.scan_all(level, opts.clone());
        let rows = oxbow::scan::drive(scan.as_mut(), |(s, e)| Ok(file[s as usize..(e as usize).min(file.len())].to_vec())).unwrap();
        assert!(rows.iter().map(|b| b.num_rows()).sum::<usize>() > 0, "{name}");
    }
}

/// A file cut short is an error wherever the cut falls, whether or not the
/// host knows its size, and never a loop. `drive` answers every request in
/// full up to the end of the file.
#[test]
fn a_file_cut_short_fails_rather_than_looping() {
    use oxbow::scan::{ScanOptions, Step};
    for (name, file) in [("sample.bw", BW), ("sample.bb", BB)] {
        let f = std::sync::Arc::new(open(file));
        let whole = file.len();
        let data = data_offset(file).unwrap() as usize;
        for cut in (data..f.full_index_offset as usize + 48).step_by(97) {
            for file_size in [None, Some(cut as u64)] {
                let mut scan = f.scan_all(None, ScanOptions { file_size, ..Default::default() });
                let mut asks = 0;
                let failed = loop {
                    match scan.step() {
                        Err(_) => break true,
                        Ok(Step::Done) => break false,
                        Ok(Step::Need(ranges)) => ranges.into_iter().for_each(|(s, e)| {
                            let (s, e) = ((s as usize).min(cut), (e as usize).min(cut));
                            scan.add(s as u64, file[s..e].to_vec());
                        }),
                    }
                    asks += 1;
                    assert!(asks < 50, "{name} cut at {cut} of {whole}, size {file_size:?}: asked without end");
                };
                assert!(failed, "{name} cut at {cut} of {whole}, size {file_size:?}: read");
            }
        }
    }
}

/// A bigWig as libBigWig lays one out before its first record: a header
/// with no index offset, one contig, then the data section.
fn without_an_index(data: &[u8]) -> Vec<u8> {
    let mut b = Vec::new();
    b.extend(0x888F_FC26u32.to_le_bytes());
    b.extend([4u16, 0].iter().flat_map(|x| x.to_le_bytes()));
    b.extend([64u64, 112, 0].iter().flat_map(|x| x.to_le_bytes()));
    b.resize(64, 0);
    b.extend([0x78CA_8C91u32, 1, 4, 8].iter().flat_map(|x| x.to_le_bytes()));
    b.extend([1u64, 0].iter().flat_map(|x| x.to_le_bytes()));
    b.extend([1u8, 0, 1, 0]);
    b.extend(b"chr1");
    b.extend([0u32, 3000].iter().flat_map(|x| x.to_le_bytes()));
    assert_eq!(b.len(), 112);
    b.extend(data);
    b
}

/// The header's index offset is zero in a file with no records, which reads
/// as empty, and in one whose writer stopped early, which is refused.
#[test]
fn a_file_without_an_index_is_empty_only_if_it_has_no_data() {
    use oxbow::{partition::PartitionPlan, scan::{ScanOptions, drive}, source::SparseBuffer};
    let sparse = |file: &[u8]| {
        let mut buf = SparseBuffer::new();
        for (s, e) in header_ranges(&file[..64]).unwrap() {
            buf.insert(s, file[s as usize..(e as usize).min(file.len())].to_vec());
        }
        buf.merge_adjacent();
        BbiFile::open_sparse(&buf)
    };
    let mut end = vec![0u8; 8];
    end.extend(0x888F_FC26u32.to_le_bytes());
    let f = std::sync::Arc::new(sparse(&without_an_index(&end)).unwrap());
    assert_eq!(f.contigs(), [("chr1".to_string(), 3000)]);
    for mut scan in [f.scan_all(None, ScanOptions::default()), f.scan_region(None, "chr1", 0, 100, ScanOptions::default()).unwrap()] {
        let batches = drive(scan.as_mut(), |r| panic!("asked for {r:?} of an empty file")).unwrap();
        assert_eq!(batches.iter().map(|b| b.num_rows()).sum::<usize>(), 0);
    }
    assert!(f.scan_region(None, "chr9", 0, 100, ScanOptions::default()).is_err(), "an unknown contig is still an error");
    assert!(matches!(f.plan_partitions(&SparseBuffer::new(), None, 4, None).unwrap(), PartitionPlan::Done(Some(p)) if p.is_empty()));

    let err = sparse(&without_an_index(&[7; 500])).err().expect("an unfinished file opened");
    assert!(err.to_string().contains("not written to the end"), "{err}");
}
