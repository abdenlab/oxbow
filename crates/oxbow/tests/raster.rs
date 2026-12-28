use std::sync::Arc;

use arrow_array::cast::AsArray;
use arrow_array::types::{Float64Type, Int64Type};
use arrow_array::{ArrayRef, Int64Array, RecordBatch, StringArray};
use oxbow::bam::{BamOptions, BamTable, TagDef};
use oxbow::bbi::{BbiFile, Plan, data_offset};
use oxbow::bed::{BedBuilder, split_bed_line};
use oxbow::options::{Select, Table};
use oxbow::raster::{Grid, GridBuilder, GridParams, GridSpec, Request, rasterize, resample, resample_summaries};
use oxbow::source::SparseBuffer;
use oxbow::tabix::TabixTable;

fn whole(file: &[u8]) -> SparseBuffer {
    let mut s = SparseBuffer::new();
    s.insert(0, file.to_vec());
    s
}

fn col_i(b: &RecordBatch, name: &str) -> Vec<Option<i64>> {
    b.column_by_name(name).unwrap().as_primitive::<Int64Type>().iter().collect()
}
fn col_f(b: &RecordBatch, name: &str) -> Vec<Option<f64>> {
    b.column_by_name(name).unwrap().as_primitive::<Float64Type>().iter().collect()
}

fn req(json: serde_json::Value) -> Request {
    serde_json::from_value(json).unwrap()
}

/// A grid on a zone table.
fn zone_grid(zones: &RecordBatch, spec: GridSpec) -> Grid {
    Grid::new(Some(zones), &GridParams::new(spec)).unwrap()
}

/// A grid on the contigs, each one zone.
fn contig_grid(contigs: &[(String, u64)], spec: GridSpec) -> Grid {
    Grid::new(None, &GridParams { grid: spec, contigs: Some(contigs.iter().map(|(n, l)| (n.clone(), Some(*l))).collect()), orient: None }).unwrap()
}

/// A zone table of `(chrom, start, end)` rows.
fn zone_table(chrom: &str, cells: &[(i64, i64)]) -> RecordBatch {
    RecordBatch::try_from_iter(vec![
        ("chrom", Arc::new(StringArray::from(vec![chrom; cells.len()])) as ArrayRef),
        ("start", Arc::new(Int64Array::from(cells.iter().map(|c| c.0).collect::<Vec<_>>())) as ArrayRef),
        ("end", Arc::new(Int64Array::from(cells.iter().map(|c| c.1).collect::<Vec<_>>())) as ArrayRef),
    ])
    .unwrap()
}

fn query_bw(f: &BbiFile, src: &SparseBuffer, level: Option<usize>) -> RecordBatch {
    let blocks = match f.plan(src, level, "chr21", 0, 48_129_895).unwrap() {
        Plan::Blocks(b) => b,
        Plan::Need(_) => panic!("the whole file is present"),
    };
    let batches = f.scan(src, level, "chr21", 0, 48_129_895, &blocks, 1 << 20).unwrap();
    arrow_select::concat::concat_batches(&batches[0].schema(), &batches).unwrap()
}

#[test]
fn bed_windows_match_bioframe() {
    let bgz = include_bytes!("../../../fixtures/sample.bed.gz");
    let t = TabixTable::from_index_bytes(include_bytes!("../../../fixtures/sample.bed.gz.tbi")).unwrap();
    let src = whole(bgz);
    let mut b = BedBuilder::new(t.contigs(), &oxbow::bed::BedLayout::standard(3, false), 64).unwrap();
    t.scan_lines(&src, "chr1", 0, 300_000_000, 0, usize::MAX, |line, _| {
        let (c, s, e, rest) = split_bed_line(line).unwrap();
        b.push(std::str::from_utf8(c).unwrap(), s, e, &rest)
    })
    .unwrap();
    let batch = b.finish().unwrap();
    assert_eq!(batch.num_rows(), 3);
    let zones = zone_table("chr1", &[(0, 1_000_000), (1_000_000, 1_500_000), (1_500_000, 2_000_000), (2_000_000, 3_000_000)]);
    let (out, _) = rasterize(&batch, &zone_grid(&zones, GridSpec::Bins(1)), &req(serde_json::json!({"aggregates": ["count", "bases_covered"]}))).unwrap();
    // bioframe.count_overlaps and bioframe.coverage on the same windows,
    // one row per window: run form has no `zone_id`.
    assert!(out.column_by_name("zone_id").is_none());
    assert_eq!(col_i(&out, "start"), [Some(0), Some(1_000_000), Some(1_500_000), Some(2_000_000)]);
    assert_eq!(col_i(&out, "count"), [Some(0), Some(1), Some(2), Some(1)]);
    assert_eq!(col_i(&out, "bases_covered"), [Some(0), Some(100_000), Some(150_000), Some(450_000)]);
}

#[test]
fn bigwig_zoom_levels_match_resampling_cell_by_cell() {
    let bw = include_bytes!("../../../fixtures/sample.bw");
    let off = data_offset(&bw[..64]).unwrap() as usize;
    let f = BbiFile::open(&bw[..off]).unwrap();
    let src = whole(bw);
    let base = query_bw(&f, &src, None);
    for level in 0..f.zoom_levels.len() {
        let zoom = query_bw(&f, &src, Some(level));
        let cells: Vec<(i64, i64)> = col_i(&zoom, "start").iter().zip(col_i(&zoom, "end")).map(|(s, e)| (s.unwrap(), e.unwrap())).collect();
        let zones = zone_table("chr21", &cells);
        let (out, _) = resample(&base, &zone_grid(&zones, GridSpec::Bins(1)), &req(serde_json::json!({"signal": ["value"], "statistics": ["summary"]}))).unwrap();
        assert_eq!(out.num_rows(), zoom.num_rows());
        assert_eq!(col_i(&out, "bases_covered"), col_i(&zoom, "bases_covered"), "level {level}");
        let zmin = zoom.column_by_name("min").unwrap().as_primitive::<Float64Type>();
        let zmax = zoom.column_by_name("max").unwrap().as_primitive::<Float64Type>();
        for (i, (mn, mx)) in col_f(&out, "min").iter().zip(col_f(&out, "max")).enumerate() {
            assert_eq!(mn.map(|v| v as f32), Some(zmin.value(i) as f32), "min, level {level} row {i}");
            assert_eq!(mx.map(|v| v as f32), Some(zmax.value(i) as f32), "max, level {level} row {i}");
        }
        for name in ["sum", "sum_squares"] {
            for (i, (a, z)) in col_f(&out, name).iter().zip(col_f(&zoom, name)).enumerate() {
                let (a, z) = (a.unwrap(), z.unwrap());
                assert!((a - z).abs() <= 1e-3 * z.abs().max(1.0), "{name} level {level} row {i}: {a} vs {z}");
            }
        }
        assert!(col_i(&out, "nan_count").iter().all(|v| *v == Some(0)));
    }
}

#[test]
fn bam_depth_on_the_disjoin() {
    let bam = include_bytes!("../../../fixtures/sample.bam");
    let t = BamTable::open(bam, Some(include_bytes!("../../../fixtures/sample.bam.bai")), BamOptions { tags: Select::Some(Vec::<TagDef>::new()), ..BamOptions::default() }).unwrap();
    let batches = t.scan_source("chr1", 10_000, 11_000, &whole(bam), 1024).unwrap();
    let batch = &batches[0];
    assert_eq!(batch.num_rows(), 2, "reads [10541,10591) and [10545,10620)");
    let contigs: Vec<(String, Option<u64>)> = Table::contigs(&t);
    let mut disjoin = GridBuilder::new(None, Some(&contigs), None).unwrap();
    disjoin.push(batch).unwrap();
    let (depth, _) = rasterize(batch, &disjoin.build().unwrap(), &req(serde_json::json!({"aggregates": ["count"]}))).unwrap();
    // The gaps are bins of count 0; keep the covered ones.
    let depth = oxbow::expr::filter_batch(&depth, "count > 0").unwrap();
    assert_eq!(col_i(&depth, "start"), [Some(10_541), Some(10_545), Some(10_591)]);
    assert_eq!(col_i(&depth, "end"), [Some(10_545), Some(10_591), Some(10_620)]);
    assert_eq!(col_i(&depth, "count"), [Some(1), Some(2), Some(1)]);
    // The same region as 100-base cells of mean depth, uncovered bases as 0.
    let zones = zone_table("chr1", &[(10_500, 10_700)]);
    let (dense, _) = resample(&depth, &zone_grid(&zones, GridSpec::BinSize(100)).as_zones(false), &req(serde_json::json!({"signal": ["count"], "statistics": ["mean0"]}))).unwrap();
    let m = dense.column_by_name("mean0").unwrap().as_list::<i64>().value(0);
    let m: Vec<f64> = m.as_primitive::<Float64Type>().values().to_vec();
    // [10500,10600): 4 bases of 1 + 46 of 2 + 9 of 1 = 105 / 100; [10600,10700): 20 of 1 / 100
    assert!((m[0] - 1.05).abs() < 1e-12 && (m[1] - 0.20).abs() < 1e-12, "{m:?}");
}

#[test]
fn zoom_levels_merge_up_the_pyramid() {
    let bw = include_bytes!("../../../fixtures/sample.bw");
    let off = data_offset(&bw[..64]).unwrap() as usize;
    let f = BbiFile::open(&bw[..off]).unwrap();
    let src = whole(bw);
    let contigs: Vec<(String, u64)> = f.contigs().to_vec();
    // Level 0 cells merged onto level 1's cells must equal level 1's records.
    for (fine, coarse) in [(0usize, 1usize), (1, 2)] {
        let fine_cells = query_bw(&f, &src, Some(fine));
        let coarse_cells = query_bw(&f, &src, Some(coarse));
        let cells: Vec<(i64, i64)> = col_i(&coarse_cells, "start").iter().zip(col_i(&coarse_cells, "end")).map(|(s, e)| (s.unwrap(), e.unwrap())).collect();
        let zones = zone_table("chr21", &cells);
        let (merged, _) = resample_summaries(&fine_cells, &zone_grid(&zones, GridSpec::Bins(1)), &req(serde_json::json!({"statistics": ["summary"]}))).unwrap();
        assert_eq!(col_i(&merged, "bases_covered"), col_i(&coarse_cells, "bases_covered"), "{fine}->{coarse}");
        for name in ["min", "max"] {
            let z = coarse_cells.column_by_name(name).unwrap().as_primitive::<Float64Type>();
            for (i, m) in col_f(&merged, name).iter().enumerate() {
                assert_eq!(*m, Some(z.value(i)), "{name} {fine}->{coarse} row {i}");
            }
        }
        for name in ["sum", "sum_squares"] {
            for (i, (a, z)) in col_f(&merged, name).iter().zip(col_f(&coarse_cells, name)).enumerate() {
                assert!((a.unwrap() - z.unwrap()).abs() <= 1e-3 * z.unwrap().abs().max(1.0), "{name} {fine}->{coarse} row {i}");
            }
        }
        assert!(col_i(&merged, "nan_count").iter().all(|v| v.is_none()), "an unknown NaN count stays unknown");
    }
    // A grid that is not aligned to the input cells is refused by the
    // exact merge.
    let fine_cells = query_bw(&f, &src, Some(0));
    let g = contig_grid(&contigs, GridSpec::BinSize(3_000_000));
    let err = resample_summaries(&fine_cells, &g, &req(serde_json::json!({"statistics": ["summary"], "exact": true}))).unwrap_err();
    assert!(err.to_string().contains("misaligned"), "{err}");
    // The overlap-weighted merge, the default, serves that grid. Each cell's bases covered
    // is at least its share and less than one more, its mean lies between
    // its min and max, and the bases covered over the contig are at least
    // the level's total and at most one more per cell.
    let (merged, _) = resample_summaries(&fine_cells, &g, &req(serde_json::json!({"statistics": ["bases_covered", "min", "max", "mean"]}))).unwrap();
    // The input is chr21 only; the empty cells have no bases covered.
    let bases = col_i(&merged, "bases_covered");
    let rows: Vec<usize> = (0..merged.num_rows()).filter(|&i| bases[i] != Some(0)).collect();
    assert!(rows.len() > 1);
    let total: i64 = rows.iter().map(|&i| bases[i].unwrap()).sum();
    let level: i64 = col_i(&fine_cells, "bases_covered").iter().map(|v| v.unwrap()).sum();
    assert!(total >= level && total <= level + rows.len() as i64, "{total} {level}");
    let (fs, fe, fb) = (col_i(&fine_cells, "start"), col_i(&fine_cells, "end"), col_i(&fine_cells, "bases_covered"));
    let (ms, me) = (col_i(&merged, "start"), col_i(&merged, "end"));
    for &i in &rows {
        let (a, b) = (ms[i].unwrap(), me[i].unwrap());
        let share: f64 = (0..fine_cells.num_rows())
            .map(|j| {
                let (s, e) = (fs[j].unwrap(), fe[j].unwrap());
                let overlap = (e.min(b) - s.max(a)).max(0);
                if overlap == 0 { 0.0 } else { fb[j].unwrap() as f64 * overlap as f64 / (e - s) as f64 }
            })
            .sum();
        let got = bases[i].unwrap() as f64;
        assert!(share - 1e-6 <= got && got < share + 1.0, "row {i}: {got} for a share of {share}");
    }
    let (mean, min, max) = (col_f(&merged, "mean"), col_f(&merged, "min"), col_f(&merged, "max"));
    for &i in &rows {
        let m = mean[i].unwrap();
        assert!(min[i].unwrap() - 1e-9 <= m && m <= max[i].unwrap() + 1e-9, "row {i}");
    }
}
