"""How region and table inputs are checked: tables labeled 1-based, tables
and mappings as unions, bad coordinates and types, kernel name lists, and
bad ``batch_size``, ``limit`` and partition counts."""

import numpy as np
import pyarrow as pa
import pytest

import oxbow as ox

BED_REGION = ("chr1", 1_100_000, 1_600_000)
BAM_REGION = ("chr1", 10_000, 11_000)
WINDOWS = {"chrom": ["chr1", "chr1"], "start": [0, 500], "end": [100, 600]}


@pytest.fixture(scope="module")
def bam(fixtures):
    return ox.BamFile(fixtures / "sample.bam")


@pytest.fixture(scope="module")
def one_based(fixtures):
    """BED records read with coords="11", so that ``start`` is labeled
    1-based."""
    bed = ox.BedFile(fixtures / "sample.bed.gz", coords="11")
    t = bed.with_regions(BED_REGION).read()
    assert t.schema.field("start").metadata == {b"composeq:base": b"1"}
    return t


def _make(bam, how, table):
    """The region of ``table``, made by ``ox.union`` or declared by
    ``with_regions``, which reads it as a union."""
    return ox.union(table) if how == "union" else bam.with_regions(table).regions


MAKERS = pytest.mark.parametrize("how", ["union", "with_regions"])


# A table labeled 1-based is refused wherever a table of intervals is taken.


@MAKERS
def test_one_based_table_refused_by_region_makers(bam, one_based, how):
    with pytest.raises(ValueError, match="1-based"):
        _make(bam, how, one_based)


def test_one_based_table_refused_by_fasta_slices(fixtures, one_based):
    fa = ox.FastaFile(fixtures / "slices.fa")
    zones = pa.table(
        {"chrom": ["chrA"], "start": [2], "end": [5]},
        schema=pa.schema(
            [
                ("chrom", pa.string()),
                one_based.schema.field("start"),
                ("end", pa.int64()),
            ]
        ),
    )
    with pytest.raises(ValueError, match="1-based"):
        fa.slices(zones).read_all()


def test_one_based_table_refused_by_slice(fixtures, one_based):
    bw = ox.BigWigFile(fixtures / "sample.bw")
    with pytest.raises(ValueError, match="1-based"):
        ox.slice(bw, one_based, signal="value")


# Tables, data frames and mappings as unions.


@pytest.mark.parametrize("kind", ["arrow", "pandas", "mapping"])
def test_with_regions_of_a_table_is_its_union(bam, kind):
    table = pa.table(WINDOWS)
    if kind == "pandas":
        pytest.importorskip("pandas")
        table = table.to_pandas()
    elif kind == "mapping":
        table = WINDOWS
    assert bam.with_regions(table).regions == ox.union(pa.table(WINDOWS))


def _frame(kind):
    """WINDOWS as a data frame of the given kind, with its chrom column in
    the string type that the library gives it."""
    if kind.startswith("pandas"):
        pd = pytest.importorskip("pandas")
        df = pd.DataFrame(WINDOWS)
        if kind == "pandas-categorical":
            df["chrom"] = pd.Categorical(df["chrom"])
        return df
    pl = pytest.importorskip("polars")
    df = pl.DataFrame(WINDOWS)
    if kind == "polars-categorical":
        df = df.with_columns(pl.col("chrom").cast(pl.Categorical))
    return df


@pytest.mark.parametrize(
    "kind", ["pandas", "pandas-categorical", "polars", "polars-categorical"]
)
def test_union_reads_a_data_frame(bam, kind):
    df = _frame(kind)
    assert ox.union(df) == ox.union(pa.table(WINDOWS))
    assert bam.with_regions(df).regions == ox.union(pa.table(WINDOWS))


def test_union_of_a_reader_output_as_pandas(fixtures):
    pytest.importorskip("pandas")
    t = ox.BedFile(fixtures / "sample.bed.gz").read()
    assert ox.union(t.to_pandas()) == ox.union(t)


def test_union_of_a_mapping_is_not_its_column_names():
    assert ox.union(WINDOWS) == ox.union(pa.table(WINDOWS))


def test_a_mapping_in_with_regions_is_a_union(bam):
    assert bam.with_regions(WINDOWS).regions == ox.union(pa.table(WINDOWS))
    # Windows that hold records, two of them overlapping.
    windows = {
        "chrom": ["chr1", "chr1", "chr3"],
        "start": [10_500, 10_550, 196_900],
        "end": [10_600, 10_700, 197_000],
    }
    got = bam.with_regions(windows).read()
    assert got.num_rows > 0
    assert got.equals(bam.with_regions(ox.union(windows)).read())
    assert got.equals(
        bam.with_regions(["chr1:10,501-10,700", "chr3:196,901-197,000"]).read()
    )


def test_null_end_in_a_table_is_an_open_end():
    r = ox.union("c2:100,001")
    assert ox.union(r.to_arrow()) == r
    assert ox.union({"chrom": ["c2"], "start": [100_000], "end": [None]}) == r


# Bad coordinates raise when the region is made.

BAD_REGIONS = [
    pytest.param("chr1:0-100", id="string-position-0"),
    pytest.param(("chr1", -5, 100), id="tuple-negative-start"),
    pytest.param("chr1:200-100", id="string-reversed"),
    pytest.param(("chr1", 200, 100), id="tuple-reversed"),
]


@pytest.mark.parametrize("region", BAD_REGIONS)
@pytest.mark.parametrize("where", ["union", "with_regions"])
def test_bad_coordinates_raise_when_made(bam, region, where):
    with pytest.raises(ValueError):
        if where == "union":
            ox.union(region)
        else:
            bam.with_regions(region)


@pytest.mark.parametrize("kind", ["arrow", "pandas"])
@MAKERS
def test_null_chrom_in_a_table_raises(bam, how, kind):
    table = pa.table({"chrom": ["chr1", None], "start": [0, 1], "end": [5, 6]})
    if kind == "pandas":
        pytest.importorskip("pandas")
        table = table.to_pandas()
    with pytest.raises(ValueError, match="index 1: the chrom is null"):
        _make(bam, how, table)


BAD_ROWS = [
    pytest.param([1, None], [5, 6], "the start is null", id="null-start"),
    pytest.param([1, -1], [5, 6], "at least 0", id="negative-start"),
    pytest.param([1, 8], [5, 6], "the end must be at least the start", id="reversed"),
]


@pytest.mark.parametrize(("start", "end", "why"), BAD_ROWS)
@MAKERS
def test_bad_row_in_a_table_raises_naming_the_row(bam, how, start, end, why):
    table = pa.table({"chrom": ["chr1", "chr1"], "start": start, "end": end})
    with pytest.raises(ValueError, match=f"index 1: .*{why}"):
        _make(bam, how, table)


# Integer types in tuples.

NUMPY_INTS = [np.int32, np.int64, np.uint32]


@pytest.mark.parametrize("dtype", NUMPY_INTS, ids=lambda t: t.__name__)
def test_numpy_coordinates_read_the_same_rows(bam, dtype):
    chrom, start, end = BAM_REGION
    region = (chrom, dtype(start), dtype(end))
    assert ox.union(region) == ox.union(BAM_REGION)
    assert bam.with_regions(region).read() == bam.with_regions(BAM_REGION).read()


@pytest.mark.parametrize("dtype", NUMPY_INTS, ids=lambda t: t.__name__)
def test_numpy_coordinates_in_fasta_sequence(fixtures, dtype):
    fa = ox.FastaFile(fixtures / "slices.fa")
    assert fa.sequence(("chrA", dtype(2), dtype(9))) == "GTNacgt"


@pytest.mark.parametrize(
    "where, flag",
    [("union", True), ("with_regions", True), ("union", np.bool_(True))],
    ids=["union", "with_regions", "numpy-bool"],
)
def test_bool_coordinate_raises_type_error(bam, where, flag):
    with pytest.raises(TypeError):
        if where == "union":
            ox.union(("chr1", flag, 5))
        else:
            bam.with_regions(("chr1", flag, 5))


@pytest.mark.parametrize(
    "region, kind",
    [(("chr1", 1.5, 10), "float"), (("chr1", None, 10), "NoneType")],
    ids=["float", "none"],
)
def test_a_bad_tuple_says_what_is_wrong(region, kind):
    with pytest.raises(TypeError, match=f"start must be an int, not {kind}"):
        ox.union(region)


@pytest.mark.parametrize(
    "region, why",
    [
        ((None, 0, 10), "chrom must be a str, not NoneType"),
        (("chr1", "0", 10), "start must be an int, not str"),
        (("chr1", "100", "200"), "start must be an int, not str"),
        (("chr1", 0), "with 3 items, not 2"),
        (("chr1", 0, 10, 5), "with 3 items, not 4"),
    ],
    ids=["none-chrom", "str-start", "all-str", "two-items", "four-items"],
)
@pytest.mark.parametrize("where", ["union", "with_regions"])
def test_a_bad_tuple_is_reported_as_a_tuple(bam, region, why, where):
    with pytest.raises(TypeError, match=f"bad region .*{why}"):
        if where == "union":
            ox.union(region)
        else:
            bam.with_regions(region)


@pytest.mark.parametrize(
    "value",
    [b"c1", bytearray(b"c1"), memoryview(b"c1")],
    ids=["bytes", "bytearray", "memoryview"],
)
@pytest.mark.parametrize("where", ["union", "with_regions"])
def test_bytes_are_refused_as_bytes(bam, value, where):
    # Not iterated as a collection of ints.
    with pytest.raises(
        TypeError,
        match=f"not a region: {type(value).__name__}; pass a region string as str",
    ):
        if where == "union":
            ox.union(value)
        else:
            bam.with_regions(value)


@pytest.mark.parametrize(
    "region",
    [
        ("chr1", 0, 2**63),
        ("chr1", np.uint64(2**63), np.uint64(2**63)),
        "chr1:1-9223372036854775808",
    ],
    ids=["int", "numpy-uint64", "string"],
)
def test_a_coordinate_past_64_bits_raises_value_error(region):
    with pytest.raises(ValueError, match="64-bit"):
        ox.union(region)


def test_a_string_is_parsed_without_the_header():
    assert ox.union("HLA-A*01:01") == ox.union(("HLA-A*01", 0, None))
    with pytest.raises(ValueError, match="tuple"):
        ox.union(HLA)


def test_the_unplaced_records_are_not_a_region_string(bam):
    with pytest.raises(ValueError, match=r"ox\.unplaced\(\)"):
        ox.union("*")
    with pytest.raises(ValueError, match=r"ox\.unplaced\(\)"):
        bam.with_regions(["chr1", "*"])
    with pytest.raises(ValueError, match=r"ox\.unplaced\(\)"):
        bam.with_regions("*")


def test_unplaced_is_not_an_item_of_a_list(bam):
    # UR-O2, choice (a): the unplaced records are declared on their own.
    with pytest.raises(TypeError, match="on its own"):
        bam.with_regions(["chr1", ox.unplaced()])
    with pytest.raises(TypeError, match="on its own"):
        bam.with_regions([ox.unplaced()])
    with pytest.raises(TypeError, match="on its own"):
        ox.union(ox.unplaced())  # pyright: ignore[reportArgumentType] -- wrong on purpose


# Zero-length regions are valid, and select no record.


def test_a_zero_length_region_reads_nothing(bam, fixtures):
    reads = bam.with_regions(BAM_REGION).read()
    p = reads.column("start")[0].as_py() + 5
    assert reads.column("end")[0].as_py() > p
    assert ox.union(("chr1", p, p)) == ox.union()
    assert bam.with_regions(("chr1", p, p)).read().num_rows == 0
    got = bam.with_regions([("chr1", p, p), BAM_REGION]).read()
    assert got == reads
    # A one-base string region reads the records that hold that base.
    q = p + 1
    assert (
        bam.with_regions(f"chr1:{q}-{q}").read()
        == bam.with_regions(("chr1", q - 1, q)).read()
    )
    cram = ox.CramFile(
        fixtures / "cram" / "reads.cram", reference=fixtures / "cram" / "ref.fa"
    )
    start = cram.read().column("start")[0].as_py() + 1
    assert cram.with_regions(("c1", start, start)).read().num_rows == 0


# FastaFile.sequence takes one region.


@pytest.fixture(scope="module")
def fa(fixtures):
    return ox.FastaFile(fixtures / "slices.fa")


def test_sequence_takes_one_region_in_any_form(fa):
    want = fa.sequence(("chrA", 5, 21))
    assert len(want) == 16
    assert fa.sequence("chrA:6-21") == want
    assert fa.sequence("chrA:6") == want
    assert fa.sequence(("chrA", 5, None)) == want
    assert fa.sequence(ox.union(("chrA", 5, 21))) == want
    assert fa.sequence(("chrA", 5, 5)) == ""


def test_sequence_refuses_what_is_not_one_region(fa):
    with pytest.raises(ValueError, match="one interval"):
        fa.sequence(ox.union(("chrA", 0, 2), ("chrA", 5, 9)))
    with pytest.raises(ValueError, match="one interval"):
        fa.sequence(ox.union(("chrA", 5, 5)))
    for bad in [
        ox.unplaced(),
        ["chrA:1-5"],
        pa.table({"chrom": ["chrA"], "start": [0], "end": [5]}),
    ]:
        with pytest.raises(TypeError):
            fa.sequence(bad)
    with pytest.raises(TypeError):
        fa.sequence("chrA", 0, 10)
    with pytest.raises(ValueError, match="at least 1"):
        fa.sequence("chrA:0-5")
    with pytest.raises(ValueError, match="unknown contig") as e:
        fa.sequence("chrZ")
    assert "zone" not in str(e.value)


def test_sequence_of_a_contig_whose_name_holds_a_colon(tmp_path):
    pysam = pytest.importorskip("pysam")
    ref = tmp_path / "ref.fa"
    ref.write_text(f">{HLA}\nACGTACGTAC\n")
    pysam.faidx(str(ref))
    fa = ox.FastaFile(ref)
    assert fa.sequence((HLA, 0, 5)) == "ACGTA"
    assert fa.sequence((HLA, 2, None)) == "GTACGTAC"


# A CRAM contig whose name contains ':'.

HLA = "HLA-A*01:01:01:01"


@pytest.fixture
def hla_cram(tmp_path):
    """An indexed CRAM with an HLA-style contig, its reference, and the
    names of its reads."""
    pysam = pytest.importorskip("pysam")
    seq = "ACGT" * 25
    ref = tmp_path / "ref.fa"
    ref.write_text(f">{HLA}\n{seq}\n>c2\n{seq}\n")
    pysam.faidx(str(ref))
    reads = [("r0", HLA, 1), ("r1", HLA, 11), ("r2", "c2", 5)]
    lines = [
        "@HD\tVN:1.6\tSO:coordinate",
        f"@SQ\tSN:{HLA}\tLN:100",
        "@SQ\tSN:c2\tLN:100",
    ]
    for name, chrom, pos in reads:
        bases = seq[pos - 1 : pos + 9]
        lines.append(
            f"{name}\t0\t{chrom}\t{pos}\t60\t10M\t*\t0\t0\t{bases}\t{'I' * 10}"
        )
    sam = tmp_path / "in.sam"
    sam.write_text("\n".join(lines) + "\n")
    cram = tmp_path / "reads.cram"
    pysam.view("-C", "-T", str(ref), "-o", str(cram), str(sam), catch_stdout=False)
    pysam.index(str(cram))
    return cram, ref, [name for name, _, _ in reads]


def test_indexed_cram_whole_read_with_colon_contig(hla_cram):
    cram, ref, names = hla_cram
    cr = ox.CramFile(cram, reference=ref)
    assert cr.has_index
    assert cr.read().column("name").to_pylist() == names


def test_cram_region_with_colon_contig_as_tuple(hla_cram):
    cram, ref, _ = hla_cram
    cr = ox.CramFile(cram, reference=ref)
    got = cr.with_regions((HLA, 0, 100)).read()
    assert got.column("name").to_pylist() == ["r0", "r1"]


# Kernel name lists take a single string as a list of that one name.


def _rasterize(t, contigs, **kw):
    args = {"grid": ox.grid(contigs=contigs, bin_size=100), "aggregates": ["count"]}
    return ox.rasterize(t, **{**args, **kw})


def _resample(t, contigs, **kw):
    depth = ox.rasterize(t, grid=ox.disjoin(t, contigs=contigs), aggregates=["count"])
    args = {
        "grid": ox.grid(contigs=contigs, bin_size=100),
        "signal": ["count"],
        "statistics": ["mean"],
    }
    return ox.resample(depth, **{**args, **kw})


@pytest.mark.parametrize(
    "call, param, name",
    [
        (_rasterize, "aggregates", "count"),
        (_resample, "statistics", "mean"),
        (_resample, "signal", "count"),
    ],
    ids=["aggregates", "statistics", "signal"],
)
def test_kernel_name_list_takes_one_string(bam, call, param, name):
    t = bam.with_regions(BAM_REGION).read()
    want = call(t, bam.contigs, **{param: [name]})
    assert want.num_rows > 0
    assert call(t, bam.contigs, **{param: name}) == want


def test_kernel_name_lists_beyond_rasterize_and_resample(fixtures):
    """resample_summaries and slice take one string; a NumPy array of names
    is a list (contract section 6)."""
    bw = ox.BigWigFile(fixtures / "sample.bw")
    z = bw.zoom(0).with_regions("chr21").read()
    d = ox.disjoin(z, contigs=bw.contigs)
    want = ox.resample_summaries(z, grid=d, statistics=["mean"])
    assert want.num_rows > 0
    assert ox.resample_summaries(z, grid=d, statistics="mean") == want
    # A NumPy array of names is an Iterable[str], as annotated.
    assert ox.resample_summaries(z, grid=d, statistics=np.array(["mean"])) == want

    sig = {"chrom": ["c1"], "start": [0], "end": [5], "count": [2]}
    zones = {"chrom": ["c1"], "start": [1], "end": [4], "name": ["z"]}
    one = ox.slice(sig, zones, signal=["count"])
    assert ox.slice(sig, zones, signal="count") == one
    assert ox.slice(sig, zones, signal=np.array(["count"])) == one


# batch_size, limit and partition counts.


@pytest.mark.parametrize(
    "kwargs, arg",
    [
        ({"batch_size": 0}, "batch_size"),
        ({"batch_size": -1}, "batch_size"),
        ({"limit": -1}, "limit"),
    ],
    ids=["batch_size-0", "batch_size-negative", "limit-negative"],
)
@pytest.mark.parametrize("method", ["read", "scan"])
def test_bad_read_options_name_the_argument(bam, kwargs, arg, method):
    with pytest.raises(ValueError, match=arg) as info:
        getattr(bam, method)(**kwargs)
    assert "line 1 column" not in str(info.value)


def test_constructor_batch_size_zero_raises(fixtures):
    with pytest.raises(ValueError, match="batch_size"):
        ox.BamFile(fixtures / "sample.bam", batch_size=0)


def test_with_partitions_float_raises(bam):
    # A float count is an argument of the wrong kind (section 7).
    with pytest.raises(TypeError, match=r"\bn\b"):
        bam.with_partitions(1.5)


@pytest.mark.parametrize("method", ["read", "scan"])
def test_a_float_batch_size_is_a_typeerror(bam, method):
    with pytest.raises(TypeError, match="batch_size"):
        getattr(bam, method)(batch_size=1.5)


def test_a_float_batch_size_in_the_constructor_is_a_typeerror(fixtures):
    with pytest.raises(TypeError, match="batch_size"):
        # batch_size=1.5 is wrong on purpose: checks the error.
        ox.BamFile(fixtures / "sample.bam", batch_size=1.5)  # pyright: ignore[reportArgumentType]


def test_limit_zero_gives_an_empty_table(bam):
    t = bam.read(limit=0)
    assert t.num_rows == 0
    assert t.schema == bam.schema


def test_a_numpy_integer_is_a_count(fixtures, bam):
    batches = list(bam.scan(batch_size=np.int64(3), limit=np.int64(7)))
    assert [b.num_rows for b in batches] == [3, 3, 1]
    # A NumPy integer is a SupportsIndex, as annotated.
    reader = ox.BamFile(fixtures / "sample.bam", batch_size=np.int64(5))
    assert reader.batch_size == 5
    assert bam.with_partitions(np.int64(2)).partitioning["n"] == 2


def test_a_bad_lazy_polars_batch_size_raises_at_the_call(bam):
    pytest.importorskip("polars")
    with pytest.raises(ValueError, match="batch_size"):
        bam.to_polars(lazy=True, batch_size=0)


def test_discovering_from_no_rows_finds_no_keys(fixtures):
    # Discovery reads its rows with batch_size=max(n, 1), so n=0 reaches
    # the scan as a valid read of no rows, not as a refused batch_size.
    bam = ox.BamFile(fixtures / "sample.bam", tags=ox.discover(0))
    assert bam.tags == []


@pytest.mark.parametrize(
    "opener, path",
    [
        (ox.BamFile, "sample.bam"),
        (ox.SamFile, "sample.sam.gz"),
        (ox.BigWigFile, "sample.bw"),
        (ox.BigBedFile, "sample.bb"),
        (ox.BedFile, "sample.bed.gz"),
        (ox.VcfFile, "sample.vcf.gz"),
        (ox.BcfFile, "sample.bcf"),
        (ox.GffFile, "sample.sorted.gff.gz"),
        (ox.GtfFile, "sample.sorted.gtf.gz"),
    ],
)
def test_a_region_past_the_contig_end_reads_the_rows_inside(fixtures, opener, path):
    """A kernel's regions give a zone past its contig's end whole, so
    each reader takes such a region and returns the rows inside the contig."""
    f = opener(fixtures / path)
    whole = f.read()
    chrom = whole.column("chrom")[0].as_py()
    want = f.with_regions(chrom).read()
    assert want.num_rows > 0
    length = dict(f.contigs).get(chrom) or 10**9
    for end in [length + 1, 10 * length, 2**62]:
        assert f.with_regions((chrom, 0, end)).read().equals(want), end


def test_a_zoom_level_takes_a_region_past_the_contig_end(fixtures):
    bw = ox.BigWigFile(fixtures / "sample.bw")
    z = bw.zoom(0)
    want = z.with_regions("chr21").read()
    assert want.num_rows > 0
    assert z.with_regions(("chr21", 0, 10 * 48_129_895)).read().equals(want)
