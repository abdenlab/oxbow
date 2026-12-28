"""CramFile against the BAM it was written from (fixtures/cram, made by
scripts/make-cram-fixtures.py with htslib)."""

import re

import pytest
from _alignments import merged_cigar
from _arrow import assert_same_rows, pylist

import oxbow as ox
from oxbow import io as oxio

VARIANTS = [
    "reads.cram",
    "reads-3.1.cram",
    "reads-embed.cram",
    "reads-noref.cram",
    "reads-lossy.cram",
    "reads-multislice.cram",
]
REGIONS = [None, ("c1", 10_000, 12_000), "s7", ox.unplaced()]


@pytest.fixture(scope="module")
def cram_dir(fixtures):
    return fixtures / "cram"


def without_nm(tags):
    # htslib drops NM when it can recompute it; noodles does not recompute.
    # CRAM stores the read group as its own field, and noodles puts RG after
    # the other tags, so the order is not compared.
    return sorted((k, v) for k, v in tags if k != "NM")


@pytest.mark.parametrize("name", VARIANTS)
def test_cram_matches_its_bam(cram_dir, name):
    bam = ox.BamFile(cram_dir / "reads.bam").with_tags(False, undeclared=True)
    cram = ox.CramFile(cram_dir / name, reference=cram_dir / "ref.fa").with_tags(
        False, undeclared=True
    )
    assert cram.contigs == bam.contigs
    for region in REGIONS:
        b, c = bam.with_regions(region).read(), cram.with_regions(region).read()
        assert b.num_rows == c.num_rows > 0, region
        for col in b.column_names:
            if col in ("cigar", "tags_other", "name"):
                continue
            assert b.column(col).to_pylist() == c.column(col).to_pylist(), (region, col)
        assert [merged_cigar(x) for x in b.column("cigar").to_pylist()] == c.column(
            "cigar"
        ).to_pylist(), region
        assert [without_nm(x) for x in b.column("tags_other").to_pylist()] == [
            without_nm(x) for x in c.column("tags_other").to_pylist()
        ], region
        bn, cn = pylist(b.column("name")), pylist(c.column("name"))
        if name == "reads-lossy.cram":
            # A dropped name comes back generated: the record's counter.
            # htslib drops the names of pairs, so the whole file has some.
            assert any(x != y for x, y in zip(bn, cn)) or region != ()
            assert all(x == y or re.fullmatch(r"\d+", y) for x, y in zip(bn, cn))
        else:
            assert bn == cn, region


def test_a_region_reads_only_its_windows_of_the_reference(cram_dir):
    class Counting(oxio.LocalFile):
        read = 0

        def read_ranges(self, ranges):
            Counting.read += sum(e - s for s, e in ranges)
            return super().read_ranges(ranges)

    ref = Counting(cram_dir / "ref.fa")
    cram = ox.CramFile(
        cram_dir / "reads.cram", reference=ref, reference_index=cram_dir / "ref.fa.fai"
    )
    assert cram.with_regions(("c1", 10_000, 12_000)).read().num_rows > 0
    assert 0 < Counting.read < (cram_dir / "ref.fa").stat().st_size / 4


def test_a_reference_without_its_index_names_reference_index(cram_dir):
    # The message names the reference and the argument, not
    # FastaFile.slices, which the user did not call.
    cram = ox.CramFile(
        cram_dir / "reads.cram", reference=cram_dir / "ref.fa", reference_index=False
    )
    with pytest.raises(ValueError, match="ref.fa has no .fai index in use") as e:
        cram.read()
    assert "reference_index=" in str(e.value)
    assert "slices" not in str(e.value)


def test_a_missing_reference_names_the_contig(cram_dir):
    cram = ox.CramFile(cram_dir / "reads.cram")
    with pytest.raises(Exception, match='"c2"'):
        cram.with_regions(("c2", 0, 20_000)).read()
    # A file that stores its reference reads without one.
    assert (
        ox.CramFile(cram_dir / "reads-embed.cram").read().num_rows
        == ox.BamFile(cram_dir / "reads.bam").read().num_rows
    )


def test_discovery_and_derived_handles(cram_dir):
    cram = ox.CramFile(cram_dir / "reads.cram", reference=cram_dir / "ref.fa")
    found = {d["name"]: d for d in cram.discover_tags()}
    assert found["AS"]["type"] == "int" and found["RG"]["type"] == "string"
    narrow = cram.with_tags([("AS", "i")])
    t = narrow.with_regions(("c2", 0, 20_000)).read(columns=["start", "tags"])
    assert t.column_names == ["start", "tags"] and t.num_rows > 0


def test_without_an_index(cram_dir, tmp_path):
    import shutil

    path = tmp_path / "alone.cram"
    shutil.copy(cram_dir / "reads.cram", path)
    alone = ox.CramFile(path, reference=cram_dir / "ref.fa")
    assert not alone.has_index
    assert alone.read().num_rows == ox.BamFile(cram_dir / "reads.bam").read().num_rows
    # A region without the index raises at the call, not the read.
    for region in [
        ("c1", 0, 1000),
        "c1",
        [("c1", 0, 10)],
        [("c1", 0, 10), ("c1", 20, 30)],
        ox.union(("c1", 0, 10), ("c1", 20, 30)),
    ]:
        with pytest.raises(ValueError, match=r"alone\.cram has no CRAM index"):
            alone.with_regions(region)
    # A malformed region is still a TypeError first.
    with pytest.raises(TypeError):
        alone.with_regions(("c1", "0", "10"))  # pyright: ignore[reportArgumentType] -- wrong on purpose: checks the error
    bam = ox.BamFile(cram_dir / "reads.bam")
    unplaced = alone.with_regions(ox.unplaced()).read()
    assert unplaced.num_rows == bam.with_regions(ox.unplaced()).read().num_rows > 0
    assert alone.with_regions(None).read().num_rows == bam.read().num_rows
    # Discovery declares its regions without with_regions, so it still reads
    # the start of a file without its index.
    found = ox.CramFile(path, reference=cram_dir / "ref.fa", tags=ox.discover(5))
    assert found.schema.field("tags").type.num_fields > 0


def test_a_bgzipped_reference(cram_dir, tmp_path):
    import shutil

    plain = ox.FastaFile(cram_dir / "ref.fa")
    gz = ox.FastaFile(cram_dir / "ref.fa.gz")
    for name, length in plain.contigs:
        for s, e in [(0, length), (length // 3, length // 2)]:
            region = (name, s, e)
            assert gz.sequence(region) == plain.sequence(region), region
    cram = ox.CramFile(cram_dir / "reads.cram", reference=cram_dir / "ref.fa.gz")
    assert_same_rows(
        cram.with_regions(("c1", 10_000, 12_000)).read(),
        ox.CramFile(cram_dir / "reads.cram", reference=cram_dir / "ref.fa")
        .with_regions(("c1", 10_000, 12_000))
        .read(),
    )
    # Without its .gzi a bgzipped FASTA cannot be sliced, and says so.
    for f in ["ref.fa.gz", "ref.fa.gz.fai"]:
        shutil.copy(cram_dir / f, tmp_path / f)
    with pytest.raises(ValueError, match="gzi"):
        ox.FastaFile(tmp_path / "ref.fa.gz").sequence(("c1", 0, 10))
    # The message names the file, so that a CRAM's reference is found.
    expected = re.escape(f"{tmp_path / 'ref.fa.gz'} is bgzipped") + ".*pass gzi="
    with pytest.raises(ValueError, match=expected):
        ox.FastaFile(tmp_path / "ref.fa.gz").slices(
            {"chrom": ["c1"], "start": [0], "end": [10]}
        )
    with pytest.raises(ValueError, match=expected):
        ox.CramFile(cram_dir / "reads.cram", reference=tmp_path / "ref.fa.gz").read()


def test_an_unsorted_file(cram_dir):
    # Shuffled reads (SO:unsorted), no index: read whole, they are the BAM's.
    cram = ox.CramFile(
        cram_dir / "reads-unsorted.cram", reference=cram_dir / "ref.fa"
    ).with_tags(False, undeclared=True)
    assert not cram.has_index
    bam = ox.BamFile(cram_dir / "reads.bam").with_tags(False, undeclared=True).read()
    c = cram.read()
    key = lambda r: (r["name"], r["flags"])
    drop = ("cigar", "tags_other")
    b_rows = sorted(
        ({k: v for k, v in r.items() if k not in drop} for r in bam.to_pylist()),
        key=key,
    )
    c_rows = sorted(
        ({k: v for k, v in r.items() if k not in drop} for r in c.to_pylist()), key=key
    )
    assert b_rows == c_rows


def test_an_unindexed_file_fetches_only_its_windows(cram_dir):
    class Counting(oxio.LocalFile):
        read = 0

        def read_ranges(self, ranges):
            out = super().read_ranges(ranges)
            Counting.read += sum(len(b) for b in out)
            return out

    ref = Counting(cram_dir / "ref.fa")
    cram = ox.CramFile(
        cram_dir / "reads-unsorted.cram",
        reference=ref,
        reference_index=cram_dir / "ref.fa.fai",
    )
    assert cram.read().num_rows == ox.BamFile(cram_dir / "reads.bam").read().num_rows
    # The fixture's windows cover most of this small reference, so the
    # point here is that the windows are fetched once, in one batch: no more
    # than the file (and the 64 bytes that tell its encoding at open).
    assert 0 < Counting.read <= (cram_dir / "ref.fa").stat().st_size + 64


def test_decoding_states_the_decoder_facts(cram_dir):
    d = ox.CramFile(cram_dir / "reads.cram", reference=cram_dir / "ref.fa").decoding
    decoder = d["decoder"]
    assert isinstance(decoder, str) and decoder.startswith("noodles-cram ")
    assert (d["names"], d["md_nm"], d["cigar"], d["unmapped_mapping_quality"]) == (
        "generated",
        "as stored",
        "M",
        0,
    )


@pytest.mark.parametrize("regions", [None, ["c1", "c2"]], ids=["whole", "union"])
@pytest.mark.parametrize("limit", [None, 0], ids=["no-limit", "limit-0"])
def test_scan_fetches_no_reference_until_a_batch_is_read(cram_dir, limit, regions):
    class Counting(oxio.LocalFile):
        calls = 0

        def read_ranges(self, ranges):
            Counting.calls += 1
            return super().read_ranges(ranges)

    ref = Counting(cram_dir / "ref.fa")
    cram = ox.CramFile(
        cram_dir / "reads.cram", reference=ref, reference_index=cram_dir / "ref.fa.fai"
    )
    # Opening may read the reference's header; count from here.
    Counting.calls = 0
    reader = cram.with_regions(regions).scan(columns=["start"], limit=limit)
    assert reader.schema.names == ["start"]
    assert Counting.calls == 0
    with pytest.raises(ValueError, match="nope"):
        cram.scan(columns=["nope"], limit=limit)


def test_limit_counts_across_contigs(cram_dir):
    cram = ox.CramFile(cram_dir / "reads.cram", reference=cram_dir / "ref.fa")
    whole = cram.read()
    first = cram.with_regions(cram.contigs[0][0]).read().num_rows
    n = first + 2
    assert_same_rows(cram.read(limit=n), whole.slice(0, n))


def test_limit_counts_across_the_contigs_of_a_union(cram_dir):
    cram = ox.CramFile(cram_dir / "reads.cram", reference=cram_dir / "ref.fa")
    items = ["c1:10001-12000", "c2:1-5000"]
    whole = cram.with_regions(items).read()
    first = cram.with_regions(items[0]).read().num_rows
    n = first + 2
    assert 0 < first < n < whole.num_rows
    assert_same_rows(cram.with_regions(items).read(limit=n), whole.slice(0, n))


def test_a_union_fetches_the_reference_once_per_contig(cram_dir):
    class Counting(oxio.LocalFile):
        calls = 0

        def read_ranges(self, ranges):
            Counting.calls += 1
            return super().read_ranges(ranges)

    ref = Counting(cram_dir / "ref.fa")
    cram = ox.CramFile(
        cram_dir / "reads.cram", reference=ref, reference_index=cram_dir / "ref.fa.fai"
    )
    bam = ox.BamFile(cram_dir / "reads.bam")
    # Five intervals on two contigs, two of them overlapping.
    items = [
        "c1:10001-10500",
        "c2:1-3000",
        "c1:10301-11000",
        "c1:20001-21000",
        "c2:15001-16000",
    ]
    Counting.calls = 0
    got = cram.with_regions(items).read(columns=["name", "chrom", "start"])
    assert Counting.calls == 2
    want = bam.with_regions(items).read(columns=["name", "chrom", "start"])
    assert want.num_rows > 0
    assert got.to_pylist() == want.to_pylist()


def test_alignment_classes_are_siblings(cram_dir):
    bam = ox.BamFile(cram_dir / "reads.bam")
    cram = ox.CramFile(cram_dir / "reads.cram", reference=cram_dir / "ref.fa")
    assert not isinstance(cram, ox.BamFile)
    # A CRAI counts no reads.
    assert cram.has_index and cram.unplaced is None
    assert not hasattr(cram, "unmapped_count")
    assert type(cram.with_tags([("NM", "i")])) is ox.CramFile

    def contigs(f):
        return [(sq["SN"], sq["LN"]) for sq in f.metadata()["header"]["SQ"]]

    assert contigs(cram) == contigs(bam)


def test_conversions_read_through_the_cram_scan(cram_dir):
    """CRAM makes no partitions: the conversions read the whole declaration
    in one piece, through the scan that fetches the reference."""
    pl = pytest.importorskip("polars")
    cram = ox.CramFile(cram_dir / "reads.cram", reference=cram_dir / "ref.fa")
    whole = cram.read()
    eager = pl.from_arrow(whole)
    assert isinstance(eager, pl.DataFrame)
    assert cram.to_polars().equals(eager)
    assert cram.to_polars(threads=1).equals(eager)
    is_c1 = pl.col("chrom") == "c1"
    c1 = cram.to_polars(lazy=True).filter(is_c1).collect()
    assert c1.height > 0 and c1.equals(eager.filter(is_c1))
    region = cram.with_regions(("c1", 10_000, 12_000))
    assert region.to_polars().equals(pl.from_arrow(region.read()))
    for call in [
        lambda: cram.num_partitions,
        lambda: cram.with_partitions(2),
        lambda: cram.partition(0),
    ]:
        with pytest.raises(NotImplementedError, match="reference"):
            call()
    pytest.importorskip("dask.dataframe")
    import pandas.testing

    ddf = cram.to_dask()
    assert ddf.npartitions == 1
    # Each Dask partition's index starts at 0; the comparison is of rows.
    pandas.testing.assert_frame_equal(
        ddf.compute().reset_index(drop=True), cram.to_pandas()
    )


def test_decoding_is_a_new_dict_each_time(cram_dir):
    # Changing the dict that one call gives leaves the next alone.
    f = ox.CramFile(cram_dir / "reads.cram", reference=cram_dir / "ref.fa")
    d = f.decoding
    assert list(d) == [
        "decoder",
        "names",
        "md_nm",
        "cigar",
        "unmapped_mapping_quality",
    ]
    d["cigar"] = "changed"
    assert f.decoding["cigar"] == "M"


@pytest.mark.parametrize(
    "make",
    [
        lambda fx: ox.BamFile(fx / "sample.bam"),
        lambda fx: ox.CramFile(fx / "cram" / "reads.cram"),
    ],
    ids=["bam", "cram"],
)
@pytest.mark.parametrize(
    "limit, error, pattern",
    [
        (-1, ValueError, "^limit must be at least 0, not -1$"),
        (True, TypeError, "^limit must be an int, not bool$"),
        ("3", TypeError, "^limit must be an int, not str$"),
        (1.5, TypeError, "^limit must be an int, not float$"),
    ],
    ids=["negative", "bool", "str", "float"],
)
def test_scan_checks_limit_at_the_call(fixtures, make, limit, error, pattern):
    # CramFile.scan checks limit at the call, as DataSource.scan does.
    f = make(fixtures)
    with pytest.raises(error, match=pattern):
        f.scan(limit=limit)


def test_a_reference_shorter_than_the_reads_is_refused(cram_dir, tmp_path):
    """A FASTA slice past its contig is padded with N, which a CRAM
    decoder must not read as bases: a window past the reference's contig is
    refused instead."""
    import shutil

    ref = tmp_path / "short.fa"
    shutil.copy(cram_dir / "ref.fa", ref)
    fai = (cram_dir / "ref.fa.fai").read_text().replace("c1\t30000\t", "c1\t100\t", 1)
    (tmp_path / "short.fa.fai").write_text(fai)
    cram = ox.CramFile(cram_dir / "reads.cram", reference=ref)
    with pytest.raises(
        ValueError, match=r"window c1:.* is outside the contig of length 100"
    ):
        cram.with_regions(("c1", 10_000, 12_000)).read()
