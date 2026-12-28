"""BamFile against pysam on the fixtures."""

import pyarrow as pa
import pysam
import pytest
from _arrow import assert_same_rows, pylist, struct_type

import oxbow as ox
from oxbow import io as oxio

REGION = ("chr1", 10_000, 11_000)


def cigar_string(ops):
    return "".join(f"{c['len']}{c['op']}" for c in ops) if ops else None


@pytest.fixture(scope="module")
def bam(fixtures):
    return ox.BamFile(fixtures / "sample.bam")


@pytest.fixture(scope="module")
def expected(fixtures):
    with pysam.AlignmentFile(str(fixtures / "sample.bam")) as f:
        return [
            (
                r.query_name,
                r.reference_start,
                r.flag,
                r.mapping_quality,
                r.cigarstring,
                r.query_sequence,
            )
            for r in f.fetch(*REGION)
        ]


def test_region_matches_pysam(bam, expected):
    t = bam.with_regions(REGION).read()
    assert t.num_rows == len(expected) > 0
    got = [
        (
            r["name"],
            r["start"],
            r["flags"],
            r["mapping_quality"],
            cigar_string(r["cigar"]),
            r["sequence"],
        )
        for r in t.to_pylist()
    ]
    assert got == expected


def test_scan_streams_batches(bam):
    n = bam.with_regions(REGION).read().num_rows
    reader = bam.with_regions(REGION).scan(batch_size=1)
    assert isinstance(reader, pa.RecordBatchReader)
    batches = list(reader)
    assert len(batches) == n >= 2
    assert all(b.num_rows == 1 for b in batches)


def test_arrow_c_stream(bam):
    reader = pa.RecordBatchReader.from_stream(bam.with_regions(REGION).scan())
    assert reader.schema == bam.schema
    assert reader.read_all() == bam.with_regions(REGION).read()


def test_region_strings(bam):
    assert (
        bam.with_regions("chr1:10001-11000").read() == bam.with_regions(REGION).read()
    )
    whole = bam.with_regions("chr1").read()
    assert whole.num_rows >= bam.with_regions(REGION).read().num_rows
    assert (
        bam.with_regions("chr1:10001").read()
        == bam.with_regions(("chr1", 10_000, dict(bam.contigs)["chr1"])).read()
    )
    with pytest.raises(ValueError):
        bam.with_regions("chrNope:1-10").read()
    with pytest.raises(ValueError):
        bam.with_regions(("chrNope", 0, 10)).read()


def test_projection(fixtures, bam):
    # A file declares its columns; a scan selects some, in its order.
    assert "name" in bam.columns and "start" in bam.columns
    t = bam.with_regions(REGION).read(columns=["start", "name"])
    assert t.column_names == ["start", "name"]
    assert t == bam.with_regions(REGION).read().select(["start", "name"])
    assert bam.with_regions(REGION).read(columns=["end"]) == bam.with_regions(
        REGION
    ).read().select(["end"])
    with pytest.raises(ValueError):
        bam.with_regions(REGION).read(columns=["name", "name"])
    with pytest.raises(ValueError):
        bam.with_regions(REGION).read(columns=["nope"])


def test_declared_tags(fixtures, bam):
    tagged = ox.BamFile(fixtures / "sample.bam").with_tags(
        [("NM", "i")], undeclared=True
    )
    t = tagged.with_regions(REGION).read()
    assert [f.name for f in struct_type(t.schema, "tags")] == ["NM"]
    with pysam.AlignmentFile(str(fixtures / "sample.bam")) as f:
        nm = [r.get_tag("NM") if r.has_tag("NM") else None for r in f.fetch(*REGION)]
    assert [x["NM"] for x in t.column("tags").to_pylist()] == nm
    assert all("NM" not in dict(m) for m in pylist(t.column("tags_other")))
    assert bam.with_tags([("NM", "i")]).with_regions(REGION).read().column(
        "tags"
    ) == t.column("tags")
    # [] declares a tags struct with no fields. undeclared is False unless
    # given, whatever the source had.
    assert tagged.with_tags([]).schema.field("tags").type.num_fields == 0
    assert "tags_other" not in tagged.with_tags([]).columns
    assert "tags_other" in tagged.with_tags([], undeclared=True).columns
    # By default, the tags are discovered.
    found = [d["name"] for d in bam.discover_tags()]
    assert [f.name for f in bam.with_tags().schema.field("tags").type] == found
    assert bam.with_tags().columns == bam.with_tags(ox.discover(1024)).columns
    with pytest.raises(ValueError, match="undeclared="):
        # wrong on purpose: checks the error
        ox.BamFile(fixtures / "sample.bam", tags="*")  # pyright: ignore[reportArgumentType]


def test_header(bam, fixtures):
    with pysam.AlignmentFile(str(fixtures / "sample.bam")) as f:
        # pysam's stubs leave out AlignmentFile.text, which pysam has.
        text = f.text  # pyright: ignore[reportAttributeAccessIssue]
        assert bam.header.strip().splitlines() == text.strip().splitlines()
        assert bam.contigs == list(zip(f.references, f.lengths))
    d = bam.metadata()["header"]
    assert [(sq["SN"], sq["LN"]) for sq in d["SQ"]] == bam.contigs
    assert isinstance(d.get("HD", {}), dict)


ALIGNMENT_FIXTURES = [
    "sample.bam",
    "sample.sam.gz",
    "long-cigar.bam",
    "partition/multi.bam",
    "cram/reads.bam",
    "cram/reads.cram",
    "cram/reads-3.1.cram",
    "cram/reads-embed.cram",
    "cram/reads-lossy.cram",
    "cram/reads-multislice.cram",
    "cram/reads-noref.cram",
    "cram/reads-unsorted.cram",
]


def _rstripped(header):
    """pysam drops a value's trailing spaces; the core keeps them."""
    return {
        k: (
            {f: v.rstrip() if isinstance(v, str) else v for f, v in lines.items()}
            if isinstance(lines, dict)
            else [
                {f: v.rstrip() if isinstance(v, str) else v for f, v in line.items()}
                if isinstance(line, dict)
                else line
                for line in lines
            ]
        )
        for k, lines in header.items()
    }


@pytest.mark.parametrize("name", ALIGNMENT_FIXTURES)
def test_header_dict_matches_pysam(fixtures, name):
    path = fixtures / name
    if name.endswith(".cram"):
        reader = ox.CramFile(path, index=False)
    elif name.endswith(".sam.gz"):
        reader = ox.SamFile(path)
    else:
        reader = ox.BamFile(path, index=False)
    with pysam.AlignmentFile(str(path), check_sq=False) as f:
        expected = f.header.to_dict()
    assert _rstripped(reader.metadata()["header"]) == _rstripped(expected)


def test_header_dict_takes_sq_from_the_binary_references(tmp_path):
    # A BAM whose header text has no @SQ lines still lists its references.
    header = pysam.AlignmentHeader.from_references(
        ["c1", "c2"],
        [10, 20],
        text="@HD\tVN:1.6\n@CO\tone\ttwo\n",
        add_sq_text=False,
    )
    path = tmp_path / "nosq.bam"
    with pysam.AlignmentFile(str(path), "wb", header=header):
        pass
    reader = ox.BamFile(path, index=False)
    assert "@SQ" not in reader.header
    assert reader.metadata()["header"] == {
        "HD": {"VN": "1.6"},
        "SQ": [{"SN": "c1", "LN": 10}, {"SN": "c2", "LN": 20}],
        "CO": ["one\ttwo"],
    }
    with pysam.AlignmentFile(str(path)) as f:
        assert reader.metadata()["header"] == f.header.to_dict()


def test_sources_agree(bam, fixtures):
    path = fixtures / "sample.bam"
    want = bam.with_regions(REGION).read()
    data = path.read_bytes()
    index = (fixtures / "sample.bam.bai").read_bytes()
    assert ox.BamFile(data, index).with_regions(REGION).read() == want
    with open(path, "rb") as f:
        assert ox.BamFile(f, index).with_regions(REGION).read() == want
    tuned = oxio.LocalFile(path, block_size=64 * 1024, merge_gap=1 << 20)
    assert ox.BamFile(tuned, index).with_regions(REGION).read() == want
    assert (
        ox.BamFile(oxio.RangeFunction(lambda s, e: data[s:e]), index)
        .with_regions(REGION)
        .read()
        == want
    )
    alone = ox.BamFile(data)  # no index beside a bytes object
    assert not alone.has_index
    # Declared regions are read from the whole file, with a warning.
    with pytest.warns(UserWarning, match="no index"):
        declared = alone.with_regions(REGION)
    assert declared.read().to_pylist() == want.to_pylist()


def test_fsspec_source(bam, fixtures):
    fsspec = pytest.importorskip("fsspec")
    path = fixtures / "sample.bam"
    want = bam.with_regions(REGION).read()
    fs = fsspec.filesystem("file")
    assert (
        ox.BamFile(oxio.FsspecFile(fs, str(path))).with_regions(REGION).read() == want
    )
    assert ox.BamFile((fs, str(path))).with_regions(REGION).read() == want


def test_whole_file_and_unplaced(bam, fixtures):
    with pysam.AlignmentFile(str(fixtures / "sample.bam")) as f:
        every = [
            (r.query_name, r.flag, r.reference_id, r.reference_start)
            for r in f.fetch(until_eof=True)
        ]
        unplaced = [(r.query_name, r.flag) for r in f.fetch("*")]
        unmapped_in_index = f.nocoordinate
    t = bam.read()
    assert [(r["name"], r["flags"], r["chrom"], r["start"]) for r in t.to_pylist()] == [
        (n, fl, None if tid < 0 else bam.contigs[tid][0], None if tid < 0 else s)
        for n, fl, tid, s in every
    ]
    small = ox.BamFile(
        oxio.LocalFile(fixtures / "sample.bam", window=5000), batch_size=100
    )
    assert small.read() == t
    assert all(b.num_rows <= 100 for b in small.scan())
    u = bam.with_regions(ox.unplaced()).read()
    assert [(r["name"], r["flags"]) for r in u.to_pylist()] == unplaced
    assert bam.unplaced == unmapped_in_index


def test_without_an_index(fixtures, bam, tmp_path):
    import shutil

    path = tmp_path / "noindex.bam"
    shutil.copy(fixtures / "sample.bam", path)
    alone = ox.BamFile(path)
    assert not alone.has_index and alone.unplaced is None
    assert alone.read() == bam.read()
    with pytest.warns(UserWarning, match="no index"):
        declared = alone.with_regions(REGION)
    assert declared.read().to_pylist() == bam.with_regions(REGION).read().to_pylist()
    # The unplaced records need the index, which says where they start.
    with pytest.raises(ValueError):
        alone.with_regions(ox.unplaced()).read()


def test_limit(fixtures):
    bam = ox.BamFile(fixtures / "cram" / "reads.bam")
    whole = bam.read()
    assert_same_rows(bam.read(limit=7), whole.slice(0, 7))
    assert bam.read(limit=0).num_rows == 0
    assert_same_rows(bam.read(limit=whole.num_rows + 5), whole)
    chrom = bam.contigs[0][0]
    assert_same_rows(
        bam.with_regions(chrom).read(limit=3),
        bam.with_regions(chrom).read().slice(0, 3),
    )
    # A batch never holds more than the limit.
    assert all(b.num_rows <= 3 for b in bam.scan(limit=3))


def test_tags_property_is_common_form_for_native_codes(fixtures):
    """Tags declared by SAM type code read back in the common form, and the
    builder given that form makes the same column."""
    bam = ox.BamFile(
        fixtures / "sample.bam", tags=[("XT", "A"), ("NM", "c"), ("ML", "B:C")]
    )
    assert bam.tags == [
        {"name": "XT", "type": "string", "list": False},
        {"name": "NM", "type": "int", "list": False},
        {"name": "ML", "type": "int", "list": True},
    ]
    assert bam.with_tags(bam.tags).schema == bam.schema
