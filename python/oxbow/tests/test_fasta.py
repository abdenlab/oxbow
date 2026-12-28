"""FastaFile slices against pysam's faidx."""

import pyarrow as pa
import pysam
import pytest

import oxbow as ox
from oxbow import io as oxio

COMPLEMENT = str.maketrans(
    "ACGTRYKMBDHVNSWacgtrykmbdhvnsw", "TGCAYRMKVHDBNSWtgcayrmkvhdbnsw"
)


def revcomp(s):
    return s.translate(COMPLEMENT)[::-1]


@pytest.fixture(scope="module")
def fa(fixtures):
    return ox.FastaFile(fixtures / "slices.fa")


@pytest.fixture(scope="module")
def ref(fixtures):
    return pysam.FastaFile(str(fixtures / "slices.fa"))


def test_slices_match_pysam(fa, ref):
    assert fa.contigs == list(zip(ref.references, ref.lengths))
    fai = fa.metadata()["index"]
    assert list(fai) == ["chrA", "chrB"] and fai["chrA"]["length"] == 21
    for chrom, start, end in [
        ("chrA", 0, 21),
        ("chrA", 5, 15),
        ("chrB", 9, 12),
        ("chrB", 0, 25),
    ]:
        want = ref.fetch(chrom, start, end)
        assert fa.sequence((chrom, start, end)) == want
        assert fa.sequence((chrom, start, end), strand="-") == revcomp(want)
    t = fa.slices({"chrom": ["chrA"], "start": [5], "end": [15]}).read_all()
    assert t.num_rows == 1
    assert t.column_names == ["chrom", "start", "end", "sequence"]
    assert t.schema.field("sequence").type == pa.large_string()
    assert not hasattr(fa, "slice"), "one region is sequence(), many are slices()"
    assert fa.sequence("chrA:6-15") == ref.fetch("chrA", 5, 15)


def test_a_slice_past_the_contig_is_padded_with_n(fixtures, ref):
    # A slice always pads with N past either end of its contig.
    fa = ox.FastaFile(fixtures / "slices.fa")
    inside = ref.fetch("chrA", 15, 21)
    assert fa.sequence(("chrA", 15, 30)) == inside + "N" * 9
    # On the - strand, the padding past the end comes first.
    assert fa.sequence(("chrA", 15, 30), strand="-") == "N" * 9 + revcomp(inside)
    assert fa.sequence(("chrA", 30, 34)) == "NNNN"
    # oob= is gone, from the call and from the file.
    with pytest.raises(TypeError):  # oob= is wrong on purpose: checks the error
        fa.sequence(("chrA", 15, 30), oob="pad")  # pyright: ignore[reportCallIssue]
    with pytest.raises(TypeError):  # oob= is wrong on purpose: checks the error
        ox.FastaFile(fixtures / "slices.fa", oob="pad")  # pyright: ignore[reportCallIssue]


def test_records_match_pysam(fixtures):
    for name in ["slices.fa", "sample-ref.fa"]:
        with pysam.FastxFile(str(fixtures / name)) as f:
            want = [(r.name, r.comment or None, r.sequence) for r in f]
        fa = ox.FastaFile(oxio.LocalFile(fixtures / name, window=16))
        assert fa.columns == ["name", "description", "sequence"]
        t = fa.read()
        assert t.schema.field("sequence").type == pa.large_string()
        assert [
            (r["name"], r["description"], r["sequence"]) for r in t.to_pylist()
        ] == want
        assert [b.num_rows for b in fa.scan()] == [1] * len(want)
    withq = ox.FastaFile(fixtures / "slices.fa", quality_scores=True, batch_size=10)
    t = withq.read()
    assert t.column("quality_scores").null_count == t.num_rows == 2


def test_records_without_an_index(fixtures, tmp_path):
    path = tmp_path / "noindex.fa"
    path.write_text(">a desc\nACGT\nacgt\n>b\n\n>c\nNNNN\n")
    fa = ox.FastaFile(path)
    assert not fa.has_index and fa.contigs == [] and fa.metadata() == {}
    assert [
        (r["name"], r["description"], r["sequence"]) for r in fa.read().to_pylist()
    ] == [("a", "desc", "ACGTacgt"), ("b", None, ""), ("c", None, "NNNN")]
    with pytest.raises(ValueError):
        fa.sequence(("a", 0, 2))


def seqs(t):
    return t.column("sequence").to_pylist()


def test_batch_form_matches_pysam(fixtures, ref):
    fa = ox.FastaFile(fixtures / "slices.fa")
    zones = pa.table(
        {
            "chrom": ["chrA", "chrB", "chrA", "chrB"],
            "start": [0, 5, 10, 20],
            "end": [10, 15, 20, 25],
            "strand": ["+", "-", None, "-"],
            "tag": ["a", "b", "c", "d"],
        }
    )
    forward = [
        ref.fetch("chrA", 0, 10),
        ref.fetch("chrB", 5, 15),
        ref.fetch("chrA", 10, 20),
        ref.fetch("chrB", 20, 25),
    ]
    # Without orient, a strand column does nothing, and no zone column is copied.
    t = fa.slices(zones).read_all()
    assert t.column_names == ["chrom", "start", "end", "sequence"]
    assert (
        t.schema.field("sequence").type == pa.large_string()
        and not t.schema.field("sequence").nullable
    )
    assert seqs(t) == forward
    # Oriented by the strand column: `-` zones reverse complemented, `?`/null forward.
    t = fa.slices(zones, orient="strand").read_all()
    assert t.column_names == [
        "chrom",
        "start",
        "end",
        "reversed",
        "sequence",
    ]
    assert seqs(t) == [forward[0], revcomp(forward[1]), forward[2], revcomp(forward[3])]
    assert t.column("reversed").to_pylist() == [False, True, False, True]
    with pytest.raises(TypeError):  # echo= is wrong on purpose: checks the error
        fa.slices(zones, echo="*")  # pyright: ignore[reportCallIssue]


def test_batch_padding_and_streaming(fixtures, ref):
    fa = ox.FastaFile(fixtures / "slices.fa")
    q = pa.table(
        {
            "chrom": ["chrA", "chrA", "chrB", "chrA"],
            "start": [-3, 15, 0, 100],
            "end": [5, 30, 5, 110],
            "strand": ["+", "-", "+", "+"],
        }
    )
    a, b, c = (
        ref.fetch("chrA", 0, 5),
        ref.fetch("chrA", 15, 21),
        ref.fetch("chrB", 0, 5),
    )
    # Padding is placed in reference coordinates, then the zone is oriented,
    # so a - zone past the end starts with N. The zones are kept as given.
    t = fa.slices(q, orient="strand").read_all()
    assert seqs(t) == ["NNN" + a, "N" * 9 + revcomp(b), c, "N" * 10]
    assert t.column("start").to_pylist() == [-3, 15, 0, 100]
    assert t.column("end").to_pylist() == [5, 30, 5, 110]
    starts = list(range(12))
    many = {
        "chrom": ["chrA"] * 12,
        "start": starts,
        "end": [s + 10 for s in starts],
        "strand": ["-"] * 12,
    }
    batches = list(fa.slices(many, orient="strand", zones_per_batch=5))
    assert [bt.num_rows for bt in batches] == [5, 5, 2]
    assert seqs(pa.Table.from_batches(batches)) == [
        revcomp(ref.fetch("chrA", s, s + 10)) for s in starts
    ]
    assert fa.slices({"chrom": [], "start": [], "end": []}).read_all().num_rows == 0


def test_batch_errors(fixtures):
    fa = ox.FastaFile(fixtures / "slices.fa")
    with pytest.raises(ValueError):
        fa.slices({"chrom": ["nope"], "start": [0], "end": [5]}).read_all()
    with pytest.raises(ValueError):
        fa.slices({"chrom": ["chrA"], "start": [5], "end": [0]}).read_all()
    # A zone column named like an output column is not copied, so it is no
    # error.
    t = fa.slices(
        {"chrom": ["chrA"], "start": [0], "end": [5], "sequence": ["x"]}
    ).read_all()
    assert t.column_names == ["chrom", "start", "end", "sequence"]


def test_regions_are_refused_with_the_slicing_methods_named(fixtures):
    fa = ox.FastaFile(fixtures / "slices.fa")
    with pytest.raises(ValueError, match=r"sequence\(\)"):
        fa.with_regions("chrA")
