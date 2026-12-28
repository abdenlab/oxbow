"""A lazy Polars filter on chrom, start and end gives the same rows as the
same filter applied to ``read()``, for every positional format, with and
without an index, in both coordinate conventions."""

import pytest

pl = pytest.importorskip("polars")

# After the skip, on purpose: the rest needs polars.
import gzip  # noqa: I001

import oxbow as ox
from _catalog import CASES, copy_without_index

# Each predicate is built from a case's region (c, s, e) and the start and
# end (rs, re) of the longest record in it, as ``read()`` reports them. The
# record bounds put the predicate's edges exactly on a record, in the
# coordinates of the output.
PREDICATES = {
    "chrom": lambda c, s, e, rs, re: pl.col("chrom") == c,
    "start": lambda c, s, e, rs, re: pl.col("start") < e,
    "end": lambda c, s, e, rs, re: pl.col("end") > s,
    "window": lambda c, s, e, rs, re: (
        (pl.col("chrom") == c) & (pl.col("start") < e) & (pl.col("end") > s)
    ),
    "at-start": lambda c, s, e, rs, re: (
        (pl.col("chrom") == c) & (pl.col("start") == rs)
    ),
    "closed": lambda c, s, e, rs, re: (
        (pl.col("chrom") == c) & (pl.col("start") <= rs) & (pl.col("end") >= re)
    ),
    "absent": lambda c, s, e, rs, re: pl.col("chrom") == "not-a-contig",
}


def _setups():
    """(setup id, case, without its index) for every positional case, and a
    copy without its index where the case has an index file beside it."""
    for case in CASES:
        if not case.positional:
            continue
        yield case.id, case, False
        if case.indexed and case.index_suffixes:
            yield f"{case.id}-noindex", case, True


def _params():
    for setup_id, case, noindex in _setups():
        for coords in ("01", "11"):
            for pred in PREDICATES:
                yield pytest.param(
                    case, noindex, coords, pred, id=f"{setup_id}-{coords}-{pred}"
                )


def sorted_rows(df):
    """``df`` with categoricals as strings, in a canonical row order: by its
    scalar columns, then by a hash of the whole row, which covers the nested
    columns that Polars cannot sort by."""
    df = df.with_columns(pl.col(pl.Categorical, pl.Enum).cast(pl.String))
    keys = [name for name, dtype in df.schema.items() if not dtype.is_nested()]
    df = df.with_columns(_hash=df.hash_rows())
    return df.sort([*keys, "_hash"], nulls_last=True).drop("_hash")


def assert_lazy_equals_eager(reader, predicate, whole=None):
    if whole is None:
        whole = pl.from_arrow(reader.read())
    eager = whole.filter(predicate)
    lazy = reader.to_polars(lazy=True).filter(predicate).collect()
    assert lazy.columns == eager.columns
    assert sorted_rows(lazy).equals(sorted_rows(eager)), (
        f"lazy {lazy.height} rows, eager {eager.height}"
    )
    return eager


@pytest.mark.parametrize("case, noindex, coords, pred", list(_params()))
def test_lazy_filter_equals_eager_filter(
    fixtures, tmp_path, case, noindex, coords, pred
):
    source = copy_without_index(fixtures, tmp_path, case) if noindex else None
    reader = case.make(fixtures, source=source, coords=coords, **case.keyed)
    whole = pl.from_arrow(reader.read())
    window = whole.filter(PREDICATES["window"](*case.region, None, None))
    longest = window.row((window["end"] - window["start"]).arg_max(), named=True)
    predicate = PREDICATES[pred](*case.region, longest["start"], longest["end"])
    eager = assert_lazy_equals_eager(reader, predicate, whole)
    assert (eager.height == 0) == (pred == "absent")


# Windows on the structural variants and reference blocks of sv-43 and sv-45,
# whose ends come from SVLEN, INFO END or FORMAT LEN.
SV_WINDOWS = {
    "dup": ("chrA", 5, 8),
    "block": ("chrA", 4375, 4376),
    "del": ("chrA", 2, 3),
}


def _sv_params():
    for name in ("sv-43", "sv-45"):
        for noindex in (False, True):
            for window in SV_WINDOWS:
                setup = f"{name}-noindex" if noindex else name
                yield pytest.param(name, noindex, window, id=f"{setup}-{window}")


@pytest.mark.parametrize("name, noindex, window", list(_sv_params()))
def test_structural_variants(fixtures, tmp_path, name, noindex, window):
    path = fixtures / f"{name}.vcf.gz"
    if noindex:
        path = tmp_path / path.name
        path.write_bytes((fixtures / f"{name}.vcf.gz").read_bytes())
    reader = ox.VcfFile(path, info_fields=True)
    chrom, start, end = SV_WINDOWS[window]
    predicate = (
        (pl.col("chrom") == chrom) & (pl.col("start") < end) & (pl.col("end") > start)
    )
    assert assert_lazy_equals_eager(reader, predicate).height > 0


def test_a_contig_missing_from_the_header(fixtures, tmp_path):
    """A VCF without an index whose header has no ##contig lines."""
    text = gzip.decompress((fixtures / "sv-43.vcf.gz").read_bytes()).decode()
    path = tmp_path / "nocontig.vcf"
    path.write_text(
        "".join(
            line
            for line in text.splitlines(keepends=True)
            if not line.startswith("##contig")
        )
    )
    reader = ox.VcfFile(path, info_fields=True)
    eager = assert_lazy_equals_eager(reader, pl.col("chrom") == "chrA")
    assert eager.height == 8


@pytest.mark.parametrize("case_id", ["multi-vcf", "multi-bcf"])
@pytest.mark.parametrize("coords", ["01", "11"])
def test_records_that_end_past_their_contig_length(fixtures, case_id, coords):
    """Records on c3 end past the length its header gives; a bound on end
    past that length still keeps them."""
    case = next(c for c in CASES if c.id == case_id)
    reader = case.make(fixtures, coords=coords)
    length = dict(reader.contigs)["c3"]
    predicate = (pl.col("chrom") == "c3") & (pl.col("end") > length)
    assert assert_lazy_equals_eager(reader, predicate).height > 0


# Formats that store each record's contig as an ID into a dictionary in the
# file (docs/python-api.md §5, "Contigs that the file does not list").
DICTIONARY_FORMATS = {"bam", "cram", "bcf", "bigwig", "bigbed"}


def _complete_params():
    for case in CASES:
        if not case.positional:
            continue
        fmt = case.id.removeprefix("multi-").removesuffix("-noindex")
        fmt = {"bw": "bigwig", "bb": "bigbed"}.get(fmt, fmt)
        yield pytest.param(case, fmt, False, id=case.id)
        if case.index_suffixes and case.indexed:
            yield pytest.param(case, fmt, True, id=f"{case.id}-index-removed")


@pytest.mark.parametrize(("case", "fmt", "remove_index"), list(_complete_params()))
def test_contig_list_is_complete_only_from_a_dictionary_or_an_index(
    fixtures, tmp_path, case, fmt, remove_index
):
    """A text header is not trusted: SAM and VCF without an index count as
    incomplete, even though their headers list contigs."""
    if remove_index:
        reader = case.make(
            fixtures, source=copy_without_index(fixtures, tmp_path, case)
        )
    else:
        reader = case.make(fixtures)
    expected = fmt in DICTIONARY_FORMATS or (case.indexed and not remove_index)
    assert reader._core.contigs_complete() is expected


@pytest.mark.parametrize("case_id", ["bam-noindex", "vcf", "bed"])
def test_a_filter_on_a_file_without_an_index_gives_no_warning(
    fixtures, tmp_path, case_id
):
    """The bounds of a lazy filter read the whole file of a reader without an
    index, without the warning that a region declared with ``with_regions``
    gives."""
    import warnings

    case = next(c for c in CASES if c.id == case_id)
    if case.indexed:
        reader = case.make(
            fixtures, source=copy_without_index(fixtures, tmp_path, case)
        )
    else:
        reader = case.make(fixtures)
    assert not reader.has_index
    chrom = case.region[0]
    whole = pl.from_arrow(reader.read())
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        eager = assert_lazy_equals_eager(reader, pl.col("chrom") == chrom, whole)
    assert eager.height > 0
    with pytest.warns(UserWarning, match="no index"):
        reader.with_regions(chrom)
