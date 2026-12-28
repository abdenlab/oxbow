"""Pickling data sources: a data source pickles with its opening's
snapshot and opens again from it without fetching; copies made by the
with_* methods do not open the file again."""

import functools
import inspect
import io
import pickle
import shutil

import pytest
from _catalog import CASES, ids, select

import oxbow as ox
import oxbow.io as oxio


def _vcf(contig: str) -> bytes:
    """A small plain-text VCF whose one contig is named ``contig``."""
    return (
        "##fileformat=VCFv4.3\n"
        f"##contig=<ID={contig},length=1000>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        f"{contig}\t10\t.\tA\tC\t.\tPASS\t.\n"
    ).encode()


def test_two_files_of_one_size_keep_their_own_headers():
    a, b = _vcf("chrA"), _vcf("chrB")
    assert len(a) == len(b)
    fa, fb = ox.VcfFile(a), ox.VcfFile(b)
    ra, rb = pickle.loads(pickle.dumps(fa)), pickle.loads(pickle.dumps(fb))
    assert ra.contigs == fa.contigs == [("chrA", 1000)]
    assert rb.contigs == fb.contigs == [("chrB", 1000)]
    assert rb.read().column("chrom").to_pylist() == ["chrB"]
    # A copy keeps its own header too.
    assert fb.with_info_fields("*").contigs == [("chrB", 1000)]


class Counting(oxio.LocalFile):
    """A local file that counts the bytes read through it."""

    read = 0

    def read_ranges(self, ranges):
        out = super().read_ranges(ranges)
        Counting.read += sum(len(b) for b in out)
        return out


@pytest.mark.parametrize(
    "make",
    [
        lambda fx: ox.BamFile(Counting(fx / "sample.bam"), index=fx / "sample.bam.bai"),
        lambda fx: ox.BamFile(
            oxio.Opener(lambda: open(fx / "sample.bam", "rb")),  # noqa: SIM115
            index=fx / "sample.bam.bai",
        ),
        lambda fx: ox.BamFile(
            (fx / "sample.bam").read_bytes(), index=fx / "sample.bam.bai"
        ),
        lambda fx: ox.VcfFile(fx / "sample.vcf.gz", info_fields=True).with_samples("*"),
        lambda fx: ox.BigWigFile(fx / "sample.bw"),
        lambda fx: ox.GffFile(fx / "sample.sorted.gff.gz", attributes=True),
        lambda fx: ox.FastaFile(fx / "slices.fa"),
    ],
    ids=["local", "opener", "bytes", "vcf", "bigwig", "gff", "fasta"],
)
def test_a_pickled_source_reads_the_same_records(fixtures, make):
    f = make(fixtures)
    if isinstance(f.source, oxio.Opener):
        pytest.importorskip("cloudpickle")
        import cloudpickle as pickler
    else:
        pickler = pickle
    copy = pickle.loads(pickler.dumps(f))
    assert copy._facts() == f._facts()
    assert copy.has_index == f.has_index
    assert copy.read().equals(f.read())


def test_discovered_reader_pickles_without_discovering(fixtures, monkeypatch):
    """A reader made with ox.discover(n) keeps the keys it found, so a
    pickled copy has the same declaration and reads no records to find it."""
    bam = ox.BamFile(fixtures / "sample.bam", tags=ox.discover(10))
    assert isinstance(bam._options["tags"], list)
    data = pickle.dumps(bam)
    monkeypatch.setattr(
        ox.BamFile, "_discover", lambda *a: pytest.fail("discovered again")
    )
    copy = pickle.loads(data)
    assert copy.schema == bam.schema
    assert copy.tags == bam.tags


def test_batch_size_survives_pickling(fixtures):
    bam = ox.BamFile(fixtures / "sample.bam", batch_size=7)
    copy = pickle.loads(pickle.dumps(bam))
    assert copy.batch_size == 7
    part = pickle.loads(pickle.dumps(bam.with_partitions(2).partition(0)))
    assert part.batch_size == 7


def test_unpickling_fetches_nothing(fixtures):
    bam = ox.BamFile(
        Counting(fixtures / "sample.bam"), index=fixtures / "sample.bam.bai"
    )
    data = pickle.dumps(bam)
    Counting.read = 0
    copy = pickle.loads(data)
    assert Counting.read == 0
    assert copy.contigs == bam.contigs and Counting.read == 0


def test_declarations_do_not_open_the_file_again(fixtures, monkeypatch):
    calls = []
    original = oxio._open

    def counting(*args, **kwargs):
        calls.append(args[0])
        return original(*args, **kwargs)

    monkeypatch.setattr(oxio, "_open", counting)
    bam = ox.BamFile(fixtures / "sample.bam")
    vcf = ox.VcfFile(fixtures / "sample.vcf.gz")
    gff = ox.GffFile(fixtures / "sample.sorted.gff.gz")
    assert calls == ["bam", "vcf", "gff"]
    bam.with_tags([("NM", "i")]).with_regions("chr1").with_partitions(2).partition(0)
    vcf.with_samples("*").with_info_fields("*")
    gff.with_attributes(["gene_name"])
    assert calls == ["bam", "vcf", "gff"]


def test_a_changed_file_is_refused(fixtures, tmp_path):
    path = tmp_path / "x.bam"
    shutil.copy(fixtures / "sample.bam", path)
    shutil.copy(fixtures / "sample.bam.bai", tmp_path / "x.bam.bai")
    data = pickle.dumps(ox.BamFile(path))
    with open(path, "ab") as f:
        f.write(b"\0" * 10)
    copy = pickle.loads(data)
    with pytest.raises(ValueError, match="has changed"):
        copy.read()


def test_a_changed_file_is_refused_by_polars(fixtures, tmp_path):
    # The size check's error is raised, not taken as a table that
    # cannot scan the whole file.
    pytest.importorskip("polars")
    path = tmp_path / "x.bam"
    shutil.copy(fixtures / "sample.bam", path)
    shutil.copy(fixtures / "sample.bam.bai", tmp_path / "x.bam.bai")
    data = pickle.dumps(ox.BamFile(path))
    with open(path, "ab") as f:
        f.write(b"\0" * 10)
    copy = pickle.loads(data)
    with pytest.raises(ValueError, match="has changed"):
        copy.to_polars(lazy=True, threads=1).collect()


def test_in_memory_sources_pickle_with_their_bytes():
    plain = _vcf("chrA")
    for f in [ox.VcfFile(plain), ox.VcfFile(io.BytesIO(plain))]:
        assert pickle.loads(pickle.dumps(f)).read().equals(f.read())


def test_the_catalog_has_every_format_class(fixtures):
    """Every DataSource subclass that oxbow exports has a catalog case, or is
    BbiZoom, so the pickling tests over the catalog (here and in
    test_invariants.py) cover every format class. A new class without a
    case fails this test."""
    exported = {
        obj
        for name in ox.__all__
        if inspect.isclass(obj := getattr(ox, name))
        and issubclass(obj, ox.DataSource)
        and obj is not ox.DataSource
    }
    covered = {type(c.make(fixtures)) for c in CASES} | {ox.BbiZoom}
    assert covered == exported


# A file without an index warns when it reads regions; bam-noindex is the
# same file as bam.
REGIONS = select(regions=True, indexed=True)


@pytest.mark.parametrize("case", REGIONS, ids=ids(REGIONS))
def test_a_reader_with_regions_pickles(fixtures, case):
    chrom, start, end = case.region
    mid = (start + end) // 2
    reader = case.make(fixtures).with_regions([(chrom, start, end), (chrom, mid, None)])
    copy = pickle.loads(pickle.dumps(reader))
    assert copy.regions == reader.regions
    assert copy.read().equals(reader.read())


KNOBS = {"block_size": 4096, "merge_gap": 7, "group": 3, "window": 1 << 16}


def _ten_bytes(start: int, end: int) -> bytes:
    """A range function that pickles by name: the bytes of b"0123456789"."""
    return b"0123456789"[start:end]


def _adapters(fixtures, tmp_path):
    path = fixtures / "slices.fa"
    yield "local", oxio.LocalFile(path, **KNOBS), pickle
    yield "bytes", oxio.Bytes(b"0123456789", **KNOBS), pickle
    yield "file-like", oxio.FileLike(io.BytesIO(b"0123456789"), **KNOBS), pickle
    # functools.partial of a builtin pickles under the standard pickler.
    opener = functools.partial(open, path, "rb")
    yield "opener", oxio.Opener(opener, **KNOBS), pickle
    try:
        import cloudpickle
    except ImportError:
        pass
    else:
        lam = oxio.Opener(lambda: open(path, "rb"), **KNOBS)  # noqa: SIM115
        yield "opener-lambda", lam, cloudpickle
    fsspec = pytest.importorskip("fsspec")
    yield (
        "fsspec",
        oxio.FsspecFile(fsspec.filesystem("file"), str(path), **KNOBS),
        pickle,
    )
    store = pytest.importorskip("obstore.store")
    local = store.LocalStore(str(fixtures))
    yield "obstore", oxio.ObstoreFile(local, "slices.fa", **KNOBS), pickle
    yield "range-function", oxio.RangeFunction(_ten_bytes, size=10, **KNOBS), pickle


def test_an_adapter_keeps_its_settings_when_pickled(fixtures, tmp_path):
    names = []
    for name, source, pickler in _adapters(fixtures, tmp_path):
        names.append(name)
        copy = pickle.loads(pickler.dumps(source))
        assert type(copy) is type(source), name
        assert copy._settings() == source._settings() == KNOBS, name
        assert copy.size == source.size, name
        assert copy.read_ranges([(2, 5)]) == source.read_ranges([(2, 5)]), name
    assert len(names) >= 8
