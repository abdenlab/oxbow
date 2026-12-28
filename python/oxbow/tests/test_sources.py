"""The source adapters, offline: obstore stores, fsspec's memory
filesystem, ``file://`` URLs and a local HTTP server, each against the
same reads from a path; and the adapters' own small behaviors.

Each adapter reads a region of a BAM, a tabix-indexed VCF and a bigWig
(which has no companion), pickles, and reports a missing index as absent.
The HTTP server is in ``_http.py``; it runs on ``127.0.0.1`` only.
"""

from __future__ import annotations

import functools
import gc
import io
import pickle
import shutil
import sys
import threading
import uuid
from collections.abc import Callable, Iterator
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import pytest
from _arrow import assert_same_rows
from _catalog import CASES
from _http import serve

import oxbow as ox
from oxbow import io as oxio

fsspec = pytest.importorskip("fsspec")

KNOBS = {"block_size": 4096, "merge_gap": 7, "group": 3, "window": 1 << 16}

BAM = next(c for c in CASES if c.id == "bam")
VCF = next(c for c in CASES if c.id == "vcf")
BIGWIG = next(c for c in CASES if c.id == "bigwig")
READS = [BAM, VCF, BIGWIG]
# The cases with an index beside the file.
COMPANIONS = [BAM, VCF]
SUFFIXES = {c.path: c.index_suffixes for c in READS}
# A FASTA for the multi-range reads, with its index.
MULTI_FA = "partition/multi.fa"
SUFFIXES[MULTI_FA] = (".fai",)


def _status(reader) -> str:
    """The status of the index companion, which the API does not expose."""
    return reader._facts()["companions"]["index"]


def _files(fixtures: Path, name: str, index: bool) -> Iterator[tuple[str, bytes]]:
    """The fixture ``name`` and, when ``index`` is true, its companions, as
    ``(name, bytes)``."""
    yield name, (fixtures / name).read_bytes()
    if index:
        for suffix in SUFFIXES[name]:
            yield name + suffix, (fixtures / (name + suffix)).read_bytes()


@pytest.fixture(scope="module")
def noindex(fixtures, tmp_path_factory) -> Path:
    """A directory with the data files alone, without their indexes."""
    d = tmp_path_factory.mktemp("noindex")
    for c in READS:
        shutil.copyfile(fixtures / c.path, d / c.path)
    return d


@pytest.fixture(scope="module")
def http(fixtures) -> Iterator[str]:
    """The base URL of a server over the fixtures."""
    pytest.importorskip("aiohttp")
    with serve(fixtures) as url:
        yield url


@pytest.fixture(scope="module")
def http_noindex(noindex) -> Iterator[str]:
    """The base URL of a server over the files without their indexes."""
    pytest.importorskip("aiohttp")
    with serve(noindex) as url:
        yield url


@pytest.fixture
def memory_dir() -> Iterator[str]:
    """A directory of fsspec's memory filesystem for one test, removed
    afterward: the filesystem is shared by the whole process."""
    fs = fsspec.filesystem("memory")
    d = f"/oxbow-test-{uuid.uuid4().hex}"
    yield d
    if fs.exists(d):
        fs.rm(d, recursive=True)


@dataclass
class Adapter:
    """One way to reach the fixtures.

    ``open(name, index, knobs)`` gives the source of the fixture ``name``,
    with its companions beside it when ``index`` is true. With ``knobs``,
    the source is an adapter with those settings; without, it is in the
    form a user would pass, such as a URL.
    """

    open: Callable[[str, bool, dict | None], Any]
    pickles: bool = True
    # Whether ``open`` can give a source with other settings.
    knobs: bool = True
    # The cases whose file this adapter's source answers with buffers of the
    # wrong length, so that opening it raises ValueError.
    refuses: frozenset[str] = frozenset()

    def refused(self, fixtures: Path, case) -> bool:
        """Whether opening ``case`` must raise, and does."""
        if case.id not in self.refuses:
            return False
        with pytest.raises(ValueError, match="read_ranges returned"):
            case.make(fixtures, source=self.open(case.path, True, None))
        return True


def _local(fixtures, noindex, request) -> Adapter:
    def open(name, index, knobs):
        path = (fixtures if index else noindex) / name
        return oxio.LocalFile(path, **knobs) if knobs else path

    return Adapter(open)


def _file_url(fixtures, noindex, request) -> Adapter:
    # A file:// URL takes the default settings: there is no way to pass any.
    def open(name, index, knobs):
        return "file://" + str((fixtures if index else noindex) / name)

    return Adapter(open, knobs=False)


def _obstore_local(fixtures, noindex, request) -> Adapter:
    store = pytest.importorskip("obstore.store")
    stores = {
        True: store.LocalStore(str(fixtures)),
        False: store.LocalStore(str(noindex)),
    }

    def open(name, index, knobs: dict[str, int] | None):
        settings: dict[str, int] = knobs or {}
        return oxio.ObstoreFile(stores[index], name, **settings)

    return Adapter(open)


def _obstore_memory(fixtures, noindex, request) -> Adapter:
    store = pytest.importorskip("obstore.store")
    import obstore

    memory = store.MemoryStore()

    def open(name, index, knobs: dict[str, int] | None):
        prefix = "with" if index else "without"
        for n, data in _files(fixtures, name, index):
            obstore.put(memory, f"{prefix}/{n}", data)
        settings: dict[str, int] = knobs or {}
        return oxio.ObstoreFile(memory, f"{prefix}/{name}", **settings)

    # obstore's MemoryStore does not pickle (O7).
    return Adapter(open, pickles=False)


def _memory(fixtures, noindex, request, *, pair: bool) -> Adapter:
    fs = fsspec.filesystem("memory")
    d = request.getfixturevalue("memory_dir")

    def open(name, index, knobs):
        prefix = f"{d}/{'with' if index else 'without'}"
        for n, data in _files(fixtures, name, index):
            fs.pipe(f"{prefix}/{n}", data)
        if knobs:
            return oxio.FsspecFile(fs, f"{prefix}/{name}", **knobs)
        return (fs, f"{prefix}/{name}") if pair else f"memory://{prefix}/{name}"

    return Adapter(open)


def _http(mode: str):
    def make(fixtures, noindex, request) -> Adapter:
        base = {
            True: request.getfixturevalue("http"),
            False: request.getfixturevalue("http_noindex"),
        }

        def open(name, index, knobs):
            url = f"{base[index]}/{mode}/{name}"
            return oxio.FsspecFile(url, **knobs) if knobs else url

        # A server that ignores Range answers every request with the whole
        # file. Opening a BAM or VCF asks for a range from byte 0 past the
        # end of the file, so the whole file is the right answer; a bigWig's
        # opening asks for its first 64 bytes, and gets too many.
        refuses = frozenset({"bigwig"}) if mode == "ignore-range" else frozenset()
        return Adapter(open, refuses=refuses)

    return make


ADAPTERS = {
    "local": _local,
    "file-url": _file_url,
    "obstore-local": _obstore_local,
    "obstore-memory": _obstore_memory,
    "memory-url": functools.partial(_memory, pair=False),
    "memory-pair": functools.partial(_memory, pair=True),
    "http-ok": _http("ok"),
    "http-ignore-range": _http("ignore-range"),
}


@pytest.fixture(params=list(ADAPTERS))
def adapter(request, fixtures, noindex) -> Adapter:
    return ADAPTERS[request.param](fixtures, noindex, request)


def _region(reader, case):
    return reader.with_regions(case.region).read()


# Every adapter


@pytest.mark.parametrize("case", READS, ids=[c.id for c in READS])
def test_a_region_reads_as_from_the_path(fixtures, adapter, case):
    if adapter.refused(fixtures, case):
        return
    reader = case.make(fixtures, source=adapter.open(case.path, True, None))
    assert reader.has_index
    assert_same_rows(_region(reader, case), _region(case.make(fixtures), case))


@pytest.mark.parametrize("case", READS, ids=[c.id for c in READS])
def test_a_pickled_reader_reads_the_region_again(fixtures, adapter, case):
    if adapter.refused(fixtures, case):
        return
    reader = case.make(fixtures, source=adapter.open(case.path, True, None))
    if not adapter.pickles:
        # obstore's MemoryStore is not picklable, so a reader over it cannot
        # go to another process (O7): obstore's limit, not oxbow's.
        with pytest.raises(TypeError, match="MemoryStore"):
            pickle.dumps(reader)
        return
    copy = pickle.loads(pickle.dumps(reader))
    assert copy.has_index == reader.has_index
    assert _region(copy, case).equals(_region(reader, case))


@pytest.mark.parametrize("case", COMPANIONS, ids=[c.id for c in COMPANIONS])
def test_a_missing_companion_is_absent(fixtures, adapter, case):
    reader = case.make(fixtures, source=adapter.open(case.path, False, None))
    assert not reader.has_index
    assert _status(reader) == "absent"


@pytest.mark.parametrize("case", COMPANIONS, ids=[c.id for c in COMPANIONS])
def test_the_index_source_keeps_the_adapter_settings(fixtures, adapter, case):
    # The companion found beside the file is read with the file's
    # settings, as at() makes it.
    reader = case.make(fixtures, source=adapter.open(case.path, True, KNOBS))
    source, index = reader._source, reader._index
    assert index is not None and type(index) is type(source)
    assert index._settings() == source._settings()
    if adapter.knobs:
        assert index._settings() == KNOBS


def _all_settings(reader) -> list[dict]:
    """The settings of the reader's source, its index and every companion
    it found."""
    sources = [reader._source, reader._index, *reader._companions.values()]
    return [s._settings() for s in sources if s is not None]


@pytest.mark.parametrize("case", COMPANIONS, ids=[c.id for c in COMPANIONS])
@pytest.mark.parametrize(
    "adapter",
    # A file:// URL takes no settings, and a MemoryStore does not pickle.
    [a for a in ADAPTERS if a not in ("file-url", "obstore-memory")],
    indirect=True,
)
def test_a_pickled_reader_keeps_the_adapter_settings(fixtures, adapter, case):
    # The copy's source, index and companions keep
    # the settings they were opened with, not the defaults.
    assert adapter.pickles and adapter.knobs
    reader = case.make(fixtures, source=adapter.open(case.path, True, KNOBS))
    assert reader._index is not None
    copy = pickle.loads(pickle.dumps(reader))
    assert copy._index is not None
    settings = _all_settings(copy)
    assert len(settings) == len(_all_settings(reader)) >= 2
    assert all(s == KNOBS for s in settings), settings


def test_a_pickled_cram_reference_keeps_its_settings(fixtures):
    cram_dir = fixtures / "cram"
    cram = ox.CramFile(
        oxio.LocalFile(cram_dir / "reads.cram", **KNOBS),
        reference=oxio.LocalFile(cram_dir / "ref.fa", **KNOBS),
    )
    copy = pickle.loads(pickle.dumps(cram))
    assert copy._reference is not None and copy._reference._index is not None
    assert _all_settings(copy) and all(s == KNOBS for s in _all_settings(copy))
    reference = _all_settings(copy._reference)
    assert len(reference) >= 2 and all(s == KNOBS for s in reference), reference
    assert_same_rows(copy.read(), cram.read())


@pytest.fixture
def range_counts(monkeypatch) -> Callable[[Any], list[int]]:
    """Count the ranges of each ``read_ranges`` call of a source's class:
    ``count(source)`` starts counting and returns the list it fills."""

    def count(source) -> list[int]:
        counts: list[int] = []
        cls = type(source)
        original = cls.read_ranges

        def read_ranges(self, ranges):
            counts.append(len(ranges))
            return original(self, ranges)

        monkeypatch.setattr(cls, "read_ranges", read_ranges)
        return counts

    return count


# Windows over contigs of MULTI_FA, far enough apart that each is its own
# range when merge_gap is 0.
WINDOWS = {
    "chrom": ["s8", "s8", "s10", "s49", "s52", "s0"],
    "start": [0, 4000, 100, 2000, 4600, 10],
    "end": [50, 4100, 200, 2100, 4708, 60],
}


@pytest.mark.parametrize(
    "adapter",
    # The adapters that take settings; merge_gap must be 0 here.
    [a for a in ADAPTERS if a != "file-url"],
    indirect=True,
)
def test_a_multi_range_read_is_as_from_the_path(fixtures, adapter, range_counts):
    # The data reads of the other tests ask for one range per call. A bbi
    # file's metadata and a FASTA's slices ask for several, so they check
    # that an adapter returns one buffer per range, in order.
    knobs = {**KNOBS, "merge_gap": 0}
    if BIGWIG.id in adapter.refuses:
        # A server that ignores Range gives the whole file for each
        # range, which the length check refuses.
        with pytest.raises(ValueError, match="read_ranges returned"):
            ox.BigWigFile(adapter.open("sample.bw", True, knobs))
        return
    bw = ox.BigWigFile(adapter.open("sample.bw", True, knobs))
    counts = range_counts(bw._source)
    assert bw.metadata() == ox.BigWigFile(fixtures / "sample.bw").metadata()
    fa = ox.FastaFile(adapter.open(MULTI_FA, True, knobs))
    slices = fa.slices(WINDOWS).read_all()
    assert_same_rows(
        slices,
        ox.FastaFile(fixtures / MULTI_FA).slices(WINDOWS).read_all(),
    )
    assert max(counts) > 1, counts


# obstore


def test_obstore_reads_ranges_in_order():
    store = pytest.importorskip("obstore.store")
    import obstore

    memory = store.MemoryStore()
    obstore.put(memory, "x", b"0123456789")
    source = oxio.ObstoreFile(memory, "x")
    got = source.read_ranges([(2, 5), (8, 10), (0, 1)])
    assert [bytes(b) for b in got] == [b"234", b"89", b"0"]


@pytest.mark.parametrize("adapter", ["obstore-local", "obstore-memory"])
def test_obstore_returns_its_own_buffers(fixtures, noindex, request, adapter):
    # The adapter hands obstore's Bytes to the reader without a copy.
    pytest.importorskip("obstore")
    source = ADAPTERS[adapter](fixtures, noindex, request).open(
        "sample.bam", True, None
    )
    got = source.read_ranges([(0, 4), (10, 20)])
    assert [type(b).__name__ for b in got] == ["Bytes", "Bytes"]
    assert [len(memoryview(b)) for b in got] == [4, 10]


def test_obstore_missing_files_are_not_found(fixtures):
    store = pytest.importorskip("obstore.store")
    local = store.LocalStore(str(fixtures))
    with pytest.raises(FileNotFoundError):
        ox.BamFile(
            oxio.ObstoreFile(local, "sample.bam"),
            index=oxio.ObstoreFile(local, "nope.bam.bai"),
        )
    missing = oxio.ObstoreFile(local, "nope.bam")
    assert missing.size is None
    with pytest.raises(FileNotFoundError):
        ox.BamFile(missing)


def test_obstore_describe_names_the_path(fixtures):
    store = pytest.importorskip("obstore.store")
    source = oxio.ObstoreFile(store.LocalStore(str(fixtures)), "sample.bam")
    assert source.describe().endswith("/sample.bam")
    assert source.size == (fixtures / "sample.bam").stat().st_size
    assert source.url() is None
    assert source.read_ranges([]) == []


# file:// URLs


def test_a_file_url_is_a_local_file(fixtures):
    path = fixtures / "sample.bam"
    bam = ox.BamFile("file://" + str(path))
    assert type(bam._source) is oxio.LocalFile
    assert bam._source.url() == str(path)


@pytest.mark.parametrize("form", ["as_uri", "localhost", "LOCALHOST"])
def test_a_file_url_is_decoded(fixtures, tmp_path, form):
    d = tmp_path / "with space%"
    d.mkdir()
    for name, data in _files(fixtures, "sample.bam", True):
        (d / name).write_bytes(data)
    path = d / "sample.bam"
    url = path.as_uri() if form == "as_uri" else f"file://{form}" + str(path)
    bam = ox.BamFile(url)
    # The index is found beside the decoded path, and the URL handed to the
    # engines is the plain path.
    assert bam._source.url() == str(path.resolve())
    assert_same_rows(_region(bam, BAM), _region(ox.BamFile(path), BAM))


def test_a_file_url_with_a_percent_escape_is_decoded(fixtures, tmp_path):
    (tmp_path / "a b.bam").write_bytes((fixtures / "sample.bam").read_bytes())
    source = oxio.as_source("file://" + str(tmp_path) + "/a%20b.bam")
    assert type(source) is oxio.LocalFile
    assert source.path == tmp_path / "a b.bam"


@pytest.mark.parametrize("host", ["otherhost", "example.com:80", "user@localhost"])
def test_a_file_url_with_another_host_is_refused(host):
    url = f"file://{host}/x.bam"
    with pytest.raises(ValueError, match="only local files") as info:
        oxio.as_source(url)
    assert repr(url) in str(info.value)
    with pytest.raises(ValueError, match="only local files"):
        ox.BamFile(url)


@pytest.mark.parametrize("char", ["\t", "\r", "\n"])
@pytest.mark.parametrize("where", ["host", "path"])
def test_a_file_url_with_a_tab_or_line_break_is_refused(char, where):
    # urlsplit drops these characters, so the host it reports would not
    # match the text of the URL. A tab inside "localhost" once passed the
    # host check and gave a relative path cut from the host.
    url = (
        f"file://loc{char}alhost/etc/x.bam"
        if where == "host"
        else f"file:///a{char}b.bam"
    )
    with pytest.raises(ValueError, match="tab or line break"):
        oxio.as_source(url)


def test_a_file_url_with_an_encoded_tab_is_decoded(tmp_path):
    source = oxio.as_source("file://" + str(tmp_path) + "/a%09b.bam")
    assert type(source) is oxio.LocalFile
    assert source.path == tmp_path / "a\tb.bam"


@pytest.mark.parametrize(
    "tail", ["a?1.bam", "a#1.bam", "a.bam?", "a.bam#", "a.bam?x=1#y"]
)
def test_a_file_url_with_a_query_or_fragment_is_refused(tmp_path, tail):
    # a URL's path ends at '?' or '#', so the file a?1.bam would be read
    # as a. The error says how to write these characters instead.
    (tmp_path / "a").write_bytes(b"")
    url = "file://" + str(tmp_path) + "/" + tail
    with pytest.raises(ValueError, match=r"%3F and %23") as info:
        oxio.as_source(url)
    assert repr(url) in str(info.value)
    with pytest.raises(ValueError, match=r"%3F and %23"):
        ox.BamFile(url)


@pytest.mark.parametrize(
    ("name", "escaped"), [("a?1.bam", "a%3F1.bam"), ("a#1.bam", "a%231.bam")]
)
def test_a_file_url_with_an_encoded_query_or_fragment_is_decoded(
    fixtures, tmp_path, name, escaped
):
    (tmp_path / name).write_bytes((fixtures / "sample.bam").read_bytes())
    source = oxio.as_source("file://" + str(tmp_path) + "/" + escaped)
    assert type(source) is oxio.LocalFile
    assert source.path == tmp_path / name
    assert_same_rows(
        ox.BamFile(source).read(), ox.BamFile(fixtures / "sample.bam").read()
    )


@pytest.mark.parametrize(
    ("name", "escaped"), [("a?b.bam", "a%3Fb.bam"), ("c#d.bam", "c%23d.bam")]
)
@pytest.mark.filterwarnings("error::UserWarning")
def test_a_local_name_with_a_query_or_fragment_character_finds_its_index(
    fixtures, tmp_path, name, escaped
):
    # A local file's name is a path, so its index is found beside it with
    # the '?' or '#' kept: a?b.bam.bai, not a.bai?b.bam. Without the index a
    # region read warns that it reads the whole file.
    (tmp_path / name).write_bytes((fixtures / "sample.bam").read_bytes())
    (tmp_path / (name + ".bai")).write_bytes((fixtures / "sample.bam.bai").read_bytes())
    region = "chr1:1-20000"
    expected = ox.BamFile(fixtures / "sample.bam").with_regions(region).read()
    for given in (str(tmp_path / name), "file://" + str(tmp_path) + "/" + escaped):
        got = ox.BamFile(given).with_regions(region).read()
        assert_same_rows(got, expected)


@pytest.mark.parametrize("scheme", ["FILE", "File", "fILe"])
def test_a_file_url_scheme_is_matched_in_any_case(fixtures, scheme):
    # RFC 3986 schemes are case-insensitive. FILE:/// once went to fsspec.
    path = fixtures / "sample.bam"
    source = oxio.as_source(f"{scheme}://" + str(path))
    assert type(source) is oxio.LocalFile
    assert source.url() == str(path)


def test_a_file_url_without_an_authority_is_decoded(fixtures, tmp_path):
    # file:/abs/path (RFC 8089, no "//") was taken as the relative path
    # "file:/abs/path". It is now decoded as any file URL.
    (tmp_path / "a b.bam").write_bytes((fixtures / "sample.bam").read_bytes())
    source = oxio.as_source("file:" + str(tmp_path) + "/a%20b.bam")
    assert type(source) is oxio.LocalFile
    assert source.path == tmp_path / "a b.bam"
    assert_same_rows(
        ox.BamFile(source).read(), ox.BamFile(fixtures / "sample.bam").read()
    )
    with pytest.raises(ValueError, match=r"%3F and %23"):
        oxio.as_source("file:" + str(tmp_path) + "/a?b.bam")


def test_a_relative_file_url_is_decoded(fixtures, tmp_path, monkeypatch):
    # a string whose scheme is file goes through the same decoding, so
    # file:relative names the relative path "relative".
    (tmp_path / "a b.bam").write_bytes((fixtures / "sample.bam").read_bytes())
    monkeypatch.chdir(tmp_path)
    source = oxio.as_source("file:a%20b.bam")
    assert type(source) is oxio.LocalFile
    assert source.path == Path("a b.bam")
    assert ox.BamFile("file:a%20b.bam").read().num_rows > 0


@pytest.mark.parametrize("url", ["file:", "file://", "file://localhost"])
def test_a_file_url_without_a_path_is_refused(url):
    with pytest.raises(ValueError, match="names no file"):
        oxio.as_source(url)


def test_a_path_like_a_url_is_still_a_path(fixtures):
    # Only a scheme of file is decoded; a Windows drive letter is a scheme
    # to urlsplit, and a path with brackets makes urlsplit raise.
    assert type(oxio.as_source("C:/x/sample.bam")) is oxio.LocalFile
    assert type(oxio.as_source("//[x/sample.bam")) is oxio.LocalFile
    assert type(oxio.as_source("files:/x.bam")) is oxio.LocalFile


# HTTP


def test_http_a_named_index_that_is_404_is_not_found(http):
    with pytest.raises(FileNotFoundError):
        ox.BamFile(f"{http}/ok/sample.bam", index=f"{http}/ok/nope.bam.bai")


def test_http_a_short_answer_is_reported(http):
    with pytest.raises(ValueError, match="read_ranges returned") as info:
        ox.BamFile(f"{http}/short/sample.bam")
    # The range asked for, not the range clipped to the end of the file.
    assert "65536" in str(info.value)


def test_http_a_short_answer_on_a_whole_bigwig_read_is_reported(http, fixtures):
    # fsspec has no cap on calls, so before the length check and
    # the core's guard this read could ask again without end. The
    # file is opened over a full server, then read over the short one.
    bw = ox.BigWigFile(f"{http}/ok/partition/multi.bw")
    source = bw._source
    assert isinstance(source, oxio.FsspecFile)
    source.path = source.path.replace("/ok/", "/short/")
    with pytest.raises(ValueError, match="read_ranges returned"):
        bw.read()


def test_http_a_long_answer_is_reported(http):
    # fsspec gives the whole file for each range when the server answers
    # 200 to a Range request. A region read happens to work (see
    # test_a_region_reads_as_from_the_path); a whole read does not.
    with pytest.raises(ValueError, match="read_ranges returned"):
        ox.BamFile(f"{http}/ignore-range/sample.bam").read()


# Adapter units


def test_source_defaults():
    s = oxio.Source()
    assert s.size is None
    assert s.name() is None
    assert s.url() is None
    assert s.describe() == "Source"
    for call in [lambda: s.read_ranges([(0, 1)]), s.read_all, lambda: s.at("x")]:
        with pytest.raises(NotImplementedError):
            call()


class _NoSeekToEnd(io.BytesIO):
    """A file object that cannot seek to its end."""

    def seek(self, offset, whence=0):
        if whence == 2:
            raise io.UnsupportedOperation("seek")
        return super().seek(offset, whence)


def test_file_like_size_and_describe():
    f = oxio.FileLike(_NoSeekToEnd(b"abc"))
    assert f.size is None
    # A file object with no name is described by its repr.
    assert f.describe() == repr(f.f)
    assert f.read_all() == b"abc"
    assert oxio.FileLike(io.BytesIO(b"abc")).size == 3


class _RawShort(io.RawIOBase):
    """A seekable raw stream over bytes whose ``readinto`` gives at most
    1000 bytes per call, as a raw stream may before the end of the file."""

    def __init__(self, data: bytes):
        self.data = data
        self.pos = 0

    def readable(self):
        return True

    def seekable(self):
        return True

    def readinto(self, b):
        n = min(len(b), 1000, max(len(self.data) - self.pos, 0))
        b[:n] = self.data[self.pos : self.pos + n]
        self.pos += n
        return n

    def seek(self, offset, whence=0):
        base = {0: 0, 1: self.pos, 2: len(self.data)}[whence]
        self.pos = base + offset
        return self.pos

    def tell(self):
        return self.pos


FASTQ = next(c for c in CASES if c.id == "fastq")


@pytest.mark.parametrize("wrap", ["file-like", "opener"])
@pytest.mark.parametrize("case", [BAM, VCF, FASTQ], ids=["bam", "vcf", "fastq"])
def test_a_raw_stream_with_short_reads_reads_as_from_the_path(fixtures, wrap, case):
    # A read(n) that returns fewer than n bytes before the end of
    # the file is read again until the range is full.
    data = (fixtures / case.path).read_bytes()
    if wrap == "file-like":
        source = oxio.FileLike(_RawShort(data))
    else:
        source = oxio.Opener(lambda: _RawShort(data))
    assert source.read_ranges([(0, 2500), (len(data) - 10, len(data) + 5)]) == [
        data[:2500],
        data[-10:],
    ]
    assert source.read_all() == data
    if case.indexed:
        index = fixtures / (case.path + case.index_suffixes[0])
        reader = case.make(fixtures, source=source, index=index)
        got = reader.with_regions(case.region).read()
        assert_same_rows(got, case.make(fixtures).with_regions(case.region).read())
    else:
        assert_same_rows(
            case.make(fixtures, source=source).read(), case.make(fixtures).read()
        )


class _NonBlocking(io.BytesIO):
    """A file object whose ``read`` returns None, as a non-blocking stream
    with no data ready does."""

    def read(self, size=-1, /):  # pyright: ignore[reportIncompatibleMethodOverride]
        return None


@pytest.mark.parametrize("wrap", ["file-like", "opener"])
def test_a_read_that_returns_none_is_refused(wrap):
    if wrap == "file-like":
        source = oxio.FileLike(_NonBlocking(b"abc"))  # pyright: ignore[reportArgumentType]
    else:
        source = oxio.Opener(lambda: _NonBlocking(b"abc"))  # pyright: ignore[reportArgumentType]
    for call in (lambda: source.read_ranges([(0, 2)]), source.read_all):
        with pytest.raises(ValueError, match="returned None"):
            call()


def test_fsspec_file_from_a_url_alone(memory_dir):
    fs = fsspec.filesystem("memory")
    fs.pipe(f"{memory_dir}/x", b"0123456789")
    f = oxio.FsspecFile(f"memory://{memory_dir}/x")
    assert f.path == f"{memory_dir}/x"
    assert f.read_ranges([(2, 4), (8, 10)]) == [b"23", b"89"]
    assert f.read_ranges([]) == []
    assert f.size == 10
    assert f.describe() == f.url() == f"memory://{memory_dir}/x"


class _StubFs:
    """The part of an fsspec filesystem that ``FsspecFile`` calls. It is no
    ``AbstractFileSystem``, so each use has a type ignore."""

    def __init__(self, parts):
        self.parts = parts

    def cat_ranges(self, paths, starts, ends):
        return self.parts

    def size(self, path):
        raise OSError("no size")


def test_fsspec_file_raises_an_exception_returned_for_a_range():
    error = ConnectionResetError("range 2 failed")
    f = oxio.FsspecFile(_StubFs([b"ab", error]), "x")  # pyright: ignore[reportArgumentType]
    with pytest.raises(ConnectionResetError) as info:
        f.read_ranges([(0, 2), (2, 4)])
    assert info.value is error


def test_fsspec_file_size_is_none_when_the_filesystem_fails():
    source = oxio.FsspecFile(_StubFs([]), "x")  # pyright: ignore[reportArgumentType]
    assert source.size is None


def test_opener_refusals():
    # The refusal of a function that is not callable is in the next test.
    path = oxio.Opener(lambda: "x.bam")  # pyright: ignore[reportArgumentType]
    with pytest.raises(TypeError, match="returned a path"):
        path.read_all()
    other = oxio.Opener(lambda: 5)  # pyright: ignore[reportArgumentType]
    with pytest.raises(TypeError, match="returned int, not a binary file object"):
        other.read_all()


def test_opener_size_and_describe():
    def no_seek_to_end():
        return _NoSeekToEnd(b"abc")

    source = oxio.Opener(no_seek_to_end)
    assert source.size is None
    assert source.describe() == "opener no_seek_to_end"
    assert oxio.Opener(lambda: io.BytesIO(b"abc")).size == 3


@pytest.mark.parametrize(
    ("make", "message"),
    [
        (
            lambda: oxio.Opener(b"x"),  # pyright: ignore[reportArgumentType]
            "an opener is a function, not bytes",
        ),
        (lambda: oxio.LocalFile(5), "int"),  # pyright: ignore[reportArgumentType]
        # Python refuses these before __init__ runs.
        (lambda: oxio.Opener(), "missing 1 required"),  # pyright: ignore[reportCallIssue]
        (
            lambda: oxio.Opener(lambda: io.BytesIO(), 1),  # pyright: ignore[reportCallIssue]
            "positional argument",
        ),
    ],
    ids=["opener", "local-file", "opener-no-args", "opener-extra-arg"],
)
def test_a_refused_adapter_is_dropped_quietly(monkeypatch, make, message):
    unraisable = []
    monkeypatch.setattr(sys, "unraisablehook", unraisable.append)
    with pytest.raises(TypeError, match=message):
        make()
    gc.collect()
    assert [repr(u.exc_value) for u in unraisable] == []


class _BadClose(io.BytesIO):
    def close(self):
        super().close()
        raise OSError("close failed")


def test_opener_close_goes_on_after_a_failure():
    opened: list[io.BytesIO] = []

    def fn():
        f = _BadClose(b"abc") if not opened else io.BytesIO(b"abc")
        opened.append(f)
        return f

    source = oxio.Opener(fn)
    assert source.read_all() == b"abc"
    # A second thread opens a second handle.
    thread = threading.Thread(target=source.read_all)
    thread.start()
    thread.join()
    assert len(opened) == 2
    source.close()
    assert all(f.closed for f in opened)
    # The source opens again after a close.
    assert source.read_ranges([(1, 2)]) == [b"b"]


def test_range_function_has_no_read_all():
    source = oxio.RangeFunction(lambda s, e: b"", size=0)
    with pytest.raises(TypeError, match="pass the index explicitly"):
        source.read_all()
    assert oxio.as_source(_WithReadAll()).read_all() == b"all"


def test_as_source_forms(fixtures):
    # No request is made until a read, so the host need not exist.
    remote = oxio.as_source("https://example.invalid/x.bam")
    assert type(remote) is oxio.FsspecFile and remote.path.endswith("/x.bam")
    local = oxio.as_source("file://" + str(fixtures / "sample.bam"))
    assert type(local) is oxio.LocalFile and local.path == fixtures / "sample.bam"
    with pytest.raises(TypeError, match="not a source: object"):
        oxio.as_source(object())  # pyright: ignore[reportArgumentType]
    with pytest.raises(TypeError, match="Opener"):
        oxio.as_source(lambda: None)  # pyright: ignore[reportArgumentType]


class _OnlyRanges:
    def read_ranges(self, ranges):
        return [b"" for _ in ranges]


class _WithReadAll(_OnlyRanges):
    def read_all(self):
        return b"all"


def test_a_duck_source_without_read_all_asks_for_the_index():
    source = oxio.as_source(_OnlyRanges())
    with pytest.raises(TypeError, match="pass the index explicitly"):
        source.read_all()
    assert oxio.as_source(_WithReadAll()).read_all() == b"all"
