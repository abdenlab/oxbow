"""Byte sources: how a data source reads the bytes of its file.

Every source adapter has one job, ``read_ranges(ranges)``, which returns
the bytes of each ``(start, end)`` range of the file, in order. A data
source's constructor wraps what it is given with :func:`as_source`, which
picks the adapter with its default settings:

* a local path, or a ``file:`` URL (the scheme in any case), whose path is
  percent-decoded and whose host must be empty or ``localhost``, and
  which may not hold a query or fragment (write ``?`` as ``%3F`` and
  ``#`` as ``%23``): :class:`LocalFile`;
* any other URL, such as ``s3://`` or ``https://``: :class:`FsspecFile`;
* an fsspec filesystem and a path, as a pair: :class:`FsspecFile`;
* bytes, a ``bytearray`` or a ``memoryview``: :class:`Bytes`;
* a binary file object: :class:`FileLike`;
* an object with its own ``read_ranges`` method, used as it is. It reports
  the file's length as a ``size`` attribute when it can; without one, it
  must answer every range in full, as said below.

To read through an obstore store, a function that opens the file, or a
function of a byte range, or to change an adapter's settings, make the
adapter yourself and pass it to the data source. One adapter can be
passed to several data sources.

Each adapter has four settings, which say how the file is read, not what
it holds:

* ``block_size``: requested ranges are aligned to multiples of this many
  bytes.
* ``merge_gap``: ranges closer than this many bytes are fetched as one.
  Remote adapters merge across 128 KiB, since a request costs more than
  the bytes between two ranges. Local adapters merge nothing.
* ``group``: the number of index chunks fetched and decoded in each step
  of a region query.
* ``window``: the number of bytes fetched in each step of a whole-file
  read.

An adapter also reports the file's ``size`` when it can find it, for
example from a stat, a HEAD request, or the length of a bytes object. A
whole-file read ends there. Without a size, the read ends at the first
short answer, which a source that refuses a range past the end cannot
give.

Each buffer that ``read_ranges`` returns must hold exactly the bytes of
its range, up to the end of the file. A buffer is any object with the
buffer protocol whose items are single bytes, such as ``bytes``, a
``memoryview`` or obstore's ``Bytes``. A wrong number of buffers, or a
buffer of another length, raises ``ValueError``. A source without a size
may answer a range short only at the end of the file, and must answer
every other range in full: a short answer there cannot be told from the
end of the file.
"""

from __future__ import annotations

import os
import pickle
import threading
import urllib.parse
import urllib.request
from collections.abc import Callable, Sequence
from pathlib import Path
from typing import TYPE_CHECKING, Any, SupportsIndex, TypeAlias, Unpack, cast

from ._types import (
    Buffer,
    FsspecFileSystem,
    RangeReader,
    SeekableReader,
    SourceKnobs,
)

if TYPE_CHECKING:
    from fsspec import AbstractFileSystem
    from obstore.store import ObjectStore

    from . import _core

    # A companion as the opening found it: its bytes and source, or why it
    # is absent ("not found", "denied", "not looked").
    _Found = tuple[bytes, "Source"] | str

__all__ = [
    "Bytes",
    "FileLike",
    "FsspecFile",
    "LocalFile",
    "ObstoreFile",
    "Opener",
    "RangeFunction",
    "Source",
    "as_source",
]

Ranges = Sequence[tuple[int, int]]


class Source:
    """The base class of every source adapter.

    A subclass implements :meth:`read_ranges` and, where it can,
    :meth:`read_all`, :attr:`size`, :meth:`name`, :meth:`at` and
    :meth:`url`. The defaults say that the source has no size, no name and
    no URL.

    Parameters
    ----------
    block_size : int, optional [default: 16 KiB]
        Requested ranges are aligned to multiples of this many bytes.
    merge_gap : int, optional
        Ranges closer than this many bytes are fetched as one. The default
        depends on the adapter.
    group : int, optional [default: 6]
        The number of index chunks fetched and decoded in each step of a
        region query.
    window : int, optional [default: 4 MiB]
        The number of bytes fetched in each step of a whole-file read.
    """

    block_size: int = 16 * 1024
    merge_gap: int = 0
    group: int = 6
    window: int = 4 << 20

    def __init__(
        self,
        *,
        block_size: SupportsIndex | None = None,
        merge_gap: SupportsIndex | None = None,
        group: SupportsIndex | None = None,
        window: SupportsIndex | None = None,
    ) -> None:
        if block_size is not None:
            self.block_size = int(block_size)
        if merge_gap is not None:
            self.merge_gap = int(merge_gap)
        if group is not None:
            self.group = int(group)
        if window is not None:
            self.window = int(window)

    def _settings(self) -> SourceKnobs:
        """The settings in effect, defaults included, as keywords for a new
        source."""
        return {
            "block_size": self.block_size,
            "merge_gap": self.merge_gap,
            "group": self.group,
            "window": self.window,
        }

    @property
    def size(self) -> int | None:
        """The file's length, when known.

        A source whose size is None must answer every range in full, up to
        the end of the file. A reader takes a short answer from it as the
        end of the file, so a short answer anywhere else gives wrong
        results without an error.
        """
        return None

    def read_ranges(self, ranges: Ranges) -> Sequence[Buffer]:
        """Read byte ranges of the file.

        Parameters
        ----------
        ranges : sequence of (int, int)
            The ``(start, end)`` ranges to read, half-open.

        Returns
        -------
        sequence of buffers
            One buffer per range, in order: bytes, a bytearray, a
            memoryview, or any other object with the buffer protocol whose
            items are single bytes. Each holds exactly the range's bytes. A range that runs past the end of
            the file gives the bytes up to the end. A source whose
            :attr:`size` is None must answer every range in full up to the
            end of the file: a short answer is taken as the end of the
            file.

        Notes
        -----
        A reader checks each answer: a wrong number of buffers, an answer
        that is not a buffer of bytes, or a buffer of another length,
        raises ``ValueError``.
        """
        raise NotImplementedError

    def read_all(self) -> bytes:
        """Read the whole file.

        It is used for small companion files, such as an index.

        Returns
        -------
        bytes
            The file's bytes.
        """
        raise NotImplementedError

    def name(self) -> str | None:
        """The name that companion file names are derived from.

        For example, ``x.bam`` gives ``x.bam.bai``.

        Returns
        -------
        str or None
            The name. None for a source with no name, whose companions must
            be given.
        """
        return None

    def at(self, name: str) -> Source:
        """A source of the same kind at another name.

        For example, the source of an index beside the file.

        Parameters
        ----------
        name : str
            The other file's name, in the same form as :meth:`name` gives.

        Returns
        -------
        Source
            A source for the other file, with the same ``block_size``,
            ``merge_gap``, ``group`` and ``window``. The file need not
            exist. Reading a missing file raises ``FileNotFoundError``, and
            reading a file whose access is refused raises
            ``PermissionError``.
        """
        raise NotImplementedError

    def describe(self) -> str:
        """A short description of the source, for messages.

        Returns
        -------
        str
            The description, such as the file's path.
        """
        return type(self).__name__

    def url(self) -> str | None:
        """The path or URL that a query engine can open the file from.

        ``to_datafusion`` passes it to the engine, which
        opens the file itself.

        Returns
        -------
        str or None
            The path or URL. None when there is none, as for bytes and file
            objects.
        """
        return None


# Here, beside Source, rather than in oxbow._types, which imports no oxbow
# module. Documented in oxbow.typing, which re-exports it.
SourceLike: TypeAlias = (
    str
    | os.PathLike[str]
    | bytes
    | bytearray
    | memoryview
    | Source
    | SeekableReader
    | RangeReader
    | tuple[FsspecFileSystem, str]
)


class LocalFile(Source):
    """A local file.

    The file is read with positional reads (``pread``), so several scans
    can read it from several threads at once without a lock. A local read
    costs the same at any offset, so no gaps are merged by default. The
    file is opened on first use, and closed by :meth:`close` or when the
    adapter is dropped. A copy made by pickling opens the file again.

    Parameters
    ----------
    path : str or os.PathLike
        The file's path.
    **knobs
        The settings of :class:`Source`.
    """

    merge_gap = 0

    # A class default, so that close finds it even when __init__ fails
    # before it sets one.
    _fd: int | None = None

    path: Path
    """The file's path."""

    def __init__(
        self, path: str | os.PathLike[str], **knobs: Unpack[SourceKnobs]
    ) -> None:
        super().__init__(**knobs)
        self.path = Path(path)
        self._fd: int | None = None

    def _fileno(self) -> int:
        if self._fd is None:
            self._fd = os.open(self.path, os.O_RDONLY)
        return self._fd

    def read_ranges(self, ranges: Ranges) -> list[bytes]:
        fd = self._fileno()
        return [os.pread(fd, end - start, start) for start, end in ranges]

    def read_all(self) -> bytes:
        return self.path.read_bytes()

    @property
    def size(self) -> int:
        """The file's length, from a stat of the open file."""
        return os.fstat(self._fileno()).st_size

    def name(self) -> str:
        return str(self.path)

    def at(self, name: str) -> LocalFile:
        return LocalFile(name, **self._settings())

    def describe(self) -> str:
        return str(self.path)

    def url(self) -> str:
        return str(self.path.resolve())

    def close(self) -> None:
        """Close the file. It is opened again if it is read again."""
        if self._fd is not None:
            os.close(self._fd)
            self._fd = None

    def __del__(self) -> None:
        self.close()

    # The open descriptor belongs to this process; a copy opens its own.
    def __getstate__(self) -> dict[str, object]:
        return {**self.__dict__, "_fd": None}


class Bytes(Source):
    """A file's bytes, already in memory.

    Parameters
    ----------
    data : bytes, bytearray or memoryview
        The file's bytes. They are not copied, except into a pickle.
    **knobs
        The settings of :class:`Source`.
    """

    data: memoryview
    """The file's bytes."""

    def __init__(
        self, data: bytes | bytearray | memoryview, **knobs: Unpack[SourceKnobs]
    ) -> None:
        super().__init__(**knobs)
        self.data = memoryview(data)

    def read_ranges(self, ranges: Ranges) -> list[bytes]:
        return [bytes(self.data[start:end]) for start, end in ranges]

    def read_all(self) -> bytes:
        return bytes(self.data)

    @property
    def size(self) -> int:
        """The number of bytes."""
        return len(self.data)

    def describe(self) -> str:
        return f"{len(self.data)} bytes"

    # A memoryview does not pickle: the bytes are copied into the pickle.
    def __getstate__(self) -> dict[str, object]:
        return {**self.__dict__, "data": bytes(self.data)}

    def __setstate__(self, state: dict[str, object]) -> None:
        self.__dict__.update(state)
        self.data = memoryview(self.data)


class FileLike(Source):
    """A binary file object, with ``seek`` and ``read``.

    The file object has one position, so every read takes a lock, and
    reads from several threads take turns. Each range is one ``seek`` and
    as many ``read`` calls as it takes to fill the range or reach the end
    of the file, since a raw stream may return fewer bytes than asked for.
    Gaps are merged as for a remote source, since a file
    object may be reading over a network. The file object stays the
    caller's: it is not closed, and its position is left where the last
    read ended.

    Its :attr:`size` comes from a seek to the end of the file. When the
    file object cannot seek there, the size is None, and each ``read``
    must then return ``b""`` only at the end of the file: an earlier
    ``b""`` is taken as the end of the file, and the read ends there
    without an error.

    A file object has no name, so its index must be given. It has no path
    or URL, so it cannot be opened in DataFusion, and it can be
    sent to another process only when it can be pickled, as an
    ``io.BytesIO`` can. For a file object with no path, :class:`Opener`
    gives each thread and each process its own handle.

    Parameters
    ----------
    f : file-like
        A binary file object, open and seekable.
    **knobs
        The settings of :class:`Source`.
    """

    merge_gap = 128 * 1024

    f: SeekableReader
    """The file object."""

    def __init__(self, f: SeekableReader, **knobs: Unpack[SourceKnobs]) -> None:
        super().__init__(**knobs)
        self.f = f
        self._lock = threading.Lock()

    # An open file does not pickle; an in-memory one (io.BytesIO) does.
    def __getstate__(self) -> dict[str, object]:
        try:
            pickle.dumps(self.f)
        except Exception as e:
            raise TypeError(
                f"a table over a file object ({type(self.f).__name__}) cannot be sent to another process; open it from a path or URL"
            ) from e
        return {k: v for k, v in self.__dict__.items() if k != "_lock"}

    def __setstate__(self, state: dict[str, object]) -> None:
        self.__dict__.update(state)
        self._lock = threading.Lock()

    def read_ranges(self, ranges: Ranges) -> list[bytes]:
        out = []
        with self._lock:
            for start, end in ranges:
                self.f.seek(start)
                out.append(_read_exact(self.f, end - start))
        return out

    def read_all(self) -> bytes:
        with self._lock:
            self.f.seek(0)
            return _read_to_end(self.f)

    @property
    def size(self) -> int | None:
        """The file's length, from a seek to its end.

        It is None when the file object cannot seek there. The position is
        restored.
        """
        try:
            with self._lock:
                here = self.f.tell()
                end = self.f.seek(0, 2)
                self.f.seek(here)
            return end
        except (OSError, ValueError):
            return None

    def describe(self) -> str:
        return getattr(self.f, "name", None) or repr(self.f)


def _read_exact(f: SeekableReader, n: int) -> bytes:
    """Read ``n`` bytes from ``f``'s position, or up to the end of the file.

    A file object's ``read(n)`` may return fewer than ``n`` bytes before
    the end (a raw, unbuffered stream does), so this reads until the range
    is full or ``read`` returns no bytes.

    Raises
    ------
    ValueError
        When ``read`` returns None, as a non-blocking stream with no data
        ready does.
    """
    first = _read_some(f, n)
    if len(first) >= n or not first:
        return first
    parts = [first]
    left = n - len(first)
    while left > 0 and (part := _read_some(f, left)):
        parts.append(part)
        left -= len(part)
    return b"".join(parts)


def _read_to_end(f: SeekableReader) -> bytes:
    """Read from ``f``'s position to the end of the file."""
    parts = []
    while part := _read_some(f, None):
        parts.append(part)
    return b"".join(parts)


def _read_some(f: SeekableReader, n: int | None) -> bytes:
    """One ``read(n)`` call, or ``read()`` when ``n`` is None, refusing the
    None of a non-blocking stream."""
    got = f.read() if n is None else f.read(n)
    if got is None:
        raise ValueError(
            "the file object's read returned None: a non-blocking stream "
            "with no data ready cannot be read"
        )
    return got


class FsspecFile(Source):
    """A file on an fsspec filesystem.

    Every range of a step goes to the filesystem's ``cat_ranges`` in one
    call, so a remote scan costs one round trip per step.

    Parameters
    ----------
    fs : fsspec.AbstractFileSystem or str
        The filesystem, or a URL, from which fsspec resolves the
        filesystem and the path.
    path : str, optional
        The file's path on the filesystem. Required unless ``fs`` is a URL.
    **knobs
        The settings of :class:`Source`.

    Notes
    -----
    The filesystem's settings, such as credentials, do not carry over to
    ``to_datafusion``, which opens the URL with its own.
    """

    merge_gap = 128 * 1024

    fs: AbstractFileSystem
    """The fsspec filesystem."""
    path: str
    """The file's path on the filesystem."""

    def __init__(
        self,
        fs: AbstractFileSystem | str,
        path: str | None = None,
        **knobs: Unpack[SourceKnobs],
    ) -> None:
        super().__init__(**knobs)
        if path is None:
            import fsspec.core

            # fsspec is untyped; url_to_fs gives (filesystem, path).
            fs, path = cast("tuple[Any, str]", fsspec.core.url_to_fs(fs))
        # With a path, fs is the filesystem: a URL is given alone.
        self.fs = cast("AbstractFileSystem", fs)
        self.path = path
        self._size: int | None = None

    def read_ranges(self, ranges: Ranges) -> list[bytes]:
        if not ranges:
            return []
        starts = [s for s, _ in ranges]
        ends = [e for _, e in ranges]
        out = self.fs.cat_ranges([self.path] * len(ranges), starts, ends)
        # Some filesystems return a failed range's exception in place of its
        # bytes; raise it here, not as a type error further on.
        for part in out:
            if isinstance(part, BaseException):
                raise part
        return out

    def read_all(self) -> bytes:
        # cat_file gives the file's bytes; the return that pyright infers
        # from fsspec's untyped code also admits str.
        return cast("bytes", self.fs.cat_file(self.path))

    @property
    def size(self) -> int | None:
        """The file's length, asked for once and then kept.

        Every scan reads it, and for a remote file each ask is a round trip.
        """
        if self._size is None:
            try:
                self._size = self.fs.size(self.path)
            except OSError:
                return None
        return self._size

    def name(self) -> str:
        return self.path

    def at(self, name: str) -> FsspecFile:
        return FsspecFile(self.fs, name, **self._settings())

    def describe(self) -> str:
        return self.fs.unstrip_protocol(self.path)

    def url(self) -> str:
        # The filesystem's own settings (credentials, anonymous access) do
        # not carry over: ``to_datafusion`` takes them as its own arguments.
        return self.fs.unstrip_protocol(self.path)


class ObstoreFile(Source):
    """A file in an obstore store.

    obstore's ``get_ranges`` fetches the ranges of a step concurrently in
    Rust, without the GIL.

    Parameters
    ----------
    store : obstore store
        The store, such as an ``obstore.store.S3Store``.
    path : str
        The file's path in the store.
    **knobs
        The settings of :class:`Source`.

    Notes
    -----
    An obstore source has no URL, so it cannot be opened in
    DataFusion.
    """

    merge_gap = 128 * 1024

    store: ObjectStore
    """The obstore store."""
    path: str
    """The file's path in the store."""

    def __init__(
        self, store: ObjectStore, path: str, **knobs: Unpack[SourceKnobs]
    ) -> None:
        super().__init__(**knobs)
        self.store = store
        self.path = path
        self._size: int | None = None

    def read_ranges(self, ranges: Ranges) -> list[Buffer]:
        import obstore

        if not ranges:
            return []
        got = obstore.get_ranges(
            self.store,
            self.path,
            starts=[s for s, _ in ranges],
            ends=[e for _, e in ranges],
        )
        # obstore's Bytes exports the buffer protocol, so the reader takes
        # each one as it is, without a copy here.
        return list(got)

    def read_all(self) -> bytes:
        import obstore

        return bytes(obstore.get(self.store, self.path).bytes())

    @property
    def size(self) -> int | None:
        """The file's length from one HEAD request, kept for later scans."""
        import obstore

        if self._size is None:
            try:
                self._size = obstore.head(self.store, self.path)["size"]
            except FileNotFoundError:
                return None
        return self._size

    def name(self) -> str:
        return self.path

    def at(self, name: str) -> ObstoreFile:
        return ObstoreFile(self.store, name, **self._settings())

    def describe(self) -> str:
        return f"{self.store}/{self.path}"


class Opener(Source):
    """A function of no arguments that opens the file.

    An example is ``lambda: zf.open("x.bam")`` for a member of a zip
    archive.

    Each thread opens its own handle on its first read and keeps it, so
    scans on different threads never share a position and need no lock.
    The handles are closed when the source is closed or dropped. A copy
    made by pickling opens its own handles, so the source can be sent to
    worker processes when its function can be pickled.

    Use it for a file object that has no path or URL, to read it from
    several threads or processes. A file with a path or URL is better
    given as the path or URL.

    Its :attr:`size` comes from a seek to the end of a handle. When the
    handle cannot seek there, the size is None, and each ``read`` must
    then return ``b""`` only at the end of the file: an earlier ``b""`` is
    taken as the end of the file, and the read ends there without an
    error.

    Parameters
    ----------
    fn : callable
        A function of no arguments that returns a binary file object, open
        and seekable.
    **knobs
        The settings of :class:`Source`.
    """

    merge_gap = 128 * 1024

    fn: Callable[[], SeekableReader]
    """The function that opens the file."""

    def __init__(
        self, fn: Callable[[], SeekableReader], **knobs: Unpack[SourceKnobs]
    ) -> None:
        # Set up first, so that close works on an opener that is refused.
        self._setup()
        if not callable(fn):
            raise TypeError(f"an opener is a function, not {type(fn).__name__}")
        super().__init__(**knobs)
        self.fn = fn

    def _setup(self) -> None:
        self._local = threading.local()
        self._handles: list = []
        self._lock = threading.Lock()

    def _handle(self) -> SeekableReader:
        f = getattr(self._local, "f", None)
        if f is None:
            f = self.fn()
            if isinstance(f, (str, os.PathLike)):
                raise TypeError(
                    "the opener returned a path; pass the path itself as the source"
                )
            if not (hasattr(f, "read") and hasattr(f, "seek")):
                raise TypeError(
                    f"the opener returned {type(f).__name__}, not a binary file object"
                )
            self._local.f = f
            with self._lock:
                self._handles.append(f)
        return f

    def read_ranges(self, ranges: Ranges) -> list[bytes]:
        f = self._handle()
        out = []
        for start, end in ranges:
            f.seek(start)
            out.append(_read_exact(f, end - start))
        return out

    def read_all(self) -> bytes:
        f = self._handle()
        f.seek(0)
        return _read_to_end(f)

    @property
    def size(self) -> int | None:
        """The file's length, from a seek to the end of this thread's handle.

        It is None when the handle cannot seek there.
        """
        try:
            return self._handle().seek(0, 2)
        except (OSError, ValueError):
            return None

    def describe(self) -> str:
        return f"opener {getattr(self.fn, '__name__', repr(self.fn))}"

    def close(self) -> None:
        """Close every handle that the function has opened.

        A thread that reads again opens a new one.
        """
        with self._lock:
            handles, self._handles = self._handles, []
        for f in handles:
            # One handle failing to close must not stop the others, and a
            # user's file object can raise anything.
            try:
                f.close()
            except Exception:  # noqa: BLE001, S110
                pass
        self._local = threading.local()

    def __del__(self) -> None:
        # An opener refused before __init__ ran (Python could not bind its
        # arguments) has no state to close.
        if "_lock" in self.__dict__:
            self.close()

    # The handles belong to this process; a copy opens its own. The
    # function must pickle: under the standard pickler, which
    # multiprocessing uses, a lambda does not, and under cloudpickle,
    # which Dask and Ray use, it does.
    def __getstate__(self) -> dict[str, object]:
        return {"fn": self.fn, "knobs": self._settings()}

    def __setstate__(self, state: dict[str, Any]) -> None:
        self.fn = state["fn"]
        for k, v in state["knobs"].items():
            setattr(self, k, v)
        self._setup()


class RangeFunction(Source):
    """A function that reads a range of the file.

    It is the escape hatch for any other transport.

    The function is called once for each range, one at a time. An object
    with a ``read_ranges(ranges)`` method of its own can be passed as a
    source instead, and gets every range of a step at once.

    Parameters
    ----------
    fn : callable
        A function ``(start, end) -> buffer``, with ``end`` exclusive. The
        answer is any buffer of single bytes, such as ``bytes``, a
        ``memoryview`` or obstore's ``Bytes``.
    size : int, optional
        The file's length. Without it, the function must answer every
        range in full, up to the end of the file: a short answer is taken
        as the end of the file, so a short answer anywhere else gives wrong
        results without an error. With it, an answer must hold exactly the
        range's bytes up to the end of the file; an answer of any other
        length raises ``ValueError``.
    **knobs
        The settings of :class:`Source`.

    Notes
    -----
    A range function cannot read a whole file, so the index must be given.
    """

    merge_gap = 128 * 1024

    fn: Callable[[int, int], Buffer]
    """The function that reads a range."""

    def __init__(
        self,
        fn: Callable[[int, int], Buffer],
        *,
        size: int | None = None,
        **knobs: Unpack[SourceKnobs],
    ) -> None:
        super().__init__(**knobs)
        self.fn = fn
        self._size = size

    @property
    def size(self) -> int | None:
        """The length given as ``size``, or None."""
        return self._size

    def read_ranges(self, ranges: Ranges) -> list[Buffer]:
        return [self.fn(start, end) for start, end in ranges]

    def read_all(self) -> bytes:
        raise TypeError("a range function has no length; pass the index explicitly")


def as_source(obj: SourceLike) -> Source:
    """Wrap a source in its adapter.

    Parameters
    ----------
    obj : oxbow.typing.SourceLike
        A source in one of the forms listed in the module's docstring. An
        adapter is returned as it is.

    Returns
    -------
    Source
        The adapter for ``obj``.

    Raises
    ------
    TypeError
        If ``obj`` is not a source. A function is refused: it must be
        wrapped in :class:`Opener` or :class:`RangeFunction`.
    ValueError
        If ``obj`` is a ``file:`` URL whose host is not empty or
        ``localhost`` (only local files are read from a ``file:`` URL),
        that holds a ``?`` or ``#`` (percent-encode them as ``%3F`` and
        ``%23``) or a tab or line break, or that names no file.
    """
    if isinstance(obj, Source):
        return obj
    if isinstance(obj, (str, os.PathLike)):
        s = os.fspath(obj)
        if isinstance(s, str) and _is_file_url(s):
            return LocalFile(_file_url_path(s))
        if isinstance(s, str) and "://" in s:
            return FsspecFile(s)
        return LocalFile(s)
    if isinstance(obj, (bytes, bytearray, memoryview)):
        return Bytes(obj)
    if hasattr(obj, "read_ranges"):
        return _Duck(obj)
    if hasattr(obj, "read") and hasattr(obj, "seek"):
        # hasattr does not narrow: an object with read and seek is a file.
        return FileLike(cast("SeekableReader", obj))
    if isinstance(obj, tuple) and len(obj) == 2 and hasattr(obj[0], "cat_ranges"):
        # An object with cat_ranges is taken as an fsspec filesystem.
        return FsspecFile(cast("AbstractFileSystem", obj[0]), obj[1])
    if callable(obj):
        raise TypeError(
            "a callable is not a source on its own: wrap a function that opens the "
            "file in oxbow.io.Opener, or a (start, end) -> bytes function in "
            "oxbow.io.RangeFunction"
        )
    raise TypeError(
        f"not a source: {type(obj).__name__}; pass a path, a URL, bytes, a file object, or an adapter from oxbow.io"
    )


def _is_file_url(s: str) -> bool:
    """Whether ``s`` is a URL whose scheme is ``file``, in any case:
    ``file:///abs``, ``file://localhost/abs``, ``file:/abs`` or
    ``file:relative``."""
    # The scheme is the text before the first ':', compared without regard
    # to case. This is the scheme urlsplit finds, without its
    # parse, which raises on some local paths (such as //[x).
    scheme, colon, _ = s.partition(":")
    return bool(colon) and scheme.lower() == "file"


def _file_url_path(url: str) -> str:
    """The local path of a URL whose scheme is ``file``, percent-decoded."""
    # urlsplit drops a tab, CR or LF anywhere in the URL before it parses,
    # so the parts it reports would not line up with the URL's text. Such a
    # URL is refused; a file name that holds one of these characters can
    # still be given percent-encoded.
    if any(c in url for c in "\t\r\n"):
        raise ValueError(
            f"{url!r} contains a tab or line break; percent-encode it in a file:// URL"
        )
    # A URL ends its path at '?' or '#', so a file name that holds one would
    # lose its tail without a word. Refuse it, and say how to write it.
    if "?" in url or "#" in url:
        raise ValueError(
            f"{url!r} contains '?' or '#', which a file:// URL takes as the start "
            "of a query or fragment; percent-encode them in a file name as %3F "
            "and %23"
        )
    parts = urllib.parse.urlsplit(url)
    if parts.netloc.lower() not in ("", "localhost"):
        raise ValueError(
            f"{url!r} names the host {parts.netloc!r}: only local files are read "
            "from a file:// URL, so its host must be empty or localhost"
        )
    if not parts.path:
        raise ValueError(f"{url!r} names no file")
    return urllib.request.url2pathname(parts.path)


class _Duck(Source):
    """Anything with ``read_ranges`` of its own."""

    def __init__(self, obj):
        super().__init__(
            block_size=getattr(obj, "block_size", None),
            merge_gap=getattr(obj, "merge_gap", None),
            group=getattr(obj, "group", None),
            window=getattr(obj, "window", None),
        )
        self.obj = obj

    @property
    def size(self) -> int | None:
        return getattr(self.obj, "size", None)

    def read_ranges(self, ranges: Ranges) -> list[Buffer]:
        return list(self.obj.read_ranges(ranges))

    def read_all(self) -> bytes:
        if hasattr(self.obj, "read_all"):
            return self.obj.read_all()
        raise TypeError("the source has no read_all; pass the index explicitly")


def _open(
    format: str, source: Source, named: dict[str, object] | None = None
) -> tuple[_core.Opened, dict[str, Source | None], bytes]:
    """Open a file through the core's open protocol.

    The core says which bytes of the file and which companion files it
    needs, and this function fetches them, until the file is open.

    Parameters
    ----------
    format : str
        The core's name for the format, such as ``"bam"``.
    source : Source
        The file.
    named : dict, optional
        For each companion (``"index"``, ``"fai"`` or ``"gzi"``), its source,
        ``False`` to not look for it, or None to look for it beside the
        file, under the names that the format derives from
        ``source.name()``.

    Returns
    -------
    opened : _core.Opened
        The open file.
    companions : dict
        For each companion, the source it was read from, or None when none
        was read.
    snapshot : bytes
        The bytes the opening fetched, from which ``_core.reopen`` opens
        the file again without I/O.

    Raises
    ------
    Exception
        Any failure to read a companion other than ``FileNotFoundError``
        or ``PermissionError`` while looking beside the file. Those two
        mean that the companion was not found.
    """
    from . import _core

    named = named or {}
    size = source.size
    opening = _core.open_format(format, size)
    found: dict[str, _Found] = {}
    while (need := opening.step()) is not None:
        _answer(
            opening,
            need,
            source,
            size,
            lambda role: _companion(format, source, named.get(role), role, found),
        )
    companions = {
        role: f[1] if isinstance(f, tuple) else None for role, f in found.items()
    }
    return opening.opened(), companions, opening.snapshot()


def _drive(opening, source: Source) -> None:
    """Run a follow-up opening to its end, such as reading a GFF file's
    directives or a bbi file's zoom counts. It reads only the main file.

    Parameters
    ----------
    opening : _core opening
        The opening, from the opened file.
    source : Source
        The file.
    """
    size = source.size
    while (need := opening.step()) is not None:
        _answer(opening, need, source, size, lambda role: "not looked")


def _answer(opening, need, source: Source, size: int | None, companion) -> None:
    """Fetch one round's requests and report them."""
    spans = [r for obj, r in need if obj == "main" and r is not None]
    if any(obj == "main" and r is None for obj, r in need):
        data = source.read_all()
        opening.add("main", 0, data)
        opening.size("main", len(data))
    for (start, end), (data, n) in zip(spans, _read_checked(source, spans, size)):
        if n:
            opening.add("main", start, data)
        if size is None and n < end - start:
            opening.eof("main", start + n)
    if size is not None:
        opening.size("main", size)
    for obj, _ in need:
        if obj == "main":
            continue
        got = companion(obj)
        if isinstance(got, tuple):
            opening.add(obj, 0, got[0])
            opening.size(obj, len(got[0]))
        else:
            opening.absent(obj, got)


def _read_checked(
    source: Source, spans: list[tuple[int, int]], size: int | None
) -> list[tuple[Buffer, int]]:
    """The buffers of ``spans``, from ``source.read_ranges``, each with its
    byte count, checked as the binding's ``fetch`` checks a scan's: one
    buffer of bytes per range, each holding exactly the bytes of its range
    up to the end of a file of ``size`` bytes, or, when the size is unknown,
    at most the range's length (a shorter buffer marks the end of the file).
    The buffers are kept as the source returned them, without a copy.

    Raises
    ------
    ValueError
        For a wrong number of buffers, an answer that is not a buffer of
        bytes, or a buffer of the wrong length, with the binding's messages.
    """
    if not spans:
        return []
    blocks = list(source.read_ranges(spans))
    if len(blocks) != len(spans):
        raise ValueError(
            f"read_ranges returned {len(blocks)} blocks for {len(spans)} ranges"
        )
    out: list[tuple[Buffer, int]] = []
    for (start, end), data in zip(spans, blocks):
        n = _byte_count(data, start, end)
        if size is None:
            ok = n <= max(end - start, 0)
        else:
            ok = n == max(min(end, size) - start, 0)
        if not ok:
            # Past the end of the file the right length is less than the
            # range's, so the message names the file's size.
            of_size = (
                f" of a file of {size} bytes" if size is not None and end > size else ""
            )
            raise ValueError(
                f"read_ranges returned {n} bytes for the range [{start}, {end}){of_size}"
            )
        out.append((data, n))
    return out


# The buffer formats whose items are single unsigned bytes, as the
# binding's PyBuffer<u8> accepts them: "B" or "c", alone or after a
# byte-order prefix.
_BYTE_FORMATS = frozenset(
    p + c for p in ("", "@", "=", "<", ">", "!") for c in ("B", "c")
)


def _byte_count(data: object, start: int, end: int) -> int:
    """The number of bytes in ``data``, the answer for ``[start, end)``.

    Raises
    ------
    ValueError
        If ``data`` is not a buffer whose items are single bytes, with the
        message that the binding's ``fetch`` gives for it.
    """
    try:
        view = memoryview(data)  # pyright: ignore[reportArgumentType]
    except TypeError:
        view = None
    if view is not None:
        # Released at once, so that the source keeps its buffer unlocked.
        with view:
            if view.itemsize == 1 and view.format in _BYTE_FORMATS:
                return view.nbytes
    raise ValueError(
        f"read_ranges returned a {type(data).__name__} for the range "
        f"[{start}, {end}), not a buffer of bytes"
    )


def _companion(
    format: str, source: Source, named: object, role: str, found: dict[str, _Found]
) -> _Found:
    """A companion's ``(bytes, source)``, or why it is absent."""
    from . import _core

    if role in found:
        return found[role]
    got: _Found
    if named is False:
        got = "not looked"
    elif named is not None:
        # A companion is given as a source; as_source raises TypeError for
        # anything else.
        src = as_source(cast("SourceLike", named))
        try:
            got = (src.read_all(), src)
        except FileNotFoundError as e:
            if named == "none":
                raise FileNotFoundError(
                    f"no {role} file named 'none'; to read without one, pass False"
                ) from e
            raise
    elif (base := source.name()) is None:
        got = "not looked"
    else:
        got = "not found"
        # A local file's name is a path, not a URL: a "?" or "#" in it is
        # part of the name.
        local = isinstance(source, LocalFile)
        for name in _core.candidates(format, role, base, path=local):
            src = source.at(name)
            try:
                got = (src.read_all(), src)
                break
            except FileNotFoundError:
                continue
            except PermissionError:
                got = "denied"
    found[role] = got
    return got
