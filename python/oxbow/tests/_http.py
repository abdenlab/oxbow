"""A local HTTP server for tests of remote reads, with byte ranges.

``serve(directory)`` serves the files under ``directory`` on ``127.0.0.1``,
on a port the system picks. The first segment of a path chooses how the
server answers a ``Range`` header; the rest is the file's path:

* ``/ok/x.bam``: 206 with the requested bytes and a ``Content-Range``.
* ``/ignore-range/x.bam``: 200 with the whole file, whatever the range.
* ``/short/x.bam``: 206 with half of the requested bytes when more than 10
  are asked for, as a server that cuts a transfer short would.

In every mode, HEAD gives the file's full ``Content-Length``, and a file
that does not exist is 404.

Import it from a test module as ``from _http import serve``.
"""

from __future__ import annotations

import pathlib
import re
import threading
from collections.abc import Iterator
from contextlib import contextmanager
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

MODES = ("ok", "ignore-range", "short")
RANGE = re.compile(r"bytes=(\d+)-(\d*)$")


class _Handler(BaseHTTPRequestHandler):
    # The default protocol_version, HTTP/1.0, closes each connection after
    # its answer, so no handler thread waits on a kept-alive socket.
    root: pathlib.Path

    def log_message(self, format: str, *args: object) -> None:
        pass

    def _file(self) -> tuple[str, bytes] | None:
        """The mode and the file's bytes, or None after a 404."""
        mode, _, rest = self.path.lstrip("/").partition("/")
        path = (self.root / rest.split("?")[0]).resolve()
        if (
            mode not in MODES
            or not path.is_relative_to(self.root)
            or not path.is_file()
        ):
            self.send_error(404)
            return None
        return mode, path.read_bytes()

    def do_HEAD(self) -> None:
        found = self._file()
        if found is None:
            return
        self.send_response(200)
        self.send_header("Content-Length", str(len(found[1])))
        self.send_header("Accept-Ranges", "bytes")
        self.end_headers()

    def do_GET(self) -> None:
        found = self._file()
        if found is None:
            return
        mode, data = found
        m = RANGE.match(self.headers.get("Range") or "")
        if m is None or mode == "ignore-range":
            self.send_response(200)
            body = data
        else:
            start = int(m[1])
            end = min(int(m[2]) + 1, len(data)) if m[2] else len(data)
            body = data[start:end]
            if mode == "short" and len(body) > 10:
                body = body[: len(body) // 2]
            self.send_response(206)
            last = start + len(body) - 1
            self.send_header("Content-Range", f"bytes {start}-{last}/{len(data)}")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Accept-Ranges", "bytes")
        self.end_headers()
        self.wfile.write(body)


class _Server(ThreadingHTTPServer):
    daemon_threads = True


@contextmanager
def serve(directory: pathlib.Path) -> Iterator[str]:
    """Serve ``directory`` while the context is open.

    Yields the base URL, such as ``http://127.0.0.1:54321``, to which a
    mode and a path are appended. The socket listens from the moment the
    server is made, so a request made right away waits for the thread
    rather than failing.
    """
    handler = type("Handler", (_Handler,), {"root": directory.resolve()})
    server = _Server(("127.0.0.1", 0), handler)
    # The default poll interval, 0.5 s, would make shutdown() wait as long.
    thread = threading.Thread(
        target=server.serve_forever, kwargs={"poll_interval": 0.05}, daemon=True
    )
    thread.start()
    try:
        host, port = server.server_address[:2]
        yield f"http://{host!s}:{port}"
    finally:
        server.shutdown()
        server.server_close()
        thread.join(timeout=5)
        assert not thread.is_alive(), "the test HTTP server did not stop"
