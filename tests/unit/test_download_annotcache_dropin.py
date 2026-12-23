"""End-to-end tests for download_annotcache using a local http.server.

No real network is used.  A ``ThreadingTCPServer`` bound to 127.0.0.1:0
(OS-assigned port) serves content from an in-process dict; the dict
is reset between tests via the ``local_server`` fixture.

Scenarios covered:

* SCENARIO-UP-TO-DATE : local file same size as remote → skip, no download.
* SCENARIO-UPDATE     : local file smaller than remote → re-download.
* SCENARIO-404-BOTH   : both plain and .gz return 404 → yellow WARNING on
                        stderr + return normally (exit 0).
* SCENARIO-INTERRUPT  : server closes connection mid-stream → .part removed,
                        exception propagates (non-zero exit).
* SCENARIO-GZ-OK      : plain 404, .gz 200 → decompress, final file exists.

Design decision — gz decompression:
    When only the .gz URL is available ``download_annotcache`` downloads the
    .gz to a temporary location via ``_download_atomic``, then decompresses
    it into the final ``eggnog.db.annotcache`` destination using an atomic
    ``tempfile.mkstemp`` + ``os.replace`` rename.  The ``.gz`` file is
    removed after decompression regardless of success or failure.  The final
    file contains the uncompressed bytes.
"""

from __future__ import annotations

import gzip
import http.server
import io
import socketserver
import sys
import threading
import types
from pathlib import Path
from typing import Generator
from unittest.mock import patch

import pytest


# ---------------------------------------------------------------------------
# Load download_eggnog_data with stubbed eggnogmapper dependencies.
# The module imports eggnogmapper at import time; we provide minimal stubs
# so the module loads cleanly without a configured data directory.
# ---------------------------------------------------------------------------


def _load_module() -> types.ModuleType:
    """Return the ``download_eggnog_data`` module with eggnogmapper stubbed out."""
    import importlib.util

    script = Path(__file__).parent.parent.parent / "download_eggnog_data.py"

    _stub = types.ModuleType("eggnogmapper")
    _stub.common = types.ModuleType("eggnogmapper.common")  # type: ignore[attr-defined]
    for _attr in (
        "DATA_PATH",
        "existing_dir",
        "get_data_path",
        "get_data_release",
        "get_eggnog_mmseqs_dbpath",
        "get_eggnogdb_file",
        "get_ncbitaxadb_file",
        "get_pfam_dbpath",
        "pexists",
        "set_data_path",
    ):
        setattr(_stub.common, _attr, None)
    _stub.backends = types.ModuleType("eggnogmapper.backends")  # type: ignore[attr-defined]
    _stub.backends.DEFAULT_BACKEND = "diamond"  # type: ignore[attr-defined]
    _stub.backends.resolve_backend = lambda b: b  # type: ignore[attr-defined]
    _stub.search = types.ModuleType("eggnogmapper.search")  # type: ignore[attr-defined]
    _stub.search.search_modes = types.ModuleType("eggnogmapper.search.search_modes")  # type: ignore[attr-defined]
    _stub.search.search_modes.SEARCH_MODE_DIAMOND = "diamond"  # type: ignore[attr-defined]
    _stub.search.search_modes.get_eggnog_dmnd_db = lambda *a, **k: ""  # type: ignore[attr-defined]
    _stub.utils = types.ModuleType("eggnogmapper.utils")  # type: ignore[attr-defined]
    _stub.utils.ask = lambda q: "n"  # type: ignore[attr-defined]
    # colorify returns plain text so capsys can inspect the message without
    # stripping ANSI codes.
    _stub.utils.colorify = lambda s, _c="": s  # type: ignore[attr-defined]
    _stub.version = types.ModuleType("eggnogmapper.version")  # type: ignore[attr-defined]
    _stub.version.__VERSION__ = "3.0.1"  # type: ignore[attr-defined]

    from eggnogmapper import busy_server

    stubs = {
        "eggnogmapper.busy_server": busy_server,
        "eggnogmapper": _stub,
        "eggnogmapper.common": _stub.common,
        "eggnogmapper.backends": _stub.backends,
        "eggnogmapper.search": _stub.search,
        "eggnogmapper.search.search_modes": _stub.search.search_modes,
        "eggnogmapper.utils": _stub.utils,
        "eggnogmapper.version": _stub.version,
    }

    spec = importlib.util.spec_from_file_location("download_eggnog_data", script)
    module = importlib.util.module_from_spec(spec)  # type: ignore[arg-type]
    # Stubs are visible only while the script is imported; other tests need
    # the real package.
    with patch.dict(sys.modules, stubs):
        spec.loader.exec_module(module)  # type: ignore[union-attr]
    return module


_mod = _load_module()

# Public aliases used directly in tests.
_download_atomic = _mod._download_atomic
_is_cache_up_to_date = _mod._is_cache_up_to_date
download_annotcache = _mod.download_annotcache


# ---------------------------------------------------------------------------
# Local HTTP server fixture
# ---------------------------------------------------------------------------

# Special sentinel value: tells the handler to send headers + a small chunk
# then close the connection mid-stream (simulates a truncated transfer).
_INTERRUPT = "INTERRUPT"

# Content-Length advertised for the interrupted response (larger than what
# will actually be sent so urllib raises IncompleteRead or similar).
_INTERRUPT_DECLARED_SIZE = 2 << 20  # 2 MiB declared
_INTERRUPT_SENT_SIZE = 512  # 512 B actually sent


class _RoutingHandler(http.server.BaseHTTPRequestHandler):
    """Minimal HTTP handler that serves bytes from a class-level ``routes`` dict.

    ``routes`` maps URL path strings to one of:
      - ``bytes``  : normal 200 response with Content-Length.
      - ``int``    : HTTP error code (e.g. 404).
      - ``"INTERRUPT"`` : headers + small chunk + connection close.

    Supports:
      - GET  full response.
      - HEAD same headers, no body.
      - GET  with ``Range: bytes=0-0`` → 206 Partial Content with
             ``Content-Range: bytes 0-0/<total>``.
    """

    # Shared mutable dict; reset by the fixture before each test.
    routes: dict = {}

    def _resolve(self) -> tuple[int, bytes | str | None]:
        """Return (status_code, body_or_sentinel) for self.path."""
        value = type(self).routes.get(self.path)
        if value is None:
            return 404, None
        if isinstance(value, int):
            return value, None
        if value is _INTERRUPT or value == _INTERRUPT:
            return 200, _INTERRUPT  # type: ignore[return-value]
        return 200, value  # type: ignore[return-value]

    def _serve(self, with_body: bool) -> None:  # noqa: C901
        status, body = self._resolve()

        if status != 200:
            self.send_error(status)
            return

        if body == _INTERRUPT:
            # Advertise a large body, send a tiny fragment, then close.
            self.send_response(200)
            self.send_header("Content-Type", "application/octet-stream")
            self.send_header("Content-Length", str(_INTERRUPT_DECLARED_SIZE))
            self.end_headers()
            if with_body:
                try:
                    self.wfile.write(b"x" * _INTERRUPT_SENT_SIZE)
                    self.wfile.flush()
                finally:
                    # Hard-close the socket so the client gets a truncation error.
                    try:
                        self.connection.close()
                    except OSError:
                        pass
            return

        assert isinstance(body, bytes)

        # Range: bytes=0-0 → 206 Partial Content with Content-Range total.
        range_hdr: str | None = self.headers.get("Range") if with_body else None
        if range_hdr and range_hdr.strip().startswith("bytes=0-0"):
            self.send_response(206)
            self.send_header("Content-Range", f"bytes 0-0/{len(body)}")
            self.send_header("Content-Length", "1")
            self.send_header("Content-Type", "application/octet-stream")
            self.end_headers()
            if with_body:
                self.wfile.write(body[:1])
            return

        # Normal full response.
        self.send_response(200)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Content-Type", "application/octet-stream")
        self.end_headers()
        if with_body:
            self.wfile.write(body)

    def do_GET(self) -> None:  # noqa: N802
        self._serve(with_body=True)

    def do_HEAD(self) -> None:  # noqa: N802
        self._serve(with_body=False)

    def log_message(self, *args: object) -> None:
        """Silence request logging in test output."""


@pytest.fixture
def local_server(tmp_path: Path) -> Generator[tuple[str, dict], None, None]:
    """Spin up a local HTTP server and yield ``(base_url, routes)``.

    ``routes`` is a fresh empty dict.  Tests populate it before making
    requests.  The server is shut down when the test completes.
    """
    _RoutingHandler.routes = {}
    srv = socketserver.ThreadingTCPServer(("127.0.0.1", 0), _RoutingHandler)
    # Allow reuse so rapid test-restart doesn't hit TIME_WAIT.
    srv.allow_reuse_address = True
    port: int = srv.server_address[1]
    t = threading.Thread(target=srv.serve_forever, daemon=True)
    t.start()
    base_url = f"http://127.0.0.1:{port}"
    try:
        yield base_url, _RoutingHandler.routes
    finally:
        srv.shutdown()


# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------


class TestDownloadAnnotcacheDropin:
    """Five scenarios for the Item-C download_annotcache drop-in."""

    def test_up_to_date_skip(
        self,
        tmp_path: Path,
        local_server: tuple[str, dict],
        monkeypatch: pytest.MonkeyPatch,
    ) -> None:
        """SCENARIO-UP-TO-DATE: local file size == remote Content-Length.

        ``_download_atomic`` must NOT be called.  The function should print
        a yellow "already up-to-date" message and return immediately.

        At scale: a ~multi-GB annotcache on a re-run costs only one HEAD
        round-trip (~few ms) instead of a full re-download.
        """
        base_url, routes = local_server
        content = b"A" * 1_000
        routes["/eggnog.db.annotcache"] = content

        cache_dest = tmp_path / "eggnog.db.annotcache"
        cache_dest.write_bytes(content)  # local == remote size

        called: list[bool] = []

        def _boom(*a: object, **kw: object) -> None:
            called.append(True)
            raise AssertionError("_download_atomic must not be called when up-to-date")

        monkeypatch.setattr(_mod, "_download_atomic", _boom)

        download_annotcache(base_url, str(tmp_path), None, False, False)

        assert not called, "_download_atomic was unexpectedly invoked"
        # File is unchanged.
        assert cache_dest.read_bytes() == content

    def test_size_mismatch_redownload(
        self,
        tmp_path: Path,
        local_server: tuple[str, dict],
    ) -> None:
        """SCENARIO-UPDATE: local file differs in size → re-download.

        After the call the final file must contain exactly the remote bytes
        and no ``.part`` file must remain on disk.

        At scale: a size change means the server shipped a new build of the
        cache; a fresh fetch is mandatory.
        """
        base_url, routes = local_server
        content = b"B" * 2_000
        routes["/eggnog.db.annotcache"] = content

        cache_dest = tmp_path / "eggnog.db.annotcache"
        cache_dest.write_bytes(b"X" * 500)  # stale / different size

        download_annotcache(base_url, str(tmp_path), None, False, False)

        assert cache_dest.read_bytes() == content, "downloaded bytes must match remote"
        part = tmp_path / "eggnog.db.annotcache.part"
        assert not part.exists(), ".part file must be removed after successful download"

    def test_404_on_both_warns_and_exits_zero(
        self,
        tmp_path: Path,
        local_server: tuple[str, dict],
        capsys: pytest.CaptureFixture,
    ) -> None:
        """SCENARIO-404-BOTH: neither plain nor .gz URL is available.

        The function must:
          - Return normally (not raise).
          - Print a yellow WARNING to *stderr* mentioning annotcache.
          - Leave no cache file on disk.

        At scale: the annotcache is optional; a missing artefact on the data
        server must not break the download script for users who want the other
        databases.
        """
        base_url, routes = local_server
        # No routes configured → handler returns 404 for every path.

        # Must not raise.
        download_annotcache(base_url, str(tmp_path), None, False, False)

        captured = capsys.readouterr()
        combined = (captured.out + captured.err).lower()
        assert "annotcache" in combined, (
            "Warning must mention 'annotcache'; got stderr={!r} stdout={!r}".format(
                captured.err, captured.out
            )
        )
        assert not (tmp_path / "eggnog.db.annotcache").exists(), (
            "No cache file must exist after a 404-on-both run"
        )

    def test_stream_interrupt_removes_part(
        self,
        tmp_path: Path,
        local_server: tuple[str, dict],
    ) -> None:
        """SCENARIO-INTERRUPT: server closes connection mid-stream.

        The function must raise (propagating the truncation error) and the
        ``.part`` temporary file must be removed before the exception reaches
        the caller.  The final cache file must NOT exist.

        At scale: a flaky CDN or a network dropout must never leave a
        silently-truncated cache on disk that the annotator would load as
        valid.
        """
        base_url, routes = local_server
        routes["/eggnog.db.annotcache"] = _INTERRUPT  # type: ignore[assignment]

        cache_dest = tmp_path / "eggnog.db.annotcache"
        part_file = tmp_path / "eggnog.db.annotcache.part"

        with pytest.raises(Exception):
            download_annotcache(base_url, str(tmp_path), None, False, False)

        assert not part_file.exists(), (
            ".part file must be removed after a mid-stream interrupt"
        )
        assert not cache_dest.exists(), (
            "Final cache file must not exist after an interrupted download"
        )

    def test_gz_fallback_success(
        self,
        tmp_path: Path,
        local_server: tuple[str, dict],
    ) -> None:
        """SCENARIO-GZ-OK: plain URL returns 404; .gz URL returns 200.

        The function must decompress the ``.gz`` stream into the final
        ``eggnog.db.annotcache`` file (uncompressed bytes).  The ``.gz``
        temporary download must be removed.

        At scale: some release mirrors only ship the compressed variant to
        save bandwidth; the downloader must handle this transparently.
        """
        base_url, routes = local_server

        original_content = b"C" * 3_000
        gz_buf = io.BytesIO()
        with gzip.GzipFile(fileobj=gz_buf, mode="wb") as gz_f:
            gz_f.write(original_content)
        gz_content = gz_buf.getvalue()

        # Plain URL → 404; .gz URL → compressed content.
        routes["/eggnog.db.annotcache.gz"] = gz_content

        download_annotcache(base_url, str(tmp_path), None, False, False)

        cache_dest = tmp_path / "eggnog.db.annotcache"
        assert cache_dest.exists(), "Final cache file must exist after .gz fallback"
        assert cache_dest.read_bytes() == original_content, (
            "Decompressed content must match the original uncompressed bytes"
        )
        # .gz artefact must be cleaned up.
        assert not (tmp_path / "eggnog.db.annotcache.gz").exists(), (
            ".gz file must be removed after decompression"
        )

    def test_gz_only_server_does_not_download_twice(
        self, local_server, tmp_path: Path, capsys
    ) -> None:
        """With only the .gz on the server, an installed file is kept unless forced."""
        base_url, routes = local_server
        routes["/eggnog.db.annotcache.gz"] = gzip.compress(b"new")
        cache_dest = tmp_path / "eggnog.db.annotcache"
        cache_dest.write_bytes(b"installed")

        download_annotcache(base_url, str(tmp_path), None, False, False)
        assert cache_dest.read_bytes() == b"installed"

        download_annotcache(base_url, str(tmp_path), None, False, True)
        assert cache_dest.read_bytes() == b"new"
