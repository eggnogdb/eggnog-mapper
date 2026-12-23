"""The downloader waits while the data server has no free download slot."""

import threading
from http.server import BaseHTTPRequestHandler, HTTPServer

import pytest

import download_eggnog_data as dl
from eggnogmapper import busy_server, selftest

BODY = b"content" * 1000


@pytest.fixture()
def server():
    """HTTP server that answers each status in ``statuses`` once, then 200."""

    class Handler(BaseHTTPRequestHandler):
        def do_GET(self):
            self.server.hits += 1
            status = self.server.statuses.pop(0) if self.server.statuses else 200
            body = BODY if status == 200 else b"busy"
            self.send_response(status)
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def log_message(self, *args):
            pass

    srv = HTTPServer(("127.0.0.1", 0), Handler)
    srv.hits, srv.statuses = 0, []
    srv.url = f"http://127.0.0.1:{srv.server_port}/file"
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    yield srv
    srv.shutdown()
    srv.server_close()


@pytest.fixture()
def waits(monkeypatch):
    """Record the waits instead of sleeping."""
    done = []
    monkeypatch.setattr(busy_server.time, "sleep", done.append)
    return done


@pytest.mark.parametrize("fetch", [dl._download_atomic, dl._http_get, selftest._download])
def test_waits_and_completes(server, waits, tmp_path, fetch):
    server.statuses = [429, 503, 429]
    fetch(server.url, tmp_path / "file")
    assert (tmp_path / "file").read_bytes() == BODY
    assert waits == [30, 60, 120]
    assert [p.name for p in tmp_path.iterdir()] == ["file"]


def test_other_errors_are_not_retried(server, waits, tmp_path):
    server.statuses = [404]
    with pytest.raises(dl.DownloadError, match="HTTP 404"):
        dl._download_atomic(server.url, tmp_path / "file")
    assert (server.hits, waits) == (1, [])


def test_gives_up_in_the_end(server, waits, tmp_path):
    server.statuses = [429] * 1000
    with pytest.raises(dl.DownloadError, match="HTTP 429"):
        dl._download_atomic(server.url, tmp_path / "file")
    assert busy_server.WAIT_TOTAL <= sum(waits) < busy_server.WAIT_TOTAL + 300
    assert not list(tmp_path.iterdir())
