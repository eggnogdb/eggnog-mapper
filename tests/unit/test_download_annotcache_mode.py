"""The downloaded annotation cache can be read by the other users of the server."""

import gzip
import os

import download_eggnog_data as dl


def test_cache_from_gz_follows_the_umask(monkeypatch, tmp_path):
    def fetch(url, dest, chunk=0):
        if not url.endswith(".gz"):
            raise dl.DownloadError(f"{url} -> HTTP 404 Not Found")
        with open(dest, "wb") as out:
            out.write(gzip.compress(b"cache"))

    monkeypatch.setattr(dl, "_download_atomic", fetch)
    old = os.umask(0o022)
    try:
        dl.download_annotcache("http://127.0.0.1:9/data", str(tmp_path), None, False, True)
    finally:
        os.umask(old)
    cache = tmp_path / "eggnog.db.annotcache"
    assert cache.read_bytes() == b"cache"
    assert cache.stat().st_mode & 0o777 == 0o644
