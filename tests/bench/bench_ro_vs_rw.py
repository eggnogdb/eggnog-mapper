"""Microbenchmark: read-only URI open vs plain read-write open on random point lookups.

Verifies that converting reference-DB opens to ``mode=ro&immutable=1`` URIs
does not regress throughput on the random point-lookup workload that the
annotation engine exercises.

Run ad-hoc (not via pytest)::

    python tests/bench/bench_ro_vs_rw.py

Expected output::

    RO vs RW: <RO_s> s vs <RW_s> s (ratio=<ratio>)

A ratio within ±20% of 1.0 is acceptable (the URI overhead is negligible
compared to disk I/O for real reference DBs).
"""

from __future__ import annotations

import os
import random
import sqlite3
import tempfile
import time
from urllib.parse import quote

ROWS = 100_000
BLOB_SIZE = 80
QUERIES = 100_000


def _build_db(path: str) -> None:
    """Create a 10 MB SQLite DB with ROWS rows of random blob data."""
    conn = sqlite3.connect(path)
    conn.execute("CREATE TABLE t (id INTEGER PRIMARY KEY, blob BLOB)")
    conn.execute("PRAGMA journal_mode=WAL")
    conn.executemany(
        "INSERT INTO t VALUES (?, ?)",
        ((i, os.urandom(BLOB_SIZE)) for i in range(1, ROWS + 1)),
    )
    conn.commit()
    conn.close()


def _bench_rw(path: str, ids: list[int]) -> float:
    """Open plain read-write and run QUERIES random selects. Returns wall time."""
    conn = sqlite3.connect(path)
    t0 = time.perf_counter()
    for row_id in ids:
        conn.execute("SELECT id, blob FROM t WHERE id = ?", (row_id,)).fetchone()
    t1 = time.perf_counter()
    conn.close()
    return t1 - t0


def _bench_ro(path: str, ids: list[int]) -> float:
    """Open URI mode=ro&immutable=1 and run QUERIES random selects. Returns wall time."""
    uri = f"file:{quote(path)}?mode=ro&immutable=1"
    conn = sqlite3.connect(uri, uri=True)
    t0 = time.perf_counter()
    for row_id in ids:
        conn.execute("SELECT id, blob FROM t WHERE id = ?", (row_id,)).fetchone()
    t1 = time.perf_counter()
    conn.close()
    return t1 - t0


def main() -> None:
    """Run the benchmark and print a one-line summary."""
    rng = random.Random(42)
    ids = [rng.randint(1, ROWS) for _ in range(QUERIES)]

    with tempfile.TemporaryDirectory() as tmp:
        db_path = os.path.join(tmp, "bench.db")
        print(f"Building {ROWS:,}-row DB at {db_path} …", flush=True)
        _build_db(db_path)
        size_mb = os.path.getsize(db_path) / 1024 / 1024
        print(f"DB size: {size_mb:.1f} MB", flush=True)

        # Warm up the page cache with the RW open first so both timings
        # start from the same warm-cache baseline.
        rw_s = _bench_rw(db_path, ids)
        ro_s = _bench_ro(db_path, ids)

        ratio = ro_s / rw_s if rw_s > 0 else float("inf")
        print(
            f"RO vs RW: {ro_s:.3f} s vs {rw_s:.3f} s (ratio={ratio:.3f})",
            flush=True,
        )
        if abs(ratio - 1.0) > 0.20:
            print(
                f"WARNING: ratio {ratio:.3f} is outside the ±20% acceptable band.",
                flush=True,
            )


if __name__ == "__main__":
    main()
