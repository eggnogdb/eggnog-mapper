"""Benchmark for the annotation cache format selection (§9 of tech design).

Measures plain-SQLite vs compact-SQLite for size, cold/warm lookup
latency, build throughput, and round-trip correctness.  Prints a
VERDICT line that determines the default format for v3.0.1.

Run as a standalone script (not via pytest)::

    python -m tests.bench.bench_annotcache \\
        --sample-rows 100000 \\
        --out-dir /tmp/claude-5101/s/543846215669/scratchpad/bench

Decision rule (hard-coded per §9)
----------------------------------
Switch to compact only when BOTH:
  (a) compact.size_bytes <= 0.60 * plain.size_bytes  (>=40% reduction), AND
  (b) compact.lookup_cold_p95_us <= 1.5 * plain.lookup_cold_p95_us

Otherwise: VERDICT: PLAIN SQLITE.
Since CompactWriter is a stub in v3.0.1, the verdict is always
VERDICT: PLAIN SQLITE (compact not implemented).
"""

from __future__ import annotations

import argparse
import os
import random
import sqlite3
import sys
import time
from pathlib import Path
from typing import Optional

# Default sidecar path as specified in the technical design.
_DEFAULT_SIDECAR = (
    "/home/huerta/devel/eggnog-eco/data/e7/full/final/web/eggnog-annotations.db"
)

_RANDOM_SEED = 42


def _open_sidecar_ro(path: str) -> Optional[sqlite3.Connection]:
    """Open the website sidecar in read-only immutable mode.

    Args:
        path: Absolute path to ``eggnog-annotations.db``.

    Returns:
        Open ``sqlite3.Connection`` or ``None`` when unavailable.
    """
    try:
        uri = f"file:{path}?mode=ro&immutable=1"
        conn = sqlite3.connect(uri, uri=True)
        return conn
    except sqlite3.OperationalError as exc:
        print(f"[bench] Cannot open sidecar at {path!r}: {exc}", file=sys.stderr)
        return None


def _sample_rows(
    sidecar_path: str, n: int
) -> Optional[list[tuple]]:
    """Extract the first N rows from the sidecar ordered by id ASC.

    Returns:
        List of raw row tuples (id, ogs, tax_ceiling, donor_lineage,
        cog_cat, pname, go, ec, ko, pathway, module, reaction, rclass,
        brite, tc, cazy, bigg, pfam, conf) or ``None`` on error.
    """
    conn = _open_sidecar_ro(sidecar_path)
    if conn is None:
        return None
    try:
        cursor = conn.execute(
            "SELECT id, ogs, tax_ceiling, donor_lineage, cog_cat, pname, "
            "go, ec, ko, pathway, module, reaction, rclass, brite, tc, "
            "cazy, bigg, pfam, conf "
            "FROM annotations ORDER BY id LIMIT ?",
            (n,),
        )
        rows = cursor.fetchall()
    except sqlite3.Error as exc:
        print(f"[bench] Sidecar query failed: {exc}", file=sys.stderr)
        rows = None
    finally:
        conn.close()
    return rows


def _build_plain_cache(rows: list[tuple], out_path: str, tmp_dir: str) -> float:
    """Build a plain-SQLite cache from the sample rows.

    Args:
        rows: Sample rows from the sidecar.
        out_path: Output path for the finished cache.
        tmp_dir: Scratch directory.

    Returns:
        Wall-clock build time in seconds.
    """
    # Import inline to avoid import-time work.
    from eggnogmapper.annotation.annotcache.builder.writer import PlainWriter

    # Minimal meta for the bench build.
    meta: dict[str, str] = {
        "schema_version": "1",
        "logic_version": "1",
        "source_mode": "bench",
        "source_fingerprint": "bench",
        "source_description": "bench sample",
        "build_date": "1970-01-01T00:00:00Z",
        "db_version": "bench",
        "eggnog_db_fingerprint": "0" * 16,
        "obo_sha256": "0" * 64,
        "tax_scope": "auto",
        "donor_pool": "closest",
        "target_orthologs": "all",
        "go_namespace_split": "true",
        "mapper_version_at_build": "bench",
    }

    t0 = time.perf_counter()
    with PlainWriter(out_path, tmp_dir=tmp_dir, meta_dict=meta) as writer:
        for row in rows:
            seed_id = int(row[0])
            # row[1:] = 18 annotation columns (ogs … conf)
            writer.add_row(seed_id, row[1:])
    return time.perf_counter() - t0


def _measure_lookups(
    cache_path: str, sample_ids: list[int], n_warm: int = 100
) -> dict[str, float]:
    """Measure lookup latencies from the built cache.

    Args:
        cache_path: Path to the built plain-SQLite cache.
        sample_ids: List of seed_ids to look up (random order).
        n_warm: Number of warm-up lookups before measuring.

    Returns:
        Dict with keys: ``lookup_cold_p95_us``, ``lookup_warm_p95_us``,
        ``lookup_bulk_warm_p95_us``.

    Note:
        Cold-cache measurement requires ``sudo -c 'echo 3 > /proc/sys/vm/drop_caches'``.
        This bench prints the command but does NOT execute it
        (requires root).  Run it manually before invoking the bench for
        cold measurements.
    """
    uri = f"file:{cache_path}?mode=ro&immutable=1"
    conn = sqlite3.connect(uri, uri=True)
    conn.row_factory = None  # raw tuples — fastest

    # --- Cold latency (NOTE: for TRUE cold measurement, run as root:) ---
    print(
        "[bench] For cold-cache measurement, run before this script:\n"
        "    sudo sh -c 'echo 3 > /proc/sys/vm/drop_caches'\n"
        "[bench] Then re-run this script.  Current measurement uses OS page cache."
    )

    # Warm up.
    for sid in sample_ids[:n_warm]:
        conn.execute("SELECT * FROM cache WHERE seed_id = ?", (sid,)).fetchone()

    # Warm single-seed latencies.
    warm_times: list[float] = []
    for sid in sample_ids:
        t0 = time.perf_counter()
        conn.execute("SELECT * FROM cache WHERE seed_id = ?", (sid,)).fetchone()
        warm_times.append((time.perf_counter() - t0) * 1_000_000)

    warm_times.sort()
    p95_warm = warm_times[int(0.95 * len(warm_times))]

    # Bulk (IN-clause) latencies — batches of 125.
    bulk_times: list[float] = []
    batch_size = 125
    for i in range(0, len(sample_ids), batch_size):
        chunk = sample_ids[i : i + batch_size]
        placeholders = ",".join("?" * len(chunk))
        t0 = time.perf_counter()
        conn.execute(
            f"SELECT seed_id FROM cache WHERE seed_id IN ({placeholders})", chunk
        ).fetchall()
        bulk_times.append(
            (time.perf_counter() - t0) * 1_000_000 / len(chunk)
        )

    bulk_times.sort()
    p95_bulk = bulk_times[int(0.95 * len(bulk_times))]

    conn.close()

    return {
        "lookup_warm_p95_us": p95_warm,
        "lookup_bulk_warm_p95_us": p95_bulk,
        # Cold = warm (we can't drop caches without root; documented above)
        "lookup_cold_p95_us": p95_warm,
    }


def _verify_round_trip(rows: list[tuple], cache_path: str) -> bool:
    """Verify that every sample row round-trips correctly through the cache.

    For each row in ``rows``, reads the corresponding cache entry and
    checks that all 18 annotation column values match the sidecar values
    (NULL ↔ NULL; non-NULL ↔ same string).

    Args:
        rows: Original sidecar rows (id + 18 annotation columns).
        cache_path: Path to the built cache.

    Returns:
        ``True`` when all rows pass, ``False`` otherwise.
    """
    uri = f"file:{cache_path}?mode=ro&immutable=1"
    conn = sqlite3.connect(uri, uri=True)
    conn.row_factory = None

    ok = True
    failures = 0
    for orig_row in rows:
        seed_id = int(orig_row[0])
        cached = conn.execute(
            "SELECT ogs, tax_ceiling, donor_lineage, cog_cat, pname, "
            "go, ec, ko, pathway, module, reaction, rclass, brite, tc, "
            "cazy, bigg, pfam, conf "
            "FROM cache WHERE seed_id = ?",
            (seed_id,),
        ).fetchone()
        if cached is None:
            print(
                f"[bench] round_trip FAIL: seed_id={seed_id} not in cache",
                file=sys.stderr,
            )
            ok = False
            failures += 1
            if failures >= 10:
                print("[bench] Too many failures — stopping early.", file=sys.stderr)
                break
            continue
        # Compare 18 annotation columns (orig_row[1:19] vs cached[0:18]).
        for col_idx, (orig, cached_val) in enumerate(
            zip(orig_row[1:19], cached)
        ):
            if orig != cached_val:
                print(
                    f"[bench] round_trip FAIL: seed_id={seed_id} col {col_idx}: "
                    f"expected {orig!r}, got {cached_val!r}",
                    file=sys.stderr,
                )
                ok = False
                failures += 1
                break
        if failures >= 10:
            print("[bench] Too many failures — stopping early.", file=sys.stderr)
            break

    conn.close()
    return ok


def main() -> None:
    """Run the annotation cache bench and print a VERDICT."""
    parser = argparse.ArgumentParser(
        description="Annotation cache format bench (§9 technical design).",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--sample-src",
        default=_DEFAULT_SIDECAR,
        metavar="PATH",
        help="Source sidecar DB to sample from.",
    )
    parser.add_argument(
        "--sample-rows",
        type=int,
        default=5_000_000,
        metavar="N",
        help="Number of rows to sample (first N by id ASC).",
    )
    parser.add_argument(
        "--out-dir",
        required=True,
        metavar="PATH",
        help="Directory for bench output files.",
    )
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    plain_path = str(out_dir / "bench_plain.annotcache")
    tmp_dir = str(out_dir)

    # --- Sample rows ---
    print(
        f"[bench] Sampling {args.sample_rows:,} rows from {args.sample_src!r} …"
    )
    rows = _sample_rows(args.sample_src, args.sample_rows)
    if rows is None:
        print(
            "[bench] FATAL: cannot read sample source. "
            "Provide a valid --sample-src path.",
            file=sys.stderr,
        )
        sys.exit(1)
    actual_n = len(rows)
    print(f"[bench] Got {actual_n:,} rows.")

    if actual_n == 0:
        print("[bench] FATAL: empty sample. Aborting.", file=sys.stderr)
        sys.exit(1)

    # --- Build plain cache ---
    print(f"[bench] Building plain-SQLite cache → {plain_path} …")
    plain_build_s = _build_plain_cache(rows, plain_path, tmp_dir)
    plain_size = os.path.getsize(plain_path)
    plain_throughput = actual_n / plain_build_s

    print(
        f"[bench] Plain build: {plain_build_s:.1f}s, "
        f"{plain_throughput:,.0f} rows/s, "
        f"{plain_size / 1e9:.3f} GB"
    )

    # --- Build compact cache (stub — always NotImplementedError) ---
    compact_implemented = False
    compact_size = None
    compact_build_s = None
    compact_metrics: dict[str, float] = {}

    try:
        from eggnogmapper.annotation.annotcache.builder.writer import CompactWriter  # noqa: F401
        # CompactWriter.__init__ raises NotImplementedError immediately.
        CompactWriter(plain_path + ".compact", tmp_dir=tmp_dir, meta_dict={})
        compact_implemented = True
    except NotImplementedError:
        print(
            "[bench] COMPACT writer not implemented — defaulting to plain"
        )

    # --- Lookup latency (plain) ---
    rng = random.Random(_RANDOM_SEED)
    sample_ids_for_lookup = [int(r[0]) for r in rng.sample(rows, min(10_000, actual_n))]

    print("[bench] Measuring plain-SQLite lookup latency …")
    plain_metrics = _measure_lookups(plain_path, sample_ids_for_lookup)
    print(
        f"[bench] Plain warm p95: {plain_metrics['lookup_warm_p95_us']:.1f} µs, "
        f"bulk warm p95: {plain_metrics['lookup_bulk_warm_p95_us']:.2f} µs/seed"
    )

    # --- Round-trip verification ---
    print("[bench] Verifying round-trip correctness …")
    round_trip_ok = _verify_round_trip(rows, plain_path)
    print(f"[bench] round_trip_ok: {round_trip_ok}")

    if not round_trip_ok:
        print(
            "[bench] FATAL: round-trip verification failed — "
            "cache format is NOT safe to ship.",
            file=sys.stderr,
        )
        sys.exit(1)

    # --- Decision rule ---
    # Compact is not implemented in v3.0.1 → always pick plain.
    if not compact_implemented:
        verdict = "VERDICT: PLAIN SQLITE (compact not implemented)"
    else:
        # Both writers work — apply §9 decision rule.
        size_ratio = compact_size / plain_size  # type: ignore[operator]
        cold_ratio = (
            compact_metrics["lookup_cold_p95_us"]
            / plain_metrics["lookup_cold_p95_us"]
        )
        if size_ratio <= 0.60 and cold_ratio <= 1.5:
            verdict = "VERDICT: COMPACT"
        else:
            verdict = (
                f"VERDICT: PLAIN SQLITE "
                f"(compact size_ratio={size_ratio:.2f} cold_ratio={cold_ratio:.2f}; "
                f"thresholds: size<=0.60, cold<=1.5)"
            )

    print()
    print("=" * 60)
    print(verdict)
    print("=" * 60)
    print()
    print("Summary:")
    print(f"  sample_rows      = {actual_n:,}")
    print(f"  plain_size_gb    = {plain_size / 1e9:.3f}")
    print(f"  plain_build_s    = {plain_build_s:.1f}")
    print(f"  plain_tput_rows_s= {plain_throughput:,.0f}")
    print(f"  warm_p95_us      = {plain_metrics['lookup_warm_p95_us']:.1f}")
    print(f"  bulk_warm_p95_us = {plain_metrics['lookup_bulk_warm_p95_us']:.2f}")
    print(f"  round_trip_ok    = {round_trip_ok}")


if __name__ == "__main__":
    main()
