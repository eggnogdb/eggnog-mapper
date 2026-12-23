"""Unit tests for eggnogmapper.annotation.annotcache.identity.

Covers:
  file_sha256
    T-sha256-1  Known-content file returns the expected hex digest.
    T-sha256-2  Missing file raises FileNotFoundError.
    T-sha256-3  Empty file returns the well-known SHA-256 of empty bytes.

  fingerprint_db — core cases
    A   Deterministic: two calls on the same file return identical hex.
    B   Content change detected: overwrite a byte at offset 100 → different fp.
    C   Size change detected: append 1 byte → different fp.
    D   Non-existent path raises FileNotFoundError.
    E   No sidecar file required (tmpfile in an otherwise-empty dir works).
    F   Performance: fingerprint of a small tmpfile completes in < 1 s.

  fingerprint_db — owner failure-mode surrogates
    G   "Stale sidecar / new DB" surrogate:
        build cache_meta with fingerprint=A over a tmpfile DB, then modify
        a byte → runtime fingerprint B ≠ A → gate returns
        REASON_EGGNOG_DB_FINGERPRINT_MISMATCH.
    H   "Existing DB without sidecar" surrogate:
        compute fingerprint on a bare tmpfile (no .sha256 neighbour),
        store in cache_meta, re-compute at runtime, confirm match.

  resolve_obo_sha256
    T-obo-1  None path → None.
    T-obo-2  Missing file → None.
    T-obo-3  Existing file → 64-char hex.
"""

import hashlib
import os
import sqlite3
import time

import pytest

from eggnogmapper.annotation.annotcache.identity import (
    _mask_header_block,
    file_sha256,
    fingerprint_db,
    resolve_obo_sha256,
)
from eggnogmapper.annotation.annotcache.meta import (
    CacheMeta,
    GateInputs,
    REASON_EGGNOG_DB_FINGERPRINT_MISMATCH,
    _evaluate_gate,
)
from eggnogmapper.annotation.annotcache.version import (
    ANNOT_CACHE_LOGIC_VERSION,
    ANNOT_CACHE_SCHEMA_VERSION,
)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _write_file(path: str, content: bytes) -> None:
    with open(path, "wb") as fh:
        fh.write(content)


def _expected_sha256(content: bytes) -> str:
    return hashlib.sha256(content).hexdigest()


def _make_cache_meta(fp: str) -> CacheMeta:
    """Build a minimal CacheMeta with the given eggnog_db_fingerprint."""
    return CacheMeta(
        schema_version=ANNOT_CACHE_SCHEMA_VERSION,
        logic_version=ANNOT_CACHE_LOGIC_VERSION,
        source_mode="tsv-shards",
        source_fingerprint="c" * 64,
        build_date="2026-12-23T00:00:00Z",
        db_version="5.0.2",
        eggnog_db_fingerprint=fp,
        obo_sha256="a" * 64,
        tax_scope="auto",
        donor_pool="closest",
        target_orthologs="all",
        go_namespace_split=True,
        row_count=1,
        mapper_version_at_build="3.0.1",
    )


def _make_gate_inputs(fp: str) -> GateInputs:
    """Build a GateInputs with the given eggnog_db_fingerprint (all else OK)."""
    return GateInputs(
        tax_scope="auto",
        donor_pool="closest",
        target_orthologs="all",
        target_taxa=None,
        excluded_taxa=None,
        go_namespace_split=True,
        obo_sha256="a" * 64,
        eggnog_db_fingerprint=fp,
        report_orthologs=False,
        pfam_realign="none",
        md5=False,
    )


# ---------------------------------------------------------------------------
# file_sha256 tests
# ---------------------------------------------------------------------------


def test_file_sha256_known_content(tmp_path):
    """T-sha256-1: file_sha256 matches hashlib on known content."""
    content = b"hello annotation cache\n"
    p = tmp_path / "test.bin"
    _write_file(str(p), content)
    assert file_sha256(str(p)) == _expected_sha256(content)


def test_file_sha256_missing_file(tmp_path):
    """T-sha256-2: file_sha256 on a non-existent path raises FileNotFoundError."""
    with pytest.raises(FileNotFoundError):
        file_sha256(str(tmp_path / "missing.db"))


def test_file_sha256_empty_file(tmp_path):
    """T-sha256-3: file_sha256 of an empty file matches SHA-256 of empty bytes."""
    p = tmp_path / "empty.bin"
    _write_file(str(p), b"")
    assert file_sha256(str(p)) == _expected_sha256(b"")


# ---------------------------------------------------------------------------
# fingerprint_db — core cases
# ---------------------------------------------------------------------------


def test_fingerprint_db_deterministic(tmp_path):
    """A: Two consecutive calls on the same file return the same fingerprint."""
    p = tmp_path / "eggnog.db"
    _write_file(str(p), b"deterministic db content " * 500)
    fp1 = fingerprint_db(str(p))
    fp2 = fingerprint_db(str(p))
    assert fp1 == fp2
    assert len(fp1) == 16
    assert all(c in "0123456789abcdef" for c in fp1)


def test_fingerprint_db_content_change(tmp_path):
    """B: Overwriting a byte at offset 100 (within the offset-0 block) changes fp."""
    content = bytearray(b"original db payload " * 1000)
    p = tmp_path / "eggnog.db"
    _write_file(str(p), bytes(content))
    fp_original = fingerprint_db(str(p))

    # Modify byte at offset 100 — within the first 4096-byte block (offset 0).
    content[100] ^= 0xFF
    _write_file(str(p), bytes(content))
    fp_modified = fingerprint_db(str(p))

    assert fp_original != fp_modified


def test_fingerprint_db_size_change(tmp_path):
    """C: Appending 1 byte to the file produces a different fingerprint."""
    content = b"size-sensitive content " * 200
    p = tmp_path / "eggnog.db"
    _write_file(str(p), content)
    fp_before = fingerprint_db(str(p))

    with open(str(p), "ab") as fh:
        fh.write(b"\x00")
    fp_after = fingerprint_db(str(p))

    assert fp_before != fp_after


def test_fingerprint_db_missing_file(tmp_path):
    """D: fingerprint_db on a non-existent path raises FileNotFoundError."""
    with pytest.raises(FileNotFoundError):
        fingerprint_db(str(tmp_path / "nonexistent.db"))


def test_fingerprint_db_no_sidecar_needed(tmp_path):
    """E: fingerprint_db works on a tmpfile in an empty dir — no sidecar required.

    Verifies that the self-fingerprint approach places no requirement on any
    external file (e.g. <db>.sha256) next to the DB.
    """
    # tmp_path is an otherwise-empty directory at this point.
    p = tmp_path / "eggnog.db"
    _write_file(str(p), b"standalone db " * 100)

    # Confirm no neighbour files exist.
    neighbours = [f for f in tmp_path.iterdir() if f != p]
    assert neighbours == [], f"Unexpected files: {neighbours}"

    fp = fingerprint_db(str(p))
    assert len(fp) == 16

    # Still no neighbour files after the call.
    neighbours_after = [f for f in tmp_path.iterdir() if f != p]
    assert neighbours_after == []


def test_fingerprint_db_performance(tmp_path):
    """F: fingerprint_db on a small file completes in well under 1 second."""
    content = b"perf test payload " * 10_000
    p = tmp_path / "eggnog.db"
    _write_file(str(p), content)

    start = time.monotonic()
    fingerprint_db(str(p))
    elapsed = time.monotonic() - start

    assert elapsed < 1.0, f"fingerprint_db took {elapsed:.3f}s (expected < 1s)"


# ---------------------------------------------------------------------------
# fingerprint_db — owner failure-mode surrogates
# ---------------------------------------------------------------------------


def test_fingerprint_db_stale_cache_meta_detected(tmp_path):
    """G: "Stale sidecar / new DB" surrogate.

    Build a CacheMeta with fingerprint=A for a tmpfile DB.  Then modify a
    byte at the start of the file (new content, same size).  The runtime
    fingerprint B should differ from A, and the gate should return
    REASON_EGGNOG_DB_FINGERPRINT_MISMATCH.

    This mirrors the failure mode where eggnog.db is replaced but an old
    external sidecar file is left in place.  Under the self-fingerprint
    scheme the gate detects the swap without any sidecar.
    """
    content = bytearray(b"original db bytes " * 300)
    p = tmp_path / "eggnog.db"
    _write_file(str(p), bytes(content))

    fp_original = fingerprint_db(str(p))
    meta = _make_cache_meta(fp_original)

    # Simulate replacing eggnog.db: modify a byte at offset 0.
    content[0] ^= 0xAB
    _write_file(str(p), bytes(content))

    fp_new = fingerprint_db(str(p))
    assert fp_new != fp_original, "Modified DB must produce a different fingerprint"

    runtime = _make_gate_inputs(fp_new)
    result = _evaluate_gate(meta, runtime)
    assert result.usable is False
    assert result.reason == REASON_EGGNOG_DB_FINGERPRINT_MISMATCH


def test_fingerprint_db_existing_db_no_sidecar_cache_works(tmp_path):
    """H: "Existing DB without sidecar" surrogate.

    Compute the fingerprint of a bare tmpfile DB (no .sha256 neighbour),
    store it in a CacheMeta, re-compute it as the runtime fingerprint, and
    confirm the gate passes — demonstrating that the cache works for existing
    3.0 users who have eggnog.db but no external sidecar file.
    """
    content = b"existing user db content " * 400
    p = tmp_path / "eggnog.db"
    _write_file(str(p), content)

    # Confirm no sidecar exists.
    sidecar = tmp_path / "eggnog.db.sha256"
    assert not sidecar.exists(), "Sidecar must not exist for this test to be valid"

    fp = fingerprint_db(str(p))
    meta = _make_cache_meta(fp)

    # Simulate emapper startup: re-compute the fingerprint from the same DB.
    fp_runtime = fingerprint_db(str(p))
    runtime = _make_gate_inputs(fp_runtime)

    result = _evaluate_gate(meta, runtime)
    assert result.usable is True
    assert result.reason == "ok"

    # Confirm still no sidecar was created.
    assert not sidecar.exists()


# ---------------------------------------------------------------------------
# resolve_obo_sha256 tests
# ---------------------------------------------------------------------------


def test_resolve_obo_sha256_none_path():
    """T-obo-1: resolve_obo_sha256 returns None for None path."""
    assert resolve_obo_sha256(None) is None


def test_resolve_obo_sha256_missing_file(tmp_path):
    """T-obo-2: resolve_obo_sha256 returns None for a missing file."""
    result = resolve_obo_sha256(str(tmp_path / "go-basic.obo"))
    assert result is None


def test_resolve_obo_sha256_existing_file(tmp_path):
    """T-obo-3: resolve_obo_sha256 returns a 64-char SHA-256 for an existing file."""
    content = b"format-version: 1.2\n[Term]\nid: GO:0000001\n"
    obo_file = tmp_path / "go-basic.obo"
    _write_file(str(obo_file), content)
    result = resolve_obo_sha256(str(obo_file))
    assert result == _expected_sha256(content)
    assert len(result) == 64


# ---------------------------------------------------------------------------
# EMCACHE_IDv2 — header masking tests
# ---------------------------------------------------------------------------


def test_fingerprint_stable_under_header_bookkeeping_changes(tmp_path):
    """EMCACHE_IDv2: journal-mode toggles do not invalidate the fingerprint.

    SQLite's file change counter and journal-mode fields (bytes 18-19, 24-27,
    28-31, 32-35, 36-39, 52-55, 92-95, 96-99) are bumped on every write
    transaction regardless of data changes.  EMCACHE_IDv2 masks those bytes
    before hashing the offset-0 block, so toggling the journal mode must not
    change the fingerprint.

    At full scale (22 GB eggnog.db), a PRAGMA journal_mode=OFF issued before
    annotation starts would previously invalidate the cache on the very first
    run; this test guards against that regression.
    """
    db_path = str(tmp_path / "test.db")

    # Build a minimal DB with a known row.
    con = sqlite3.connect(db_path)
    con.execute("CREATE TABLE t (id INTEGER PRIMARY KEY, val TEXT)")
    con.execute("INSERT INTO t VALUES (1, 'alpha')")
    con.commit()
    con.close()

    fingerprint_1 = fingerprint_db(db_path)

    # Cycle journal modes — changes mutable header bytes without touching data.
    con = sqlite3.connect(db_path)
    con.execute("PRAGMA journal_mode=DELETE")
    con.execute("PRAGMA journal_mode=WAL")
    con.execute("PRAGMA journal_mode=OFF")
    con.close()

    fingerprint_2 = fingerprint_db(db_path)

    assert fingerprint_1 == fingerprint_2, (
        "EMCACHE_IDv2 header masking must absorb journal-mode toggle; "
        f"got {fingerprint_1!r} vs {fingerprint_2!r}"
    )

    # Now insert a real data row — the fingerprint MUST change.
    con = sqlite3.connect(db_path)
    con.execute("INSERT INTO t VALUES (2, 'beta')")
    con.commit()
    con.close()

    fingerprint_3 = fingerprint_db(db_path)

    assert fingerprint_3 != fingerprint_1, (
        "A genuine data change must still produce a different fingerprint "
        f"(got {fingerprint_3!r} == {fingerprint_1!r})"
    )


def test_fingerprint_masks_specific_bytes(tmp_path):
    """EMCACHE_IDv2: _mask_header_block zeros exactly the documented byte ranges.

    Verifies that the ranges listed in _HEADER_MUTABLE_RANGES are zeroed and
    that every other byte in the 4096-byte block is preserved verbatim.
    """
    from eggnogmapper.annotation.annotcache.identity import _HEADER_MUTABLE_RANGES

    # Build a 4 KiB buffer filled with a non-zero sentinel pattern so that
    # any accidental zeroing elsewhere is immediately visible.
    pattern = bytes(range(256)) * 16  # 4096 bytes, cyclic 0x00–0xFF
    assert len(pattern) == 4096

    masked = _mask_header_block(pattern)
    assert len(masked) == len(pattern), "Block length must be preserved"

    # Collect every byte index that falls inside a mutable range.
    mutable_indices: set[int] = set()
    for start, end in _HEADER_MUTABLE_RANGES:
        mutable_indices.update(range(start, min(end, len(pattern))))

    for i in range(len(pattern)):
        if i in mutable_indices:
            assert masked[i] == 0x00, (
                f"Byte {i} is in a mutable range and must be zeroed; got {masked[i]:#04x}"
            )
        else:
            assert masked[i] == pattern[i], (
                f"Byte {i} is outside mutable ranges and must be unchanged; "
                f"got {masked[i]:#04x}, expected {pattern[i]:#04x}"
            )
