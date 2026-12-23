"""Unit tests for the sidecar source adapter and PlainWriter round-trip.

Creates a 3-row in-memory SQLite DB that mimics the website sidecar
schema, serialises it to a tmpfile, then:

  1. Runs ``build_from_sidecar`` to produce a plain-SQLite cache.
  2. Opens the cache via ``AnnotCache.open``.
  3. Verifies that each of the 3 seed_ids can be looked up and that
     the values round-trip correctly.

Sidecar schema (per design §3.2 and sidecar_source.py):
  annotations(
      id INTEGER PRIMARY KEY,
      ogs TEXT, tax_ceiling TEXT, donor_lineage TEXT, cog_cat TEXT,
      pname TEXT, go TEXT, ec TEXT, ko TEXT, pathway TEXT, module TEXT,
      reaction TEXT, rclass TEXT, brite TEXT, tc TEXT, cazy TEXT,
      bigg TEXT, pfam TEXT, conf TEXT,
      -- website-only curated overlays (ignored by builder):
      cur_go TEXT, cur_ko TEXT, cur_pathway TEXT,
      cur_module TEXT, cur_ec TEXT, cur_cazy TEXT
  )

Biological validation note:
  The toy rows include real OG identifiers and real GO terms so that any
  column-order regression produces obviously wrong biological output.
"""

from __future__ import annotations

import os
import sqlite3
import tempfile
from pathlib import Path
from typing import Optional

import pytest

from eggnogmapper.annotation.annotcache.reader import AnnotCache


# ---------------------------------------------------------------------------
# Toy sidecar fixture

_SIDECAR_DDL = (
    "CREATE TABLE annotations ("
    "id INTEGER PRIMARY KEY, "
    "ogs TEXT, tax_ceiling TEXT, donor_lineage TEXT, cog_cat TEXT, "
    "pname TEXT, go TEXT, ec TEXT, ko TEXT, pathway TEXT, module TEXT, "
    "reaction TEXT, rclass TEXT, brite TEXT, tc TEXT, cazy TEXT, "
    "bigg TEXT, pfam TEXT, conf TEXT, "
    "cur_go TEXT, cur_ko TEXT, cur_pathway TEXT, "
    "cur_module TEXT, cur_ec TEXT, cur_cazy TEXT"
    ")"
)

# 3 rows: one fully annotated, one partially annotated, one all-NULL.
_SIDECAR_ROWS = [
    # (id, ogs, tax_ceiling, donor_lineage, cog_cat, pname, go, ec, ko,
    #  pathway, module, reaction, rclass, brite, tc, cazy, bigg, pfam, conf,
    #  cur_go, cur_ko, cur_pathway, cur_module, cur_ec, cur_cazy)
    (
        1001,
        "COG0012@131567|S-5",
        "Prokaryota",
        "1;131567;2",
        "COG0012",
        "MnmE",
        "GO:0005524,GO:0046872",
        "3.6.5.-",
        "K03501",
        "00230",
        "M00050",
        None,
        None,
        "00001",
        None,
        None,
        None,
        "TRAFAC_GTP_II_79_216",
        "hh-hhh--h---h",
        # cur_* columns
        None, None, None, None, None, None,
    ),
    (
        2002,
        "P53@33154|A-1",
        "Eukaryota",
        "1;131567;2759;33154",
        "S",
        "TP53",
        "GO:0000978,GO:0005634",
        None,          # absent ec
        "K04451",
        "04010,04115",
        None,
        None,
        None,
        "00001,03000",
        None,
        None,
        None,
        "P53_75_260",
        "hl-mm---m---h",
        None, None, None, None, None, None,
    ),
    (
        3003,
        None,     # no OG assignment (outcome-b style row)
        "Eukaryota",
        "1;131567;2759",
        None,
        None,
        None,
        None,
        None,
        None,
        None,
        None,
        None,
        None,
        None,
        None,
        None,
        None,
        None,
        None, None, None, None, None, None,
    ),
]

_EXPECTED_IDS = {1001, 2002, 3003}


# ---------------------------------------------------------------------------
# Fixtures


@pytest.fixture
def sidecar_db_path(tmp_path: Path) -> Path:
    """Write the toy sidecar rows to a real SQLite file and return its path."""
    sidecar = tmp_path / "eggnog-annotations.db"
    conn = sqlite3.connect(str(sidecar))
    conn.execute(_SIDECAR_DDL)
    conn.executemany(
        "INSERT INTO annotations VALUES (" + ", ".join("?" * 25) + ")",
        _SIDECAR_ROWS,
    )
    conn.commit()
    conn.close()
    return sidecar


@pytest.fixture
def sidecar_cache_path(tmp_path: Path, sidecar_db_path: Path) -> Path:
    """Build a plain-SQLite cache from the toy sidecar and return its path."""
    from eggnogmapper.annotation.annotcache.builder.writer import PlainWriter
    from eggnogmapper.annotation.annotcache.builder.sidecar_source import stream_sidecar

    out_path = tmp_path / "toy_sidecar.annotcache"

    meta: dict[str, str] = {
        "schema_version": "1",
        "logic_version": "1",
        "source_mode": "website-sidecar",
        "source_fingerprint": "cc" * 32,
        "source_description": str(sidecar_db_path),
        "build_date": "2026-12-23T00:00:00Z",
        "db_version": "5.0.2",
        "eggnog_db_fingerprint": "aa" * 8,
        "obo_sha256": "bb" * 32,
        "tax_scope": "auto",
        "donor_pool": "closest",
        "target_orthologs": "all",
        "go_namespace_split": "true",
        "mapper_version_at_build": "3.0.1",
    }

    with PlainWriter(str(out_path), tmp_dir=str(tmp_path), meta_dict=meta) as writer:
        for seed_id, row in stream_sidecar(str(sidecar_db_path)):
            writer.add_row(seed_id, row.as_tuple())

    return out_path


# ---------------------------------------------------------------------------
# Tests


class TestSidecarSourceStreaming:
    """Verify the sidecar source streams correctly."""

    def test_yields_all_rows(self, sidecar_db_path: Path) -> None:
        """stream_sidecar must yield exactly 3 rows from the toy sidecar."""
        from eggnogmapper.annotation.annotcache.builder.sidecar_source import (
            stream_sidecar,
        )

        rows = list(stream_sidecar(str(sidecar_db_path)))
        assert len(rows) == 3

    def test_seed_ids_in_order(self, sidecar_db_path: Path) -> None:
        """Rows must be yielded in ascending id order."""
        from eggnogmapper.annotation.annotcache.builder.sidecar_source import (
            stream_sidecar,
        )

        ids = [seed_id for seed_id, _ in stream_sidecar(str(sidecar_db_path))]
        assert ids == sorted(ids)
        assert set(ids) == _EXPECTED_IDS

    def test_null_propagated(self, sidecar_db_path: Path) -> None:
        """NULL columns in the sidecar must arrive as None in CacheRow."""
        from eggnogmapper.annotation.annotcache.builder.sidecar_source import (
            stream_sidecar,
        )

        for seed_id, row in stream_sidecar(str(sidecar_db_path)):
            if seed_id == 2002:
                # ec is NULL in the fixture for seed 2002.
                assert row.ec is None, f"Expected None for ec, got {row.ec!r}"
                break
        else:
            pytest.fail("seed_id=2002 not found in streamed rows")

    def test_read_only_no_write(self, sidecar_db_path: Path) -> None:
        """Opening the sidecar via stream_sidecar must not modify the file."""
        from eggnogmapper.annotation.annotcache.builder.sidecar_source import (
            stream_sidecar,
        )

        mtime_before = sidecar_db_path.stat().st_mtime
        # Exhaust the generator.
        list(stream_sidecar(str(sidecar_db_path)))
        mtime_after = sidecar_db_path.stat().st_mtime
        assert mtime_after == mtime_before, (
            "sidecar_source modified the sidecar file (mtime changed)"
        )


class TestSidecarCacheContent:
    """Verify correct data is stored in the cache built from sidecar."""

    def test_expected_seed_ids(self, sidecar_cache_path: Path) -> None:
        """Cache must contain exactly the 3 seed_ids from the toy sidecar."""
        conn = sqlite3.connect(str(sidecar_cache_path))
        try:
            ids = {
                r[0]
                for r in conn.execute("SELECT seed_id FROM cache").fetchall()
            }
        finally:
            conn.close()
        assert ids == _EXPECTED_IDS

    def test_null_stored_as_null(self, sidecar_cache_path: Path) -> None:
        """Sidecar NULLs must be stored as SQL NULL in the cache (not '-')."""
        conn = sqlite3.connect(str(sidecar_cache_path))
        try:
            row = conn.execute(
                "SELECT ec FROM cache WHERE seed_id = 2002"
            ).fetchone()
        finally:
            conn.close()
        assert row is not None
        assert row[0] is None, f"Expected NULL for ec, got {row[0]!r}"

    def test_string_field_preserved(self, sidecar_cache_path: Path) -> None:
        """Non-NULL sidecar fields must be stored verbatim in the cache."""
        conn = sqlite3.connect(str(sidecar_cache_path))
        try:
            row = conn.execute(
                "SELECT ogs, pname, ko, conf FROM cache WHERE seed_id = 1001"
            ).fetchone()
        finally:
            conn.close()
        assert row is not None
        ogs, pname, ko, conf = row
        assert ogs == "COG0012@131567|S-5"
        assert pname == "MnmE"
        assert ko == "K03501"
        assert conf == "hh-hhh--h---h"

    def test_all_null_row_stored(self, sidecar_cache_path: Path) -> None:
        """seed_id=3003 (all-NULL annotations) must be present with NULLs."""
        conn = sqlite3.connect(str(sidecar_cache_path))
        try:
            row = conn.execute(
                "SELECT ogs, go, ko, pfam FROM cache WHERE seed_id = 3003"
            ).fetchone()
        finally:
            conn.close()
        assert row is not None, "seed_id=3003 (all-NULL row) not found in cache"
        for val in row:
            assert val is None, f"Expected NULL for all-null row field, got {val!r}"

    def test_meta_source_mode(self, sidecar_cache_path: Path) -> None:
        """meta.source_mode must be 'website-sidecar'."""
        conn = sqlite3.connect(str(sidecar_cache_path))
        try:
            mode = conn.execute(
                "SELECT value FROM meta WHERE key = 'source_mode'"
            ).fetchone()[0]
        finally:
            conn.close()
        assert mode == "website-sidecar"


class TestAnnotCacheReaderIntegration:
    """Round-trip tests via the AnnotCache reader.

    These tests exercise the PlainWriter end-to-end and verify round-trip
    reads via AnnotCache.  They cover column-order correctness, the
    NULL→"-" re-expansion the reader performs, and bulk-lookup correctness.
    """

    def test_lookup_seed_1001(self, sidecar_cache_path: Path) -> None:
        """AnnotCache.lookup(1001) must return a CachedRow with correct values."""
        with AnnotCache.open(str(sidecar_cache_path)) as cache:
            assert cache is not None
            row = cache.lookup(1001)
            assert row is not None
            assert row.ogs == "COG0012@131567|S-5"
            assert row.pname == "MnmE"
            assert row.ko == "K03501"
            assert row.conf == "hh-hhh--h---h"

    def test_lookup_null_ec_becomes_dash(self, sidecar_cache_path: Path) -> None:
        """Reader must return '-' for NULL ec (NULL→'-' re-expansion)."""
        with AnnotCache.open(str(sidecar_cache_path)) as cache:
            assert cache is not None
            row = cache.lookup(2002)
            assert row is not None
            assert row.ec == "-", (
                f"Reader should return '-' for NULL ec, got {row.ec!r}"
            )

    def test_lookup_absent_seed(self, sidecar_cache_path: Path) -> None:
        """Lookup of an uncovered seed_id must return None."""
        with AnnotCache.open(str(sidecar_cache_path)) as cache:
            assert cache is not None
            row = cache.lookup(99999)
            assert row is None, f"Expected None for uncovered seed, got {row!r}"

    def test_lookup_bulk(self, sidecar_cache_path: Path) -> None:
        """lookup_bulk must return all 3 expected seeds."""
        with AnnotCache.open(str(sidecar_cache_path)) as cache:
            assert cache is not None
            result = cache.lookup_bulk(_EXPECTED_IDS)
            assert set(result.keys()) == _EXPECTED_IDS


def test_meta_does_not_store_local_paths(sidecar_db_path, tmp_path) -> None:
    """The cache is published: its meta must not reveal the build machine's paths."""
    import sqlite3

    from eggnogmapper.annotation.annotcache.builder.cli import build_from_sidecar

    db = tmp_path / "eggnog.db"
    conn = sqlite3.connect(db)
    conn.execute("CREATE TABLE version (v TEXT)")
    conn.commit()
    conn.close()
    obo = tmp_path / "go-basic.obo"
    obo.write_text("format-version: 1.2\n")
    out = tmp_path / "out.annotcache"
    build_from_sidecar(
        str(sidecar_db_path),
        str(out),
        eggnog_db=str(db),
        obo=str(obo),
        db_version="7.0.0",
        tmp_dir=str(tmp_path),
    )
    conn = sqlite3.connect(f"file:{out}?mode=ro", uri=True)
    values = [v for (v,) in conn.execute("SELECT value FROM meta")]
    conn.close()
    assert values
    assert not [v for v in values if "/" in v]
