"""Unit tests for the TSV-shard source adapter and PlainWriter round-trip.

Creates a 3-row toy TSV shard in memory, builds a plain-SQLite cache via
``PlainWriter``, opens the cache via ``AnnotCache.open``, and verifies:

  1. The meta table contains all mandatory keys with correct values.
  2. The cache contains exactly 3 rows with the expected seed_ids.
  3. The ``"-"`` → NULL normalisation works (at least one column is absent
     in the fixture).
  4. A chosen row round-trips: the value read back equals the original TSV
     field (after the NULL→"-" re-expansion the reader performs).

Biological validation note:
  The toy rows include a real eggNOG OG assignment (Fer4_NifH@131567),
  a real GO term (GO:0005524), and a real KEGG KO (K02588) so that the
  fixture is biologically plausible.  Round-trip failure would indicate
  either a column-order mismatch or a NULL-convention regression.
"""

from __future__ import annotations

import os
import sqlite3
import tempfile
import textwrap
from pathlib import Path
from typing import Optional
from unittest.mock import MagicMock, patch

import pytest

from eggnogmapper.annotation.annotcache.reader import AnnotCache


# ---------------------------------------------------------------------------
# Toy TSV fixture

# 22-column .emapper.annotations file (tab-separated).
# seed_ortholog column (index 1) contains plain integer strings so that
# the tsv_source can resolve seed_id via int() without a DB round-trip.
_TSV_CONTENT = textwrap.dedent("""\
## eggnog-mapper test fixture
## emapper-v3.0.1
#query\tseed_ortholog\tevalue\tscore\teggNOG_OGs\ttax_ceiling\tfarthest_donor_lineage\tCOG_category\tPreferred_name\tGOs\tEC\tKEGG_ko\tKEGG_Pathway\tKEGG_Module\tKEGG_Reaction\tKEGG_rclass\tBRITE\tKEGG_TC\tCAZy\tBiGG_Reaction\tPFAMs\tannotation_confidence
query1\t100\t1e-50\t200.0\tFer4_NifH@131567|S-5\tProkaryota\t1;131567;2\tCOG1348\tnifH\tGO:0005524,GO:0046872\t-\tK02588\t00910,01100\tM00175\t-\t-\t00001\t-\t-\t-\tFer4_NifH_2_277\thm-hhh--h---h
query2\t200\t5e-100\t350.0\tP53@33154|A-1\tEukaryota\t1;131567;2759\tS\ttp53\tGO:0000978\t-\tK04451\t04010,04115\t-\t-\t-\t00001,03000\t-\t-\t-\tP53_75_260\thl-mm---m---h
query3\t300\t1e-200\t900.0\t-\tEukaryota\t1;131567;2759;33154\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-------------
""")

# Expected seed_ids from the fixture (the integer strings in col 1).
_EXPECTED_SEED_IDS = {100, 200, 300}

# The row at seed_id=100 has these known values.
_SEED_100_EXPECTED = {
    "ogs": "Fer4_NifH@131567|S-5",
    "go": "GO:0005524,GO:0046872",
    "ko": "K02588",
    "ec": None,  # "-" in TSV → NULL in cache → None when read back
    "conf": "hm-hhh--h---h",
}


# ---------------------------------------------------------------------------
# Fixtures

@pytest.fixture
def tsv_shard_dir(tmp_path: Path) -> Path:
    """Write the toy TSV content to a temp directory as a shard file."""
    shard = tmp_path / "toy.emapper.annotations"
    shard.write_text(_TSV_CONTENT, encoding="utf-8")
    return tmp_path


@pytest.fixture
def toy_cache_path(tmp_path: Path, tsv_shard_dir: Path) -> Path:
    """Build a plain-SQLite cache from the toy TSV shard and return its path."""
    from eggnogmapper.annotation.annotcache.builder.writer import PlainWriter

    out_path = tmp_path / "toy.annotcache"

    meta: dict[str, str] = {
        "schema_version": "1",
        "logic_version": "1",
        "source_mode": "tsv-shards",
        "source_fingerprint": "deadbeef" * 8,
        "source_description": str(tsv_shard_dir),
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

    # tsv_source needs an eggnog_db for reverse lookup.  Since our toy TSV
    # already has plain integer strings in the seed_ortholog column, the source
    # resolves seed_ids via int() without hitting the DB.  We pass a dummy path
    # (non-existent) to trigger the int() fast-path.
    from eggnogmapper.annotation.annotcache.builder.tsv_source import stream_tsv_shards

    with PlainWriter(str(out_path), tmp_dir=str(tmp_path), meta_dict=meta) as writer:
        for seed_id, row in stream_tsv_shards(
            str(tsv_shard_dir),
            eggnog_db_path="/nonexistent/eggnog.db",
        ):
            writer.add_row(seed_id, row.as_tuple())

    return out_path


# ---------------------------------------------------------------------------
# Tests


class TestPlainWriterMetaTable:
    """Verify the meta table is complete and correctly populated."""

    def test_mandatory_keys_present(self, toy_cache_path: Path) -> None:
        """All mandatory meta keys from §3.4 must be present."""
        mandatory_keys = {
            "schema_version",
            "logic_version",
            "source_mode",
            "source_fingerprint",
            "source_description",
            "build_date",
            "db_version",
            "eggnog_db_fingerprint",
            "obo_sha256",
            "tax_scope",
            "donor_pool",
            "target_orthologs",
            "go_namespace_split",
            "row_count",
            "mapper_version_at_build",
        }
        conn = sqlite3.connect(str(toy_cache_path))
        try:
            rows = conn.execute("SELECT key FROM meta").fetchall()
        finally:
            conn.close()
        present_keys = {r[0] for r in rows}
        missing = mandatory_keys - present_keys
        assert not missing, f"Missing meta keys: {missing}"

    def test_row_count_correct(self, toy_cache_path: Path) -> None:
        """meta.row_count must equal the number of rows in the cache table."""
        conn = sqlite3.connect(str(toy_cache_path))
        try:
            meta_count = int(
                conn.execute(
                    "SELECT value FROM meta WHERE key = 'row_count'"
                ).fetchone()[0]
            )
            cache_count = conn.execute("SELECT COUNT(*) FROM cache").fetchone()[0]
        finally:
            conn.close()
        assert meta_count == cache_count

    def test_source_mode(self, toy_cache_path: Path) -> None:
        """meta.source_mode must be 'tsv-shards'."""
        conn = sqlite3.connect(str(toy_cache_path))
        try:
            mode = conn.execute(
                "SELECT value FROM meta WHERE key = 'source_mode'"
            ).fetchone()[0]
        finally:
            conn.close()
        assert mode == "tsv-shards"

    def test_go_namespace_split_true(self, toy_cache_path: Path) -> None:
        """meta.go_namespace_split must be 'true' (required by v3.0.1)."""
        conn = sqlite3.connect(str(toy_cache_path))
        try:
            val = conn.execute(
                "SELECT value FROM meta WHERE key = 'go_namespace_split'"
            ).fetchone()[0]
        finally:
            conn.close()
        assert val == "true"


class TestCacheRowContent:
    """Verify correct data is stored in the cache table."""

    def test_expected_seed_ids(self, toy_cache_path: Path) -> None:
        """Cache must contain exactly the 3 seed_ids from the toy fixture."""
        conn = sqlite3.connect(str(toy_cache_path))
        try:
            ids = {
                r[0]
                for r in conn.execute("SELECT seed_id FROM cache").fetchall()
            }
        finally:
            conn.close()
        assert ids == _EXPECTED_SEED_IDS

    def test_null_convention_absent_field(self, toy_cache_path: Path) -> None:
        """TSV '-' fields must be stored as SQL NULL, not the string '-'."""
        conn = sqlite3.connect(str(toy_cache_path))
        try:
            row = conn.execute(
                "SELECT ec FROM cache WHERE seed_id = 100"
            ).fetchone()
        finally:
            conn.close()
        assert row is not None, "seed_id=100 not found in cache"
        # 'ec' column is '-' in the fixture → must be NULL in the DB.
        assert row[0] is None, f"Expected NULL for absent ec, got {row[0]!r}"

    def test_string_field_preserved(self, toy_cache_path: Path) -> None:
        """Non-absent TSV fields must be stored verbatim."""
        conn = sqlite3.connect(str(toy_cache_path))
        try:
            row = conn.execute(
                "SELECT ogs, go, ko, conf FROM cache WHERE seed_id = 100"
            ).fetchone()
        finally:
            conn.close()
        assert row is not None
        ogs, go, ko, conf = row
        assert ogs == _SEED_100_EXPECTED["ogs"]
        assert go == _SEED_100_EXPECTED["go"]
        assert ko == _SEED_100_EXPECTED["ko"]
        assert conf == _SEED_100_EXPECTED["conf"]

    def test_all_null_row(self, toy_cache_path: Path) -> None:
        """query3 (seed_id=300) has all annotation columns '-' in the fixture.

        These should be stored as NULL.  This is an outcome-b-style row
        (covered seed, no functional annotation).
        """
        conn = sqlite3.connect(str(toy_cache_path))
        try:
            row = conn.execute(
                "SELECT ogs, go, ko, pfam FROM cache WHERE seed_id = 300"
            ).fetchone()
        finally:
            conn.close()
        assert row is not None
        for val in row:
            assert val is None, f"Expected NULL for absent field, got {val!r}"


class TestAnnotCacheReaderIntegration:
    """Round-trip tests via the AnnotCache reader.

    These tests exercise the PlainWriter end-to-end and verify round-trip
    reads via AnnotCache.  They cover column-order correctness and the
    NULL→"-" re-expansion the reader performs.
    """

    def test_annot_cache_open(self, toy_cache_path: Path) -> None:
        """AnnotCache.open() must return a valid cache object."""
        cache = AnnotCache.open(str(toy_cache_path))
        assert cache is not None, "AnnotCache.open returned None for a valid cache"
        cache.close()

    def test_lookup_seed_100(self, toy_cache_path: Path) -> None:
        """Lookup of seed_id=100 must return the correct CachedRow."""
        with AnnotCache.open(str(toy_cache_path)) as cache:
            assert cache is not None
            row = cache.lookup(100)
            assert row is not None, "seed_id=100 not found via AnnotCache.lookup"
            assert row.ogs == _SEED_100_EXPECTED["ogs"]
            assert row.ko == _SEED_100_EXPECTED["ko"]
            # NULL is re-expanded to '-' by the reader.
            assert row.ec == "-", f"Reader should return '-' for NULL ec, got {row.ec!r}"

    def test_lookup_absent_seed(self, toy_cache_path: Path) -> None:
        """Lookup of an uncovered seed_id must return None."""
        with AnnotCache.open(str(toy_cache_path)) as cache:
            assert cache is not None
            row = cache.lookup(99999)
            assert row is None, f"Expected None for uncovered seed, got {row!r}"


def test_finalize_does_not_vacuum(tmp_path: Path) -> None:
    """finalize() must not VACUUM: at full scale it holds 17 GB in memory."""
    from eggnogmapper.annotation.annotcache.builder.writer import PlainWriter

    out_path = tmp_path / "eggnog.db.annotcache"
    statements: list[str] = []
    with PlainWriter(str(out_path), tmp_dir=str(tmp_path), meta_dict={"k": "v"}) as writer:
        writer._open()
        assert writer._conn is not None
        writer._conn.set_trace_callback(statements.append)
    assert out_path.exists()
    assert not [s for s in statements if "VACUUM" in s.upper()]
    assert any("meta" in s for s in statements)
