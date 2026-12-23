"""Test that AnnotCache.open URL-quotes the filesystem path.

SQLite URI syntax reserves '?', '#', and '%' as special characters:
  - '?' starts the query string (would swallow the real ?mode=ro parameter)
  - '#' starts the fragment (would truncate the path)
  - '%' introduces percent-encoded octets (bare '%' in a path is ambiguous)

Without URL-quoting the path, a directory name containing any of these
characters causes sqlite3.OperationalError and AnnotCache.open() returns None
instead of a live cache object.

The fix (reader.py line ~241) constructs the URI as:
    f"file:{quote(str(path))}?mode=ro&immutable=1"

This test verifies that fix end-to-end: a path whose parent directory name
contains literal '%', '#', and '?' characters opens successfully and returns a
usable AnnotCache object from which lookup() retrieves an inserted seed.

Implementation note: the full meta table is populated with valid values so
load_meta() succeeds without any monkeypatching.  The test is therefore a
clean integration-style check of open() → load_meta() → lookup() through the
corrected URI construction path.
"""

import sqlite3
from pathlib import Path

import pytest

from eggnogmapper.annotation.annotcache.reader import AnnotCache, CachedRow
from eggnogmapper.annotation.annotcache.schema import (
    CACHE_TABLE_DDL,
    META_TABLE_DDL,
    apply_build_pragmas,
)
from eggnogmapper.annotation.annotcache.version import (
    ANNOT_CACHE_LOGIC_VERSION,
    ANNOT_CACHE_SCHEMA_VERSION,
)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

_SEED_ID: int = 99999


def _build_minimal_cache(path: Path) -> None:
    """Create a minimal valid annotcache SQLite at *path*.

    Creates the cache and meta tables, inserts all mandatory meta rows with
    sane defaults, and inserts one cache row for seed _SEED_ID so that
    lookup() can be exercised.

    Args:
        path: Destination file path (parent directory must exist).
    """
    conn = sqlite3.connect(str(path))
    apply_build_pragmas(conn)
    conn.execute(CACHE_TABLE_DDL)
    conn.execute(META_TABLE_DDL)

    meta_rows = [
        ("schema_version", ANNOT_CACHE_SCHEMA_VERSION),
        ("logic_version", ANNOT_CACHE_LOGIC_VERSION),
        ("source_mode", "tsv-shards"),
        ("source_fingerprint", "a" * 64),
        ("build_date", "2026-01-01T00:00:00Z"),
        ("db_version", "7.0"),
        ("eggnog_db_fingerprint", "b" * 16),
        # Empty string → None via load_meta._opt_str (go_namespace_split is
        # False, so obo_sha256 is not checked by the gate).
        ("obo_sha256", ""),
        ("tax_scope", "auto"),
        ("donor_pool", "closest"),
        ("target_orthologs", "all"),
        ("go_namespace_split", "false"),
        ("row_count", "1"),
        ("mapper_version_at_build", "3.0.1"),
    ]
    conn.executemany(
        "INSERT INTO meta (key, value) VALUES (?, ?)", meta_rows
    )

    # Insert one seed row (non-NULL ogs so the row is a real hit).
    conn.execute(
        "INSERT INTO cache "
        "(seed_id, ogs, tax_ceiling, donor_lineage, cog_cat, pname, "
        "go, ec, ko, pathway, module, reaction, rclass, brite, tc, "
        "cazy, bigg, pfam, conf) "
        "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
        (
            _SEED_ID,
            "1NOG.1@root",
            "root",
            "Metazoa",
            "K",
            "testprot",
            None,  # go
            None,  # ec
            None,  # ko
            None,  # pathway
            None,  # module
            None,  # reaction
            None,  # rclass
            None,  # brite
            None,  # tc
            None,  # cazy
            None,  # bigg
            None,  # pfam
            "-" * 13,  # conf (13 chars, one per ANNOTATIONS_HEADER field)
        ),
    )
    conn.commit()
    conn.close()


# ---------------------------------------------------------------------------
# Test
# ---------------------------------------------------------------------------


def test_open_path_with_special_chars(tmp_path: Path) -> None:
    """AnnotCache.open must succeed when the path contains URI-unsafe chars.

    Creates a subdirectory whose name contains literal '%', '#', and '?'
    characters — all valid Linux filename characters but meaningful in SQLite
    URI syntax.  Without URL-quoting the path, sqlite3.connect() either opens
    the wrong file or raises OperationalError, causing open() to return None.

    Asserts:
      1. open() returns a non-None AnnotCache object.
      2. lookup() on the inserted seed_id returns a CachedRow.
      3. The returned CachedRow has the expected seed_id and ogs values.
    """
    # Create a subdirectory with URI-unsafe characters in its name.
    # On Linux, '%', '#', and '?' are valid filename characters.
    special_dir = tmp_path / "cache_50%_hash#_query?"
    special_dir.mkdir()

    cache_file = special_dir / "annotcache.db"
    _build_minimal_cache(cache_file)

    cache = AnnotCache.open(str(cache_file))

    assert cache is not None, (
        "AnnotCache.open returned None for a valid cache at a path containing "
        "URI-unsafe characters ('%', '#', '?').  Ensure reader.py constructs "
        "the URI with quote(str(path)) instead of a bare f-string."
    )

    with cache:
        row = cache.lookup(_SEED_ID)

    assert row is not None, (
        f"lookup({_SEED_ID}) returned None; expected a CachedRow for the "
        "seed inserted by _build_minimal_cache."
    )
    assert isinstance(row, CachedRow)
    assert row.seed_id == _SEED_ID
    assert row.ogs == "1NOG.1@root"
