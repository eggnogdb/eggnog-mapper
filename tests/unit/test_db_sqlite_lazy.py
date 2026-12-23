"""Tests for the lazy taxid-loading contract on AnnotDB.

Verifies five properties:

1. AnnotDB.__init__ no longer loads the taxid array — _taxids stays None.
2. load_taxids() populates _taxids via EggnogDB._load_taxid_array.
3. load_taxids() is idempotent: a second call is a no-op (same object).
4. get_db_version_standalone() reads the version without touching AnnotDB
   or the taxid array at all.
5. A cache-only dispatcher path never causes _taxids to be loaded.

All tests use a minimal in-memory-equivalent SQLite file created in a
pytest tmp_path; no production DB is opened.  Tests fail loudly (never
skip) if the fixture cannot be built.
"""

from __future__ import annotations

import sqlite3
from pathlib import Path
from typing import Generator

import pytest


# ---------------------------------------------------------------------------
# Shared toy-DB fixture
# ---------------------------------------------------------------------------


def _make_eggnog_db(path: str) -> None:
    """Create a minimal eggnog.db satisfying AnnotDB and EggnogDB contracts.

    Tables required:
    - ``event_index`` — presence signals v7 schema to AnnotDB.__init__
    - ``version``     — single row consumed by get_db_version queries
    - ``protein_names`` — a handful of rows so the taxid array is non-trivial
    """
    conn = sqlite3.connect(path)
    conn.executescript(
        """
        CREATE TABLE version (version TEXT);
        INSERT INTO version VALUES ('7.0');
        CREATE TABLE event_index (protein_id INTEGER PRIMARY KEY, events BLOB);
        CREATE TABLE protein_names (
            id INTEGER PRIMARY KEY,
            name TEXT,
            taxid INTEGER
        );
        INSERT INTO protein_names VALUES (1, 'test.protein1', 9606);
        INSERT INTO protein_names VALUES (2, 'test.protein2', 10090);
        INSERT INTO protein_names VALUES (3, 'test.protein3', 9606);
        """
    )
    conn.commit()
    conn.close()


@pytest.fixture()
def toy_db(tmp_path: Path) -> Generator[str, None, None]:
    """Yield an absolute path to a minimal eggnog.db in tmp_path.

    Raises AssertionError (not a skip) if the DB cannot be built, so a
    broken fixture produces an immediate loud failure.
    """
    db_path = str(tmp_path / "eggnog.db")
    try:
        _make_eggnog_db(db_path)
    except Exception as exc:
        raise AssertionError(
            f"Toy DB fixture could not be built at {db_path}: {exc}"
        ) from exc
    yield db_path


# ---------------------------------------------------------------------------
# Test 1 — __init__ does NOT load _taxids
# ---------------------------------------------------------------------------


def test_init_does_not_load_taxids(
    toy_db: str, monkeypatch: pytest.MonkeyPatch
) -> None:
    """AnnotDB.__init__ must leave _taxids as None.

    At full scale this avoids a 54-second scan of the 59 M-row
    protein_names table on every AnnotDB construction (including the
    lightweight get_db_version call).
    """
    monkeypatch.setattr(
        "eggnogmapper.annotation.db_sqlite.get_eggnogdb_file",
        lambda: toy_db,
    )
    from eggnogmapper.annotation.db_sqlite import AnnotDB

    db = AnnotDB()
    try:
        assert db._taxids is None, (
            "AnnotDB.__init__ populated _taxids; it must remain None "
            "until load_taxids() is explicitly called."
        )
    finally:
        db.close()


# ---------------------------------------------------------------------------
# Test 2 — load_taxids() populates the array
# ---------------------------------------------------------------------------


def test_load_taxids_populates_array(
    toy_db: str, monkeypatch: pytest.MonkeyPatch
) -> None:
    """load_taxids() must populate _taxids with at least one element.

    Delegates to EggnogDB._load_taxid_array which checks for the binary
    sidecar (eggnog.db.taxids.bin) and falls back to a full SQL scan when
    the sidecar is absent.  The toy DB has 3 protein rows with max id=3,
    so the array will have 4 slots (indices 0..3).
    """
    monkeypatch.setattr(
        "eggnogmapper.annotation.db_sqlite.get_eggnogdb_file",
        lambda: toy_db,
    )
    monkeypatch.setattr(
        "eggnogmapper.common.get_eggnogdb_file",
        lambda: toy_db,
    )
    from eggnogmapper.annotation.db_sqlite import AnnotDB

    db = AnnotDB()
    try:
        assert db._taxids is None, "pre-condition: _taxids must start as None"
        db.load_taxids()
        assert db._taxids is not None, "load_taxids() did not populate _taxids"
        assert len(db._taxids) >= 1, (
            f"_taxids array is empty after load_taxids() (len={len(db._taxids)})"
        )
    finally:
        db.close()


# ---------------------------------------------------------------------------
# Test 3 — load_taxids() is idempotent
# ---------------------------------------------------------------------------


def test_load_taxids_idempotent(
    toy_db: str, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A second call to load_taxids() must be a no-op (same array object).

    Uses id() equality to confirm that the array is not rebuilt on the
    second call, which would indicate the early-return guard is working.
    """
    monkeypatch.setattr(
        "eggnogmapper.annotation.db_sqlite.get_eggnogdb_file",
        lambda: toy_db,
    )
    monkeypatch.setattr(
        "eggnogmapper.common.get_eggnogdb_file",
        lambda: toy_db,
    )
    from eggnogmapper.annotation.db_sqlite import AnnotDB

    db = AnnotDB()
    try:
        db.load_taxids()
        array_id_after_first = id(db._taxids)

        db.load_taxids()
        array_id_after_second = id(db._taxids)

        assert array_id_after_first == array_id_after_second, (
            "load_taxids() replaced the array on the second call; "
            "the idempotency guard (early-return if _taxids is not None) "
            "is not working."
        )
    finally:
        db.close()


# ---------------------------------------------------------------------------
# Test 4 — get_db_version_standalone() never touches AnnotDB
# ---------------------------------------------------------------------------


def test_get_db_version_standalone_no_scan(
    toy_db: str, monkeypatch: pytest.MonkeyPatch
) -> None:
    """get_db_version_standalone() must return a non-empty version string
    without constructing any AnnotDB instance.

    Patches AnnotDB.__init__ to raise if called, ensuring no AnnotDB is
    created as a side effect.  At full scale this avoids both the persistent
    connection and the (now-removed) 54-second taxid scan.
    """
    monkeypatch.setattr(
        "eggnogmapper.annotation.db_sqlite.get_eggnogdb_file",
        lambda: toy_db,
    )

    from eggnogmapper.annotation import db_sqlite

    def _must_not_be_called(self_inner, *args, **kwargs):  # type: ignore[override]
        raise AssertionError(
            "AnnotDB.__init__ was called by get_db_version_standalone(); "
            "it must open its own lightweight connection instead."
        )

    monkeypatch.setattr(db_sqlite.AnnotDB, "__init__", _must_not_be_called)

    version = db_sqlite.get_db_version_standalone()

    assert isinstance(version, str), (
        f"get_db_version_standalone() returned {type(version)!r}, expected str"
    )
    assert len(version) > 0, "get_db_version_standalone() returned an empty string"


# ---------------------------------------------------------------------------
# Test 5 — cache-only path never loads _taxids
# ---------------------------------------------------------------------------


def test_cache_only_path_never_loads_taxids(
    toy_db: str, monkeypatch: pytest.MonkeyPatch
) -> None:
    """When no call to load_taxids() is made, _taxids must remain None.

    Models the fully-cached run scenario: the cache dispatcher serves every
    seed from cache and never calls load_taxids() (which is only needed for
    the engine-miss fallback path).  Operations that do not require the taxid
    array — such as get_db_version() and get_protein_name() — must not
    trigger the load as a side effect.
    """
    monkeypatch.setattr(
        "eggnogmapper.annotation.db_sqlite.get_eggnogdb_file",
        lambda: toy_db,
    )
    from eggnogmapper.annotation.db_sqlite import AnnotDB

    db = AnnotDB()
    try:
        # Simulate read operations that a cache-only path would perform.
        _version = db.get_db_version()
        _name = db.get_protein_name(1)

        assert db._taxids is None, (
            "_taxids was loaded as a side effect of a non-taxid operation; "
            "it must remain None until load_taxids() is explicitly called. "
            f"(version={_version!r}, name={_name!r})"
        )
    finally:
        db.close()
