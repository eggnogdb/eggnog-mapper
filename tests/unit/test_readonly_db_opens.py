"""Tests for read-only SQLite URI opens across emapper reference-DB modules.

Verifies four properties for each of the five DB-open entry points:

1. File bytes and mtime are UNCHANGED after open + query.
2. A missing DB file raises the expected exception type, and no empty file
   is created at the target path.
3. A WAL-mode DB opens read-only without touching the .wal / .shm files.
4. Paths containing spaces, parens, and non-ASCII characters work correctly
   via URL-quoting.

Modules under test
------------------
- eggnogmapper.annotation.db_sqlite.AnnotDB
- eggnogmapper.annotator.e7.db.EggnogDB
- eggnogmapper.annotator.e7.tax_scope.resolve_name_to_taxid
- eggnogmapper.annotator.lineage.LineageCache
- eggnogmapper.annotation.ncbitaxa.ncbiquery.NCBITaxa

All tests use temporary SQLite files; NO production DB is opened.
"""

from __future__ import annotations

import os
import sqlite3
import tempfile
from pathlib import Path
from typing import Callable

import pytest

# ---------------------------------------------------------------------------
# Fixtures: minimal toy DBs
# ---------------------------------------------------------------------------


def _make_eggnog_db(path: str) -> None:
    """Create minimal eggnog.db schema satisfying AnnotDB and EggnogDB."""
    conn = sqlite3.connect(path)
    conn.executescript(
        """
        CREATE TABLE version (version TEXT);
        INSERT INTO version VALUES ('7.0');
        CREATE TABLE event_index (protein_id INTEGER PRIMARY KEY, events BLOB);
        CREATE TABLE protein_names (id INTEGER PRIMARY KEY, name TEXT, taxid INTEGER);
        INSERT INTO protein_names VALUES (1, 'test.protein1', 9606);
        CREATE TABLE prots (id INTEGER PRIMARY KEY, ogs TEXT);
        CREATE TABLE ogs (name TEXT PRIMARY KEY, level INTEGER);
        CREATE TABLE sp_events (
            i INTEGER PRIMARY KEY,
            name TEXT, og TEXT,
            og_lca INTEGER, ev_lca INTEGER,
            sp_overlap REAL, side1 BLOB, side2 BLOB
        );
        CREATE TABLE ref_terms (type TEXT, term TEXT, description TEXT);
        """
    )
    conn.commit()
    conn.close()


def _make_taxa_db(path: str) -> None:
    """Create minimal eggnog.taxa.db schema for NCBITaxa and LineageCache."""
    conn = sqlite3.connect(path)
    conn.executescript(
        """
        CREATE TABLE species (
            taxid INTEGER PRIMARY KEY,
            spname TEXT,
            track TEXT
        );
        INSERT INTO species VALUES (9606, 'Homo sapiens', '1,131567,2759,33208,9606');
        INSERT INTO species VALUES (10090, 'Mus musculus', '1,131567,2759,33208,10090');
        CREATE TABLE merged (taxid_old INTEGER, taxid_new INTEGER);
        CREATE TABLE synonym (spname TEXT, taxid INTEGER);
        """
    )
    conn.commit()
    conn.close()


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _stat(path: str) -> tuple[int, float]:
    """Return (size_bytes, mtime) for path."""
    st = os.stat(path)
    return st.st_size, st.st_mtime


def _stat_if_exists(path: str) -> tuple[int, float] | None:
    """Return stat tuple or None if file does not exist."""
    try:
        return _stat(path)
    except FileNotFoundError:
        return None


# ---------------------------------------------------------------------------
# Entry-point openers: each opens the given path, runs a SELECT, closes.
# ---------------------------------------------------------------------------


def _open_annotdb(db_path: str, monkeypatch: pytest.MonkeyPatch) -> None:
    """Open AnnotDB via monkeypatched get_eggnogdb_file."""
    from eggnogmapper.annotation import db_sqlite

    monkeypatch.setattr(
        "eggnogmapper.annotation.db_sqlite.get_eggnogdb_file",
        lambda: db_path,
    )
    ann = db_sqlite.AnnotDB()
    # Exercise a simple read.
    ann.get_protein_name(1)
    ann.close()


def _open_eggnog_db(db_path: str) -> None:
    """Open EggnogDB directly by path."""
    from eggnogmapper.annotator.e7.db import EggnogDB

    eg = EggnogDB(db_path, load_taxids=False)
    eg.get_version()
    eg.close()


def _open_resolve_name(taxa_db_path: str) -> None:
    """Call resolve_name_to_taxid with the given taxa DB path."""
    from eggnogmapper.annotator.e7.tax_scope import resolve_name_to_taxid

    result = resolve_name_to_taxid("Homo sapiens", taxa_db_path)
    assert result is not None


def _open_lineage_cache(taxa_db_path: str) -> None:
    """Open LineageCache._load_from_sqlite with the given taxa DB path."""
    from eggnogmapper.annotator.lineage import LineageCache

    lc = LineageCache(taxa_db_path=taxa_db_path)
    # Trigger lazy load.
    _ = lc.get(9606)


def _open_ncbitaxa(taxa_db_path: str) -> None:
    """Open NCBITaxa with the given taxa DB path."""
    from eggnogmapper.annotation.ncbitaxa.ncbiquery import NCBITaxa

    ncbi = NCBITaxa(dbfile=taxa_db_path)
    names = ncbi.get_taxid_translator([9606])
    assert 9606 in names
    ncbi.close()


# ---------------------------------------------------------------------------
# Test 1 — file bytes + mtime unchanged after open/query
# ---------------------------------------------------------------------------


class TestFileUnchangedAfterOpen:
    """The DB file must be untouched (size + mtime) after any read-only open."""

    def test_annotdb_unchanged(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """AnnotDB open must not modify eggnog.db."""
        db = str(tmp_path / "eggnog.db")
        _make_eggnog_db(db)
        size_before, mtime_before = _stat(db)

        _open_annotdb(db, monkeypatch)

        size_after, mtime_after = _stat(db)
        assert size_after == size_before, "eggnog.db size changed after AnnotDB open"
        assert mtime_after == mtime_before, "eggnog.db mtime changed after AnnotDB open"

    def test_eggnog_db_unchanged(self, tmp_path: Path) -> None:
        """EggnogDB open must not modify the DB file."""
        db = str(tmp_path / "eggnog.db")
        _make_eggnog_db(db)
        size_before, mtime_before = _stat(db)

        _open_eggnog_db(db)

        size_after, mtime_after = _stat(db)
        assert size_after == size_before, "eggnog.db size changed after EggnogDB open"
        assert mtime_after == mtime_before, "eggnog.db mtime changed after EggnogDB open"

    def test_resolve_name_unchanged(self, tmp_path: Path) -> None:
        """resolve_name_to_taxid must not modify eggnog.taxa.db."""
        db = str(tmp_path / "eggnog.taxa.db")
        _make_taxa_db(db)
        size_before, mtime_before = _stat(db)

        _open_resolve_name(db)

        size_after, mtime_after = _stat(db)
        assert size_after == size_before, "taxa.db size changed after resolve_name_to_taxid"
        assert mtime_after == mtime_before, "taxa.db mtime changed after resolve_name_to_taxid"

    def test_lineage_cache_unchanged(self, tmp_path: Path) -> None:
        """LineageCache._load_from_sqlite must not modify eggnog.taxa.db."""
        db = str(tmp_path / "eggnog.taxa.db")
        _make_taxa_db(db)
        size_before, mtime_before = _stat(db)

        _open_lineage_cache(db)

        size_after, mtime_after = _stat(db)
        assert size_after == size_before, "taxa.db size changed after LineageCache load"
        assert mtime_after == mtime_before, "taxa.db mtime changed after LineageCache load"

    def test_ncbitaxa_unchanged(self, tmp_path: Path) -> None:
        """NCBITaxa open must not modify eggnog.taxa.db."""
        db = str(tmp_path / "eggnog.taxa.db")
        _make_taxa_db(db)
        size_before, mtime_before = _stat(db)

        _open_ncbitaxa(db)

        size_after, mtime_after = _stat(db)
        assert size_after == size_before, "taxa.db size changed after NCBITaxa open"
        assert mtime_after == mtime_before, "taxa.db mtime changed after NCBITaxa open"


# ---------------------------------------------------------------------------
# Test 2 — missing DB raises clear error; no empty file created
# ---------------------------------------------------------------------------


class TestMissingDbRaisesError:
    """Missing reference DB → specific exception; sqlite3 must not create an empty file."""

    def test_annotdb_missing(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """AnnotDB must raise EmapperException on missing eggnog.db."""
        from eggnogmapper.emapperException import EmapperException

        missing = str(tmp_path / "not_there.db")
        monkeypatch.setattr(
            "eggnogmapper.annotation.db_sqlite.get_eggnogdb_file",
            lambda: missing,
        )
        with pytest.raises(EmapperException):
            from eggnogmapper.annotation import db_sqlite
            db_sqlite.AnnotDB()

        assert not os.path.exists(missing), "AnnotDB created an empty file for missing DB"

    def test_eggnog_db_missing(self, tmp_path: Path) -> None:
        """EggnogDB must raise EggnogDBError on missing DB."""
        from eggnogmapper.annotator.e7.db import EggnogDB, EggnogDBError

        missing = str(tmp_path / "not_there.db")
        with pytest.raises(EggnogDBError):
            EggnogDB(missing, load_taxids=False)

        assert not os.path.exists(missing), "EggnogDB created an empty file for missing DB"

    def test_resolve_name_missing(self, tmp_path: Path) -> None:
        """resolve_name_to_taxid must raise FileNotFoundError on missing taxa DB."""
        from eggnogmapper.annotator.e7.tax_scope import resolve_name_to_taxid

        missing = str(tmp_path / "not_there.db")
        with pytest.raises(FileNotFoundError):
            resolve_name_to_taxid("Metazoa", missing)

        assert not os.path.exists(missing), (
            "resolve_name_to_taxid created an empty file for missing DB"
        )

    def test_lineage_cache_missing(self, tmp_path: Path) -> None:
        """LineageCache must raise FileNotFoundError on missing taxa DB."""
        from eggnogmapper.annotator.lineage import LineageCache

        missing = str(tmp_path / "not_there.db")
        lc = LineageCache(taxa_db_path=missing)
        with pytest.raises(FileNotFoundError):
            lc._load_from_sqlite(missing)

        assert not os.path.exists(missing), (
            "LineageCache._load_from_sqlite created an empty file for missing DB"
        )

    def test_ncbitaxa_missing(self, tmp_path: Path) -> None:
        """NCBITaxa must raise EmapperException on missing taxa DB."""
        from eggnogmapper.annotation.ncbitaxa.ncbiquery import NCBITaxa
        from eggnogmapper.emapperException import EmapperException

        missing = str(tmp_path / "not_there.db")
        with pytest.raises(EmapperException):
            NCBITaxa(dbfile=missing)

        assert not os.path.exists(missing), "NCBITaxa created an empty file for missing DB"


# ---------------------------------------------------------------------------
# Test 3 — WAL-mode DB opens read-only without touching the WAL
# ---------------------------------------------------------------------------


class TestWalModeOpenReadOnly:
    """Opening a WAL-mode DB in mode=ro must leave the .wal and .shm untouched."""

    def _make_wal_eggnog_db(self, path: str) -> None:
        """Create a WAL-mode eggnog.db."""
        conn = sqlite3.connect(path)
        conn.execute("PRAGMA journal_mode=WAL")
        conn.executescript(
            """
            CREATE TABLE version (version TEXT);
            INSERT INTO version VALUES ('7.0');
            CREATE TABLE event_index (protein_id INTEGER PRIMARY KEY, events BLOB);
            CREATE TABLE protein_names (id INTEGER PRIMARY KEY, name TEXT, taxid INTEGER);
            INSERT INTO protein_names VALUES (1, 'wal.protein1', 9606);
            CREATE TABLE prots (id INTEGER PRIMARY KEY, ogs TEXT);
            CREATE TABLE ogs (name TEXT PRIMARY KEY, level INTEGER);
            CREATE TABLE sp_events (
                i INTEGER PRIMARY KEY, name TEXT, og TEXT,
                og_lca INTEGER, ev_lca INTEGER,
                sp_overlap REAL, side1 BLOB, side2 BLOB
            );
            CREATE TABLE ref_terms (type TEXT, term TEXT, description TEXT);
            """
        )
        conn.commit()
        conn.close()

    def _make_wal_taxa_db(self, path: str) -> None:
        """Create a WAL-mode eggnog.taxa.db."""
        conn = sqlite3.connect(path)
        conn.execute("PRAGMA journal_mode=WAL")
        conn.executescript(
            """
            CREATE TABLE species (taxid INTEGER PRIMARY KEY, spname TEXT, track TEXT);
            INSERT INTO species VALUES (9606, 'Homo sapiens', '1,131567,2759,33208,9606');
            CREATE TABLE merged (taxid_old INTEGER, taxid_new INTEGER);
            CREATE TABLE synonym (spname TEXT, taxid INTEGER);
            """
        )
        conn.commit()
        conn.close()

    def _record_all(self, db_path: str) -> dict[str, tuple[int, float] | None]:
        return {
            "db": _stat(db_path),
            "wal": _stat_if_exists(db_path + "-wal"),
            "shm": _stat_if_exists(db_path + "-shm"),
        }

    def test_eggnog_db_wal(self, tmp_path: Path) -> None:
        """EggnogDB open of WAL-mode DB must not touch .wal or .shm."""
        db = str(tmp_path / "eggnog.db")
        self._make_wal_eggnog_db(db)
        before = self._record_all(db)

        _open_eggnog_db(db)

        after = self._record_all(db)
        assert after["db"] == before["db"], "eggnog.db main file changed"
        assert after["wal"] == before["wal"], ".wal file changed"
        assert after["shm"] == before["shm"], ".shm file changed"

    def test_resolve_name_wal(self, tmp_path: Path) -> None:
        """resolve_name_to_taxid on WAL-mode taxa.db must not touch .wal or .shm."""
        db = str(tmp_path / "eggnog.taxa.db")
        self._make_wal_taxa_db(db)
        before = self._record_all(db)

        _open_resolve_name(db)

        after = self._record_all(db)
        assert after["db"] == before["db"], "taxa.db main file changed"
        assert after["wal"] == before["wal"], ".wal file changed"
        assert after["shm"] == before["shm"], ".shm file changed"

    def test_lineage_cache_wal(self, tmp_path: Path) -> None:
        """LineageCache on WAL-mode taxa.db must not touch .wal or .shm."""
        db = str(tmp_path / "eggnog.taxa.db")
        self._make_wal_taxa_db(db)
        before = self._record_all(db)

        _open_lineage_cache(db)

        after = self._record_all(db)
        assert after["db"] == before["db"], "taxa.db main file changed"
        assert after["wal"] == before["wal"], ".wal file changed"
        assert after["shm"] == before["shm"], ".shm file changed"

    def test_ncbitaxa_wal(self, tmp_path: Path) -> None:
        """NCBITaxa on WAL-mode taxa.db must not touch .wal or .shm."""
        db = str(tmp_path / "eggnog.taxa.db")
        self._make_wal_taxa_db(db)
        before = self._record_all(db)

        _open_ncbitaxa(db)

        after = self._record_all(db)
        assert after["db"] == before["db"], "taxa.db main file changed"
        assert after["wal"] == before["wal"], ".wal file changed"
        assert after["shm"] == before["shm"], ".shm file changed"


# ---------------------------------------------------------------------------
# Test 4 — paths with special characters
# ---------------------------------------------------------------------------


class TestSpecialCharacterPaths:
    """URL-quoting must handle spaces, parens, and non-ASCII in DB paths."""

    _SPECIAL_DIR = "weird path (v3) äöü &"

    def test_eggnog_db_special_path(self, tmp_path: Path) -> None:
        """EggnogDB must open a DB in a directory with special-character name."""
        special_dir = tmp_path / self._SPECIAL_DIR
        special_dir.mkdir()
        db = str(special_dir / "eggnog.db")
        _make_eggnog_db(db)
        # Must not raise.
        _open_eggnog_db(db)

    def test_resolve_name_special_path(self, tmp_path: Path) -> None:
        """resolve_name_to_taxid must work with special-character taxa DB path."""
        special_dir = tmp_path / self._SPECIAL_DIR
        special_dir.mkdir()
        db = str(special_dir / "eggnog.taxa.db")
        _make_taxa_db(db)
        result = resolve_name_special(db)
        assert result is not None

    def test_lineage_cache_special_path(self, tmp_path: Path) -> None:
        """LineageCache must load from a DB in a special-character directory."""
        from eggnogmapper.annotator.lineage import LineageCache

        special_dir = tmp_path / self._SPECIAL_DIR
        special_dir.mkdir()
        db = str(special_dir / "eggnog.taxa.db")
        _make_taxa_db(db)
        lc = LineageCache(taxa_db_path=db)
        taxid_set = lc.get(9606)
        assert taxid_set is not None

    def test_ncbitaxa_special_path(self, tmp_path: Path) -> None:
        """NCBITaxa must open a DB in a special-character directory."""
        from eggnogmapper.annotation.ncbitaxa.ncbiquery import NCBITaxa

        special_dir = tmp_path / self._SPECIAL_DIR
        special_dir.mkdir()
        db = str(special_dir / "eggnog.taxa.db")
        _make_taxa_db(db)
        ncbi = NCBITaxa(dbfile=db)
        names = ncbi.get_taxid_translator([9606])
        assert 9606 in names
        ncbi.close()

    def test_annotdb_special_path(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """AnnotDB must open a DB in a special-character directory."""
        special_dir = tmp_path / self._SPECIAL_DIR
        special_dir.mkdir()
        db = str(special_dir / "eggnog.db")
        _make_eggnog_db(db)
        _open_annotdb(db, monkeypatch)


# ---------------------------------------------------------------------------
# Module-level helper referenced inside test class (avoid late-binding issue)
# ---------------------------------------------------------------------------


def resolve_name_special(db: str) -> str | None:
    """Thin wrapper so the lambda captures db correctly."""
    from eggnogmapper.annotator.e7.tax_scope import resolve_name_to_taxid

    return resolve_name_to_taxid("Homo sapiens", db)
