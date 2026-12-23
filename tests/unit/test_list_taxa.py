"""Unit tests for eggnogmapper.annotation.list_taxa.

Tests cover:
- Missing eggnog.taxa.db → non-zero exit + ERROR on stderr.
- Tiny in-memory species table → auto lines + data rows in taxid order.
- emapper.py no longer references the removed print_taxa symbol.
"""

from __future__ import annotations

import sqlite3
import sys
import os
import tempfile
from pathlib import Path
from typing import Generator

import pytest


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _make_taxa_db(path: str, rows: list[tuple[int, str]]) -> None:
    """Create a minimal eggnog.taxa.db with a species table at *path*."""
    conn = sqlite3.connect(path)
    conn.execute(
        "CREATE TABLE species (taxid INTEGER PRIMARY KEY, spname TEXT, track TEXT)"
    )
    conn.executemany(
        "INSERT INTO species (taxid, spname, track) VALUES (?, ?, ?)",
        [(taxid, name, str(taxid)) for taxid, name in rows],
    )
    conn.commit()
    conn.close()


# ---------------------------------------------------------------------------
# Test 1: missing taxa DB
# ---------------------------------------------------------------------------


def test_missing_taxa_db_returns_nonzero_and_prints_error(
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    tmp_path: Path,
) -> None:
    """Missing eggnog.taxa.db must return 1 and write an ERROR line to stderr.

    At full scale this guard prevents silent failure when the data directory
    has not been populated yet.
    """
    absent = str(tmp_path / "eggnog.taxa.db")
    assert not os.path.exists(absent)

    from eggnogmapper.annotation import list_taxa

    monkeypatch.setattr(list_taxa, "list_tax_scope_catalog", list_taxa.list_tax_scope_catalog)

    result = list_taxa.list_tax_scope_catalog(taxa_db_path=absent)

    captured = capsys.readouterr()
    assert result != 0, "Should return non-zero when taxa DB is absent"
    assert "ERROR" in captured.err
    assert absent in captured.err


# ---------------------------------------------------------------------------
# Test 2: small in-memory DB → correct output + return 0
# ---------------------------------------------------------------------------


def test_small_taxa_db_produces_correct_output(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """Three-row species table → auto lines + three data lines in taxid order.

    Taxids are inserted out-of-order to verify ORDER BY CAST(taxid AS INTEGER)
    sorting.  At full scale the species table has ~50 k rows; the streaming
    fetchmany batch avoids loading them all into memory.
    """
    db_path = str(tmp_path / "eggnog.taxa.db")
    rows = [
        (33208, "Metazoa"),
        (2759, "Eukaryota"),
        (4751, "Fungi"),
    ]
    _make_taxa_db(db_path, rows)

    from eggnogmapper.annotation.list_taxa import list_tax_scope_catalog

    rc = list_tax_scope_catalog(taxa_db_path=db_path)

    captured = capsys.readouterr()
    assert rc == 0, "Should return 0 on success"

    lines = captured.out.splitlines()
    # First two lines are the auto modes.
    assert lines[0].startswith("auto\t"), f"Expected auto line, got: {lines[0]!r}"
    assert lines[0].startswith("auto\tauto-narrow")
    assert lines[1].startswith("auto-broad\t"), f"Expected auto-broad line, got: {lines[1]!r}"
    assert lines[1].startswith("auto-broad\tauto-broad")

    # Remaining lines are the three rows, sorted by taxid ascending.
    data_lines = lines[2:]
    assert len(data_lines) == 3, f"Expected 3 data rows, got {len(data_lines)}"

    expected = [
        ("2759", "Eukaryota"),
        ("4751", "Fungi"),
        ("33208", "Metazoa"),
    ]
    for line, (exp_taxid, exp_name) in zip(data_lines, expected):
        taxid, name = line.split("\t", 1)
        assert taxid == exp_taxid, f"Wrong taxid: {taxid!r} != {exp_taxid!r}"
        assert name == exp_name, f"Wrong name: {name!r} != {exp_name!r}"


# ---------------------------------------------------------------------------
# Test 3: emapper.py no longer holds the broken print_taxa reference
# ---------------------------------------------------------------------------


def test_emapper_has_no_print_taxa_reference() -> None:
    """emapper.py must not reference the removed print_taxa symbol.

    This is a lightweight regression guard: a grep of the source file
    ensures the broken NameError path is gone.  The fix replaces it with
    a lazy import of list_tax_scope_catalog.
    """
    repo_root = Path(__file__).parent.parent.parent
    emapper_src = (repo_root / "emapper.py").read_text()
    assert "print_taxa" not in emapper_src, (
        "emapper.py still references the removed print_taxa function"
    )
    assert "list_tax_scope_catalog" in emapper_src, (
        "emapper.py does not reference the new list_tax_scope_catalog helper"
    )
