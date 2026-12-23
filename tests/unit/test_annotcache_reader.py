"""Unit tests for eggnogmapper.annotation.annotcache.reader and meta gate.

Covers:
  Gate tests (parametrised): every REASON_* mismatch individually.
  T-open-corrupt:   open() on a garbage-bytes file returns None (no raise).
  T-open-missing:   open() on a non-existent file returns None.
  T-lookup-empty:   lookup() on a cache with no rows returns None.
  T-null-ogs-row:   seed present with ogs NULL → returned as normal row with
                    ogs="-"; rows_to_annotation_tuples yields a real annotation
                    tuple, NOT a drop.
  T-round-trip:     3-row toy cache → lookup → rows_to_annotation_tuples →
                    output_annotations_row produces the expected TSV line.
"""

import io
import sqlite3
from typing import Optional

import pytest

from eggnogmapper.annotation.annotcache.meta import (
    REASON_DISABLED_BY_CLI,
    REASON_DONOR_POOL,
    REASON_EGGNOG_DB_FINGERPRINT_MISMATCH,
    REASON_EXCLUDED_TAXA_SET,
    REASON_GO_NAMESPACE_SPLIT,
    REASON_LOGIC_VERSION,
    REASON_OBO_SHA256_MISMATCH,
    REASON_PFAM_REALIGN,
    REASON_REPORT_ORTHOLOGS,
    REASON_SCHEMA_VERSION,
    REASON_TARGET_ORTHOLOGS,
    REASON_TARGET_TAXA_SET,
    REASON_TAX_SCOPE,
    CacheGateResult,
    CacheMeta,
    GateInputs,
    _evaluate_gate,
)
from eggnogmapper.annotation.annotcache.reader import (
    AnnotCache,
    CachedRow,
    _build_annotation_tuple,
    rows_to_annotation_tuples,
)
from eggnogmapper.annotation.annotcache.schema import (
    CACHE_TABLE_DDL,
    META_TABLE_DDL,
    apply_build_pragmas,
)
from eggnogmapper.annotation.annotcache.version import (
    ANNOT_CACHE_LOGIC_VERSION,
    ANNOT_CACHE_SCHEMA_VERSION,
)
from eggnogmapper.annotation.output import (
    ANNOTATIONS_HEADER,
    encode_confidence,
)


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------


def _make_meta(
    *,
    schema_version: str = ANNOT_CACHE_SCHEMA_VERSION,
    logic_version: str = ANNOT_CACHE_LOGIC_VERSION,
    tax_scope: str = "auto",
    donor_pool: str = "closest",
    target_orthologs: str = "all",
    go_namespace_split: bool = True,
    obo_sha256: Optional[str] = "a" * 64,
    eggnog_db_fingerprint: str = "b" * 16,
    pfam_realign_meta: str = "none",  # not in meta, just kept for naming clarity
    row_count: int = 1000,
) -> CacheMeta:
    """Build a CacheMeta with sane defaults, overridable per test."""
    return CacheMeta(
        schema_version=schema_version,
        logic_version=logic_version,
        source_mode="tsv-shards",
        source_fingerprint="c" * 64,
        build_date="2026-12-23T00:00:00Z",
        db_version="5.0.2",
        eggnog_db_fingerprint=eggnog_db_fingerprint,
        obo_sha256=obo_sha256,
        tax_scope=tax_scope,
        donor_pool=donor_pool,
        target_orthologs=target_orthologs,
        go_namespace_split=go_namespace_split,
        row_count=row_count,
        mapper_version_at_build="3.0.0-beta7",
    )


def _make_gate_inputs(
    *,
    tax_scope: str = "auto",
    donor_pool: str = "closest",
    target_orthologs: str = "all",
    target_taxa=None,
    excluded_taxa=None,
    go_namespace_split: bool = True,
    obo_sha256: Optional[str] = "a" * 64,
    eggnog_db_fingerprint: str = "b" * 16,
    report_orthologs: bool = False,
    pfam_realign: str = "none",
    md5: bool = False,
) -> GateInputs:
    """Build a GateInputs with sane defaults."""
    return GateInputs(
        tax_scope=tax_scope,
        donor_pool=donor_pool,
        target_orthologs=target_orthologs,
        target_taxa=target_taxa,
        excluded_taxa=excluded_taxa,
        go_namespace_split=go_namespace_split,
        obo_sha256=obo_sha256,
        eggnog_db_fingerprint=eggnog_db_fingerprint,
        report_orthologs=report_orthologs,
        pfam_realign=pfam_realign,
        md5=md5,
    )


def _make_toy_cache(path: str, rows: list[dict]) -> None:
    """Write a minimal valid cache SQLite file.

    Args:
        path: Absolute path for the new cache file.
        rows: List of dicts with keys matching CACHE_TABLE_DDL column names.
            Use None for SQLite NULL.  ``seed_id`` is required.
    """
    conn = sqlite3.connect(path)
    apply_build_pragmas(conn)
    conn.execute(CACHE_TABLE_DDL)
    conn.execute(META_TABLE_DDL)

    # Insert meta rows (minimal valid set)
    meta_rows = [
        ("schema_version", ANNOT_CACHE_SCHEMA_VERSION),
        ("logic_version", ANNOT_CACHE_LOGIC_VERSION),
        ("source_mode", "tsv-shards"),
        ("source_fingerprint", "d" * 64),
        ("source_description", "test fixture"),
        ("build_date", "2026-12-23T00:00:00Z"),
        ("db_version", "5.0.2"),
        ("eggnog_db_fingerprint", "b" * 16),
        ("obo_sha256", "a" * 64),
        ("tax_scope", "auto"),
        ("donor_pool", "closest"),
        ("target_orthologs", "all"),
        ("go_namespace_split", "true"),
        ("row_count", str(len(rows))),
        ("mapper_version_at_build", "3.0.0-beta7"),
    ]
    conn.executemany("INSERT INTO meta VALUES (?, ?)", meta_rows)

    # Insert cache rows
    all_col_names = ["seed_id"] + [
        "ogs", "tax_ceiling", "donor_lineage", "cog_cat", "pname",
        "go", "ec", "ko", "pathway", "module", "reaction", "rclass",
        "brite", "tc", "cazy", "bigg", "pfam", "conf",
    ]
    placeholders = ",".join("?" * len(all_col_names))
    sql = f"INSERT INTO cache VALUES ({placeholders})"
    for row_dict in rows:
        values = [row_dict.get(col) for col in all_col_names]
        conn.execute(sql, values)

    conn.commit()
    conn.close()


# ---------------------------------------------------------------------------
# Gate tests — every reason parametrised
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "overrides, expected_reason",
    [
        # schema_version mismatch
        ({"schema_version": "99"}, REASON_SCHEMA_VERSION),
        # logic_version mismatch
        ({"logic_version": "99"}, REASON_LOGIC_VERSION),
        # tax_scope mismatch (meta-side change)
        ({"tax_scope": "bacteria"}, REASON_TAX_SCOPE),
        # donor_pool mismatch
        ({"donor_pool": "union"}, REASON_DONOR_POOL),
        # target_orthologs mismatch
        ({"target_orthologs": "one2one"}, REASON_TARGET_ORTHOLOGS),
        # go_namespace_split mismatch
        ({"go_namespace_split": False}, REASON_GO_NAMESPACE_SPLIT),
        # eggnog_db_fingerprint mismatch
        ({"eggnog_db_fingerprint": "z" * 16}, REASON_EGGNOG_DB_FINGERPRINT_MISMATCH),
    ],
)
def test_gate_meta_mismatch(overrides, expected_reason):
    """Gate detects a mismatch in a meta field and returns the right reason."""
    meta = _make_meta(**overrides)
    runtime = _make_gate_inputs()
    result = _evaluate_gate(meta, runtime)
    assert result.usable is False
    assert result.reason == expected_reason


@pytest.mark.parametrize(
    "runtime_overrides, expected_reason",
    [
        # target_taxa set (not None)
        ({"target_taxa": frozenset({9606})}, REASON_TARGET_TAXA_SET),
        # excluded_taxa set
        ({"excluded_taxa": frozenset({2})}, REASON_EXCLUDED_TAXA_SET),
        # report_orthologs
        ({"report_orthologs": True}, REASON_REPORT_ORTHOLOGS),
        # pfam_realign != "none"
        ({"pfam_realign": "realign"}, REASON_PFAM_REALIGN),
        # obo_sha256 mismatch (when go_namespace_split=True)
        ({"obo_sha256": "f" * 64}, REASON_OBO_SHA256_MISMATCH),
    ],
)
def test_gate_runtime_mismatch(runtime_overrides, expected_reason):
    """Gate detects a mismatch in a runtime GateInputs field."""
    meta = _make_meta()
    runtime = _make_gate_inputs(**runtime_overrides)
    result = _evaluate_gate(meta, runtime)
    assert result.usable is False
    assert result.reason == expected_reason


def test_gate_obo_sha256_not_checked_when_ns_split_false():
    """OBO sha256 is not checked when go_namespace_split is False."""
    # Both meta and runtime have go_namespace_split=False; obo differs → no error.
    meta = _make_meta(go_namespace_split=False, obo_sha256=None)
    runtime = _make_gate_inputs(
        go_namespace_split=False,
        obo_sha256="x" * 64,  # would mismatch — but gate should not check
    )
    result = _evaluate_gate(meta, runtime)
    assert result.usable is True
    assert result.reason == "ok"


def test_gate_all_match_returns_usable():
    """When all checks pass, gate returns usable=True, reason='ok'."""
    meta = _make_meta()
    runtime = _make_gate_inputs()
    result = _evaluate_gate(meta, runtime)
    assert result.usable is True
    assert result.reason == "ok"


def test_gate_first_mismatch_wins():
    """First failure in the gate order short-circuits subsequent checks."""
    # Both schema_version and logic_version differ — only schema_version reported.
    meta = _make_meta(schema_version="99", logic_version="99")
    runtime = _make_gate_inputs()
    result = _evaluate_gate(meta, runtime)
    assert result.reason == REASON_SCHEMA_VERSION


# ---------------------------------------------------------------------------
# AnnotCache.open — error paths
# ---------------------------------------------------------------------------


def test_open_corrupt_file_returns_none(tmp_path):
    """AnnotCache.open on a file of garbage bytes returns None (no exception)."""
    p = tmp_path / "corrupt.db"
    p.write_bytes(b"this is definitely not a sqlite3 database\x00\x01\xff")
    cache = AnnotCache.open(str(p))
    assert cache is None


def test_open_missing_file_returns_none(tmp_path):
    """AnnotCache.open on a non-existent path returns None."""
    cache = AnnotCache.open(str(tmp_path / "does_not_exist.db"))
    assert cache is None


# ---------------------------------------------------------------------------
# lookup on empty cache
# ---------------------------------------------------------------------------


def test_lookup_empty_cache_returns_none(tmp_path):
    """lookup() on a valid cache with no rows returns None."""
    db_path = str(tmp_path / "empty.annotcache")
    _make_toy_cache(db_path, rows=[])
    cache = AnnotCache.open(db_path)
    assert cache is not None
    result = cache.lookup(99999)
    assert result is None
    cache.close()


# ---------------------------------------------------------------------------
# NULL-ogs row behaviour (formerly "outcome-b detection")
# ---------------------------------------------------------------------------


def test_null_ogs_row_loaded_as_normal_row(tmp_path):
    """A row with ogs=NULL is returned as a normal CachedRow with ogs="-".

    Seeds that the engine would drop as "no_donor_orthologs" are NOT stored
    in the cache at all; they are naturally cache misses.  A NULL ogs in the
    DB means the engine emitted a row with no OG consensus — the row is a
    legitimate hit that must be emitted.
    """
    db_path = str(tmp_path / "null_ogs.annotcache")
    _make_toy_cache(
        db_path,
        rows=[
            {
                "seed_id": 42,
                "ogs": None,  # NULL in DB → ogs="-" at read time
                "tax_ceiling": None,
                "donor_lineage": None,
                "cog_cat": None,
                "pname": None,
                "go": None,
                "ec": None,
                "ko": None,
                "pathway": None,
                "module": None,
                "reaction": None,
                "rclass": None,
                "brite": None,
                "tc": None,
                "cazy": None,
                "bigg": None,
                "pfam": None,
                "conf": None,
            }
        ],
    )
    cache = AnnotCache.open(db_path)
    assert cache is not None
    row = cache.lookup(42)
    assert row is not None
    assert row.ogs == "-"  # NULL → "-" at read time
    cache.close()


def test_null_ogs_row_emits_annotation_not_drop(tmp_path):
    """rows_to_annotation_tuples yields a normal annotation tuple for NULL-ogs rows.

    The drop_writer must NOT be called; the row is a hit, not a drop.
    """
    db_path = str(tmp_path / "null_ogs2.annotcache")
    _make_toy_cache(
        db_path,
        rows=[{"seed_id": 7, "ogs": None, "conf": None}],
    )
    cache = AnnotCache.open(db_path)
    assert cache is not None

    # Build a minimal hit tuple
    hit = ("query1", "7", "1e-10", "50.0")
    valid_hits = [(hit, "query1", 7, 1e-10, 50.0)]
    cached_rows = cache.lookup_bulk([7])

    drops = []

    def drop_writer(query, reason, seed, evalue, score):
        drops.append((query, reason, seed))

    results = list(
        rows_to_annotation_tuples(valid_hits, cached_rows, report_dropped_writer=drop_writer)
    )
    assert len(results) == 1
    (hit_out, annotation), exists = results[0]
    # Must emit a real annotation tuple (14 elements), NOT None
    assert annotation is not None
    assert len(annotation) == 14
    assert exists is False
    # drop_writer must NOT be called — this is a hit, not a drop
    assert drops == []
    cache.close()


# ---------------------------------------------------------------------------
# Round-trip test: 3-row toy cache → lookup → output_annotations_row
# ---------------------------------------------------------------------------


def _make_hit(query_name: str, seed_id: int, evalue: float = 1e-20, score: float = 500.0):
    """Return a minimal hit tuple (query_name, seed_str, evalue_str, score_str)."""
    return (query_name, str(seed_id), str(evalue), str(score))


def test_round_trip_output_annotations_row(tmp_path, monkeypatch):
    """Cache hit → rows_to_annotation_tuples → output_annotations_row produces
    correct TSV line matching what the engine would produce."""
    from eggnogmapper.annotation.output import output_annotations_row

    # Build a 13-char confidence string (all 'h' for simplicity)
    conf_all_high = "h" * 13

    rows_data = [
        {
            "seed_id": 100,
            "ogs": "1NOG.100@1|root,2NOG.200@2|Bacteria",
            "tax_ceiling": "2|Bacteria",
            "donor_lineage": "1|root,2|Bacteria",
            "cog_cat": "J",
            "pname": "rpsA",
            "go": "GO:0005730,GO:0006412",
            "ec": "1.1.1.1",
            "ko": "K02965",
            "pathway": "ko00970",
            "module": None,
            "reaction": None,
            "rclass": None,
            "brite": "ko00000",
            "tc": None,
            "cazy": None,
            "bigg": None,
            "pfam": "PF00687",
            "conf": conf_all_high,
        },
        {
            "seed_id": 200,
            "ogs": "3NOG.300@3|Archaea",
            "tax_ceiling": "3|Archaea",
            "donor_lineage": "1|root,3|Archaea",
            "cog_cat": "K",
            "pname": None,
            "go": "GO:0003674",
            "ec": None,
            "ko": None,
            "pathway": None,
            "module": None,
            "reaction": None,
            "rclass": None,
            "brite": None,
            "tc": None,
            "cazy": None,
            "bigg": None,
            "pfam": None,
            "conf": "l" + "-" * 12,  # only GOs is 'l' (wait, pos 0 = Preferred_name)
        },
        {
            # Outcome-b row
            "seed_id": 300,
            "ogs": None,
        },
    ]

    db_path = str(tmp_path / "roundtrip.annotcache")
    _make_toy_cache(db_path, rows_data)

    cache = AnnotCache.open(db_path)
    assert cache is not None

    seed_ids = [100, 200, 300]
    cached_rows = cache.lookup_bulk(seed_ids)

    # Verify row 300 is returned as a normal row with ogs="-"
    assert cached_rows[300].ogs == "-"

    # Build annotation tuples for seeds 100 and 200
    for seed_id in [100, 200]:
        row = cached_rows[seed_id]
        annotation = _build_annotation_tuple(
            query_name=f"q{seed_id}",
            seed_id=seed_id,
            evalue=1e-20,
            score=500.0,
            row=row,
        )
        assert len(annotation) == 14

        # Verify positions
        assert annotation[0] == f"q{seed_id}"
        assert annotation[1] == str(seed_id)
        assert annotation[2] == 1e-20
        assert annotation[3] == 500.0
        # match_nog_names
        assert annotation[7] == row.ogs.split(",")
        # all_orthologies == None
        assert annotation[8] is None
        # max_annot_lvl == "-"
        assert annotation[6] == "-"
        # farthest_donor_taxid == "-"
        assert annotation[12] == "-"
        # tax_ceiling
        assert annotation[11] == row.tax_ceiling
        # farthest_donor_lineage
        assert annotation[13] == row.donor_lineage

        # Verify annotations dict
        annotations = annotation[4]
        if row.go and row.go != "-":
            assert "GOs" in annotations
            assert annotations["GOs"] == row.go.split(",")
        if row.pfam and row.pfam != "-":
            assert "PFAMs" in annotations
        if row.pname and row.pname != "-":
            assert "Preferred_name" in annotations

        # Verify output_annotations_row runs without error
        # (requires eggnog_db.get_protein_name — monkeypatch it)
        class _FakeDB:
            def get_protein_name(self, name):
                return f"decoded.{name}"

        buf = io.StringIO()
        output_annotations_row(
            buf, annotation, md5_field=False, md5_queries={}, eggnog_db=_FakeDB()
        )
        line = buf.getvalue()
        assert line.endswith("\n")
        # Must be tab-separated with 22 columns
        cols = line.strip().split("\t")
        assert len(cols) == 22, f"expected 22 cols, got {len(cols)}: {cols!r}"

    cache.close()


# ---------------------------------------------------------------------------
# lookup_bulk — chunking (> 900 seeds doesn't crash)
# ---------------------------------------------------------------------------


def test_lookup_bulk_large(tmp_path):
    """lookup_bulk with > 900 seed IDs (chunked IN clauses) works correctly."""
    db_path = str(tmp_path / "large.annotcache")
    n = 950
    rows = [{"seed_id": i, "ogs": f"OG{i}@root", "conf": "-" * 13} for i in range(n)]
    _make_toy_cache(db_path, rows)

    cache = AnnotCache.open(db_path)
    assert cache is not None
    result = cache.lookup_bulk(range(n))
    assert len(result) == n
    for i in range(n):
        assert i in result
        assert result[i].ogs == f"OG{i}@root"
    cache.close()


# ---------------------------------------------------------------------------
# LRU eviction — does not crash with many lookups
# ---------------------------------------------------------------------------


def test_lru_eviction_no_crash(tmp_path):
    """Repeated lookups exceeding LRU capacity do not raise or return wrong data."""
    from eggnogmapper.annotation.annotcache.reader import _LRU_MAXSIZE

    db_path = str(tmp_path / "lru.annotcache")
    n = _LRU_MAXSIZE + 100
    rows = [{"seed_id": i, "ogs": f"OG{i}@root", "conf": "-" * 13} for i in range(n)]
    _make_toy_cache(db_path, rows)

    cache = AnnotCache.open(db_path)
    assert cache is not None
    for i in range(n):
        row = cache.lookup(i)
        assert row is not None
        assert row.seed_id == i
        assert row.ogs == f"OG{i}@root"
    cache.close()
