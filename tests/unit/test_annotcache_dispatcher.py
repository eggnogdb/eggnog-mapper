"""Unit tests for eggnogmapper.annotation.annotcache.dispatcher.

Covers:
  T-route-all-hit:  All seeds in cache → engine never instantiated.
  T-route-miss:     All seeds miss cache → engine called with correct batch.
  T-route-mixed:    Cache hits + NULL-ogs hits + misses → output in input order.
  T-route-no-cache: cache=None (engine-only path) → all go to engine.
  T-order-preserved: Mixed batch position order survives routing.
  T-invalid-hits:   Invalid hits (filter_out) are dropped before cache lookup.
  T-null-ogs:       NULL-ogs cached rows emit a normal annotation tuple (not a
                    drop); engine-dropped seeds are not in the cache and reach
                    the engine on the fallback path.
"""

import sqlite3
from typing import Optional
from unittest.mock import MagicMock, patch

import pytest

from eggnogmapper.annotation.annotcache.dispatcher import (
    _LazyEngine,
    _flush_batch,
    _validate_hit_line,
)
from eggnogmapper.annotation.annotcache.meta import CacheGateResult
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


def _make_hit(query_name: str, seed_id: int, evalue: float = 1e-10, score: float = 100.0):
    """Return a minimal hit list (as emitted by iter_hit_lines source)."""
    return [query_name, str(seed_id), str(evalue), str(score)]


def _make_args_tuple(hit, *, annot_score=None, annot_evalue=None):
    """Return a minimal args_tuple from iter_hit_lines (last element = None = not resumed)."""
    return (hit, True, annot_score, annot_evalue, None, "all", None, "/data", None)


def _make_cached_row(
    seed_id: int,
    *,
    ogs: str = "1NOG.1@root",
    conf: str = "-" * 13,
) -> CachedRow:
    """Build a CachedRow fixture directly."""
    return CachedRow(
        seed_id=seed_id,
        ogs=ogs,
        tax_ceiling="1|root",
        donor_lineage="1|root",
        cog_cat="J",
        pname="testprot",
        go="-",
        ec="-",
        ko="-",
        pathway="-",
        module="-",
        reaction="-",
        rclass="-",
        brite="-",
        tc="-",
        cazy="-",
        bigg="-",
        pfam="-",
        conf=conf,
    )


def _make_toy_cache(path: str, seed_rows: list[dict]) -> AnnotCache:
    """Write a minimal cache DB and return an open AnnotCache."""
    conn = sqlite3.connect(path)
    apply_build_pragmas(conn)
    conn.execute(CACHE_TABLE_DDL)
    conn.execute(META_TABLE_DDL)
    meta_rows = [
        ("schema_version", ANNOT_CACHE_SCHEMA_VERSION),
        ("logic_version", ANNOT_CACHE_LOGIC_VERSION),
        ("source_mode", "tsv-shards"),
        ("source_fingerprint", "d" * 64),
        ("source_description", "test"),
        ("build_date", "2026-12-23T00:00:00Z"),
        ("db_version", "5.0.2"),
        ("eggnog_db_fingerprint", "b" * 16),
        ("obo_sha256", "a" * 64),
        ("tax_scope", "auto"),
        ("donor_pool", "closest"),
        ("target_orthologs", "all"),
        ("go_namespace_split", "true"),
        ("row_count", str(len(seed_rows))),
        ("mapper_version_at_build", "3.0.0-beta7"),
    ]
    conn.executemany("INSERT INTO meta VALUES (?, ?)", meta_rows)
    for r in seed_rows:
        sid = r["seed_id"]
        ogs = r.get("ogs")
        conn.execute(
            "INSERT INTO cache (seed_id, ogs, conf) VALUES (?,?,?)",
            (sid, ogs, r.get("conf", "-" * 13)),
        )
    conn.commit()
    conn.close()
    return AnnotCache.open(path)


# ---------------------------------------------------------------------------
# _validate_hit_line
# ---------------------------------------------------------------------------


def test_validate_hit_line_valid():
    hit = _make_hit("q1", 42)
    args = _make_args_tuple(hit)
    result = _validate_hit_line(args, threshold_evalue=None, threshold_score=None, dropped_writer=None)
    assert result is not None
    parsed_hit, query_name, seed_id, evalue, score = result
    assert seed_id == 42
    assert query_name == "q1"


def test_validate_hit_line_error_seed():
    hit = ["-", "-", "1e-10", "50.0"]
    args = _make_args_tuple(hit)
    drops = []
    result = _validate_hit_line(
        args,
        threshold_evalue=None,
        threshold_score=None,
        dropped_writer=lambda q, r, s, e, sc: drops.append(r),
    )
    assert result is None
    assert "error_seed" in drops


def test_validate_hit_line_evalue_too_high():
    hit = _make_hit("q1", 10, evalue=0.1, score=50.0)
    args = _make_args_tuple(hit)
    drops = []
    result = _validate_hit_line(
        args,
        threshold_evalue=1e-5,
        threshold_score=None,
        dropped_writer=lambda q, r, s, e, sc: drops.append(r),
    )
    assert result is None
    assert "evalue_above_threshold" in drops


def test_validate_hit_line_non_integer_seed():
    hit = ["q1", "not_an_int", "1e-10", "50.0"]
    args = _make_args_tuple(hit)
    drops = []
    result = _validate_hit_line(
        args,
        threshold_evalue=None,
        threshold_score=None,
        dropped_writer=lambda q, r, s, e, sc: drops.append(r),
    )
    assert result is None
    assert "non_integer_seed_id" in drops


# ---------------------------------------------------------------------------
# _flush_batch — engine not called on all-cache-hit batch
# ---------------------------------------------------------------------------


def test_flush_all_cache_hits_no_engine(tmp_path):
    """When all valid hits are in the cache, engine_lazy.engine_only_annotate
    must NOT be called."""
    db_path = str(tmp_path / "hits.annotcache")
    cache = _make_toy_cache(
        db_path,
        [
            {"seed_id": 1, "ogs": "1NOG.1@root", "conf": "-" * 13},
            {"seed_id": 2, "ogs": "2NOG.2@root", "conf": "-" * 13},
        ],
    )

    engine_lazy = MagicMock(spec=_LazyEngine)
    engine_lazy.engine_only_annotate.side_effect = AssertionError(
        "engine must not be called on all-cache-hit batch"
    )

    batch = [
        _make_args_tuple(_make_hit("q1", 1)),
        _make_args_tuple(_make_hit("q2", 2)),
    ]

    results = list(
        _flush_batch(
            batch,
            cache=cache,
            engine_lazy=engine_lazy,
            threshold_evalue=None,
            threshold_score=None,
            dropped_writer=None,
        )
    )

    assert len(results) == 2
    engine_lazy.engine_only_annotate.assert_not_called()
    cache.close()


# ---------------------------------------------------------------------------
# _flush_batch — ordering with mixed cache hits + drops + misses
# ---------------------------------------------------------------------------


def test_flush_mixed_batch_ordering(tmp_path):
    """Results must be in input order: cache hit, NULL-ogs cache hit, cache miss.

    Previously seed 20 (ogs=NULL) was treated as an outcome-b drop and emitted
    with annotation=None.  After the v3.0.1 fix, all cached rows emit a real
    annotation tuple — including rows where ogs="-" (NULL in DB).  Engine-dropped
    seeds are NOT in the cache and reach the engine on the fallback path.
    """
    db_path = str(tmp_path / "mixed.annotcache")
    cache = _make_toy_cache(
        db_path,
        [
            {"seed_id": 10, "ogs": "1NOG.1@root", "conf": "-" * 13},  # cache hit
            {"seed_id": 20, "ogs": None, "conf": "-" * 13},  # NULL-ogs → still a hit
            # seed 30: miss (not in cache) → engine fallback
        ],
    )

    # Mock engine: returns a fake annotation for seed 30
    fake_annotation = ("q3", "30", 1e-5, 80.0, {}, ("-", "-", "-"), "-", [], None, None, {}, "-", "-", "-")

    engine_lazy = MagicMock(spec=_LazyEngine)
    engine_lazy.engine_only_annotate.return_value = iter(
        [((["q3", "30", "1e-5", "80.0"], fake_annotation), False)]
    )

    batch = [
        _make_args_tuple(_make_hit("q1", 10)),   # pos 0 → cache hit (ogs populated)
        _make_args_tuple(_make_hit("q2", 20)),   # pos 1 → cache hit (ogs="-")
        _make_args_tuple(_make_hit("q3", 30)),   # pos 2 → engine miss
    ]

    results = list(
        _flush_batch(
            batch,
            cache=cache,
            engine_lazy=engine_lazy,
            threshold_evalue=None,
            threshold_score=None,
            dropped_writer=None,
        )
    )

    assert len(results) == 3

    # pos 0: cache hit → annotation not None (seed 10 has ogs)
    (hit0, annot0), exists0 = results[0]
    assert hit0[0] == "q1"
    assert annot0 is not None  # cache hit gives annotation
    assert exists0 is False

    # pos 1: NULL-ogs cache hit → annotation must be a real 14-tuple, NOT None
    (hit1, annot1), exists1 = results[1]
    assert hit1[0] == "q2"
    assert annot1 is not None, (
        "NULL-ogs cached rows must emit a real annotation tuple after v3.0.1 fix"
    )
    assert len(annot1) == 14
    assert exists1 is False

    # pos 2: engine result
    (hit2, annot2), exists2 = results[2]
    assert hit2[0] == "q3"
    # annotation comes from engine mock
    assert exists2 is False

    cache.close()


# ---------------------------------------------------------------------------
# _flush_batch — no-cache (engine-only) path
# ---------------------------------------------------------------------------


def test_flush_no_cache_all_to_engine(tmp_path):
    """When cache=None, all valid hits go to the engine."""
    engine_calls = []

    def mock_engine_annotate(fallback_batch):
        engine_calls.append(len(fallback_batch))
        for args_tuple in fallback_batch:
            hit = args_tuple[0]
            yield ((hit, None), False)  # minimal engine result

    engine_lazy = MagicMock(spec=_LazyEngine)
    engine_lazy.engine_only_annotate.side_effect = mock_engine_annotate

    batch = [
        _make_args_tuple(_make_hit("q1", 1)),
        _make_args_tuple(_make_hit("q2", 2)),
        _make_args_tuple(_make_hit("q3", 3)),
    ]

    results = list(
        _flush_batch(
            batch,
            cache=None,  # engine-only path
            engine_lazy=engine_lazy,
            threshold_evalue=None,
            threshold_score=None,
            dropped_writer=None,
        )
    )

    assert len(results) == 3
    # All 3 valid hits went to the engine
    assert engine_calls == [3]


# ---------------------------------------------------------------------------
# _flush_batch — invalid hits before cache lookup
# ---------------------------------------------------------------------------


def test_flush_invalid_hits_dropped_before_lookup(tmp_path):
    """Invalid hits (error_seed) are dropped before the cache is queried."""
    db_path = str(tmp_path / "inv.annotcache")
    cache = _make_toy_cache(
        db_path,
        [{"seed_id": 5, "ogs": "1NOG.5@root", "conf": "-" * 13}],
    )

    engine_lazy = MagicMock(spec=_LazyEngine)

    # First hit: "-" (error_seed); second hit: valid seed in cache
    batch = [
        _make_args_tuple(["-", "-", "1e-10", "50.0"]),
        _make_args_tuple(_make_hit("q2", 5)),
    ]

    drops = []
    results = list(
        _flush_batch(
            batch,
            cache=cache,
            engine_lazy=engine_lazy,
            threshold_evalue=None,
            threshold_score=None,
            dropped_writer=lambda q, r, s, e, sc: drops.append(r),
        )
    )

    assert len(results) == 2
    # First result: dropped (annotation=None)
    (hit0, annot0), _ = results[0]
    assert annot0 is None
    # Second result: cache hit (annotation not None)
    (hit1, annot1), _ = results[1]
    assert annot1 is not None
    # Drop writer called once for the invalid seed
    assert drops == ["error_seed"]
    # Engine not called (all coverage via cache)
    engine_lazy.engine_only_annotate.assert_not_called()

    cache.close()


# ---------------------------------------------------------------------------
# _LazyEngine — shutdown idempotent when never started
# ---------------------------------------------------------------------------


def test_lazy_engine_shutdown_before_start():
    """shutdown() is safe to call when the engine was never started."""
    ann = MagicMock()
    ann.cpu = 1
    engine_lazy = _LazyEngine(annotator=ann, eggnog_db=MagicMock(), ceiling_resolver=MagicMock())
    # Must not raise
    engine_lazy.shutdown()
    engine_lazy.shutdown()  # second call also safe
