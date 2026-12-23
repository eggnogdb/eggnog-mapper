"""Zero-engine-start tests for the v3.0.1 computed-seeds dispatcher.

The central claim of ITEM A is:

    When every seed in a batch is either ANNOTATED or
    COMPUTED_NO_ANNOTATION, the heavy annotation engine (and its fork
    pool, taxid array, DIAMOND lookups) must NEVER be initialised.

These tests enforce that by monkey-patching every entry point into
engine construction / pool creation and asserting the raise path is
NEVER touched for all-covered batches, while asserting it IS touched
for batches containing an UNKNOWN seed.

Guard surface (all patched to raise ``AssertionError``):

  * ``_LazyEngine._ensure_started`` — the lazy init bootstrap.
  * ``AnnotDB.load_taxids`` — the 226 MB taxid array loader.
  * ``batch_annotate._get_engine`` — the ``AnnotationEngine`` constructor.
  * ``multiprocessing.get_context`` — fork-pool creation.

The positive controls (mixed + all-unknown) replace
``_ensure_started`` with a non-raising spy; the test verifies the call
count is 1.
"""

from __future__ import annotations

import multiprocessing
import sqlite3
from pathlib import Path
from typing import Optional
from unittest.mock import MagicMock

import pytest

from eggnogmapper.annotation.annotcache.builder import CacheRow
from eggnogmapper.annotation.annotcache.builder.computed_seeds import (
    load_computed_seeds,
)
from eggnogmapper.annotation.annotcache.builder.writer import PlainWriter
from eggnogmapper.annotation.annotcache.dispatcher import (
    _LazyEngine,
    _flush_batch,
)
from eggnogmapper.annotation.annotcache.reader import AnnotCache
from eggnogmapper.annotation.annotcache.version import (
    ANNOT_CACHE_LOGIC_VERSION,
    ANNOT_CACHE_SCHEMA_VERSION,
)


# ---------------------------------------------------------------------------
# Common fixtures
# ---------------------------------------------------------------------------


def _blank_row() -> CacheRow:
    return CacheRow(
        ogs="1NOG.1@root",
        tax_ceiling="1|root",
        donor_lineage="1|root",
        cog_cat="J",
        pname="x",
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
        conf="-" * 13,
    )


def _base_meta() -> dict[str, str]:
    return {
        "schema_version": ANNOT_CACHE_SCHEMA_VERSION,
        "logic_version": ANNOT_CACHE_LOGIC_VERSION,
        "source_mode": "tsv-shards",
        "source_fingerprint": "deadbeef" * 8,
        "source_description": "test fixture",
        "build_date": "2026-12-23T00:00:00Z",
        "db_version": "5.0.2",
        "eggnog_db_fingerprint": "aa" * 8,
        "obo_sha256": "bb" * 32,
        "tax_scope": "auto",
        "donor_pool": "closest",
        "target_orthologs": "all",
        "go_namespace_split": "true",
        "mapper_version_at_build": "3.0.1-test",
    }


def _build_v2_cache(
    tmp_path: Path, *, annotated: list[int], no_annot: list[int]
) -> AnnotCache:
    """Build a v2 cache via the production writer path and open it."""
    seeds_file = tmp_path / "universe.txt"
    universe = sorted(set(annotated) | set(no_annot))
    seeds_file.write_text(
        "\n".join(str(sid) for sid in universe) + "\n", encoding="ascii"
    )
    out = tmp_path / "v2.annotcache"
    bitset, sha, count = load_computed_seeds(seeds_file)
    with PlainWriter(
        str(out),
        tmp_dir=str(tmp_path),
        meta_dict=_base_meta(),
        computed_seeds_bitset=bitset,
        computed_seeds_source=seeds_file.name,
        computed_seeds_sha256=sha,
        computed_seeds_count=count,
    ) as writer:
        for sid in annotated:
            writer.add_row(sid, _blank_row().as_tuple())

    cache = AnnotCache.open(str(out))
    assert cache is not None
    return cache


def _make_hit(query_name: str, seed_id: int) -> list[str]:
    return [query_name, str(seed_id), "1e-50", "200.0"]


def _make_args_tuple(hit: list[str]) -> tuple:
    return (hit, True, None, None, None, "all", None, "/data", None)


# ---------------------------------------------------------------------------
# Forbid-engine-start fixture
# ---------------------------------------------------------------------------


@pytest.fixture
def forbid_engine_start(monkeypatch: pytest.MonkeyPatch):
    """Patch every engine-init surface to raise AssertionError.

    Any code path under test that triggers one of these monkeypatches is
    a bug: the engine MUST NOT be instantiated for a fully-covered batch.
    """

    def _boom(*a, **kw):
        raise AssertionError(
            "engine initialisation forbidden in this test — a covered "
            "batch must not reach the heavy annotation engine"
        )

    # Lazy pool/worker bootstrap in the dispatcher.
    monkeypatch.setattr(
        "eggnogmapper.annotation.annotcache.dispatcher._LazyEngine._ensure_started",
        _boom,
    )
    # Taxid array loader on the shared AnnotDB singleton.
    monkeypatch.setattr(
        "eggnogmapper.annotation.db_sqlite.AnnotDB.load_taxids",
        _boom,
    )
    # AnnotationEngine constructor.
    monkeypatch.setattr(
        "eggnogmapper.annotation.batch_annotate._get_engine",
        _boom,
    )
    # Fork pool creation.
    monkeypatch.setattr(multiprocessing, "get_context", _boom)
    return _boom


# ---------------------------------------------------------------------------
# Negative scenarios — engine MUST NOT start
# ---------------------------------------------------------------------------


def test_all_annotated_seeds_do_not_start_engine(
    tmp_path: Path, forbid_engine_start
) -> None:
    """Every seed is ANNOTATED → no engine init, no drop writer invocation."""
    cache = _build_v2_cache(
        tmp_path, annotated=[1, 2, 3, 4, 5], no_annot=[]
    )
    try:
        engine_lazy = _LazyEngine(
            annotator=MagicMock(cpu=1),
            eggnog_db=MagicMock(),
            ceiling_resolver=MagicMock(),
        )
        drop_calls: list[tuple] = []

        batch = [
            _make_args_tuple(_make_hit(f"q{i}", sid))
            for i, sid in enumerate((1, 2, 3, 4, 5))
        ]
        results = list(
            _flush_batch(
                batch,
                cache=cache,
                engine_lazy=engine_lazy,
                threshold_evalue=None,
                threshold_score=None,
                dropped_writer=lambda *a: drop_calls.append(a),
            )
        )
        assert len(results) == 5
        for (_hit, annot), exists in results:
            assert annot is not None, "annotated seeds must yield a real tuple"
            assert exists is False
        assert drop_calls == [], "annotated seeds must not hit the drop writer"
    finally:
        cache.close()


def test_all_no_annot_seeds_do_not_start_engine(
    tmp_path: Path, forbid_engine_start
) -> None:
    """Every seed is COMPUTED_NO_ANNOTATION → no engine, drop writer gets
    the authoritative 'no_donor_orthologs' reason for every seed."""
    cache = _build_v2_cache(
        tmp_path, annotated=[], no_annot=[10, 20, 30]
    )
    try:
        engine_lazy = _LazyEngine(
            annotator=MagicMock(cpu=1),
            eggnog_db=MagicMock(),
            ceiling_resolver=MagicMock(),
        )
        drop_calls: list[tuple] = []

        batch = [
            _make_args_tuple(_make_hit(f"q{i}", sid))
            for i, sid in enumerate((10, 20, 30))
        ]
        results = list(
            _flush_batch(
                batch,
                cache=cache,
                engine_lazy=engine_lazy,
                threshold_evalue=None,
                threshold_score=None,
                dropped_writer=lambda *a: drop_calls.append(a),
            )
        )
        assert len(results) == 3
        for (_hit, annot), exists in results:
            assert annot is None, "no-annot seeds must emit a drop (annot=None)"
            assert exists is False
        assert len(drop_calls) == 3
        for call in drop_calls:
            # (query_name, reason, seed_id_str, evalue, score)
            assert call[1] == "no_donor_orthologs"
    finally:
        cache.close()


def test_mixed_annotated_and_no_annot_do_not_start_engine(
    tmp_path: Path, forbid_engine_start
) -> None:
    """Interleaved ANNOTATED + COMPUTED_NO_ANNOTATION batch: still no engine.

    Also verifies order preservation: results come out in input order.
    """
    cache = _build_v2_cache(
        tmp_path, annotated=[1, 3, 5], no_annot=[2, 4, 6]
    )
    try:
        engine_lazy = _LazyEngine(
            annotator=MagicMock(cpu=1),
            eggnog_db=MagicMock(),
            ceiling_resolver=MagicMock(),
        )
        drop_calls: list[tuple] = []

        order = [1, 2, 3, 4, 5, 6]
        batch = [
            _make_args_tuple(_make_hit(f"q{i}", sid))
            for i, sid in enumerate(order)
        ]
        results = list(
            _flush_batch(
                batch,
                cache=cache,
                engine_lazy=engine_lazy,
                threshold_evalue=None,
                threshold_score=None,
                dropped_writer=lambda *a: drop_calls.append(a),
            )
        )
        assert len(results) == 6
        for i, ((hit, annot), exists) in enumerate(results):
            assert hit[0] == f"q{i}", "order must be preserved"
            sid = order[i]
            if sid % 2 == 1:
                assert annot is not None, f"seed {sid} expected ANNOTATED"
            else:
                assert annot is None, f"seed {sid} expected NO_DONOR_ORTHOLOGS drop"
            assert exists is False

        assert len(drop_calls) == 3
        for call in drop_calls:
            assert call[1] == "no_donor_orthologs"
    finally:
        cache.close()


# ---------------------------------------------------------------------------
# Positive scenarios — engine MUST start (exactly once)
# ---------------------------------------------------------------------------


def _install_spy_ensure_started(
    monkeypatch: pytest.MonkeyPatch,
) -> MagicMock:
    """Replace ``_ensure_started`` with a non-raising spy and return it.

    Used in positive-control tests where the engine SHOULD be invoked.
    The spy keeps the internal ``_started`` flag flipped so the dispatcher
    does not retry.
    """
    spy = MagicMock()

    def _spy_impl(self):
        spy()
        self._started = True

    monkeypatch.setattr(
        "eggnogmapper.annotation.annotcache.dispatcher._LazyEngine._ensure_started",
        _spy_impl,
    )
    return spy


def test_mixed_with_unknown_triggers_engine(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """2 ANNOTATED + 1 UNKNOWN → engine init path MUST fire exactly once.

    Strategy: install a non-raising spy for ``_ensure_started`` and stub
    ``annotate_batch`` with a generator that yields a trivial drop. The
    real ``engine_only_annotate`` body runs (it is a generator, consumed
    via ``list(...)``), calls our spy, then iterates the stubbed
    ``annotate_batch``.
    """
    cache = _build_v2_cache(
        tmp_path, annotated=[1, 2], no_annot=[7]
    )
    try:
        spy = _install_spy_ensure_started(monkeypatch)

        # Stub annotate_batch: the import happens lazily inside
        # engine_only_annotate; patch the module-level symbol so the
        # import resolves to our fake.
        def _fake_annotate_batch(fallback_batch, *a, **kw):
            for args in fallback_batch:
                yield ((args[0], None), False)

        monkeypatch.setattr(
            "eggnogmapper.annotation.batch_annotate.annotate_batch",
            _fake_annotate_batch,
        )

        annotator_mock = MagicMock(
            cpu=1,
            annot=True,
            target_orthologs="all",
            target_taxa=None,
            excluded_taxa=None,
            annot_score=None,
            annot_evalue=None,
            donor_pool="closest",
            lazy_cascade=False,
            annot_batch_size=100,
        )
        annotator_mock._dropped_writer = None

        engine_lazy = _LazyEngine(
            annotator=annotator_mock,
            eggnog_db=MagicMock(),
            ceiling_resolver=MagicMock(),
        )

        batch = [
            _make_args_tuple(_make_hit("q0", 1)),   # ANNOTATED
            _make_args_tuple(_make_hit("q1", 2)),   # ANNOTATED
            _make_args_tuple(_make_hit("q2", 99)),  # UNKNOWN → engine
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
        assert spy.call_count == 1, (
            f"_ensure_started must be called exactly once when an UNKNOWN "
            f"seed is present; observed {spy.call_count} calls"
        )
    finally:
        cache.close()


def test_all_unknown_seeds_trigger_engine_once(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Batch consists entirely of UNKNOWN seeds → engine init runs once;
    every seed lands in the fallback batch."""
    cache = _build_v2_cache(
        tmp_path, annotated=[1], no_annot=[2]
    )
    try:
        spy = _install_spy_ensure_started(monkeypatch)
        captured: list[list] = []

        def _fake_annotate_batch(fallback_batch, *a, **kw):
            captured.append(list(fallback_batch))
            for args in fallback_batch:
                yield ((args[0], None), False)

        monkeypatch.setattr(
            "eggnogmapper.annotation.batch_annotate.annotate_batch",
            _fake_annotate_batch,
        )

        annotator_mock = MagicMock(
            cpu=1,
            annot=True,
            target_orthologs="all",
            target_taxa=None,
            excluded_taxa=None,
            annot_score=None,
            annot_evalue=None,
            donor_pool="closest",
            lazy_cascade=False,
            annot_batch_size=100,
        )
        annotator_mock._dropped_writer = None

        engine_lazy = _LazyEngine(
            annotator=annotator_mock,
            eggnog_db=MagicMock(),
            ceiling_resolver=MagicMock(),
        )

        # Seeds 100, 200 are outside the declared universe → UNKNOWN.
        batch = [
            _make_args_tuple(_make_hit("q0", 100)),
            _make_args_tuple(_make_hit("q1", 200)),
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
        assert spy.call_count == 1
        assert len(captured) == 1, "engine fallback must be invoked exactly once"
        assert len(captured[0]) == 2, (
            "both UNKNOWN seeds must land in the fallback batch"
        )
    finally:
        cache.close()
