"""Tests for the strict merge safety checks in _flush_batch.

Covers:
  test_length_mismatch_raises: engine returns fewer results than fallback seeds
      → EmapperException with "length mismatch" in message.
  test_none_slot_raises: engine returns correct count but one result is None
      → EmapperException with "still None" in message.

The harness calls _flush_batch directly with a stub _LazyEngine, using
cache=None (engine-only path) so every valid hit becomes a fallback seed.
No Annotator, no DB, no pool is required.
"""

from typing import Iterator, Optional

import pytest

from eggnogmapper.annotation.annotcache.dispatcher import _flush_batch
from eggnogmapper.emapperException import EmapperException


# ---------------------------------------------------------------------------
# Minimal helpers
# ---------------------------------------------------------------------------


def _make_hit(
    query_name: str,
    seed_id: int,
    evalue: float = 1e-10,
    score: float = 100.0,
) -> list:
    """Return a minimal hit list (position 0-3 as iter_hit_lines emits)."""
    return [query_name, str(seed_id), str(evalue), str(score)]


def _make_args_tuple(hit: list) -> tuple:
    """Return a minimal args_tuple from iter_hit_lines.

    The last element is ``None`` meaning this is not a resumed hit.
    Shape mirrors what dispatch_batched assembles from iter_hit_lines output.
    """
    return (hit, True, None, None, None, "all", None, "/data", None)


class _StubLazyEngine:
    """Stub _LazyEngine that yields a fixed list from engine_only_annotate.

    Accepts any fallback_batch (content is ignored) and yields the
    pre-programmed results list unchanged so tests control the output shape.

    Args:
        results: Sequence to yield from engine_only_annotate.
    """

    def __init__(self, results: list) -> None:
        self._results = results

    def engine_only_annotate(
        self,
        fallback_batch: list,
    ) -> Iterator:
        """Yield from the pre-programmed result list."""
        yield from self._results


# ---------------------------------------------------------------------------
# test_length_mismatch_raises
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "n_seeds,engine_returns",
    [
        (3, 2),  # engine returns N-1
        (5, 3),  # engine returns N-2
        (1, 0),  # engine returns nothing for 1 seed
    ],
)
def test_length_mismatch_raises(n_seeds: int, engine_returns: int) -> None:
    """_flush_batch must raise EmapperException("length mismatch") when the
    engine returns fewer results than fallback_positions.

    With cache=None every valid hit is a fallback seed, so
    len(fallback_positions) == n_seeds.  The stub engine returns only
    ``engine_returns`` items, triggering the length guard.
    """
    hits = [_make_hit(f"q{i}", 1000 + i) for i in range(n_seeds)]
    args_tuples = [_make_args_tuple(hit) for hit in hits]

    # Build N-k fake annotation tuples (content is irrelevant for this test).
    fake_results = [
        ((hits[i], (f"annot_{i}",)), False) for i in range(engine_returns)
    ]
    stub = _StubLazyEngine(fake_results)

    with pytest.raises(EmapperException, match="length mismatch"):
        list(
            _flush_batch(
                args_tuples,
                cache=None,  # engine-only: all valid hits → fallback
                engine_lazy=stub,
                threshold_evalue=None,
                threshold_score=None,
                dropped_writer=None,
            )
        )


# ---------------------------------------------------------------------------
# test_none_slot_raises
# ---------------------------------------------------------------------------


def test_none_slot_raises() -> None:
    """_flush_batch must raise EmapperException("still None") when the engine
    returns the correct count but one result element is None.

    With cache=None, 3 seeds produce 3 fallback slots.  The stub engine
    returns 3 items, satisfying the length guard, but the middle item is None.
    After splicing, results[1] is None, which triggers the slot guard.
    """
    n_seeds = 3
    hits = [_make_hit(f"q{i}", 2000 + i) for i in range(n_seeds)]
    args_tuples = [_make_args_tuple(hit) for hit in hits]

    # Correct count but slot 1 is None (engine "returned" None for that seed).
    fake_results = [
        ((hits[0], ("annot_0",)), False),
        None,  # None result for seed 2001 — triggers the slot guard
        ((hits[2], ("annot_2",)), False),
    ]
    stub = _StubLazyEngine(fake_results)

    with pytest.raises(EmapperException, match="still None"):
        list(
            _flush_batch(
                args_tuples,
                cache=None,
                engine_lazy=stub,
                threshold_evalue=None,
                threshold_score=None,
                dropped_writer=None,
            )
        )
