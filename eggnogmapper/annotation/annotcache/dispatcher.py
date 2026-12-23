"""Cache-aware batch dispatcher for Annotator._annotate_batched.

Implements the routing logic that:
  1. Accumulates hits from ``iter_hit_lines`` into seed-distinct batches
     (identical sizing logic to today's ``_annotate_batched``).
  2. For each batch: validates hits, looks up the cache, and routes:
       - Cache hit   → annotation tuple reconstructed from CachedRow.
       - Cache miss  → collected for lazy engine fallback; engine emits the
                       authoritative drop (reason "no_donor_orthologs") for
                       seeds the engine would have dropped.
       - Invalid hit → dropped immediately (filter_out or non-integer seed).
       - Resume hit  → yielded immediately (``exists=True``).
  3. Fallback seeds are sent to ``_LazyEngine.engine_only_annotate`` which
     lazily initialises the multiprocessing pool on the first call.

Order preservation:
    Mixed batches use a position-indexed result buffer.  After the cache
    lookup and engine fallback complete, results are emitted in input order.
    Engine results are spliced back at their recorded positions so the global
    output order is identical to ``iter_hit_lines`` order.

Applied-filters provenance:
    The dispatcher logs one yellow/blue status line.  Injecting the
    ``"annotation_cache"`` key into ``Annotator._applied_filters()`` is
    wired in ``annotator.py``.
"""

import logging
import sys
from typing import TYPE_CHECKING, Callable, Iterator, Optional

from eggnogmapper.annotation.annotcache.meta import CacheGateResult
from eggnogmapper.emapperException import EmapperException
from eggnogmapper.annotation.annotcache.reader import (
    AnnotCache,
    CachedRow,
    _build_annotation_tuple,
)
from eggnogmapper.annotation.batch_annotate import NO_DONOR_ORTHOLOGS, filter_out
from eggnogmapper.utils import colorify

if TYPE_CHECKING:
    from eggnogmapper.annotation.annotator import Annotator
    from eggnogmapper.annotator.e7.ceiling import TaxScopeCeilingResolver

logger = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# _LazyEngine
# ---------------------------------------------------------------------------


class _LazyEngine:
    """Owns the AnnotationEngine and multiprocessing.Pool singletons.

    Constructed cheaply (no DB handles, no pool) alongside the dispatcher.
    The first call to ``engine_only_annotate`` triggers pool creation and
    signal forwarding — the same code that today lives in
    ``Annotator._annotate_batched`` lines 375-422.

    ``shutdown()`` is idempotent and safe even when
    ``engine_only_annotate`` was never called.

    Args:
        annotator: The ``Annotator`` instance for this run.
        eggnog_db: Open annotation DB object.
        ceiling_resolver: Pre-built ``TaxScopeCeilingResolver``.
    """

    def __init__(
        self,
        *,
        annotator: "Annotator",
        eggnog_db,
        ceiling_resolver: "TaxScopeCeilingResolver",
    ) -> None:
        self._annotator = annotator
        self._eggnog_db = eggnog_db
        self._ceiling_resolver = ceiling_resolver
        self._pool = None
        self._orig_sigterm = None
        self._orig_sigint = None
        self._started: bool = False

    def _ensure_started(self) -> None:
        """Lazily initialise the pool and signal handlers (called once).

        Mirrors the pool-creation block from ``Annotator._annotate_batched``
        (lines 375-422) exactly, so signal handling and fork-COW semantics are
        preserved.
        """
        if self._started:
            return
        self._started = True

        ann = self._annotator
        n_workers = max(int(getattr(ann, "cpu", 1) or 1), 1)
        # Populate taxid array before any engine use; also pre-fork for COW sharing when a pool is created.
        self._eggnog_db.load_taxids()
        if n_workers > 1:
            import multiprocessing
            import signal as _signal

            from eggnogmapper.annotation.batch_annotate import _get_engine
            from eggnogmapper.annotator.e7.annotate import (
                _register_worker_engine,
                _worker_init_after_fork,
            )

            engine = _get_engine(
                self._eggnog_db,
                self._ceiling_resolver,
                ann.donor_pool,
                ann.lazy_cascade,
            )
            _register_worker_engine(engine)
            ctx = multiprocessing.get_context("fork")
            self._pool = ctx.Pool(n_workers, initializer=_worker_init_after_fork)
            print(
                colorify(
                    f"Annotation pool: {n_workers} workers (fork) [cache fallback]",
                    "lblue",
                ),
                file=sys.stderr,
            )

            def _pool_signal_handler(signum, frame, _pool=self._pool):
                try:
                    if self._orig_sigterm is not None:
                        _signal.signal(_signal.SIGTERM, self._orig_sigterm)
                    if self._orig_sigint is not None:
                        _signal.signal(_signal.SIGINT, self._orig_sigint)
                    _pool.terminate()
                except Exception:
                    pass
                import os as _os
                _os.kill(_os.getpid(), signum)

            try:
                self._orig_sigterm = _signal.signal(
                    _signal.SIGTERM, _pool_signal_handler
                )
                self._orig_sigint = _signal.signal(
                    _signal.SIGINT, _pool_signal_handler
                )
            except (ValueError, OSError):
                pass  # Not in main thread — skip signal forwarding.

    def engine_only_annotate(
        self,
        fallback_batch: list,
    ) -> Iterator[tuple[tuple[tuple, Optional[tuple]], bool]]:
        """Annotate a pre-collected fallback batch through the engine.

        Triggers lazy pool init on first call.  ``fallback_batch`` contains
        the original ``args_tuple`` items from ``iter_hit_lines`` (the same
        shape ``annotate_batch`` expects).

        Note: ``annotate_batch`` re-validates the hits (filter_out + int cast).
        Since fallback items are pre-validated in the dispatcher, they will all
        pass re-validation — no double-drop behaviour.

        Args:
            fallback_batch: List of ``args_tuple`` items (original
                ``iter_hit_lines`` output) for seeds that were not in the cache.

        Yields:
            ``((hit, annotation_or_None), False)`` pairs in input order.
        """
        from eggnogmapper.annotation.batch_annotate import annotate_batch

        self._ensure_started()
        ann = self._annotator
        yield from annotate_batch(
            fallback_batch,
            self._eggnog_db,
            annot=ann.annot,
            target_orthologs=ann.target_orthologs,
            target_taxa=ann.target_taxa,
            excluded_taxa=ann.excluded_taxa,
            seed_ortholog_score=ann.annot_score,
            seed_ortholog_evalue=ann.annot_evalue,
            ceiling_resolver=self._ceiling_resolver,
            donor_pool=ann.donor_pool,
            lazy_cascade=ann.lazy_cascade,
            pool=self._pool,
            dropped_writer=ann._dropped_writer,
            sub_batch_size=ann.annot_batch_size,
        )

    def shutdown(self) -> None:
        """Shut down the pool and restore signal handlers (idempotent)."""
        import signal as _sig
        import threading as _thr

        for _snum, _orig in (
            (_sig.SIGTERM, self._orig_sigterm),
            (_sig.SIGINT, self._orig_sigint),
        ):
            if _orig is not None:
                try:
                    _sig.signal(_snum, _orig)
                except (ValueError, OSError):
                    pass

        if self._pool is not None:
            self._pool.close()
            _t = _thr.Thread(target=self._pool.join, daemon=True)
            _t.start()
            _t.join(timeout=120)
            if _t.is_alive():
                print(
                    colorify(
                        "WARNING: annotation workers did not exit within "
                        "120 s; force-terminating.",
                        "red",
                    ),
                    file=sys.stderr,
                )
                self._pool.terminate()
                self._pool.join()
            self._pool = None


# ---------------------------------------------------------------------------
# _validate_hit_line — local equivalent of the future batch_annotate._validate_hits
# ---------------------------------------------------------------------------


def _validate_hit_line(
    args_tuple: tuple,
    threshold_evalue: Optional[float],
    threshold_score: Optional[float],
    dropped_writer: Optional[Callable],
) -> Optional[tuple[tuple, str, int, float, float]]:
    """Validate a single ``args_tuple`` from ``iter_hit_lines``.

    Returns ``(hit, query_name, seed_id, evalue, score)`` on success, or
    ``None`` if the hit is filtered out (the dropped-writer is called and the
    caller should yield ``((hit, None), False)``).

    Args:
        args_tuple: One element from ``iter_hit_lines``.
        threshold_evalue: Maximum allowed e-value (``None`` = no limit).
        threshold_score: Minimum required bit-score (``None`` = no limit).
        dropped_writer: Optional drop-log callback.

    Returns:
        Parsed ``(hit, query_name, seed_id, evalue, score)`` or ``None``.
    """
    hit = args_tuple[0]
    query_name: str = hit[0]
    best_hit_name: str = hit[1]
    best_hit_evalue = float(hit[2])
    best_hit_score = float(hit[3])

    reason = filter_out(
        best_hit_name,
        best_hit_evalue,
        best_hit_score,
        threshold_evalue,
        threshold_score,
    )
    if reason is not None:
        if dropped_writer is not None:
            dropped_writer(
                query_name, reason, best_hit_name, best_hit_evalue, best_hit_score
            )
        return None

    try:
        seed_id = int(best_hit_name)
    except ValueError:
        logger.warning(
            "Cannot parse integer seed ID from '%s'; skipping hit "
            "(DB version mismatch?)",
            best_hit_name,
        )
        if dropped_writer is not None:
            dropped_writer(
                query_name,
                "non_integer_seed_id",
                best_hit_name,
                best_hit_evalue,
                best_hit_score,
            )
        return None

    return (hit, query_name, seed_id, best_hit_evalue, best_hit_score)


# ---------------------------------------------------------------------------
# dispatch_batched
# ---------------------------------------------------------------------------


def dispatch_batched(
    annotator: "Annotator",
    hits_gen_func,
    annots_parser,
    eggnog_db,
    *,
    cache: Optional[AnnotCache],
    gate: CacheGateResult,
    ceiling_resolver: Optional["TaxScopeCeilingResolver"] = None,
) -> Iterator[tuple[tuple[tuple, Optional[tuple]], bool]]:
    """Batch dispatcher: routes hits through cache or engine, in input order.

    Mirrors the accumulation loop of ``Annotator._annotate_batched`` (using
    the same distinct-seed batch sizing) and replaces it with a cache-aware
    routing layer.

    When ``cache`` is ``None`` (gate refused, CLI-disabled, or file missing)
    every batch goes straight to the engine.  When ``cache`` is set, the
    dispatcher performs a single ``lookup_bulk`` per batch and routes:

    - **Resume** hits (``args_tuple[-1] is not None``): yielded immediately.
    - **Invalid** hits (filter_out / non-integer seed): yielded as
      ``((hit, None), False)`` after calling the drop-log.
    - **Cache hit**: annotation tuple built from the ``CachedRow`` and
      yielded.  Seeds with ``ogs = "-"`` (NULL in DB) produce a legitimate
      annotation tuple — they are hits, not drops.
    - **Cache miss**: collected into ``fallback_batch`` and annotated via
      ``_LazyEngine.engine_only_annotate`` (pool created lazily on first
      call).  Engine-dropped seeds (``"no_donor_orthologs"``) surface through
      the engine on the fallback path with the authoritative reason string.

    Order preservation:
        A position-indexed result buffer (one slot per args_tuple in the
        batch) guarantees that engine results are spliced back at their
        original positions before yielding.

    Applied-filters provenance:
        A single INFO/WARNING line is logged here.  Injecting
        ``"annotation_cache"`` into ``Annotator._applied_filters()`` is
        wired in ``annotator.py``.

    Args:
        annotator: The ``Annotator`` instance for this run.
        hits_gen_func: Iterable of hit tuples from the search phase.
        annots_parser: Resume-mode annotation parser (or ``None``).
        eggnog_db: Open annotation DB object.
        cache: Open ``AnnotCache`` or ``None`` (engine-only path).
        gate: ``CacheGateResult``; the dispatcher trusts the caller's
            decision — ``cache`` must be ``None`` when ``gate.usable`` is
            ``False``.

    Yields:
        ``((hit, annotation_or_None), False)`` or ``((hit, annotation), True)``
        pairs in ``iter_hit_lines`` order.
    """
    # Emit one user-visible status line to stderr (colorified as the codebase convention).
    if cache is not None and gate.usable:
        print(colorify("annotation cache: used", "green"), file=sys.stderr)
        # Secondary line: the computed-seeds short-circuit is active.  Only
        # emitted when the cache carries a populated no-annot table — v1
        # caches and v2-list_used-false caches degrade silently.
        if getattr(cache.meta, "list_used", False):
            list_count = getattr(cache.meta, "list_count", None)
            if list_count is not None:
                print(
                    colorify(
                        f"annotation cache: computed-seeds list active "
                        f"({list_count} ids)",
                        "lblue",
                    ),
                    file=sys.stderr,
                )
    else:
        reason = gate.reason
        print(
            colorify(f"annotation cache disabled: {reason}", "yellow"),
            file=sys.stderr,
        )

    ann = annotator
    threshold_evalue: Optional[float] = ann.annot_evalue
    threshold_score: Optional[float] = ann.annot_score
    dropped_writer: Optional[Callable] = ann._dropped_writer

    # Batch sizing mirrors _annotate_batched exactly.
    n_workers = max(int(getattr(ann, "cpu", 1) or 1), 1)
    sub_batch_size: int = ann.annot_batch_size
    target: int = max(1000, n_workers * sub_batch_size * 2)
    line_cap: int = target * 20

    # Accept ceiling_resolver from the caller (Annotator._annotate_batched builds it
    # once per run); build internally only when not provided, so dispatcher unit
    # tests can omit the annotator without TypeError.
    if ceiling_resolver is None:
        from eggnogmapper.annotator.e7.ceiling import TaxScopeCeilingResolver
        from eggnogmapper.annotation.batch_annotate import get_lineage_cache
        from eggnogmapper.common import get_ncbitaxadb_file

        taxa_db = get_ncbitaxadb_file()
        lineage_cache = get_lineage_cache()
        ceiling_resolver = TaxScopeCeilingResolver.build(
            lineage_cache=lineage_cache,
            mode=ann.tax_scope,
            taxa_db_path=taxa_db,
        )

    engine_lazy = _LazyEngine(
        annotator=ann,
        eggnog_db=eggnog_db,
        ceiling_resolver=ceiling_resolver,
    )

    batch: list = []
    distinct: int = 0
    last_seed: Optional[str] = None

    def _flush(b: list) -> Iterator[tuple[tuple[tuple, Optional[tuple]], bool]]:
        yield from _flush_batch(
            b,
            cache=cache,
            engine_lazy=engine_lazy,
            threshold_evalue=threshold_evalue,
            threshold_score=threshold_score,
            dropped_writer=dropped_writer,
        )

    try:
        for args_tuple in ann.iter_hit_lines(hits_gen_func, annots_parser):
            # Resume path: annotation already computed.
            if args_tuple[-1] is not None:
                yield ((args_tuple[0], args_tuple[-1]), True)
                continue

            seed = args_tuple[0][1]  # hit[1] = best_hit_name (string)
            if seed != last_seed:
                # New seed block: flush if batch is full.
                if distinct >= target or len(batch) >= line_cap:
                    yield from _flush(batch)
                    batch = []
                    distinct = 0
                distinct += 1
                last_seed = seed
            batch.append(args_tuple)

        if batch:
            yield from _flush(batch)

    except EmapperException:
        raise
    except Exception as exc:
        import traceback

        traceback.print_exc()
        raise EmapperException(f"Error: dispatch_batched failed: {exc}") from exc
    finally:
        engine_lazy.shutdown()


def _flush_batch(
    batch: list,
    *,
    cache: Optional[AnnotCache],
    engine_lazy: _LazyEngine,
    threshold_evalue: Optional[float],
    threshold_score: Optional[float],
    dropped_writer: Optional[Callable],
) -> Iterator[tuple[tuple[tuple, Optional[tuple]], bool]]:
    """Process one complete batch, routing to cache and/or engine.

    Args:
        batch: List of ``args_tuple`` items from ``iter_hit_lines``.
        cache: Open ``AnnotCache`` or ``None`` for engine-only.
        engine_lazy: Lazy engine wrapper.
        threshold_evalue: E-value threshold for filter_out.
        threshold_score: Bit-score threshold for filter_out.
        dropped_writer: Optional drop-log callback.

    Yields:
        ``((hit, annotation_or_None), False)`` in input order.
    """
    n = len(batch)
    # One slot per args_tuple; filled with the final yield value.
    results: list[Optional[tuple]] = [None] * n
    # Fallback: (batch_position, args_tuple) for engine misses.
    fallback_positions: list[int] = []
    fallback_batch: list = []

    for pos, args_tuple in enumerate(batch):
        parsed = _validate_hit_line(
            args_tuple, threshold_evalue, threshold_score, dropped_writer
        )
        if parsed is None:
            # Filtered out — already logged to drop-writer; emit drop.
            results[pos] = ((args_tuple[0], None), False)
            continue

        hit, query_name, seed_id, evalue, score = parsed

        if cache is None:
            # Engine-only path: collect all valid hits as fallback.
            fallback_positions.append(pos)
            fallback_batch.append(args_tuple)
            continue

        # Cache lookup deferred to bulk call below.  Store parsed info for now.
        # We use the slot temporarily to hold the parsed tuple.
        results[pos] = (pos, seed_id, query_name, evalue, score, hit, args_tuple)

    # --- Bulk cache lookup (three-way split) ---
    if cache is not None:
        # Collect seeds that need lookup.
        lookup_seed_ids: list[int] = []
        parsed_positions: list[int] = []
        for pos in range(n):
            slot = results[pos]
            # TODO(v3.0.2): replace the 7-tuple isinstance duck-type with a NamedTuple sentinel for clarity.
            if isinstance(slot, tuple) and len(slot) == 7 and isinstance(slot[0], int):
                # This is a parsed-but-not-yet-routed slot.
                _, seed_id, _, _, _, _, _ = slot
                lookup_seed_ids.append(seed_id)
                parsed_positions.append(pos)

        cached_rows: dict[int, CachedRow] = {}
        no_annot_ids: frozenset[int] = frozenset()
        if lookup_seed_ids:
            cached_rows, no_annot_ids = cache.lookup_bulk_tri(lookup_seed_ids)

        for pos in parsed_positions:
            slot = results[pos]
            _, seed_id, query_name, evalue, score, hit, args_tuple = slot

            if seed_id in cached_rows:
                # ANNOTATED — reconstruct annotation tuple from cached row.
                row = cached_rows[seed_id]
                annotation = _build_annotation_tuple(
                    query_name, seed_id, evalue, score, row
                )
                results[pos] = ((hit, annotation), False)
            elif seed_id in no_annot_ids:
                # COMPUTED_NO_ANNOTATION — short-circuit; no engine needed.
                # Emit the authoritative drop reason without running the
                # pool. This is the critical path that lets a fully-covered
                # workload skip engine init entirely.
                if dropped_writer is not None:
                    dropped_writer(
                        query_name,
                        NO_DONOR_ORTHOLOGS,
                        str(seed_id),
                        evalue,
                        score,
                    )
                results[pos] = ((hit, None), False)
            else:
                # UNKNOWN — engine fallback.  For v1 caches this is every
                # miss; for v2 caches this is only seeds outside the
                # declared computed-seeds universe (e.g. diamond ids above
                # the list ceiling).
                fallback_positions.append(pos)
                fallback_batch.append(args_tuple)
                results[pos] = None  # will be filled by engine

    # --- Engine fallback for misses ---
    if fallback_batch:
        engine_results = list(engine_lazy.engine_only_annotate(fallback_batch))
        if len(engine_results) != len(fallback_positions):
            raise EmapperException(
                f"dispatcher: engine returned {len(engine_results)} results for "
                f"{len(fallback_positions)} fallback seeds - length mismatch"
            )
        for fb_pos, engine_result in zip(fallback_positions, engine_results):
            results[fb_pos] = engine_result

    # --- Emit in input order ---
    for pos, result in enumerate(results):
        if result is None:
            raise EmapperException(
                f"dispatcher: result slot {pos} is still None after engine "
                "fallback - internal ordering error"
            )
        yield result  # type: ignore[misc]
