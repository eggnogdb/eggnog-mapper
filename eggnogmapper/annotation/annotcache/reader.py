"""Read-only reader for the per-seed annotation cache.

Design note — NULL vs "-"
--------------------------
The builder stores SQLite NULL whenever the source column is absent (``-``).
The reader converts NULL→"-" at fetch time for every column so that
``output_annotations_row`` receives strings with no special-casing.

Every cached row is a direct hit; misses fall back to the engine for
authoritative drop handling.  Seeds that the engine marks as
``"no_donor_orthologs"`` are NOT stored in the cache (the sidecar builder
only inserts rows that correspond to emitted TSV lines).  Those seeds are
naturally cache misses and reach the engine, which emits the drop.

LRU cache:
    A simple bounded dict (insertion-order FIFO) of ``maxsize=16_384``
    ``CachedRow`` instances guards against repeated single-seed lookups
    (e.g. a highly redundant input where many queries share the same seed
    before ``iter_hit_lines`` deduplication).  The cache is per-instance
    and thread-safe only for single-threaded access (which the dispatcher
    guarantees).
"""

import logging
import sqlite3
from dataclasses import dataclass
from itertools import islice
from typing import Callable, Iterable, Iterator, Literal, Mapping, Optional
from urllib.parse import quote

from eggnogmapper.annotation.annotcache.meta import (
    CacheGateResult,
    CacheMeta,
    GateInputs,
    _evaluate_gate,
    load_meta,
)
from eggnogmapper.annotation.annotcache.schema import (
    CACHE_COLUMNS,
    apply_read_pragmas,
)
from eggnogmapper.annotation.output import ANNOTATIONS_HEADER, encode_confidence

logger = logging.getLogger(__name__)

_LRU_MAXSIZE: int = 16_384

# Mapping from CachedRow attribute name → ANNOTATIONS_HEADER field name.
# Used by rows_to_annotation_tuples to build the annotations dict.
_COL_TO_HEADER: dict[str, str] = {
    "pname": "Preferred_name",
    "go": "GOs",
    "ec": "EC",
    "ko": "KEGG_ko",
    "pathway": "KEGG_Pathway",
    "module": "KEGG_Module",
    "reaction": "KEGG_Reaction",
    "rclass": "KEGG_rclass",
    "brite": "BRITE",
    "tc": "KEGG_TC",
    "cazy": "CAZy",
    "bigg": "BiGG_Reaction",
    "pfam": "PFAMs",
}

# Inverse of encode_confidence: single char → full tier name.
_CHAR_TO_TIER: dict[str, str] = {"h": "high", "m": "medium", "l": "low"}

# Full SELECT for a single seed_id lookup.
_SELECT_ONE: str = (
    "SELECT seed_id, "
    + ", ".join(CACHE_COLUMNS)
    + " FROM cache WHERE seed_id = ?"
)

# Template for a bulk lookup (IN clause); number of placeholders is
# substituted at call time.
_SELECT_BULK_TPL: str = (
    "SELECT seed_id, "
    + ", ".join(CACHE_COLUMNS)
    + " FROM cache WHERE seed_id IN ({placeholders})"
)

# Schema-v2 ``cache_no_annot`` lookups.
_SELECT_NO_ANNOT_ONE: str = (
    "SELECT 1 FROM cache_no_annot WHERE seed_id = ?"
)
_SELECT_NO_ANNOT_BULK_TPL: str = (
    "SELECT seed_id FROM cache_no_annot WHERE seed_id IN ({placeholders})"
)

# SQLite default SQLITE_MAX_VARIABLE_NUMBER is 999 (or higher in some builds).
# Use 900 to stay comfortably below the default.
_BULK_CHUNK: int = 900


# Three-state reader verdict for a single seed.
#
# * ANNOTATED               — row present in the ``cache`` table.
# * COMPUTED_NO_ANNOTATION  — seed present in ``cache_no_annot`` (v2 cache
#                              built with ``--computed-seeds``).  The engine
#                              was run on this seed and produced no
#                              annotation; dispatcher short-circuits to
#                              ``NO_DONOR_ORTHOLOGS``.
# * UNKNOWN                 — seed in neither table.  On a v2-with-list
#                              cache this means the seed is outside the
#                              declared universe (diamond returned an id
#                              that was not in ``--computed-seeds``).  On a
#                              v1 cache every miss is UNKNOWN.
SeedStatus = Literal["ANNOTATED", "COMPUTED_NO_ANNOTATION", "UNKNOWN"]


@dataclass(frozen=True, slots=True)
class CachedRow:
    """One row loaded from the annotation cache.

    Every column is converted NULL→"-" at fetch time.  A row where ``ogs``
    is ``"-"`` (was NULL in the DB) means the engine emitted a row with no
    OG consensus — other functional columns may still be populated.  Such
    rows produce a legitimate annotation tuple with ``eggNOG_OGs = "-"``.

    Comma-separated term strings are preserved verbatim (sorted, as the
    builder stores them); ``rows_to_annotation_tuples`` splits them into lists
    for the annotations dict.

    Attributes:
        seed_id: Integer protein ID (eggNOG v7 encoding).
        ogs: Comma-separated eggNOG OG names, or ``"-"`` if absent.
        tax_ceiling: Taxonomic ceiling string.
        donor_lineage: Farthest donor lineage string.
        cog_cat: COG category letter(s).
        pname: Preferred name.
        go: Comma-separated GO term IDs.
        ec: Comma-separated EC numbers.
        ko: Comma-separated KEGG KO identifiers.
        pathway: Comma-separated KEGG Pathway IDs.
        module: Comma-separated KEGG Module IDs.
        reaction: Comma-separated KEGG Reaction IDs.
        rclass: Comma-separated KEGG rclass IDs.
        brite: Comma-separated BRITE IDs.
        tc: Comma-separated KEGG TC identifiers.
        cazy: Comma-separated CAZy family IDs.
        bigg: Comma-separated BiGG Reaction IDs.
        pfam: Comma-separated Pfam domain IDs.
        conf: 13-char positional confidence string (one char per
            ``ANNOTATIONS_HEADER`` field; see ``encode_confidence``).
    """

    seed_id: int
    ogs: str
    tax_ceiling: str
    donor_lineage: str
    cog_cat: str
    pname: str
    go: str
    ec: str
    ko: str
    pathway: str
    module: str
    reaction: str
    rclass: str
    brite: str
    tc: str
    cazy: str
    bigg: str
    pfam: str
    conf: str


def _row_from_sqlite(sqlite_row: tuple) -> CachedRow:
    """Convert a raw SQLite row tuple to a ``CachedRow``.

    The first element is ``seed_id`` (int); the remaining 18 elements are the
    term columns in ``CACHE_COLUMNS`` order, with NULL values converted to
    ``"-"``.

    Args:
        sqlite_row: Row tuple from a ``SELECT seed_id, <CACHE_COLUMNS>``
            query.

    Returns:
        Populated ``CachedRow`` with no NULL values.
    """
    seed_id: int = sqlite_row[0]
    # Convert all 18 term columns (NULL → "-")
    cols = [v if v is not None else "-" for v in sqlite_row[1:]]
    return CachedRow(
        seed_id=seed_id,
        ogs=cols[0],
        tax_ceiling=cols[1],
        donor_lineage=cols[2],
        cog_cat=cols[3],
        pname=cols[4],
        go=cols[5],
        ec=cols[6],
        ko=cols[7],
        pathway=cols[8],
        module=cols[9],
        reaction=cols[10],
        rclass=cols[11],
        brite=cols[12],
        tc=cols[13],
        cazy=cols[14],
        bigg=cols[15],
        pfam=cols[16],
        conf=cols[17],
    )


# NOTE (v3.0.1): outcome-b (seed covered by the engine but computed-with-
# no-annotation) is NOT stored in the cache and NOT detected here. Those
# seeds are naturally cache misses and fall back to the engine, which
# emits the authoritative drop (reason "no_donor_orthologs") — same
# behaviour as pre-cache runs. Adding an explicit drop-set to the cache
# so engine init can be skipped for drop-only mixes is tracked for
# v3.0.2; see task-log.md.


class AnnotCache:
    """Read-only reader for the per-seed annotation cache.

    Opens the cache SQLite file with ``mode=ro&immutable=1&uri=true``
    (same idiom as the website sidecar and shipped eggnog.db) so reads
    are safe even while another process holds the file open.

    Use as a context manager or call ``close()`` explicitly.

    Example::

        cache = AnnotCache.open("/data/eggnog.db.annotcache")
        if cache is not None:
            gate = cache.evaluate_gate(gate_inputs)
            if gate.usable:
                row = cache.lookup(12345)
    """

    def __init__(
        self,
        path: str,
        conn: sqlite3.Connection,
        meta: CacheMeta,
        *,
        has_no_annot_table: bool = False,
    ) -> None:
        """Direct constructor.  Prefer ``AnnotCache.open`` for safe init.

        Args:
            path: Absolute path to the cache file.
            conn: Open read-only SQLite connection (already has pragmas set).
            meta: Loaded and type-converted meta table.
            has_no_annot_table: ``True`` when the opened cache file carries
                the schema-v2 ``cache_no_annot`` table.  The flag is kept
                independent of ``meta.list_used`` so a v2-built-without-
                computed-seeds cache (table present but empty) is handled
                the same as a populated v2 cache: the extra IN-clause
                query is cheap and returns an empty set.
        """
        self._path = path
        self._conn = conn
        self._meta = meta
        self._has_no_annot_table = has_no_annot_table
        # Bounded LRU (FIFO insertion-order eviction) for hot single-seed lookups.
        self._lru: dict[int, CachedRow] = {}

    @classmethod
    def open(cls, path: str) -> Optional["AnnotCache"]:
        """Open a cache file safely; return ``None`` on any error.

        On missing file, corruption, or missing meta table, logs a single
        yellow WARNING line and returns ``None``.  The dispatcher treats
        ``None`` as an engine-only signal.

        Args:
            path: Absolute path to the cache SQLite file.

        Returns:
            ``AnnotCache`` instance, or ``None`` if the file cannot be used.
        """
        uri = f"file:{quote(str(path))}?mode=ro&immutable=1"
        try:
            conn = sqlite3.connect(uri, uri=True, check_same_thread=False)
            apply_read_pragmas(conn)
            meta = load_meta(conn)
            # Probe once at open: schema-v2 caches carry ``cache_no_annot``.
            # Keeping the flag open-time-cached avoids an sqlite_master hit
            # on every bulk lookup.
            probe = conn.execute(
                "SELECT 1 FROM sqlite_master "
                "WHERE type='table' AND name='cache_no_annot'"
            ).fetchone()
            has_no_annot_table = probe is not None
            return cls(path, conn, meta, has_no_annot_table=has_no_annot_table)
        except FileNotFoundError:
            logger.warning(
                "\033[33m[annotcache] cache file not found: %s\033[0m", path
            )
            return None
        except sqlite3.OperationalError as exc:
            logger.warning(
                "\033[33m[annotcache] could not open cache %s: %s\033[0m", path, exc
            )
            return None
        except sqlite3.DatabaseError as exc:
            logger.warning(
                "\033[33m[annotcache] cache corrupt or unreadable %s: %s\033[0m",
                path,
                exc,
            )
            return None
        except KeyError as exc:
            logger.warning(
                "\033[33m[annotcache] cache meta table missing key %s: %s\033[0m",
                path,
                exc,
            )
            return None
        except Exception as exc:
            logger.warning(
                "\033[33m[annotcache] unexpected error opening cache %s: %s\033[0m",
                path,
                exc,
            )
            return None

    @property
    def meta(self) -> CacheMeta:
        """The loaded meta-data for this cache."""
        return self._meta

    def evaluate_gate(self, runtime: GateInputs) -> CacheGateResult:
        """Decide whether this cache is usable for the current run.

        Implements the spec's AND-gate over every manifest-recorded
        parameter.  Returns a ``CacheGateResult`` carrying the first
        mismatched reason when ``usable is False``.

        Args:
            runtime: Snapshot of the current Annotator state.

        Returns:
            ``CacheGateResult`` with ``usable=True`` and ``reason="ok"``
            when all checks pass.
        """
        return _evaluate_gate(self._meta, runtime)

    def lookup(self, seed_id: int) -> Optional[CachedRow]:
        """Return the cached row for a single seed, or ``None`` for a miss.

        NULL columns are already converted to ``"-"``.  Every returned row
        represents a direct cache hit; ``None`` means the seed is not in the
        cache and must fall back to the engine.

        Args:
            seed_id: Integer protein ID.

        Returns:
            ``CachedRow`` if the seed is covered, ``None`` otherwise.
        """
        # Hot path: LRU hit.
        if seed_id in self._lru:
            return self._lru[seed_id]

        # DB query.
        cur = self._conn.execute(_SELECT_ONE, (seed_id,))
        row = cur.fetchone()
        if row is None:
            return None

        cached = _row_from_sqlite(row)
        self._evict_if_full()
        self._lru[seed_id] = cached
        return cached

    def lookup_bulk(self, seed_ids: Iterable[int]) -> dict[int, CachedRow]:
        """Batch lookup; seeds absent from the cache are not in the result.

        Splits the request into chunks of ``≤900`` parameters to stay inside
        SQLite's default ``SQLITE_MAX_VARIABLE_NUMBER`` limit.  LRU hits are
        served from memory without DB access.

        Args:
            seed_ids: Iterable of integer protein IDs to look up.

        Returns:
            Mapping from ``seed_id`` → ``CachedRow`` for covered seeds only.
            Uncovered seeds are absent (not mapped to ``None``).
        """
        ids = list(seed_ids)
        if not ids:
            return {}

        result: dict[int, CachedRow] = {}
        missed: list[int] = []

        for sid in ids:
            if sid in self._lru:
                result[sid] = self._lru[sid]
            else:
                missed.append(sid)

        for chunk_start in range(0, len(missed), _BULK_CHUNK):
            chunk = missed[chunk_start : chunk_start + _BULK_CHUNK]
            sql = _SELECT_BULK_TPL.format(
                placeholders=",".join("?" * len(chunk))
            )
            for sqlite_row in self._conn.execute(sql, chunk):
                cached = _row_from_sqlite(sqlite_row)
                result[cached.seed_id] = cached
                self._evict_if_full()
                self._lru[cached.seed_id] = cached

        return result

    def seed_status(self, seed_id: int) -> SeedStatus:
        """Return the three-state verdict for a single seed id.

        Order of checks (cheapest first):

        1. ``lookup(seed_id)`` — LRU-first; a hit is ``ANNOTATED``.
        2. When the cache carries ``cache_no_annot`` (schema v2), one
           point-lookup; a hit is ``COMPUTED_NO_ANNOTATION``.
        3. Otherwise ``UNKNOWN``.

        Args:
            seed_id: Integer protein ID.

        Returns:
            One of ``"ANNOTATED"``, ``"COMPUTED_NO_ANNOTATION"``,
            ``"UNKNOWN"``.
        """
        if self.lookup(seed_id) is not None:
            return "ANNOTATED"
        if self._has_no_annot_table:
            row = self._conn.execute(_SELECT_NO_ANNOT_ONE, (seed_id,)).fetchone()
            if row is not None:
                return "COMPUTED_NO_ANNOTATION"
        return "UNKNOWN"

    def lookup_bulk_tri(
        self, seed_ids: Iterable[int]
    ) -> tuple[dict[int, "CachedRow"], frozenset[int]]:
        """Three-way bulk lookup for a batch of seed ids.

        One SQL round-trip into ``cache`` (via ``lookup_bulk``) plus, on
        schema-v2 caches, one or more IN-chunked round-trips into
        ``cache_no_annot`` for the ids that missed the first table.

        Semantics by cache version:
          * **v1 cache** (no ``cache_no_annot`` table): the returned
            ``no_annot_ids`` frozenset is always empty.  Callers that use
            this API on a v1 cache behave identically to ``lookup_bulk``.
          * **v2 cache, list_used=False**: the ``cache_no_annot`` table
            exists but is empty, so the IN query returns zero rows and
            the frozenset is empty.  The extra round-trip cost is one
            SELECT per chunk and is bounded by the size of ``seed_ids``.
          * **v2 cache, list_used=True**: the frozenset contains exactly
            the input ids that were in ``cache_no_annot``.

        Returns:
            ``(hit_rows, no_annot_ids)``.  The two structures are disjoint
            by construction.  Any id in ``seed_ids`` present in neither
            structure is ``UNKNOWN`` from the caller's perspective.

        Args:
            seed_ids: Iterable of integer protein IDs.
        """
        ids = list(seed_ids)
        if not ids:
            return {}, frozenset()

        hit_rows = self.lookup_bulk(ids)

        if not self._has_no_annot_table:
            return hit_rows, frozenset()

        # Only query cache_no_annot for ids that missed the cache table.
        missed = [sid for sid in ids if sid not in hit_rows]
        if not missed:
            return hit_rows, frozenset()

        no_annot: set[int] = set()
        for chunk_start in range(0, len(missed), _BULK_CHUNK):
            chunk = missed[chunk_start : chunk_start + _BULK_CHUNK]
            sql = _SELECT_NO_ANNOT_BULK_TPL.format(
                placeholders=",".join("?" * len(chunk))
            )
            for row in self._conn.execute(sql, chunk):
                no_annot.add(int(row[0]))
        return hit_rows, frozenset(no_annot)

    def _evict_if_full(self) -> None:
        """Evict the oldest half of the LRU dict when at capacity.

        Python 3.7+ dicts maintain insertion order, so the oldest keys are
        at the front.  This is FIFO eviction — close enough to true LRU for
        the hot-seed scenario (the same seed rarely appears >16 384 times in
        a row without a cache hit).
        """
        if len(self._lru) >= _LRU_MAXSIZE:
            evict_count = _LRU_MAXSIZE // 2
            for key in list(islice(iter(self._lru), evict_count)):
                del self._lru[key]

    def close(self) -> None:
        """Close the underlying SQLite connection."""
        try:
            self._conn.close()
        except Exception:
            pass

    def __enter__(self) -> "AnnotCache":
        return self

    def __exit__(self, *exc) -> None:
        self.close()


# ---------------------------------------------------------------------------
# Annotation-tuple reconstructor
# ---------------------------------------------------------------------------


def _decode_confidence(conf: str) -> dict[str, str]:
    """Inverse of ``encode_confidence``: decode the 13-char positional string.

    For each position ``i``, if ``conf[i]`` is not ``"-"``, map
    ``ANNOTATIONS_HEADER[i]`` → full tier name.

    Args:
        conf: Exactly 13-char confidence string from the cache (or fewer for
            malformed caches; trailing positions are treated as ``"-"``).

    Returns:
        Mapping from annotation field name → tier name
        (``"high"`` / ``"medium"`` / ``"low"``).
    """
    decoded: dict[str, str] = {}
    for i, field in enumerate(ANNOTATIONS_HEADER):
        char = conf[i] if i < len(conf) else "-"
        if char != "-":
            tier = _CHAR_TO_TIER.get(char)
            if tier is not None:
                decoded[field] = tier
    return decoded


def _build_annotation_tuple(
    query_name: str,
    seed_id: int,
    evalue: float,
    score: float,
    row: CachedRow,
) -> tuple:
    """Reconstruct the 14-element annotation tuple from a ``CachedRow``.

    The tuple shape matches what ``output_annotations_row`` and
    ``output_orthologs_row`` consume (the current 14-element form).

    Elements 8 (``all_orthologies``) and 9 (``annot_orthologs``) are set to
    ``None`` because orthologs are not stored in the cache.  The gate already
    ensures ``--report_orthologs`` is ``False`` for cache-path runs.

    Args:
        query_name: Query sequence name from the hit.
        seed_id: Integer seed ortholog ID.
        evalue: Hit e-value.
        score: Hit bit-score.
        row: ``CachedRow`` loaded from the cache.

    Returns:
        14-element annotation tuple.
    """
    # Build annotations dict: absent (NULL→"-") columns are omitted so
    # output_annotations_row's else-branch emits "-".
    annotations: dict[str, list[str]] = {}
    for col_name, header_field in _COL_TO_HEADER.items():
        val = getattr(row, col_name)
        if val and val != "-":
            # The builder stores sorted comma-strings; split preserves sort
            # order so output_annotations_row's sorted(list(...)) is a no-op.
            annotations[header_field] = val.split(",")

    # Normalise defensively: NULL conf became "-" at NULL-coercion time,
    # and some fixtures / possible data corner cases supply a short placeholder.
    # The canonical empty-confidence string is "-" * len(ANNOTATIONS_HEADER).
    _expected_len = len(ANNOTATIONS_HEADER)
    conf = row.conf
    if conf is None or conf == "" or conf == "-" or len(conf) != _expected_len:
        conf = "-" * _expected_len
    annotations_confidence = _decode_confidence(conf)

    # Debug assertion: round-trip must produce the normalised conf string.
    # Only active when Python runs without -O (i.e. __debug__ is True).
    if __debug__:
        _rt = encode_confidence(annotations_confidence, ANNOTATIONS_HEADER)
        assert _rt == conf, (
            f"confidence round-trip failed for seed {seed_id}: "
            f"normalised={conf!r}, re-encoded={_rt!r}"
        )

    # OG names (comma-separated in cache).
    match_nog_names: list[str] = (
        row.ogs.split(",") if row.ogs and row.ogs != "-" else []
    )
    og_name: str = match_nog_names[0] if match_nog_names else "-"
    og_cat: str = row.cog_cat if row.cog_cat and row.cog_cat != "-" else "-"

    return (
        query_name,              # 0  query name
        str(seed_id),            # 1  seed_ortholog (integer as string)
        evalue,                  # 2  evalue
        score,                   # 3  score
        annotations,             # 4  annotations dict
        (og_name, og_cat, "-"),  # 5  (og_name, og_cat, og_desc)
        "-",                     # 6  max_annot_lvl (not stored)
        match_nog_names,         # 7  match_nog_names
        None,                    # 8  all_orthologies (not cached)
        None,                    # 9  annot_orthologs (not cached)
        annotations_confidence,  # 10 annotations_confidence
        row.tax_ceiling,         # 11 tax_ceiling
        "-",                     # 12 farthest_donor_taxid (not stored)
        row.donor_lineage,       # 13 farthest_donor_lineage
    )


def rows_to_annotation_tuples(
    valid_hits: list[tuple],
    cached_rows: Mapping[int, CachedRow],
    *,
    report_dropped_writer: Optional[Callable] = None,
) -> Iterator[tuple[tuple[tuple, Optional[tuple]], bool]]:
    """Convert cache hits into 14-element annotation tuples.

    Every cached row is a direct hit; misses fall back to the engine for
    authoritative drop handling.  Engine-dropped seeds (seeds the engine
    would mark as ``"no_donor_orthologs"``) are NOT in the cache and are
    NOT detected here — they are naturally cache misses and reach the engine,
    which emits the authoritative drop.

    Walks ``valid_hits`` in order.  For each hit:

    - **Miss** (seed absent from ``cached_rows``): yields nothing.  The
      caller must handle the fallback (engine path).
    - **Cache hit**: builds and yields ``((hit, annotation_tuple), False)``.
      A row where ``ogs = "-"`` (NULL in DB) still produces a legitimate
      annotation tuple — that is what the engine would emit for a seed
      where orthologs disagree on OG assignment.

    The ``miss`` case yields nothing intentionally — the dispatcher collects
    miss positions separately and routes them through the engine.

    ``report_dropped_writer`` is accepted for backward-compatibility but is
    not called by this function.  Real drops are emitted by the engine on
    the fallback path.

    Args:
        valid_hits: Pre-validated list of ``(hit, query_name, seed_id,
            evalue, score)`` tuples produced by the dispatcher's validation
            pass.
        cached_rows: Mapping from ``seed_id`` → ``CachedRow`` for covered
            seeds (from ``AnnotCache.lookup_bulk``).
        report_dropped_writer: Unused; kept for backward compatibility.
            The engine fallback calls the dropped-writer for real drops.

    Yields:
        ``((hit, annotation_tuple), False)`` pairs for covered seeds only.
        Miss seeds produce no yield.
    """
    for hit, query_name, seed_id, evalue, score in valid_hits:
        row = cached_rows.get(seed_id)
        if row is None:
            # Cache miss — caller handles fallback; skip.
            continue

        annotation = _build_annotation_tuple(
            query_name, seed_id, evalue, score, row
        )
        yield ((hit, annotation), False)
