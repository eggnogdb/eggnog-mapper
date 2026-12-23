"""Cache gate: meta-data dataclasses, loader, and gate evaluator.

The gate is an AND-gate over all manifest-recorded parameters.  On the first
mismatch (in the order below) the gate returns ``CacheGateResult(usable=False,
reason=<REASON_* constant>)`` and the dispatcher falls back to full engine
computation for the entire run.

Gate check order (first mismatch wins):
  1.  schema_version
  2.  logic_version
  3.  tax_scope
  4.  donor_pool
  5.  target_orthologs
  6.  target_taxa is not None  (custom taxa set)
  7.  excluded_taxa is not None
  8.  go_namespace_split
  9.  obo_sha256 (only when go_namespace_split)
  10. eggnog_db_fingerprint
  11. report_orthologs
  12. pfam_realign

**Not gated** (explicitly): ``annot_evalue``, ``annot_score``,
``lazy_cascade``, ``annot_batch_size``, ``cpu``, ``md5``.  These do not
affect the cached columns.
"""

import sqlite3
from dataclasses import dataclass
from typing import Optional

from eggnogmapper.annotation.annotcache.version import (
    ANNOT_CACHE_LOGIC_VERSION,
    ANNOT_CACHE_SCHEMA_VERSION,
    READABLE_SCHEMA_VERSIONS,
)

# ---------------------------------------------------------------------------
# Reason constants — stable identifiers so callers can branch on them.
# ---------------------------------------------------------------------------
REASON_DISABLED_BY_CLI: str = "disabled_by_cli"
REASON_SCHEMA_VERSION: str = "schema_version"
REASON_LOGIC_VERSION: str = "logic_version"
REASON_TAX_SCOPE: str = "tax_scope"
REASON_DONOR_POOL: str = "donor_pool"
REASON_TARGET_ORTHOLOGS: str = "target_orthologs"
REASON_TARGET_TAXA_SET: str = "target_taxa_set"
REASON_EXCLUDED_TAXA_SET: str = "excluded_taxa_set"
REASON_GO_NAMESPACE_SPLIT: str = "go_namespace_split"
REASON_OBO_SHA256_MISMATCH: str = "obo_sha256_mismatch"
REASON_EGGNOG_DB_FINGERPRINT_MISMATCH: str = "eggnog_db_fingerprint_mismatch"
REASON_REPORT_ORTHOLOGS: str = "report_orthologs"
REASON_PFAM_REALIGN: str = "pfam_realign"


# ---------------------------------------------------------------------------
# Dataclasses
# ---------------------------------------------------------------------------


@dataclass(frozen=True, slots=True)
class GateInputs:
    """Snapshot of the Annotator state that the gate inspects.

    Captured once at the start of ``Annotator._annotate_batched``, immutable,
    passed to ``AnnotCache.evaluate_gate``.  Every field corresponds to a
    manifest field in the cache meta table; mismatch on any one disables the
    cache for the entire run.

    Fields **not** present (explicitly not gated):
        ``annot_evalue``, ``annot_score``, ``lazy_cascade``,
        ``annot_batch_size``, ``cpu``, ``md5``.
    """

    tax_scope: str
    donor_pool: str
    target_orthologs: str
    target_taxa: Optional[set[int]]
    excluded_taxa: Optional[set[int]]
    go_namespace_split: bool
    obo_sha256: Optional[str]
    eggnog_db_fingerprint: str
    report_orthologs: bool
    pfam_realign: str
    md5: bool  # passthrough; md5 column is appended post-cache, never gated


@dataclass(frozen=True, slots=True)
class CacheGateResult:
    """Result of the AND-gate evaluation.

    Attributes:
        usable: ``True`` iff the cache may be used for this run.
        reason: ``"ok"`` when usable; the first mismatched ``REASON_*``
            constant otherwise.
    """

    usable: bool
    reason: str


@dataclass(frozen=True, slots=True)
class CacheMeta:
    """Typed representation of the cache ``meta`` table.

    All fields are read from the ``key/value`` rows at ``AnnotCache.open``
    time.  Boolean and integer fields are type-converted from their string
    representations (``"true"``/``"false"`` and decimal digits).

    Attributes:
        schema_version: On-disk layout version.
        logic_version: Annotation-logic version at build time.
        source_mode: ``"tsv-shards"`` or ``"website-sidecar"``.
        source_fingerprint: SHA-256 of the source (first 12 hex chars for
            display; full 64 chars stored).
        build_date: ISO-8601 UTC timestamp of the build.
        db_version: eggNOG DB release tag (e.g. ``"5.0.2"``).
        eggnog_db_fingerprint: Self-fingerprint of the eggnog.db used at build
            time (EMCACHE_IDv2: 16-char hex; size + sampled block hash).
        obo_sha256: SHA-256 of go-basic.obo at build time, or ``None``
            when ``go_namespace_split`` was ``False`` at build.
        tax_scope: Frozen tax-scope mode (always ``"auto"`` for a shipped
            cache).
        donor_pool: Frozen donor-pool mode (always ``"closest"``).
        target_orthologs: Frozen target-orthologs floor (always ``"all"``).
        go_namespace_split: Whether the GO per-namespace cascade was active.
        row_count: Number of seeds covered by the cache.
        mapper_version_at_build: emapper version string at build time.
        list_used: Schema-v2 flag.  ``True`` iff the cache was built with
            ``--computed-seeds`` (the reader may trust ``cache_no_annot``
            for ``COMPUTED_NO_ANNOTATION`` detection).  Always ``False`` on
            v1 caches and on v2 caches built without the flag.
        list_sha256: Schema-v2 SHA-256 (64-char hex) of the exact bytes of
            the ``--computed-seeds`` file at build time.  ``None`` when
            ``list_used`` is ``False``.
        list_count: Schema-v2 number of distinct seed ids declared in the
            ``--computed-seeds`` file.  ``None`` when ``list_used`` is
            ``False``.
        list_source: Schema-v2 basename of the ``--computed-seeds`` file
            (never the full path — avoids leaking builder filesystem
            layout).  ``None`` when ``list_used`` is ``False``.
        rows_with_annotation: Schema-v2 number of rows actually written to
            the ``cache`` table (equivalently, the number of ANNOTATED
            seeds).  ``None`` on v1 caches.
        computed_no_annotation: Schema-v2 number of rows written to the
            ``cache_no_annot`` table (equivalently, the number of
            COMPUTED_NO_ANNOTATION seeds).  ``None`` on v1 caches.
        computed_total: Schema-v2 ``rows_with_annotation +
            computed_no_annotation`` invariant total.  Equals ``list_count``
            when ``list_used`` is ``True``.  ``None`` on v1 caches.
    """

    schema_version: str
    logic_version: str
    source_mode: str
    source_fingerprint: str
    build_date: str
    db_version: str
    eggnog_db_fingerprint: str
    obo_sha256: Optional[str]
    tax_scope: str
    donor_pool: str
    target_orthologs: str
    go_namespace_split: bool
    row_count: int
    mapper_version_at_build: str

    # Schema v2 additions.  All optional at read time so a v1 cache loads
    # with sensible defaults (list_used=False, everything else None).
    list_used: bool = False
    list_sha256: Optional[str] = None
    list_count: Optional[int] = None
    list_source: Optional[str] = None
    rows_with_annotation: Optional[int] = None
    computed_no_annotation: Optional[int] = None
    computed_total: Optional[int] = None


# ---------------------------------------------------------------------------
# Loader
# ---------------------------------------------------------------------------


def load_meta(conn: sqlite3.Connection) -> CacheMeta:
    """Read and type-convert the meta key/value table into a ``CacheMeta``.

    Args:
        conn: Open SQLite connection to the cache (read-only is fine).

    Returns:
        Populated ``CacheMeta`` instance.

    Raises:
        KeyError: If a mandatory key is absent from the meta table.
        ValueError: If a boolean or integer field cannot be parsed.
        sqlite3.OperationalError: If the meta table does not exist.
    """
    rows = conn.execute("SELECT key, value FROM meta").fetchall()
    kv: dict[str, str] = {k: v for k, v in rows}

    def _bool(key: str) -> bool:
        raw = kv[key]
        if raw == "true":
            return True
        if raw == "false":
            return False
        raise ValueError(
            f"meta key {key!r}: expected 'true' or 'false', got {raw!r}"
        )

    def _opt_bool(key: str, default: bool) -> bool:
        raw = kv.get(key)
        if raw is None:
            return default
        if raw == "true":
            return True
        if raw == "false":
            return False
        raise ValueError(
            f"meta key {key!r}: expected 'true' or 'false', got {raw!r}"
        )

    def _opt_str(key: str) -> Optional[str]:
        raw = kv[key]
        return raw if raw else None

    def _opt_kv_str(key: str) -> Optional[str]:
        """Tolerant optional string: missing key → None, empty string → None."""
        raw = kv.get(key)
        return raw if raw else None

    def _opt_kv_int(key: str) -> Optional[int]:
        """Tolerant optional int: missing or empty → None, else int()."""
        raw = kv.get(key)
        if raw is None or raw == "":
            return None
        return int(raw)

    return CacheMeta(
        schema_version=kv["schema_version"],
        logic_version=kv["logic_version"],
        source_mode=kv["source_mode"],
        source_fingerprint=kv["source_fingerprint"],
        build_date=kv["build_date"],
        db_version=kv["db_version"],
        eggnog_db_fingerprint=kv["eggnog_db_fingerprint"],
        obo_sha256=_opt_str("obo_sha256"),
        tax_scope=kv["tax_scope"],
        donor_pool=kv["donor_pool"],
        target_orthologs=kv["target_orthologs"],
        go_namespace_split=_bool("go_namespace_split"),
        row_count=int(kv["row_count"]),
        mapper_version_at_build=kv["mapper_version_at_build"],
        # Schema v2 fields — all tolerant of absence so v1 caches load.
        list_used=_opt_bool("list_used", default=False),
        list_sha256=_opt_kv_str("list_sha256"),
        list_count=_opt_kv_int("list_count"),
        list_source=_opt_kv_str("list_source"),
        rows_with_annotation=_opt_kv_int("rows_with_annotation"),
        computed_no_annotation=_opt_kv_int("computed_no_annotation"),
        computed_total=_opt_kv_int("computed_total"),
    )


# ---------------------------------------------------------------------------
# Gate evaluator
# ---------------------------------------------------------------------------


def _evaluate_gate(meta: CacheMeta, runtime: GateInputs) -> CacheGateResult:
    """Evaluate the AND-gate: return the first mismatch or ``usable=True``.

    The check order is deterministic (documented at the module top).  Callers
    should NOT branch on individual reason strings for control flow; instead
    treat any ``usable=False`` result as "fall back to engine-only".

    Args:
        meta: Loaded from the cache's meta table.
        runtime: Snapshot of the current Annotator state.

    Returns:
        ``CacheGateResult(usable=True, reason="ok")`` if all checks pass;
        otherwise ``CacheGateResult(usable=False, reason=REASON_*)`` for the
        first failing check.
    """

    def _fail(reason: str) -> CacheGateResult:
        return CacheGateResult(usable=False, reason=reason)

    # 1. Schema version — must be readable by this build.  The reader-side
    # compatibility set is a superset of the write-side constant, so older
    # schema versions still open when the current code can safely degrade.
    if meta.schema_version not in READABLE_SCHEMA_VERSIONS:
        return _fail(REASON_SCHEMA_VERSION)

    # 2. Logic version — must match the compiled-in constant.
    if meta.logic_version != ANNOT_CACHE_LOGIC_VERSION:
        return _fail(REASON_LOGIC_VERSION)

    # 3. Tax scope.
    if meta.tax_scope != runtime.tax_scope:
        return _fail(REASON_TAX_SCOPE)

    # 4. Donor pool.
    if meta.donor_pool != runtime.donor_pool:
        return _fail(REASON_DONOR_POOL)

    # 5. Target orthologs.
    if meta.target_orthologs != runtime.target_orthologs:
        return _fail(REASON_TARGET_ORTHOLOGS)

    # 6. Custom target taxa set (None required).
    if runtime.target_taxa is not None:
        return _fail(REASON_TARGET_TAXA_SET)

    # 7. Custom excluded taxa set (None required).
    if runtime.excluded_taxa is not None:
        return _fail(REASON_EXCLUDED_TAXA_SET)

    # 8. GO namespace split mode.
    if meta.go_namespace_split != runtime.go_namespace_split:
        return _fail(REASON_GO_NAMESPACE_SPLIT)

    # 9. OBO SHA-256 (only relevant when GO namespace split is active).
    if runtime.go_namespace_split:
        if meta.obo_sha256 != runtime.obo_sha256:
            return _fail(REASON_OBO_SHA256_MISMATCH)

    # 10. eggnog.db self-fingerprint (EMCACHE_IDv2).
    if meta.eggnog_db_fingerprint != runtime.eggnog_db_fingerprint:
        return _fail(REASON_EGGNOG_DB_FINGERPRINT_MISMATCH)

    # 11. Orthologs report (requires full engine for all_orthologies).
    if runtime.report_orthologs:
        return _fail(REASON_REPORT_ORTHOLOGS)

    # 12. PFAM realign mode (requires sequences, incompatible with cache path).
    if runtime.pfam_realign != "none":
        return _fail(REASON_PFAM_REALIGN)

    return CacheGateResult(usable=True, reason="ok")
