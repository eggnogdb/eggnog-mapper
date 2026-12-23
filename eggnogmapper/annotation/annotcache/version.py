"""Version sentinels for the per-seed annotation cache.

Two independent version axes exist:

``ANNOT_CACHE_SCHEMA_VERSION``
    Bump when the on-disk SQLite layout changes: a new column is added or
    removed, a column is renamed, the meta table key set changes, or the
    NULL-convention for outcome-b rows is altered.  Writers stamp this exact
    value into ``meta.schema_version``.  Readers accept any value listed in
    ``READABLE_SCHEMA_VERSIONS``; see the dataclass comment below for the
    rationale.

``READABLE_SCHEMA_VERSIONS``
    Set of schema-version strings the current reader can open.  Strictly a
    superset of ``{ANNOT_CACHE_SCHEMA_VERSION}``.  A reader accepts older
    schema versions as long as the current code can still degrade safely;
    for v3.0.1 this set is ``{"1", "2"}``:

      * v1 caches have no ``cache_no_annot`` table and no ``list_*`` meta
        keys.  The dispatcher degrades to today's UNKNOWN→engine behaviour.
      * v2 caches add the ``cache_no_annot`` table (either populated when
        the builder received ``--computed-seeds`` or empty otherwise) plus
        seven optional meta keys (``list_used``, ``list_sha256``,
        ``list_count``, ``list_source``, ``rows_with_annotation``,
        ``computed_no_annotation``, ``computed_total``).

ANNOT_CACHE_LOGIC_VERSION
    Bump when the *content* of the cached rows can differ from what the
    current engine would produce for the same seed, without any change to
    the schema.  Concretely, bump whenever any of the following change:

    - ``_annotate_batch_inproc`` / ``AnnotationEngine.annotate_batch`` logic
    - The OG resolution path (``og_info`` assembly, ``all_ogs`` derivation)
    - ``encode_confidence`` or its ``TIER_CONFIDENCE`` source constants
    - ``format_applied_filters`` (output column ordering)
    - Any column of ``ANNOTATIONS_WHOLE_HEADER`` (name, position, or meaning)

    The gate rejects a cache whose ``logic_version`` differs from this
    constant; the dispatcher falls back to full engine computation.

Rule of thumb: if two runs against the same eggnog.db should produce
byte-identical output, the logic_version is not needed.  If they could
silently diverge, bump it.
"""

ANNOT_CACHE_SCHEMA_VERSION: str = "2"
ANNOT_CACHE_LOGIC_VERSION: str = "1"

# Reader-side compatibility set.  Must always contain
# ``ANNOT_CACHE_SCHEMA_VERSION``; may contain older values that the current
# reader can still open safely (see module docstring).
READABLE_SCHEMA_VERSIONS: frozenset[str] = frozenset({"1", "2"})
