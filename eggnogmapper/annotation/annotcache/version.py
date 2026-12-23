"""Version sentinels for the per-seed annotation cache.

Two independent version axes exist:

``ANNOT_CACHE_SCHEMA_VERSION``
    Bump when the on-disk SQLite layout changes: a new column is added or
    removed, a column is renamed, the meta table key set changes, or the
    NULL-convention for outcome-b rows is altered.  Readers reject caches
    whose schema_version differs from this constant.

``ANNOT_CACHE_LOGIC_VERSION``
    Bump when the *content* of the cached rows can differ from what the
    current engine would produce for the same seed, without any change to the
    schema.  Concretely, bump whenever any of the following change:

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

ANNOT_CACHE_SCHEMA_VERSION: str = "1"
ANNOT_CACHE_LOGIC_VERSION: str = "1"
