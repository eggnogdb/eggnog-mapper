"""Per-seed annotation cache for eggnog-mapper.

Re-exports the public reader API so callers import from this package:

    from eggnogmapper.annotation.annotcache import (
        AnnotCache,
        open_cache,
        CacheMeta,
        CacheGateResult,
        GateInputs,
        dispatch_batched,
        rows_to_annotation_tuples,
    )

Subpackages
-----------
builder/
    CLI and writer used at build time (``eggnog-build-annotcache`` script).
    Not imported here — only the runtime reader is exposed.
"""

from eggnogmapper.annotation.annotcache.dispatcher import dispatch_batched
from eggnogmapper.annotation.annotcache.meta import (
    CacheGateResult,
    CacheMeta,
    GateInputs,
)
from eggnogmapper.annotation.annotcache.reader import (
    AnnotCache,
    rows_to_annotation_tuples,
)

__all__ = [
    "AnnotCache",
    "open_cache",
    "CacheMeta",
    "CacheGateResult",
    "GateInputs",
    "dispatch_batched",
    "rows_to_annotation_tuples",
]


def open_cache(path: str) -> "AnnotCache | None":
    """Convenience alias for ``AnnotCache.open(path)``.

    Returns ``None`` on any error (missing file, corrupt DB, bad meta),
    logging a single yellow WARNING line.  The dispatcher treats ``None``
    as an engine-only signal.

    Args:
        path: Absolute path to ``eggnog.db.annotcache``.

    Returns:
        ``AnnotCache`` instance or ``None``.
    """
    return AnnotCache.open(path)
