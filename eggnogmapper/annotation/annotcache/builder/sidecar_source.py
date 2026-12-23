"""Streaming reader for the website sidecar annotation DB.

Opens the ``eggnog-annotations.db`` sidecar in read-only immutable mode
and yields ``(seed_id: int, CacheRow)`` pairs ordered by ``id ASC``.
Row fetching uses ``cursor.fetchmany(10_000)`` batches to avoid loading
the full 42 GB sidecar into RAM.

Safety contract
---------------
- Never opens the sidecar for writing.
- Never issues VACUUM or any DDL.
- Never modifies the sidecar in any way.
- The ``cur_*`` curated-overlay columns are present in the sidecar but
  are intentionally NOT selected here; they belong to the website layer.
"""

from __future__ import annotations

import logging
import sqlite3
from collections.abc import Generator

from eggnogmapper.annotation.annotcache.builder import CacheRow

_logger = logging.getLogger(__name__)

_FETCH_BATCH = 10_000

# Columns to SELECT from the sidecar, in CACHE_COLUMNS order.
# Deliberately excludes cur_* columns (website-only curated overlays).
_SELECT_COLUMNS = (
    "id",
    "ogs",
    "tax_ceiling",
    "donor_lineage",
    "cog_cat",
    "pname",
    "go",
    "ec",
    "ko",
    "pathway",
    "module",
    "reaction",
    "rclass",
    "brite",
    "tc",
    "cazy",
    "bigg",
    "pfam",
    "conf",
)

_SELECT_SQL = (
    f"SELECT {', '.join(_SELECT_COLUMNS)} FROM annotations ORDER BY id"
)


def stream_sidecar(
    sidecar_path: str,
) -> Generator[tuple[int, CacheRow], None, None]:
    """Stream all rows from the website sidecar DB.

    Opens the sidecar with ``mode=ro&immutable=1&uri=true`` (read-only;
    no write lock acquired; no WAL checkpoint triggered).  Rows are
    fetched in batches of ``10_000`` via ``cursor.fetchmany``; the full
    sidecar is never loaded into RAM.

    Args:
        sidecar_path: Absolute path to ``eggnog-annotations.db``.

    Yields:
        ``(seed_id, CacheRow)`` pairs in ascending ``id`` order.
        ``NULL`` values in the sidecar are propagated as ``None`` in
        ``CacheRow`` fields (not converted to ``"-"``).

    Raises:
        RuntimeError: When the sidecar file cannot be opened or the
            ``annotations`` table is absent.  Callers should catch this
            and fall back to engine-only mode.
    """
    uri = f"file:{sidecar_path}?mode=ro&immutable=1"
    try:
        conn = sqlite3.connect(uri, uri=True)
    except sqlite3.OperationalError as exc:
        raise RuntimeError(
            f"sidecar_source: cannot open sidecar at {sidecar_path!r}: {exc}"
        ) from exc

    rows_yielded = 0
    try:
        conn.row_factory = None  # raw tuples — faster than Row objects
        cursor = conn.cursor()
        try:
            cursor.execute(_SELECT_SQL)
        except sqlite3.OperationalError as exc:
            raise RuntimeError(
                f"sidecar_source: cannot query sidecar at {sidecar_path!r}: {exc}"
                " (missing 'annotations' table or column mismatch)"
            ) from exc

        while True:
            batch = cursor.fetchmany(_FETCH_BATCH)
            if not batch:
                break
            for row in batch:
                # row = (id, ogs, tax_ceiling, donor_lineage, cog_cat, pname,
                #         go, ec, ko, pathway, module, reaction, rclass, brite,
                #         tc, cazy, bigg, pfam, conf)
                seed_id: int = int(row[0])
                cache_row = CacheRow(
                    ogs=row[1],
                    tax_ceiling=row[2],
                    donor_lineage=row[3],
                    cog_cat=row[4],
                    pname=row[5],
                    go=row[6],
                    ec=row[7],
                    ko=row[8],
                    pathway=row[9],
                    module=row[10],
                    reaction=row[11],
                    rclass=row[12],
                    brite=row[13],
                    tc=row[14],
                    cazy=row[15],
                    bigg=row[16],
                    pfam=row[17],
                    conf=row[18],
                )
                rows_yielded += 1
                if rows_yielded % 1_000_000 == 0:
                    _logger.info(
                        "sidecar_source: %d rows streamed", rows_yielded
                    )
                yield seed_id, cache_row

    finally:
        conn.close()

    _logger.info("sidecar_source: finished — %d rows total", rows_yielded)
