"""Deterministic SQLite writer for the plain-format annotation cache.

The ``PlainWriter`` accumulates rows in-memory batches of ``100_000``
and flushes via ``executemany``.  On ``finalize()``:

  1. Flushes any remaining rows into ``cache``.
  2. When a ``computed_seeds_bitset`` is set, creates the
     ``cache_no_annot`` table and writes every id that remained in the
     bitset after ``add_row`` consumption (chunked ``executemany``).
     Asserts the three-count invariant
     ``rows_with_annotation + computed_no_annotation == computed_total``
     and aborts with :class:`BuilderInvariantError` on mismatch.
  3. Writes the ``meta`` key/value table (including the new ``list_*``
     and three-count fields when the bitset was set).
  4. Checks free disk; skips ``VACUUM`` with a warning if headroom < 2×
     the scratch file.
  5. Calls ``VACUUM`` when safe; atomically renames the scratch file to
     the final ``--out`` path.
"""

from __future__ import annotations

import hashlib
import logging
import os
import shutil
import sqlite3
import sys
from collections.abc import Iterable
from pathlib import Path
from typing import Optional

from eggnogmapper.annotation.annotcache.builder.computed_seeds import BitsetLike

_logger = logging.getLogger(__name__)

_INSERT_BATCH_SIZE = 100_000
_NO_ANNOT_INSERT_CHUNK = 100_000

# Canonical column order: seed_id + 18 annotation columns.
# Must stay in sync with eggnogmapper.annotation.annotcache.schema.CACHE_COLUMNS.
_CACHE_COLUMNS_18 = (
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
_INSERT_SQL = (
    "INSERT OR IGNORE INTO cache (seed_id, "
    + ", ".join(_CACHE_COLUMNS_18)
    + ") VALUES (?, "
    + ", ".join("?" * 18)
    + ")"
)
_INSERT_NO_ANNOT_SQL = (
    "INSERT OR IGNORE INTO cache_no_annot (seed_id) VALUES (?)"
)
_META_INSERT_SQL = "INSERT OR REPLACE INTO meta (key, value) VALUES (?, ?)"


class BuilderInvariantError(RuntimeError):
    """Raised when an annotcache build-time invariant is violated.

    The builder treats these as fatal: the scratch file is left on disk
    for post-mortem inspection and the final ``out_path`` is NOT touched
    (no atomic rename).  Common triggers:

      * A row's seed id is absent from the ``--computed-seeds`` bitset.
      * The three-count invariant
        ``rows_with_annotation + computed_no_annotation == computed_total``
        fails to hold at ``finalize`` time.
    """


def _null_if_absent(value: Optional[str]) -> Optional[str]:
    """Normalise absent-field sentinels to SQL NULL.

    Both TSV ``"-"`` strings and Python ``None`` (sidecar NULLs) are
    converted to ``None`` (which sqlite3 stores as ``NULL``).

    Args:
        value: Raw field value from a ``CacheRow``.

    Returns:
        ``None`` for absent values; the original string otherwise.
    """
    if value is None or value == "-":
        return None
    return value


def _compute_tsv_fingerprint(shard_paths: Iterable[Path]) -> str:
    """Compute a canonical SHA-256 fingerprint for a set of TSV shards.

    Manifest format: for each shard sorted by basename, one line::

        <basename>\\t<size_bytes>\\t<file_sha256>\\n

    The manifest bytes are then sha256-hashed to produce the fingerprint.

    Args:
        shard_paths: Iterable of ``pathlib.Path`` objects for the shards.

    Returns:
        64-char lowercase hex SHA-256 string.
    """
    # Local import keeps module-level dependencies minimal and avoids circular import at cold start.
    from eggnogmapper.annotation.annotcache.identity import (  # noqa: PLC0415
        file_sha256,
    )

    sorted_shards = sorted(shard_paths, key=lambda p: p.name)
    manifest_parts: list[str] = []
    for shard in sorted_shards:
        size = shard.stat().st_size
        sha = file_sha256(str(shard))
        manifest_parts.append(f"{shard.name}\t{size}\t{sha}\n")
    manifest_bytes = "".join(manifest_parts).encode("utf-8")
    return hashlib.sha256(manifest_bytes).hexdigest()


class PlainWriter:
    """Write a plain-SQLite annotation cache.

    Accumulates rows in RAM batches and flushes to a temporary SQLite
    file, which is atomically renamed to ``out_path`` on ``finalize()``.

    When ``computed_seeds_bitset`` is supplied:

      * every ``add_row`` seed id must be present in the bitset (else
        :class:`BuilderInvariantError`);
      * on each successful ``add_row`` the id is removed from the bitset;
      * ``finalize`` persists the residual bitset into the
        ``cache_no_annot`` table and writes the schema-v2 ``list_*`` meta
        keys and the three-count invariant.

    Usage::

        with PlainWriter(out_path, tmp_dir="/tmp", meta_dict={...}) as w:
            for seed_id, row in source:
                w.add_row(seed_id, row.as_tuple())
        # finalize() called automatically on __exit__

    Args:
        out_path: Destination path for the finished cache file.
        tmp_dir: Directory for the temporary scratch file.
        meta_dict: Dict of ``{key: value}`` pairs to insert into the
            ``meta`` table.  All values must be strings.
        computed_seeds_bitset: Optional :class:`BitsetLike` of the
            declared seed-id universe.  When provided, enables the v2
            short-circuit table and invariant checks.
        computed_seeds_source: Optional basename of the source file (for
            provenance).  Ignored when ``computed_seeds_bitset`` is None.
        computed_seeds_sha256: Optional SHA-256 hex of the source file
            bytes.  Ignored when ``computed_seeds_bitset`` is None.
        computed_seeds_count: Optional initial cardinality of the source
            list, captured BEFORE ``add_row`` consumption.  Required when
            ``computed_seeds_bitset`` is provided: the finalize invariant
            compares this to ``rows_with_annotation + no_annot_written``.
    """

    def __init__(
        self,
        out_path: str,
        *,
        tmp_dir: str,
        meta_dict: dict[str, str],
        computed_seeds_bitset: Optional[BitsetLike] = None,
        computed_seeds_source: Optional[str] = None,
        computed_seeds_sha256: Optional[str] = None,
        computed_seeds_count: Optional[int] = None,
    ) -> None:
        self._out_path = out_path
        self._tmp_path = os.path.join(tmp_dir, Path(out_path).name + ".tmp")
        self._meta_dict = meta_dict
        self._conn: Optional[sqlite3.Connection] = None
        self._pending: list[tuple] = []
        self._row_count = 0
        self._finalised = False

        # --- Schema-v2 computed-seeds state ---
        self._bitset: Optional[BitsetLike] = computed_seeds_bitset
        self._list_source: Optional[str] = computed_seeds_source
        self._list_sha256: Optional[str] = computed_seeds_sha256
        self._list_count: Optional[int] = computed_seeds_count

        if self._bitset is not None and self._list_count is None:
            raise ValueError(
                "PlainWriter: computed_seeds_bitset supplied without "
                "computed_seeds_count; pass the list cardinality captured "
                "BEFORE any add_row consumption so the finalize invariant "
                "can be checked."
            )

    def _open(self) -> None:
        """Open the scratch SQLite file and apply build pragmas + DDL."""
        # Local imports avoid a circular import with eggnogmapper.annotation.annotcache.
        from eggnogmapper.annotation.annotcache.schema import (  # noqa: PLC0415
            CACHE_NO_ANNOT_DDL,
            CACHE_TABLE_DDL,
            META_TABLE_DDL,
            apply_build_pragmas,
        )

        # Remove stale temp file if any.
        if os.path.exists(self._tmp_path):
            os.unlink(self._tmp_path)
        self._conn = sqlite3.connect(self._tmp_path)
        apply_build_pragmas(self._conn)
        self._conn.execute(CACHE_TABLE_DDL)
        self._conn.execute(META_TABLE_DDL)
        # Always create the v2 table (empty when no --computed-seeds was
        # provided).  A stable schema shape keeps readers simple: either
        # the table is absent (v1 cache) or it exists; empty vs populated
        # is reflected in meta.list_used.
        self._conn.execute(CACHE_NO_ANNOT_DDL)
        self._conn.commit()

    def add_row(
        self,
        seed_id: int,
        row_tuple: tuple[Optional[str], ...],
    ) -> None:
        """Buffer one annotation row for insert.

        When a computed-seeds bitset is active, the seed id MUST be a
        member.  The bit is cleared on success so the residual bitset
        after the full source pass is exactly the ``COMPUTED_NO_ANNOTATION``
        set.

        Args:
            seed_id: Integer protein ID (PRIMARY KEY).
            row_tuple: 18-element tuple in ``CACHE_COLUMNS`` order.
                ``None`` and ``"-"`` are both treated as SQL ``NULL``.

        Raises:
            BuilderInvariantError: If a computed-seeds bitset is active
                and ``seed_id`` is not in it.
        """
        if self._conn is None:
            self._open()
        if self._bitset is not None:
            if seed_id not in self._bitset:
                raise BuilderInvariantError(
                    f"seed id {seed_id} not in --computed-seeds list; "
                    "source produced a row whose seed was not declared "
                    "in the computed-seeds universe."
                )
            self._bitset.remove(seed_id)
        normalised = tuple(_null_if_absent(v) for v in row_tuple)
        self._pending.append((seed_id,) + normalised)
        if len(self._pending) >= _INSERT_BATCH_SIZE:
            self.flush()

    def flush(self) -> None:
        """Write all buffered rows to SQLite via ``executemany``.

        A single ``executemany`` call is used per flush — no per-row
        commits.  The connection remains in auto-commit mode (journal
        mode OFF) during the build.
        """
        if not self._pending:
            return
        if self._conn is None:
            self._open()
        assert self._conn is not None
        self._conn.executemany(_INSERT_SQL, self._pending)
        self._row_count += len(self._pending)
        if (self._row_count // _INSERT_BATCH_SIZE) % 10 == 0:
            _logger.info("writer: %d rows written", self._row_count)
        self._pending.clear()

    def _write_no_annot_table(self) -> int:
        """Persist the residual bitset into ``cache_no_annot``.

        Iterates the bitset's set bits in ascending order (generator —
        zero intermediate list allocation) and inserts them in chunks of
        ``_NO_ANNOT_INSERT_CHUNK`` via ``executemany``.

        Returns:
            Number of rows written to ``cache_no_annot``.
        """
        assert self._conn is not None
        assert self._bitset is not None
        written = 0
        chunk: list[tuple[int]] = []
        for seed_id in self._bitset:
            chunk.append((seed_id,))
            if len(chunk) >= _NO_ANNOT_INSERT_CHUNK:
                self._conn.executemany(_INSERT_NO_ANNOT_SQL, chunk)
                written += len(chunk)
                chunk.clear()
        if chunk:
            self._conn.executemany(_INSERT_NO_ANNOT_SQL, chunk)
            written += len(chunk)
        return written

    def finalize(self) -> None:
        """Finalise the cache: flush, write v2 state, insert meta, VACUUM, rename.

        Order of operations:

          1. Flush any remaining buffered rows.
          2. When a computed-seeds bitset is active: write the residual
             bitset into ``cache_no_annot`` and assert the three-count
             invariant.  Abort (raise :class:`BuilderInvariantError`)
             before any rename if the invariant fails.
          3. Stamp ``row_count`` and v2 ``list_*`` keys into meta.
          4. Write all meta key/value pairs.
          5. Check free disk; skip ``VACUUM`` if headroom < 2× cache.
          6. ``VACUUM`` when safe; close the connection.
          7. Atomically rename ``<out>.tmp`` → ``<out>``.

        Raises:
            RuntimeError: If called more than once.
            BuilderInvariantError: If the three-count invariant fails.
        """
        if self._finalised:
            raise RuntimeError("PlainWriter.finalize() called more than once")
        self._finalised = True

        if self._conn is None:
            # Nothing was written — create an empty cache.
            self._open()

        assert self._conn is not None

        # 1. Flush remaining rows.
        self.flush()

        # 2. Compute v2 counts and write cache_no_annot.
        rows_with_annotation: int = self._row_count
        computed_no_annotation: int = 0
        computed_total: Optional[int] = None

        if self._bitset is not None:
            assert self._list_count is not None
            computed_no_annotation = self._write_no_annot_table()
            computed_total = rows_with_annotation + computed_no_annotation
            self._conn.commit()

            # Machine-parseable count report (stderr; always emitted on v2 builds).
            print(f"rows_with_annotation={rows_with_annotation}", file=sys.stderr)
            print(f"computed_no_annotation={computed_no_annotation}", file=sys.stderr)
            print(f"computed_total={computed_total}", file=sys.stderr)

            if computed_total != self._list_count:
                raise BuilderInvariantError(
                    "three-count invariant failed: "
                    f"rows_with_annotation ({rows_with_annotation}) + "
                    f"computed_no_annotation ({computed_no_annotation}) = "
                    f"{computed_total}, but --computed-seeds declared "
                    f"{self._list_count} ids. "
                    "The source emitted the same seed id more than once "
                    "(or fewer rows than the declared universe should "
                    "allow)."
                )

        # 3. Update row_count and v2 meta keys.
        self._meta_dict["row_count"] = str(self._row_count)
        if self._bitset is not None:
            assert self._list_count is not None
            assert self._list_sha256 is not None
            assert self._list_source is not None
            self._meta_dict["list_used"] = "true"
            self._meta_dict["list_sha256"] = self._list_sha256
            self._meta_dict["list_count"] = str(self._list_count)
            self._meta_dict["list_source"] = self._list_source
            self._meta_dict["rows_with_annotation"] = str(rows_with_annotation)
            self._meta_dict["computed_no_annotation"] = str(computed_no_annotation)
            assert computed_total is not None
            self._meta_dict["computed_total"] = str(computed_total)
        else:
            # Explicitly mark list_used=false so v2 readers can distinguish
            # "cache built without --computed-seeds" from "v1 cache".  The
            # cache_no_annot table is present but empty in this branch.
            self._meta_dict["list_used"] = "false"

        # 4. Write meta table.
        self._conn.executemany(
            _META_INSERT_SQL,
            [(k, v) for k, v in self._meta_dict.items()],
        )
        self._conn.commit()

        # 5. Disk-headroom check before VACUUM.
        try:
            tmp_size = os.path.getsize(self._tmp_path)
            disk_free = shutil.disk_usage(self._tmp_path).free
            if disk_free < 2 * tmp_size:
                _logger.warning(
                    "writer: insufficient free disk for VACUUM "
                    "(free=%d, cache_size=%d). Skipping VACUUM. "
                    "To compact manually: sqlite3 %s VACUUM;",
                    disk_free,
                    tmp_size,
                    self._out_path,
                )
                self._conn.close()
            else:
                # 6. VACUUM.
                self._conn.execute("VACUUM")
                self._conn.close()
        except Exception as exc:  # noqa: BLE001
            _logger.warning("writer: VACUUM failed (%s); cache may be larger than optimal", exc)
            try:
                self._conn.close()
            except Exception:  # noqa: BLE001
                pass

        # 7. Atomic rename.
        os.replace(self._tmp_path, self._out_path)
        _logger.info(
            "writer: cache finalised at %s (%d rows)", self._out_path, self._row_count
        )

    def __enter__(self) -> "PlainWriter":
        """Context manager entry — returns self."""
        return self

    def __exit__(self, exc_type, exc_val, exc_tb) -> None:
        """Context manager exit — finalise on success, clean up on error."""
        if exc_type is None:
            self.finalize()
        else:
            # Error path: unlink the temp file to avoid leaving debris.
            if self._conn is not None:
                try:
                    self._conn.close()
                except Exception:  # noqa: BLE001
                    pass
            if os.path.exists(self._tmp_path):
                try:
                    os.unlink(self._tmp_path)
                except Exception:  # noqa: BLE001
                    pass
