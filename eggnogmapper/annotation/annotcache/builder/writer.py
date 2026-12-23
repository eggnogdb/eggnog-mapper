"""Deterministic SQLite writer for the plain-format annotation cache.

The ``PlainWriter`` accumulates rows in-memory batches of ``100_000``
and flushes via ``executemany``.  On ``finalize()``:

  1. Inserts the meta table.
  2. Checks free disk; skips ``VACUUM`` with a warning if headroom < 2× cache.
  3. Calls ``VACUUM`` when there is room.
  4. Atomically renames the scratch file to the final ``--out`` path.

The ``CompactWriter`` is a stub reserved for a future bench-selected
compact format (see §9 of the technical design).
"""

from __future__ import annotations

import hashlib
import logging
import os
import shutil
import sqlite3
from collections.abc import Iterable
from pathlib import Path
from typing import Optional

from eggnogmapper.annotation.annotcache.builder import CacheRow

# Coder A's modules are imported lazily to allow unit tests to exercise
# PlainWriter in isolation before Coder A's code is delivered.  At runtime
# both coders' code is present and the imports succeed normally.

_logger = logging.getLogger(__name__)

_INSERT_BATCH_SIZE = 100_000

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
_INSERT_DROP_SQL = (
    "INSERT OR IGNORE INTO cache (seed_id) VALUES (?)"
)
_META_INSERT_SQL = "INSERT OR REPLACE INTO meta (key, value) VALUES (?, ?)"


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
    # Lazy import — Coder A's identity.py may not be present during tests.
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
    """

    def __init__(
        self,
        out_path: str,
        *,
        tmp_dir: str,
        meta_dict: dict[str, str],
    ) -> None:
        self._out_path = out_path
        self._tmp_path = os.path.join(tmp_dir, Path(out_path).name + ".tmp")
        self._meta_dict = meta_dict
        self._conn: Optional[sqlite3.Connection] = None
        self._pending: list[tuple] = []
        self._row_count = 0
        self._finalised = False

    def _open(self) -> None:
        """Open the scratch SQLite file and apply build pragmas + DDL."""
        # Lazy imports — Coder A's schema.py may not be present during tests.
        from eggnogmapper.annotation.annotcache.schema import (  # noqa: PLC0415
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
        self._conn.commit()

    def add_row(
        self,
        seed_id: int,
        row_tuple: tuple[Optional[str], ...],
    ) -> None:
        """Buffer one annotation row for insert.

        Args:
            seed_id: Integer protein ID (PRIMARY KEY).
            row_tuple: 18-element tuple in ``CACHE_COLUMNS`` order.
                ``None`` and ``"-"`` are both treated as SQL ``NULL``.
        """
        if self._conn is None:
            self._open()
        normalised = tuple(_null_if_absent(v) for v in row_tuple)
        self._pending.append((seed_id,) + normalised)
        if len(self._pending) >= _INSERT_BATCH_SIZE:
            self.flush()

    def add_drop_row(self, seed_id: int) -> None:
        """Insert an outcome-b (no-annotation) row for a covered seed.

        A drop row has ``seed_id`` set and all annotation columns NULL.
        The reader uses this to route the seed to the drop writer with
        reason ``"no_donor_orthologs"``.

        Args:
            seed_id: Integer protein ID.
        """
        if self._conn is None:
            self._open()
        # Flush pending normal rows first to preserve order.
        if self._pending:
            self.flush()
        assert self._conn is not None
        self._conn.execute(_INSERT_DROP_SQL, (seed_id,))
        self._row_count += 1
        if self._row_count % 1_000_000 == 0:
            _logger.info("writer: %d rows written", self._row_count)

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

    def finalize(self) -> None:
        """Finalise the cache: flush, insert meta, VACUUM, rename.

        Steps:

          1. Flush any remaining buffered rows.
          2. Insert the ``row_count`` into ``meta_dict``.
          3. Write all meta key/value pairs.
          4. Check free disk; skip ``VACUUM`` if headroom < 2× cache.
          5. ``VACUUM`` when safe; close the connection.
          6. Atomically rename ``<out>.tmp`` → ``<out>``.

        Raises:
            RuntimeError: If called more than once.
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

        # 2. Update row_count in meta.
        self._meta_dict["row_count"] = str(self._row_count)

        # 3. Write meta table.
        # TODO(v3.0.2): populate an auxiliary drops table from a seed-list input to short-circuit engine init on pure drop-only workloads.
        self._conn.executemany(
            _META_INSERT_SQL,
            [(k, v) for k, v in self._meta_dict.items()],
        )
        self._conn.commit()

        # 4. Disk-headroom check before VACUUM.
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
                # 5. VACUUM.
                self._conn.execute("VACUUM")
                self._conn.close()
        except Exception as exc:  # noqa: BLE001
            _logger.warning("writer: VACUUM failed (%s); cache may be larger than optimal", exc)
            try:
                self._conn.close()
            except Exception:  # noqa: BLE001
                pass

        # 6. Atomic rename.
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


class CompactWriter:
    """Stub for a future compact-format annotation cache writer.

    Reserved for the compact SQLite format described in §9 of the
    technical design (term-id BLOB encoding with a shipped vocab sidecar).
    Not implemented for v3.0.1 — the bench measurement selects the winner.

    All public methods raise ``NotImplementedError`` immediately.
    """

    def __init__(
        self,
        out_path: str,
        *,
        tmp_dir: str,
        meta_dict: dict[str, str],
    ) -> None:
        raise NotImplementedError(
            "CompactWriter is not implemented in v3.0.1. "
            "Use PlainWriter instead."
        )

    def add_row(self, seed_id: int, row_tuple: tuple) -> None:
        raise NotImplementedError("CompactWriter is not implemented in v3.0.1.")

    def add_drop_row(self, seed_id: int) -> None:
        raise NotImplementedError("CompactWriter is not implemented in v3.0.1.")

    def flush(self) -> None:
        raise NotImplementedError("CompactWriter is not implemented in v3.0.1.")

    def finalize(self) -> None:
        raise NotImplementedError("CompactWriter is not implemented in v3.0.1.")

    def __enter__(self) -> "CompactWriter":
        raise NotImplementedError("CompactWriter is not implemented in v3.0.1.")

    def __exit__(self, exc_type, exc_val, exc_tb) -> None:
        pass
