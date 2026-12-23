"""Thin sqlite3 connection holder for eggnog-mapper output and version display.

In v3 the only supported schema is v7 (integer-encoded). This module
provides:

- The shared singleton `AnnotDB` (open once, kept on a module global so
  output.py and the annotator share one connection).
- A lazy ``_taxids`` array for O(1) species lookup; callers must invoke
  ``load_taxids()`` before forking so pool workers COW-share the array.
  Fully-cached runs never touch ``_taxids`` at all.
- `decode_protein_ids` / `get_protein_name`: integer-id → display-name
  helpers used by `output.py` to write the .annotations TSV.
- `get_db_version`: read for the `--version` banner.

If the opened DB is not v7 (no `event_index` table), `__init__` raises
`EmapperException` immediately — there is no legacy v5 fallback path.
Use eggnog-mapper 2.x for v5 databases.
"""

import os
import sqlite3
from urllib.parse import quote

from ..common import get_eggnogdb_file
from ..emapperException import EmapperException


db = None


def get_eggnog_db():
    """Return the process-wide singleton AnnotDB."""
    global db
    if db is None or db.conn is None:
        db = AnnotDB()
    return db


def get_fresh_eggnog_db():
    """Return a brand-new AnnotDB (used by tests and legacy callers)."""
    return AnnotDB()


def get_db_version_standalone() -> str:
    """Open eggnog.db read-only, return the version string, and close.

    Rejects non-v7 DBs with the same error as AnnotDB. Does not load
    _taxids. The connection is opened and closed within this call, so no
    persistent state is left behind — safe to call for the ``--version``
    banner before any annotation work begins.

    Returns:
        The version string from the ``version`` table (first column of the
        first row).

    Raises:
        EmapperException: If the DB file does not exist, is not a v7 DB,
            or cannot be queried.
    """
    path = get_eggnogdb_file()
    if not os.path.isfile(path):
        raise EmapperException(
            f"eggnog.db not found at '{path}'. "
            "Run download_eggnog_data.py to fetch the reference database."
        )
    uri = f"file:{quote(str(path))}?mode=ro&immutable=1"
    conn = sqlite3.connect(uri, uri=True)
    try:
        curs = conn.cursor()
        curs.execute(
            "SELECT name FROM sqlite_master "
            "WHERE type='table' AND name='event_index'"
        )
        if curs.fetchone() is None:
            raise EmapperException(
                f"{path}: not a v7 eggnog.db (missing event_index "
                "table). eggnog-mapper v3 requires a v7+ database. Rebuild "
                "with eggnog-builder build-emapper, or use eggnog-mapper 2.x "
                "for legacy v5 databases."
            )
        curs.execute("SELECT * FROM version LIMIT 1")
        return curs.fetchone()[0]
    finally:
        conn.close()


class AnnotDB:
    conn = None

    def __init__(self):
        eggnogdb_file = get_eggnogdb_file()
        if not os.path.isfile(eggnogdb_file):
            raise EmapperException(
                f"eggnog.db not found at '{eggnogdb_file}'. "
                "Run download_eggnog_data.py to fetch the reference database."
            )

        uri = f"file:{quote(str(eggnogdb_file))}?mode=ro&immutable=1"
        self.conn = sqlite3.connect(uri, uri=True, check_same_thread=False)

        curs = self.conn.cursor()
        curs.execute("PRAGMA synchronous=OFF;")
        curs.execute("PRAGMA cache_size=2000;")

        # v7+ databases carry an `event_index` table. v3 requires v7;
        # raise loudly if a legacy v5 build is opened.
        curs.execute(
            "SELECT name FROM sqlite_master "
            "WHERE type='table' AND name='event_index'"
        )
        if curs.fetchone() is None:
            raise EmapperException(
                f"{eggnogdb_file}: not a v7 eggnog.db (missing event_index "
                "table). eggnog-mapper v3 requires a v7+ database. Rebuild "
                "with eggnog-builder build-emapper, or use eggnog-mapper 2.x "
                "for legacy v5 databases."
            )

        from .codec import decode_intlist
        self._decode_intlist = decode_intlist

        # Taxid array is NOT loaded here. Call load_taxids() before forking
        # so pool workers COW-share the array. Fully-cached runs skip it
        # entirely.
        self._taxids = None

        curs.close()

    def load_taxids(self) -> None:
        """Load the protein-ID → species-taxid array into memory.

        Idempotent. Delegates to EggnogDB._load_taxid_array so the validated
        binary sidecar ``eggnog.db.taxids.bin`` is reused. MUST be called
        before any fork() so pool workers COW-share the array.

        On a warm start (sidecar present and valid) the load takes ~2 s and
        occupies ~226 MB. On a cold start the full SQL scan over 59 M rows
        runs once and writes the sidecar for subsequent warm starts.
        """
        if self._taxids is not None:
            return

        from eggnogmapper.annotator.e7.db import EggnogDB  # lazy: avoids circular import

        orig_rf = self.conn.row_factory
        # from_connection sets conn.row_factory = sqlite3.Row as a side effect;
        # _load_taxid_array requires Row-based access (row["id"], row["taxid"]).
        proxy = EggnogDB.from_connection(self.conn, db_path=get_eggnogdb_file())
        proxy._load_taxid_array()
        self.conn.row_factory = orig_rf
        self._taxids = proxy._taxids

    def close(self):
        if self.conn is not None:
            self.conn.close()
            self.conn = None

    def get_db_version(self):
        cur = self.conn.cursor()
        cur.execute("SELECT * FROM version LIMIT 1")
        return cur.fetchone()[0]

    def decode_protein_ids(self, int_ids):
        """Bulk decode integer IDs to display names. Returns {id: name}.
        Used only by `output.py` when writing the .annotations TSV."""
        if not int_ids:
            return {}
        id_to_name = {}
        cur = self.conn.cursor()
        BATCH = 900
        ids = list(int_ids)
        for i in range(0, len(ids), BATCH):
            chunk = ids[i:i + BATCH]
            ph = ",".join(["?"] * len(chunk))
            cur.execute(
                f"SELECT id, name FROM protein_names WHERE id IN ({ph})",
                chunk,
            )
            id_to_name.update(cur.fetchall())
        return id_to_name

    def get_protein_name(self, protein_id):
        """Decode a single integer protein ID to its name (str)."""
        cur = self.conn.cursor()
        cur.execute(
            "SELECT name FROM protein_names WHERE id = ?",
            (int(protein_id),),
        )
        row = cur.fetchone()
        return row[0] if row else str(protein_id)
