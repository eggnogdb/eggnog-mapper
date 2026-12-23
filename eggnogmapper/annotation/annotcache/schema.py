"""Single source of truth for the annotation cache SQLite schema.

Both the builder (writer) and the reader import their DDL and column
constants from this module.  Any change here must be accompanied by a
``ANNOT_CACHE_SCHEMA_VERSION`` bump in ``version.py``.

NULL convention (builder writes, reader reads):
    The builder stores SQLite NULL whenever the source has ``-`` or an empty
    value.  The reader converts NULL→"-" so ``output_annotations_row``
    receives the exact string it expects.  Outcome-b rows (seed covered but
    no annotations: every column NULL) are detected in the reader by
    ``ogs IS NULL``.
"""

import sqlite3


CACHE_TABLE_DDL: str = """
CREATE TABLE IF NOT EXISTS cache (
    seed_id        INTEGER PRIMARY KEY,
    ogs            TEXT,
    tax_ceiling    TEXT,
    donor_lineage  TEXT,
    cog_cat        TEXT,
    pname          TEXT,
    go             TEXT,
    ec             TEXT,
    ko             TEXT,
    pathway        TEXT,
    module         TEXT,
    reaction       TEXT,
    rclass         TEXT,
    brite          TEXT,
    tc             TEXT,
    cazy           TEXT,
    bigg           TEXT,
    pfam           TEXT,
    conf           TEXT
)
""".strip()

META_TABLE_DDL: str = """
CREATE TABLE IF NOT EXISTS meta (
    key   TEXT PRIMARY KEY,
    value TEXT NOT NULL
) WITHOUT ROWID
""".strip()

# Schema v2: the set of seed ids that were in the ``--computed-seeds`` list
# but for which the engine produced no annotation (outcome-b).  Membership
# is a per-seed ``COMPUTED_NO_ANNOTATION`` signal; combined with the
# ``cache`` table it realises a three-way state
# (ANNOTATED / COMPUTED_NO_ANNOTATION / UNKNOWN) at the reader.
#
# WITHOUT ROWID keeps the row overhead to ~one INTEGER per entry; for the
# production ceiling of ~4 M no-annot seeds the table adds roughly 32 MB to
# the shipped cache (well under the 100 MB budget).  When the cache was
# built without ``--computed-seeds`` the table is created empty so readers
# have a stable schema shape.
CACHE_NO_ANNOT_DDL: str = """
CREATE TABLE IF NOT EXISTS cache_no_annot (
    seed_id INTEGER PRIMARY KEY
) WITHOUT ROWID
""".strip()

# Ordered tuple of the 18 non-PK columns in the cache table.
# Used by both the builder (insert order) and the reader (SELECT column order).
CACHE_COLUMNS: tuple[str, ...] = (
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

# Ordered tuple of all mandatory meta keys stored at build time.
META_KEYS: tuple[str, ...] = (
    "schema_version",
    "logic_version",
    "source_mode",
    "source_fingerprint",
    "source_description",
    "build_date",
    "db_version",
    "eggnog_db_fingerprint",
    "obo_sha256",
    "tax_scope",
    "donor_pool",
    "target_orthologs",
    "go_namespace_split",
    "row_count",
    "mapper_version_at_build",
)


def apply_build_pragmas(conn: sqlite3.Connection) -> None:
    """Apply PRAGMAs optimised for the builder's bulk-insert phase.

    These settings sacrifice durability (journal off, synchronous off) for
    maximum insert throughput during the one-shot build.  Never use on a
    cache that is already populated and has live readers.

    Args:
        conn: Open SQLite connection to the cache file being built.
    """
    conn.execute("PRAGMA journal_mode=OFF")
    conn.execute("PRAGMA synchronous=OFF")
    conn.execute("PRAGMA temp_store=MEMORY")
    conn.execute("PRAGMA page_size=4096")
    conn.execute("PRAGMA cache_size=-131072")


def apply_read_pragmas(conn: sqlite3.Connection) -> None:
    """Apply PRAGMAs optimised for the runtime reader.

    Sets a 32 MB page cache and a 1 GB mmap window.  The URI
    ``mode=ro&immutable=1`` set at open time is the primary durability guard;
    these pragmas are advisory performance hints.

    Args:
        conn: Open SQLite connection to the cache file (read-only).
    """
    conn.execute("PRAGMA cache_size=-32768")
    conn.execute("PRAGMA mmap_size=1073741824")
