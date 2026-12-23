"""List the values that --tax_scope accepts.

Streams the two built-in auto modes followed by every clade registered in
``eggnog.taxa.db`` as ``<taxid>\t<name>`` rows, sorted by taxid ascending.
Only ``eggnog.taxa.db`` is opened — ``eggnog.db`` is never touched.
"""

from __future__ import annotations

import sqlite3
import sys
from typing import Optional


def list_tax_scope_catalog(taxa_db_path: Optional[str] = None) -> int:
    """Stream the values ``--tax_scope`` accepts to stdout and return an exit code.

    Prints the two built-in auto modes first, then one ``<taxid>\\t<name>`` line
    per row in ``eggnog.taxa.db``'s ``species`` table, ordered by taxid ascending.
    Nothing is buffered in memory beyond the SQLite fetchmany batch.

    Args:
        taxa_db_path: Path to ``eggnog.taxa.db``.  When ``None`` the path is
            resolved via :func:`eggnogmapper.common.get_ncbitaxadb_file`.

    Returns:
        0 on success; 1 when ``eggnog.taxa.db`` is not found.
    """
    if taxa_db_path is None:
        from eggnogmapper.common import get_ncbitaxadb_file

        taxa_db_path = get_ncbitaxadb_file()

    import os

    if not os.path.isfile(taxa_db_path):
        sys.stderr.write(
            f"ERROR: eggnog.taxa.db not found at {taxa_db_path}. "
            "Run download_eggnog_data.py first.\n"
        )
        return 1

    # Print the two built-in auto modes with a brief gloss.
    sys.stdout.write(
        "auto\tauto-narrow: narrowest resolvable ceiling for the seed's lineage\n"
    )
    sys.stdout.write(
        "auto-broad\tauto-broad: broadest resolvable ceiling for the seed's lineage\n"
    )

    # Stream every row from the species table — every taxid/spname pair is
    # a valid --tax_scope value (numeric taxids pass the resolver's
    # lstrip('-').isdigit() branch; names are matched via SELECT spname COLLATE
    # NOCASE in resolve_name_to_taxid).  ORDER BY CAST ensures numeric order.
    uri = f"file:{taxa_db_path}?mode=ro&immutable=1"
    conn = sqlite3.connect(uri, uri=True)
    try:
        cursor = conn.execute(
            "SELECT taxid, spname FROM species ORDER BY CAST(taxid AS INTEGER)"
        )
        stdout_write = sys.stdout.write
        batch = cursor.fetchmany(10_000)
        while batch:
            for taxid, spname in batch:
                stdout_write(f"{taxid}\t{spname}\n")
            batch = cursor.fetchmany(10_000)
    finally:
        conn.close()

    return 0
