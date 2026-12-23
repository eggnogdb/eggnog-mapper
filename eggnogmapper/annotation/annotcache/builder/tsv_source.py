"""Streaming source adapter for ``.emapper.annotations`` TSV shards.

Parses the 22-column ``ANNOTATIONS_WHOLE_HEADER`` schema written by
emapper and yields ``(seed_id: int, CacheRow)`` pairs for the builder
writer.  Deduplicates by seed_id: only the first occurrence of each
seed is emitted.

Seed ID resolution
------------------
The TSV's ``seed_ortholog`` column (index 1) stores the protein display
name produced by ``eggnog_db.get_protein_name(integer_id)``.  This
module resolves the name back to an integer via a lightweight read-only
sqlite3 lookup against the ``protein_names`` table.  When the display
name is itself a plain integer string (future-proof), no DB round-trip
is needed.
"""

from __future__ import annotations

import logging
import os
import sqlite3
from collections.abc import Generator, Iterator
from pathlib import Path
from typing import Optional

from eggnogmapper.annotation.annotcache.builder import CacheRow
from eggnogmapper.annotation.output import ANNOTATIONS_WHOLE_HEADER

_logger = logging.getLogger(__name__)

# Column index constants derived from ANNOTATIONS_WHOLE_HEADER.
# These are validated at module load; a schema change triggers IndexError early.
_COL_SEED = ANNOTATIONS_WHOLE_HEADER.index("seed_ortholog")  # 1
_COL_OGS = ANNOTATIONS_WHOLE_HEADER.index("eggNOG_OGs")  # 4
_COL_TAX_CEILING = ANNOTATIONS_WHOLE_HEADER.index("tax_ceiling")  # 5
_COL_DONOR_LINEAGE = ANNOTATIONS_WHOLE_HEADER.index("farthest_donor_lineage")  # 6
_COL_COG_CAT = ANNOTATIONS_WHOLE_HEADER.index("COG_category")  # 7
_COL_PNAME = ANNOTATIONS_WHOLE_HEADER.index("Preferred_name")  # 8
_COL_GO = ANNOTATIONS_WHOLE_HEADER.index("GOs")  # 9
_COL_EC = ANNOTATIONS_WHOLE_HEADER.index("EC")  # 10
_COL_KO = ANNOTATIONS_WHOLE_HEADER.index("KEGG_ko")  # 11
_COL_PATHWAY = ANNOTATIONS_WHOLE_HEADER.index("KEGG_Pathway")  # 12
_COL_MODULE = ANNOTATIONS_WHOLE_HEADER.index("KEGG_Module")  # 13
_COL_REACTION = ANNOTATIONS_WHOLE_HEADER.index("KEGG_Reaction")  # 14
_COL_RCLASS = ANNOTATIONS_WHOLE_HEADER.index("KEGG_rclass")  # 15
_COL_BRITE = ANNOTATIONS_WHOLE_HEADER.index("BRITE")  # 16
_COL_TC = ANNOTATIONS_WHOLE_HEADER.index("KEGG_TC")  # 17
_COL_CAZY = ANNOTATIONS_WHOLE_HEADER.index("CAZy")  # 18
_COL_BIGG = ANNOTATIONS_WHOLE_HEADER.index("BiGG_Reaction")  # 19
_COL_PFAM = ANNOTATIONS_WHOLE_HEADER.index("PFAMs")  # 20
_COL_CONF = ANNOTATIONS_WHOLE_HEADER.index("annotation_confidence")  # 21

_EXPECTED_COLS = len(ANNOTATIONS_WHOLE_HEADER)  # 22


def _open_eggnog_db_ro(db_path: str) -> Optional[sqlite3.Connection]:
    """Open eggnog.db read-only for protein-name reverse lookup.

    Args:
        db_path: Absolute path to ``eggnog.db``.

    Returns:
        Open ``sqlite3.Connection`` or ``None`` when the file cannot be opened.
    """
    try:
        uri = f"file:{db_path}?mode=ro&immutable=1"
        conn = sqlite3.connect(uri, uri=True)
        conn.row_factory = sqlite3.Row
        return conn
    except sqlite3.OperationalError as exc:
        _logger.warning("tsv_source: cannot open eggnog.db at %s: %s", db_path, exc)
        return None


def _resolve_seed_id(
    display_name: str,
    db_conn: Optional[sqlite3.Connection],
    _cache: dict[str, int],
) -> Optional[int]:
    """Resolve a protein display name to its integer ID.

    Resolution order:
      1. Try ``int(display_name)`` directly (name IS an integer string).
      2. Local dict cache (avoid repeated SQL round-trips).
      3. SQL lookup in ``protein_names``.

    Args:
        display_name: Protein display name from TSV column ``seed_ortholog``.
        db_conn: Read-only sqlite3 connection to eggnog.db, or ``None``.
        _cache: Mutable caller-owned dict for memoisation within a run.

    Returns:
        Integer protein ID, or ``None`` when unresolvable (row is skipped).
    """
    # Fast path: display name is a plain integer string.
    try:
        return int(display_name)
    except ValueError:
        pass

    # Cache hit.
    cached = _cache.get(display_name)
    if cached is not None:
        return cached

    # SQL lookup.
    if db_conn is None:
        return None
    try:
        row = db_conn.execute(
            "SELECT id FROM protein_names WHERE name = ?", (display_name,)
        ).fetchone()
    except sqlite3.Error as exc:
        _logger.debug(
            "tsv_source: protein_names lookup failed for %r: %s", display_name, exc
        )
        return None

    if row is None:
        return None

    protein_id: int = int(row[0])
    _cache[display_name] = protein_id
    return protein_id


def _parse_row(fields: list[str]) -> CacheRow:
    """Build a ``CacheRow`` from the parsed TSV fields.

    Values are stored verbatim as they appear in the TSV, including
    ``"-"`` for absent entries (the writer converts these to SQL NULL).

    Args:
        fields: List of exactly 22 string values from one TSV data line.

    Returns:
        Populated ``CacheRow`` instance.
    """
    return CacheRow(
        ogs=fields[_COL_OGS],
        tax_ceiling=fields[_COL_TAX_CEILING],
        donor_lineage=fields[_COL_DONOR_LINEAGE],
        cog_cat=fields[_COL_COG_CAT],
        pname=fields[_COL_PNAME],
        go=fields[_COL_GO],
        ec=fields[_COL_EC],
        ko=fields[_COL_KO],
        pathway=fields[_COL_PATHWAY],
        module=fields[_COL_MODULE],
        reaction=fields[_COL_REACTION],
        rclass=fields[_COL_RCLASS],
        brite=fields[_COL_BRITE],
        tc=fields[_COL_TC],
        cazy=fields[_COL_CAZY],
        bigg=fields[_COL_BIGG],
        pfam=fields[_COL_PFAM],
        conf=fields[_COL_CONF],
    )


def stream_tsv_shards(
    shards_dir: str,
    *,
    eggnog_db_path: str,
    seed_set: Optional[frozenset[int]] = None,
) -> Generator[tuple[int, CacheRow], None, None]:
    """Stream all ``*.emapper.annotations`` shards in a directory.

    Walks every file matching ``*.emapper.annotations`` inside
    ``shards_dir`` (not recursive).  Lines beginning with ``#`` are
    skipped.  Rows with the same seed_id as a previously emitted row
    are silently skipped (first-occurrence wins).

    Args:
        shards_dir: Directory containing ``*.emapper.annotations`` files.
        eggnog_db_path: Path to ``eggnog.db`` for protein-name → integer
            reverse lookup.  Required to map TSV display names back to
            integer seed IDs.
        seed_set: Optional frozenset of integer seed IDs to include.
            When provided, only rows whose resolved seed_id is in
            ``seed_set`` are yielded.  ``None`` means no filtering.

    Yields:
        ``(seed_id, CacheRow)`` pairs in shard-file / line order.

    Note:
        Maintains a ``set[int]`` of seen seed IDs for deduplication.
        Memory usage is proportional to the number of unique seeds
        (~440 MB for 55 M unique integer IDs — acceptable on the target VM).
    """
    shard_paths = sorted(
        p
        for p in Path(shards_dir).iterdir()
        if p.is_file() and p.name.endswith(".emapper.annotations")
    )
    if not shard_paths:
        _logger.warning("tsv_source: no *.emapper.annotations files in %s", shards_dir)
        return

    db_conn = _open_eggnog_db_ro(eggnog_db_path)
    name_cache: dict[str, int] = {}
    seen_ids: set[int] = set()

    seeds_seen = 0
    seeds_unique = 0
    seeds_dedup_skipped = 0
    seeds_unresolvable = 0

    try:
        for shard_path in shard_paths:
            _logger.debug("tsv_source: reading shard %s", shard_path)
            with open(shard_path, encoding="utf-8", newline="") as fh:
                for raw_line in fh:
                    line = raw_line.rstrip("\n")
                    if line.startswith("#"):
                        continue
                    if not line:
                        continue

                    fields = line.split("\t")
                    if len(fields) != _EXPECTED_COLS:
                        _logger.debug(
                            "tsv_source: unexpected column count %d (expected %d)"
                            " in %s — skipping line",
                            len(fields),
                            _EXPECTED_COLS,
                            shard_path,
                        )
                        continue

                    display_name = fields[_COL_SEED]
                    seed_id = _resolve_seed_id(display_name, db_conn, name_cache)
                    if seed_id is None:
                        seeds_unresolvable += 1
                        if seeds_unresolvable <= 5:
                            _logger.warning(
                                "tsv_source: cannot resolve seed_id for display"
                                " name %r — skipping row",
                                display_name,
                            )
                        continue

                    seeds_seen += 1

                    if seed_id in seen_ids:
                        seeds_dedup_skipped += 1
                        continue

                    if seed_set is not None and seed_id not in seed_set:
                        seen_ids.add(seed_id)
                        seeds_unique += 1
                        continue

                    seen_ids.add(seed_id)
                    seeds_unique += 1

                    yield seed_id, _parse_row(fields)

    finally:
        if db_conn is not None:
            db_conn.close()

    _logger.info(
        "tsv_source: seeds_seen=%d seeds_unique=%d seeds_dedup_skipped=%d"
        " seeds_unresolvable=%d",
        seeds_seen,
        seeds_unique,
        seeds_dedup_skipped,
        seeds_unresolvable,
    )
