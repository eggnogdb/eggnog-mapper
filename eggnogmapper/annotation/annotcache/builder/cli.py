"""CLI entry point for the eggnog-mapper annotation cache builder.

Usage::

    eggnog-build-annotcache build-tsv \\
        --from-tsv-shards /data/shards/ \\
        --out /data/eggnog.db.annotcache \\
        --eggnog-db /data/eggnog.db \\
        --obo /data/go-basic.obo \\
        --db-version 5.0.2

    eggnog-build-annotcache build-sidecar \\
        --from-website-sidecar /data/eggnog-annotations.db \\
        --out /data/eggnog.db.annotcache \\
        --eggnog-db /data/eggnog.db \\
        --obo /data/go-basic.obo \\
        --db-version 5.0.2

Both subcommands write a plain-SQLite annotation cache.  The
``--out-format compact`` option is a stub that raises
``NotImplementedError`` and will be implemented once the §9 bench
measurement selects the compact format.
"""

from __future__ import annotations

import argparse
import datetime
import logging
import os
import sys
from pathlib import Path
from typing import Optional

_logger = logging.getLogger(__name__)


def _build_meta(
    *,
    source_mode: str,
    source_fingerprint: str,
    source_description: str,
    db_version: str,
    eggnog_db_fingerprint: str,
    obo_sha256: str,
    mapper_version_at_build: str,
) -> dict[str, str]:
    """Assemble the meta table dict for a new cache.

    All gate-relevant fields are frozen to their v3.0.1 defaults:
    ``tax_scope=auto``, ``donor_pool=closest``,
    ``target_orthologs=all``, ``go_namespace_split=true``.

    Args:
        source_mode: ``"tsv-shards"`` or ``"website-sidecar"``.
        source_fingerprint: SHA-256 hex string of the source.
        source_description: Human-readable source location (stripped path).
        db_version: Release tag for the eggNOG DB (e.g. ``"5.0.2"``).
        eggnog_db_fingerprint: 16-char EMCACHE_IDv2 self-fingerprint of
            eggnog.db (computed by ``fingerprint_db``).
        obo_sha256: 64-char hex SHA-256 of go-basic.obo.
        mapper_version_at_build: emapper version string at build time.

    Returns:
        Dict of ``{key: value}`` strings ready for the meta table.
        ``row_count`` is intentionally absent here; ``PlainWriter``
        fills it in at ``finalize()`` time.
    """
    from eggnogmapper.annotation.annotcache.version import (
        ANNOT_CACHE_LOGIC_VERSION,
        ANNOT_CACHE_SCHEMA_VERSION,
    )

    build_date = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    return {
        "schema_version": ANNOT_CACHE_SCHEMA_VERSION,
        "logic_version": ANNOT_CACHE_LOGIC_VERSION,
        "source_mode": source_mode,
        "source_fingerprint": source_fingerprint,
        "source_description": source_description,
        "build_date": build_date,
        "db_version": db_version,
        "eggnog_db_fingerprint": eggnog_db_fingerprint,
        "obo_sha256": obo_sha256,
        "tax_scope": "auto",
        "donor_pool": "closest",
        "target_orthologs": "all",
        "go_namespace_split": "true",
        "mapper_version_at_build": mapper_version_at_build,
        # row_count filled in by PlainWriter.finalize()
    }


def build_from_tsv_shards(
    shards_dir: str,
    out_path: str,
    *,
    eggnog_db: str,
    obo: str,
    db_version: str,
    tmp_dir: str,
    seed_list: Optional[str] = None,
    mapper_version_at_build: Optional[str] = None,
) -> None:
    """Build an annotation cache from a directory of TSV shard files.

    Streams all ``*.emapper.annotations`` files in ``shards_dir``,
    deduplicates by seed_id (first occurrence wins), and writes a
    plain-SQLite cache to ``out_path``.

    Args:
        shards_dir: Directory containing ``*.emapper.annotations`` shards.
        out_path: Output path for the finished cache file.
        eggnog_db: Path to ``eggnog.db`` (SHA-256 written to meta;
            also used for protein-name → integer ID reverse lookup).
        obo: Path to ``go-basic.obo`` (SHA-256 written to meta).
        db_version: Release tag stamped into ``meta.db_version``.
        tmp_dir: Scratch directory for the temporary writer file.
        seed_list: Optional path to a file of integer seed IDs (one per
            line).  When provided, only those seeds are written.
        mapper_version_at_build: emapper version string; defaults to
            ``eggnogmapper.version.__VERSION__``.
    """
    from eggnogmapper.annotation.annotcache.builder.tsv_source import stream_tsv_shards
    from eggnogmapper.annotation.annotcache.builder.writer import (
        PlainWriter,
        _compute_tsv_fingerprint,
    )
    from eggnogmapper.annotation.annotcache.identity import file_sha256, fingerprint_db

    if mapper_version_at_build is None:
        from eggnogmapper.version import __VERSION__
        mapper_version_at_build = __VERSION__

    # Build seed_set filter if requested.
    seed_set: Optional[frozenset[int]] = None
    if seed_list is not None:
        with open(seed_list, encoding="utf-8") as fh:
            seed_set = frozenset(int(line.strip()) for line in fh if line.strip())
        _logger.info("build_from_tsv_shards: seed_list loaded (%d seeds)", len(seed_set))

    # Compute source fingerprint from shard files.
    shard_paths = sorted(
        p
        for p in Path(shards_dir).iterdir()
        if p.is_file() and p.name.endswith(".emapper.annotations")
    )
    if not shard_paths:
        _logger.error("build_from_tsv_shards: no *.emapper.annotations in %s", shards_dir)
        sys.exit(1)

    _logger.info(
        "build_from_tsv_shards: computing source fingerprint for %d shards…",
        len(shard_paths),
    )
    source_fingerprint = _compute_tsv_fingerprint(shard_paths)
    source_description = str(Path(shards_dir).resolve())

    db_fingerprint = fingerprint_db(eggnog_db)
    obo_sha256 = file_sha256(obo)

    meta = _build_meta(
        source_mode="tsv-shards",
        source_fingerprint=source_fingerprint,
        source_description=source_description,
        db_version=db_version,
        eggnog_db_fingerprint=db_fingerprint,
        obo_sha256=obo_sha256,
        mapper_version_at_build=mapper_version_at_build,
    )

    with PlainWriter(out_path, tmp_dir=tmp_dir, meta_dict=meta) as writer:
        for seed_id, row in stream_tsv_shards(
            shards_dir, eggnog_db_path=eggnog_db, seed_set=seed_set
        ):
            writer.add_row(seed_id, row.as_tuple())

    _logger.info("build_from_tsv_shards: done → %s", out_path)


def build_from_sidecar(
    sidecar_path: str,
    out_path: str,
    *,
    eggnog_db: str,
    obo: str,
    db_version: str,
    tmp_dir: str,
    mapper_version_at_build: Optional[str] = None,
) -> None:
    """Build an annotation cache from the website sidecar DB.

    Opens ``sidecar_path`` read-only (``mode=ro&immutable=1``), streams
    all rows ordered by ``id ASC``, and writes a plain-SQLite cache to
    ``out_path``.

    Args:
        sidecar_path: Path to ``eggnog-annotations.db`` (website sidecar).
            Opened strictly read-only; never modified.
        out_path: Output path for the finished cache file.
        eggnog_db: Path to ``eggnog.db`` (SHA-256 written to meta).
        obo: Path to ``go-basic.obo`` (SHA-256 written to meta).
        db_version: Release tag stamped into ``meta.db_version``.
        tmp_dir: Scratch directory for the temporary writer file.
        mapper_version_at_build: emapper version string; defaults to
            ``eggnogmapper.version.__VERSION__``.
    """
    from eggnogmapper.annotation.annotcache.builder.sidecar_source import stream_sidecar
    from eggnogmapper.annotation.annotcache.builder.writer import PlainWriter
    from eggnogmapper.annotation.annotcache.identity import file_sha256, fingerprint_db

    if mapper_version_at_build is None:
        from eggnogmapper.version import __VERSION__
        mapper_version_at_build = __VERSION__

    _logger.info(
        "build_from_sidecar: computing sidecar SHA-256 for %s…", sidecar_path
    )
    source_fingerprint = file_sha256(sidecar_path)
    source_description = str(Path(sidecar_path).resolve())
    db_fingerprint = fingerprint_db(eggnog_db)
    obo_sha256 = file_sha256(obo)

    meta = _build_meta(
        source_mode="website-sidecar",
        source_fingerprint=source_fingerprint,
        source_description=source_description,
        db_version=db_version,
        eggnog_db_fingerprint=db_fingerprint,
        obo_sha256=obo_sha256,
        mapper_version_at_build=mapper_version_at_build,
    )

    with PlainWriter(out_path, tmp_dir=tmp_dir, meta_dict=meta) as writer:
        for seed_id, row in stream_sidecar(sidecar_path):
            writer.add_row(seed_id, row.as_tuple())

    _logger.info("build_from_sidecar: done → %s", out_path)


def _make_parser() -> argparse.ArgumentParser:
    """Build the top-level argument parser with subcommands.

    Returns:
        Configured ``ArgumentParser`` instance.
    """
    parser = argparse.ArgumentParser(
        prog="eggnog-build-annotcache",
        description=(
            "Build a precomputed per-seed annotation cache for eggnog-mapper. "
            "The cache accelerates annotation by skipping the full engine "
            "computation for seeds already annotated."
        ),
    )
    subparsers = parser.add_subparsers(dest="subcommand", required=True)

    # --- Common arguments shared by both subcommands ---
    _common = argparse.ArgumentParser(add_help=False)
    _common.add_argument(
        "--out",
        required=True,
        metavar="PATH",
        help=(
            "Output cache file path "
            "(conventionally <data_dir>/eggnog.db.annotcache)."
        ),
    )
    _common.add_argument(
        "--eggnog-db",
        required=True,
        metavar="PATH",
        help=(
            "Path to eggnog.db.  Its self-fingerprint (EMCACHE_IDv2) is written "
            "into the meta table and used by the gate to validate cache–DB pairing "
            "at runtime."
        ),
    )
    _common.add_argument(
        "--obo",
        required=True,
        metavar="PATH",
        help=(
            "Path to go-basic.obo.  Its SHA-256 is written into meta. "
            "Required because v3.0.1 defaults include go_namespace_split=True."
        ),
    )
    _common.add_argument(
        "--db-version",
        required=True,
        metavar="STR",
        help='eggNOG DB release tag stamped into meta (e.g. "5.0.2").',
    )
    _common.add_argument(
        "--tmp",
        default="/tmp",
        metavar="PATH",
        help="Scratch directory for the temporary writer file (default: /tmp).",
    )
    _common.add_argument(
        "--mapper-version-at-build",
        default=None,
        metavar="STR",
        help=(
            "emapper version string written into meta. "
            "Defaults to eggnogmapper.version.__VERSION__."
        ),
    )
    _common.add_argument(
        "--force",
        action="store_true",
        help="Overwrite --out if it already exists. Without this flag, exit non-zero.",
    )
    _common.add_argument(
        "--out-format",
        choices=["plain", "compact"],
        default="plain",
        help=(
            "Output format. 'plain' = default plain SQLite. "
            "'compact' = stub (NotImplementedError) reserved for future use."
        ),
    )

    # --- build-tsv subcommand ---
    p_tsv = subparsers.add_parser(
        "build-tsv",
        parents=[_common],
        help="Build cache from *.emapper.annotations TSV shards.",
    )
    p_tsv.add_argument(
        "--from-tsv-shards",
        required=True,
        metavar="DIR",
        help="Directory containing *.emapper.annotations shard files.",
    )
    p_tsv.add_argument(
        "--seed-list",
        default=None,
        metavar="PATH",
        help=(
            "Optional file containing integer seed IDs (one per line). "
            "Only those seeds are written to the cache."
        ),
    )

    # --- build-sidecar subcommand ---
    p_sid = subparsers.add_parser(
        "build-sidecar",
        parents=[_common],
        help="Build cache from the website eggnog-annotations.db sidecar.",
    )
    p_sid.add_argument(
        "--from-website-sidecar",
        required=True,
        metavar="PATH",
        help=(
            "Path to eggnog-annotations.db (opened read-only; never modified)."
        ),
    )

    return parser


def main(argv: Optional[list[str]] = None) -> int:
    """Entry point for the ``eggnog-build-annotcache`` console script.

    Args:
        argv: Argument list (defaults to ``sys.argv[1:]`` when ``None``).

    Returns:
        Exit code: ``0`` on success, ``1`` on user error, ``2`` on
        unexpected failure.
    """
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
    )

    parser = _make_parser()
    args = parser.parse_args(argv)

    # Validate --obo: required for v3.0.1 (go_namespace_split=True).
    if not os.path.isfile(args.obo):
        parser.error(
            f"--obo: file not found: {args.obo!r}. "
            "The go-basic.obo file is required because "
            "go_namespace_split=True is enforced in v3.0.1."
        )

    # Validate --eggnog-db.
    if not os.path.isfile(args.eggnog_db):
        parser.error(f"--eggnog-db: file not found: {args.eggnog_db!r}")

    # Validate --out: refuse to overwrite without --force.
    if os.path.exists(args.out) and not args.force:
        _logger.error(
            "Output file already exists: %s. Use --force to overwrite.", args.out
        )
        return 1

    # Validate --out-format: compact is a stub.
    if args.out_format == "compact":
        _logger.error(
            "--out-format compact is not implemented in v3.0.1. "
            "Use --out-format plain (default)."
        )
        return 1

    try:
        if args.subcommand == "build-tsv":
            if not os.path.isdir(args.from_tsv_shards):
                parser.error(
                    f"--from-tsv-shards: not a directory: {args.from_tsv_shards!r}"
                )
            build_from_tsv_shards(
                args.from_tsv_shards,
                args.out,
                eggnog_db=args.eggnog_db,
                obo=args.obo,
                db_version=args.db_version,
                tmp_dir=args.tmp,
                seed_list=getattr(args, "seed_list", None),
                mapper_version_at_build=args.mapper_version_at_build,
            )

        elif args.subcommand == "build-sidecar":
            if not os.path.isfile(args.from_website_sidecar):
                parser.error(
                    f"--from-website-sidecar: file not found: "
                    f"{args.from_website_sidecar!r}"
                )
            build_from_sidecar(
                args.from_website_sidecar,
                args.out,
                eggnog_db=args.eggnog_db,
                obo=args.obo,
                db_version=args.db_version,
                tmp_dir=args.tmp,
                mapper_version_at_build=args.mapper_version_at_build,
            )

        else:
            parser.error(f"Unknown subcommand: {args.subcommand!r}")

    except KeyboardInterrupt:
        _logger.info("Interrupted.")
        return 1
    except Exception as exc:  # noqa: BLE001
        _logger.exception("Build failed: %s", exc)
        return 2

    return 0


if __name__ == "__main__":
    sys.exit(main())
