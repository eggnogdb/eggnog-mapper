"""Builder package for the eggnog-mapper per-seed annotation cache.

Submodules:
    computed_seeds: ``PlainBitset`` + ``load_computed_seeds`` for the
        optional ``--computed-seeds`` universe-of-seeds declaration.
    writer: ``PlainWriter`` + ``BuilderInvariantError`` (importable as
        ``from eggnogmapper.annotation.annotcache.builder.writer import
        BuilderInvariantError``).  Not re-exported here to avoid a circular
        import — ``writer.py`` imports :class:`CacheRow` from this module.
    tsv_source / sidecar_source: the two row generators.
    cli: ``main()`` plus ``build_from_tsv_shards`` / ``build_from_sidecar``.
"""

from dataclasses import dataclass
from typing import Optional

__all__ = ["CacheRow"]


@dataclass
class CacheRow:
    """Intermediate row for the annotation cache builder.

    Fields correspond one-to-one with the cache schema columns in
    ``CACHE_COLUMNS`` order (ogs … conf). Values sourced from TSV
    shards carry ``"-"`` for absent fields; values sourced from the
    website sidecar carry ``None``. The writer normalises both to
    SQLite ``NULL`` at insert time.
    """

    ogs: Optional[str]
    tax_ceiling: Optional[str]
    donor_lineage: Optional[str]
    cog_cat: Optional[str]
    pname: Optional[str]
    go: Optional[str]
    ec: Optional[str]
    ko: Optional[str]
    pathway: Optional[str]
    module: Optional[str]
    reaction: Optional[str]
    rclass: Optional[str]
    brite: Optional[str]
    tc: Optional[str]
    cazy: Optional[str]
    bigg: Optional[str]
    pfam: Optional[str]
    conf: Optional[str]

    def as_tuple(self) -> tuple[Optional[str], ...]:
        """Return field values as a tuple in CACHE_COLUMNS order.

        Returns:
            Tuple of 18 ``Optional[str]`` values in the same order as
            ``eggnogmapper.annotation.annotcache.schema.CACHE_COLUMNS``.
        """
        return (
            self.ogs,
            self.tax_ceiling,
            self.donor_lineage,
            self.cog_cat,
            self.pname,
            self.go,
            self.ec,
            self.ko,
            self.pathway,
            self.module,
            self.reaction,
            self.rclass,
            self.brite,
            self.tc,
            self.cazy,
            self.bigg,
            self.pfam,
            self.conf,
        )
