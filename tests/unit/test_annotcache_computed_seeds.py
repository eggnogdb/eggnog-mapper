"""Unit tests for the v3.0.1 computed-seeds (ITEM A) feature.

Covers:

  * ``load_computed_seeds`` happy path, streaming SHA-256 behaviour, and
    bitset memory ceiling.
  * ``PlainWriter`` + ``--computed-seeds``: happy-path build, invariant
    failure when a source row is outside the declared universe, and
    invariant failure when the three-count totals disagree.
  * ``AnnotCache.lookup_bulk_tri`` and ``AnnotCache.seed_status`` against
    v1 and v2 caches.
  * V2-with-list_used-false semantics (table present but empty).

No external fixtures required beyond the shipped TSV test rig; builds
tiny caches in temporary directories.
"""

from __future__ import annotations

import hashlib
import io
import os
import sqlite3
import sys
from pathlib import Path
from typing import Optional

import pytest

from eggnogmapper.annotation.annotcache.builder import CacheRow
from eggnogmapper.annotation.annotcache.builder.computed_seeds import (
    PlainBitset,
    load_computed_seeds,
)
from eggnogmapper.annotation.annotcache.builder.writer import (
    BuilderInvariantError,
    PlainWriter,
)
from eggnogmapper.annotation.annotcache.reader import AnnotCache
from eggnogmapper.annotation.annotcache.schema import (
    CACHE_TABLE_DDL,
    META_TABLE_DDL,
    apply_build_pragmas,
)
from eggnogmapper.annotation.annotcache.version import (
    ANNOT_CACHE_LOGIC_VERSION,
    ANNOT_CACHE_SCHEMA_VERSION,
    READABLE_SCHEMA_VERSIONS,
)


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------


def _blank_row() -> CacheRow:
    """Return a CacheRow whose every field is the TSV "-" sentinel."""
    return CacheRow(
        ogs="-",
        tax_ceiling="-",
        donor_lineage="-",
        cog_cat="-",
        pname="-",
        go="-",
        ec="-",
        ko="-",
        pathway="-",
        module="-",
        reaction="-",
        rclass="-",
        brite="-",
        tc="-",
        cazy="-",
        bigg="-",
        pfam="-",
        conf="-" * 13,
    )


def _base_meta() -> dict[str, str]:
    """Minimal meta dict for a v2 build.

    All gate-relevant fields are stamped to the current defaults so the
    reader opens the cache cleanly.
    """
    return {
        "schema_version": ANNOT_CACHE_SCHEMA_VERSION,
        "logic_version": ANNOT_CACHE_LOGIC_VERSION,
        "source_mode": "tsv-shards",
        "source_fingerprint": "deadbeef" * 8,
        "source_description": "test fixture",
        "build_date": "2026-12-23T00:00:00Z",
        "db_version": "5.0.2",
        "eggnog_db_fingerprint": "aa" * 8,
        "obo_sha256": "bb" * 32,
        "tax_scope": "auto",
        "donor_pool": "closest",
        "target_orthologs": "all",
        "go_namespace_split": "true",
        "mapper_version_at_build": "3.0.1-test",
    }


def _write_v1_cache(path: Path, seed_ids: list[int]) -> None:
    """Write a bare v1 (no cache_no_annot table) cache directly.

    Used to verify that v2 readers degrade sanely on v1 caches.
    """
    conn = sqlite3.connect(str(path))
    apply_build_pragmas(conn)
    conn.execute(CACHE_TABLE_DDL)
    conn.execute(META_TABLE_DDL)
    meta_rows = [
        ("schema_version", "1"),
        ("logic_version", ANNOT_CACHE_LOGIC_VERSION),
        ("source_mode", "tsv-shards"),
        ("source_fingerprint", "d" * 64),
        ("source_description", "v1"),
        ("build_date", "2026-12-23T00:00:00Z"),
        ("db_version", "5.0.2"),
        ("eggnog_db_fingerprint", "b" * 16),
        ("obo_sha256", "a" * 64),
        ("tax_scope", "auto"),
        ("donor_pool", "closest"),
        ("target_orthologs", "all"),
        ("go_namespace_split", "true"),
        ("row_count", str(len(seed_ids))),
        ("mapper_version_at_build", "3.0.0"),
    ]
    conn.executemany("INSERT INTO meta VALUES (?, ?)", meta_rows)
    for sid in seed_ids:
        conn.execute(
            "INSERT INTO cache (seed_id, ogs, conf) VALUES (?, ?, ?)",
            (sid, "1NOG.1@root", "-" * 13),
        )
    conn.commit()
    conn.close()


# ---------------------------------------------------------------------------
# PlainBitset — core behaviour and memory ceiling
# ---------------------------------------------------------------------------


class TestPlainBitset:
    """Low-level bitset correctness and footprint."""

    def test_add_and_contains(self) -> None:
        bs = PlainBitset(max_id_hint=1024)
        for sid in (0, 1, 63, 64, 127, 512, 1023):
            bs.add(sid)
        for sid in (0, 1, 63, 64, 127, 512, 1023):
            assert sid in bs
        assert 2 not in bs
        assert 65 not in bs
        assert bs.cardinality() == 7

    def test_add_is_idempotent(self) -> None:
        bs = PlainBitset(max_id_hint=128)
        bs.add(10)
        bs.add(10)
        bs.add(10)
        assert bs.cardinality() == 1

    def test_remove_clears_bit(self) -> None:
        bs = PlainBitset(max_id_hint=128)
        bs.add(42)
        bs.remove(42)
        assert 42 not in bs
        assert bs.cardinality() == 0
        # Removing an absent id is a no-op.
        bs.remove(42)
        assert bs.cardinality() == 0

    def test_grows_beyond_hint(self) -> None:
        bs = PlainBitset(max_id_hint=64)
        bs.add(1_000_000)
        assert 1_000_000 in bs
        assert bs.cardinality() == 1

    def test_iter_ascending(self) -> None:
        bs = PlainBitset(max_id_hint=256)
        for sid in (5, 200, 70, 1, 128):
            bs.add(sid)
        ids = list(bs)
        assert ids == sorted(ids)
        assert ids == [1, 5, 70, 128, 200]

    def test_memory_ceiling_60m_ids(self) -> None:
        """Memory for a 60M-id bitset must stay under 10 MB.

        At 1 bit per candidate id, 60 M ids occupy
        ``ceil(60_000_000 / 64) * 8`` ≈ 7.5 MB in the backing array.
        """
        bs = PlainBitset(max_id_hint=60_000_000)
        # itemsize('Q') == 8 bytes; backing array length is #words.
        nbytes = len(bs._words) * bs._words.itemsize  # noqa: SLF001 — test-only
        assert nbytes < 10 * 1024 * 1024, (
            f"PlainBitset(60M) footprint is {nbytes} bytes; "
            "design budget is < 10 MB"
        )


# ---------------------------------------------------------------------------
# load_computed_seeds — parser + streaming SHA-256
# ---------------------------------------------------------------------------


class TestLoadComputedSeeds:
    """File-level loader tests."""

    def test_happy_path_returns_bitset_sha_count(self, tmp_path: Path) -> None:
        f = tmp_path / "seeds.txt"
        payload = b"1\n2\n3\n100\n\n"  # trailing blank line
        f.write_bytes(payload)

        bitset, sha, count = load_computed_seeds(f)
        assert count == 4
        for sid in (1, 2, 3, 100):
            assert sid in bitset
        assert sha == hashlib.sha256(payload).hexdigest()
        assert len(sha) == 64

    def test_rejects_non_digit_line(self, tmp_path: Path) -> None:
        f = tmp_path / "bad.txt"
        f.write_bytes(b"1\n2\nfoo\n3\n")
        with pytest.raises(ValueError, match="computed-seeds line"):
            load_computed_seeds(f)

    def test_missing_file_raises(self, tmp_path: Path) -> None:
        with pytest.raises(FileNotFoundError):
            load_computed_seeds(tmp_path / "nope.txt")

    def test_streaming_sha256_reads_in_chunks(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """The loader must not slurp the file as one ``bytes`` object.

        We monkey-patch the module-level ``open`` to wrap the real file
        handle in a tracker that records every ``read`` call's size.
        """
        f = tmp_path / "seeds.txt"
        # 2 MiB of digit lines → crosses the 1 MiB default chunk boundary.
        lines = "\n".join(str(i) for i in range(200_000))
        f.write_text(lines, encoding="ascii")

        import builtins

        from eggnogmapper.annotation.annotcache.builder import computed_seeds as mod

        real_open = builtins.open
        read_sizes: list[int] = []

        class _TrackedFH:
            def __init__(self, real_fh):
                self._fh = real_fh

            def read(self, n: int = -1) -> bytes:
                data = self._fh.read(n)
                read_sizes.append(len(data))
                return data

            def __enter__(self):
                return self

            def __exit__(self, *exc):
                return self._fh.__exit__(*exc)

            def close(self) -> None:
                self._fh.close()

        def _wrapped_open(path, mode="r", *a, **kw):
            fh = real_open(path, mode, *a, **kw)
            return _TrackedFH(fh)

        # Install the wrapper as a module global so LOAD_GLOBAL in
        # load_computed_seeds finds it before falling through to builtins.
        monkeypatch.setattr(mod, "open", _wrapped_open, raising=False)

        bitset, sha, count = load_computed_seeds(f, chunk_bytes=1 << 16)
        assert count == 200_000
        # Expect many small reads, not one giant read.
        assert len(read_sizes) >= 10, (
            f"expected streaming reads; observed sizes {read_sizes[:5]}…"
        )
        assert max(read_sizes) <= (1 << 16), (
            f"a read exceeded the chunk budget: {max(read_sizes)} bytes"
        )

    def test_sha_matches_sha256sum(self, tmp_path: Path) -> None:
        """Returned digest equals sha256sum of the raw file bytes."""
        f = tmp_path / "seeds.txt"
        payload = b"\n".join(str(i).encode() for i in range(1000)) + b"\n"
        f.write_bytes(payload)
        _, sha, _ = load_computed_seeds(f)
        assert sha == hashlib.sha256(payload).hexdigest()

    def test_comment_lines_ignored(self, tmp_path: Path) -> None:
        """Lines starting with '#', inline comments, and blank lines are ignored.

        Only decimal integers contribute to the bitset and count.  The SHA-256
        is computed on the raw file bytes (comments included) so it is
        content-stable regardless of parsing.
        """
        f = tmp_path / "seeds_with_comments.txt"
        # Mix of blank lines, full-line comments, inline comments, and integers.
        payload = (
            b"# this is a header comment\n"
            b"\n"
            b"10\n"
            b"20  # this seed is special\n"
            b"# another comment\n"
            b"30\n"
            b"\n"
        )
        f.write_bytes(payload)

        bitset, sha, count = load_computed_seeds(f)

        # Only the three integer lines count.
        assert count == 3
        for sid in (10, 20, 30):
            assert sid in bitset
        # Comments and blanks do NOT create entries.
        assert 0 not in bitset

        # SHA-256 is over raw bytes — comments included.
        assert sha == hashlib.sha256(payload).hexdigest()

        # Non-decimal non-comment non-blank → still a parse error.
        bad = tmp_path / "bad_noncomment.txt"
        bad.write_bytes(b"10\nnot_a_number\n")
        with pytest.raises(ValueError, match="computed-seeds line"):
            load_computed_seeds(bad)


# ---------------------------------------------------------------------------
# PlainWriter + --computed-seeds end-to-end
# ---------------------------------------------------------------------------


class TestPlainWriterWithComputedSeeds:
    """PlainWriter behaviour when a computed-seeds bitset is active."""

    def test_happy_path_writes_cache_and_no_annot(self, tmp_path: Path) -> None:
        # Declared universe: {1, 2, 3, 4, 5}; source only emits {1, 3, 5}.
        seeds_file = tmp_path / "seeds.txt"
        seeds_file.write_bytes(b"1\n2\n3\n4\n5\n")

        out = tmp_path / "toy.annotcache"
        bitset, sha, count = load_computed_seeds(seeds_file)

        with PlainWriter(
            str(out),
            tmp_dir=str(tmp_path),
            meta_dict=_base_meta(),
            computed_seeds_bitset=bitset,
            computed_seeds_source=seeds_file.name,
            computed_seeds_sha256=sha,
            computed_seeds_count=count,
        ) as writer:
            for sid in (1, 3, 5):
                writer.add_row(sid, _blank_row().as_tuple())

        # Verify: 3 rows in cache, 2 in cache_no_annot, meta populated.
        conn = sqlite3.connect(str(out))
        try:
            annotated = {
                r[0]
                for r in conn.execute("SELECT seed_id FROM cache").fetchall()
            }
            no_annot = {
                r[0]
                for r in conn.execute(
                    "SELECT seed_id FROM cache_no_annot"
                ).fetchall()
            }
            meta = {
                k: v
                for k, v in conn.execute("SELECT key, value FROM meta").fetchall()
            }
        finally:
            conn.close()

        assert annotated == {1, 3, 5}
        assert no_annot == {2, 4}
        assert meta["list_used"] == "true"
        assert meta["list_sha256"] == sha
        assert meta["list_count"] == "5"
        assert meta["list_source"] == "seeds.txt"
        assert meta["rows_with_annotation"] == "3"
        assert meta["computed_no_annotation"] == "2"
        assert meta["computed_total"] == "5"

    def test_row_not_in_universe_aborts(self, tmp_path: Path) -> None:
        seeds_file = tmp_path / "seeds.txt"
        seeds_file.write_bytes(b"1\n2\n3\n")

        out = tmp_path / "toy.annotcache"
        bitset, sha, count = load_computed_seeds(seeds_file)

        with pytest.raises(BuilderInvariantError, match=r"not in --computed-seeds"):
            with PlainWriter(
                str(out),
                tmp_dir=str(tmp_path),
                meta_dict=_base_meta(),
                computed_seeds_bitset=bitset,
                computed_seeds_source=seeds_file.name,
                computed_seeds_sha256=sha,
                computed_seeds_count=count,
            ) as writer:
                writer.add_row(1, _blank_row().as_tuple())
                writer.add_row(999, _blank_row().as_tuple())  # not in {1,2,3}

        # Scratch dir should NOT have left a finalised cache behind.
        assert not out.exists(), "aborted build must not produce the final file"

    def test_three_count_invariant_failure(self, tmp_path: Path) -> None:
        """When the declared count disagrees with the actual rows written,
        finalize() must raise with the observed counts in the message."""
        seeds_file = tmp_path / "seeds.txt"
        seeds_file.write_bytes(b"1\n2\n3\n4\n5\n")

        out = tmp_path / "toy.annotcache"
        bitset, sha, _real_count = load_computed_seeds(seeds_file)
        # Fake a higher declared count to force a mismatch at finalize time.
        declared = 7

        with pytest.raises(BuilderInvariantError) as excinfo:
            with PlainWriter(
                str(out),
                tmp_dir=str(tmp_path),
                meta_dict=_base_meta(),
                computed_seeds_bitset=bitset,
                computed_seeds_source=seeds_file.name,
                computed_seeds_sha256=sha,
                computed_seeds_count=declared,
            ) as writer:
                for sid in (1, 3, 5):
                    writer.add_row(sid, _blank_row().as_tuple())
                # finalize() runs on context exit → raises here.

        msg = str(excinfo.value)
        # Message must include the actual observed counts for debugging.
        assert "3" in msg  # rows_with_annotation
        assert "2" in msg  # computed_no_annotation
        assert "5" in msg  # computed_total
        assert "7" in msg  # declared

    def test_three_counts_printed_to_stderr(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        """Builder must print machine-parseable count lines to stderr."""
        seeds_file = tmp_path / "seeds.txt"
        seeds_file.write_bytes(b"1\n2\n3\n")

        out = tmp_path / "toy.annotcache"
        bitset, sha, count = load_computed_seeds(seeds_file)

        with PlainWriter(
            str(out),
            tmp_dir=str(tmp_path),
            meta_dict=_base_meta(),
            computed_seeds_bitset=bitset,
            computed_seeds_source=seeds_file.name,
            computed_seeds_sha256=sha,
            computed_seeds_count=count,
        ) as writer:
            writer.add_row(2, _blank_row().as_tuple())

        err = capsys.readouterr().err
        assert "rows_with_annotation=1" in err
        assert "computed_no_annotation=2" in err
        assert "computed_total=3" in err


# ---------------------------------------------------------------------------
# AnnotCache.lookup_bulk_tri + seed_status
# ---------------------------------------------------------------------------


class TestReaderThreeState:
    """lookup_bulk_tri / seed_status behaviour."""

    def _build_v2_cache(
        self,
        tmp_path: Path,
        *,
        annotated: list[int],
        no_annot: list[int],
    ) -> AnnotCache:
        """Build and open a v2 cache via the real PlainWriter path."""
        seeds_file = tmp_path / "universe.txt"
        payload = "\n".join(str(sid) for sid in sorted(set(annotated) | set(no_annot)))
        seeds_file.write_text(payload + "\n", encoding="ascii")

        out = tmp_path / "v2.annotcache"
        bitset, sha, count = load_computed_seeds(seeds_file)

        with PlainWriter(
            str(out),
            tmp_dir=str(tmp_path),
            meta_dict=_base_meta(),
            computed_seeds_bitset=bitset,
            computed_seeds_source=seeds_file.name,
            computed_seeds_sha256=sha,
            computed_seeds_count=count,
        ) as writer:
            for sid in annotated:
                writer.add_row(sid, _blank_row().as_tuple())

        cache = AnnotCache.open(str(out))
        assert cache is not None
        return cache

    def test_lookup_bulk_tri_disjoint(self, tmp_path: Path) -> None:
        cache = self._build_v2_cache(
            tmp_path, annotated=[1, 3], no_annot=[2, 4]
        )
        try:
            hits, no_annot = cache.lookup_bulk_tri([1, 2, 3, 4, 999])
        finally:
            cache.close()

        assert set(hits.keys()) == {1, 3}
        assert no_annot == frozenset({2, 4})
        assert set(hits.keys()).isdisjoint(no_annot)
        # 999 is not in either → UNKNOWN (absent from both structures).
        assert 999 not in hits
        assert 999 not in no_annot

    def test_seed_status_three_values(self, tmp_path: Path) -> None:
        cache = self._build_v2_cache(
            tmp_path, annotated=[10], no_annot=[20]
        )
        try:
            assert cache.seed_status(10) == "ANNOTATED"
            assert cache.seed_status(20) == "COMPUTED_NO_ANNOTATION"
            assert cache.seed_status(30) == "UNKNOWN"
        finally:
            cache.close()

    def test_v1_cache_yields_empty_no_annot(self, tmp_path: Path) -> None:
        """On a v1 cache lookup_bulk_tri returns an empty no_annot set."""
        out = tmp_path / "v1.annotcache"
        _write_v1_cache(out, seed_ids=[1, 2, 3])

        # Sanity: v1 must still be readable (READABLE_SCHEMA_VERSIONS).
        assert "1" in READABLE_SCHEMA_VERSIONS
        cache = AnnotCache.open(str(out))
        assert cache is not None

        try:
            assert cache._has_no_annot_table is False  # noqa: SLF001 — test-only
            hits, no_annot = cache.lookup_bulk_tri([1, 2, 3, 4])
        finally:
            cache.close()

        assert set(hits.keys()) == {1, 2, 3}
        assert no_annot == frozenset()

    def test_v1_cache_seed_status_never_returns_no_annot(
        self, tmp_path: Path
    ) -> None:
        out = tmp_path / "v1.annotcache"
        _write_v1_cache(out, seed_ids=[1])
        cache = AnnotCache.open(str(out))
        assert cache is not None
        try:
            assert cache.seed_status(1) == "ANNOTATED"
            assert cache.seed_status(99) == "UNKNOWN"
        finally:
            cache.close()

    def test_v2_without_computed_seeds_is_empty_no_annot(
        self, tmp_path: Path
    ) -> None:
        """A v2 cache built WITHOUT --computed-seeds has an empty table,
        and lookup_bulk_tri returns an empty no_annot set (dispatcher
        degrades)."""
        out = tmp_path / "v2nolist.annotcache"
        with PlainWriter(
            str(out),
            tmp_dir=str(tmp_path),
            meta_dict=_base_meta(),
        ) as writer:
            writer.add_row(100, _blank_row().as_tuple())

        cache = AnnotCache.open(str(out))
        assert cache is not None
        try:
            # Table exists (v2) but is empty.
            assert cache._has_no_annot_table is True  # noqa: SLF001
            assert cache.meta.list_used is False
            hits, no_annot = cache.lookup_bulk_tri([100, 200])
        finally:
            cache.close()

        assert set(hits.keys()) == {100}
        assert no_annot == frozenset()
