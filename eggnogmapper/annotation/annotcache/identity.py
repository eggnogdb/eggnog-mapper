"""Database-identity functions for the annotation cache gate.

Provides two kinds of fingerprint:

``fingerprint_db(path)``
    A *self-fingerprint* of ``eggnog.db`` — computed directly from the DB
    file itself, with no external sidecar file.  Stored in the cache meta
    table as ``eggnog_db_fingerprint``; recomputed at every emapper startup
    and compared byte-for-byte to detect DB swaps.

    **Algorithm — EMCACHE_IDv2:**

    1. ``size = os.path.getsize(path)`` — encoded as 8 bytes, little-endian.
    2. Up to 10 candidate offsets are sampled (see source for the list).
       Every offset is clamped to ``[0, max(0, size - 4096)]`` so reads
       never exceed the file; duplicates (small files) are removed; the
       survivors are sorted ascending.
    3. Exactly 4096 bytes are read at each surviving offset.
    4. For the block read at offset **0 only**, the following SQLite header
       mutable fields are zeroed before hashing (byte ranges are 0-indexed,
       half-open ``[start, end)``):

       - ``[18, 20)`` — file format write/read version
       - ``[24, 28)`` — file change counter
       - ``[28, 32)`` — in-header database size in pages
       - ``[32, 36)`` — page number of first freelist trunk page
       - ``[36, 40)`` — total number of freelist pages
       - ``[52, 56)`` — page number of largest root b-tree page (auto-vacuum)
       - ``[92, 96)`` — version-valid-for number
       - ``[96, 100)`` — SQLITE_VERSION_NUMBER at last write

       These bytes can change on every write transaction (change-counter
       bump, journal-mode toggle, incremental-vacuum bookkeeping) even when
       the content data is completely unchanged.  Zeroing them before hashing
       prevents spurious cache invalidation after a no-op open.

       All other header bytes — the magic string (0–15), page size (16–17),
       reserved (20), payload-fraction bytes (21–23), schema cookie (40–43),
       schema format number (44–47), default page cache size (48–51), text
       encoding (56–59), user version (60–63), incremental vacuum mode
       (64–67), application id (68–71), and reserved zeros (72–91) — are
       hashed verbatim because they carry stable identity information.

       All other sampled blocks (offsets > 0) are hashed **verbatim** — no
       masking.
    5. Hash input: ``b"EMCACHE_IDv2" || size_le8 || concat(masked_or_raw_blocks)``.
    6. SHA-256 of the composite; return the first 16 hex chars.

    The constant prefix ``EMCACHE_IDv2`` lets future algorithm bumps be
    detected: if we ever change the sampled offsets or block size we bump to
    ``EMCACHE_IDv3`` and the gate comparison becomes a mismatch, forcing an
    authoritative engine fallback rather than silently using a stale cache.

    Total I/O: at most 10 × 4 KiB = 40 KiB, regardless of DB size.  On a
    slow spinning disk that is roughly 100 ms; on SSD under 10 ms.  This is
    cheap enough to run unconditionally at every emapper startup.

``file_sha256(path)``
    Full streaming SHA-256 — still used by the cache *builder* to fingerprint
    the TSV shard manifest and the go-basic.obo file.

``resolve_obo_sha256(path)``
    Convenience wrapper around ``file_sha256`` for the OBO file.
"""

import hashlib
import logging
import os
from typing import Optional

logger = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# fingerprint_db — fast self-fingerprint (EMCACHE_IDv2)
# ---------------------------------------------------------------------------

_EMCACHE_VERSION_PREFIX = b"EMCACHE_IDv2"
_BLOCK_SIZE = 4096

# SQLite header mutable fields — half-open byte ranges [start, end).
# These are zeroed in the offset-0 block before hashing to prevent spurious
# cache invalidation caused by write-transaction bookkeeping changes that do
# not alter the content data.
# Reference: https://www.sqlite.org/fileformat.html
_HEADER_MUTABLE_RANGES: tuple[tuple[int, int], ...] = (
    (18, 20),   # file format write version + read version
    (24, 28),   # file change counter
    (28, 32),   # in-header database size in pages
    (32, 36),   # page number of first freelist trunk page
    (36, 40),   # total number of freelist pages
    (52, 56),   # page number of largest root b-tree page (auto-vacuum)
    (92, 96),   # version-valid-for number
    (96, 100),  # SQLITE_VERSION_NUMBER at last write
)


def _mask_header_block(block: bytes) -> bytes:
    """Zero the SQLite header mutable fields in a 4 KiB block from offset 0.

    Returns a new ``bytes`` object with the fields documented in the module
    docstring overwritten with ``0x00``.  Non-header blocks (i.e. blocks read
    from any offset other than 0) must NOT be passed here; they are hashed
    verbatim.

    Args:
        block: Raw bytes read from the beginning of a SQLite database file.

    Returns:
        A new ``bytes`` with mutable header fields zeroed; all other bytes
        are preserved unchanged.
    """
    b = bytearray(block)
    for start, end in _HEADER_MUTABLE_RANGES:
        if start < len(b):
            b[start : min(end, len(b))] = b"\x00" * (min(end, len(b)) - start)
    return bytes(b)


def fingerprint_db(path: str) -> str:
    """Compute a fast self-fingerprint of ``eggnog.db``.

    Uses fixed and size-relative byte-offset sampling (40 KiB total I/O)
    rather than a full streaming SHA-256.  The result is deterministic: the
    same file bytes produce the same 16-char hex string on any machine.

    The fingerprint is stored in the cache meta table as
    ``eggnog_db_fingerprint`` and recomputed at emapper startup for the gate
    comparison.

    Algorithm (EMCACHE_IDv2):
        1. Read ``size = os.path.getsize(path)``.
        2. Compute candidate offsets:
             [0, 4096, 65536, 1048576, 10485760, 1073741824,
              size//4, size//2, size - size//4, max(0, size - 4096)]
           Clamp each to ``[0, max(0, size - 4096)]``.
           Deduplicate and sort ascending.
        3. Read exactly 4096 bytes at each surviving offset.
        4. The block read at offset 0 has its SQLite header mutable fields
           zeroed via ``_mask_header_block`` before hashing.  All other
           blocks are hashed verbatim.
        5. Hash input: ``b"EMCACHE_IDv2" || size (8 B LE) || concat(blocks)``.
        6. SHA-256 → first 16 hex chars.

    Args:
        path: Absolute path to ``eggnog.db``.

    Returns:
        16-char lowercase hex fingerprint string.

    Raises:
        FileNotFoundError: If ``path`` does not exist.
        OSError: On unrecoverable I/O errors.
    """
    if not os.path.isfile(path):
        raise FileNotFoundError(f"eggnog.db not found: {path}")

    size: int = os.path.getsize(path)
    max_offset: int = max(0, size - _BLOCK_SIZE)

    # Fixed offsets (the 1 GB offset is clamped for smaller DBs).
    raw_offsets: list[int] = [
        0,
        4096,
        65536,
        1048576,
        10485760,
        1073741824,
        size // 4,
        size // 2,
        size - size // 4,
        max(0, size - _BLOCK_SIZE),
    ]

    # Clamp, deduplicate, sort ascending.
    offsets: list[int] = sorted(set(min(o, max_offset) for o in raw_offsets))

    blocks: list[bytes] = []
    with open(path, "rb") as fh:
        for offset in offsets:
            fh.seek(offset)
            raw_block = fh.read(_BLOCK_SIZE)
            # Only the offset-0 block has mutable header bytes zeroed.
            blocks.append(_mask_header_block(raw_block) if offset == 0 else raw_block)

    size_le8: bytes = size.to_bytes(8, byteorder="little")
    composite: bytes = _EMCACHE_VERSION_PREFIX + size_le8 + b"".join(blocks)
    return hashlib.sha256(composite).hexdigest()[:16]


# ---------------------------------------------------------------------------
# file_sha256 — full streaming SHA-256 (used by the cache builder)
# ---------------------------------------------------------------------------


def file_sha256(path: str, chunk: int = 1 << 20) -> str:
    """Compute the SHA-256 of a file by streaming it in chunks.

    Used by the cache *builder* to fingerprint TSV shards and the OBO file.
    Not used at emapper annotation time (too slow for the 22 GB eggnog.db).

    Args:
        path: Absolute path to the file.
        chunk: Read chunk size in bytes (default 1 MiB).

    Returns:
        64-char lowercase hex digest.

    Raises:
        FileNotFoundError: If the file does not exist.
        OSError: On any other I/O error.
    """
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            block = fh.read(chunk)
            if not block:
                break
            h.update(block)
    return h.hexdigest()


# ---------------------------------------------------------------------------
# resolve_obo_sha256 — OBO file identity for the GO-namespace-split gate
# ---------------------------------------------------------------------------


def resolve_obo_sha256(obo_path: Optional[str]) -> Optional[str]:
    """Compute the SHA-256 of the go-basic.obo file content.

    Returns ``None`` when ``obo_path`` is ``None`` or the file does not
    exist.  The hash is over the raw file bytes with no normalisation
    (identical to what ``file_sha256`` would return).  The gate uses this
    to detect OBO file changes that would alter GO namespace-split output.

    Args:
        obo_path: Absolute path to ``go-basic.obo``, or ``None``.

    Returns:
        64-char lowercase SHA-256 hex digest, or ``None``.
    """
    if not obo_path:
        return None
    if not os.path.isfile(obo_path):
        return None
    try:
        return file_sha256(obo_path)
    except OSError:
        return None
