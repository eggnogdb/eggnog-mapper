"""Load the computed-seeds list into a memory-bounded uint64 bitset.

The ``--computed-seeds`` file declares the universe of seed ids for which
the engine was run (``rows_with_annotation + computed_no_annotation``).
The builder needs three things from it:

  1. Membership checks on every emitted row (``add_row``), to assert the
     row's seed_id was declared.
  2. The set of ids that were declared but NEVER emitted — written to the
     ``cache_no_annot`` table at ``finalize``.
  3. A SHA-256 of the exact bytes consumed, for provenance in ``meta``.

All three are satisfied by a single streaming pass over the file.

Memory budget
-------------
For the production ceiling of ~59.4 M seed ids a ``uint64`` bitset costs
``ceil(max_id / 64) * 8`` bytes ≈ 7.5 MB — well inside the 100 MB cap and
an order of magnitude smaller than a Python ``set[int]`` of the same ids
(which would run past 2 GB).  We build the bitset in a plain
``array.array('Q')`` so no third-party dependency is required.

Thread safety
-------------
``PlainBitset`` is single-threaded; the builder calls ``add``/``remove``
on the main thread only.
"""

from __future__ import annotations

import array
import hashlib
from pathlib import Path
from typing import Iterator, Protocol


class BitsetLike(Protocol):
    """Minimal interface the builder relies on from the backing bitset.

    Defined as a ``Protocol`` so a future swap (e.g. pyroaring if ever
    added as an optional runtime dep) is a drop-in replacement without
    touching ``PlainWriter`` or the builder entry points.
    """

    def __contains__(self, seed_id: int, /) -> bool:
        ...

    def __iter__(self) -> Iterator[int]:
        ...

    def cardinality(self) -> int:
        ...

    def remove(self, seed_id: int, /) -> None:
        ...


# Default max-id hint = eggNOG v7 protein count ceiling (slightly above the
# dmnd sequence count).  Safe upper bound; the bitset grows on demand if a
# larger id is added.
_DEFAULT_MAX_ID_HINT: int = 60_000_000


class PlainBitset:
    """Dense uint64-word bitset backed by ``array.array('Q')``.

    One bit per candidate seed id; the id is the bit index.  Memory is
    ``ceil((max_id + 1) / 64) * 8`` bytes plus the fixed ``array.array``
    header, so ~7.5 MB covers the production universe (ids 0..59_389_144).

    Chosen over a hand-rolled delta-varint BLOB or pyroaring because:

    * stdlib-only (no new runtime dependency),
    * O(1) ``__contains__``, ``add``, ``remove``,
    * iteration is a linear scan of non-zero words with branchless
      low-bit extraction — fast enough for the ~4 M residual writes at
      ``finalize`` time.

    Attributes:
        (none public; use the ``BitsetLike`` protocol methods)
    """

    __slots__ = ("_words", "_max_id", "_count")

    def __init__(self, max_id_hint: int = _DEFAULT_MAX_ID_HINT) -> None:
        """Preallocate a dense bitset sized for ``max_id_hint`` ids.

        Args:
            max_id_hint: Expected highest seed id.  The bitset reserves
                ``ceil((max_id_hint + 1) / 64)`` 64-bit words.  Larger ids
                added later still work: the array grows transparently.

        Raises:
            ValueError: If ``max_id_hint`` is negative.
        """
        if max_id_hint < 0:
            raise ValueError(f"max_id_hint must be non-negative, got {max_id_hint}")
        n_words = (max_id_hint + 64) // 64  # one word of slack beyond max_id
        self._words: array.array = array.array("Q", (0,) * n_words)
        self._max_id: int = max_id_hint
        self._count: int = 0

    def add(self, seed_id: int) -> None:
        """Set the bit for ``seed_id``; idempotent and counter-safe.

        Grows the underlying array when ``seed_id`` exceeds the preallocated
        capacity.

        Args:
            seed_id: Non-negative integer id.

        Raises:
            ValueError: If ``seed_id`` is negative.
        """
        if seed_id < 0:
            raise ValueError(f"negative seed id {seed_id}")
        word_idx, bit = divmod(seed_id, 64)
        if word_idx >= len(self._words):
            # Grow with zero words to just-past word_idx.
            self._words.extend(
                array.array("Q", (0,) * (word_idx + 1 - len(self._words)))
            )
        mask = 1 << bit
        if not (self._words[word_idx] & mask):
            self._words[word_idx] |= mask
            self._count += 1
            if seed_id > self._max_id:
                self._max_id = seed_id

    def __contains__(self, seed_id: int) -> bool:
        """Return ``True`` iff ``seed_id`` is set."""
        if seed_id < 0:
            return False
        word_idx, bit = divmod(seed_id, 64)
        if word_idx >= len(self._words):
            return False
        return bool(self._words[word_idx] & (1 << bit))

    def remove(self, seed_id: int) -> None:
        """Clear the bit for ``seed_id``; no-op when the bit is not set.

        Args:
            seed_id: Non-negative integer id.
        """
        if seed_id < 0:
            return
        word_idx, bit = divmod(seed_id, 64)
        if word_idx >= len(self._words):
            return
        mask = 1 << bit
        if self._words[word_idx] & mask:
            self._words[word_idx] &= ~mask & 0xFFFFFFFFFFFFFFFF
            self._count -= 1

    def cardinality(self) -> int:
        """Return the number of currently set bits."""
        return self._count

    def __len__(self) -> int:
        """``len(bitset)`` == ``cardinality()``."""
        return self._count

    def __iter__(self) -> Iterator[int]:
        """Yield set ids in ascending order using low-bit extraction.

        The inner loop walks ``w &= w - 1`` which clears the least-
        significant set bit on each step — one CPU instruction per yield
        on most x86-64 hardware.
        """
        for wi, word in enumerate(self._words):
            if word == 0:
                continue
            base = wi * 64
            w = word
            while w:
                low = w & -w
                yield base + low.bit_length() - 1
                w &= w - 1


# ---------------------------------------------------------------------------
# File loader
# ---------------------------------------------------------------------------


# Default read chunk (1 MiB).  Streaming SHA-256 over 1 MiB chunks keeps
# the hash cost ~memcpy-bound and bounds the parser's residual-line buffer
# to at most one chunk's worth of trailing bytes.
_READ_CHUNK_BYTES: int = 1 << 20


def _parse_digit_line(raw: bytes, file_offset: int) -> int:
    """Convert a stripped digit-only ``bytes`` into an ``int``.

    Args:
        raw: The line bytes with surrounding whitespace already stripped.
             Must consist solely of ASCII digits (``bytes.isdigit()``).
        file_offset: Byte offset of the first character of this line in the
            source file, reported in the raised ``ValueError`` for debugging.

    Returns:
        Parsed integer.

    Raises:
        ValueError: If ``raw`` is empty or contains any non-digit byte.
    """
    if not raw or not raw.isdigit():
        raise ValueError(
            f"invalid computed-seeds line at byte offset {file_offset}: "
            f"expected decimal digits, got {raw!r}"
        )
    return int(raw)


def load_computed_seeds(
    path: Path,
    *,
    max_id_hint: int = _DEFAULT_MAX_ID_HINT,
    chunk_bytes: int = _READ_CHUNK_BYTES,
) -> tuple[BitsetLike, str, int]:
    """Stream-parse the computed-seeds file into a bitset + SHA-256.

    One pass:
      * reads ``chunk_bytes`` at a time,
      * feeds each chunk into ``hashlib.sha256``,
      * splits on ``b"\\n"`` and converts each non-empty line to an
        integer, setting the bit in the returned bitset.

    Blank lines (including the optional trailing newline at EOF) are
    silently skipped; any non-blank, non-digit line aborts the build
    with a ``ValueError`` carrying the offending byte offset.

    Args:
        path: Filesystem path to the computed-seeds list.
        max_id_hint: Pre-allocated bitset capacity (see :class:`PlainBitset`).
        chunk_bytes: Read chunk size; also bounds the SHA-256 feed size.

    Returns:
        Tuple ``(bitset, sha256_hex, count)`` where

        * ``bitset`` is a populated :class:`PlainBitset` (``BitsetLike``),
        * ``sha256_hex`` is the lowercase 64-char hex digest of the
          **raw file bytes** (same bytes as a one-shot ``sha256sum``),
        * ``count == bitset.cardinality()`` is the number of distinct ids.

    Raises:
        FileNotFoundError: If ``path`` does not exist.
        ValueError: On any non-digit, non-blank line.
    """
    hasher = hashlib.sha256()
    bitset = PlainBitset(max_id_hint=max_id_hint)

    # Carry-over partial-line buffer for cross-chunk line boundaries.
    tail: bytes = b""
    # Byte offset at the start of ``tail``; incremented as we consume lines.
    tail_offset: int = 0

    with open(path, "rb") as fh:
        while True:
            chunk = fh.read(chunk_bytes)
            if not chunk:
                break
            hasher.update(chunk)
            data = tail + chunk
            # Split on '\n' keeping line boundaries; last element may be
            # a partial line that must carry to the next chunk.
            lines = data.split(b"\n")
            tail = lines.pop()  # may be b"" if chunk ends on '\n'
            # Offset of the first line in this ``data`` buffer is tail_offset.
            cursor = tail_offset
            for line in lines:
                line_len = len(line)
                # Strip inline comments (e.g. "12345  # note") and then
                # whitespace.  A line whose first non-whitespace byte is '#'
                # becomes empty after the split and is treated as blank.
                stripped = line.split(b"#", 1)[0].strip()
                if stripped:
                    bitset.add(_parse_digit_line(stripped, cursor))
                cursor += line_len + 1  # +1 for the consumed '\n'
            tail_offset = cursor

    # EOF: handle the final (newline-less) line if any.
    stripped = tail.split(b"#", 1)[0].strip()
    if stripped:
        bitset.add(_parse_digit_line(stripped, tail_offset))

    return bitset, hasher.hexdigest(), bitset.cardinality()
