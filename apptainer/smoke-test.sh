#!/usr/bin/env bash
# Smoke test for eggnog-mapper Apptainer image.
#
# Usage:
#   ./smoke-test.sh <path-to-sif>
#
# Tests:
#   1. Run the %test block from the def file
#   2. Cached toy run with reference data bound read-only
#   3. Cache-off toy run with same input
#   4. Byte-identical diff between cached and uncached annotations
#   5. Small real search with diamond (toy FASTA)
#
# Exit: 0 on success, non-zero on first failure

set -euo pipefail

if [[ $# -ne 1 ]]; then
    echo "usage: $0 <path-to-sif>" >&2
    exit 1
fi

SIF="$1"

if [[ ! -f "$SIF" ]]; then
    echo "error: SIF file not found: $SIF" >&2
    exit 1
fi

CACHEFINAL="/tmp/claude-5101/s/543846215669/scratchpad/cachefinal"
if [[ ! -d "$CACHEFINAL" ]]; then
    echo "error: reference data directory not found: $CACHEFINAL" >&2
    exit 1
fi

# Temp directories for test artifacts
TMPDIR_TEST="$(mktemp -d -t smoke-test.XXXXXX)"
trap 'rm -rf "$TMPDIR_TEST"' EXIT

echo "=== eggnog-mapper smoke test ==="
echo "  SIF: $SIF"
echo "  Reference data: $CACHEFINAL"
echo ""

# ── Test 1: %test block ──────────────────────────────────────────────────────
echo "Test 1: Running %test block from def file..."
if ! apptainer test "$SIF"; then
    echo "FAIL: %test block failed" >&2
    exit 1
fi
echo "PASS: %test block"
echo ""

# ── Test 2: Cached toy run ───────────────────────────────────────────────────
echo "Test 2: Cached toy run with reference data bound read-only..."
if ! apptainer exec \
    --bind "$CACHEFINAL:/data:ro" \
    "$SIF" \
    emapper.py -m no_search \
        --annotate_hits_table /data/hits.tsv \
        --data_dir /data/farm \
        --cpu 2 \
        -o smoke_cached \
        --output_dir "$TMPDIR_TEST/cached" \
        --override \
        --temp_dir "$TMPDIR_TEST/cached-tmp"; then
    echo "FAIL: Cached run failed" >&2
    exit 1
fi
echo "PASS: Cached toy run"
echo ""

# ── Test 3: Cache-off toy run ────────────────────────────────────────────────
echo "Test 3: Cache-off toy run with same input..."
if ! apptainer exec \
    --bind "$CACHEFINAL:/data:ro" \
    "$SIF" \
    emapper.py -m no_search \
        --annotate_hits_table /data/hits.tsv \
        --data_dir /data/farm \
        --cpu 2 \
        -o smoke_uncached \
        --output_dir "$TMPDIR_TEST/uncached" \
        --override \
        --temp_dir "$TMPDIR_TEST/uncached-tmp" \
        --no_annotation_cache; then
    echo "FAIL: Cache-off run failed" >&2
    exit 1
fi
echo "PASS: Cache-off toy run"
echo ""

# ── Test 4: Byte-identical diff ──────────────────────────────────────────────
echo "Test 4: Verifying byte-identical annotations between cached and uncached..."
CACHED_ANNOT="$TMPDIR_TEST/cached/smoke_cached.emapper.annotations"
UNCACHED_ANNOT="$TMPDIR_TEST/uncached/smoke_uncached.emapper.annotations"

if [[ ! -f "$CACHED_ANNOT" ]]; then
    echo "FAIL: Cached annotations file not found: $CACHED_ANNOT" >&2
    exit 1
fi
if [[ ! -f "$UNCACHED_ANNOT" ]]; then
    echo "FAIL: Uncached annotations file not found: $UNCACHED_ANNOT" >&2
    exit 1
fi

if ! diff "$CACHED_ANNOT" "$UNCACHED_ANNOT" > /dev/null; then
    echo "FAIL: Cached and uncached annotations differ" >&2
    echo "  Cached:   $CACHED_ANNOT"
    echo "  Uncached: $UNCACHED_ANNOT"
    exit 1
fi
echo "PASS: Byte-identical annotations"
echo ""

# ── Test 5: Small real search with diamond ───────────────────────────────────
echo "Test 5: Small real search with diamond..."
# Create a tiny FASTA with just a few queries
cat > "$TMPDIR_TEST/tiny.fa" <<'EOF'
>query1
MVLSEGEWQVTNVGDILVKNPELGAEFIAKIQKECTINQQWRFRPDQIHFVHS
>query2
MNIFEMLRIDEGLRLKIYKDTEGYYTIGIGHLLTKSPSLNAAKSELDKAIGRN
EOF

if ! apptainer exec \
    --bind "$CACHEFINAL:/data:ro" \
    --bind "$TMPDIR_TEST:/work" \
    "$SIF" \
    emapper.py -m diamond \
        -i /work/tiny.fa \
        --itype proteins \
        --data_dir /data/farm \
        --cpu 2 \
        -o tiny_search \
        --output_dir /work/diamond_out \
        --override \
        --temp_dir /work/diamond-tmp; then
    echo "FAIL: Diamond search failed" >&2
    exit 1
fi

DIAMOND_ANNOT="/tmp/claude-5101/s/543846215669/scratchpad/tiny_search.emapper.annotations"
if apptainer exec \
    --bind "$TMPDIR_TEST:/work" \
    "$SIF" \
    test -f /work/diamond_out/tiny_search.emapper.annotations; then
    # Check that the annotations file is not empty
    SIZE=$(apptainer exec --bind "$TMPDIR_TEST:/work" "$SIF" stat -c%s /work/diamond_out/tiny_search.emapper.annotations)
    if [[ $SIZE -gt 0 ]]; then
        echo "PASS: Diamond search produced non-empty annotations ($SIZE bytes)"
    else
        echo "FAIL: Diamond search produced empty annotations" >&2
        exit 1
    fi
else
    echo "FAIL: Diamond annotations file not found" >&2
    exit 1
fi
echo ""

# ── All tests passed ─────────────────────────────────────────────────────────
echo "=== All smoke tests passed ==="
exit 0
