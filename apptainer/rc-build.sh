#!/usr/bin/env bash
# Dry-run script for building the Apptainer RC image.
#
# This script documents the exact command that will be used to build the
# release-candidate container. It includes pre-checks to ensure the build
# can proceed.
#
# USAGE: source this script or run it directly (it will not execute the
# actual build, only document the command and pre-checks).

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(dirname "$SCRIPT_DIR")"

echo "=== RC Apptainer build dry-run ==="
echo ""

# ── Pre-checks ───────────────────────────────────────────────────────────────
echo "Pre-checks:"
echo ""

# Check branch
CURRENT_BRANCH="$(git -C "$REPO_ROOT" rev-parse --abbrev-ref HEAD)"
if [[ "$CURRENT_BRANCH" != "feat/annotation-cache" ]]; then
    echo "  ERROR: Current branch is '$CURRENT_BRANCH', expected 'feat/annotation-cache'" >&2
    exit 1
fi
echo "  ✓ Branch: $CURRENT_BRANCH"

# Check for uncommitted changes
if ! git -C "$REPO_ROOT" diff-index --quiet HEAD --; then
    echo "  ERROR: Uncommitted changes in working tree" >&2
    exit 1
fi
echo "  ✓ No uncommitted changes"

# Check HEAD commit
HEAD_COMMIT="$(git -C "$REPO_ROOT" log -1 --format=%H)"
HEAD_SHORT="$(git -C "$REPO_ROOT" log -1 --format=%h)"
HEAD_MSG="$(git -C "$REPO_ROOT" log -1 --format=%s)"
echo "  ✓ HEAD commit: $HEAD_SHORT — $HEAD_MSG"

# Check output directory exists
OUTPUT_DIR="/tmp/claude-5101/s/543846215669/scratchpad/sif"
if [[ ! -d "$OUTPUT_DIR" ]]; then
    echo "  ERROR: Output directory does not exist: $OUTPUT_DIR" >&2
    exit 1
fi
echo "  ✓ Output directory: $OUTPUT_DIR"

# Check output file doesn't already exist (unless we're using --force)
RC_OUTPUT="$OUTPUT_DIR/eggnog-mapper-3.0.1-rc.sif"
if [[ -f "$RC_OUTPUT" ]]; then
    echo "  ⚠ RC output file already exists: $RC_OUTPUT"
    echo "    (The build will fail unless you use --force, or delete it manually)"
fi

echo ""

# ── Build command ────────────────────────────────────────────────────────────
echo "RC build command:"
echo ""
BUILD_CMD=("$SCRIPT_DIR/build.sh" \
    --out "$RC_OUTPUT" \
    3.0.1 \
    2.1.24 \
    19-ab57c \
    3.4 \
    2.6.3)

echo "  ${BUILD_CMD[@]}"
echo ""

echo "NOTES:"
echo "  - This is a dry-run; the build will NOT execute."
echo "  - To perform the actual build, run:"
echo ""
echo "    ${BUILD_CMD[*]}"
echo ""
echo "  - To allow overwriting an existing RC file, add --force:"
echo ""
echo "    ${BUILD_CMD[0]} --force ${BUILD_CMD[@]:1}"
echo ""
echo "  - After build completes, smoke test with:"
echo ""
echo "    $SCRIPT_DIR/smoke-test.sh $RC_OUTPUT"
echo ""
