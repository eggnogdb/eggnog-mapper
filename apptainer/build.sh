#!/usr/bin/env bash
# Build the eggnog-mapper Apptainer image.
#
# Usage:
#   ./build.sh [--local] [--out PATH] [--force] [EMAPPER_VERSION] [DIAMOND_VERSION] [MMSEQS_VERSION] [HMMER_VERSION] [PRODIGAL_VERSION]
#
#   --local   Bundle the working directory as-is (includes uncommitted changes).
#             Useful for testing dev builds before committing.
#             Output is named eggnog-mapper-VERSION-dev.sif.
#
#   --out PATH  Override the default output .sif path. By default:
#               - With --local: apptainer/eggnog-mapper-VERSION-dev.sif
#               - Without --local: apptainer/eggnog-mapper-VERSION.sif
#
#   --force   Allow overwriting an existing output file. Without this flag,
#             the script exits with error 3 if the output file already exists.
#
#   Default (no --local): bundle from git HEAD (committed state only).
#             Use this for release images.
#
# EMAPPER_VERSION  defaults to the version in eggnogmapper/version.py.
# DIAMOND_VERSION  defaults to 2.1.24.
# MMSEQS_VERSION   defaults to latest (always resolved at build time).
# HMMER_VERSION    defaults to 3.4.
# PRODIGAL_VERSION defaults to 2.6.3.
#
# Requires: apptainer >= 1.1, git

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(dirname "$SCRIPT_DIR")"

# ── parse flags ──────────────────────────────────────────────────────────────
LOCAL=0
OUT_OVERRIDE=""
FORCE=0
POSITIONAL=()
while [[ $# -gt 0 ]]; do
    case "$1" in
        --local)  LOCAL=1; shift ;;
        --out)    OUT_OVERRIDE="$2"; shift 2 ;;
        --force)  FORCE=1; shift ;;
        *)        POSITIONAL+=("$1"); shift ;;
    esac
done
set -- "${POSITIONAL[@]+"${POSITIONAL[@]}"}"

EMAPPER_VERSION="${1:-$(grep "__VERSION__" "$REPO_ROOT/eggnogmapper/version.py" | cut -d"'" -f2)}"
DIAMOND_VERSION="${2:-2.1.24}"
MMSEQS_VERSION="${3:-19-ab57c}"
HMMER_VERSION="${4:-3.4}"
PRODIGAL_VERSION="${5:-2.6.3}"

# Per-build scratch dir; cleaned on EXIT regardless of outcome.
BUILD_TMP="$(mktemp -d -t emapper-build.XXXXXX)"
trap 'rm -rf "$BUILD_TMP"' EXIT
SRC_ARCHIVE="${BUILD_TMP}/emapper-src.tar.gz"

if [[ "$LOCAL" == "1" ]]; then
    OUT="${SCRIPT_DIR}/eggnog-mapper-${EMAPPER_VERSION}-dev.sif"
    SRC_LABEL="working directory (uncommitted changes included)"
else
    OUT="${SCRIPT_DIR}/eggnog-mapper-${EMAPPER_VERSION}.sif"
    SRC_LABEL="git HEAD: $(git -C "$REPO_ROOT" log -1 --oneline)"
fi

if [[ -n "$OUT_OVERRIDE" ]]; then OUT="$OUT_OVERRIDE"; fi

if [[ -e "$OUT" && "$FORCE" -ne 1 ]]; then
    echo "error: output file exists: $OUT (use --force to overwrite)" >&2
    exit 3
fi

echo "=== eggnog-mapper Apptainer build ==="
echo "  emapper  : ${EMAPPER_VERSION}"
echo "  diamond  : ${DIAMOND_VERSION}"
echo "  mmseqs2  : ${MMSEQS_VERSION}"
echo "  hmmer    : ${HMMER_VERSION}"
echo "  prodigal : ${PRODIGAL_VERSION}"
echo "  source   : ${SRC_LABEL}"
echo "  output   : ${OUT}"

# ── create source archive ────────────────────────────────────────────────────
if [[ "$LOCAL" == "1" ]]; then
    tar -czf "$SRC_ARCHIVE" \
        --exclude='.git' \
        --exclude='__pycache__' \
        --exclude='*.pyc' \
        --exclude='*.pyo' \
        --exclude='build' \
        --exclude='dist' \
        --exclude='*.egg-info' \
        --exclude='apptainer' \
        --exclude='*.sif' \
        --exclude='.v3-venv' \
        --exclude='emappertmp_*' \
        -C "$REPO_ROOT" .
else
    git -C "$REPO_ROOT" archive --format=tar.gz HEAD > "$SRC_ARCHIVE"
fi

echo "  archive : ${SRC_ARCHIVE} ($(du -sh "$SRC_ARCHIVE" | cut -f1))"
echo ""

# ── build ────────────────────────────────────────────────────────────────────
FORCE_ARG=()
[[ "$FORCE" == "1" ]] && FORCE_ARG=(--force)
apptainer build "${FORCE_ARG[@]}" \
    --build-arg EMAPPER_VERSION="${EMAPPER_VERSION}" \
    --build-arg DIAMOND_VERSION="${DIAMOND_VERSION}" \
    --build-arg MMSEQS_VERSION="${MMSEQS_VERSION}" \
    --build-arg HMMER_VERSION="${HMMER_VERSION}" \
    --build-arg PRODIGAL_VERSION="${PRODIGAL_VERSION}" \
    --build-arg SRC_ARCHIVE="${SRC_ARCHIVE}" \
    "${OUT}" \
    "${SCRIPT_DIR}/eggnog-mapper.def"

echo ""
echo "Done: ${OUT}"
echo ""
echo "Test:  apptainer test ${OUT}"
echo "Run:   apptainer run ${OUT} --help"
echo ""
echo "Example with bind mounts:"
echo "  apptainer run \\"
echo "    --bind /path/to/eggnog-data:/data \\"
echo "    --bind \$(pwd):/work \\"
echo "    ${OUT} \\"
echo "    -i /work/query.fa --itype proteins -m diamond \\"
echo "    --data_dir /data -o my_run --output_dir /work --cpu 20"
