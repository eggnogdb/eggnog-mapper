#!/usr/bin/env bash
# DEPRECATED (v3.0.1): not used by the annotation cache gate; kept as an ad-hoc user helper only.
# build-eggnog-db-identity.sh — Write a SHA-256 sidecar for an eggnog DB file.
#
# Usage:
#   ./build-eggnog-db-identity.sh /path/to/eggnog.db
#
# Output:
#   /path/to/eggnog.db.sha256  — 64-char hex SHA-256, one line, no filename.
#
# Exit codes:
#   0  success
#   1  bad arguments or unreadable input file
#
# Called by:
#   scripts/release-db.sh   — before uploading the release artefacts.
#   Developer workflow      — after a local rebuild of eggnog.db.

set -euo pipefail

if [[ $# -ne 1 ]]; then
    echo "Usage: $0 /path/to/eggnog.db" >&2
    exit 1
fi

DB_PATH="$1"
SIDECAR="${DB_PATH}.sha256"

if [[ ! -f "${DB_PATH}" ]]; then
    echo "Error: file not found or not readable: ${DB_PATH}" >&2
    exit 1
fi

if [[ ! -r "${DB_PATH}" ]]; then
    echo "Error: file not readable: ${DB_PATH}" >&2
    exit 1
fi

echo "Computing SHA-256 for ${DB_PATH} …" >&2

# sha256sum streams the file — safe on multi-GB DBs.
# Output format: "<64-char-hex>  <filename>"
# We extract only the hex so the sidecar is a bare 64-char hex + newline.
sha256sum "${DB_PATH}" | awk '{print $1}' > "${SIDECAR}"

echo "Written: ${SIDECAR}" >&2
