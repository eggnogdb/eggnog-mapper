#!/usr/bin/env bash
# Build the --selftest bundle: same data and fixtures as an existing bundle, with
# golden outputs from the emapper given. Fails if any annotation changes (columns
# present in both formats, except annotation_confidence, whose encoding can change).
# Usage: build_selftest_bundle.sh OLD_BUNDLE_DIR OUT.tar.gz EMAPPER_COMMAND...
set -euo pipefail
OLD=$(realpath "$1"); OUT=$(realpath -m "$2"); shift 2
[[ ! -e "$OUT" ]] || { echo "ERROR: $OUT exists" >&2; exit 1; }
W=$(mktemp -d "$(dirname "$OUT")/selftest.XXXXXX"); mkdir "$W/golden" "$W/run"
cp -r "$OLD/data" "$OLD/fixtures" "$W/"
for c in proteins:proteins.faa CDS:cds.fna genome:genome.fna metagenome:metagenome.fna; do
  t=${c%%:*}; x=(); [[ $t != genome ]] || x=(--genepred search)
  [[ $t != metagenome ]] || x=(--genepred prodigal)
  "$@" -i "$W/fixtures/${c#*:}" --itype "$t" -m diamond --data_dir "$W/data" \
    --output_dir "$W/run" -o "$t" --cpu 1 --override "${x[@]}" > "$W/run/$t.log" 2>&1
  grep -v '^##' "$W/run/$t.emapper.annotations" > "$W/golden/$t.annotations"
  python3 - "$OLD/golden/$t.annotations" "$W/golden/$t.annotations" <<'P'
import sys
def read(path):
    rows = [l.rstrip("\n").split("\t") for l in open(path) if not l.startswith("##")]
    return rows[0], {r[1]: dict(zip(rows[0], r)) for r in rows[1:]}  # by seed
(ho, old), (hn, new) = map(read, sys.argv[1:])
common = [c for c in ho if c in hn and c != "annotation_confidence"]
if "metagenome" in sys.argv[1]:  # the gene predictor sets gene names and limits
    common = [c for c in common if c not in ("#query", "evalue", "score")]
bad = set(old) ^ set(new) or [(q, c) for q in old for c in common if old[q][c] != new[q][c]]
if bad:
    sys.exit(f"ERROR: annotations changed: {bad}")
print(f"{sys.argv[2].split('/')[-1]}: {len(new)} rows, {len(common)} columns unchanged")
P
done
tar --sort=name --owner=0 --group=0 --numeric-owner --mtime=2026-01-01 -cf - -C "$OLD" data fixtures -C "$W" golden | gzip -n > "$OUT"
sha256sum "$OUT"
