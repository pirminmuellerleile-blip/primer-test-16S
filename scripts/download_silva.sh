#!/usr/bin/env bash
# Downloads SILVA 144 SSU Ref (not NR99) + its full metadata into data/silva/
# and verifies the MD5 checksums. ~2.5 GB, needed once for step 4.
# Run from the project folder:  bash scripts/download_silva.sh
set -euo pipefail
BASE="https://ftp.arb-silva.de/release_144/Exports"
FILES=(
  "SILVA_144_SSURef_tax_silva_trunc.fasta.gz"
  "full_metadata/SILVA_144_SSURef.full_metadata.gz"
)
mkdir -p data/silva
cd data/silva
for f in "${FILES[@]}"; do
  name="$(basename "$f")"
  echo "== $name"
  curl -fL -C - -o "$name" "$BASE/$f"          # -C - resumes an interrupted download
  curl -fsSL -o "$name.md5" "$BASE/$f.md5"
  expected="$(awk '{print $1}' "$name.md5")"
  if command -v md5sum >/dev/null; then actual="$(md5sum "$name" | awk '{print $1}')"
  else actual="$(md5 -q "$name")"; fi
  if [[ "$expected" != "$actual" ]]; then
    echo "MD5 MISMATCH for $name (expected $expected, got $actual): delete it and run again." >&2; exit 1
  fi
  echo "   MD5 ok"
done
echo "SILVA ready in data/silva/"
