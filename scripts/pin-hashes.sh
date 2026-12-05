#!/usr/bin/env bash
# pin-hashes.sh — regenerate the pinned SHA-256 table in js/integrity.js from
# the local database files.
#
# Run this after rebuilding or re-publishing ANY database file (KMA indexes
# under databases/, CABBAGE snapshots under databases/cabbage/, PointFinder
# under databases/pointfinder/) and deploy
# the updated js/integrity.js together with the new files. Clients refuse any
# downloadable file whose hash is not pinned or does not match — shipping new
# bytes without new pins therefore breaks downloads, by design.
set -euo pipefail
cd "$(dirname "$0")/.."

INDEX_FILES=(
  databases/kma_index_resfinder_2_6_0.comp.b
  databases/kma_index_resfinder_2_6_0.length.b
  databases/kma_index_resfinder_2_6_0.name
  databases/kma_index_resfinder_2_6_0.seq.b
  databases/kma_index_card_4_0_1_homolog.comp.b
  databases/kma_index_card_4_0_1_homolog.length.b
  databases/kma_index_card_4_0_1_homolog.name
  databases/kma_index_card_4_0_1_homolog.seq.b
  databases/VFDB_setA_nt.fas.gz.comp.b
  databases/VFDB_setA_nt.fas.gz.length.b
  databases/VFDB_setA_nt.fas.gz.name
  databases/VFDB_setA_nt.fas.gz.seq.b
)
# The app loads only the association table (and the manifest for its size
# and release); the full genotype/phenotype views are build inputs.
CABBAGE_FILES=(
  databases/cabbage/manifest.json
  databases/cabbage/associations.json.gz
)
# Built by deacon/build.sh --index (not in git: over GitHub's file limit).
HOST_FILES=(
  databases/deacon/panhuman-1.k31w61.b16.pidx
)
# PointFinder: the manifest, and each species' index and catalogue
# (scripts/build-pointfinder.py).
POINTFINDER_FILES=(databases/pointfinder/manifest.json)
for f in databases/pointfinder/*/*; do POINTFINDER_FILES+=("$f"); done

# Certified-flank 3-layer annotator databases (scripts/build-flank-db.py).
FLANK_ANNOT_FILES=(
  databases/flank_annot/manifest.json
  databases/flank_annot/prodigal_meta.bin.gz
  databases/flank_annot/nt_mge.fa.gz
  databases/flank_annot/prot_annot.pdb.gz
  databases/flank_annot/catalog.json.gz
)

row() { printf "  '%s': '%s',\n" "$1" "$(shasum -a 256 "$1" | cut -d' ' -f1)"; }

table_file=$(mktemp)
{
  echo "  // KMA indexes"
  for f in "${INDEX_FILES[@]}"; do row "$f"; done
  echo "  // CABBAGE association table + manifest"
  for f in "${CABBAGE_FILES[@]}"; do row "$f"; done
  echo "  // Deacon human index (deacon/build.sh --index)"
  for f in "${HOST_FILES[@]}"; do row "$f"; done
  echo "  // PointFinder references and catalogues (scripts/build-pointfinder.py)"
  for f in "${POINTFINDER_FILES[@]}"; do row "$f"; done
  echo "  // Certified-flank 3-layer annotator databases (scripts/build-flank-db.py)"
  for f in "${FLANK_ANNOT_FILES[@]}"; do row "$f"; done
} > "$table_file"

# Replace the table between `const PINNED_SHA256 = {` and `};` (newline-free
# -v values are not portable across awks, so the table goes via a temp file).
awk -v tblfile="$table_file" '
  /^const PINNED_SHA256 = \{$/ { print; while ((getline line < tblfile) > 0) print line; close(tblfile); skip=1; next }
  skip && /^\};$/ { skip=0; print; next }
  skip { next }
  { print }
' js/integrity.js > js/integrity.js.tmp && mv js/integrity.js.tmp js/integrity.js
rm -f "$table_file"

echo "Pinned $((${#INDEX_FILES[@]} + ${#CABBAGE_FILES[@]} + ${#HOST_FILES[@]} + ${#POINTFINDER_FILES[@]} + ${#FLANK_ANNOT_FILES[@]})) files in js/integrity.js."
echo "Deploy js/integrity.js together with the new files."
