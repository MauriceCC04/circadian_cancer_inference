#!/bin/bash
# Extra inputs for the muscle pilot (about 17 MB), next to the timed human series from
# ../human_transfer/fetch_data.sh. Run from the repository root (or ~/buffa_timed) on a machine with
# internet; the HPC login node is fine.
#   hgnc_complete_set.txt  HGNC symbols with Ensembl ids (the GEO muscle counts are indexed by Ensembl)
#   CHIRAL.R               official CHIRAL code (naef-lab/CHIRAL, CC BY-NC), pinned to one commit
set -euo pipefail
out=slides_reproduction/data/human_timed
mkdir -p "$out"
commit=1f78a9a60b6d18facfedf5923d43bae9fa79f0b0
[[ -s "$out/hgnc_complete_set.txt" ]] || curl -fL --retry 3 -o "$out/hgnc_complete_set.txt" \
  https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt
[[ -s "$out/CHIRAL.R" ]] || curl -fL --retry 3 -o "$out/CHIRAL.R" \
  "https://raw.githubusercontent.com/naef-lab/CHIRAL/$commit/Pkg/CHIRAL/R/CHIRAL.R"
{
  echo "muscle pilot extras downloaded: $(date -u +%Y-%m-%dT%H:%MZ); CHIRAL commit $commit"
  (cd "$out" && if command -v sha256sum >/dev/null; then sha256sum hgnc_complete_set.txt CHIRAL.R; else shasum -a 256 hgnc_complete_set.txt CHIRAL.R; fi)
} > "$out/PROVENANCE_muscle_pilot.txt"
cat "$out/PROVENANCE_muscle_pilot.txt"
