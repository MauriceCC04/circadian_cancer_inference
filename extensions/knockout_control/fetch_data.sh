#!/bin/bash
# Knockout control inputs: raw counts from Weger et al. 2021 (about 4 MB). Run from the repository root.
set -euo pipefail
out=slides_reproduction/data/knockout_control
mkdir -p "$out"
get() { [[ -s "$out/$2" ]] || curl -fL --retry 3 -o "$out/$2" "$1/$2"; }
get https://ftp.ncbi.nlm.nih.gov/geo/series/GSE135nnn/GSE135898/suppl GSE135898_counts_v4.txt.gz
get https://ftp.ncbi.nlm.nih.gov/geo/series/GSE135nnn/GSE135875/suppl GSE135875_countData_tripleKO.txt.gz
{
  echo "knockout control inputs downloaded: $(date -u +%Y-%m-%dT%H:%MZ)"
  (cd "$out" && for f in GSE135898_counts_v4.txt.gz GSE135875_countData_tripleKO.txt.gz \
      GSE135898_series_matrix.txt.gz GSE135875_series_matrix.txt.gz GSE73554_series_matrix.txt.gz; do
     [[ -s "$f" ]] || continue; if command -v sha256sum >/dev/null; then sha256sum "$f"; else shasum -a 256 "$f"; fi; done)
} | tee "$out/PROVENANCE_knockout_control.txt"
