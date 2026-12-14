#!/bin/bash
# Step 0 of the lung tumour pilot: sample metadata and file lists only (tens of MB, mostly the Zhang
# array matrix). Run from the repository root on a machine with internet (the Mac or the HPC login
# node). Nothing large is downloaded; the summary decides which expression files the pilot needs.
#   GSE194097  Pariollaud et al. 2022: Kras lung tumours and remaining lung, ZT9/ZT21, 12:12LD vs chronic jetlag
#   GSE54651   Zhang et al. 2014: mouse tissue atlas, RNA-seq (lung included), constant darkness
#   GSE54650   Zhang et al. 2014: same atlas, Affymetrix arrays every 2 h for 48 h
set -euo pipefail
out=slides_reproduction/data/lung_tumour
mkdir -p "$out"
for acc in GSE194097 GSE54651 GSE54650; do
  base="https://ftp.ncbi.nlm.nih.gov/geo/series/${acc:0:${#acc}-3}nnn/$acc"
  for sub in matrix suppl; do
    curl -fsL --retry 3 "$base/$sub/" -o "$out/${acc}_${sub}_index.html" || echo "no $sub/ for $acc" >&2
  done
  for f in $(grep -o 'href="[^"]*series_matrix[^"]*"' "$out/${acc}_matrix_index.html" 2>/dev/null | cut -d'"' -f2); do
    [[ -s "$out/$f" ]] || curl -fL --retry 3 -o "$out/$f" "$base/matrix/$f"
  done
done
python3 extensions/lung_tumour_pilot/summarise_geo.py "$out" | tee "$out/GEO_SUMMARY.txt"
echo "summary written to $out/GEO_SUMMARY.txt"
