#!/bin/bash
# Step 0 of the Bmal1-knockout control: sample metadata and file lists only (small).
# Run from the repository root on a machine with internet (the Mac is fine).
#   GSE135898, GSE135875  Weger et al. 2021 PNAS: liver RNA-seq every 4 h, WT vs Bmal1 KO vs Cry1/2 KO
#                         (ad libitum and night-restricted feeding) and Hlf/Dbp/Tef KO
#   GSE73554              Atger et al. 2015 PNAS: source of the Atger liver reference, checked for
#                         samples shared with Weger
set -euo pipefail
out=slides_reproduction/data/knockout_control
mkdir -p "$out"
for acc in GSE135898 GSE135875 GSE73554; do
  base="https://ftp.ncbi.nlm.nih.gov/geo/series/${acc:0:${#acc}-3}nnn/$acc"
  for sub in matrix suppl; do
    curl -fsL --retry 3 "$base/$sub/" -o "$out/${acc}_${sub}_index.html" || echo "no $sub/ for $acc" >&2
  done
  for f in $(grep -o 'href="[^"]*series_matrix[^"]*"' "$out/${acc}_matrix_index.html" 2>/dev/null | cut -d'"' -f2); do
    [[ -s "$out/$f" ]] || curl -fL --retry 3 -o "$out/$f" "$base/matrix/$f"
  done
done
python3 extensions/lung_tumour_pilot/summarise_geo.py "$out" > "$out/GEO_SUMMARY.txt"
grep -E "^(---|===)|samples:" "$out/GEO_SUMMARY.txt"
echo "summary written to $out/GEO_SUMMARY.txt"
