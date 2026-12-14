#!/bin/bash
# Step 0 of the blood benchmark: series matrices (they carry the processed array values) and file
# listings for the four human blood time-course studies. Run from the repository root on a machine
# with internet (the Mac or the HPC login node). Writes GEO_SUMMARY.txt, which fixes the loaders.
#   GSE39445  Moller-Levet et al. 2013: sleep restriction vs control, every 3 h, Agilent
#   GSE48113  Archer et al. 2014: forced desynchrony, every 4 h, Agilent
#   GSE56931  Arnardottir et al. 2014: sleep deprivation, every 4 h, Affymetrix custom
#   GSE113883 Braun et al. 2018: constant routine, every 2 h for 28 h, RNA-seq
set -euo pipefail
out=slides_reproduction/data/blood
mkdir -p "$out"
for acc in GSE39445 GSE48113 GSE56931 GSE113883; do
  base="https://ftp.ncbi.nlm.nih.gov/geo/series/${acc:0:${#acc}-3}nnn/$acc"
  for sub in matrix suppl; do
    curl -fsL --retry 3 "$base/$sub/" -o "$out/${acc}_${sub}_index.html" || echo "no $sub/ for $acc" >&2
  done
  for f in $(grep -o 'href="[^"]*series_matrix[^"]*"' "$out/${acc}_matrix_index.html" 2>/dev/null | cut -d'"' -f2); do
    [[ -s "$out/$f" ]] || curl -fL --retry 3 -o "$out/$f" "$base/matrix/$f"
  done
done
python3 extensions/blood_benchmark/summarise_blood.py "$out" | tee "$out/GEO_SUMMARY.txt"
ls -la "$out"
shasum -a 256 "$out"/*series_matrix* | tee "$out/SHA256SUMS"
