#!/usr/bin/env bash
# Platform annotations for probe -> gene symbol, and the GSE113883 RNA-seq TPM table (later transfer set).
set -euo pipefail
DEST="${1:-slides_reproduction/data/blood}"
mkdir -p "$DEST"
get() { [ -s "$DEST/$2" ] || curl -fsSL --retry 4 -o "$DEST/$2" "$1"; }
get https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL15nnn/GPL15331/soft/GPL15331_family.soft.gz GPL15331_family.soft.gz
get https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL10nnn/GPL10379/soft/GPL10379_family.soft.gz GPL10379_family.soft.gz
get https://ftp.ncbi.nlm.nih.gov/geo/series/GSE113nnn/GSE113883/suppl/GSE113883_TPM_processed_data.txt.gz GSE113883_TPM_processed_data.txt.gz
( cd "$DEST" && for f in GPL15331_family.soft.gz GPL10379_family.soft.gz GSE113883_TPM_processed_data.txt.gz; do
    gzip -t "$f" && shasum -a 256 "$f"; done ) | tee -a "$DEST/SHA256SUMS"
ls -l "$DEST"
