#!/bin/bash
# Lung tumour pilot inputs (about 12 MB, plus about 10 MB for the optional array annotation).
# Run from the repository root on a machine with internet (the Mac is fine).
#   GSE194097_Pariollaud.grouped.TPM.all.xlsx  tumour and lung TPM, 32 samples (no counts on GEO)
#   GSE54651_Lun_quant.txt.gz                   Zhang 2014 lung RNA-seq, CT22-CT64 every 6 h (reference)
#   mouse_ensembl_symbols.tsv                   Ensembl BioMart mouse gene id -> symbol (current release)
#   GPL6246.annot.gz                            probe annotation for the Zhang lung arrays (GSE54650,
#                                               every 2 h), used only to cross-check reference phases
set -euo pipefail
out=slides_reproduction/data/lung_tumour
mkdir -p "$out"
get() { [[ -s "$out/$2" ]] || curl -fL --retry 3 -o "$out/$2" "$1/$2"; }
get https://ftp.ncbi.nlm.nih.gov/geo/series/GSE194nnn/GSE194097/suppl GSE194097_Pariollaud.grouped.TPM.all.xlsx
get https://ftp.ncbi.nlm.nih.gov/geo/series/GSE54nnn/GSE54651/suppl GSE54651_Lun_quant.txt.gz
get https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6246/annot GPL6246.annot.gz || echo "array annotation not fetched (optional)" >&2
# Ensembl gene id -> symbol for the Zhang RNA-seq table (indexed by Ensembl id); about 2 MB
if [[ ! -s "$out/mouse_ensembl_symbols.tsv" ]]; then
  q='<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="1" datasetConfigVersion="0.6"><Dataset name="mmusculus_gene_ensembl" interface="default"><Attribute name="ensembl_gene_id"/><Attribute name="external_gene_name"/></Dataset></Query>'
  curl -fsSL --retry 3 -G --data-urlencode "query=$q" https://www.ensembl.org/biomart/martservice -o "$out/mouse_ensembl_symbols.tsv"
  head -2 "$out/mouse_ensembl_symbols.tsv"; wc -l "$out/mouse_ensembl_symbols.tsv"
fi
{
  echo "lung tumour pilot inputs downloaded: $(date -u +%Y-%m-%dT%H:%MZ)"
  (cd "$out" && for f in GSE194097_Pariollaud.grouped.TPM.all.xlsx GSE54651_Lun_quant.txt.gz GPL6246.annot.gz \
      GSE194097_series_matrix.txt.gz GSE54650_series_matrix.txt.gz mouse_ensembl_symbols.tsv; do
     [[ -s "$f" ]] && { if command -v sha256sum >/dev/null; then sha256sum "$f"; else shasum -a 256 "$f"; fi; }; done)
} | tee "$out/PROVENANCE_lung_tumour.txt"
