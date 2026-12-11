#!/bin/bash
# Download the timed human series (about 250 MB) into slides_reproduction/data/human_timed/ and
# record what was fetched. Run from the repository root (or ~/buffa_timed) on a machine with internet;
# this is a download, not computation, so the HPC login node is fine.
set -euo pipefail
out=slides_reproduction/data/human_timed
mkdir -p "$out"
geo=https://ftp.ncbi.nlm.nih.gov/geo
get() {  # url
  local f="$out/$(basename "$1")"
  [[ -s "$f" ]] || curl -fL --retry 3 -o "$f" "$1"
}
matrix() {  # GSE id -> the single series matrix in its matrix/ folder
  local stub="${1:0:${#1}-3}nnn"
  local name
  name=$(curl -fsL "$geo/series/$stub/$1/matrix/" | grep -o "$1[A-Za-z0-9_-]*_series_matrix.txt.gz" | sort -u)
  [[ $(wc -l <<<"$name") -eq 1 ]] || { echo "expected one series matrix for $1, found: $name" >&2; exit 1; }
  get "$geo/series/$stub/$1/matrix/$name"
  [[ "$name" == "$1_series_matrix.txt.gz" ]] || ln -sf "$name" "$out/$1_series_matrix.txt.gz"
}
matrix GSE112660   # epidermis, 20 men x 4 times (+ untimed women, not used)
matrix GSE139300   # dermis, same men and biopsies (+ untimed women, not used)
matrix GSE108539   # skeletal muscle, 10 men x 6 times
get "$geo/series/GSE108nnn/GSE108539/suppl/GSE108539_norm_reads_count.txt.gz"
# The platform family SOFT file is 5.7 GB because it carries every sample run on HG-U219, but the
# probe table comes first: stream it and stop at the end of that table (a few MB).
plat="$out/GPL13667_family.soft.gz"
probe_table() {  # stdin: gzipped SOFT -> stdout: gzipped SOFT up to the end of the platform table
  gzip -dc 2>/dev/null | sed '/^!platform_table_end/q' | gzip
}
has_table() {  # pipefail off so an early grep exit does not count as failure
  set +o pipefail
  gzip -dc "$1" 2>/dev/null | grep -q '^!platform_table_end'
  local status=$?
  set -o pipefail
  return $status
}
if [[ -s "$plat" ]] && has_table "$plat"; then
  if [[ $(wc -c <"$plat") -gt 100000000 ]]; then  # an earlier full or partial download: shrink it
    probe_table <"$plat" >"$plat.part" || true
    has_table "$plat.part" && mv "$plat.part" "$plat"
  fi
else
  curl -fsL "$geo/platforms/GPL13nnn/GPL13667/soft/GPL13667_family.soft.gz" | probe_table >"$plat.part" || true
  has_table "$plat.part" || { echo "platform table incomplete" >&2; exit 1; }
  mv "$plat.part" "$plat"
fi
{
  echo "downloaded: $(date -u +%Y-%m-%dT%H:%MZ) from $geo"
  (cd "$out" && if command -v sha256sum >/dev/null; then sha256sum ./*.gz; else shasum -a 256 ./*.gz; fi)
} > "$out/PROVENANCE.txt"
cat "$out/PROVENANCE.txt"
