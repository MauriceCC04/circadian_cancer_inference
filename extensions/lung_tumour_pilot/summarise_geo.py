"""Summarise GEO series matrices and file listings fetched by fetch_geo_metadata.sh (standard library only)."""
import gzip
import re
import sys
from pathlib import Path

KEYS = ("!Sample_geo_accession", "!Sample_title", "!Sample_source_name_ch1", "!Sample_characteristics_ch1",
        "!Sample_description", "!Sample_platform_id", "!Sample_instrument_model", "!Sample_library_strategy",
        "!Sample_supplementary_file_1", "!Sample_relation")


def split(line):
    return [c.strip().strip('"') for c in line.rstrip("\n").split("\t")]


def matrix(path):
    series, samples, n_rows, first = {}, {}, 0, None
    in_table = False
    with gzip.open(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            if line.startswith("!series_matrix_table_end"):
                in_table = False
                continue
            if in_table:
                if first is None:
                    first = split(line)[:6]
                else:
                    n_rows += 1
                continue
            if line.startswith("!Series_"):
                k, *v = split(line)
                series.setdefault(k, []).extend(v)
            elif line.startswith(KEYS):
                k, *v = split(line)
                samples.setdefault(k, []).append(v)
    print(f"\n=== {path.name}")
    for k in ("!Series_title", "!Series_summary", "!Series_overall_design", "!Series_platform_id",
              "!Series_supplementary_file", "!Series_relation"):
        for v in series.get(k, []):
            print(f"{k[8:]}: {v}")
    acc = samples.get("!Sample_geo_accession", [[]])[0]
    print(f"samples: {len(acc)}; expression rows in matrix: {n_rows}; header: {first}")
    cols = [k for k in KEYS if k in samples]
    for i in range(len(acc)):
        parts = []
        for k in cols:
            for row in samples[k]:
                if i < len(row) and row[i]:
                    parts.append(row[i])
        print("  " + " | ".join(parts))


def listing(path):
    html = path.read_text(errors="replace")
    rows = re.findall(r'href="([^"?/][^"]*)"[^\n]*?\s(\d{4}-\d{2}-\d{2} \d{2}:\d{2})\s+(\S+)', html)
    print(f"\n--- {path.name}")
    for name, date, size in rows:
        print(f"  {name}  {size}  {date}")


def main(folder):
    folder = Path(folder)
    for p in sorted(folder.glob("*_index.html")):
        listing(p)
    for p in sorted(folder.glob("*series_matrix*.txt.gz")):
        matrix(p)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "slides_reproduction/data/lung_tumour")
