"""Condensed summary of GEO series matrices and listings (standard library only).

Per series: title, design, platforms, supplementary files, sample count, matrix rows, and for every
characteristics key (and titles/sources) the number of distinct values with examples. Short enough to
read in full; it decides how the loaders parse person, condition and sampling time."""
import collections
import gzip
import re
import sys
from pathlib import Path


def split(line):
    return [c.strip().strip('"') for c in line.rstrip("\n").split("\t")]


def matrix(path):
    series, rows = collections.defaultdict(list), collections.defaultdict(list)
    n_rows, ids, header = 0, [], None
    in_table = False
    with gzip.open(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_table:
                if header is None:
                    header = split(line)[:4]
                else:
                    n_rows += 1
                    if len(ids) < 5:
                        parts = split(line)
                        ids.append(parts[:3])
                continue
            k, *v = split(line)
            if k.startswith("!Series_"):
                series[k].extend(v)
            elif k.startswith("!Sample_"):
                rows[k].append(v)
    print(f"\n=== {path.name}")
    for k in ("!Series_title", "!Series_overall_design", "!Series_platform_id", "!Series_supplementary_file",
              "!Series_relation", "!Series_sample_id"):
        vals = series.get(k, [])
        if k == "!Series_sample_id":
            print(f"sample ids: {len(vals)}")
        else:
            for v in vals:
                print(f"{k[8:]}: {v[:600]}")
    n = len(rows.get("!Sample_geo_accession", [[]])[0])
    print(f"samples: {n}; matrix rows: {n_rows}; header: {header}; first rows: {ids}")
    for k, lists in rows.items():
        if k in ("!Sample_geo_accession", "!Sample_contact_name", "!Sample_contact_email", "!Sample_contact_address",
                 "!Sample_contact_city", "!Sample_contact_zip/postal_code", "!Sample_contact_country",
                 "!Sample_contact_institute", "!Sample_contact_department", "!Sample_contact_laboratory",
                 "!Sample_contact_phone", "!Sample_contact_state", "!Sample_status", "!Sample_submission_date",
                 "!Sample_last_update_date", "!Sample_channel_count", "!Sample_taxid_ch1", "!Sample_organism_ch1",
                 "!Sample_data_row_count"):
            continue
        for j, vals in enumerate(lists):
            if k == "!Sample_characteristics_ch1":
                keys = collections.Counter(v.split(":", 1)[0] for v in vals if v)
                label = f"{k}[{j}] keys={dict(keys)}"
                vv = [v.split(":", 1)[1].strip() if ":" in v else v for v in vals]
            else:
                label = f"{k}[{j}]" if len(lists) > 1 else k
                vv = vals
            c = collections.Counter(vv)
            ex = list(c.items())[:14]
            long = max((len(x) for x in vv), default=0) > 200
            ex = [(x[:200] + ("…" if long else ""), m) for x, m in ex]
            print(f"  {label}: {len(c)} distinct; {ex}")


def listing(path):
    html = path.read_text(errors="replace")
    rows = re.findall(r'href="([^"?/][^"]*)"[^\n]*?\s(\d{4}-\d{2}-\d{2} \d{2}:\d{2})\s+(\S+)', html)
    print(f"--- {path.name}: " + "; ".join(f"{n} ({s})" for n, d, s in rows))


def main(folder):
    folder = Path(folder)
    for p in sorted(folder.glob("*_index.html")):
        listing(p)
    for p in sorted(folder.glob("*series_matrix*.txt.gz")):
        matrix(p)


if __name__ == "__main__":
    main(sys.argv[1])
