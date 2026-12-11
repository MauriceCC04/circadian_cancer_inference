"""Timed human bulk transcriptomes used to test whether reference anchoring transfers across tissues.

All three sets record the clock time of each biopsy, have several biopsies per person, and are public:

* ``epidermis``  GSE112660 (Wu et al. 2018 PNAS). 20 men, forearm punch biopsy at 12:00, 18:00,
  00:00 and 06:00, laser-captured epidermis, Affymetrix HG-U219 (GPL13667). Timed samples are titled
  ``GSS0392_<subject>_M_<hhmm>``; the untimed female samples (``..._F_NA``) are not used.
* ``dermis``     GSE139300 (same 20 men, same biopsies, laser-captured dermis, same platform).
  Epidermis and dermis of one biopsy were collected at the same moment, which makes them a
  same-person, same-time, two-tissue pair: the design of a tumour and its adjacent normal tissue.
* ``muscle``     GSE108539 (Perrin et al. 2018 eLife). 10 men, vastus lateralis every 4 h from
  12:00, RNA-seq normalised counts; samples are titled ``<subject>_S<k>_<hh:mm>``.

Downloads: see ``fetch_data.sh``. Nothing here needs a login.
"""
from __future__ import annotations

from dataclasses import dataclass
import gzip
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1] / "slides_reproduction/data/human_timed"
SKIN_TITLE = re.compile(r"^GSS\d+_(\d+)_M_(\d{1,4})$")
MUSCLE_TITLE = re.compile(r"^(\d+)_S\d+_(\d{1,2}):(\d{2})$")
LOAD_WARNINGS: list[str] = []


@dataclass
class Timed:
    tissue: str
    x: pd.DataFrame          # samples x genes, natural-log expression
    subject: np.ndarray      # str, one per sample
    hour: np.ndarray         # clock time of the biopsy, 0-24
    source: str

    def summary(self):
        per = pd.Series(self.subject).value_counts()
        return dict(tissue=self.tissue, samples=len(self.x), subjects=int(per.size),
                    samples_per_subject=f"{per.min()}-{per.max()}", genes=int(self.x.shape[1]),
                    hours=",".join(str(h) for h in sorted(set(np.round(self.hour, 2)))), source=self.source)


def _open(path):
    path = Path(path)
    return gzip.open(path, "rt", errors="replace") if path.suffix == ".gz" else open(path, errors="replace")


def read_series_matrix(path):
    """Sample metadata (title per GSM) and the value table (probes x GSM) of a GEO series matrix."""
    meta, rows, in_table = {}, [], False
    with _open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_table:
                rows.append(line.split("\t"))
            elif line.startswith("!Sample_title") or line.startswith("!Sample_geo_accession"):
                meta[line.split("\t")[0]] = [v.strip('"') for v in line.split("\t")[1:]]
    titles = dict(zip(meta["!Sample_geo_accession"], meta["!Sample_title"]))
    if not rows:
        return titles, None
    header = [h.strip('"') for h in rows[0]]
    table = pd.DataFrame([r[1:] for r in rows[1:]], index=[r[0].strip('"') for r in rows[1:]], columns=header[1:])
    table = table.apply(pd.to_numeric, errors="coerce")
    return titles, table


def read_platform_symbols(path):
    """Probe -> gene symbol from a GEO platform SOFT/annot file. Multi-gene probes are dropped."""
    rows, in_table, header = [], False, None
    with _open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("!platform_table_begin") or line.startswith("!dataset_table_begin"):
                in_table = True
                continue
            if line.startswith("!platform_table_end") or line.startswith("!dataset_table_end"):
                break
            if in_table:
                if header is None:
                    header = line.split("\t")
                else:
                    rows.append(line.split("\t"))
    if header is None:
        raise ValueError(f"{path}: no platform table found")
    table = pd.DataFrame(rows, columns=header[:len(rows[0])] if rows else header)
    id_col = "ID" if "ID" in table else table.columns[0]
    sym_col = next((c for c in table.columns if c.lower() in ("gene symbol", "gene_symbol", "identifier")), None)
    if sym_col is None:
        raise ValueError(f"{path}: no gene symbol column among {list(table.columns)[:12]}")
    sym = table.set_index(id_col)[sym_col].astype(str).str.strip()
    return sym[(sym != "") & (sym != "nan") & ~sym.str.contains("///")].str.upper()


def collapse_probes(table, symbols):
    """Probes x samples -> genes x samples, keeping the probe with the highest mean per gene."""
    table = table.loc[table.index.intersection(symbols.index)].dropna()
    gene = symbols.loc[table.index]
    best = table.mean(axis=1).groupby(gene).idxmax()
    out = table.loc[best.to_numpy()]
    out.index = best.index
    return out


def _to_ln(values):
    """Series-matrix values are log2 (RMA) on these arrays; refuse anything that looks linear."""
    if np.nanmax(values.to_numpy()) > 30:
        raise ValueError("values look unlogged; expected log2 RMA signal")
    return values * np.log(2)


def read_skin(tissue, matrix, platform):
    titles, table = read_series_matrix(matrix)
    keep = {gsm: SKIN_TITLE.match(t) for gsm, t in titles.items()}
    keep = {gsm: m for gsm, m in keep.items() if m}
    if len(keep) < 60:
        raise ValueError(f"{matrix}: only {len(keep)} timed titles matched {SKIN_TITLE.pattern}; "
                         f"examples: {list(titles.values())[:5]}")
    genes = collapse_probes(table[list(keep)], read_platform_symbols(platform))
    x = _to_ln(genes.T)
    subject = np.array([keep[g].group(1) for g in x.index])
    hour = np.array([int(keep[g].group(2)) // 100 + (int(keep[g].group(2)) % 100) / 60 for g in x.index], float)
    return Timed(tissue, x, subject, hour, f"{Path(matrix).name} + {Path(platform).name}")


def read_muscle(counts, matrix):
    """Normalised RNA-seq counts; columns are matched to titles directly or through their GSM ids."""
    titles, _ = read_series_matrix(matrix)
    table = pd.read_csv(counts, sep="\t", index_col=0)
    table = table.select_dtypes("number")
    names = {}
    for col in table.columns:
        title = titles.get(col, col)
        m = MUSCLE_TITLE.match(str(title).strip())
        if m:
            names[col] = m
    if len(names) < 40:
        raise ValueError(f"{counts}: only {len(names)} columns parsed as <subject>_S<k>_<hh:mm>; "
                         f"columns start {list(table.columns)[:6]}; titles start {list(titles.values())[:4]}")
    table = table[list(names)]
    index = table.index.astype(str).str.upper()
    if index.str.startswith("ENSG").mean() > 0.5:
        raise ValueError("muscle counts are indexed by Ensembl ids; add a symbol map before use")
    table.index = index
    table = table.groupby(level=0).sum()
    x = np.log(table.T + 1.0)
    subject = np.array([names[c].group(1) for c in x.index])
    hour = np.array([int(names[c].group(2)) + int(names[c].group(3)) / 60 for c in x.index], float)
    return Timed("muscle", x, subject, hour, f"{Path(counts).name} + {Path(matrix).name}")


def load_all(data=DATA, skip=()):
    sets = {}
    if "epidermis" not in skip:
        sets["epidermis"] = read_skin("epidermis", data / "GSE112660_series_matrix.txt.gz", data / "GPL13667_family.soft.gz")
    if "dermis" not in skip:
        sets["dermis"] = read_skin("dermis", data / "GSE139300_series_matrix.txt.gz", data / "GPL13667_family.soft.gz")
    if "muscle" not in skip:
        try:
            sets["muscle"] = read_muscle(data / "GSE108539_norm_reads_count.txt.gz", data / "GSE108539_series_matrix.txt.gz")
        except ValueError as err:  # file layout not verified before download: run the skin arms and say why
            print(f"WARNING muscle skipped: {err}", file=sys.stderr)
            LOAD_WARNINGS.append(f"muscle skipped: {err}")
    return sets


def synthetic(seed=7, n_genes=400, n_rhythmic=60, offsets=None, noise=0.25):
    """Three timed 'tissues' sharing gene rhythms up to a tissue phase offset (hours)."""
    rng = np.random.default_rng(seed)
    offsets = offsets or dict(epidermis=0.0, dermis=1.0, muscle=-1.5)
    genes = [f"G{i:03d}" for i in range(n_genes)]
    clock = ["ARNTL", "NPAS2", "CLOCK", "CRY1", "CRY2", "PER1", "PER2", "PER3", "NR1D1", "NR1D2", "DBP", "TEF", "NFIL3"]
    genes[:len(clock)] = clock
    peak = rng.uniform(0, 24, n_genes)
    amp = np.where(np.arange(n_genes) < n_rhythmic, rng.uniform(0.3, 0.8, n_genes), 0.0)
    base = rng.normal(5, 1, n_genes)
    sets = {}
    design = dict(epidermis=(20, [0, 6, 12, 18]), dermis=(20, [0, 6, 12, 18]), muscle=(10, list(range(12, 36, 4))))
    for tissue, (n_sub, times) in design.items():
        subj, hrs, rows = [], [], []
        for s in range(n_sub):
            level = base + rng.normal(0, 0.3, n_genes)
            for t in times:
                h = t % 24
                y = level + amp * np.cos(2 * np.pi * (h - peak - offsets[tissue]) / 24) + rng.normal(0, noise, n_genes)
                subj.append(f"{tissue[:1]}{s}" if tissue == "muscle" else str(100 + s))
                hrs.append(h)
                rows.append(y)
        x = pd.DataFrame(np.array(rows), columns=genes)
        sets[tissue] = Timed(tissue, x, np.array(subj), np.array(hrs, float), "synthetic")
    return sets
