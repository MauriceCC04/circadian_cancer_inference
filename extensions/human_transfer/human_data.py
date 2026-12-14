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
MUSCLE_TITLE = re.compile(r"^(?:(Exon|Intron)_)?(\d+)_S\d+_(\d{1,2})[.:](\d{2})$")  # Exon_15_S1_12.00 or 15_S1_12:00
LOAD_WARNINGS: list[str] = []
CHARACTERISTICS: list[list[str]] = []
LAST_CHARACTERISTICS: dict[str, list[str]] = {}  # per GSM, from the last series matrix read
MALE_TITLE = re.compile(r"^GSS\d+_(\d+)[ _]M_(.+)$")  # dermis titles use a space: GSS2207_1007 M_600
TIME_FIELD = re.compile(r"(time|clock|hour|collection)", re.I)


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
            elif line.startswith(("!Sample_characteristics", "!Sample_source_name", "!Sample_description")):
                CHARACTERISTICS.append([v.strip('"') for v in line.split("\t")[1:]])
    titles = dict(zip(meta["!Sample_geo_accession"], meta["!Sample_title"]))
    LAST_CHARACTERISTICS.clear()
    for i, gsm in enumerate(meta["!Sample_geo_accession"]):
        LAST_CHARACTERISTICS[gsm] = [row[i] for row in CHARACTERISTICS if i < len(row) and row[i]]
    CHARACTERISTICS.clear()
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


def parse_clock(token):
    """Clock hour from '1200', '600', '0', '12', '12:00', '6am', '12 PM', '6:00 pm'; None if unparseable."""
    t = str(token).strip().lower().replace(".", "")
    m = re.fullmatch(r"(\d{1,2})(?::(\d{2}))?\s*(am|pm)", t)
    if m:
        h = int(m.group(1)) % 12 + (12 if m.group(3) == "pm" else 0)
        return h + int(m.group(2) or 0) / 60
    m = re.fullmatch(r"(\d{1,2}):(\d{2})(?::\d{2})?", t)
    if m and int(m.group(1)) <= 24:
        return int(m.group(1)) % 24 + int(m.group(2)) / 60
    m = re.fullmatch(r"\d{1,4}", t)
    if m:
        v = int(t)
        if len(t) <= 2 and v <= 24:
            return float(v % 24)
        if v % 100 < 60 and v // 100 <= 24:
            return (v // 100) % 24 + (v % 100) / 60
    return None


def _skin_time(title, chars):
    m = MALE_TITLE.match(title)
    if not m:
        return None
    hour = parse_clock(m.group(2))
    if hour is None:
        for c in chars:
            key, _, value = c.partition(":")
            if TIME_FIELD.search(key):
                hour = parse_clock(value)
                if hour is not None:
                    break
    return None if hour is None else (m.group(1), hour)


def read_skin(tissue, matrix, platform):
    """Timed samples are the men's (titles GSS<batch>_<subject>_M_<time>); the women's are untimed."""
    titles, table = read_series_matrix(matrix)
    chars = dict(LAST_CHARACTERISTICS)
    keep = {gsm: _skin_time(t, chars.get(gsm, [])) for gsm, t in titles.items()}
    keep = {gsm: v for gsm, v in keep.items() if v}
    if len(keep) < 60:
        male = [(g, t, chars.get(g, [])) for g, t in titles.items() if "_F_" not in t][:25]
        raise ValueError(f"{matrix}: only {len(keep)} timed samples parsed. Non-female titles and their "
                         f"characteristics: {male}. Some female titles: {[t for t in titles.values() if '_F_' in t][:3]}")
    genes = collapse_probes(table[list(keep)], read_platform_symbols(platform))
    x = _to_ln(genes.T)
    subject = np.array([keep[g][0] for g in x.index])
    hour = np.array([keep[g][1] for g in x.index], float)
    return Timed(tissue, x, subject, hour, f"{Path(matrix).name} + {Path(platform).name}")


def read_symbol_map(path):
    """Ensembl gene id (no version) -> HGNC symbol, from HGNC's ``hgnc_complete_set.txt``."""
    table = pd.read_csv(path, sep="\t", usecols=["symbol", "ensembl_gene_id"], dtype=str).dropna()
    table = table.drop_duplicates("ensembl_gene_id")
    renamed = {"BMAL1": "ARNTL", "BMAL2": "ARNTL2"}  # HGNC renamed these in 2022; the repo uses the old names
    return {e: renamed.get(s, s) for e, s in zip(table.ensembl_gene_id.str.upper(), table.symbol.str.upper())}


def _looks_logged(table):
    v = table.to_numpy(float)
    return bool(np.nanmin(v) < 0 or np.nanmax(v) <= 30)


def _muscle_to_ln(table):
    """The GEO "norm_reads_count" table is already log2 (negative values; it matches CHIRAL's example,
    edgeR log2 CPM). Convert log2 to ln; only genuinely linear counts get ln(x + 1)."""
    if _looks_logged(table):
        LOAD_WARNINGS.append("muscle: values are already log2 (negatives present); converted to ln, not re-logged")
        return table * np.log(2)
    return np.log(table + 1.0)


def read_muscle(counts, matrix, symbol_map=None):
    """Normalised RNA-seq counts. The GEO table holds Exon_ and Intron_ columns per sample
    (``Intron_15_S1_12.00``); exon counts are used when present, as mRNA abundance. Rows are
    Ensembl ids; ``symbol_map`` (``read_symbol_map``) turns them into symbols, and unmapped ids are
    dropped."""
    titles, _ = read_series_matrix(matrix)
    table = pd.read_csv(counts, sep="\t", index_col=0)
    table = table.select_dtypes("number")
    parsed = {}
    for col in table.columns:
        m = MUSCLE_TITLE.match(str(titles.get(col, col)).strip())
        if m:
            parsed[col] = m
    kinds = {m.group(1) for m in parsed.values()}
    use = "Exon" if "Exon" in kinds else (None if None in kinds else "Intron")
    names = {c: m for c, m in parsed.items() if m.group(1) == use}
    if len(names) < 40:
        raise ValueError(f"{counts}: only {len(names)} columns parsed; columns start {list(table.columns)[:8]}; "
                         f"titles start {list(titles.values())[:4]}")
    if use == "Intron":
        LOAD_WARNINGS.append("muscle: only intron counts found; using them (pre-mRNA, not mRNA)")
    table = table[list(names)]
    index = table.index.astype(str).str.upper()
    if index.str.startswith("ENSG").mean() > 0.5:
        if symbol_map is None:
            raise ValueError("muscle counts are indexed by Ensembl ids; run fetch_data.sh for hgnc_complete_set.txt")
        mapped = pd.Series(index.str.replace(r"\.\d+$", "", regex=True)).map(symbol_map).to_numpy()
        keep = pd.notna(mapped)
        LOAD_WARNINGS.append(f"muscle: {int(keep.sum())} of {len(keep)} Ensembl ids mapped to HGNC symbols")
        table, index = table[keep], pd.Index(mapped[keep].astype(str))
    table.index = index
    table = table.groupby(level=0).sum() if not _looks_logged(table) else table.groupby(level=0).mean()
    x = _muscle_to_ln(table).T
    subject = np.array([names[c].group(2) for c in x.index])
    hour = np.array([int(names[c].group(3)) % 24 + int(names[c].group(4)) / 60 for c in x.index], float)
    return Timed("muscle", x, subject, hour, f"{Path(counts).name} ({use or 'unprefixed'} columns) + {Path(matrix).name}")


def match_subjects(a: Timed, b: Timed, n_genes=500):
    """Which subject of ``a`` is each subject of ``b``? Epidermis and dermis are the same 20 men but
    GEO numbers them differently (101-120 vs 1001-1020). Person-specific expression (for example
    deletion polymorphisms such as GSTM1) is shared by two tissues of one person, so correlate
    subject-mean profiles on the genes that vary most between subjects in both tissues."""
    genes = sorted(set(a.x.columns) & set(b.x.columns))

    def subject_means(t):
        m = t.x[genes].groupby(t.subject).mean()
        return m - m.mean()

    ma, mb = subject_means(a), subject_means(b)
    between = (ma.var() / a.x[genes].var()).rank() + (mb.var() / b.x[genes].var()).rank()
    top = between.sort_values(ascending=False).index[:n_genes]
    za = (ma[top] - ma[top].mean()) / ma[top].std()
    zb = (mb[top] - mb[top].mean()) / mb[top].std()
    corr = pd.DataFrame(np.corrcoef(zb.to_numpy(), za.to_numpy())[:len(zb), len(zb):], index=zb.index, columns=za.index)
    best = corr.idxmax(axis=1)
    ordered = np.sort(corr.to_numpy(), axis=1)
    margin = pd.Series(ordered[:, -1] - ordered[:, -2], index=corr.index)
    return best, corr.max(axis=1), margin


def load_all(data=DATA, skip=()):
    sets = _load_each(data, skip)
    if "epidermis" in sets and "dermis" in sets:
        best, r, margin = match_subjects(sets["epidermis"], sets["dermis"])
        offset_rule = {s: str(int(s) - 900) for s in best.index if s.isdigit()}
        agree = float(np.mean([best[s] == offset_rule.get(s) for s in best.index]))
        note = (f"dermis-epidermis subject match: one-to-one={best.is_unique}, agreement with id-900 rule={agree:.2f}, "
                f"median best r={r.median():.2f}, min margin={margin.min():.2f}; map={best.to_dict()}")
        print(note, file=sys.stderr, flush=True)
        LOAD_WARNINGS.append(note)
        if best.is_unique and margin.min() > 0.1:
            d = sets["dermis"]
            d.subject = np.array([best[s] for s in d.subject])
            d.source += " (subjects renamed to epidermis ids by expression match)"
        else:
            LOAD_WARNINGS.append("dermis subjects NOT matched to epidermis: pairs and leave-subject-out across skin are off")
    return sets


def _load_each(data=DATA, skip=()):
    """Every dataset that loads; one that fails is skipped with its reason in LOAD_WARNINGS."""
    plat = data / "GPL13667_family.soft.gz"
    loaders = dict(
        epidermis=lambda: read_skin("epidermis", data / "GSE112660_series_matrix.txt.gz", plat),
        dermis=lambda: read_skin("dermis", data / "GSE139300_series_matrix.txt.gz", plat),
        muscle=lambda: read_muscle(data / "GSE108539_norm_reads_count.txt.gz", data / "GSE108539_series_matrix.txt.gz",
                                   read_symbol_map(data / "hgnc_complete_set.txt") if (data / "hgnc_complete_set.txt").exists() else None))
    sets = {}
    for name, load in loaders.items():
        if name in skip:
            continue
        try:
            sets[name] = load()
        except ValueError as err:  # layouts were not all visible before download: run the rest and say why
            print(f"WARNING {name} skipped: {err}", file=sys.stderr, flush=True)
            LOAD_WARNINGS.append(f"{name} skipped: {err}")
    if not sets:
        raise SystemExit("no dataset could be loaded; see warnings above")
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
    person = {s: rng.normal(0, 0.3, n_genes) for s in range(20)}  # skin donors: shared by epidermis and dermis
    for tissue, (n_sub, times) in design.items():
        subj, hrs, rows = [], [], []
        for s in range(n_sub):
            level = base + (rng.normal(0, 0.3, n_genes) if tissue == "muscle" else person[s] + rng.normal(0, 0.05, n_genes))
            for t in times:
                h = t % 24
                y = level + amp * np.cos(2 * np.pi * (h - peak - offsets[tissue]) / 24) + rng.normal(0, noise, n_genes)
                subj.append(f"{tissue[:1]}{s}" if tissue == "muscle" else str(100 + s))
                hrs.append(h)
                rows.append(y)
        x = pd.DataFrame(np.array(rows), columns=genes)
        sets[tissue] = Timed(tissue, x, np.array(subj), np.array(hrs, float), "synthetic")
    return sets
