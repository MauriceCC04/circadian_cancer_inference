"""Loaders for the human blood time courses (parsed by characteristic name, never by position:
11 GSE39445 samples have their fields shifted by one column).

Each study -> methods.Study with natural-log expression per gene (probes collapsed to the probe with
the highest mean), person id, clock time of the draw, condition, and for GSE39445 the melatonin-based
circadian phase. ``python loaders.py --check`` prints what was parsed, for review before any run.
"""
from __future__ import annotations

import argparse
import gzip
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import methods as M  # noqa: E402
import human_data as hd  # noqa: E402  (on sys.path via methods)

DATA = HERE.parents[1] / "slides_reproduction/data/blood"
PLATFORMS = {"GSE39445": "GPL15331", "GSE48113": "GPL15331", "GSE56931": "GPL10379"}
SYMBOL_COLUMNS = ("gene_symbol", "gene symbol", "genesymbol", "symbol", "gene_assignment", "identifier")


def characteristics(gsm):
    out = {}
    for v in hd.LAST_CHARACTERISTICS.get(gsm, []):
        if ":" in v:
            k, val = v.split(":", 1)
            out.setdefault(k.strip().lower(), val.strip())
    return out


def platform_symbols(path):
    """Probe -> upper-case symbol from a GEO platform SOFT file; the symbol column is found by name."""
    rows, header, in_table = [], None, False
    with gzip.open(path, "rt", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("!platform_table_begin"):
                in_table = True
                continue
            if line.startswith("!platform_table_end"):
                break
            if in_table:
                if header is None:
                    header = line.split("\t")
                else:
                    rows.append(line.split("\t"))
    if header is None:
        raise ValueError(f"{path}: no platform table")
    table = pd.DataFrame([r + [""] * (len(header) - len(r)) for r in rows], columns=header)
    lower = {c.lower(): c for c in table.columns}
    col = next((lower[c] for c in SYMBOL_COLUMNS if c in lower), None)
    if col is None:
        raise ValueError(f"{path}: no symbol column among {list(table.columns)}")
    sym = table.set_index(table.columns[0])[col].astype(str).str.strip()
    if col.lower() == "gene_assignment":  # Affymetrix: 'NM_x // SYMBOL // desc ...'
        sym = sym.str.split("//").str[1].fillna("").str.strip()
    sym = sym[(sym != "") & (sym.str.lower() != "nan") & (sym != "---") & ~sym.str.contains("///|,|;", regex=True)]
    return sym.str.upper(), col


def expression(matrix_path, platform_path):
    titles, table = hd.read_series_matrix(matrix_path)
    chars = {gsm: characteristics(gsm) for gsm in titles}
    sym, col = platform_symbols(platform_path)
    table.index = table.index.astype(str)
    sym.index = sym.index.astype(str)
    probes = table.index.intersection(sym.index)
    t = table.loc[probes]
    # missing values: drop probes missing in > 5% of samples, then samples missing > 5% of what is left
    t = t.loc[t.isna().mean(axis=1) <= 0.05]
    keep = t.isna().mean(axis=0) <= 0.05
    t = t.loc[:, keep]
    gene = sym.loc[t.index]
    best = t.mean(axis=1).groupby(gene).idxmax()
    g = t.loc[best.to_numpy()]
    g.index = best.index
    values = g.T  # samples x genes
    if np.nanmax(values.to_numpy()) > 30:
        raise ValueError(f"{matrix_path.name}: values look unlogged")
    values = values * np.log(2)  # log2 -> natural log
    values = values.fillna(values.mean())  # the few remaining gaps
    note = dict(platform_symbol_column=col, probes_matched=int(len(probes)), samples_dropped=int((~keep).sum()),
                genes=int(values.shape[1]))
    return titles, chars, values, note


MISSING = ("", "na", "nan", "none")


def _clock(v):
    """Clock hour of a draw; NaN when GEO records no time ('NA'), an error for anything unparseable."""
    if str(v).strip().lower() in MISSING:
        return np.nan
    if re.fullmatch(r"\s*\d{1,2}\.\d+\s*", str(v)):  # decimal hours such as '7.5'
        return float(v) % 24
    h = hd.parse_clock(v)
    if h is None:
        raise ValueError(f"unparsed clock time {v!r}")
    return h


def _study(name, x, rows, note, extra):
    """Build the Study, dropping samples with no recorded draw time (listed in the note, never imputed)."""
    meta = pd.DataFrame(rows).set_index("gsm")
    timed = np.isfinite(meta.hour.to_numpy(float))
    note = dict(note, untimed_dropped=list(meta.index[~timed]))
    meta, x = meta.loc[timed], x.loc[timed]
    return M.Study(name, x, meta.subject.to_numpy(), meta.hour.to_numpy(float), meta.condition.to_numpy(),
                   dict(note, **{k: meta[k].to_numpy() for k in extra}))


def load_gse39445(data=DATA):
    titles, chars, x, note = expression(data / "GSE39445_series_matrix.txt.gz", data / "GPL15331_family.soft.gz")
    rows = []
    for gsm in x.index:
        m = re.match(r"(?:Subject_)?(\w+?)_(SE|SR)_T(\d+)$", titles[gsm])  # 11 titles lack the prefix
        c = chars[gsm]
        phase = c.get("circadianphase", "")
        rows.append(dict(gsm=gsm, subject=m.group(1), condition="control" if m.group(2) == "SE" else "sleep_restriction",
                         hour=_clock(c["timesampletaken"]), circadian_phase=float(phase) if phase not in ("", "NA") else np.nan,
                         hours_awake=float(c.get("hoursawake", "nan"))))
    return _study("GSE39445", x, rows, note, ("circadian_phase", "hours_awake"))


def load_gse48113(data=DATA):
    titles, chars, x, note = expression(data / "GSE48113_series_matrix.txt.gz", data / "GPL15331_family.soft.gz")
    rows = []
    for gsm in x.index:
        c = chars[gsm]
        inphase = c["sleep timing"].lower().startswith("in phase")
        rows.append(dict(gsm=gsm, subject=c["subject"], condition="control" if inphase else "forced_desynchrony",
                         hour=_clock(c["time sample taken"]), day=int(c["day sample was taken in protocol"])))
    return _study("GSE48113", x, rows, note, ("day",))


def load_gse56931(data=DATA):
    titles, chars, x, note = expression(data / "GSE56931_series_matrix.txt.gz", data / "GPL10379_family.soft.gz")
    rows = []
    for gsm in x.index:
        c = chars[gsm]
        group = c["biological group"].lower()
        hour = np.nan if str(c.get("hour", "")).strip().lower() in MISSING else float(c["hour"]) % 24
        rows.append(dict(gsm=gsm, subject=c["patient"], hour=hour, day=int(c["day"]),
                         condition={"baseline": "control"}.get(group, group.replace(" ", "_"))))
    return _study("GSE56931", x, rows, note, ("day",))


def common_genes(*studies):
    genes = sorted(set.intersection(*(set(s.x.columns) for s in studies)))
    return [M.Study(s.name, s.x[genes], s.subject, s.hour, s.condition, s.meta) for s in studies]


def pilot(data=DATA):
    """Development = GSE39445 controls, transfer = GSE48113 controls, reference = GSE56931 baseline.
    Genes restricted to those on both platforms."""
    a, b, c = load_gse39445(data), load_gse48113(data), load_gse56931(data)
    dev = a.subset(a.condition == "control")
    dev.meta = {k: (v[a.condition == "control"] if isinstance(v, np.ndarray) else v) for k, v in a.meta.items()}
    dev, tx, ref = common_genes(dev, b.subset(b.condition == "control"), c.subset(c.condition == "control"))
    files = [data / f for f in ("GSE39445_series_matrix.txt.gz", "GSE48113_series_matrix.txt.gz",
                                "GSE56931_series_matrix.txt.gz", "GPL15331_family.soft.gz", "GPL10379_family.soft.gz")]
    return dev, tx, ref, files


def check(data=DATA):
    for loader in (load_gse39445, load_gse48113, load_gse56931):
        s = loader(data)
        print(f"\n=== {s.name}: {s.x.shape[0]} samples x {s.x.shape[1]} genes; note {{"
              + ", ".join(f"{k}: {v}" for k, v in s.meta.items() if not isinstance(v, np.ndarray)) + "}")
        df = pd.DataFrame(dict(subject=s.subject, condition=s.condition, hour=s.hour))
        print(df.groupby("condition").agg(samples=("hour", "size"), people=("subject", "nunique")).to_string())
        ctrl = df[df.condition == "control"]
        print("control samples per person:", ctrl.groupby("subject").size().describe()[["min", "50%", "max"]].to_dict())
        print("control hours (rounded) counts:", (ctrl.hour.round().astype(int) % 24).value_counts().sort_index().to_dict())
        span = ctrl.groupby("subject").hour.apply(lambda h: len(np.unique(np.round(h / 2))))
        print("distinct 2-h bins per person (control):", span.describe()[["min", "50%", "max"]].to_dict())
        clock = [g for g in sorted(M.HELD_OUT_CLOCK) if g in s.x.columns]
        print(f"clock genes present ({len(clock)}):", clock)
        v = s.x.to_numpy()
        print("expression (ln) quantiles 1/50/99%:", np.round(np.quantile(v, [0.01, 0.5, 0.99]), 2).tolist())
        if "circadian_phase" in s.meta:
            cp = s.meta["circadian_phase"]
            ok = np.isfinite(cp) & (s.condition == "control")
            diff = M.wrap_h(s.hour[ok] - cp[ok])
            print(f"clock time minus melatonin phase (control): median {np.median(diff):.2f} h, "
                  f"IQR {np.quantile(diff, 0.25):.2f} to {np.quantile(diff, 0.75):.2f}; missing phase {int((~np.isfinite(cp)).sum())}")
    dev, tx, ref, _ = pilot(data)
    print(f"\npilot: dev {dev.x.shape}, transfer {tx.x.shape}, reference {ref.x.shape} (common genes)")
    r = M.Reference.fit(ref)
    print("reference top 15 by R^2:", [(g, round(r.r2[g], 2)) for g in r.top(15)])
    print("reference clock genes R^2:", {g: round(r.r2[g], 2) for g in sorted(M.HELD_OUT_CLOCK) if g in r.r2.index})


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--data", type=Path, default=DATA)
    a = ap.parse_args()
    check(a.data)
