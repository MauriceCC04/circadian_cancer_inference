"""Timed training, independent single-sample blood prediction (proposal 1). Design and stop rule: INDEPENDENT.md.

Training uses every timed control draw of the training donors. Each target draw is then predicted on its own:
every deployment step (probe choice, gap filling, centring, scaling, features) uses only the sample itself and
quantities frozen on the training donors or on the independent reference study. Nothing is estimated from the
target cohort. A structural check scores every target draw alone, with its whole cohort and with daytime draws
only; any difference disqualifies the arm.

Splits: 5 donor folds within GSE39445 controls (same folds as blood_v1), and GSE39445 -> GSE48113 controls
(primary external test) and GSE39445 -> GSE113883 (secondary, RNA-seq). Endpoints: clock time of the draw and
time since dim-light melatonin onset (DLMO), scored separately; supervised arms are fitted to the endpoint scored.

python extensions/blood_benchmark/independent.py run --source synthetic --out /tmp/bb_indep
python extensions/blood_benchmark/independent.py run --source geo --out extensions/blood_benchmark/results/independent_v1
python extensions/blood_benchmark/independent.py null --source geo --arm harmonic_ridge --start 0 --count 50 --out ...
python extensions/blood_benchmark/independent.py nullsummary --out ...
"""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
import re
import shutil
import subprocess
import sys
import tempfile
import time
from dataclasses import dataclass, field
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import methods as M  # noqa: E402
import run_blood as R  # noqa: E402
import single as S  # noqa: E402

DATA = HERE.parents[1] / "slides_reproduction/data/blood"
TM_DIR = HERE / "external/TimeMachine"           # cloned by fetch_timemachine.sh (not committed)
TM_COMMIT = "122d095d147557e20842cca55eb454d42b589375"
TM_GENES = ["SERTAD1", "ZNF101", "PHF21A", "STMN3", "GNG2", "IL1B", "IL13RA1", "NR1D1", "IRS2", "FKBP5", "ID3",
            "UBE2B", "ZNF438", "CLEC4E", "ITGA6", "DDIT4", "DUSP1", "STEAP4", "GHRL", "NR1D2", "NELL2", "AK5",
            "FOSL2", "DHRS13", "MPPE1", "CYB561", "CAMKK1", "PER1", "AVIL", "SMAP2", "CDC42EP2", "NUDT5", "EPHX2",
            "MKNK2", "SFXN2", "SESN2", "PRRG4"]  # cycling_list.RData at TM_COMMIT, in its order
TM_ALPHAS = (0.01, 0.03, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 1.0)
RIDGE_LAMBDAS = np.logspace(0, 6, 25)
ENDPOINTS = ("clock", "dlmo")
PRIMARY = "GSE48113"
ARMS = ("schedule_only", "slides", "frozen_ref", "harmonic_ridge", "timemachine")
INFO_ARMS = ("tm_zscore", "tm_ratio_paper", "ridge_tm37z")
CONTROL_ARM = "frozen_ref_cohort"   # structural-check positive control only (single_v1's target-cohort centring)
SIMPLE = ("frozen_ref", "harmonic_ridge")
ELABORATE = "timemachine"
PHASE_ARMS = {"slides", "frozen_ref", CONTROL_ARM}   # unsupervised phase, calibrated on training labels
STRUCT_TOL_H = 1e-3
DAY = (8.0, 20.0)  # daytime-only subset for the structural check: clock hour in [8, 20)


# ----------------------------------------------------------------------------- data
@dataclass
class Units:
    """Draws of one study: expression is filled in per split by frozen preprocessing (see Probes)."""
    name: str
    sample: np.ndarray
    donor: np.ndarray
    clock: np.ndarray
    dlmo: np.ndarray           # hours since DLMO, NaN where unmeasured
    x: pd.DataFrame | None = None

    def subset(self, mask):
        mask = np.asarray(mask)
        return Units(self.name, self.sample[mask], self.donor[mask], self.clock[mask], self.dlmo[mask],
                     None if self.x is None else self.x.loc[mask])

    def label(self, endpoint):
        return self.clock if endpoint == "clock" else self.dlmo

    def with_x(self, x):
        return Units(self.name, self.sample, self.donor, self.clock, self.dlmo, x)


@dataclass
class Probes:
    """Deposited per-probe values (log2) of one array study, probes x samples, and probe -> symbol."""
    table: pd.DataFrame
    symbol: pd.Series


@dataclass
class GeneTable:
    """Per-sample gene values from a different platform (natural log), samples x genes."""
    table: pd.DataFrame


@dataclass
class Preprocess:
    """Probe choice and gap fills learned on training draws only; applied to each sample on its own.
    Replaces the cohort-level steps of loaders.expression (probe choice by cohort mean, gap fill by cohort mean,
    missingness filters on the target cohort)."""
    probe: pd.Series            # gene -> chosen probe
    fill: pd.Series             # gene -> training mean (natural log)

    @classmethod
    def fit(cls, probes: Probes, train_samples, max_missing=0.05):
        t = probes.table.loc[probes.table.index.intersection(probes.symbol.index), list(train_samples)]
        t = t.loc[t.isna().mean(axis=1) <= max_missing]
        gene = probes.symbol.loc[t.index]
        best = t.mean(axis=1).groupby(gene).idxmax()
        fill = t.loc[best.to_numpy()].mean(axis=1) * np.log(2)
        fill.index = best.index
        return cls(best, fill)

    @property
    def genes(self):
        return list(self.probe.index)

    def apply(self, source, samples):
        if isinstance(source, Probes):
            v = source.table.reindex(self.probe.to_numpy())[list(samples)].T * np.log(2)
            v.columns = self.genes
        else:  # other platform: genes it lacks get the frozen training value
            v = source.table.reindex(index=list(samples), columns=self.genes)
        v = v.fillna(self.fill)
        v.index = range(len(v))
        return v.astype(float)


@dataclass
class Data:
    dev: Units
    dev_source: object
    targets: dict                     # name -> (Units, source)
    ref: M.Reference
    files: list = field(default_factory=list)
    notes: dict = field(default_factory=dict)
    primary: str = PRIMARY


def load_tm_meta(path):
    m = pd.read_csv(path, sep="\t")
    return m.set_index("samp")


def load_geo(data=DATA, tm_meta=None, with_113883=True):
    """GSE39445 / GSE48113 controls (the eligible units of blood_v1 and single_v1), GSE56931 reference,
    GSE113883 TPM; DLMO-relative times from TimeMachine's metadata table (CPhrs), joined by sample id."""
    import human_data as hd
    import loaders as L
    tm = load_tm_meta(tm_meta or HERE / "external/timemachine_meta.tsv")
    notes, files = {}, []

    def array(study, matrix, platform, loader):
        s = loader(data)
        ctrl = s.condition == "control"
        _, table = hd.read_series_matrix(data / matrix)
        sym, _ = L.platform_symbols(data / platform)
        if np.nanmax(table.to_numpy(float)) > 30:
            raise ValueError(f"{matrix}: values look unlogged")
        table.index = table.index.astype(str)
        sym.index = sym.index.astype(str)
        gsm = np.asarray(s.x.index[ctrl])
        dl = tm.reindex(gsm)
        notes[study] = dict(control_samples=int(ctrl.sum()), donors=int(len(set(s.subject[ctrl]))),
                            dlmo_available=int(dl.CPhrs.notna().sum()),
                            clock_vs_timemachine_localtime_max_h=float(np.nanmax(np.abs(M.wrap_h(
                                s.hour[ctrl] - dl.LocalTime.to_numpy(float)))) if dl.LocalTime.notna().any() else np.nan))
        files.extend([data / matrix, data / platform])
        return (Units(study, gsm, np.asarray(s.subject[ctrl]).astype(str), s.hour[ctrl].astype(float),
                      dl.CPhrs.to_numpy(float)), Probes(table, sym))

    dev, dev_src = array("GSE39445", "GSE39445_series_matrix.txt.gz", "GPL15331_family.soft.gz", L.load_gse39445)
    tx, tx_src = array("GSE48113", "GSE48113_series_matrix.txt.gz", "GPL15331_family.soft.gz", L.load_gse48113)
    targets = {"GSE48113": (tx, tx_src)}
    ref_study = L.load_gse56931(data)
    ref = M.Reference.fit(ref_study.subset(ref_study.condition == "control"))
    files.extend([data / "GSE56931_series_matrix.txt.gz", data / "GPL10379_family.soft.gz"])
    tpm = data / "GSE113883_TPM_processed_data.txt.gz"
    if with_113883 and tpm.exists():
        u, src, note = load_gse113883(tpm, tm)
        targets["GSE113883"] = (u, src)
        notes["GSE113883"] = note
        files.append(tpm)
    else:
        notes["GSE113883"] = f"not loaded ({tpm.name} {'missing' if not tpm.exists() else 'skipped'})"
    return Data(dev, dev_src, targets, ref, sorted(set(files)), notes)


def load_gse113883(path, tm):
    """TPM per sample -> natural log of (TPM + 1); log2(TPM + 1) is the scale TimeMachine used. Sample ids are
    the TPM column names; donor, clock time and DLMO come from TimeMachine's metadata (study V3)."""
    raw = pd.read_csv(path, sep="\t", index_col=0)
    names = {"genename", "genesymbol", "symbol", "gene", "name", "externalgenename", "hgncsymbol"}
    sym_col = next((c for c in raw.columns if re.sub(r"[^a-z]", "", str(c).lower()) in names), None)
    if sym_col is not None:
        raw = raw.set_index(sym_col)
    raw = raw.select_dtypes("number")
    raw.index = raw.index.astype(str).str.upper()
    # the deposited file names rows 'SYMBOL__ENSG...'; keep the symbol (fixed after independent_v1, where these
    # rows matched no gene, so every arm saw only frozen training fills on GSE113883)
    raw.index = raw.index.str.split("__").str[0]
    if raw.index.str.startswith("ENSG").mean() > 0.5:
        raise ValueError(f"{path.name}: Ensembl ids only; a frozen symbol map is needed")
    raw = raw.groupby(level=0).max()  # duplicate symbols: keep the larger value (per sample, no cohort step)
    v3 = tm[tm.study == "V3"]
    # TimeMachine's ids went through R's read.table; match after removing punctuation and R's 'X' before digits
    norm = lambda c: re.sub(r"x(?=\d)", "", re.sub(r"[^0-9a-z]", "", str(c).lower()))  # noqa: E731
    key = {norm(c): c for c in v3.index}
    cols = [c for c in raw.columns if norm(c) in key]
    ln = np.log1p(raw[cols].T.astype(float))
    m = v3.loc[[key[norm(c)] for c in cols]]
    u = Units("GSE113883", np.asarray(cols), m.ID.astype(str).to_numpy(), m.LocalTime.to_numpy(float) % 24,
              m.CPhrs.to_numpy(float))
    note = dict(tpm_columns=int(raw.shape[1]), matched_to_timemachine=len(cols), donors=int(len(set(u.donor))),
                genes=int(raw.shape[0]), timemachine_genes_present=int(sum(g in raw.index for g in TM_GENES)))
    return u, GeneTable(ln), note


def load_synthetic(seed=7):
    """Synthetic studies through the same pipeline: genes are 'probes' mapped 1:1, DLMO = clock - 21 h."""
    st = M.synthetic(seed=seed)

    def conv(s, name):
        smp = np.array([f"{name}_{i}" for i in range(len(s.subject))])
        table = (s.x.T / np.log(2)).copy()
        table.columns = smp
        sym = pd.Series(table.index, index=table.index)
        return (Units(name, smp, np.asarray(s.subject).astype(str), s.hour.astype(float), (s.hour - 21.0) % 24),
                Probes(table, sym))

    dev, dsrc = conv(st["dev"], "dev")
    tx, tsrc = conv(st["transfer"], "transfer")
    ref = M.Reference.fit(st["reference"])
    return Data(dev, dsrc, {"transfer": (tx, tsrc)}, ref, [], {"source": "synthetic"}, primary="transfer")


# ----------------------------------------------------------------------------- models
def circ_err(pred, truth):
    return np.abs(M.wrap_h(np.asarray(pred, float) - np.asarray(truth, float)))


def donor_mae(err, donor):
    return float(pd.Series(err).groupby(np.asarray(donor)).mean().mean())


def split_seed(cfg, split_index):
    """Seed of the donor-level inner folds used for tuning inside one outer split."""
    return int(np.random.SeedSequence([cfg["seed"], 17, split_index]).generate_state(1)[0])


def inner_foldid(donor, k, seed):
    folds = R.folds_by_person(donor, k, seed)
    out = np.zeros(len(donor), int)
    for i, f in enumerate(folds):
        out[np.isin(donor, list(f))] = i + 1
    return out


class Model:
    diag: dict

    def predict(self, x: pd.DataFrame) -> np.ndarray:
        raise NotImplementedError

    def predict_batches(self, x, batches):
        out = np.full(len(x), np.nan)
        for b in pd.unique(batches):
            m = np.asarray(batches) == b
            out[m] = self.predict(x.loc[m])
        return out


class ScheduleOnly(Model):
    """Training-only schedule predictor: the constant time with the lowest donor-averaged training error."""
    def __init__(self, tr: Units, endpoint):
        y = tr.label(endpoint)
        ok = np.isfinite(y)
        grid = np.arange(0, 24, 0.01)
        e = [donor_mae(circ_err(np.full(ok.sum(), c), y[ok]), tr.donor[ok]) for c in grid]
        self.c = float(grid[int(np.argmin(e))])
        self.diag = dict(constant_hour=round(self.c, 2))

    def predict(self, x):
        return np.full(len(x), self.c)


class PhaseFit:
    """An unsupervised phase function fitted on training expression; calibrated per endpoint."""
    def __init__(self, phase, th_tr, diag):
        self.phase, self.th_tr, self.diag = phase, th_tr, diag

    def calibrated(self, tr: Units, endpoint):
        return Calibrated(self, tr, endpoint)


class Calibrated(Model):
    def __init__(self, pf: PhaseFit, tr: Units, endpoint):
        y = tr.label(endpoint)
        ok = np.isfinite(y) & np.isfinite(pf.th_tr)
        self.pf = pf
        self.sign, self.rot = M.calibrate(pf.th_tr[ok], y[ok])
        self.diag = dict(pf.diag, sign=int(self.sign))

    def predict(self, x):
        return M.to_hours(self.pf.phase(x), self.sign, self.rot)


def fit_slides(tr: Units, seed, epochs):
    """The frozen slides model (methods.slides): cyclops_uniformity on the slides panel, training mean/sd."""
    from objectives import FitConfig, fit
    genes = M._clock_cols(tr.x.columns, M.SLIDES_PANEL)
    xtr = tr.x[genes].to_numpy(float)
    mean, sd = xtr.mean(0), xtr.std(0)
    sd[sd == 0] = 1
    model, d = fit((xtr - mean) / sd, FitConfig(objective="cyclops_uniformity", seed=seed, epochs=epochs, batch_size=64))
    phase = lambda x: np.asarray(model.predict((x[genes].to_numpy(float) - mean) / sd), float)  # noqa: E731
    return PhaseFit(phase, phase(tr.x), dict(genes=len(genes), collapsed=d.get("collapsed_R_above_0_999")))


def fit_frozen_ref(tr: Units, ref: M.Reference, n_genes=100, cohort=False):
    """single.frozen_ref with training-mean centring only. cohort=True restores single_v1's target-cohort
    centring (align_cohort) and is used only as the structural-check positive control."""
    genes = [g for g in ref.top(n_genes, exclude=M.HELD_OUT_CLOCK) if g in set(tr.x.columns)]
    a, b = ref.a[genes].to_numpy(), ref.b[genes].to_numpy()
    mu = tr.x[genes].mean(axis=0)
    xtr = (tr.x[genes] - mu).to_numpy(float)
    kappa = S.fit_kappa(xtr, a, b)

    def phase(x):
        xc = x[genes] - (x[genes].mean(axis=0) if cohort else mu)
        return S.fixed_phases(xc.to_numpy(float), a, b, kappa)[0]
    return PhaseFit(phase, phase(tr.x) if not cohort else S.fixed_phases(xtr, a, b, kappa)[0],
                    dict(genes=len(genes), kappa=kappa))


def expressed(x, q=0.25):
    m = x.mean(axis=0)
    return list(x.columns[m >= m.quantile(q)])


def within_sample_z(x, genes):
    v = x[genes]
    return v.sub(v.mean(axis=1), axis=0).div(v.std(axis=1, ddof=1), axis=0)


class Ridge(Model):
    """Harmonic ridge: (cos, sin) of the endpoint regressed on standardised features; atan2 back to hours.
    Feature screen, mean and sd come from the training draws; lambda from donor-level inner folds."""
    def __init__(self, tr: Units, endpoint, features, inner_seed, k=5, lambdas=RIDGE_LAMBDAS):
        y = tr.label(endpoint)
        ok = np.isfinite(y)
        tr = tr.subset(ok)
        self.features = features
        fid = inner_foldid(tr.donor, k, inner_seed)
        pred = np.zeros((len(lambdas), len(tr.donor)))
        for f in range(1, k + 1):
            te = fid == f
            fit = self._fit(tr.subset(~te), endpoint, lambdas)
            pred[:, te] = np.array([fit(tr.x.loc[te], j) for j in range(len(lambdas))])
        cv = np.array([donor_mae(circ_err(p, tr.label(endpoint)), tr.donor) for p in pred])
        self.lam = float(lambdas[int(np.argmin(cv))])
        self._final = self._fit(tr, endpoint, [self.lam])
        self.diag = dict(lam=self.lam, inner_cv_mae=round(float(cv.min()), 3), genes=self._ngenes)

    def _fit(self, tr, endpoint, lambdas):
        f = self.features(tr.x, None)
        cols = list(f.columns)
        self._ngenes = len(cols)
        z = f.to_numpy(float)
        mean, sd = z.mean(0), z.std(0)
        sd[sd == 0] = 1
        z = (z - mean) / sd
        t = tr.label(endpoint) / M.H
        Y = np.column_stack([np.cos(t), np.sin(t)])
        ym = Y.mean(0)
        u, s, vt = np.linalg.svd(z, full_matrices=False)
        uty = u.T @ (Y - ym)
        coefs = [vt.T @ ((s / (s ** 2 + lam))[:, None] * uty) for lam in lambdas]
        cols_ref = f.columns

        def predict(x, j):
            zz = (self.features(x, cols_ref).to_numpy(float) - mean) / sd
            yy = zz @ coefs[j] + ym
            return (np.arctan2(yy[:, 1], yy[:, 0]) * M.H) % 24
        return predict

    def predict(self, x):
        return self._final(x, 0)


def harmonic_features(x, cols):
    return x[cols] if cols is not None else x[expressed(x)]


def tm37z_features(genes):
    """TimeMachine's within-sample z-score of its 37 genes (matched-feature comparison)."""
    return lambda x, cols: within_sample_z(x, [g for g in genes if g in x.columns])


class TimeMachine(Model):
    """Official TimeMachine (TimeStampFns.R) through timemachine.R; donor-level inner folds for tuning."""
    def __init__(self, tr: Units, endpoint, kind, inner_seed, tune=True, k=5, rscript="Rscript", tm_dir=TM_DIR,
                 alphas=TM_ALPHAS, fixed=(0.2, 0.31), genes=TM_GENES):
        y = tr.label(endpoint)
        ok = np.isfinite(y)
        tr = tr.subset(ok)
        self.rscript, self.tm_dir = rscript, Path(tm_dir)
        self.genes = [g for g in genes if g in tr.x.columns]
        self.tmp = Path(tempfile.mkdtemp(prefix="tm_"))
        self._write_expr(tr.x, tr.sample, self.tmp / "train.tsv")
        pd.DataFrame(dict(sample=tr.sample, donor=tr.donor, hours=y[ok],
                          foldid=inner_foldid(tr.donor, k, inner_seed))).to_csv(self.tmp / "meta.tsv", sep="\t",
                                                                                 index=False)
        a = ",".join(map(str, alphas)) if tune else str(fixed[0])
        s = "tune" if tune else str(fixed[1])
        self.rds = self.tmp / "fit.rds"
        self._r("fit", str(self.tmp / "train.tsv"), str(self.tmp / "meta.tsv"), kind, a, s, str(self.rds), "194")
        tun = pd.read_csv(self.tmp / "fit_tuning.tsv", sep="\t")
        best = tun.loc[tun.cvm.idxmin()]
        self.diag = dict(genes=len(self.genes), alpha=float(best.alpha), lam=float(best["lambda"]),
                         nonzero=int(best.nonzero))

    def _r(self, *args):
        p = subprocess.run([self.rscript, str(HERE / "timemachine.R"), args[0], str(self.tm_dir), *args[1:]],
                           capture_output=True, text=True)
        if p.returncode:
            raise RuntimeError(f"timemachine.R {args[0]} failed:\n{p.stderr[-2000:]}")

    def _write_expr(self, x, samples, path):
        v = (x[self.genes] / np.log(2)).T  # natural log -> log2, the scale TimeMachine was trained on
        v.columns = list(samples)
        v.insert(0, "gene", self.genes)
        v.to_csv(path, sep="\t", index=False)

    def predict_batches(self, x, batches):
        samples = [f"s{i}" for i in range(len(x))]
        self._write_expr(x, samples, self.tmp / "test.tsv")
        pd.DataFrame(dict(sample=samples, batch=np.asarray(batches))).to_csv(self.tmp / "batches.tsv", sep="\t",
                                                                           index=False)
        self._r("predict", str(self.rds), str(self.tmp / "test.tsv"), str(self.tmp / "batches.tsv"),
                str(self.tmp / "pred.tsv"))
        return pd.read_csv(self.tmp / "pred.tsv", sep="\t").hours.to_numpy(float)

    def predict(self, x):
        return self.predict_batches(x, np.zeros(len(x), int))

    def close(self):
        shutil.rmtree(self.tmp, ignore_errors=True)


# ----------------------------------------------------------------------------- one split
def build_split(data: Data, train_mask, target):
    """Training units with preprocessing fitted on them; target units through the frozen preprocessing."""
    tr = data.dev.subset(train_mask)
    pre = Preprocess.fit(data.dev_source, tr.sample)
    tr = tr.with_x(pre.apply(data.dev_source, tr.sample))
    if target is None:
        te = data.dev.subset(~train_mask)
        te = te.with_x(pre.apply(data.dev_source, te.sample))
    else:
        u, src = data.targets[target]
        te = u.with_x(pre.apply(src, u.sample))
    return tr, te, pre


def fit_models(arm, tr, data, cfg, seed, inner_seed):
    """{endpoint: Model} for one arm on one training set."""
    if arm in PHASE_ARMS:
        if arm == "slides":
            pf = fit_slides(tr, seed, cfg["cyclops_epochs"])
        else:
            pf = fit_frozen_ref(tr, data.ref, cohort=arm == CONTROL_ARM)
        return {e: pf.calibrated(tr, e) for e in ENDPOINTS}
    if arm == "schedule_only":
        return {e: ScheduleOnly(tr, e) for e in ENDPOINTS}
    if arm == "harmonic_ridge":
        return {e: Ridge(tr, e, harmonic_features, inner_seed) for e in ENDPOINTS}
    if arm == "ridge_tm37z":
        return {e: Ridge(tr, e, tm37z_features(cfg.get("tm_genes", TM_GENES)), inner_seed) for e in ENDPOINTS}
    if arm in ("timemachine", "tm_zscore", "tm_ratio_paper"):
        kind = "zscore" if arm == "tm_zscore" else "ratio"
        return {e: TimeMachine(tr, e, kind, inner_seed, tune=arm != "tm_ratio_paper", rscript=cfg["rscript"],
                               tm_dir=cfg["tm_dir"], genes=cfg.get("tm_genes", TM_GENES)) for e in ENDPOINTS}
    raise ValueError(arm)


def structural(model: Model, te: Units):
    """Max change (hours) in a draw's prediction when scored alone or with daytime draws only, versus with the
    whole target cohort, through every deployment step after the frozen preprocessing (itself per sample)."""
    n = len(te.sample)
    full = model.predict_batches(te.x, np.zeros(n, int))
    alone = model.predict_batches(te.x, np.arange(n))
    day = (te.clock >= DAY[0]) & (te.clock < DAY[1])
    dayp = model.predict_batches(te.x.loc[day], np.zeros(int(day.sum()), int))
    return dict(alone=float(np.nanmax(circ_err(alone, full))), daytime=float(np.nanmax(circ_err(dayp, full[day]))),
                full_cohort_n=n, daytime_n=int(day.sum()))


def evaluate(data: Data, arms, cfg, log=print, only_target=None):
    rows, diags, struct = [], [], []
    folds = R.folds_by_person(data.dev.donor, cfg["folds"], cfg["seed"])  # = blood_v1 / single_v1 folds
    splits = [(f"cv{i}", ~np.isin(data.dev.donor, list(f)), None) for i, f in enumerate(folds)]
    splits += [(t, np.ones(len(data.dev.donor), bool), t) for t in data.targets]
    if only_target:  # rerun one external split; its inner-fold seed is unchanged (index in the full list)
        splits = [(n, m, t) for n, m, t in splits if t == only_target]
        if not splits:
            raise SystemExit(f"no target {only_target}")
    index = {n: i for i, (n, _, _) in enumerate([(f"cv{i}", 0, 0) for i in range(len(folds))]
                                              + [(t, 0, 0) for t in data.targets])}
    for split, train_mask, target in splits:
        si = index[split]
        tr, te, pre = build_split(data, train_mask, target)
        log(f"[{split}] train {len(tr.sample)} draws / {len(set(tr.donor))} donors, "
            f"test {len(te.sample)} / {len(set(te.donor))}; genes {len(pre.genes)}")
        inner_seed = split_seed(cfg, si)
        for arm in arms + ([CONTROL_ARM] if target is not None else []):
            for seed in (cfg["slides_seeds"] if arm == "slides" else [cfg["seed"]]):
                t0 = time.time()
                models = fit_models(arm, tr, data, cfg, seed, inner_seed)
                for e, mdl in models.items():
                    y = te.label(e)
                    ok = np.isfinite(y)
                    if arm != CONTROL_ARM and ok.any():
                        pred = mdl.predict(te.x.loc[ok])
                        rows.append(pd.DataFrame(dict(arm=arm, split=split, group="cv" if target is None else target,
                                                      endpoint=e, seed=seed, donor=te.donor[ok], sample=te.sample[ok],
                                                      truth=y[ok], pred=pred, err=circ_err(pred, y[ok]))))
                    diags.append(dict(arm=arm, split=split, endpoint=e, seed=seed, **{k: v for k, v in mdl.diag.items()
                                                                                       if np.isscalar(v)}))
                    if target is not None and seed == (cfg["slides_seeds"][0] if arm == "slides" else cfg["seed"]):
                        struct.append(dict(arm=arm, target=target, endpoint=e, **structural(mdl, te)))
                    if isinstance(mdl, TimeMachine):
                        mdl.close()
                done = pd.concat(rows) if rows else None
                msg = ""
                if done is not None and arm != CONTROL_ARM:
                    cur = done[(done.arm == arm) & (done.split == split) & (done.seed == seed)]
                    msg = ", ".join(f"{e} {donor_mae(g.err.to_numpy(), g.donor.to_numpy()):.2f} h"
                                    for e, g in cur.groupby("endpoint"))
                log(f"  {arm} seed {seed}: {msg} ({time.time() - t0:.1f} s)")
    return pd.concat(rows), pd.DataFrame(diags), pd.DataFrame(struct)


# ----------------------------------------------------------------------------- summaries and the stop rule
def per_donor(per_sample):
    """Error per donor: mean over the donor's draws, then over slides seeds."""
    by_seed = per_sample.groupby(["arm", "group", "endpoint", "seed", "donor"]).err.mean().reset_index()
    return by_seed.groupby(["arm", "group", "endpoint", "donor"]).err.mean().reset_index()


def one_draw(per_sample, draws, seed):
    """single_v1's deployment sampling: one draw per donor, 20 times; the same draws for every arm."""
    ps = per_sample.groupby(["arm", "group", "endpoint", "donor", "sample"]).err.mean().reset_index()
    out = []
    for (group, endpoint), g in ps.groupby(["group", "endpoint"]):
        samples = g.drop_duplicates("sample")[["donor", "sample"]].sort_values(["donor", "sample"])
        for d in range(draws):
            rng = np.random.default_rng(np.random.SeedSequence([seed, 4242, d]))
            pick = {rng.choice(g2["sample"].to_numpy()) for _, g2 in samples.groupby("donor")}
            m = g[g["sample"].isin(pick)].groupby("arm").err.mean()
            out += [dict(group=group, endpoint=endpoint, draw=d, arm=a, error_hours=v) for a, v in m.items()]
    return pd.DataFrame(out)


def summarise(per_sample, draws, seed):
    pdn = per_donor(per_sample)
    od = one_draw(per_sample, draws, seed)
    rows = []
    for (arm, group, endpoint), g in pdn.groupby(["arm", "group", "endpoint"]):
        d = od[(od.arm == arm) & (od.group == group) & (od.endpoint == endpoint)].error_hours
        seeds = per_sample[(per_sample.arm == arm) & (per_sample.group == group) & (per_sample.endpoint == endpoint)]
        by_seed = seeds.groupby(["seed", "donor"]).err.mean().groupby("seed").mean()
        rows.append(dict(arm=arm, group=group, endpoint=endpoint, donors=g.donor.nunique(), mae_hours=g.err.mean(),
                         one_draw_mean=d.mean(), one_draw_lo=d.quantile(0.025), one_draw_hi=d.quantile(0.975),
                         seed_min=by_seed.min(), seed_max=by_seed.max(), seeds=len(by_seed)))
    summary = pd.DataFrame(rows)
    paired = []
    for (group, endpoint), g in pdn.groupby(["group", "endpoint"]):
        p = g.pivot(index="donor", columns="arm", values="err")
        pairs = [(a, "schedule_only") for a in p.columns if a != "schedule_only"]
        pairs += [(ELABORATE, s) for s in SIMPLE] + [("harmonic_ridge", "frozen_ref")]
        pairs += [(a, ELABORATE) for a in INFO_ARMS + ("slides",)]
        for a, b in pairs:
            if a in p and b in p:
                diff = (p[a] - p[b]).dropna().to_numpy()
                m, lo, hi = R.person_bootstrap(diff, seed)
                paired.append(dict(group=group, endpoint=endpoint, arm=a, versus=b, arm_mae=p[a].mean(),
                                   versus_mae=p[b].mean(), difference_hours=m, ci_low=lo, ci_high=hi,
                                   donors_better=int((diff < 0).sum()), donors=len(diff)))
    return summary, pd.DataFrame(paired), od


def decide(summary, paired, struct, endpoint, primary=PRIMARY, max_mae=3.0, margin=0.5):
    """The pre-registered rule of INDEPENDENT.md, for one endpoint on the primary external study."""
    s = summary[(summary.group == primary) & (summary.endpoint == endpoint)].set_index("arm")
    pc = paired[(paired.group == primary) & (paired.endpoint == endpoint)].set_index(["arm", "versus"])
    st = (struct[(struct.target == primary) & (struct.endpoint == endpoint)].set_index("arm") if len(struct)
          else pd.DataFrame())
    rows = []
    for arm in [a for a in ARMS if a != "schedule_only" and a in s.index]:
        dev = max(st.loc[arm, "alone"], st.loc[arm, "daytime"]) if arm in st.index else np.nan
        sched = pc.loc[(arm, "schedule_only")] if (arm, "schedule_only") in pc.index else None
        ok_struct = bool(np.isfinite(dev) and dev <= STRUCT_TOL_H)
        ok_mae = bool(s.loc[arm, "mae_hours"] <= max_mae)
        ok_sched = bool(sched is not None and sched.ci_high < 0)
        rows.append(dict(endpoint=endpoint, arm=arm, mae_hours=s.loc[arm, "mae_hours"], structural_max_h=dev,
                         structural_pass=ok_struct, mae_le_3h=ok_mae,
                         vs_schedule=np.nan if sched is None else sched.difference_hours,
                         vs_schedule_ci_high=np.nan if sched is None else sched.ci_high,
                         beats_schedule=ok_sched, qualifies=ok_struct and ok_mae and ok_sched))
    d = pd.DataFrame(rows)
    q = d.set_index("arm").qualifies if len(d) else pd.Series(dtype=bool)
    simple_q = [a for a in SIMPLE if q.get(a, False)]
    best_simple = min(simple_q, key=lambda a: s.loc[a, "mae_hours"]) if simple_q else None
    tm_q = bool(q.get(ELABORATE, False))
    if best_simple is None and not tm_q:
        verdict = f"STOP ({endpoint}): no candidate qualifies on {primary}"
        chosen = None
    elif best_simple is None:
        verdict, chosen = f"QUALIFIED ({endpoint}): {ELABORATE}; no simple predictor qualifies", ELABORATE
    else:
        r = pc.loc[(ELABORATE, best_simple)] if (ELABORATE, best_simple) in pc.index else None
        adopt = tm_q and r is not None and r.difference_hours <= -margin and r.ci_high < 0
        chosen = ELABORATE if adopt else best_simple
        gain = "n/a" if r is None else f"{r.difference_hours:+.2f} h [{r.ci_low:+.2f}, {r.ci_high:+.2f}]"
        verdict = (f"QUALIFIED ({endpoint}): {chosen}; {ELABORATE} - {best_simple} = {gain}"
                   + ("" if adopt else f" (keep the simple model)"))
    if len(d):
        d["adopted"] = d.arm == chosen
    return d, verdict


# ----------------------------------------------------------------------------- null (HPC)
def run_null(data: Data, arm, start, count, cfg, log=print):
    """Donor-preserving time shift: each training donor's labels (both endpoints) move by one random amount,
    keeping that donor's own time course; the whole arm (screen, tuning, calibration) is refitted and scored on
    the true labels of the primary external study."""
    train_mask = np.ones(len(data.dev.donor), bool)
    tr0, te, _ = build_split(data, train_mask, data.primary)
    donors = sorted(set(tr0.donor))
    out = []
    pf_cache = None
    for p in range(start, start + count):
        rng = np.random.default_rng(np.random.SeedSequence([cfg["seed"], 991, p]))
        shift = dict(zip(donors, rng.uniform(0, 24, len(donors))))
        sh = np.array([shift[d] for d in tr0.donor])
        tr = Units(tr0.name, tr0.sample, tr0.donor, (tr0.clock + sh) % 24, (tr0.dlmo + sh) % 24, tr0.x)
        t0 = time.time()
        if arm in PHASE_ARMS:  # phases do not use labels: fit once, recalibrate on shifted labels
            if pf_cache is None:
                pf_cache = (fit_slides(tr, cfg["slides_seeds"][0], cfg["cyclops_epochs"]) if arm == "slides"
                            else fit_frozen_ref(tr, data.ref))
            models = {e: pf_cache.calibrated(tr, e) for e in ENDPOINTS}
        else:
            si = cfg["folds"] + list(data.targets).index(data.primary)  # the main run's inner folds for this split
            models = fit_models(arm, tr, data, cfg, cfg["seed"], split_seed(cfg, si))
        for e, mdl in models.items():
            y = te.label(e)
            ok = np.isfinite(y)
            out.append(dict(arm=arm, endpoint=e, shift_draw=p,
                            mae_hours=donor_mae(circ_err(mdl.predict(te.x.loc[ok]), y[ok]), te.donor[ok])))
            if isinstance(mdl, TimeMachine):
                mdl.close()
        log(f"null {arm} draw {p}: " + ", ".join(f"{r['endpoint']} {r['mae_hours']:.2f}" for r in out[-2:])
            + f" ({time.time() - t0:.1f} s)")
    return pd.DataFrame(out)


def null_summary(out: Path):
    files = sorted((out / "null_draws").glob("*.tsv"))
    if not files:
        raise SystemExit(f"no null draws in {out / 'null_draws'}")
    null = pd.concat([pd.read_csv(f, sep="\t") for f in files]).drop_duplicates(["arm", "endpoint", "shift_draw"])
    summ = pd.read_csv(out / "summary.tsv", sep="\t")
    primary = json.load(open(out / "run_config.json"))["primary"]
    rows = []
    for (arm, e), g in null.groupby(["arm", "endpoint"]):
        obs = summ[(summ.arm == arm) & (summ.group == primary) & (summ.endpoint == e)].mae_hours
        o = float(obs.iloc[0]) if len(obs) else np.nan
        rows.append(dict(arm=arm, endpoint=e, observed=o, null_draws=len(g), null_median=g.mae_hours.median(),
                         null_p05=g.mae_hours.quantile(0.05), p=(1 + (g.mae_hours <= o).sum()) / (1 + len(g))))
    res = pd.DataFrame(rows)
    res.to_csv(out / "null_summary.tsv", sep="\t", index=False)
    print(res.round(3).to_string(index=False))


# ----------------------------------------------------------------------------- main
def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load(args):
    if args.source == "synthetic":
        return load_synthetic()
    return load_geo(args.data, args.tm_meta, not args.no_113883)


def config(args, data):
    tm_genes = TM_GENES if args.source == "geo" else list(data.dev_source.table.index[:37])
    return dict(seed=args.seed, folds=args.folds, slides_seeds=args.slides_seeds, cyclops_epochs=args.cyclops_epochs,
                rscript=args.rscript, tm_dir=str(args.tm_dir), tm_genes=tm_genes, draws=args.draws)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=("run", "null", "nullsummary"))
    ap.add_argument("--source", choices=("synthetic", "geo"), default="geo")
    ap.add_argument("--data", type=Path, default=DATA)
    ap.add_argument("--tm-dir", type=Path, default=TM_DIR)
    ap.add_argument("--tm-meta", type=Path, default=HERE / "external/timemachine_meta.tsv")
    ap.add_argument("--rscript", default="Rscript")
    ap.add_argument("--arms", nargs="*", default=list(ARMS + INFO_ARMS))
    ap.add_argument("--slides-seeds", nargs="*", type=int, default=[1, 2, 3])
    ap.add_argument("--cyclops-epochs", type=int, default=300)
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--draws", type=int, default=20)
    ap.add_argument("--seed", type=int, default=20261213)
    ap.add_argument("--no-113883", action="store_true")
    ap.add_argument("--only-target", help="run: only this external split (e.g. GSE113883)")
    ap.add_argument("--arm", help="null: the arm to refit")
    ap.add_argument("--start", type=int, default=0)
    ap.add_argument("--count", type=int, default=50)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    if args.command == "nullsummary":
        return null_summary(args.out)
    t0 = time.time()
    data = load(args)
    cfg = config(args, data)
    if args.command == "null":
        res = run_null(data, args.arm, args.start, args.count, cfg)
        (args.out / "null_draws").mkdir(exist_ok=True)
        res.to_csv(args.out / "null_draws" / f"{args.arm}_{args.start:04d}.tsv", sep="\t", index=False)
        return
    per_sample, diags, struct = evaluate(data, list(args.arms), cfg, only_target=args.only_target)
    per_sample.to_csv(args.out / "per_sample.tsv.gz", sep="\t", index=False)
    diags.to_csv(args.out / "fits.tsv", sep="\t", index=False)
    struct.to_csv(args.out / "structural.tsv", sep="\t", index=False)
    summary, paired, od = summarise(per_sample, args.draws, args.seed)
    primary = data.primary
    decisions, verdicts = [], []
    for e in ENDPOINTS:
        if primary not in set(summary.group):
            verdicts.append(f"no decision ({e}): {primary} not in this run")
            continue
        d, v = decide(summary, paired, struct, e, primary=primary)
        decisions.append(d)
        verdicts.append(v)
    decision = pd.concat(decisions) if decisions else pd.DataFrame()
    summary.to_csv(args.out / "summary.tsv", sep="\t", index=False)
    paired.to_csv(args.out / "paired.tsv", sep="\t", index=False)
    od.to_csv(args.out / "one_draw.tsv", sep="\t", index=False)
    decision.to_csv(args.out / "decision.tsv", sep="\t", index=False)
    commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=HERE, capture_output=True, text=True).stdout.strip()
    dirty = subprocess.run(["git", "status", "--porcelain", "--", "."], cwd=HERE, capture_output=True,
                           text=True).stdout.strip()
    code = [HERE / f for f in ("independent.py", "timemachine.R", "single.py", "run_blood.py", "methods.py",
                               "loaders.py")]
    tm_files = {}
    if Path(args.tm_dir).exists():
        tm_files = {p: sha256(Path(args.tm_dir) / p) for p in ("TimeStampFns.R", "cycling_list.RData")}
    json.dump(dict(command=sys.argv, git_commit=commit, uncommitted_changes_in_dir=bool(dirty),
                   config={k: v for k, v in cfg.items() if k != "tm_genes"}, tm_genes_used=cfg["tm_genes"],
                   timemachine_commit=TM_COMMIT, timemachine_sha256=tm_files, python=platform.python_version(),
                   r=subprocess.run([args.rscript, "-e", "cat(R.version.string, as.character(packageVersion('glmnet')))"],
                                    capture_output=True, text=True).stdout.strip() if shutil.which(args.rscript) else None,
                   seconds=round(time.time() - t0, 1), code_sha256={p.name: sha256(p) for p in code},
                   data_sha256={Path(p).name: sha256(p) for p in data.files},
                   tm_meta_sha256=sha256(args.tm_meta) if args.source == "geo" else None,
                   notes=data.notes, primary=primary, verdicts=verdicts), open(args.out / "run_config.json", "w"), indent=2, default=str)
    pd.set_option("display.width", 200)
    print(summary.round(2).to_string(index=False))
    print(paired.round(2).to_string(index=False))
    print(struct.to_string(index=False))
    print(decision.round(3).to_string(index=False))
    print("\n".join("VERDICT: " + v for v in verdicts))


if __name__ == "__main__":
    main()
