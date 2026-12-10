"""Slides 24-25: compare fitted 21-gene peaks with the transcribed slide-25 windows.

Inputs: reproduction_specification/slide25_window_targets_approx.tsv (graphical estimates, 0.5 h grid)
and high_expression_windows_21_genes.tsv from the calibrated-weight pipeline runs.

Phase origin and direction are arbitrary in both, so each fitted population is aligned to the slide by
the rotation and reflection that minimise the mean circular peak error. A label-permutation null applies
the same optimisation to shuffled gene labels (10,000 draws), so the alignment's own flexibility is
counted. Slide peaks are the midpoint of each gene's longest window (windows touching 0 h and 24 h are
merged). This is reproduction of a figure, not a test of circadian timing: the same genes define the phase.

Run from slides_reproduction/:
    python validation_summary/slide25_window_comparison.py
"""
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
CAL = ROOT / "reproduction_results/calibrated_20261209"
RUNS = [("core_single_cell", "0.15"), ("core_minibulk", "0.15"), ("expanded_minibulk", "0.2")]
POS = ["CLOCK", "NPAS2", "NFIL3", "CRY1", "RORA", "RORB"]          # RORE/positive-arm genes (ARNTL absent)
NEG = ["PER1", "PER2", "PER3", "CRY2", "NR1D1", "NR1D2", "DBP", "TEF", "HLF", "BHLHE40", "BHLHE41"]  # E-box targets
TAU = 2 * np.pi
rng = np.random.default_rng(20261210)


def slide_peaks(t):
    out = {}
    for (pop, gene), g in t.groupby(["population", "gene"]):
        segs = sorted([list(x) for x in g[["start_hours_approx", "end_hours_approx"]].to_numpy()])
        if len(segs) > 1 and segs[0][0] == 0 and segs[-1][1] == 24:      # wrap: merge last into first
            last = segs.pop(); segs[0] = [last[0] - 24, segs[0][1]]
        s, e = max(segs, key=lambda x: x[1] - x[0])
        out[(pop, gene)] = ((s + e) / 2) % 24
    return out


def circ_err(a, b):
    d = np.abs((a - b + np.pi) % TAU - np.pi)
    return d


def best_alignment(ours, slide):
    """Min mean circular error over rotation (1/360 grid) and reflection."""
    shifts = np.linspace(0, TAU, 360, endpoint=False)
    best = (np.inf, None, None)
    for sign in (1, -1):
        x = (sign * ours)[None, :] + shifts[:, None]
        e = circ_err(x, slide[None, :]).mean(axis=1)
        i = int(e.argmin())
        if e[i] < best[0]:
            best = (e[i], sign, shifts[i])
    return best


def resultant(a):
    return float(abs(np.exp(1j * a).mean()))


t = pd.read_csv(ROOT / "reproduction_specification/slide25_window_targets_approx.tsv", sep="\t")
sp = slide_peaks(t)
rows, genes_out = [], []
for stage, w in RUNS:
    for pop in ["malignant", "epithelial_all"]:
        f = CAL / f"calibrated_weight_{w}_v1/pipeline/{stage}/{pop}/high_expression_windows_21_genes.tsv"
        ours = pd.read_csv(f, sep="\t").groupby("gene").peak_rad.first()
        genes = sorted(g for (p, g) in sp if p == pop and g in ours.index)
        o = ours.loc[genes].to_numpy() % TAU
        s = np.array([sp[(pop, g)] for g in genes]) * TAU / 24
        err, sign, shift = best_alignment(o, s)
        null = np.array([best_alignment(rng.permutation(o), s)[0] for _ in range(2000)])
        aligned = (sign * o + shift) % TAU
        for g, a, b in zip(genes, aligned, s):
            genes_out.append(dict(stage=stage, weight=w, population=pop, gene=g, slide_peak_h=b * 24 / TAU,
                                  fitted_peak_aligned_h=a * 24 / TAU, abs_error_h=circ_err(a, b) * 24 / TAU))
        def arm_gap(p):
            pp = {g: v for g, v in zip(genes, p)}
            m1 = np.angle(np.exp(1j * np.array([pp[g] for g in POS if g in pp])).mean())
            m2 = np.angle(np.exp(1j * np.array([pp[g] for g in NEG if g in pp])).mean())
            return float(circ_err(m1, m2) * 24 / TAU)
        rows.append(dict(stage=stage, weight=w, population=pop, genes=len(genes),
                         mean_abs_peak_error_h=err * 24 / TAU,
                         label_permutation_null_mean_h=null.mean() * 24 / TAU,
                         label_permutation_p=(1 + (null <= err).sum()) / (1 + len(null)),
                         reflection=sign == -1,
                         peak_spread_R_fitted=resultant(o), peak_spread_R_slide=resultant(s),
                         positive_vs_Ebox_arm_gap_h_fitted=arm_gap(o), positive_vs_Ebox_arm_gap_h_slide=arm_gap(s)))
summary = pd.DataFrame(rows)
(HERE / "outputs").mkdir(exist_ok=True)
summary.to_csv(HERE / "outputs/slide25_window_comparison.tsv", sep="\t", index=False, float_format="%.4g")
pd.DataFrame(genes_out).to_csv(HERE / "outputs/slide25_window_comparison_by_gene.tsv", sep="\t", index=False, float_format="%.3g")
pd.set_option("display.width", 250)
print(summary.round(3).to_string(index=False))
