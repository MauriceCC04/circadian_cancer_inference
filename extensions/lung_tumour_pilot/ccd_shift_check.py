"""Can the authors' clock correlation distance (CCD) rise from a pure phase shift in a ZT9/ZT21 design?

Simulates 12 tumour-like samples (6 at ZT9, 6 at ZT21) from the Zhang lung rhythms of the 12 CCD genes,
with the residual SD of the LD tumours, for given phase shifts and amplitude scales, and compares the
CCD (against the Zhang lung array correlations) with the observed values. Added after the first run,
as an interpretation check; not part of the pre-set gates.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import bulk_model as bm  # noqa: E402
import lung_pilot as lp  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--data", type=Path, default=lp.REPO / "slides_reproduction/data/lung_tumour")
ap.add_argument("--out", type=Path, default=HERE / "results/pariollaud_v3/ccd_shift_check.tsv")
ap.add_argument("--draws", type=int, default=500)
ap.add_argument("--seed", type=int, default=20261212)
args = ap.parse_args()
D = args.data
arr = lp.load_zhang_arrays(D / "GSE54650_series_matrix.txt.gz", D / "GPL6246.annot.gz", "Lun")
tpm, meta = lp.load_pariollaud(D / "GSE194097_Pariollaud.grouped.TPM.all.xlsx", D / "GSE194097_series_matrix.txt.gz")
zq, zh, _ = lp.load_zhang_rnaseq(D / "GSE54651_Lun_quant.txt.gz", D / "mouse_ensembl_symbols.tsv")
genes = [g for g in lp.CCD_GENES if g in tpm.index and g in zq.index and g in arr.index]
ccd_ref = arr.reindex(genes).T.rank().corr().to_numpy()
r = bm.cosinor_reference(np.log(zq.loc[genes] + 1).to_numpy(), zh)
a, b = r["a_ln"], r["b_ln"]
rows = []
for g in ("tumour_LD", "tumour_CJL"):
    sel = meta.index[meta.group == g]
    rows.append(dict(kind="observed", group=g, shift_h=np.nan, kappa=np.nan,
                     ccd_median=lp.ccd(np.log(tpm.loc[genes, sel] + 1).T.to_numpy(), ccd_ref)))
sel = meta.index[meta.group == "tumour_LD"]
y = np.log(tpm.loc[genes, sel] + 1).T.to_numpy()
th = meta.zt[sel].to_numpy() / bm.H
res = y - np.array([y[th == t].mean(0) for t in th])
sd = np.sqrt((res ** 2).sum(0) / (len(th) - 2))  # within-ZT residual SD of LD tumours
rng = np.random.default_rng(args.seed)
t = np.array([9] * 6 + [21] * 6, float) / bm.H
for shift, kappa in [(0, 0.7), (0, 0.5), (0, 0.0), (8, 0.7), (9, 0.5)]:
    v = [lp.ccd(kappa * bm.rhythm(a, b, t, 1, shift / bm.H) + rng.normal(0, sd, (12, len(genes))), ccd_ref)
         for _ in range(args.draws)]
    rows.append(dict(kind="simulated", group="", shift_h=shift, kappa=kappa, ccd_median=float(np.median(v)),
                     ccd_p05=float(np.percentile(v, 5)), ccd_p95=float(np.percentile(v, 95))))
tab = pd.DataFrame(rows)
args.out.parent.mkdir(parents=True, exist_ok=True)
tab.to_csv(args.out, sep="\t", index=False)
print(f"genes: {genes}")
print(tab.round(2).to_string(index=False))
