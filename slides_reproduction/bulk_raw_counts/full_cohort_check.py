"""Slides 4 and 7-9 on the full TCGA cohorts (GDC STAR unstranded counts, 18 clock genes).

Inputs: data/full/{brca,coad,read}_counts.tsv (fetch_tcga_cohort.R, GDC download 2026-12-09).
Only the slide recipe can be run: the files hold the clock genes only, so no library sizes and no
size-factor normalisation (that needs every gene; see the report for the command that adds it).

Recipes as identified on the 113 normals (raw_count_check.py):
  slide 7 = Pearson on log2(count + 1); slide 8 = Spearman on counts; slide 9 = PCA of standardised log2(count + 1).

Run from slides_reproduction/:
    python bulk_raw_counts/full_cohort_check.py
"""
import json, sys
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import slide_mats as S  # noqa: E402

G = S.G
IU = np.triu_indices(17, 1)
OUT = HERE / "outputs/full_cohort"
OUT.mkdir(parents=True, exist_ok=True)


def load(p):
    d = pd.read_csv(ROOT / f"data/full/{p}_counts.tsv", sep="\t", index_col=0)
    meta = pd.DataFrame({"barcode": d.columns, "patient": d.columns.str[:12], "type": d.columns.str[13:15],
                         "vial": d.columns.str[15], "project": p})
    return d, meta


def one_per_patient(meta):
    # deterministic: vial A before B, then lexicographic barcode
    return meta.sort_values(["patient", "vial", "barcode"]).drop_duplicates("patient").barcode


def cmp(r, t):
    d = (r.loc[G, G].values - t.loc[G, G].values)[IU]
    return {"mae": round(float(np.abs(d).mean()), 4), "max_abs_err": round(float(np.abs(d).max()), 3),
            "frac_within_0.0051": round(float((np.abs(d) <= 0.0051).mean()), 3),
            "r_with_slide": round(float(np.corrcoef(r.loc[G, G].values[IU], t.loc[G, G].values[IU])[0, 1]), 3)}


def pca(x):
    z = StandardScaler().fit_transform(x)
    p = PCA(2, svd_solver="full").fit(z)
    return [round(float(v), 2) for v in p.explained_variance_ratio_ * 100]


res = {}
brca, bm = load("brca")
coad, cm = load("coad")
read, rm = load("read")
res["slide4_counts"] = {
    p: {"primary_tumor_samples": int((m.type == "01").sum()), "tumor_patients": int(m[m.type == "01"].patient.nunique()),
        "normal_samples": int((m.type == "11").sum()),
        "paired_patients": len(set(m[m.type == "01"].patient) & set(m[m.type == "11"].patient))}
    for p, m in [("BRCA", bm), ("COAD", cm), ("READ", rm)]}
res["slide4_counts"]["printed"] = {"BRCA": "113 normal / 1,111 tumor (1,113 on slides 7-8)",
                                   "COAD": "41 / 473", "READ": "10 / 166"}

# ---- slide 7 BRCA tumor (Pearson log2 counts) and slide 9 tumor PCA, several sample definitions
X = np.log2(brca.loc[G] + 1)
paired_np = sorted(set(bm[bm.type == "01"].patient) & set(bm[bm.type == "11"].patient))
sets = {
    "all_primary_tumor_samples": bm[bm.type == "01"].barcode,
    "one_tumor_per_patient": one_per_patient(bm[bm.type == "01"]),
    "all_samples_tumor_plus_normal": bm.barcode,
    "paired_tumors_one_per_patient": one_per_patient(bm[(bm.type == "01") & bm.patient.isin(paired_np)]),
}
rows = []
for name, bcs in sets.items():
    x = X[list(bcs)].T
    rows.append(dict(sample_set=name, n=len(bcs), **{f"slide7_tumor_{k}": v for k, v in cmp(x.corr(), S.tumor7).items()},
                     slide9_pc1_pc2=pca(x.values)))
b = pd.DataFrame(rows)
b.to_csv(OUT / "brca_tumor_slide7_slide9.tsv", sep="\t", index=False)
res["slide7_slide9_brca_tumor"] = b.to_dict("records")
res["slide9_printed_tumor"] = [34.9, 14.8]
xt = X[list(sets["all_primary_tumor_samples"])].T
xt.corr().to_csv(OUT / "slide7_brca_tumor_pearson_log2counts_all1111.tsv", sep="\t")

# ---- slide 8 CRC tumor (n=51 printed), Spearman counts, several definitions
crc = pd.concat([coad, read], axis=1)
crm = pd.concat([cm, rm], ignore_index=True)
crc_paired = sorted(set(crm[crm.type == "01"].patient) & set(crm[crm.type == "11"].patient))
csets = {
    "paired_tumors_one_per_patient": one_per_patient(crm[(crm.type == "01") & crm.patient.isin(crc_paired)]),
    "all_primary_tumors": crm[crm.type == "01"].barcode,
    "normals_51": crm[crm.type == "11"].barcode,
}
crows = []
for name, bcs in csets.items():
    c = crc.loc[G, list(bcs)].T
    crows.append(dict(sample_set=name, n=len(bcs),
                      **{f"spearman_{k}": v for k, v in cmp(c.corr(method="spearman"), S.crc_tumor8).items()},
                      **{f"pearson_log2_{k}": v for k, v in cmp(np.log2(c + 1).corr(), S.crc_tumor8).items()}))
cdf = pd.DataFrame(crows)
cdf.to_csv(OUT / "crc_slide8.tsv", sep="\t", index=False)
res["slide8_crc_tumor"] = cdf.to_dict("records")

# ---- antiphase check on the full cohorts (slide recipe only; depth-confounded)
ap = [("ARNTL", "NR1D1"), ("ARNTL", "NR1D2"), ("ARNTL", "DBP"), ("ARNTL", "PER3")]
arows = []
for proj, d, m in [("BRCA", brca, bm), ("CRC", crc, crm)]:
    for grp, t in [("normal", "11"), ("tumor", "01")]:
        bcs = one_per_patient(m[m.type == t]) if grp == "tumor" else m[m.type == t].barcode
        r = d.loc[G, list(bcs)].T.corr(method="spearman")
        arows.append(dict(project=proj, group=grp, n=len(bcs),
                          mean_spearman_ARNTL_vs_negative_limb=round(float(np.mean([r.loc[a, b] for a, b in ap])), 3),
                          mean_offdiag_spearman=round(float(r.values[IU].mean()), 3)))
adf = pd.DataFrame(arows)
adf.to_csv(OUT / "antiphase_slide_recipe.tsv", sep="\t", index=False)
res["antiphase_slide_recipe"] = adf.to_dict("records")
# ---- depth-normalised checks, only if fetch_tcga_libsizes.R outputs exist
libs = {proj: ROOT / f"data/full/{proj.lower()}_libsizes.tsv" for proj in ["BRCA", "COAD", "READ"]}
if all(f.exists() for f in libs.values()):
    L = pd.concat([pd.read_csv(f, sep="\t", index_col="barcode") for f in libs.values()])
    drows = []
    for proj, d, m in [("BRCA", brca, bm), ("CRC", crc, crm)]:
        for grp, t in [("normal", "11"), ("tumor", "01")]:
            bcs = list(one_per_patient(m[m.type == t]) if grp == "tumor" else m[m.type == t].barcode)
            depth = np.log2(L.loc[bcs, "pc_library"])
            for recipe, x in [("slide_raw_counts", np.log2(d.loc[G, bcs] + 1)),
                              ("size_factor", np.log2(d.loc[G, bcs] / L.loc[bcs, "size_factor"].values + 1))]:
                xt = x.T
                r = xt.corr(method="spearman")
                z = StandardScaler().fit_transform(xt.values)
                pc = PCA(2, svd_solver="full").fit(z)
                drows.append(dict(project=proj, group=grp, recipe=recipe, n=len(bcs),
                                  mean_gene_depth_r=round(float(xt.apply(lambda c: np.corrcoef(c, depth)[0, 1]).mean()), 3),
                                  mean_offdiag_spearman=round(float(r.values[IU].mean()), 3),
                                  mean_spearman_ARNTL_vs_negative_limb=round(float(np.mean([r.loc[a, b] for a, b in ap])), 3),
                                  pc1_pc2=[round(float(v), 2) for v in pc.explained_variance_ratio_ * 100],
                                  abs_r_pc1_depth=round(float(abs(np.corrcoef(pc.transform(z)[:, 0], depth)[0, 1])), 3)))
    ddf = pd.DataFrame(drows)
    ddf.to_csv(OUT / "depth_normalised.tsv", sep="\t", index=False)
    res["depth_normalised"] = ddf.to_dict("records")
    print(ddf.to_string(index=False))
else:
    res["depth_normalised"] = "not run: data/full/*_libsizes.tsv missing (Rscript fetch_tcga_libsizes.R)"
(OUT / "summary.json").write_text(json.dumps(res, indent=2))
pd.set_option("display.width", 250)
print(json.dumps(res["slide4_counts"], indent=1))
print(b.to_string(index=False)); print(cdf.to_string(index=False)); print(adf.to_string(index=False))
