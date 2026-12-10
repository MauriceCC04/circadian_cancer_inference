"""Slides 7-9 VALIDATION on the full TCGA cohorts: does the co-expression / PCA picture survive
removal of sequencing depth? This is not reproduction (the slides use raw counts; see
full_cohort_check.py). Labelled separately in the report.

Inputs
  data/full/{brca,coad,read}_counts.tsv    clock-gene STAR unstranded counts (fetch_tcga_cohort.R)
  data/full/{brca,crc}_libsizes.tsv        protein-coding library size and size factor per barcode
                                           (fetch_tcga_libsizes.R; CRC = COAD + READ, one reference)

Recipes
  slide_raw_counts : log2(count + 1)                      (slide recipe, for contrast)
  size_factor      : log2(count / DESeq2 size factor + 1)  (primary depth-normalised recipe)
  cpm              : log2(1e6 * count / protein-coding library + 1)  (sensitivity)

Analyses, per cohort (BRCA; CRC) and group (normal; tumor = one primary sample per patient):
  1. Depth dependence: mean gene-depth Pearson r, mean off-diagonal Spearman, PCA %, |r(PC1, depth)|.
  2. Antiphase: mean Spearman of ARNTL with NR1D1, NR1D2, DBP, PER3 (negative in a working clock;
     Shilts et al. 2018 PeerJ 6:e4327), with a 2,000-draw patient bootstrap 95% interval.
  3. Paired test on patients with both samples: tumor-minus-normal change in that antiphase score and
     in the whole 17-gene Spearman matrix (Frobenius distance), null = random within-patient swap of
     the tumor/normal labels (5,000 draws). Patient is the unit; one tumor sample per patient.
  4. Slide 7 delta (tumor - normal Pearson matrix): correlation with the printed delta and number of
     the 10 highlighted pairs that keep their sign, per recipe, using all 1,111 tumor samples as the slide did.
  5. Library sizes are checked against the 232 locally recomputed BRCA samples (star_libs.tsv).

Run from slides_reproduction/ (add --libsizes DIR to read library-size files from elsewhere):
    python bulk_raw_counts/full_cohort_depth.py
"""
import argparse, json, sys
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
AP = [("ARNTL", "NR1D1"), ("ARNTL", "NR1D2"), ("ARNTL", "DBP"), ("ARNTL", "PER3")]
RECIPES = ["slide_raw_counts", "size_factor", "cpm"]
rng = np.random.default_rng(20261210)


def load_counts():
    d = pd.concat([pd.read_csv(ROOT / f"data/full/{p}_counts.tsv", sep="\t", index_col=0) for p in ["brca", "coad", "read"]], axis=1)
    meta = pd.DataFrame({"barcode": d.columns, "patient": d.columns.str[:12], "type": d.columns.str[13:15],
                         "vial": d.columns.str[15]})
    meta["cohort"] = ["brca"] * len(pd.read_csv(ROOT / "data/full/brca_counts.tsv", sep="\t", nrows=0).columns[1:]) + \
                     ["crc"] * (len(d.columns) - len(pd.read_csv(ROOT / "data/full/brca_counts.tsv", sep="\t", nrows=0).columns[1:]))
    return d.loc[G], meta.set_index("barcode")


def one_per_patient(meta):
    return meta.reset_index().sort_values(["patient", "vial", "barcode"]).drop_duplicates("patient").barcode.tolist()


def transform(counts, libs, recipe):
    if recipe == "slide_raw_counts":
        return np.log2(counts + 1)
    if recipe == "size_factor":
        return np.log2(counts / libs.loc[counts.columns, "size_factor"].values + 1)
    return np.log2(1e6 * counts / libs.loc[counts.columns, "pc_library"].values + 1)


def antiphase(r):
    return float(np.mean([r.loc[a, b] for a, b in AP]))


def spearman(x):  # x: samples x genes
    return x.rank().corr()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--libsizes", type=Path, default=ROOT / "data/full")
    ap.add_argument("--out", type=Path, default=HERE / "outputs/full_cohort_depth")
    ap.add_argument("--boot", type=int, default=2000)
    ap.add_argument("--perm", type=int, default=5000)
    a = ap.parse_args()
    files = {c: a.libsizes / f"{c}_libsizes.tsv" for c in ["brca", "crc"]}
    missing = [str(f) for f in files.values() if not f.exists()]
    if missing:
        sys.exit("Missing library-size files: " + ", ".join(missing) +
                 "\nRun on the Mac: Rscript fetch_tcga_libsizes.R data/full")
    out = a.out; out.mkdir(parents=True, exist_ok=True)
    counts, meta = load_counts()
    libs = pd.concat([pd.read_csv(f, sep="\t", index_col="barcode") for f in files.values()])
    absent = sorted(set(counts.columns) - set(libs.index))
    if absent:
        sys.exit(f"{len(absent)} barcodes lack library sizes, e.g. {absent[:3]}")
    res = {"inputs": {c: str(f) for c, f in files.items()}, "evidence": "validation (depth-normalised), not reproduction"}

    # 5. provenance check against the locally recomputed 232 BRCA samples
    local = pd.read_csv(HERE / "outputs/star_libs.tsv", sep="\t", index_col="barcode")
    ov = local.index.intersection(libs.index)
    res["libsize_check_vs_local_232"] = {
        "overlap": int(len(ov)),
        "pc_library_identical": int((local.loc[ov, "pc_library"] == libs.loc[ov, "pc_library"]).sum()),
        "size_factor_spearman": float(local.loc[ov, "size_factor"].corr(libs.loc[ov, "size_factor"], method="spearman")) if len(ov) > 2 else None,
        "note": "size factors are cohort-relative, so only their ordering is expected to agree"}

    # 1-2. depth dependence and antiphase, per cohort x group x recipe
    rows = []
    for cohort in ["brca", "crc"]:
        m = meta[meta.cohort == cohort]
        groups = {"normal": m[m.type == "11"].index.tolist(), "tumor": one_per_patient(m[m.type == "01"])}
        for grp, bcs in groups.items():
            depth = np.log2(libs.loc[bcs, "pc_library"].to_numpy(float))
            for recipe in RECIPES:
                x = transform(counts[bcs], libs, recipe).T
                r = spearman(x)
                z = StandardScaler().fit_transform(x.values)
                pc = PCA(2, svd_solver="full").fit(z)
                xr = x.rank().to_numpy()
                boots = []
                for _ in range(a.boot):
                    i = rng.integers(0, len(bcs), len(bcs))
                    rb = pd.DataFrame(np.corrcoef(xr[i].T), index=G, columns=G)
                    boots.append(antiphase(rb))
                rows.append(dict(cohort=cohort, group=grp, recipe=recipe, n=len(bcs),
                                 median_pc_library_millions=float(np.median(2 ** depth) / 1e6),
                                 mean_gene_depth_r=float(np.mean([np.corrcoef(x[g], depth)[0, 1] for g in G])),
                                 mean_offdiag_spearman=float(r.values[IU].mean()),
                                 antiphase_ARNTL_vs_negative_limb=antiphase(r),
                                 antiphase_boot_lo=float(np.quantile(boots, .025)), antiphase_boot_hi=float(np.quantile(boots, .975)),
                                 pc1_pct=float(pc.explained_variance_ratio_[0] * 100), pc2_pct=float(pc.explained_variance_ratio_[1] * 100),
                                 abs_r_pc1_depth=float(abs(np.corrcoef(pc.transform(z)[:, 0], depth)[0, 1]))))
    dep = pd.DataFrame(rows)
    dep.to_csv(out / "depth_and_antiphase.tsv", sep="\t", index=False, float_format="%.4g")
    res["depth_and_antiphase"] = dep.round(4).to_dict("records")

    # 3. paired within-patient label-swap test
    prow = []
    for cohort in ["brca", "crc"]:
        m = meta[meta.cohort == cohort]
        pts = sorted(set(m[m.type == "01"].patient) & set(m[m.type == "11"].patient))
        tb = pd.Series(one_per_patient(m[(m.type == "01") & m.patient.isin(pts)]))
        tb.index = [b[:12] for b in tb]
        nb = m[(m.type == "11") & m.patient.isin(pts)].reset_index().drop_duplicates("patient").set_index("patient").barcode
        tb, nb = tb.loc[pts], nb.loc[pts]
        for recipe in RECIPES:
            xt = transform(counts[tb.tolist()], libs, recipe).T.rank().to_numpy()
            xn = transform(counts[nb.tolist()], libs, recipe).T.rank().to_numpy()
            # Spearman = Pearson on ranks within each group; ranks recomputed after each swap
            def stats(t, n):
                rt = pd.DataFrame(np.corrcoef(pd.DataFrame(t).rank().to_numpy().T), index=G, columns=G)
                rn = pd.DataFrame(np.corrcoef(pd.DataFrame(n).rank().to_numpy().T), index=G, columns=G)
                return antiphase(rt) - antiphase(rn), float(np.sqrt(((rt.values - rn.values)[IU] ** 2).sum()))
            obs_ap, obs_fro = stats(xt, xn)
            nap, nfro = [], []
            for _ in range(a.perm):
                sw = rng.random(len(pts)) < .5
                t2 = np.where(sw[:, None], xn, xt); n2 = np.where(sw[:, None], xt, xn)
                s1, s2 = stats(t2, n2); nap.append(s1); nfro.append(s2)
            nap, nfro = np.array(nap), np.array(nfro)
            prow.append(dict(cohort=cohort, recipe=recipe, paired_patients=len(pts),
                             antiphase_change_tumor_minus_normal=obs_ap,
                             p_two_sided_antiphase=float((1 + (np.abs(nap) >= abs(obs_ap)).sum()) / (1 + a.perm)),
                             frobenius_distance=obs_fro, null_frobenius_mean=float(nfro.mean()),
                             p_frobenius=float((1 + (nfro >= obs_fro).sum()) / (1 + a.perm))))
    pt = pd.DataFrame(prow)
    pt.to_csv(out / "paired_label_swap_test.tsv", sep="\t", index=False, float_format="%.4g")
    res["paired_label_swap_test"] = pt.round(4).to_dict("records")

    # 4. slide 7 delta under each recipe (all 1,111 BRCA tumor samples, as on the slide)
    top = pd.read_csv(ROOT / "reproduction_specification/slide7_top10_correlation_targets.tsv", sep="\t")
    m = meta[meta.cohort == "brca"]
    tum, nor = m[m.type == "01"].index.tolist(), m[m.type == "11"].index.tolist()
    drow = []
    for recipe in RECIPES:
        d = transform(counts[tum], libs, recipe).T.corr() - transform(counts[nor], libs, recipe).T.corr()
        slide = S.tumor7 - S.normal7
        drow.append(dict(recipe=recipe, n_tumor=len(tum), n_normal=len(nor),
                         r_with_slide_delta=float(np.corrcoef(d.values[IU], slide.values[IU])[0, 1]),
                         mean_delta=float(d.values[IU].mean()),
                         top10_signs_kept=int(sum(np.sign(d.loc[g1, g2]) == np.sign(v) for g1, g2, v in
                                                  top[["gene1", "gene2", "delta_printed"]].values))))
    dd = pd.DataFrame(drow)
    dd.to_csv(out / "slide7_delta_by_recipe.tsv", sep="\t", index=False, float_format="%.4g")
    res["slide7_delta_by_recipe"] = dd.round(4).to_dict("records")
    (out / "summary.json").write_text(json.dumps(res, indent=2))
    pd.set_option("display.width", 250)
    print(json.dumps(res["libsize_check_vs_local_232"]))
    for f in (dep, pt, dd):
        print(f.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
