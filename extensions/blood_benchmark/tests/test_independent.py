"""Unit tests for the independent single-sample benchmark (independent.py)."""
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))

import independent as I  # noqa: E402

TM_DIR = Path(os.environ.get("TIMEMACHINE_DIR", HERE / "external/TimeMachine"))
HAVE_TM = (shutil.which("Rscript") is not None and (TM_DIR / "TimeStampFns.R").exists()
           and subprocess.run(["Rscript", "-e", "library(glmnet)"], capture_output=True).returncode == 0)


@pytest.fixture(scope="module")
def data():
    return I.load_synthetic()


@pytest.fixture(scope="module")
def split(data):
    return I.build_split(data, np.ones(len(data.dev.donor), bool), "transfer")


def test_preprocessing_is_learned_on_training_and_applied_per_sample(data):
    src = data.dev_source
    src = I.Probes(src.table.copy(), src.symbol)
    src.table.iloc[3, :5] = np.nan  # gaps in some samples
    train = data.dev.sample[10:]
    pre = I.Preprocess.fit(src, train)
    full = pre.apply(src, data.dev.sample[:10])
    for i in range(10):
        one = pre.apply(src, data.dev.sample[i:i + 1])
        np.testing.assert_allclose(one.to_numpy()[0], full.to_numpy()[i])
    # a gap is filled with the training mean, not the target cohort's
    gene = pre.genes[list(pre.probe.to_numpy()).index(src.table.index[3])]
    assert full.loc[0, gene] == pytest.approx(pre.fill[gene])
    assert pre.fill[gene] == pytest.approx(src.table.loc[src.table.index[3], train].mean() * np.log(2))


def test_structural_check_passes_frozen_and_fails_target_cohort_centring(data, split):
    tr, te, _ = split
    frozen = I.fit_frozen_ref(tr, data.ref).calibrated(tr, "clock")
    cohort = I.fit_frozen_ref(tr, data.ref, cohort=True).calibrated(tr, "clock")
    s = I.structural(frozen, te)
    assert s["alone"] <= I.STRUCT_TOL_H and s["daytime"] <= I.STRUCT_TOL_H
    c = I.structural(cohort, te)
    assert max(c["alone"], c["daytime"]) > 1.0  # the detector sees single_v1's cohort dependence


def test_ridge_recovers_time_and_scores_each_sample_alone(split):
    tr, te, _ = split
    m = I.Ridge(tr, "clock", I.harmonic_features, inner_seed=1)
    err = I.donor_mae(I.circ_err(m.predict(te.x), te.clock), te.donor)
    assert err < 2.0
    s = I.structural(m, te)
    assert max(s["alone"], s["daytime"]) <= I.STRUCT_TOL_H
    assert m.lam in I.RIDGE_LAMBDAS


def test_ridge_inner_folds_are_donor_level(split):
    tr, _, _ = split
    fid = I.inner_foldid(tr.donor, 5, 3)
    per_donor = pd.Series(fid).groupby(tr.donor).nunique()
    assert (per_donor == 1).all() and set(fid) == {1, 2, 3, 4, 5}


def test_gse113883_ids_match_timemachine_table(tmp_path):
    tm = pd.DataFrame(dict(study="V3", ID=["p1", "p1", "p2"], LocalTime=[8.0, 10.0, 8.0], CPhrs=[10.5, 12.5, 9.0]),
                      index=["1674_001_v1_HFWB_TPM_X01hr", "1674_001_v1_HFWB_TPM_X03hr", "1741_005_v1_HFWB_TPM_X01hr"])
    values = {"1674_001_v1_HFWB_TPM_01hr": [3.0, 1.0, 0.0], "1674_001_v1_HFWB_TPM_03hr": [7.0, 2.0, 1.0],
              "1741_005_v1_HFWB_TPM_01hr": [1.0, 1.0, 1.0]}
    with_names = pd.DataFrame({"gene_name": ["PER1", "NR1D1", "ARNTL"], **values}, index=["ENSG1", "ENSG2", "ENSG3"])
    deposited = pd.DataFrame(values, index=["PER1__ENSG00000179094.9", "NR1D1__ENSG00000126368.6",
                                            "ARNTL__ENSG00000133794.18"])  # the GEO file's row names
    for i, tpm in enumerate((with_names, deposited)):
        tpm.index.name = "gene_id"
        tpm.to_csv(tmp_path / f"tpm{i}.txt.gz", sep="\t")
        u, src, note = I.load_gse113883(tmp_path / f"tpm{i}.txt.gz", tm)
        assert note["matched_to_timemachine"] == 3 and list(u.donor) == ["p1", "p1", "p2"]
        np.testing.assert_allclose(u.dlmo, [10.5, 12.5, 9.0])
        assert src.table.loc["1674_001_v1_HFWB_TPM_03hr", "PER1"] == pytest.approx(np.log(8.0))
        assert note["timemachine_genes_present"] == 2  # PER1, NR1D1


def test_schedule_only_is_a_training_constant():
    u = I.Units("t", np.array(list("abcdef")), np.array(["p", "p", "q", "q", "r", "r"]),
                np.array([9.0, 10.0, 9.5, 10.5, 23.0, 1.0]), np.full(6, np.nan))
    m = I.ScheduleOnly(u, "clock")
    assert 9.0 <= m.c <= 10.5
    assert (m.predict(pd.DataFrame(np.zeros((3, 2)))) == m.c).all()


def test_one_draw_uses_the_same_draws_for_every_arm():
    rows = []
    for arm in ("a", "b"):
        for d in range(4):
            for k in range(3):
                rows.append(dict(arm=arm, group="g", endpoint="clock", seed=0, donor=f"d{d}", sample=f"d{d}s{k}",
                                 err=float(k) + (0.0 if arm == "a" else 1.0)))
    od = I.one_draw(pd.DataFrame(rows), 5, 1)
    p = od.pivot(index="draw", columns="arm", values="error_hours")
    np.testing.assert_allclose(p["b"] - p["a"], 1.0)  # identical draws, so the difference is exactly the offset


def _tables(mae, paired_rows, struct_dev):
    summary = pd.DataFrame([dict(arm=a, group="X", endpoint="clock", mae_hours=v) for a, v in mae.items()])
    paired = pd.DataFrame([dict(group="X", endpoint="clock", arm=a, versus=b, difference_hours=d, ci_low=lo,
                                ci_high=hi) for a, b, d, lo, hi in paired_rows])
    struct = pd.DataFrame([dict(arm=a, target="X", endpoint="clock", alone=v, daytime=0.0)
                           for a, v in struct_dev.items()])
    return summary, paired, struct


def _sched(arms):
    return [(a, "schedule_only", -2.0, -2.5, -1.5) for a in arms]


def test_stop_rule_keeps_simple_model_unless_timemachine_gains_half_an_hour():
    arms = ("slides", "frozen_ref", "harmonic_ridge", "timemachine")
    mae = dict(schedule_only=5.5, slides=4.0, frozen_ref=2.8, harmonic_ridge=2.6, timemachine=2.3)
    ok = {a: 0.0 for a in arms}
    s, p, st = _tables(mae, _sched(arms) + [("timemachine", "harmonic_ridge", -0.3, -0.6, -0.05)], ok)
    d, v = I.decide(s, p, st, "clock", primary="X")
    assert d.set_index("arm").adopted["harmonic_ridge"] and "keep the simple model" in v
    s, p, st = _tables(mae, _sched(arms) + [("timemachine", "harmonic_ridge", -0.6, -0.9, -0.2)], ok)
    d, v = I.decide(s, p, st, "clock", primary="X")
    assert d.set_index("arm").adopted["timemachine"]
    # a large gain with an interval reaching zero is not enough
    s, p, st = _tables(mae, _sched(arms) + [("timemachine", "harmonic_ridge", -0.6, -1.2, 0.1)], ok)
    assert I.decide(s, p, st, "clock", primary="X")[0].set_index("arm").adopted["harmonic_ridge"]


def test_stop_rule_disqualifies_structural_failures_and_large_errors():
    arms = ("slides", "frozen_ref", "harmonic_ridge", "timemachine")
    mae = dict(schedule_only=5.5, slides=4.0, frozen_ref=2.8, harmonic_ridge=3.4, timemachine=2.3)
    dev = {a: 0.0 for a in arms}
    dev["timemachine"] = 0.5  # depends on the other target samples
    s, p, st = _tables(mae, _sched(arms), dev)
    d, v = I.decide(s, p, st, "clock", primary="X")
    q = d.set_index("arm").qualifies
    assert not q["timemachine"] and not q["harmonic_ridge"] and q["frozen_ref"] and not q["slides"]
    assert v.startswith("QUALIFIED (clock): frozen_ref")
    mae.update(frozen_ref=3.2)
    s, p, st = _tables(mae, _sched(arms), dev)
    assert I.decide(s, p, st, "clock", primary="X")[1].startswith("STOP")
    # not beating the schedule-only predictor (interval reaching zero) also fails
    mae.update(frozen_ref=2.8)
    s, p, st = _tables(mae, [(a, "schedule_only", -0.4, -1.0, 0.2) for a in arms], {a: 0.0 for a in arms})
    assert I.decide(s, p, st, "clock", primary="X")[1].startswith("STOP")


@pytest.mark.skipif(not HAVE_TM, reason="needs Rscript, glmnet and external/TimeMachine (fetch_timemachine.sh)")
def test_timemachine_tunes_on_donor_folds_and_scores_each_sample_alone(data, split):
    tr, te, _ = split
    genes = list(data.dev_source.table.index[:37])
    m = I.TimeMachine(tr, "clock", "ratio", inner_seed=1, tm_dir=TM_DIR, genes=genes)
    try:
        assert m.diag["alpha"] in I.TM_ALPHAS and m.diag["genes"] == 37
        err = I.donor_mae(I.circ_err(m.predict(te.x), te.clock), te.donor)
        assert err < 3.0
        s = I.structural(m, te)
        assert max(s["alone"], s["daytime"]) <= I.STRUCT_TOL_H
    finally:
        m.close()


@pytest.mark.skipif(not (HAVE_TM and (TM_DIR / "data/TMexampleData.Rdata").exists()),
                    reason="needs TimeMachine's example data")
def test_timemachine_wrapper_reproduces_official_figure1(tmp_path):
    """Figure1.R's own fit (ratio, a=0.2, s=0.31, its sample-level folds) versus timemachine.R on the same input."""
    script = f"""
    setwd("{TM_DIR}"); source("TimeStampFns.R"); suppressMessages(library(glmnet))
    load("data/TMexampleData.Rdata"); set.seed(194)
    train.foldid <- sample(rep(seq(10),length=sum(all.meta$train)))
    all.expr[is.na(all.expr)] <- 0; load("cycling_list.RData")
    cyc <- all.expr[rownames(all.expr) %in% cycling.list,]
    ratio <- apply(cyc,2,function(xx){{tmp <- outer(xx,xx,'-'); tmp[upper.tri(tmp)]}})
    tr <- all.meta$train==1 & !is.na(all.meta$CPhrs)
    fid <- rep(0,length(all.meta$train)); fid[all.meta$train==1] <- train.foldid
    f <- trainTimeStamp(expr=ratio[,tr], subjIDs=all.meta[tr,"ID"], times=all.meta[tr,"CPhrs"], trainFrac=1,
                        recalib=FALSE, a=0.2, s=0.31, foldid=fid[tr], plot=FALSE)
    write.table(data.frame(hours=predTimeStamp(f,newx=ratio,s=0.31)), "{tmp_path}/official.tsv", sep="\\t", quote=F, row.names=F)
    write.table(data.frame(gene=rownames(cyc), cyc[,tr], check.names=FALSE), "{tmp_path}/tr.tsv", sep="\\t", quote=F, row.names=F)
    write.table(data.frame(sample=colnames(cyc)[tr], donor=all.meta$ID[tr], hours=all.meta$CPhrs[tr], foldid=fid[tr]),
                "{tmp_path}/meta.tsv", sep="\\t", quote=F, row.names=F)
    write.table(data.frame(gene=rownames(cyc), cyc, check.names=FALSE), "{tmp_path}/te.tsv", sep="\\t", quote=F, row.names=F)
    write.table(data.frame(sample=colnames(cyc), batch=seq_len(ncol(cyc))), "{tmp_path}/b.tsv", sep="\\t", quote=F, row.names=F)
    """
    subprocess.run(["Rscript", "-e", script], check=True, capture_output=True)
    w = str(HERE / "timemachine.R")
    subprocess.run(["Rscript", w, "fit", str(TM_DIR), f"{tmp_path}/tr.tsv", f"{tmp_path}/meta.tsv", "ratio", "0.2",
                    "0.31", f"{tmp_path}/fit.rds", "194"], check=True, capture_output=True)
    subprocess.run(["Rscript", w, "predict", str(TM_DIR), f"{tmp_path}/fit.rds", f"{tmp_path}/te.tsv",
                    f"{tmp_path}/b.tsv", f"{tmp_path}/pred.tsv"], check=True, capture_output=True)
    off = pd.read_csv(tmp_path / "official.tsv", sep="\t").hours.to_numpy()
    ours = pd.read_csv(tmp_path / "pred.tsv", sep="\t").hours.to_numpy()  # every sample predicted alone
    assert I.circ_err(ours, off).max() < 1e-8
