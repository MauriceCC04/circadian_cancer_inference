"""Unit tests for the one-timed-sample-per-donor brain benchmark."""
import gzip
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import methods as M  # noqa: E402
import brain as B  # noqa: E402


def test_supervised_ref_learns_from_times_and_beats_clock_pca_on_synthetic():
    st = B.synthetic(n=120)
    held = np.isin(st.subject, st.subject[:30])
    tr, te = st.subset(~held), st.subset(held)
    cfg = M.Config()
    errs = {}
    for arm in ("supervised_ref", "clock_pca"):
        th_tr, th_te, _ = B.run_arm(arm, tr, te, cfg)
        sign, rot = M.calibrate(th_tr, tr.hour)
        errs[arm] = np.abs(M.wrap_h(M.to_hours(th_te, sign, rot) - te.hour)).mean()
    assert errs["supervised_ref"] < 2.0 < errs["clock_pca"] + 0.5
    assert errs["supervised_ref"] < errs["clock_pca"]


def test_loader_one_sample_per_donor_and_drops_untimed(tmp_path):
    gsms = [f"GSM{i}" for i in range(8)]
    regions = ["BA11", "BA47"] * 4
    tods = ["-3.5", "-3.5", "10", "10", "", "", "17.25", "17.25"]
    lines = ["!Sample_title\t" + "\t".join(f'"brain_{r}_{i}"' for i, r in enumerate(regions)),
             "!Sample_geo_accession\t" + "\t".join(f'"{g}"' for g in gsms),
             "!Sample_characteristics_ch1\t" + "\t".join(f'"region: {r}"' for r in regions),
             "!Sample_characteristics_ch1\t" + "\t".join(f'"tod: {t}"' if t else '""' for t in tods),
             "!series_matrix_table_begin", '"ID_REF"\t' + "\t".join(f'"{g}"' for g in gsms)]
    for i, g in enumerate(["PER1", "NR1D1", "GENEA"]):
        lines.append(f'"{i}"\t' + "\t".join(f"{7 + 0.1 * j:.2f}" for j in range(8)))
    lines.append("!series_matrix_table_end")
    with gzip.open(tmp_path / "GSE71620_series_matrix.txt.gz", "wt") as fh:
        fh.write("\n".join(lines) + "\n")
    with gzip.open(tmp_path / "GPL11532_family.soft.gz", "wt") as fh:
        fh.write("!platform_table_begin\nID\tgene_assignment\n0\tNM_1 // PER1 // x\n1\tNM_2 // NR1D1 // y\n"
                 "2\tNM_3 // GENEA // z\n!platform_table_end\n")
    st = B.load_gse71620(tmp_path, "BA11")
    assert len(st.subject) == 3 and len(set(st.subject)) == 3
    np.testing.assert_allclose(sorted(st.hour), [10.0, 17.25, 20.5])
    assert st.meta["untimed_dropped"] == 1 and st.meta["tod_key"] == "tod"
