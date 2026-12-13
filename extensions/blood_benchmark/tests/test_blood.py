"""Unit tests for the blood benchmark: calibration, held-out scoring, hybrid on synthetic data,
and the loaders on a small fake GEO series matrix + platform file (fields deliberately out of order)."""
import gzip
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))

import methods as M  # noqa: E402
import loaders as L  # noqa: E402


def test_calibrate_recovers_rotation_and_reflection():
    rng = np.random.default_rng(0)
    hours = rng.uniform(0, 24, 200)
    theta = (-(2 * np.pi * hours / 24) + 1.3) % (2 * np.pi)  # reflected and rotated
    sign, rot = M.calibrate(theta, hours)
    assert np.abs(M.wrap_h(M.to_hours(theta, sign, rot) - hours)).max() < 1e-6


def test_hybrid_beats_two_hours_on_synthetic_and_freezes_on_test():
    syn = M.synthetic()
    dev, r = syn["dev"], M.Reference.fit(syn["reference"])
    people = np.unique(dev.subject)
    te_mask = np.isin(dev.subject, people[:5])
    tr, te = dev.subset(~te_mask), dev.subset(te_mask)
    cfg = M.Config(iterations=3)
    th_tr, th_te, diag = M.hybrid(tr, te, cfg, r)
    sign, rot = M.calibrate(th_tr, tr.hour)
    err = np.abs(M.wrap_h(M.to_hours(th_te, sign, rot) - te.hour))
    assert err.mean() < 2.0
    assert diag["clock_in_readout"] == 0
    # test predictions must not depend on other test people (frozen genes and cosines)
    _, th_te1, _ = M.hybrid(tr, te.subset(te.subject == people[0]), cfg, r)
    np.testing.assert_allclose(th_te1, th_te[te.subject == people[0]], atol=1e-8)


def test_clock_parser_variants():
    assert L._clock("7.5") == 7.5
    assert L._clock("13:30") == 13.5
    assert L._clock("2200") == 22.0
    assert np.isnan(L._clock("NA"))
    with pytest.raises(ValueError):
        L._clock("morning")


def _fake_geo(tmp, n_people=3, hours=(2, 8, 14, 20)):
    gsms, titles, chars = [], [], []
    k = 0
    for p in range(n_people):
        for i, h in enumerate(hours):
            for cond in ("SE", "SR"):
                gsms.append(f"GSM{1000 + k}")
                titles.append(("" if k % 7 == 3 else "Subject_") + f"P{p}_{cond}_T{i + 1}")  # some lack the prefix, as in GEO
                time = "NA" if k == 9 else f"{h:02d}:00"  # GEO records no time for one sample
                fields = [f"timesampletaken: {time}", f"circadianphase: {h - 3}", "hoursawake: 5"]
                if k % 5 == 0:
                    fields = fields[::-1]  # shifted columns: must be parsed by name
                chars.append(fields)
                k += 1
    genes = ["PER1", "PER3", "NR1D1", "GENEA", "GENEB"]
    rng = np.random.default_rng(1)
    lines = ["!Series_title\t\"fake\"",
             "!Sample_title\t" + "\t".join(f'"{t}"' for t in titles),
             "!Sample_geo_accession\t" + "\t".join(f'"{g}"' for g in gsms)]
    for j in range(3):
        lines.append("!Sample_characteristics_ch1\t" + "\t".join(f'"{c[j]}"' for c in chars))
    lines.append("!series_matrix_table_begin")
    lines.append('"ID_REF"\t' + "\t".join(f'"{g}"' for g in gsms))
    for i, g in enumerate(genes):
        for dup in range(2):  # two probes per gene; the higher-mean one is kept
            vals = rng.normal(8 + dup, 0.2, len(gsms))
            if i == 4 and dup == 0:
                vals[0] = np.nan
            lines.append(f'"P{i}_{dup}"\t' + "\t".join("null" if np.isnan(v) else f"{v:.3f}" for v in vals))
    lines.append("!series_matrix_table_end")
    with gzip.open(tmp / "GSE39445_series_matrix.txt.gz", "wt") as fh:
        fh.write("\n".join(lines) + "\n")
    plat = ["^PLATFORM = GPL15331", "!platform_table_begin", "ID\tSPOT_ID\tGENE_SYMBOL"]
    plat += [f"P{i}_{d}\tx\t{g}" for i, g in enumerate(genes) for d in range(2)]
    plat += ["P9_0\tx\tA///B", "!platform_table_end"]
    with gzip.open(tmp / "GPL15331_family.soft.gz", "wt") as fh:
        fh.write("\n".join(plat) + "\n")
    return len(gsms)


def test_gse39445_loader_parses_by_name(tmp_path):
    n = _fake_geo(tmp_path)
    s = L.load_gse39445(tmp_path)
    # one sample misses 1 of 10 probes (> 5%) and is dropped; the probe itself (1/24 missing) is kept
    assert s.x.shape == (n - 2, 5) and s.meta["samples_dropped"] == 1
    assert s.meta["untimed_dropped"] == ["GSM1009"] and len(s.hour) == n - 2
    assert set(np.unique(s.condition)) == {"control", "sleep_restriction"}
    assert set(np.unique(s.subject)) == {"P0", "P1", "P2"}
    assert sorted(np.unique(s.hour)) == [2, 8, 14, 20]
    np.testing.assert_allclose(s.meta["circadian_phase"], s.hour - 3)
    assert s.meta["platform_symbol_column"] == "GENE_SYMBOL"
    # natural log of the higher-mean probe (~9 log2)
    assert 5.5 < s.x["PER1"].mean() < 6.8
    assert np.isfinite(s.x.to_numpy()).all()
