import gzip
import sys
import unittest
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))

import human_data  # noqa: E402
import human_transfer as ht  # noqa: E402


def human_transfer_pd():
    return ht.pd


class TestReference(unittest.TestCase):
    def setUp(self):
        self.sets = human_data.synthetic(seed=3)
        self.universe = list(self.sets["epidermis"].x.columns)

    def test_fixed_effects_cosinor_recovers_peak(self):
        ref = ht.harmonic_reference(self.sets["muscle"], self.universe)
        rhythmic = ref[ref.partial_r2 > 0.5]
        self.assertGreater(len(rhythmic), 20)
        # muscle rhythms are offset by -1.5 h in the generator; epidermis by 0
        epi = ht.harmonic_reference(self.sets["epidermis"], self.universe).loc[rhythmic.index]
        gap = np.angle(np.mean(np.exp(1j * ht.W * (rhythmic.peak_hours - epi.peak_hours)))) / ht.W
        self.assertAlmostEqual(gap, -1.5, delta=0.4)

    def test_within_tissue_loso_and_cross_tissue_bias(self):
        per, _ = ht.run_design(self.sets, "within", ("dermis",), "dermis", self.universe, 0.3)
        per2, _ = ht.run_design(self.sets, "cross", ("epidermis",), "dermis", self.universe, 0.3)
        s = ht.summarise(ht.pd.concat([per, per2]), permutations=19, seed=1).set_index(["design", "panel", "estimator"])
        self.assertLess(s.loc[("within", "top30", "anchored"), "mae_hours"], 1.2)
        # dermis peaks 1 h after epidermis, so an epidermis reference reads dermis about 1 h early
        self.assertAlmostEqual(s.loc[("cross", "top30", "anchored"), "bias_hours"], -1.0, delta=0.5)

    def test_loso_excludes_target_subject_from_reference(self):
        per, used = ht.run_design(self.sets, "cross", ("epidermis",), "dermis", self.universe, 0.3)
        self.assertEqual(set(used.fold), set(self.sets["dermis"].subject))


class TestSubjectMatch(unittest.TestCase):
    def test_dermis_subjects_matched_to_epidermis_by_expression(self):
        sets = human_data.synthetic(seed=11)
        d = sets["dermis"]
        d.subject = np.array([str(int(s) + 900) for s in d.subject])  # GEO-style different numbering
        best, r, margin = human_data.match_subjects(sets["epidermis"], d)
        self.assertTrue(best.is_unique)
        self.assertTrue(all(best[s] == str(int(s) - 900) for s in best.index))
        self.assertGreater(margin.min(), 0.1)


class TestParsers(unittest.TestCase):
    def test_muscle_prefers_exon_columns(self):
        tmp = Path("muscle_tmp")
        tmp.mkdir(exist_ok=True)
        cols = []
        for kind in ("Intron", "Exon"):
            cols += [f"{kind}_{s}_S{k}_{h:02d}.00" for s in (15, 16, 17, 18, 19, 20, 21, 22) for k, h in enumerate((12, 16, 20, 0, 4, 8), 1)]
        rng = np.random.default_rng(0)
        table = human_transfer_pd().DataFrame(rng.poisson(50, (5, len(cols))), index=list("ABCDE"), columns=cols)
        table.to_csv(tmp / "c.txt.gz", sep="\t")
        with gzip.open(tmp / "m.txt.gz", "wt") as fh:
            fh.write("!Sample_title\t\"15_S1_12:00\"\n!Sample_geo_accession\t\"GSM1\"\n")
        t = human_data.read_muscle(tmp / "c.txt.gz", tmp / "m.txt.gz")
        self.assertEqual(len(t.x), 48)
        self.assertIn("Exon", t.source)
        self.assertEqual(sorted(set(t.hour)), [0, 4, 8, 12, 16, 20])
        for f in tmp.iterdir():
            f.unlink()
        tmp.rmdir()

    def test_series_matrix_and_skin_titles(self):
        tmp = Path(self.id().replace(".", "_"))
        tmp.mkdir(exist_ok=True)
        gsm = [f"GSM{i}" for i in range(64)]
        titles = [f"GSS0392_{100 + i // 4}_M_{[0, 600, 1200, 1800][i % 4]}" for i in range(64)]
        lines = ["!Series_title\t\"x\"", "!Sample_title\t" + "\t".join(f'"{t}"' for t in titles),
                 "!Sample_geo_accession\t" + "\t".join(f'"{g}"' for g in gsm), "!series_matrix_table_begin",
                 "\"ID_REF\"\t" + "\t".join(f'"{g}"' for g in gsm)]
        lines += [f'"p{k}"\t' + "\t".join(str(5 + k + 0.01 * i) for i in range(64)) for k in range(3)]
        lines.append("!series_matrix_table_end")
        with gzip.open(tmp / "m.txt.gz", "wt") as fh:
            fh.write("\n".join(lines) + "\n")
        with gzip.open(tmp / "p.soft.gz", "wt") as fh:
            fh.write("!platform_table_begin\nID\tGene Symbol\np0\tPER1\np1\tPER1\np2\tA /// B\n!platform_table_end\n")
        t = human_data.read_skin("epidermis", tmp / "m.txt.gz", tmp / "p.soft.gz")
        self.assertEqual(list(t.x.columns), ["PER1"])
        self.assertAlmostEqual(t.x.iloc[0, 0], 6 * np.log(2), places=6)  # p1 has the higher mean
        self.assertEqual(sorted(set(t.hour)), [0, 6, 12, 18])
        self.assertEqual(len(set(t.subject)), 16)
        # dermis-style: time only in the characteristics, female titles mixed in
        titles2 = [f"GSS2207_{1000 + i // 4} M_D" for i in range(64)]
        titles2[0] = "GSS1340_271_F_CD"
        times = ["6am", "12pm", "6pm", "12am"]
        lines2 = ["!Sample_title\t" + "\t".join(f'"{t}"' for t in titles2),
                  "!Sample_geo_accession\t" + "\t".join(f'"{g}"' for g in gsm),
                  "!Sample_characteristics_ch1\t" + "\t".join(f'"time of biopsy: {times[i % 4]}"' for i in range(64))]
        lines2 += lines[3:]
        with gzip.open(tmp / "d.txt.gz", "wt") as fh:
            fh.write("\n".join(lines2) + "\n")
        d = human_data.read_skin("dermis", tmp / "d.txt.gz", tmp / "p.soft.gz")
        self.assertEqual(len(d.x), 63)
        self.assertEqual(sorted(set(d.hour)), [0, 6, 12, 18])
        for f in tmp.iterdir():
            f.unlink()
        tmp.rmdir()


if __name__ == "__main__":
    unittest.main()
