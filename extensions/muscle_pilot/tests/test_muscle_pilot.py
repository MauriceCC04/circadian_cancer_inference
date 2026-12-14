import shutil
import sys
import unittest
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))

import muscle_pilot as mp  # noqa: E402

CHIRAL_R = mp.human_data.DATA / "CHIRAL.R"


class TestMusclePilot(unittest.TestCase):
    def setUp(self):
        self.t = mp.human_data.synthetic(seed=11)["muscle"]

    def test_thinning_keeps_men_and_three_equally_spaced_times(self):
        t = mp.thin(self.t, mp.DESIGNS["thin_a"])
        self.assertEqual(sorted(set(np.round(t.hour) % 24)), [4.0, 12.0, 20.0])
        self.assertEqual(set(t.subject), set(self.t.subject))

    def test_symbol_map_uses_repo_names(self):
        import pandas as pd
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "hgnc.tsv"
            pd.DataFrame(dict(symbol=["BMAL1", "PER2"], ensembl_gene_id=["ENSG00000133794", "ENSG00000132326"])).to_csv(
                p, sep="\t", index=False)
            m = mp.human_data.read_symbol_map(p)
            self.assertEqual(m["ENSG00000133794"], "ARNTL")  # HGNC's BMAL1 back to the repo's ARNTL
            self.assertEqual(m["ENSG00000132326"], "PER2")

    def test_logged_muscle_values_are_not_relogged(self):
        import pandas as pd
        logged = pd.DataFrame({"a": [-2.0, 5.0], "b": [-1.0, 6.0]})
        out = mp.human_data._muscle_to_ln(logged)
        self.assertFalse(out.isna().any().any())
        np.testing.assert_allclose(out.to_numpy(), logged.to_numpy() * np.log(2))
        counts = pd.DataFrame({"a": [0.0, 100.0], "b": [3.0, 50.0]})
        np.testing.assert_allclose(mp.human_data._muscle_to_ln(counts).to_numpy(), np.log(counts.to_numpy() + 1))

    @unittest.skipUnless(shutil.which("Rscript") and CHIRAL_R.exists(), "needs Rscript and CHIRAL.R (fetch_extra.sh)")
    def test_chiral_recovers_synthetic_order(self):
        folds = mp.chiral_folds(self.t, "raw", "chiral_crg", mp.CHIRAL_CRG + ["NFIL3", "CLOCK"], 1, CHIRAL_R, "Rscript")
        summary, _ = mp.hs.score(self.t, folds, permutations=19, seed=1)
        self.assertLess(summary.mae_hours.iloc[0], 1.5)
        self.assertEqual(summary.permutation_p.iloc[0], 0.05)


if __name__ == "__main__":
    unittest.main()
