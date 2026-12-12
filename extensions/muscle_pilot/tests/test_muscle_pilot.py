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

    def test_symbol_map_strips_versions(self):
        import pandas as pd
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "hgnc.tsv"
            pd.DataFrame(dict(symbol=["ARNTL"], ensembl_gene_id=["ENSG00000133794"])).to_csv(p, sep="\t", index=False)
            self.assertEqual(mp.human_data.read_symbol_map(p)["ENSG00000133794"], "ARNTL")

    @unittest.skipUnless(shutil.which("Rscript") and CHIRAL_R.exists(), "needs Rscript and CHIRAL.R (fetch_extra.sh)")
    def test_chiral_recovers_synthetic_order(self):
        folds = mp.chiral_folds(self.t, "raw", "chiral_crg", mp.CHIRAL_CRG + ["NFIL3", "CLOCK"], 1, CHIRAL_R, "Rscript")
        summary, _ = mp.hs.score(self.t, folds, permutations=19, seed=1)
        self.assertLess(summary.mae_hours.iloc[0], 1.5)
        self.assertEqual(summary.permutation_p.iloc[0], 0.05)


if __name__ == "__main__":
    unittest.main()
