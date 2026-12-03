"""Synthetic regression checks for the shared legacy sampling correction."""
import sys
import unittest
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from analyze_single_cell import cap_by_sample


def population(sample, size, group):
    return pd.DataFrame({"sample_id": sample,
                         "cell_id": [f"{sample}:{i:05d}" for i in range(size)],
                         "group": group})


class StableSampleCapTests(unittest.TestCase):
    def test_all_500_malignant_cells_survive_reference_change(self):
        tumor = population("tumor_1", 1200, "malignant")
        a = pd.concat([population("normal_A", 1500, "normal"), tumor], ignore_index=True)
        b = pd.concat([population("normal_B", 750, "normal"), tumor], ignore_index=True)
        got_a, got_b = (cap_by_sample(frame, 500, 321) for frame in (a, b))
        ids_a = set(got_a.loc[got_a.group == "malignant", "cell_id"])
        ids_b = set(got_b.loc[got_b.group == "malignant", "cell_id"])
        self.assertEqual(len(ids_a), 500)
        self.assertEqual(ids_a, ids_b)

    def test_input_order_and_dataframe_index_do_not_change_selection(self):
        frame = pd.concat([population("normal", 900, "normal"),
                           population("tumor", 1200, "malignant")], ignore_index=True)
        permuted = frame.sample(frac=1, random_state=917).reset_index(drop=True)
        permuted.index = [0] * len(permuted)
        pd.testing.assert_frame_equal(cap_by_sample(frame, 500, 321),
                                      cap_by_sample(permuted, 500, 321))

    def test_small_sample_is_retained_and_unrelated_sample_is_inert(self):
        small = population("small", 37, "normal")
        alone = cap_by_sample(small, 500, 321)
        combined = cap_by_sample(pd.concat([small, population("other", 1000, "normal")]), 500, 321)
        self.assertEqual(set(alone.cell_id), set(combined.loc[combined.sample_id == "small", "cell_id"]))
        self.assertEqual(len(alone), 37)

    def test_rejects_duplicate_identity(self):
        frame = population("sample", 10, "normal")
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            cap_by_sample(pd.concat([frame, frame.iloc[:1]]), 5, 321)


if __name__ == "__main__":
    unittest.main()
