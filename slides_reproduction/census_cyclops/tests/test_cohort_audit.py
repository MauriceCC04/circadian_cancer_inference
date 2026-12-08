"""Source identifiability and selection diagnostics, on artificial cells only."""
from pathlib import Path
import tempfile
import unittest

import numpy as np
import pandas as pd

from census_cyclops.cohort import write_synthetic_fixture
from census_cyclops.cohort_audit import describe_cohort, panel_eligibility, run
from census_cyclops.pipeline import load_config


def observations():
    return pd.DataFrame({
        "cell_id": [f"cell_{i}" for i in range(8)],
        "dataset_id": ["n1", "n1", "n2", "n2", "m1", "m1", "m1", "m1"],
        "collection_id": ["n"] * 4 + ["m"] * 4,
        "donor_key": ["n::one", "n::one", "n::one", "", "m::one", "m::one", "m::two", "m::two"],
        "cell_type": ["basal cell"] * 4 + ["malignant cell"] * 4,
        "normal_pool": [True] * 4 + [False] * 4,
        "raw_sum": np.arange(8) * 100 + 1000,
        "assay": ["10x 3' v3"] * 8,
    })


class CohortAuditTests(unittest.TestCase):
    def test_source_confounding_matches_exact_design_rank(self):
        obs = observations()
        summary, tables, donor_review, _ = describe_cohort(obs)
        for source in ("dataset_id", "collection_id"):
            report = summary["source_overlap"][source]
            design = np.column_stack([pd.get_dummies(obs[source]).to_numpy(float), ~obs.normal_pool])
            self.assertEqual(np.linalg.matrix_rank(design), report["source_intercept_plus_condition_design_rank"])
            self.assertEqual(report["shared_sources"], 0)
            self.assertFalse(report["malignancy_coefficient_identifiable_with_source_intercepts"])
            self.assertEqual(tables[source].normal_cells.sum(), 4)
            self.assertEqual(tables[source].malignant_cells.sum(), 4)
        self.assertEqual(summary["cells_without_known_donor"], 1)
        self.assertEqual(summary["donor_labels_spanning_datasets"], 1)
        self.assertEqual(donor_review.cells.tolist(), [3])
        self.assertFalse(summary["repeated_cell_identity_resolved_by_this_audit"])

    def test_overlap_does_not_imply_biology_or_verified_donor_identity(self):
        obs = observations()
        obs.loc[4, ["dataset_id", "collection_id", "donor_key"]] = ["n1", "n", "n::new"]
        summary, _, _, _ = describe_cohort(obs)
        for source in ("dataset_id", "collection_id"):
            report = summary["source_overlap"][source]
            design = np.column_stack([pd.get_dummies(obs[source]).to_numpy(float), ~obs.normal_pool])
            self.assertEqual(report["source_intercept_plus_condition_design_rank"], np.linalg.matrix_rank(design))
            self.assertEqual(report["shared_sources"], 1)
            self.assertTrue(report["malignancy_coefficient_identifiable_with_source_intercepts"])
        self.assertFalse(summary["circadian_time_or_clock_function_validated"])
        self.assertFalse(summary["donor_identity_verified_by_this_audit"])

    def test_fixed_panel_eligibility_separates_selection_from_missing_measurement(self):
        obs = observations()
        # Only two of four normal and three of four malignant cells are core-eligible.
        counts = np.array([[1, 0, 0], [0, 0, 3], [0, 0, 0], [1, 1, 0],
                           [0, 1, 0], [0, 0, 2], [3, 1, 0], [0, 2, 0]])
        cfg = {"core_panel": ["A", "B"], "expanded_panel": ["A", "B", "C", "unmeasured"]}
        rows, sources, depth, meta = panel_eligibility(obs, counts, ["A", "B", "C"], cfg)
        get = rows.set_index(["population", "selection"]).selected_cells
        self.assertEqual(get["epithelial_all", "core"], 2)
        self.assertEqual(get["epithelial_all", "expanded"], 3)
        self.assertEqual(get["malignant", "common_eligible"], 3)
        self.assertEqual(get["malignant", "expanded_only"], 1)
        self.assertEqual(get["epithelial_all", "neither"], 1)
        self.assertEqual(meta["unavailable_features"]["expanded"], ["unmeasured"])
        for field, group in sources.groupby("source_field"):
            self.assertEqual(group.input_cells.sum(), 8)
            self.assertEqual(group.common_eligible_cells.sum(), 5)
        excluded = depth.query("population == 'malignant' and panel == 'core' and selection == 'excluded_zero_panel'")
        self.assertEqual(excluded.raw_sum_median.iloc[0], 1500)

    def test_bad_observation_identity_and_truthy_strings_rejected(self):
        obs = observations()
        obs["normal_pool"] = obs.normal_pool.astype(str)
        with self.assertRaisesRegex(ValueError, "validated boolean"):
            describe_cohort(obs)

    def test_panel_selection_can_remove_all_within_source_overlap(self):
        obs = observations()
        obs.loc[4, ["dataset_id", "collection_id", "donor_key"]] = ["n1", "n", "n::new"]
        counts = np.ones((8, 3))
        counts[4, :2] = 0
        cfg = {"core_panel": ["A", "B"], "expanded_panel": ["A", "B", "C"]}
        pre, _, _, _ = describe_cohort(obs)
        _, _, _, post = panel_eligibility(obs, counts, ["A", "B", "C"], cfg)
        self.assertEqual(pre["source_overlap"]["dataset_id"]["shared_sources"], 1)
        reports = post["source_overlap_after_panel_eligibility"]
        self.assertEqual(reports["core"]["dataset_id"]["shared_sources"], 0)
        self.assertEqual(reports["expanded"]["dataset_id"]["shared_sources"], 1)
        counts[:, :2] = 0
        _, _, _, post = panel_eligibility(obs, counts, ["A", "B", "C"], cfg)
        self.assertEqual(post["source_overlap_after_panel_eligibility"]["core"]["dataset_id"]["status"],
                         "insufficient_comparison_groups")
        obs = observations()
        obs.loc[0, "cell_id"] = obs.cell_id.iloc[1]
        with self.assertRaisesRegex(ValueError, "unique"):
            describe_cohort(obs)

    def test_full_and_metadata_only_audits_verify_different_evidence(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            cfg = load_config()
            genes = list(dict.fromkeys(cfg["core_text_sensitivity_panel"] + cfg["expanded_panel"]))
            obs = observations().drop(columns=["cell_id", "donor_key", "normal_pool"])
            obs["donor_id"] = ["001"] * 4 + ["002"] * 4
            write_synthetic_fixture(root / "frozen", obs, np.ones((8, len(genes))), genes)
            with self.assertRaises(ValueError):
                run(root / "frozen", root / "not_allowed")
            full = run(root / "frozen", root / "full", allow_synthetic=True)
            self.assertEqual(full["evidence_kind"], "synthetic_fixture")
            self.assertTrue(full["counts_and_embedded_axes_verified"])
            self.assertTrue((root / "full" / "panel_eligibility.tsv").is_file())
            with self.assertRaises(FileExistsError):
                run(root / "frozen", root / "full", allow_synthetic=True)
            (root / "frozen" / "counts.npz").unlink()
            metadata = run(root / "frozen", root / "metadata", metadata_only=True, allow_synthetic=True)
            self.assertFalse(metadata["counts_and_embedded_axes_verified"])
            self.assertFalse(metadata["panel_eligibility_audited"])
            self.assertFalse((root / "metadata" / "panel_eligibility.tsv").exists())
            self.assertEqual(full["source_overlap"], metadata["source_overlap"])


if __name__ == "__main__":
    unittest.main()
