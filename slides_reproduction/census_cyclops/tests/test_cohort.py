"""Meaningful cohort correctness gates; all data below are explicit synthetic fixtures."""

from copy import deepcopy
import json
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest

import numpy as np
import pandas as pd

from census_cyclops import cohort


def dataset_fixture():
    return pd.DataFrame({
        "dataset_id": ["synthetic_a", "synthetic_b", "synthetic_c"],
        "dataset_version_id": ["version_a", "version_b", "version_c"],
        "collection_id": ["collection_ab", "collection_ab", "collection_c"],
        "dataset_soma_joinid": [17, 91, 4],
    })


def observation_fixture():
    return pd.DataFrame({
        "soma_joinid": [12, 4, 33, 65, 81, 24, 57, 78],
        "dataset_id": ["synthetic_a", "synthetic_a", "synthetic_b", "synthetic_c", "synthetic_a", "synthetic_a", "synthetic_a", "synthetic_a"],
        "donor_id": ["D1", "D2", "D1", "unknown", "D3", "D4", "D5", "D6"],
        "cell_type": ["malignant cell", "basal cell", "basal cell", "lactocyte", "basal cell", "basal cell", "basal cell", "basal cell"],
        "disease": ["breast carcinoma", "normal", "normal", "normal", "normal || breast carcinoma", "normal", "normal", "normal"],
        "tissue": ["breast"] * 8,
        "tissue_general": ["breast"] * 8,
        "assay": ["10x 3' v3"] * 5 + ["Smart-seq2", "10x 3' v3", "10x 3' v3"],
        "is_primary_data": [True] * 6 + [False, True],
        "raw_sum": [100] * 7 + [0],
        "nnz": [50] * 8,
    })


class CohortTests(unittest.TestCase):
    def setUp(self):
        self.spec = cohort.read_spec()

    def test_multidisease_and_assay_confounders_do_not_enter_healthy_reference(self):
        selected, excluded = cohort.select_cohort(observation_fixture(), dataset_fixture(), self.spec)
        self.assertEqual(selected.soma_joinid.tolist(), [4, 12, 33, 65])
        self.assertEqual(int(selected.normal_pool.sum()), 3)
        self.assertEqual(len(selected), selected.cell_id.nunique())
        reasons = excluded.set_index("soma_joinid").exclusion_reason
        self.assertEqual(reasons[81], "nonmalignant_cell_not_healthy_normal_disease")
        self.assertEqual(reasons[24], "assay_outside_declared_umi_families")
        self.assertEqual(reasons[57], "not_primary_data")
        self.assertEqual(reasons[78], "nonpositive_whole_transcriptome_raw_sum")

    def test_unknown_donors_remain_unknown_and_dataset_is_never_sample(self):
        selected, _ = cohort.select_cohort(observation_fixture(), dataset_fixture(), self.spec)
        by_id = selected.set_index("soma_joinid")
        self.assertEqual(by_id.loc[12, "donor_key"], "collection_ab::D1")
        self.assertEqual(by_id.loc[33, "donor_key"], "collection_ab::D1")
        self.assertTrue(by_id.loc[12, "donor_cross_dataset_ambiguity"])
        self.assertTrue(by_id.loc[33, "donor_cross_dataset_ambiguity"])
        self.assertEqual(by_id.loc[65, "donor_key"], "")
        self.assertFalse(by_id.loc[65, "donor_known"])
        self.assertTrue(selected.sample_key.eq("").all())
        self.assertFalse(selected.sample_identity_verified.any())

    def test_missing_dataset_version_and_duplicate_cells_prevent_freeze(self):
        with self.assertRaisesRegex(cohort.CohortError, "missing required columns"):
            cohort.select_cohort(observation_fixture(), dataset_fixture().drop(columns="dataset_version_id"), self.spec)
        obs = observation_fixture()
        obs.loc[1, "soma_joinid"] = obs.loc[0, "soma_joinid"]
        with self.assertRaisesRegex(cohort.CohortError, "duplicated observation"):
            cohort.select_cohort(obs, dataset_fixture(), self.spec)

    def test_build_must_be_pinned_and_no_count_matching(self):
        for bad in ["stable", "latest"]:
            spec = deepcopy(self.spec)
            spec["census_version"] = bad
            with self.assertRaises(cohort.CohortError):
                cohort.read_spec(spec)
        spec = deepcopy(self.spec)
        spec["count_matching_or_subsampling"] = True
        with self.assertRaises(cohort.CohortError):
            cohort.read_spec(spec)
        query = cohort.metadata_query(self.spec)
        self.assertIn("is_primary_data == True", query)
        self.assertNotIn("disease ==", query)

    def test_freeze_requires_actual_provenance_and_detects_source_changes(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            with self.assertRaisesRegex(cohort.CohortError, "completed metadata bundle"):
                cohort.freeze_cohort(root / "missing", self.spec, root / "frozen")
            cohort.write_metadata_bundle(
                observation_fixture(), dataset_fixture(), root / "metadata", self.spec,
                evidence_kind="synthetic_fixture",
            )
            with (root / "metadata" / "datasets.tsv").open("a") as f:
                f.write("\n")
            with self.assertRaisesRegex(cohort.CohortError, "Missing or altered"):
                cohort.freeze_cohort(root / "metadata", self.spec, root / "frozen")

    def test_duplicate_symbol_requires_explicit_unambiguous_feature_id(self):
        var = pd.DataFrame({"soma_joinid": [15, 2, 9], "feature_id": ["ID1", "ID2", "ID3"], "feature_name": ["ARNTL", "ARNTL", "CLOCK"]})
        with self.assertRaisesRegex(cohort.CohortError, "Ambiguous symbol ARNTL"):
            cohort.resolve_features(var, ["ARNTL", "CLOCK"])
        mapped = cohort.resolve_features(var, ["ARNTL", "CLOCK"], {"ARNTL": "ID2"})
        self.assertEqual(mapped.feature_id.tolist(), ["ID2", "ID3"])
        with self.assertRaises(cohort.CohortError):
            cohort.resolve_features(var, ["TIPIN"])
        dropped = cohort.resolve_features(var, ["TIPIN"], missing_policy="drop-features")
        self.assertEqual(dropped.mapping_status.iloc[0], "absent_feature_dropped")

    def test_presence_uses_joinids_and_does_not_conflate_absence_with_zero(self):
        sources = dataset_fixture().iloc[:2]
        var = pd.DataFrame({"soma_joinid": [900, 8], "feature_id": ["ID9", "ID8"], "feature_name": ["ARNTL", "CLOCK"]})
        mapping = cohort.resolve_features(var, ["ARNTL", "CLOCK"])
        entries = pd.DataFrame({"soma_dim_0": [17, 91, 91], "soma_dim_1": [900, 900, 8], "soma_data": [True, True, True]})
        result = cohort.presence_table(sources, mapping, entries)
        unavailable = result.loc[~result.present_in_source]
        self.assertEqual(unavailable[["dataset_id", "gene"]].values.tolist(), [["synthetic_a", "CLOCK"]])
        self.assertEqual(unavailable.status.iloc[0], "absent_or_unavailable_in_source")

    def test_census_query_axis_order_is_aligned_by_identity(self):
        adata = SimpleNamespace(
            obs=pd.DataFrame({"soma_joinid": [40, 10]}),
            var=pd.DataFrame({"feature_id": ["B", "A"]}),
            X=np.array([[4, 3], [2, 1]], dtype=float),
        )
        result = cohort._aligned_chunk(adata, np.array([10, 40]), ["A", "B"])
        np.testing.assert_array_equal(result, [[1, 2], [3, 4]])
        with self.assertRaises(cohort.CohortError):
            cohort._aligned_chunk(adata, np.array([10, 41]), ["A", "B"])

    def test_synthetic_end_to_end_has_integrity_and_cannot_claim_biological(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            obs = pd.DataFrame({"soma_joinid": [20, 1], "cell_type": ["malignant cell", "basal cell"], "donor_id": ["D1", ""], "raw_sum": [100, 200]})
            cohort.write_synthetic_fixture(root, obs, np.array([[7, 3], [1, 9]]), ["ARNTL", "CLOCK"])
            with self.assertRaisesRegex(cohort.CohortError, "Synthetic fixture"):
                cohort.load_frozen(root)
            loaded, X, genes, metadata = cohort.load_frozen(root, allow_synthetic=True)
            self.assertEqual(loaded.soma_joinid.tolist(), [1, 20])
            np.testing.assert_array_equal(X, [[1, 9], [7, 3]])
            self.assertEqual(loaded.normal_pool.tolist(), [True, False])
            self.assertEqual(loaded.raw_sum.tolist(), [200, 100])
            self.assertEqual(loaded.donor_key.iloc[0], "")
            self.assertEqual(metadata["evidence_kind"], "synthetic_fixture")
            self.assertEqual(genes, ["ARNTL", "CLOCK"])
            # Even a recomputed file hash must not make mismatched embedded row
            # identities acceptable: this tests the independent identity gate.
            with np.load(root / "counts.npz", allow_pickle=False) as data:
                arrays = dict(data)
            arrays["cell_id"] = arrays["cell_id"][::-1]
            np.savez_compressed(root / "counts.npz", **arrays)
            manifest = json.loads((root / "export.json").read_text())
            manifest["files"]["counts.npz"] = cohort.sha256_file(root / "counts.npz")
            (root / "export.json").write_text(json.dumps(manifest))
            with self.assertRaisesRegex(cohort.CohortError, "row identities/order"):
                cohort.load_frozen(root, allow_synthetic=True)

    def test_panel_totals_cannot_masquerade_as_whole_transcriptome_counts(self):
        obs = pd.DataFrame({"raw_sum": [10, 100]})
        with self.assertRaisesRegex(cohort.CohortError, "Panel count sum exceeds"):
            cohort._validate_count_array(np.array([[7, 7], [2, 3]]), obs, ["A", "B"])

    def test_numeric_looking_donor_labels_keep_leading_zeros_on_disk(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            obs = pd.DataFrame({"cell_type": ["malignant cell", "basal cell"], "donor_id": ["001", "002"], "raw_sum": [100, 100]})
            cohort.write_synthetic_fixture(root, obs, np.array([[1], [2]]), ["ARNTL"])
            loaded, _, _, _ = cohort.load_frozen(root, allow_synthetic=True)
            self.assertEqual(loaded.donor_id.tolist(), ["001", "002"])
            self.assertTrue(loaded.donor_key.str.endswith(("::001", "::002")).all())


if __name__ == "__main__":
    unittest.main()
