"""Contract checks for the fixed-cell graph/model panel factorial control."""
from copy import deepcopy
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

from census_cyclops import matched_panel as matched
from census_cyclops import pipeline
from census_cyclops.cohort import write_synthetic_fixture
from census_cyclops.robustness_checkpoint import CheckpointError


class MatchedGraphTests(unittest.TestCase):
    def setUp(self):
        self.genes = ["a", "b", "c", "d"]
        self.cfg = {"core_panel": ["a", "b"], "expanded_panel": self.genes,
                    "knn": {"k": 3, "anchor_cap": 6, "seed": 11,
                            "scope": "population", "undersized": "error", "query_chunk": 4,
                            "reference_chunk": 5}}
        self.obs = pd.DataFrame({"cell_id": [f"cell:{i:03}" for i in range(12)],
                                 "cell_type": "basal cell", "normal_pool": True,
                                 "dataset_id": "fixture", "donor_key": ["d1"] * 6 + ["d2"] * 6,
                                 "raw_sum": 10000.})
        self.x = np.random.default_rng(7).uniform(.1, 5., (12, 4))
        self.x[0, :2] = 0.
        self.x[1, :] = 0.

    def test_fixed_eligibility_and_anchors_equivalent_to_original_aggregation(self):
        graphs, audit, summary, panels = matched.prepare_matched_graphs(
            self.x, self.obs, self.genes, self.cfg, "epithelial_all")
        self.assertEqual(summary["native_core_eligible_cells"], 10)
        self.assertEqual(summary["native_expanded_eligible_cells"], 11)
        self.assertEqual(summary["common_eligible_cells"], 10)
        self.assertFalse(summary["isolated_selection_effect_estimated"])
        self.assertFalse(audit.loc[audit.cell_id.eq("cell:000"), "common_eligible"].iloc[0])
        keep = audit.common_eligible.to_numpy()
        for name in matched.PANELS:
            graph = graphs[name]
            original = pipeline.prepare_population(self.x[keep], self.obs.loc[keep], self.genes,
                panels[name], "epithelial_all", "expanded_minibulk", self.cfg)
            np.testing.assert_array_equal(graph["neighborhoods"].neighbors, original["neighborhoods"].neighbors)
            np.testing.assert_array_equal(graph["X"], original["X"])
            np.testing.assert_array_equal(graph["neighborhoods"].reference_obs.cell_id, self.obs.loc[keep].cell_id)
        np.testing.assert_array_equal(graphs["core"]["obs"].cell_id, graphs["expanded"]["obs"].cell_id)
        for graph in graphs.values():
            core = matched.prepared_for_model(graph, panels["core"], self.genes)
            expanded = matched.prepared_for_model(graph, panels["expanded"], self.genes)
            self.assertIs(core["X"], expanded["X"])
            self.assertIs(core["neighborhoods"], expanded["neighborhoods"])
            self.assertEqual(core["columns"], [0, 1])
            self.assertEqual(expanded["columns"], [0, 1, 2, 3])

    def test_graph_uses_only_its_panel_and_sampling_is_order_invariant(self):
        original, _, _, _ = matched.prepare_matched_graphs(self.x, self.obs, self.genes, self.cfg, "epithelial_all")
        changed = self.x.copy()
        changed[2:, 2:] = np.random.default_rng(99).uniform(1., 100., (10, 2))
        revised, _, _, _ = matched.prepare_matched_graphs(changed, self.obs, self.genes, self.cfg, "epithelial_all")
        np.testing.assert_array_equal(original["core"]["neighborhoods"].neighbors, revised["core"]["neighborhoods"].neighbors)
        np.testing.assert_array_equal(original["core"]["X"][:, :2], revised["core"]["X"][:, :2])
        self.assertFalse(np.array_equal(original["expanded"]["neighborhoods"].neighbors,
                                       revised["expanded"]["neighborhoods"].neighbors))
        reverse, _, _, _ = matched.prepare_matched_graphs(self.x[::-1], self.obs.iloc[::-1], self.genes,
                                                        self.cfg, "epithelial_all")
        for name in matched.PANELS:
            np.testing.assert_array_equal(original[name]["neighborhoods"].neighbors, reverse[name]["neighborhoods"].neighbors)
            np.testing.assert_array_equal(original[name]["obs"].cell_id, reverse[name]["obs"].cell_id)

    def test_k_and_population_scope_are_explicit_and_never_reduced(self):
        cfg = deepcopy(self.cfg)
        cfg["knn"]["k"] = 11
        with self.assertRaisesRegex(ValueError, "insufficient for k=11"):
            matched.prepare_matched_graphs(self.x, self.obs, self.genes, cfg, "epithelial_all")
        cfg["knn"]["undersized"] = "reduce"
        with self.assertRaisesRegex(ValueError, "never reduced"):
            matched.prepare_matched_graphs(self.x, self.obs, self.genes, cfg, "epithelial_all")
        cfg = deepcopy(self.cfg)
        cfg["knn"]["scope"] = "donor"
        with self.assertRaisesRegex(ValueError, "population-scoped"):
            matched.prepare_matched_graphs(self.x, self.obs, self.genes, cfg, "epithelial_all")

    def test_graph_checkpoints_reject_changed_membership_inventory_and_path(self):
        graphs, audit, summary, _ = matched.prepare_matched_graphs(self.x, self.obs, self.genes,
                                                                self.cfg, "epithelial_all")
        identity = {"fixture": True}
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp) / "graphs"
            matched._save_graphs(root, graphs, audit, summary, identity)
            reloaded, _ = matched._load_graphs(root, identity, self.genes)
            for name in matched.PANELS:
                np.testing.assert_array_equal(graphs[name]["neighborhoods"].neighbors,
                                              reloaded[name]["neighborhoods"].neighbors)
            with self.assertRaisesRegex(ValueError, "identity differs"):
                matched._load_graphs(root, {"fixture": False}, self.genes)
            (root / "extra.txt").write_text("unexpected")
            with self.assertRaisesRegex(ValueError, "inventory changed"):
                matched._load_graphs(root, identity, self.genes)
            (root / "extra.txt").unlink()
            (root / "core/neighborhoods.npz").write_bytes(b"changed")
            with self.assertRaisesRegex(ValueError, "missing or altered"):
                matched._load_graphs(root, identity, self.genes)


class MatchedRunTests(unittest.TestCase):
    def fixture(self, root):
        cfg = pipeline.load_config()
        cfg["knn"].update(k=5, anchor_cap=12, reference_chunk=7, query_chunk=5)
        cfg["model"].update(epochs=2, restarts=1, batch_size=8)
        genes = sorted(set(cfg["core_text_sensitivity_panel"] + cfg["expanded_panel"] + cfg["window_genes"]))
        types = ["malignant cell"] * 15 + ["basal cell"] * 15
        obs = pd.DataFrame({"cell_type": types, "raw_sum": [10000.] * len(types),
                            "donor_id": ["d1"] * 15 + ["d2"] * 15})
        counts = np.random.default_rng(23).integers(1, 50, (len(obs), len(genes))).astype(float)
        frozen = root / "frozen"
        write_synthetic_fixture(frozen, obs, counts, genes)
        config = root / "config.json"
        config.write_text(json.dumps(cfg))
        return frozen, config

    def test_full_synthetic_run_factorial_and_zero_refits_on_verified_resume(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            frozen, cfg = self.fixture(root)
            out = root / "controls"
            with patch.object(matched, "fit_prepared", wraps=matched.fit_prepared) as fit:
                state = matched.run(frozen, out, config_path=cfg, allow_synthetic=True)
                self.assertEqual(fit.call_count, 8)
                self.assertEqual(state["status"], "synthetic_controls_executed")
                self.assertEqual(state["analysis_role"], "independent_validation")
                frame = pd.read_csv(out / "arm_metrics.tsv", sep="\t")
                self.assertEqual(len(frame), 8)
                self.assertTrue(frame.nominal_iid_fixed_phase_kuiper_p.isna().all())
                self.assertTrue(frame.evidence_kind.eq("synthetic").all())
                self.assertEqual(len(pd.read_csv(out / "factorial_contrasts.tsv", sep="\t")), 10)
                self.assertEqual(len(pd.read_csv(out / "population_contrasts.tsv", sep="\t")), 4)
                for _, block in frame.groupby("population"):
                    self.assertEqual(block.anchor_ids_sha256.nunique(), 1)
                    self.assertEqual(block.reference_ids_sha256.nunique(), 1)
                    for _, graph in block.groupby("graph_panel"):
                        self.assertEqual(graph.neighbor_indices_sha256.nunique(), 1)
                before = (out / "arm_metrics.tsv").read_bytes()
                with patch.object(matched, "prepare_matched_graphs", side_effect=AssertionError("verified graphs must be reused")):
                    matched.run(frozen, out, config_path=cfg, allow_synthetic=True, resume=True)
                self.assertEqual(fit.call_count, 8)
                self.assertEqual(before, (out / "arm_metrics.tsv").read_bytes())
                with self.assertRaises(CheckpointError):
                    matched.run(frozen, out, config_path=cfg, allow_synthetic=True)
                with self.assertRaisesRegex(CheckpointError, "identity"):
                    matched.run(frozen, out, config_path=cfg, allow_synthetic=True, resume=True, seeds=[17])

    def test_interrupt_resume_only_fits_missing_arms_and_retains_partial_metrics(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            frozen, cfg = self.fixture(root)
            out = root / "controls"
            actual = matched.fit_prepared
            count = 0
            def interrupt(prepared, model_cfg):
                nonlocal count
                count += 1
                if count == 3:
                    raise KeyboardInterrupt("synthetic interruption")
                return actual(prepared, model_cfg)
            with patch.object(matched, "fit_prepared", side_effect=interrupt):
                with self.assertRaises(KeyboardInterrupt):
                    matched.run(frozen, out, config_path=cfg, allow_synthetic=True)
            status = json.loads((out / "matched_panel_status.json").read_text())
            self.assertEqual(status["status"], "interrupted")
            self.assertEqual(len(status["completed_arms"]), 2)
            self.assertEqual(len(pd.read_csv(out / "arm_metrics.tsv", sep="\t")), 2)
            # A second interruption while re-verifying old arms must not reduce
            # previously published tables to the first checkpoint encountered.
            tables = {name: (out / name).read_bytes() for name in (
                "arm_metrics.tsv", "factorial_contrasts.tsv", "population_contrasts.tsv", "eligibility_summary.tsv")}
            original_store_fit = matched.CheckpointStore.fit
            verification_calls = 0
            def interrupt_verification(store, *args, **kwargs):
                nonlocal verification_calls
                verification_calls += 1
                if verification_calls == 2:
                    raise KeyboardInterrupt("synthetic second interruption during verification")
                return original_store_fit(store, *args, **kwargs)
            with patch.object(matched.CheckpointStore, "fit", new=interrupt_verification), \
                 patch.object(matched, "fit_prepared", side_effect=AssertionError("No new fit expected")):
                with self.assertRaises(KeyboardInterrupt):
                    matched.run(frozen, out, config_path=cfg, allow_synthetic=True, resume=True)
            for name, content in tables.items():
                self.assertEqual((out / name).read_bytes(), content)
            status = json.loads((out / "matched_panel_status.json").read_text())
            self.assertTrue(status["diagnostic_tables_preserved_pending_verification"])
            self.assertEqual(len(status["prior_arms_awaiting_verification"]), 1)
            with patch.object(matched, "fit_prepared", wraps=actual) as fit:
                state = matched.run(frozen, out, config_path=cfg, allow_synthetic=True, resume=True)
            self.assertEqual(fit.call_count, 6)
            self.assertEqual(len(state["completed_arms"]), 8)
            self.assertEqual(len(pd.read_csv(out / "arm_metrics.tsv", sep="\t")), 8)

    def test_graph_only_eligibility_summary_survives_resume_interruption(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            frozen, cfg = self.fixture(root)
            out = root / "controls"
            actual_fit = matched.fit_prepared
            calls = 0
            def stop_before_normal_fit(prepared, model_cfg):
                nonlocal calls
                calls += 1
                if calls == 5:
                    raise KeyboardInterrupt("normal graph saved but no normal fit committed")
                return actual_fit(prepared, model_cfg)
            with patch.object(matched, "fit_prepared", side_effect=stop_before_normal_fit):
                with self.assertRaises(KeyboardInterrupt):
                    matched.run(frozen, out, config_path=cfg, allow_synthetic=True)
            before = (out / "eligibility_summary.tsv").read_bytes()
            self.assertEqual(len(pd.read_csv(out / "eligibility_summary.tsv", sep="\t")), 2)
            original_load = matched._load_graphs
            def stop_before_normal_verification(directory, identity, genes):
                if Path(directory).name == "epithelial_all":
                    raise KeyboardInterrupt("second interruption while verifying saved graph")
                return original_load(directory, identity, genes)
            with patch.object(matched, "_load_graphs", side_effect=stop_before_normal_verification):
                with self.assertRaises(KeyboardInterrupt):
                    matched.run(frozen, out, config_path=cfg, allow_synthetic=True, resume=True)
            self.assertEqual(before, (out / "eligibility_summary.tsv").read_bytes())
            self.assertEqual(len(pd.read_csv(out / "arm_metrics.tsv", sep="\t")), 4)


if __name__ == "__main__":
    unittest.main()
