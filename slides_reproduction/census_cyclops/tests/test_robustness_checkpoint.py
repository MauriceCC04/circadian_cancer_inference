"""Recovery/integrity tests use small synthetic arrays, never biological claims."""
from copy import deepcopy
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

from census_cyclops import model, pipeline, robustness
from census_cyclops.robustness_checkpoint import (CheckpointError, CheckpointStore,
                                                array_digest, file_digest)


class FitCheckpointTests(unittest.TestCase):
    def setUp(self):
        self.x = np.random.default_rng(4).normal(size=(18, 4))
        self.cfg = {"epochs": 2, "restarts": 1, "batch_size": 8, "seed": 7}
        self.identity = {"config": self.cfg, "X": array_digest(self.x)}
        self.result = model.fit_cyclops(self.x, self.cfg)

    def test_atomic_failure_recovery_and_exact_model_reload(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            destination = root / "suite" / "fit"

            def interrupted(result, directory):
                pipeline.save_fit(result, directory)
                raise KeyboardInterrupt("simulated interruption before commit")

            with CheckpointStore(root, {"test": "synthetic"}) as cache:
                with self.assertRaises(KeyboardInterrupt):
                    cache.fit(destination, self.identity, lambda: self.result, interrupted)
            self.assertFalse(destination.exists())
            attempts = list((root / "_incomplete").iterdir())
            self.assertEqual(len(attempts), 1)
            self.assertTrue((attempts[0] / "interrupted.json").exists())
            with CheckpointStore(root, {"test": "synthetic"}, resume=True) as cache:
                actual = cache.fit(destination, self.identity, lambda: self.result, pipeline.save_fit)
                self.assertEqual(cache.executed, 1)
            with CheckpointStore(root, {"test": "synthetic"}, resume=True) as cache:
                with patch.object(model, "fit_cyclops", side_effect=AssertionError("must not refit")):
                    restored = cache.fit(destination, self.identity, lambda: model.fit_cyclops(self.x), pipeline.save_fit)
                self.assertEqual(cache.resumed, 1)
            np.testing.assert_array_equal(actual.phases, restored.phases)
            np.testing.assert_allclose(restored.model.predict(self.x), actual.phases, atol=1e-12)
            pd.testing.assert_frame_equal(actual.history, restored.history, check_exact=False)
            self.assertEqual(actual.diagnostics, restored.diagnostics)
            self.assertTrue(attempts[0].exists(), "Earlier interrupted attempt must be preserved")

    def test_identity_tamper_and_unverified_legacy_fit_fail_closed(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            destination = root / "fit"
            with CheckpointStore(root, {"input": "one"}) as cache:
                cache.fit(destination, self.identity, lambda: self.result, pipeline.save_fit)
            for changed in [{"input": "two"}, {"input": "one", "code": "changed"}]:
                with self.assertRaisesRegex(CheckpointError, "run identity"):
                    with CheckpointStore(root, changed, resume=True):
                        pass
            with CheckpointStore(root, {"input": "one"}, resume=True) as cache:
                with self.assertRaisesRegex(CheckpointError, "identity mismatch"):
                    cache.fit(destination, {**self.identity, "seed": 9}, lambda: self.result, pipeline.save_fit)
                (destination / "model.npz").write_bytes(b"tampered model")
                with self.assertRaisesRegex(CheckpointError, "missing/altered"):
                    cache.fit(destination, self.identity, lambda: self.result, pipeline.save_fit)
            with tempfile.TemporaryDirectory() as legacy:
                Path(legacy, "model.npz").write_bytes(b"unverified historical model")
                with self.assertRaisesRegex(CheckpointError, "Legacy/unverified"):
                    with CheckpointStore(legacy, {"input": "one"}, resume=True):
                        pass
            with self.assertRaisesRegex(CheckpointError, "not empty"):
                with CheckpointStore(root, {"input": "one"}):
                    pass

    def test_manifest_cannot_escape_root_or_follow_symlink(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            with CheckpointStore(root, {"test": "synthetic"}) as cache:
                directory = root / "fit"
                cache.fit(directory, self.identity, lambda: self.result, pipeline.save_fit)
            manifest_path = directory / "fit_checkpoint.json"
            manifest = json.loads(manifest_path.read_text())
            manifest["output_sha256"]["../checkpoint_run.json"] = file_digest(root / "checkpoint_run.json")
            pipeline.write_json(manifest_path, manifest)
            with CheckpointStore(root, {"test": "synthetic"}, resume=True) as cache:
                with self.assertRaisesRegex(CheckpointError, "Unsafe"):
                    cache.fit(directory, self.identity, lambda: self.result, pipeline.save_fit)
            manifest["output_sha256"].pop("../checkpoint_run.json")
            pipeline.write_json(manifest_path, manifest)
            original = directory / "model.npz"
            copied = root / "model_copy.npz"
            copied.write_bytes(original.read_bytes())
            original.unlink()
            original.symlink_to(copied)
            with CheckpointStore(root, {"test": "synthetic"}, resume=True) as cache:
                with self.assertRaisesRegex(CheckpointError, "Symlink"):
                    cache.fit(directory, self.identity, lambda: self.result, pipeline.save_fit)

    def test_incomplete_attempt_directory_cannot_escape_via_symlink(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp) / "run"
            outside = Path(temp) / "outside"
            outside.mkdir()
            with CheckpointStore(root, {"test": "synthetic"}) as cache:
                (root / "_incomplete").symlink_to(outside, target_is_directory=True)
                with patch.object(model, "fit_cyclops", side_effect=AssertionError("must not fit")):
                    with self.assertRaisesRegex(CheckpointError, "attempt directory"):
                        cache.fit(root / "fit", self.identity,
                                  lambda: model.fit_cyclops(self.x), pipeline.save_fit)
            self.assertEqual(list(outside.iterdir()), [])


class RobustnessResumeTests(unittest.TestCase):
    def setUp(self):
        self.cfg = pipeline.load_config()
        self.genes = sorted(set(self.cfg["expanded_panel"] + self.cfg["core_text_sensitivity_panel"]))
        self.cfg["model"].update(epochs=2, restarts=1, batch_size=16, evaluation_every=1)
        self.cfg["knn"].update(k=2, anchor_cap=12)
        self.cfg["robustness"].update(uniformity_weights=[0., .1], seeds=[7],
                                      null_repeats=1, donor_refits=2, heldout_donor_folds=2)
        rows = []
        for label, cell_type in [("m", "malignant cell"), ("n", "basal cell")]:
            for donor in range(3):
                for cell in range(6):
                    rows.append({"cell_id":f"synthetic:{label}:{donor}:{cell}",
                        "cell_type":cell_type, "normal_pool":label == "n",
                        "donor_key":f"synthetic:{label}:{donor}",
                        "dataset_id":f"synthetic:{label}", "raw_sum":10000.})
        self.obs = pd.DataFrame(rows)
        self.counts = np.random.default_rng(42).integers(1, 25, (len(rows), len(self.genes))).astype(float)
        self.provenance = {"evidence_kind":"synthetic_fixture", "export":{
            "missing_measurement_policy":"error", "membership_sha256":"synthetic_membership",
            "files":{"counts.npz":"synthetic_counts"}, "dropped_genes":[]}}

    def _run(self, out, **kwargs):
        with patch("census_cyclops.cohort.load_frozen", return_value=(self.obs, self.counts, self.genes, self.provenance)), \
             patch.object(robustness, "load_config", return_value=deepcopy(self.cfg)):
            return robustness.run("synthetic-fixture", out, allow_synthetic=True, **kwargs)

    def test_interrupted_null_resumes_completed_fits_and_matches_fresh_outputs(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            resumed, fresh = root / "resumed", root / "fresh"
            original = model.fit_cyclops
            calls = []

            def interrupt_second(*args, **kwargs):
                calls.append(1)
                if len(calls) == 2:
                    raise KeyboardInterrupt("synthetic interrupted second fit")
                return original(*args, **kwargs)

            with patch.object(model, "fit_cyclops", side_effect=interrupt_second):
                with self.assertRaises(KeyboardInterrupt):
                    self._run(resumed, suites=["null"], resume=True)
            status = json.loads((resumed / "robustness_status.json").read_text())
            self.assertEqual(status["status"], "interrupted")
            self.assertEqual(status["fits_executed_this_invocation"], 1)
            self.assertEqual(len(list(resumed.rglob("fit_checkpoint.json"))), 1)
            table = pd.read_csv(resumed / "null/negative_control_metrics.tsv", sep="\t")
            self.assertEqual(len(table), 1)
            self.assertEqual(table.control.iloc[0], "observed")
            with patch.object(model, "fit_cyclops", wraps=original) as fitter:
                status = self._run(resumed, suites=["null"], resume=True)
                self.assertEqual(fitter.call_count, 11)
            self.assertEqual(status["fits_resumed_this_invocation"], 1)
            self.assertEqual(status["completed"], ["null"])
            self._run(fresh, suites=["null"])
            a = pd.read_csv(resumed / "null/negative_control_metrics.tsv", sep="\t")
            b = pd.read_csv(fresh / "null/negative_control_metrics.tsv", sep="\t")
            pd.testing.assert_frame_equal(a, b)
            self.assertEqual(int(a.control.eq("observed").sum()), 6)
            self.assertEqual(int(a.control.ne("observed").sum()), 6)
            for path in (resumed / "null").rglob("phases.npz"):
                with np.load(path) as left, np.load(fresh / path.relative_to(resumed)) as right:
                    np.testing.assert_array_equal(left["phase_rad"], right["phase_rad"])

    def test_all_suites_resume_and_adding_suites_preserves_verified_history(self):
        with tempfile.TemporaryDirectory() as temp:
            out = Path(temp) / "run"
            first = self._run(out, suites=["regularization"], quick=True)
            self.assertEqual(first["completed"], ["regularization"])
            rest = ["null", "fitting_scope", "donor", "heldout", "core_panel"]
            second = self._run(out, suites=rest, quick=True, resume=True)
            self.assertFalse(second["blocked"], second["blocked"])
            self.assertEqual(set(second["completed"]), set(rest + ["regularization"]))
            self.assertEqual(len(list(out.rglob("fit_checkpoint.json"))), 46)
            with patch.object(model, "fit_cyclops", side_effect=AssertionError("completed fits must not rerun")):
                again = self._run(out, quick=True, resume=True)
            self.assertEqual(again["fits_executed_this_invocation"], 0)
            self.assertEqual(set(again["resumed_suites"]), set(second["completed"]))
            (out / "heldout/heldout_gene_donor_scores.tsv").write_text("altered\n")
            with self.assertRaisesRegex(CheckpointError, "suite output missing/altered"):
                self._run(out, suites=["null"], quick=True, resume=True)
            status = json.loads((out / "robustness_status.json").read_text())
            self.assertEqual(status["status"], "blocked_incompatible_resume")

    def test_second_interruption_preserves_prior_table_without_trusting_its_values(self):
        with tempfile.TemporaryDirectory() as temp:
            out = Path(temp) / "run"
            original_fit = model.fit_cyclops
            calls = 0

            def interrupt_third(*args, **kwargs):
                nonlocal calls
                calls += 1
                if calls == 3:
                    raise KeyboardInterrupt("synthetic interrupted third fit")
                return original_fit(*args, **kwargs)

            with patch.object(model, "fit_cyclops", side_effect=interrupt_third):
                with self.assertRaises(KeyboardInterrupt):
                    self._run(out, suites=["null"])
            path = out / "null/negative_control_metrics.tsv"
            # A partial TSV is not checkpoint authority and may be stale. It
            # stays intact during verification but is never imported as data.
            partial = pd.read_csv(path, sep="\t")
            self.assertEqual(len(partial), 2)
            partial["kuiper_V"] = 99.
            partial.to_csv(path, sep="\t", index=False)
            before = path.read_bytes()
            original_cache_fit = CheckpointStore.fit
            calls = 0

            def interrupt_verification(cache, *args, **kwargs):
                nonlocal calls
                calls += 1
                if calls == 2:
                    raise KeyboardInterrupt("synthetic interruption during verification")
                return original_cache_fit(cache, *args, **kwargs)

            with patch.object(CheckpointStore, "fit", new=interrupt_verification), \
                 patch.object(model, "fit_cyclops", side_effect=AssertionError("No new fits expected")):
                with self.assertRaises(KeyboardInterrupt):
                    self._run(out, suites=["null"], resume=True)
            self.assertEqual(path.read_bytes(), before)
            state = self._run(out, suites=["null"], resume=True)
            self.assertEqual(state["fits_resumed_this_invocation"], 2)
            final = pd.read_csv(path, sep="\t")
            self.assertEqual(len(final), 12)
            self.assertTrue(final.kuiper_V.le(1).all())

    def test_changed_inputs_or_configuration_cannot_reuse_completed_run(self):
        with tempfile.TemporaryDirectory() as temp:
            out = Path(temp) / "run"
            self._run(out, suites=["fitting_scope"])
            self.counts[0, 0] += 1
            with self.assertRaisesRegex(CheckpointError, "run identity"):
                self._run(out, suites=["fitting_scope"], resume=True)
            self.counts[0, 0] -= 1
            self.cfg["model"]["seed"] += 1
            with self.assertRaisesRegex(CheckpointError, "run identity"):
                self._run(out, suites=["fitting_scope"], resume=True)


if __name__ == "__main__":
    unittest.main()
