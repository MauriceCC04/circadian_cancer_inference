"""Repeat the small synthetic CLI integration; never use biological inputs.

Run from slides_reproduction, supplying fresh work/output directories:
    python reproduction_results/validation_next_20261208_software/run_software_validation.py \
        --work /path/to/new/synthetic_work --out /path/to/new/software_record
"""
from __future__ import annotations

import argparse
from copy import deepcopy
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd

SOURCE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(SOURCE))

from census_cyclops.cohort import write_synthetic_fixture
from census_cyclops.pipeline import implementation_fingerprint, load_config, write_json
from census_cyclops.robustness_checkpoint import runtime_identity


def compact_bundle_report(text):
    """Keep counts and a digest; the archive verifier can regenerate path details."""
    report = json.loads(text)
    references = report.pop("original_completion_references", [])
    report["detailed_reference_records"] = len(references)
    report["full_verification_report_sha256"] = hashlib.sha256(text.encode()).hexdigest()
    return report


def execute(work, out):
    work, out = Path(work).resolve(), Path(out).resolve()
    if work.exists() and any(work.iterdir()):
        raise FileExistsError("Synthetic work directory must be new or empty")
    if (out / "SOFTWARE_VALIDATION.json").exists():
        raise FileExistsError("Preserve the previous software record; choose a new output directory")
    work.mkdir(parents=True, exist_ok=True)
    out.mkdir(parents=True, exist_ok=True)
    cfg = deepcopy(load_config())
    cfg["model"].update(epochs=3, restarts=1, batch_size=128)
    cfg["knn"].update(k=50, anchor_cap=60)
    genes = list(dict.fromkeys(cfg["core_text_sensitivity_panel"] + cfg["expanded_panel"]))
    rng = np.random.default_rng(20261208)
    observations, blocks = [], []
    for group, cell_type in [("normal", "basal cell"), ("malignant", "malignant cell")]:
        for donor in range(3):
            phases = rng.uniform(0, 2 * np.pi, 60)
            offsets = np.linspace(0, 2 * np.pi, len(genes), endpoint=False)
            x = rng.poisson(2 * (1 + .7 * np.cos(phases[:, None] - offsets)))
            blocks.append(x)
            for i in range(60):
                observations.append({"cell_type": cell_type, "donor_id": f"{group}_{donor:03d}",
                    "dataset_id": f"synthetic_{group}", "collection_id": f"synthetic_{group}",
                    "raw_sum": float(6000 + x[i].sum())})
    frozen = work / "frozen_synthetic"
    write_synthetic_fixture(frozen, pd.DataFrame(observations), np.vstack(blocks), genes)
    config = work / "synthetic_config.json"
    write_json(config, cfg)
    env = {**os.environ, "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"}
    commands = []

    def command(label, module, *arguments):
        argv = [sys.executable, "-m", module, *map(str, arguments)]
        result = subprocess.run(argv, cwd=SOURCE, env=env, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, text=True, check=False)
        log = result.stdout
        if module == "census_cyclops.review_bundle" and result.returncode == 0:
            log = json.dumps(compact_bundle_report(log), indent=2) + "\n"
        (out / f"{label}.log").write_text(log)
        commands.append({"label": label, "module": module, "arguments": list(map(str, arguments)),
                         "returncode": result.returncode})
        if result.returncode:
            raise RuntimeError(f"{label} failed; see {out / (label + '.log')}")
        print(f"{label}: passed", flush=True)

    common = ["--frozen", frozen, "--config", config, "--allow-synthetic"]
    command("cohort_audit", "census_cyclops.cohort_audit", *common, "--out", work / "cohort_audit")
    command("robustness_first", "census_cyclops.robustness", *common,
            "--out", work / "robustness", "--quick", "--resume")
    first = json.loads((work / "robustness" / "robustness_status.json").read_text())
    command("robustness_resume", "census_cyclops.robustness", *common,
            "--out", work / "robustness", "--quick", "--resume")
    resumed = json.loads((work / "robustness" / "robustness_status.json").read_text())
    if len(first["completed"]) != 6 or first["blocked"] or resumed["blocked"]:
        raise AssertionError("All six synthetic suites must complete")
    if first["fits_executed_this_invocation"] != 46 or resumed["fits_executed_this_invocation"] != 0:
        raise AssertionError("Expected 46 first fits and zero new fits on full-suite resume")
    command("matched_panel_first", "census_cyclops.matched_panel", *common,
            "--out", work / "matched_panel", "--quick", "--resume")
    manifests = sorted((work / "matched_panel" / "fits").rglob("fit_checkpoint.json"))
    before = {str(path.relative_to(work)): hashlib.sha256(path.read_bytes()).hexdigest() for path in manifests}
    if len(manifests) != 8:
        raise AssertionError("Expected eight completed synthetic factorial arms")
    command("matched_panel_resume", "census_cyclops.matched_panel", *common,
            "--out", work / "matched_panel", "--quick", "--resume")
    after = {str(path.relative_to(work)): hashlib.sha256(path.read_bytes()).hexdigest() for path in manifests}
    if before != after:
        raise AssertionError("Matched-panel resume rewrote completed fit manifests")
    command("review_bundle_create", "census_cyclops.review_bundle", "create",
            "--source", f"audit={work / 'cohort_audit'}",
            "--source", f"robustness={work / 'robustness'}",
            "--source", f"matched={work / 'matched_panel'}", "--out", work / "review.zip")
    command("review_bundle_verify", "census_cyclops.review_bundle", "verify", work / "review.zip")
    bundle_report = json.loads((out / "review_bundle_verify.log").read_text())
    if bundle_report["complete_run_verified"]:
        raise AssertionError("Partial archive must not be called a complete verified run")
    audit = json.loads((work / "cohort_audit" / "cohort_audit.json").read_text())
    if audit["source_overlap"]["dataset_id"]["shared_sources"] != 0:
        raise AssertionError("Artificially separated sources should be detected")
    record = {"status": "passed", "evidence_kind": "synthetic_software_validation",
        "biological_cells_analyzed": 0, "new_biological_validation_performed": False,
        "synthetic_cells": len(observations), "synthetic_genes": len(genes),
        "synthetic_donor_labels": 6, "knn_k": 50,
        "optimization": "three epochs and one restart; explicitly reduced software fixture",
        "source_overlap_diagnostic": audit["source_overlap"],
        "robustness_first_completed_suites": first["completed"],
        "robustness_first_fits": first["fits_executed_this_invocation"],
        "robustness_resume_new_fits": resumed["fits_executed_this_invocation"],
        "matched_panel_completed_arms": len(manifests),
        "matched_panel_resume_preserved_fit_manifests": before == after,
        "review_archive": bundle_report,
        "scientific_code_fingerprint": implementation_fingerprint(),
        "runtime": runtime_identity(), "commands": commands}
    write_json(out / "SOFTWARE_VALIDATION.json", record)
    for name, path in {
        "synthetic_arm_metrics.tsv": work / "matched_panel" / "arm_metrics.tsv",
        "synthetic_factorial_contrasts.tsv": work / "matched_panel" / "factorial_contrasts.tsv",
        "synthetic_population_contrasts.tsv": work / "matched_panel" / "population_contrasts.tsv",
    }.items():
        (out / name).write_bytes(path.read_bytes())
    return record


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    execute(args.work, args.out)
