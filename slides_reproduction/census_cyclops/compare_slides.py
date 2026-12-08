"""Consolidate printed-slide checks; optionally compare verified biological fits.

Default inputs are transcribed slide values, not expression or inferred phases.
The saved 100,000-replicate iid-uniform diagnostics are reused, never rerun here.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
from itertools import combinations
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, kendalltau

from .circular import kuiper_pvalue

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_SPEC = ROOT / "reproduction_specification"
TARGET_FILES = ["slide23_kuiper_targets.tsv", "slide22_density_targets.tsv",
                "slide23_nominal_formula_check.tsv", "slide25_window_targets_approx.tsv"]


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path, obj):
    Path(path).write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")


def nominal_table(target, reference):
    if len(target) != 10 or target.cell_type.duplicated().any():
        raise ValueError("Expected ten distinct printed Kuiper populations.")
    frame = target.copy()
    n = frame.n_printed.to_numpy(float)
    v = frame.kuiper_V_rounded.to_numpy(float)
    factor = np.sqrt(n) + .155 + .24 / np.sqrt(n)
    frame["bare_exponential_recomputed"] = 2 * np.exp(-2 * (factor * v)**2)
    frame["bare_exponential_V_rounding_low"] = 2 * np.exp(-2 * (factor * (v + .00005))**2)
    frame["bare_exponential_V_rounding_high"] = 2 * np.exp(-2 * (factor * (v - .00005))**2)
    frame["printed_compatible_with_bare_exponential_given_V_rounding"] = (
        (frame.p_printed >= frame.bare_exponential_V_rounding_low)
        & (frame.p_printed <= frame.bare_exponential_V_rounding_high))
    frame["corrected_nominal_Kuiper_p"] = [kuiper_pvalue(value, count) for value, count in zip(v, n)]
    frame["corrected_nominal_p_V_rounding_low"] = [kuiper_pvalue(value + .00005, count) for value, count in zip(v, n)]
    frame["corrected_nominal_p_V_rounding_high"] = [kuiper_pvalue(value - .00005, count) for value, count in zip(v, n)]
    frame["corrected_to_printed_p_ratio"] = frame.corrected_nominal_Kuiper_p / frame.p_printed
    frame["printed_nominal_p_below_0_05"] = frame.p_printed < .05
    frame["corrected_nominal_p_below_0_05"] = frame.corrected_nominal_Kuiper_p < .05
    columns = ["cell_type", "n_printed", "kuiper_V_rounded",
               "kuiper_finite_N_Stephens_Paltani_approx", "uniform_iid_MC_B", "uniform_iid_MC_seed",
               "uniform_iid_MC_p_plus1", "uniform_iid_MC_CI95_low", "uniform_iid_MC_CI95_high"]
    ref = reference[columns].rename(columns={"n_printed": "reference_n", "kuiper_V_rounded": "reference_V"})
    frame = frame.merge(ref, on="cell_type", validate="one_to_one", how="left")
    if not (frame.n_printed.eq(frame.reference_n).all() and frame.kuiper_V_rounded.eq(frame.reference_V).all()):
        raise ValueError("Saved Monte Carlo reference uses different target n/V values.")
    if not np.allclose(frame.corrected_nominal_Kuiper_p, frame.kuiper_finite_N_Stephens_Paltani_approx,
                       rtol=1e-10, atol=0):
        raise ValueError("Independent current formula does not agree with the saved finite-N check.")
    frame["evidence_kind"] = "printed_slide_data_mathematical_check"
    frame["MC_source"] = "reused_executed_reference_no_new_simulation"
    frame["biological_inference_valid"] = False
    frame["nominal_null"] = "independent uniform angles with no fitting or estimated parameters"
    return frame


def ranking_tables(density, kuiper):
    joint = density.merge(kuiper.drop(columns="display_name"), on="cell_type", validate="one_to_one", how="left")
    if len(joint) != 6 or joint.kuiper_V_rounded.isna().any():
        raise ValueError("Expected six matched groups between slides 22 and 23.")
    fields = ["max_density_printed", "kuiper_V_rounded", "R_undefined"]
    for field in fields:
        joint["descending_rank_" + field] = joint[field].rank(method="average", ascending=False)
    joint["density_estimator_reported"] = False
    joint["original_R_definition_reported"] = False
    joint["rank_convention"] = "1=largest printed metric; tied values have average rank"
    joint["evidence_kind"] = "printed_slide_data_mathematical_check"
    discrepancies = []
    for a, b in combinations(joint.itertuples(index=False), 2):
        density_sign = int(np.sign(a.max_density_printed - b.max_density_printed))
        kuiper_sign = int(np.sign(a.kuiper_V_rounded - b.kuiper_V_rounded))
        r_sign = int(np.sign(a.R_undefined - b.R_undefined))
        discrepancies.append({"population_a": a.display_name, "population_b": b.display_name,
                              "density_a_minus_b_sign": density_sign, "Kuiper_a_minus_b_sign": kuiper_sign,
                              "undefined_R_a_minus_b_sign": r_sign,
                              "density_Kuiper_strict_rank_reversal": density_sign * kuiper_sign < 0,
                              "density_Kuiper_tie_in_either": density_sign == 0 or kuiper_sign == 0})
    correlations = []
    for a, b in combinations(fields, 2):
        correlations.append({"metric_a": a, "metric_b": b, "matched_groups": len(joint),
                             "descriptive_Spearman_rank_correlation": float(spearmanr(joint[a], joint[b]).statistic),
                             "descriptive_Kendall_tau_b": float(kendalltau(joint[a], joint[b]).statistic),
                             "inferential_p_value_reported": False,
                             "R_interpretation": "R is undefined in slide; numeric rankings only"})
    return joint, pd.DataFrame(discrepancies), pd.DataFrame(correlations)


def target_window_summary(windows):
    """Origin-invariant span and circular component count from approximate bars."""
    rows = []
    for (population, gene), block in windows.groupby(["population", "gene"], sort=False):
        intervals = sorted(zip(block.start_hours_approx, block.end_hours_approx))
        merged = []
        for start, end in intervals:
            if not (0 <= start < end <= 24):
                raise ValueError(f"Invalid approximate window for {population}/{gene}.")
            if merged and start <= merged[-1][1] + 1e-9:
                merged[-1][1] = max(merged[-1][1], end)
            else:
                merged.append([float(start), float(end)])
        circular_components = len(merged)
        if len(merged) > 1 and np.isclose(merged[0][0], 0) and np.isclose(merged[-1][1], 24):
            circular_components -= 1
        rows.append({"population": population, "gene": gene,
                     "printed_total_span_relative24_approx": sum(end - start for start, end in merged),
                     "printed_linear_bar_segment_count": len(intervals),
                     "printed_circular_component_count_approx": circular_components,
                     "source_resolution_relative24": .5,
                     "original_window_threshold_reported": False,
                     "phase_origin_registered": False,
                     "absolute_time_calibrated": False,
                     "extraction_status": "graphical estimates; no original numerical windows available"})
    frame = pd.DataFrame(rows)
    if frame.groupby("population").gene.nunique().to_dict() != {"epithelial_all": 21, "malignant": 21}:
        raise ValueError("Expected all 21 displayed window genes in both populations.")
    return frame


def make_figure(rankings, nominal, destination):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import Normalize

    fig = plt.figure(figsize=(14, 7.7), facecolor="white")
    grid = fig.add_gridspec(1, 2, left=.19, right=.985, bottom=.26, top=.80,
                           width_ratios=[1.0, 1.15], wspace=.50)
    ax = fig.add_subplot(grid[0])
    fields = ["max_density_printed", "kuiper_V_rounded", "R_undefined"]
    ranks = rankings[["descending_rank_" + f for f in fields]].to_numpy()
    ax.imshow(ranks, aspect="auto", cmap="Blues_r", norm=Normalize(1, 6), interpolation="nearest")
    labels = rankings.display_name.str.replace("Luminal hormone-sensing", "Luminal hormone-sensing\ncell", regex=False)
    ax.set_yticks(range(len(rankings)), labels, fontsize=10)
    ax.set_xticks(range(3), ["Maximum\ndensity", "Kuiper V", "Printed R*\n(undefined)"], fontsize=10)
    ax.tick_params(length=0, axis="both", pad=9)
    for i, row in enumerate(rankings.itertuples(index=False)):
        for j, field in enumerate(fields):
            rank = ranks[i, j]
            value = getattr(row, field)
            ax.text(j, i - .10, f"Rank {rank:g}", ha="center", va="center", fontsize=10,
                    weight="bold", color="white" if rank <= 2.5 else "#163448")
            ax.text(j, i + .18, f"{value:.2f}" if j == 0 else f"{value:.4f}", ha="center", va="center",
                    fontsize=9, color="white" if rank <= 2.5 else "#163448")
    ax.set_title("A   The printed metrics give different rankings", loc="left", fontsize=11, pad=15)
    ax.set_xticks(np.arange(-.5, 3, 1), minor=True)
    ax.set_yticks(np.arange(-.5, 6, 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=2)
    ax.tick_params(which="minor", length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)

    right = fig.add_subplot(grid[1])
    selected = nominal.set_index("cell_type").loc[["lactocyte", "progenitor cell of mammary luminal epithelium"]]
    for i, (_, row) in enumerate(selected.iterrows()):
        right.plot([row.p_printed, row.corrected_nominal_Kuiper_p], [i, i], color="#c2c8ce", linewidth=2, zorder=1)
        right.scatter(row.p_printed, i - .10, color="#c5772e", s=55, label="Printed p" if i == 0 else None, zorder=3)
        right.scatter(row.corrected_nominal_Kuiper_p, i + .02, color="#137b80", marker="s", s=52,
                      label="Corrected nominal p" if i == 0 else None, zorder=3)
        right.errorbar(row.uniform_iid_MC_p_plus1, i + .15,
                       xerr=[[row.uniform_iid_MC_p_plus1 - row.uniform_iid_MC_CI95_low],
                             [row.uniform_iid_MC_CI95_high - row.uniform_iid_MC_p_plus1]],
                       fmt="o", color="#333b43", markersize=4, capsize=3,
                       label="Saved simulation (95% MC interval)" if i == 0 else None, zorder=3)
        right.text(row.p_printed + .012, i - .20, f"{row.p_printed:.4f}", fontsize=9, color="#995410")
        right.text(row.corrected_nominal_Kuiper_p + .012, i - .02, f"{row.corrected_nominal_Kuiper_p:.4f}",
                   fontsize=9, color="#08656a")
    right.axvline(.05, linestyle="--", linewidth=1, color="#b14242")
    right.text(.06, -.46, "0.05", color="#b14242", fontsize=9)
    right.set_yticks([0, 1], ["Lactocyte\n(n=734)", "Luminal progenitor\n(n=670)"], fontsize=10)
    right.set(xlim=(0, .83), ylim=(1.48, -.58), xlabel="Nominal iid-uniform p-value")
    right.set_title("B   Correcting the tail changes the evidence", loc="left", fontsize=11, pad=15)
    right.spines[["top", "right", "left"]].set_visible(False)
    right.tick_params(axis="y", length=0)
    right.grid(axis="x", color="#e4e8eb", linewidth=.8)
    right.legend(loc="upper left", bbox_to_anchor=(-.02, -.14), frameon=False, fontsize=9)

    fig.text(.055, .947, "Checks of printed slide values", fontsize=21, weight="bold", color="#183343")
    fig.text(.055, .902, "Mathematical diagnostics from slides 22-25; no Census expression or fitted phase data used.",
             fontsize=11, color="#455d6b")
    fig.text(.055, .18,
             "Basal: density rank 2 to Kuiper rank 6; luminal epithelial: 6 to 2.\n"
             "All 10 printed p-values fit the bare exponential after V rounding.\n"
             "Saved simulations: 100,000 independent-uniform draws per row.",
             fontsize=10, color="#304c5d", linespacing=1.6, va="top")
    fig.text(.055, .035,
             "*Original R is undefined; its numeric ranking is shown without assigning a biological meaning. "
             "Rank 1 denotes the largest printed metric.\n"
             "Corrected nominal p-values still ignore donor dependence, overlapping neighborhoods, model fitting and uniformity regularization.",
             fontsize=9, color="#586a75", linespacing=1.5)
    fig.savefig(destination.with_suffix(".png"), dpi=180)
    fig.savefig(destination.with_suffix(".svg"))
    plt.close(fig)


def biological_comparison(directory, out, kuiper_targets, density_targets, window_targets):
    """Import only completed biological outputs from the current scientific code."""
    from .pipeline import POPULATIONS, configuration_hash, _verify_resume_outputs

    directory = Path(directory)
    status_path = directory / "run_status.json"
    if not status_path.is_file():
        raise FileNotFoundError(f"Biological run status not available: {status_path}")
    run = json.loads(status_path.read_text())
    if run.get("evidence_kind") != "biological":
        raise ValueError("Only biological Census runs can enter the biological slide comparison; synthetic outputs are rejected.")
    if run.get("status") not in {"executed_approximate_reconstruction", "executed_with_blocked_populations",
                                  "executed_approximate_reconstruction_incomplete_windows"}:
        raise ValueError("Biological pipeline has not reached a completed execution status.")
    from .pipeline import implementation_fingerprint
    fingerprint = implementation_fingerprint()
    if not isinstance(run.get("code_fingerprint"), dict) or run["code_fingerprint"] != fingerprint:
        raise ValueError("Biological run scientific-code fingerprint is absent or does not match the current implementation.")
    frozen_path = directory / "analysis_config_frozen.json"
    config = json.loads(frozen_path.read_text())
    config_hash = configuration_hash(config)
    if run.get("analysis_configuration_sha256") != config_hash:
        raise ValueError("Frozen biological run configuration hash mismatch.")
    target = kuiper_targets.merge(density_targets[["cell_type", "max_density_printed"]], on="cell_type", how="left")
    by_label = target.set_index("cell_type")
    completed = {row["population"] for row in run.get("completed", []) if row.get("stage") == "expanded_minibulk"}
    failed = {row["population"] for row in run.get("failed", []) if row.get("stage") == "expanded_minibulk"}
    hashes = {str(status_path): sha256(status_path), str(frozen_path): sha256(frozen_path)}
    comparison, windows, rejected = [], [], []
    for population, cell_type in POPULATIONS.items():
        if population not in completed or population in failed:
            rejected.append({"population": population, "reason": "not completed in this run's expanded_minibulk state"})
            continue
        population_dir = directory / "expanded_minibulk" / population
        files = {name: population_dir / name for name in ["fit_specification.json", "fit_complete.json", "phase_metrics.json"]}
        objects = {name: json.loads(path.read_text()) for name, path in files.items()}
        spec, complete, metrics = (objects[name] for name in ["fit_specification.json", "fit_complete.json", "phase_metrics.json"])
        for record in [spec, complete]:
            if record.get("code_fingerprint") != fingerprint or record.get("evidence_kind") != "biological":
                raise ValueError(f"Unverified/stale biological completion record for {population}.")
            if record.get("stage") != "expanded_minibulk" or record.get("population") != population:
                raise ValueError(f"Population/stage mismatch for {population}.")
        if (complete.get("status") != "executed"
                or any(record.get("analysis_configuration_sha256") != config_hash
                       for record in (spec, complete))):
            raise ValueError(f"Incomplete or incompatible biological fit for {population}.")
        # A current code fingerprint does not establish that the saved results
        # are intact. Validate the completion-time hashes before reading values
        # into the scientific comparison. Re-hashing altered files without
        # comparing against this record would silently accept changed results.
        output_hashes = complete.get("output_sha256", {})
        required_outputs = {"fit_specification.json", "phase_metrics.json"}
        if population in set(window_targets.population):
            required_outputs.add("high_expression_windows_21_genes.tsv")
        if not isinstance(output_hashes, dict) or not required_outputs.issubset(output_hashes):
            raise ValueError(f"Biological completion lacks required output hashes for {population}.")
        for name in output_hashes:
            relative = Path(name)
            if relative.is_absolute() or ".." in relative.parts:
                raise ValueError(f"Unsafe output-manifest path for {population}: {name!r}")
            if not (population_dir / relative).resolve().is_relative_to(population_dir.resolve()):
                raise ValueError(f"Output-manifest path leaves population directory: {name!r}")
        _verify_resume_outputs(population_dir, complete)
        run_provenance = run.get("census_input_provenance")
        if not run_provenance or spec.get("census_input_provenance") != run_provenance:
            raise ValueError(f"Biological fit belongs to an unverified/different frozen cohort for {population}.")
        if metrics.get("evidence_kind") != "biological":
            raise ValueError(f"Metrics for {population} are not labeled biological.")
        for path in files.values():
            hashes[str(path)] = sha256(path)
        if cell_type not in by_label.index:
            continue
        original = by_label.loc[cell_type]
        comparison.append({"population": population, "cell_type": cell_type,
            "printed_n": int(original.n_printed), "reconstructed_observations": metrics["observations"],
            "printed_Kuiper_V": original.kuiper_V_rounded, "reconstructed_Kuiper_V": metrics["kuiper_V"],
            "Kuiper_V_difference": metrics["kuiper_V"] - original.kuiper_V_rounded,
            "printed_max_density_estimator_unspecified": original.max_density_printed,
            "reconstructed_histogram_max_density_per_radian": metrics["histogram_max_density_per_radian"],
            "reconstructed_von_mises_max_density_per_radian": metrics["von_mises_max_density_per_radian"],
            "histogram_bins": metrics["density_bins"], "von_mises_kappa": metrics["von_mises_kappa"],
            "printed_R_undefined": original.R_undefined,
            "reconstructed_defined_mean_resultant_length_R": metrics["mean_resultant_length_R"],
            "R_comparability": "original R undefined; no validated numerical equivalence",
            "density_comparability": "original estimator unreported; comparison is descriptive",
            "evidence_kind": "executed_biological_approximate_reconstruction",
            "circadian_timing_validated": False})
        if population not in set(window_targets.population):
            continue
        path = population_dir / "high_expression_windows_21_genes.tsv"
        current = pd.read_csv(path, sep="\t")
        hashes[str(path)] = sha256(path)
        expected = window_targets[window_targets.population == population]
        if set(current.gene) != set(expected.gene):
            raise ValueError(f"Window comparison requires all 21 status/measurement rows for {population}.")
        for row in expected.to_dict("records"):
            group = current[current.gene == row["gene"]]
            valid = group.status.eq("relative_high_expression_window") & group.start_rad.notna()
            available = bool(group.in_exported_gene_panel.astype(str).str.lower().eq("true").all())
            has_defined_profile = available and bool(valid.any())
            # Missing/undefined profiles remain unknown, not zero-duration agreement.
            total_span = float(group.loc[valid, "span_relative_24"].sum()) if has_defined_profile else np.nan
            component_count = int(valid.sum()) if has_defined_profile else np.nan
            windows.append({**row,
                "reconstructed_total_span_relative24": total_span,
                "reconstructed_circular_component_count": component_count,
                "total_span_difference_relative24": total_span - row["printed_total_span_relative24_approx"],
                "circular_component_count_difference": component_count - row["printed_circular_component_count_approx"],
                "reconstructed_threshold": float(group.threshold.iloc[0]),
                "feature_measured": available,
                "reconstructed_profile_status": ";".join(sorted(set(group.status.astype(str)))),
                "comparison_status": ("feature_unavailable_not_compared" if not available else
                                      "origin_invariant_summary_only" if has_defined_profile else "undefined_profile_not_compared"),
                "endpoint_or_peak_agreement_computed": False,
                "evidence_kind": "executed_biological_approximate_reconstruction"})
    if not comparison:
        raise ValueError("No completed, verified biological expanded-panel populations to compare.")
    pd.DataFrame(comparison).to_csv(out / "biological_phase_comparison.tsv", sep="\t", index=False)
    if windows:
        pd.DataFrame(windows).to_csv(out / "biological_21_gene_window_summary_comparison.tsv", sep="\t", index=False)
    return {"status": "executed_verified_biological_comparison", "populations_compared": len(comparison),
            "window_gene_population_rows_compared": len(windows), "populations_not_compared": rejected,
            "window_rows_with_defined_comparable_summaries": sum(row["comparison_status"] == "origin_invariant_summary_only" for row in windows),
            "window_rows_unavailable_not_compared": sum(row["comparison_status"] == "feature_unavailable_not_compared" for row in windows),
            "source_window_analysis_status": run.get("window_analysis_status", "unknown"),
            "source_files_sha256": hashes, "code_fingerprint": fingerprint,
            "completion_time_output_hashes_verified": True,
            "fit_cohort_provenance_matches_run": True,
            "phase_origin_registration": "none; endpoints and fitted peak locations not compared"}


def run(out, specification=DEFAULT_SPEC, census_results=None):
    out, specification = Path(out), Path(specification)
    out.mkdir(parents=True, exist_ok=True)
    if (out / "biological_phase_comparison.tsv").exists():
        raise FileExistsError("Output already contains a biological comparison. Use another --out to avoid stale mixed-run evidence.")
    inputs = {name: specification / name for name in TARGET_FILES}
    state = {"started_utc": datetime.now(timezone.utc).isoformat(),
             "evidence_kind": "printed_slide_data_mathematical_check", "status": "running",
             "biological_fitting_executed_by_this_command": False,
             "new_Monte_Carlo_simulations_executed": False,
             "source_files_sha256": {str(path): sha256(path) for path in inputs.values()},
             "comparison_code_sha256": sha256(__file__),
             "circular_statistics_code_sha256": sha256(Path(__file__).with_name("circular.py"))}
    write_json(out / "execution_status.json", state)
    kuiper = pd.read_csv(inputs[TARGET_FILES[0]], sep="\t")
    density = pd.read_csv(inputs[TARGET_FILES[1]], sep="\t")
    reference = pd.read_csv(inputs[TARGET_FILES[2]], sep="\t")
    window_data = pd.read_csv(inputs[TARGET_FILES[3]], sep="\t")
    nominal = nominal_table(kuiper, reference)
    ranking, discordance, correlations = ranking_tables(density, kuiper)
    window_summary = target_window_summary(window_data)
    for filename, frame in [("slide23_nominal_p_comparison.tsv", nominal),
                            ("slide22_23_six_group_rankings.tsv", ranking),
                            ("slide22_23_pairwise_ranking_disagreements.tsv", discordance),
                            ("slide22_23_rank_correlations_descriptive.tsv", correlations),
                            ("slide25_21_gene_printed_window_summaries.tsv", window_summary)]:
        frame.to_csv(out / filename, sep="\t", index=False)
    make_figure(ranking, nominal, out / "printed_slide_statistical_checks")
    state.update(status="printed_slide_checks_executed", printed_p_values_checked=len(nominal),
                 compatible_with_bare_exponential_given_rounding=int(nominal.printed_compatible_with_bare_exponential_given_V_rounding.sum()),
                 six_group_density_Kuiper_strict_pairwise_reversals=int(discordance.density_Kuiper_strict_rank_reversal.sum()),
                 six_group_density_Kuiper_tied_pairs=int(discordance.density_Kuiper_tie_in_either.sum()),
                 window_gene_population_rows=len(window_summary), window_genes_per_population=21,
                 reused_MC_rows=int(nominal.uniform_iid_MC_B.notna().sum()),
                 biological_comparison={"status": "not_requested", "reason": "no biological result directory supplied; no placeholder phase outputs created"})
    if census_results is not None:
        try:
            state["biological_comparison"] = biological_comparison(census_results, out, kuiper, density, window_summary)
        except Exception as error:
            state["biological_comparison"] = {"status": "rejected", "reason": f"{type(error).__name__}: {error}"}
            write_json(out / "execution_status.json", state)
            raise
    state["completed_utc"] = datetime.now(timezone.utc).isoformat()
    write_json(out / "execution_status.json", state)
    (out / "INTERPRETATION.md").write_text(
        "# Checks of printed slide statistics\n\n"
        "This execution uses transcribed slide values, not Census expression or newly fitted phases. "
        "All ten printed p-values are compatible with the suspected bare exponential after allowing V to be rounded "
        "to four decimals. Compatibility diagnoses the numerical pattern; it does not prove the unpublished code.\n\n"
        "The corrected nominal iid Kuiper values are 0.2175459 for lactocytes and 0.6776431 for luminal progenitors. "
        "The two saved 100,000-replicate uniform-null simulations agree within Monte Carlo uncertainty and were reused, "
        "not rerun. Correct nominal tails still do not account for donors, overlapping neighborhoods, model fitting "
        "or uniformity regularization.\n\n"
        "Among the six populations with both density and Kuiper entries, malignant cells rank first on both printed "
        "metrics. The normal-cell hierarchy disagrees: basal cells move from density rank 2 to Kuiper rank 6, while "
        "luminal epithelial cells move from density rank 6 to Kuiper rank 2. The printed R is undefined and is shown "
        "only as a numeric ranking. It is not silently identified with mean resultant length.\n\n"
        "The 21-gene window table contains each gene in both displayed populations. Total span is a union of "
        "graphically estimated bars; components touching both 0 and 24 are counted as one circular component. "
        "The original threshold is unknown, the graphical resolution is about 0.5 relative-hour units and the "
        "model phase origins are unregistered. Optional biological comparisons therefore compare span and component "
        "count only, without aligning endpoints or fitted peaks.\n\n"
        "Optional biological imports require completed expanded_minibulk population records, explicit biological "
        "provenance, matching frozen configuration hashes, matching current scientific-code fingerprints, "
        "completion-time output hashes and the same frozen cohort as the run record. "
        "Synthetic or stale outputs are rejected.\n")
    return state


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "reproduction_results/slide_statistics")
    parser.add_argument("--specification", type=Path, default=DEFAULT_SPEC)
    parser.add_argument("--census-results", type=Path,
                        help="Optional completed biological pipeline directory; synthetic/stale runs are rejected.")
    args = parser.parse_args(argv)
    print(json.dumps(run(args.out, args.specification, args.census_results), indent=2))


if __name__ == "__main__":
    main()
