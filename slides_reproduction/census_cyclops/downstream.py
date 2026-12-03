"""Explicit phase densities, circular summaries, trajectories and 21-gene windows."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d
from scipy.special import i0e

TAU = 2 * np.pi


def _weights(n, weights=None):
    w = np.ones(n, dtype=float) if weights is None else np.asarray(weights, dtype=float)
    if w.shape != (n,) or not np.isfinite(w).all() or (w < 0).any() or w.sum() <= 0:
        raise ValueError("Invalid nonnegative observation weights.")
    return w / w.sum()


def weighted_kuiper(angles, weights=None):
    """D+ + D- for a weighted empirical CDF against fixed continuous uniformity."""
    a = np.mod(np.asarray(angles, dtype=float), TAU) / TAU
    if a.ndim != 1 or not len(a) or not np.isfinite(a).all():
        raise ValueError("Phases must be a nonempty finite vector.")
    order = np.argsort(a, kind="stable")
    w = _weights(len(a), weights)[order]
    unique, starts = np.unique(a[order], return_index=True)
    mass = np.add.reduceat(w, starts)
    after = np.cumsum(mass)
    return float(np.clip(np.max(after - unique) + np.max(unique - (after - mass)), 0, 1))


def phase_density(angles, weights=None, *, bins=36, kappa=8.0, grid_size=360):
    a = np.mod(np.asarray(angles, dtype=float), TAU)
    if not len(a) or not np.isfinite(a).all() or bins < 2 or kappa <= 0 or grid_size < 24:
        raise ValueError("Invalid phases or density configuration.")
    w = _weights(len(a), weights)
    edges = np.linspace(0, TAU, bins + 1)
    mass, _ = np.histogram(a, bins=edges, weights=w)
    density = mass / (TAU / bins)
    grid = np.linspace(0, TAU, grid_size, endpoint=False)
    kde = np.zeros(grid_size)
    for start in range(0, len(a), 8192):
        delta = grid[:, None] - a[None, start:start + 8192]
        kernel = np.exp(kappa * (np.cos(delta) - 1)) / (TAU * i0e(kappa))
        kde += kernel @ w[start:start + 8192]
    return pd.DataFrame({"left_rad": edges[:-1], "right_rad": edges[1:],
                         "probability_mass": mass, "density_per_radian": density}), pd.DataFrame(
        {"phase_rad": grid, "von_mises_density_per_radian": kde})


def phase_metrics(angles, weights=None, *, bins=36, kappa=8.0, nominal_p=True):
    a = np.asarray(angles, dtype=float)
    w = _weights(len(a), weights)
    r = np.sum(w * np.exp(1j * a))
    hist, kde = phase_density(a, w, bins=bins, kappa=kappa)
    v = weighted_kuiper(a, w)
    p = None
    if nominal_p and weights is None:
        from .circular import kuiper_pvalue
        p = float(kuiper_pvalue(v, len(a)))
    return {
        "observations": len(a), "kuiper_V": v,
        "nominal_iid_fixed_phase_kuiper_p": p,
        "nominal_p_valid_for_biological_inference": False,
        "nominal_p_limit": "Fitted/regularized phases and correlated cells/minibulks violate the iid fixed-coordinate null.",
        "mean_resultant_length_R": float(abs(r)),
        "mean_direction_rad": float(np.angle(r) % TAU) if abs(r) > 1e-10 else None,
        "histogram_max_density_per_radian": float(hist.density_per_radian.max()),
        "von_mises_max_density_per_radian": float(kde.von_mises_density_per_radian.max()),
        "density_bins": bins, "histogram_origin_rad": 0.0, "von_mises_kappa": kappa,
        "uniform_density_per_radian": float(1 / TAU), "weights": "uniform" if weights is None else "explicit",
    }


def trajectories(expression, angles, genes, *, bins=36, smoothing_sigma_bins=1.0, weights=None):
    x = np.asarray(expression, dtype=float)
    a = np.mod(np.asarray(angles, dtype=float), TAU)
    if (a.ndim != 1 or not len(a) or not np.isfinite(a).all()
            or x.shape != (len(a), len(genes)) or not np.isfinite(x).all()
            or bins < 2 or smoothing_sigma_bins < 0):
        raise ValueError("Expression, genes and phases must be finite and aligned.")
    w = _weights(len(a), weights)
    b = np.minimum((a * bins / TAU).astype(int), bins - 1)
    mass = np.bincount(b, weights=w, minlength=bins)
    counts = np.bincount(b, minlength=bins)
    sums = np.stack([np.bincount(b, weights=w * x[:, j], minlength=bins) for j in range(len(genes))])
    raw = np.divide(sums, mass[None], out=np.full_like(sums, np.nan), where=mass[None] > 0)
    if smoothing_sigma_bins > 0:
        numerator = gaussian_filter1d(sums, smoothing_sigma_bins, axis=1, mode="wrap")
        denominator = gaussian_filter1d(mass, smoothing_sigma_bins, mode="wrap")
        smooth = np.divide(numerator, denominator[None], out=np.full_like(sums, np.nan),
                           where=denominator[None] > 1e-15)
    else:
        smooth = raw.copy()
    normalized = np.full_like(smooth, np.nan)
    status = []
    for j, row in enumerate(smooth):
        finite = np.isfinite(row)
        if not finite.any():
            status.append("no_observations")
        elif np.nanmax(row) - np.nanmin(row) <= 1e-10:
            status.append("constant_profile_no_window")
        else:
            normalized[j, finite] = (row[finite] - np.nanmin(row)) / (np.nanmax(row) - np.nanmin(row))
            status.append("relative_profile")
    centers = (np.arange(bins) + .5) * TAU / bins
    rows = []
    for j, gene in enumerate(genes):
        for i in range(bins):
            rows.append({"gene": gene, "bin": i, "phase_center_rad": centers[i],
                         "relative_24_coordinate": centers[i] * 24 / TAU,
                         "observations_in_bin": int(counts[i]), "weighted_mass_in_bin": mass[i],
                         "mean_log1p_CP10K": raw[j, i], "smoothed_mean_log1p_CP10K": smooth[j, i],
                         "row_minmax_expression": normalized[j, i], "profile_status": status[j]})
    return pd.DataFrame(rows), normalized, status


def high_expression_windows(normalized, genes, *, threshold=.75):
    """All connected high-expression intervals; peaks retained separately.

    Intervals are bin-edge intervals on the circle. `wraps_zero` is explicit;
    start > end is a single connected interval across zero, not a negative width.
    Flat/absent profiles are represented by status rows, never invented peaks.
    """
    values = np.asarray(normalized, dtype=float)
    if values.ndim != 2 or values.shape[0] != len(genes) or not 0 < threshold < 1:
        raise ValueError("Invalid profile/window definition.")
    n = values.shape[1]
    rows = []
    for gene, row in zip(genes, values):
        finite = np.isfinite(row)
        high = finite & (row >= threshold)
        peak = (int(np.nanargmax(row)) + .5) * TAU / n if finite.any() else np.nan
        if not high.any():
            rows.append({"gene": gene, "segment": 0, "start_rad": np.nan, "end_rad": np.nan,
                         "span_rad": 0., "wraps_zero": False, "peak_rad": peak,
                         "threshold": threshold, "status": "undefined_or_no_high_bins"})
            continue
        if high.all():
            starts = [0]
        else:
            starts = np.flatnonzero(high & ~np.roll(high, 1))
        for segment, start in enumerate(starts, 1):
            span = 1
            while span < n and high[(start + span) % n]:
                span += 1
            end = (start + span) % n
            end_rad = TAU if start + span == n else end * TAU / n
            rows.append({"gene": gene, "segment": segment, "start_rad": start * TAU / n,
                         "end_rad": end_rad, "span_rad": span * TAU / n,
                         "wraps_zero": bool(start + span > n), "peak_rad": peak,
                         "threshold": threshold, "status": "relative_high_expression_window"})
    out = pd.DataFrame(rows)
    for column in ("start", "end", "span", "peak"):
        out[column + "_relative_24"] = out[column + "_rad"] * 24 / TAU
    return out


def save_population(directory, *, expression, obs, angles, genes, window_genes,
                    title, evidence_kind, config, model_diagnostics=None, training_genes=None):
    """Save all numerical outputs and exportable figures from ONE model fit."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    a = np.mod(np.asarray(angles, dtype=float), TAU)
    if a.ndim != 1 or not len(a) or len(obs) != len(a) or not np.isfinite(a).all():
        raise ValueError("Phases must be finite, defined, nonempty and aligned to observations.")
    if len(window_genes) != 21 or len(set(window_genes)) != 21:
        raise ValueError("The complete window analysis must preserve all 21 named genes")
    training_genes = list(training_genes) if training_genes is not None else list(genes)
    if not set(training_genes).issubset(genes):
        raise ValueError("Training genes must be present in the exported expression matrix")
    tag = "SYNTHETIC VALIDATION - " if evidence_kind == "synthetic" else "CENSUS APPROXIMATE RECONSTRUCTION - "
    obs = obs.copy().reset_index(drop=True)
    obs["phase_rad"] = a
    obs["relative_24_coordinate"] = a * 24 / TAU
    obs["coordinate_is_validated_circadian_time"] = False
    obs.to_csv(directory / "phases.tsv.gz", sep="\t", index=False)
    settings = {"bins": config.get("bins", 36), "kappa": config.get("kappa", 8.0)}
    metrics = phase_metrics(a, **settings)
    metrics.update({"evidence_kind": evidence_kind, "title": title, "model_diagnostics": model_diagnostics or {}})
    hist, kde = phase_density(a, **settings)
    hist.to_csv(directory / "phase_histogram.tsv", sep="\t", index=False)
    kde.to_csv(directory / "phase_density.tsv", sep="\t", index=False)
    prof, normalized, status = trajectories(expression, a, genes, bins=settings["bins"],
        smoothing_sigma_bins=config.get("smoothing_sigma_bins", 1.0))
    prof["used_for_phase_inference"] = prof.gene.isin(training_genes)
    prof.to_csv(directory / "expression_trajectories.tsv.gz", sep="\t", index=False)
    index = {g: j for j, g in enumerate(genes)}
    panel = np.full((len(window_genes), normalized.shape[1]), np.nan)
    for j, gene in enumerate(window_genes):
        if gene in index:
            panel[j] = normalized[index[gene]]
    windows = high_expression_windows(panel, window_genes, threshold=config.get("window_threshold", .75))
    windows["in_exported_gene_panel"] = windows.gene.isin(genes)
    windows["used_for_phase_inference"] = windows.gene.isin(training_genes)
    windows.loc[~windows.in_exported_gene_panel, "status"] = "unavailable_gene_no_inferred_window"
    windows["coordinate_registration"] = "arbitrary model origin; no clock-time calibration"
    windows.to_csv(directory / "high_expression_windows_21_genes.tsv", sep="\t", index=False)
    unavailable_windows = [gene for gene in window_genes if gene not in index]
    radial_max = 1.08 * max(.05, float(hist.probability_mass.max()), metrics["mean_resultant_length_R"])
    metrics.update({
        "window_genes_requested": list(window_genes),
        "unavailable_window_genes": unavailable_windows,
        "window_analysis_status": "incomplete_unavailable_genes" if unavailable_windows else "all_21_genes_available",
        "training_genes": training_genes, "exported_trajectory_genes": list(genes),
        "polar_radial_max": radial_max,
        "polar_units": "dimensionless probability per angular bin; arrow length is mean resultant R",
    })
    (directory / "phase_metrics.json").write_text(json.dumps(metrics, indent=2, allow_nan=False) + "\n")
    sensitivity = []
    for bins in [24, 36, 48]:
        for origin in [0., np.pi / bins]:
            h, _ = phase_density((a - origin) % TAU, bins=bins, kappa=settings["kappa"], grid_size=24)
            sensitivity.append({"bins": bins, "origin_rad": origin,
                                "histogram_max_density_per_radian": h.density_per_radian.max()})
    pd.DataFrame(sensitivity).to_csv(directory / "histogram_sensitivity.tsv", sep="\t", index=False)
    fig = plt.figure(figsize=(13, 4.5))
    ax = fig.add_subplot(131)
    ax.bar(hist.left_rad * 24 / TAU, hist.density_per_radian, width=24 / settings["bins"],
           align="edge", color="#336b87", alpha=.8, label="36-bin histogram" if settings["bins"] == 36 else "Histogram")
    ax.plot(kde.phase_rad * 24 / TAU, kde.von_mises_density_per_radian, color="#c04b3d", label="von Mises KDE")
    ax.axhline(1 / TAU, color="black", ls=":", label="Uniform")
    ax.set(xlabel="Relative inferred coordinate (0-24)", ylabel="Density per radian", xlim=(0, 24))
    ax.legend(fontsize=7)
    polar = fig.add_subplot(132, projection="polar")
    centers = (hist.left_rad + hist.right_rad) / 2
    polar.bar(centers, hist.probability_mass, width=TAU / settings["bins"], color="#336b87", alpha=.7)
    direction = metrics["mean_direction_rad"]
    if direction is not None:
        # Arrow has radius R on its own unit scale; V is never used as R.
        polar.annotate("", xy=(direction, metrics["mean_resultant_length_R"]), xytext=(direction, 0),
                       arrowprops={"color": "#c04b3d", "width": 1})
    polar.set_ylim(0, radial_max)
    polar.set_title(f"Probability per bin; arrow R\nR={metrics['mean_resultant_length_R']:.3f}, V={metrics['kuiper_V']:.3f}", fontsize=9)
    ax = fig.add_subplot(133)
    for gene in window_genes[:8]:
        if gene in index:
            ax.plot((np.arange(settings["bins"]) + .5) * 24 / settings["bins"], normalized[index[gene]], label=gene)
    ax.set(xlabel="Relative inferred coordinate (0-24)", ylabel="Within-gene min-max expression", ylim=(-.04, 1.04))
    ax.set_title("First eight window genes; complete curves saved separately", fontsize=8)
    ax.legend(fontsize=6, ncol=2)
    fig.suptitle(tag + title, fontsize=11)
    fig.tight_layout()
    fig.savefig(directory / "phase_distributions.png", dpi=160)
    plt.close(fig)
    fig, axes = plt.subplots(1, 2, figsize=(13, max(7, len(window_genes) * .28)))
    im = axes[0].imshow(panel, aspect="auto", origin="upper", extent=(0, 24, len(window_genes) - .5, -.5),
                        cmap="viridis", vmin=0, vmax=1, interpolation="nearest")
    axes[0].set_yticks(range(len(window_genes)), window_genes)
    axes[0].set(xlabel="Relative inferred coordinate (0-24)", title="21-gene row-normalized heatmap")
    fig.colorbar(im, ax=axes[0], shrink=.6, label="Within-gene relative expression")
    for y, gene in enumerate(window_genes):
        for row in windows[windows.gene == gene].itertuples():
            if not np.isfinite(row.start_relative_24):
                continue
            start, end = row.start_relative_24, row.end_relative_24
            if row.wraps_zero:
                axes[1].barh(y, 24 - start, left=start, height=.6, color="#336b87")
                axes[1].barh(y, end, left=0, height=.6, color="#336b87")
            else:
                axes[1].barh(y, end - start, left=start, height=.6, color="#336b87")
        peak = windows.loc[windows.gene == gene, "peak_relative_24"].iloc[0]
        if np.isfinite(peak):
            axes[1].scatter(peak, y, marker="^", color="#c04b3d", s=20, zorder=3)
    axes[1].set_yticks(range(len(window_genes)), window_genes)
    axes[1].set(xlim=(0, 24), ylim=(len(window_genes) - .5, -.5), xlabel="Relative inferred coordinate (0-24)",
                title=f"High-expression windows (threshold {config.get('window_threshold', .75):g})")
    axes[1].set_xticks(range(0, 25, 3))
    fig.suptitle(tag + title + "\nArbitrary phase origin; row scaling does not measure oscillation amplitude", fontsize=10)
    fig.tight_layout()
    fig.savefig(directory / "heatmap_and_21_gene_windows.png", dpi=160)
    plt.close(fig)

    # Preserve complete stage panels: the display must not replace the 17/40
    # training genes with a selected kinase pair or a few favorable curves.
    ncols = 4
    nrows = int(np.ceil(len(genes) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(14, max(3, 1.8 * nrows)), squeeze=False)
    for j, ax in enumerate(axes.flat):
        if j >= len(genes):
            ax.set_visible(False)
            continue
        gene = genes[j]
        gene_profile = prof.loc[prof.gene.eq(gene)]
        ax.plot(gene_profile.relative_24_coordinate, gene_profile.smoothed_mean_log1p_CP10K,
                color="#336b87" if gene in training_genes else "#8c5c9e", lw=1.2)
        ax.set_title(gene + (" *" if gene in training_genes else ""), fontsize=9)
        ax.set_xlim(0, 24)
        ax.set_xticks([0, 6, 12, 18, 24])
        ax.tick_params(labelsize=7)
        if j // ncols == nrows - 1:
            ax.set_xlabel("Relative inferred coordinate", fontsize=8)
        if j % ncols == 0:
            ax.set_ylabel("Smoothed log1p CP10K", fontsize=8)
    fig.suptitle(tag + title + "\nComplete exported-gene curves; * used for phase inference; independent vertical scales", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, .97))
    fig.savefig(directory / "all_gene_expression_trajectories.png", dpi=150)
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(11, max(6, .22 * len(genes))))
    cmap = plt.get_cmap("viridis").copy()
    cmap.set_bad("#dddddd")
    image = ax.imshow(normalized, aspect="auto", origin="upper",
                      extent=(0, 24, len(genes) - .5, -.5),
                      cmap=cmap, vmin=0, vmax=1, interpolation="nearest")
    ax.set_yticks(range(len(genes)), [gene + (" *" if gene in training_genes else "") for gene in genes], fontsize=7)
    ax.set_xlabel("Relative inferred coordinate (0-24); arbitrary origin")
    ax.set_title(tag + title + "\nAll exported genes; * used for phase inference; gray = undefined relative profile", fontsize=10)
    fig.colorbar(image, ax=ax, label="Within-gene min-max expression")
    fig.tight_layout()
    fig.savefig(directory / "all_gene_row_normalized_heatmap.png", dpi=150)
    plt.close(fig)
    return metrics
