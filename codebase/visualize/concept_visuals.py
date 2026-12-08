# ---
# jupyter:
#   jupytext:
#     formats: ipynb,py:percent
#     text_representation:
#       extension: .py
#       format_name: percent
#       format_version: '1.3'
#       jupytext_version: 1.19.7
#   kernelspec:
#     display_name: sysgenomics
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Concept figures for the presentation
#
# Figures that set up the two questions of the talk:
#
# 1. *Is there a main axis of variation in the data?* Two PCA-like scatter plots of
#    synthetic points: one close to our real PCA, one without a main axis.
# 2. *Are there clear patterns of gene expression in the data?* Two heatmaps of the
#    real age-associated genes: one with the genes in random order and the colours
#    smoothed, one with the genes ordered by their k-means profile.
# 3. Schematic decreasing, increasing and transient expression trajectories, drawn
#    from the GO trajectories of `presentation_plots.py` and smoothed.
#
# The PCA points are made up and only convey the idea, so the PCA axes carry no
# numbers. The heatmaps and trajectories use real tables (`age_heatmap.csv`,
# `vst_expression.csv`, `GO_BP_GSEA_across_ages.csv`), so run
# `Rscript codebase/analysis/L4_analysis.R` from the repository root first.
#
# Palette, `theme` and `save_figure` come from `plot_setup.py`, shared with
# `presentation_plots.py`. As there, every call lists all of the function's
# parameters, and figures are saved as PNG and SVG under
# `results/final_results/figures/concept/`.
#
# | Parameter | Meaning |
# | --- | --- |
# | `fig_size` | `(width, height)` in inches |
# | `title` | Title text, `None` hides it |
# | `title_size`, `label_size`, `tick_size`, `legend_size` | Font sizes (pt) |
# | `seed` | Random seed of the synthetic points or of the gene shuffle |
# | `show_legends` | Age and sex legends |
# | `background` | `"white"`, `"black"` or `"transparent"`. Colors switch to a dark-background palette on black |
# | `ink` | `"dark"` or `"light"` text and axes, used only with a transparent background |
# | `dpi`, `formats`, `file_name` | PNG resolution, file formats, and path below `figures/` without extension |
#
# Color parameters set to `None` use the palette of the chosen background.

# %% [markdown]
# ## Setup

# %%
from pathlib import Path
import sys

import matplotlib.pyplot as plt
from matplotlib import transforms
from matplotlib.colors import to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, Patch
import numpy as np
import pandas as pd
from scipy.interpolate import make_smoothing_spline
from scipy.ndimage import gaussian_filter
from scipy.stats import spearmanr

sys.path.insert(0, str(next(path for path in [Path.cwd(), *Path.cwd().parents]
                            if (path / "codebase/visualize/plot_setup.py").is_file())
                       / "codebase/visualize"))
from plot_setup import (  # noqa: E402
    AGE_DAYS, AGE_OF, AGES, DATA, LEAF_ORDER, SAMPLES, SEX_LABELS, SEX_MARKERS, SEX_OF,
    SHAPE_NAMES, heatmap_z, pca_scores, require_tables, save_figure, theme,
)

# %% [markdown]
# ## 1 · Is there a main axis of variation?
#
# Both point sets have the 12 samples of the real design (6 ages × female and male)
# and are scaled to the box from −1 to 1 on both axes, so the two figures can sit
# side by side with the same axis limits.
#
# - `structured_points` takes the real PC1 and PC2 scores, rescales each axis to
#   −1…1 and adds Gaussian noise with standard deviation `jitter`.
# - `unstructured_points` spreads the points fairly evenly over the box: one point
#   per cell of a 4 × 3 grid, moved at random within ±`clumpiness`/2 of a cell
#   (0 = regular grid, 1 = anywhere in the cell, above 1 points can drift into
#   neighbouring cells and form loose clumps). `spread` shrinks or widens the
#   cloud. Ages are dealt to the cells at random until
#   - the two mice of an age are `pair_distance` apart (not side by side, not at
#     opposite corners),
#   - the age centroids show no trend along either axis (|Spearman ρ| ≤ `max_age_trend`),
#   - no direction holds more than `max_main_axis` of the variance of the points,
#   - the age-ordered centroid path crosses itself at least `min_crossings` times.
#
#   A different `seed` gives a different layout that meets the same rules.

# %%
def structured_points(jitter=0.05, seed=1):
    """The real PCA scores, rescaled to −1…1 per axis, with Gaussian jitter."""
    rng = np.random.default_rng(seed)
    xy = pca_scores[["PC1", "PC2"]].to_numpy(dtype=float)
    xy = (xy - xy.min(axis=0)) / np.ptp(xy, axis=0) * 2 - 1
    xy = xy + rng.normal(0, jitter, xy.shape)
    return pd.DataFrame({"PC1": xy[:, 0], "PC2": xy[:, 1],
                         "age": pca_scores["age"].to_numpy(),
                         "sex": pca_scores["sex"].to_numpy()})


def path_crossings(path):
    """Number of times a polyline crosses itself (non-adjacent segments only)."""
    def ccw(a, b, c):
        return (c[1] - a[1]) * (b[0] - a[0]) > (b[1] - a[1]) * (c[0] - a[0])

    segments = list(zip(path[:-1], path[1:]))
    return sum(ccw(a, c, d) != ccw(b, c, d) and ccw(a, b, c) != ccw(a, b, d)
               for i, (a, b) in enumerate(segments)
               for c, d in segments[i + 2:])


def unstructured_points(seed=7, spread=1.0, clumpiness=0.7, pair_distance=(0.4, 0.85),
                        max_age_trend=0.45, max_main_axis=0.6, min_crossings=2,
                        max_tries=20000):
    """Synthetic samples with no main axis and no age direction (see the rules above)."""
    rng = np.random.default_rng(seed)
    n_cols, n_rows = 4, 3
    cell = np.array([2 / n_cols, 2 / n_rows])
    centers = np.array([((c + .5) * cell[0] - 1, (r + .5) * cell[1] - 1)
                        for r in range(n_rows) for c in range(n_cols)])
    ages = pca_scores["age"].to_numpy()
    sexes = pca_scores["sex"].to_numpy()
    order = np.arange(len(AGES))
    for _ in range(max_tries):
        xy = (centers + rng.uniform(-.5, .5, centers.shape) * clumpiness * cell) * spread
        xy = xy[rng.permutation(len(xy))]
        pairs = [xy[ages == age] for age in AGES]
        distances = [np.linalg.norm(pair[0] - pair[1]) for pair in pairs]
        if not all(pair_distance[0] <= d <= pair_distance[1] for d in distances):
            continue
        centroids = np.array([pair.mean(axis=0) for pair in pairs])
        if any(abs(spearmanr(order, centroids[:, k]).statistic) > max_age_trend
               for k in range(2)):
            continue
        eigenvalues = np.linalg.eigvalsh(np.cov(xy.T))
        if eigenvalues.max() / eigenvalues.sum() > max_main_axis:
            continue
        if path_crossings(centroids) < min_crossings:
            continue
        return pd.DataFrame({"PC1": xy[:, 0], "PC2": xy[:, 1], "age": ages, "sex": sexes})
    raise ValueError("No layout met the rules; loosen them or try another seed.")


def plot_concept_pca(points, fig_size=(4.8, 4.0), title=None, axis_limit=1.25,
                     point_size=90, marker_edge_width=0.8, age_colors=None,
                     show_centroid_path=True, path_color=None, line_width=1.4,
                     path_style="-", show_path_arrows=True, arrow_size=11, show_markers=True,
                     centroid_marker_size=16, show_grid=True, variance=None,
                     show_legends=False, title_size=14, label_size=11, tick_size=9.5,
                     legend_size=9, background="white", ink="dark", dpi=300,
                     formats=("png", "svg"), file_name="concept/pca_structured"):
    """PCA-like scatter of synthetic points, styled like the real PCA.

    The axes run from −`axis_limit` to `axis_limit` and carry no tick labels.
    `variance` is `None` (axis titles "PC1" and "PC2") or two made-up percentages,
    e.g. `(83, 7)`, written into the axis titles.
    """
    th = theme(background, ink)
    colors = dict(zip(AGES, age_colors or th["ages"]))
    path_color = path_color or th["muted"]
    with plt.rc_context(th["rc"]):
        fig, ax = plt.subplots(figsize=fig_size, layout="constrained")
        if show_grid:
            ax.grid(alpha=.9, zorder=0)
        if show_centroid_path:
            centroids = points.groupby("age")[["PC1", "PC2"]].mean().loc[AGES]
            ax.plot(centroids["PC1"], centroids["PC2"], color=path_color, lw=line_width,
                    ls=path_style, alpha=.8, zorder=1)
            if show_path_arrows:
                for (x0, y0), (x1, y1) in zip(centroids.values[:-1], centroids.values[1:]):
                    ax.add_patch(FancyArrowPatch(
                        (x0 + (x1 - x0) * .45, y0 + (y1 - y0) * .45),
                        (x0 + (x1 - x0) * .55, y0 + (y1 - y0) * .55),
                        arrowstyle="-|>", mutation_scale=arrow_size, color=path_color,
                        lw=line_width, alpha=.8, zorder=1))
            if show_markers:
                ax.scatter(centroids["PC1"], centroids["PC2"], s=centroid_marker_size,
                           color=path_color, zorder=2, lw=0)
        for age in AGES:
            for sex, marker in SEX_MARKERS.items():
                point = points[(points["age"] == age) & (points["sex"] == sex)]
                ax.scatter(point["PC1"], point["PC2"], s=point_size, marker=marker,
                           color=colors[age], edgecolor=th["marker_edge"],
                           linewidth=marker_edge_width, zorder=3)
        ax.set_xlim(-axis_limit, axis_limit)
        ax.set_ylim(-axis_limit, axis_limit)
        ticks = np.linspace(-1, 1, 5)
        ax.set_xticks(ticks)
        ax.set_yticks(ticks)
        ax.tick_params(length=0, labelbottom=False, labelleft=False)
        x_label, y_label = (["PC1", "PC2"] if variance is None else
                            [f"PC{i} ({v:g}% of variance)" for i, v in enumerate(variance, 1)])
        ax.set_xlabel(x_label, fontsize=label_size)
        ax.set_ylabel(y_label, fontsize=label_size)
        if show_legends:
            age_legend = ax.legend(
                handles=[Line2D([], [], marker="o", ls="", color=colors[a], markersize=8,
                                label=a) for a in AGES],
                title="Age", fontsize=legend_size, title_fontsize=legend_size,
                loc="upper left", bbox_to_anchor=(1.01, 1), alignment="left")
            ax.add_artist(age_legend)
            ax.legend(handles=[Line2D([], [], marker=m, ls="", color=th["muted"],
                                      markersize=8, label=SEX_LABELS[s])
                               for s, m in SEX_MARKERS.items()],
                      title="Sex", fontsize=legend_size, title_fontsize=legend_size,
                      loc="upper left", bbox_to_anchor=(1.01, .42), alignment="left")
        if title:
            ax.set_title(title, fontsize=title_size, loc="left", weight="bold", pad=12)
        save_figure(fig, file_name, formats, dpi, background)


# %% [markdown]
# ### Clear main axis
# The real PCA with a little noise: the ages line up along one direction.

# %%
plot_concept_pca(
    structured_points(jitter=0.05, seed=1),
    fig_size=(2, 2), title=None, axis_limit=1.25, point_size=90, marker_edge_width=0.8,
    age_colors=None, show_centroid_path=True, path_color=None, line_width=1.4,
    path_style="-", show_path_arrows=True, arrow_size=11, show_markers=True,
    centroid_marker_size=16, show_grid=True, variance=None, show_legends=False,
    title_size=14, label_size=11, tick_size=9.5, legend_size=9, background="white",
    ink="dark", dpi=300, formats=("png", "svg"), file_name="concept/pca_structured")

# %% [markdown]
# ### No main axis
# Evenly spread points with ages dealt at random: the age path zig-zags and crosses itself.

# %%
plot_concept_pca(
    unstructured_points(seed=7, spread=1.0, clumpiness=0.7, pair_distance=(0.4, 0.85),
                        max_age_trend=0.45, max_main_axis=0.6, min_crossings=2,
                        max_tries=20000),
    fig_size=(2, 2), title=None, axis_limit=1.25, point_size=90, marker_edge_width=0.8,
    age_colors=None, show_centroid_path=True, path_color=None, line_width=1.4,
    path_style="-", show_path_arrows=True, arrow_size=11, show_markers=True,
    centroid_marker_size=16, show_grid=True, variance=None, show_legends=False,
    title_size=14, label_size=11, tick_size=9.5, legend_size=9, background="white",
    ink="dark", dpi=300, formats=("png", "svg"), file_name="concept/pca_unstructured")


# %% [markdown]
# ## 2 · Are there clear patterns of gene expression?
#
# Both heatmaps show the row z-scores of all age-associated genes (LRT FDR < 0.05,
# sex effect removed) from `age_heatmap.csv`, with the samples in age order (female,
# then male). Only the values change, never the drawing: strips, text and edges
# stay sharp.
#
# - `row_order`: `"profile"` keeps the k-means profile order of the real heatmap;
#   `"shuffled"` puts the genes in a random order (`seed`).
# - `blur`: width (Gaussian σ, in genes) of the smoothing along the genes; `0` is off.
#   `blur_samples` smooths across neighbouring samples in the same way.
# - `keep_intensity`: smoothing genes in random order averages reds and blues away
#   (at `blur=25` the spread of the values drops about ninefold and the map turns
#   almost white). With `True` the smoothed values are rescaled to the spread of
#   the unsmoothed matrix, so the colours stay as strong as in the real heatmap
#   and only the gene-level detail is lost. The colours are then no longer the
#   genes' z-scores.
# - `contrast` multiplies the values after smoothing: below 1 washes the colours out,
#   above 1 makes them stronger. 1 leaves them unchanged.
# - `interpolation` is passed to `imshow`. There are many more genes than pixel
#   rows, so `"antialiased"` averages the genes that fall on one pixel row (as in
#   the real heatmap); `"nearest"` picks one of them.

# %%
def plot_concept_heatmap(row_order="profile", seed=1, blur=0, blur_samples=0,
                         keep_intensity=True, contrast=1.0,
                         fig_size=(4.6, 6.0), title=None, vlim=2.5, cmap=None,
                         interpolation="antialiased", age_colors=None, sex_colors=None,
                         show_age_strip=True, age_strip_annot="Age", show_sex_strip=True, show_age_labels=True,
                         show_column_labels=False, show_colorbar=True, show_legends=False,
                         strip_height=0.035, title_size=14, label_size=10.5,
                         tick_size=8.5, legend_size=8.5, background="white", ink="dark",
                         dpi=300, formats=("png", "svg"), file_name="concept/heatmap_sharp"):
    """Heatmap of the age-associated genes with optional gene shuffle, smoothing and contrast."""
    th = theme(background, ink)
    ages = dict(zip(AGES, age_colors or th["ages"]))
    sexes = sex_colors or th["sex"]
    matrix = heatmap_z[LEAF_ORDER].to_numpy()
    if row_order == "shuffled":
        matrix = matrix[np.random.default_rng(seed).permutation(len(matrix))]
    elif row_order != "profile":
        raise ValueError("row_order must be 'profile' or 'shuffled'")
    if blur or blur_samples:
        smoothed = gaussian_filter(matrix, sigma=(blur, blur_samples), mode="nearest")
        matrix = smoothed / smoothed.std() * matrix.std() if keep_intensity else smoothed
    matrix = matrix * contrast
    strips = [(age_strip_annot, [ages[AGE_OF[s]] for s in LEAF_ORDER])] if show_age_strip else []
    if show_sex_strip:
        strips.append(("Sex", [sexes[SEX_OF[s]] for s in LEAF_ORDER]))
    with plt.rc_context(th["rc"]):
        fig = plt.figure(figsize=fig_size, layout="constrained")
        grid = fig.add_gridspec(len(strips) + 1, 1,
                                height_ratios=[strip_height] * len(strips) + [1], hspace=0.005)
        heat_ax = fig.add_subplot(grid[-1, 0])
        image = heat_ax.imshow(matrix, aspect="auto", cmap=cmap or th["cmap"],
                               vmin=-vlim, vmax=vlim, interpolation=interpolation,
                               extent=(0, len(LEAF_ORDER), len(matrix), 0))
        heat_ax.set_yticks([])
        for spine in heat_ax.spines.values():
            spine.set_visible(False)
        if show_column_labels:
            heat_ax.set_xticks(np.arange(len(LEAF_ORDER)) + .5,
                               [SEX_OF[s][0].upper() for s in LEAF_ORDER])
            heat_ax.tick_params(axis="x", length=0, labelsize=tick_size)
        else:
            heat_ax.set_xticks([])
        strip_axes = []
        for row, (name, colors) in enumerate(strips):
            strip_ax = fig.add_subplot(grid[row, 0], sharex=heat_ax)
            strip_ax.imshow([[to_rgb(c) for c in colors]], aspect="auto",
                            extent=(0, len(LEAF_ORDER), 1, 0), interpolation="nearest")
            strip_ax.set_yticks([])
            strip_ax.tick_params(length=0, labelbottom=False)
            strip_ax.text(-.012, .5, name, transform=strip_ax.transAxes, ha="right",
                          va="center", fontsize=tick_size)
            for spine in strip_ax.spines.values():
                spine.set_visible(False)
            strip_axes.append(strip_ax)
        if show_age_labels:
            top_ax = strip_axes[0] if strip_axes else heat_ax
            for age in AGES:
                columns = [i for i, s in enumerate(LEAF_ORDER) if AGE_OF[s] == age]
                top_ax.text(np.mean(columns) + .5, 1.12, age, ha="center", va="bottom",
                            fontsize=tick_size, weight="bold", color=ages[age],
                            transform=transforms.blended_transform_factory(
                                top_ax.transData, top_ax.transAxes))
        if show_colorbar:
            colorbar = fig.colorbar(image, ax=heat_ax, location="right", shrink=.35,
                                    aspect=14, pad=.02, ticks=[-vlim, 0, vlim])
            colorbar.set_label("Row z-score", fontsize=label_size)
            colorbar.ax.tick_params(labelsize=tick_size, length=0)
            colorbar.outline.set_visible(False)
        if show_legends:
            handles = []
            if show_age_strip:
                handles += [Patch(color=ages[a], label=a) for a in AGES]
            if show_sex_strip:
                handles += [Patch(color=sexes[s], label=SEX_LABELS[s]) for s in SEX_MARKERS]
            if handles:
                fig.legend(handles=handles, title="Samples", fontsize=legend_size,
                           title_fontsize=legend_size, loc="outside right upper",
                           alignment="left")
        if title:
            fig.suptitle(title, fontsize=title_size, weight="bold", x=0.02, ha="left")
        save_figure(fig, file_name, formats, dpi, background)


# %% [markdown]
# ### No visible pattern
# The same genes in random order, with the colours smoothed along the genes.

# %%
plot_concept_heatmap(
    row_order="shuffled", seed=1, blur=25, blur_samples=0, keep_intensity=True, contrast=1.0,
    fig_size=(3, 2.5), title=None, vlim=2.5, cmap=None, interpolation="antialiased",
    age_colors=None, sex_colors=None, show_age_strip=True, age_strip_annot="",
    show_sex_strip=False, show_age_labels=True, show_column_labels=False, show_colorbar=False,
    show_legends=False, strip_height=0.035,
    title_size=14, label_size=10.5, tick_size=8.5, legend_size=8.5, background="white",
    ink="dark", dpi=300, formats=("png", "svg"), file_name="concept/heatmap_blurred")

# %% [markdown]
# ### Clear patterns
# The real heatmap: genes in k-means profile order, values unchanged.

# %%
plot_concept_heatmap(
    row_order="profile", seed=1, blur=0, blur_samples=0, keep_intensity=True, contrast=1.0,
    fig_size=(3, 2.5), title=None, vlim=2.5, cmap=None, interpolation="antialiased",
    age_colors=None, sex_colors=None, show_age_strip=True, age_strip_annot="",
    show_sex_strip=False, show_age_labels=True, show_column_labels=False, show_colorbar=False,
    show_legends=False, strip_height=0.035,
    title_size=14, label_size=10.5, tick_size=8.5, legend_size=8.5, background="white",
    ink="dark", dpi=300, formats=("png", "svg"), file_name="concept/heatmap_sharp")


# %% [markdown]
# ## 3 · Trajectory shapes
#
# Schematic versions of the GO trajectories in `presentation_plots.py` (section 6).
# Each curve is the trajectory of the first term `plot_go_trajectories` picks for
# its shape, computed in the same way: the term's leading-edge genes in its most
# significant age-vs-rest test, VST expression z-scored per gene across the 12 mice,
# averaged per age. The band is the IQR across those genes.
#
# | Shape | GO term |
# | --- | --- |
# | Decreasing | GO:0022613 ribonucleoprotein complex biogenesis |
# | Increasing | GO:0048167 regulation of synaptic plasticity |
# | Transient | GO:0001525 angiogenesis (peak at P10) |
#
# The age means and the band edges are smoothed with a smoothing spline
# (`smoothing`: 0 runs the curve through the age means, larger values make it
# smoother). The fit uses the age axis rescaled to 0–1, so `smoothing` acts the
# same with true and with equal spacing.
#
# By default the figures carry only the axis titles and the first and last age
# (`age_ticks="ends"`). The labels of the real figures can be switched back on:
# `age_ticks="all"`, `show_y_ticks`, `show_points` (the age means), `show_zero_line`,
# `show_axis_break`, `dashed_adult_segment`, `show_legend`, `show_term_label` (GO
# term and gene count under the title) and `title`.

# %%
require_tables(["vst_expression.csv", "GO_BP_GSEA_across_ages.csv"])
vst = pd.read_csv(DATA / "vst_expression.csv", index_col=0)[SAMPLES]
go_age = pd.read_csv(DATA / "GO_BP_GSEA_across_ages.csv")
go_age = go_age[go_age["contrast"].isin([f"{age} vs rest" for age in AGES])].copy()
go_age["age"] = go_age["contrast"].str.removesuffix(" vs rest")
TRAJECTORY_TERMS = {"DOWN": "GO:0022613", "UP": "GO:0048167", "TRANSIENT": "GO:0001525"}


def term_trajectory(term):
    """Age means and gene IQR of a term's leading edge (as in `presentation_plots.py`)."""
    rows = (go_age[go_age["ID"] == term].assign(abs_nes=lambda d: d["NES"].abs())
            .sort_values(["p.adjust", "pvalue", "abs_nes"], ascending=[True, True, False]))
    if rows.empty:
        raise ValueError(f"{term} was not tested in the age-vs-rest GSEA")
    best = rows.iloc[0]
    genes = [g for g in dict.fromkeys(best["core_enrichment"].split("/")) if g in vst.index]
    x = vst.loc[genes]
    x = x[x.std(axis=1) > 0]
    z = x.sub(x.mean(axis=1), axis=0).div(x.std(axis=1), axis=0)
    gene_means = z.T.groupby(AGE_OF.loc[z.columns].to_numpy()).mean().T[AGES]
    return {"mean": gene_means.mean().to_numpy(), "low": gene_means.quantile(.25).to_numpy(),
            "high": gene_means.quantile(.75).to_numpy(), "n": len(z),
            "label": f"{best['Description']} ({term})", "best_age": best["age"]}


def smooth_curve(x, y, smoothing, n_points):
    """Smoothing spline through (x, y) on x rescaled to 0–1, evaluated at n_points."""
    unit = (x - x[0]) / (x[-1] - x[0])
    grid = np.linspace(0, 1, n_points)
    values = make_smoothing_spline(unit, y, lam=smoothing * 1e-3 if smoothing else 0)(grid)
    return x[0] + grid * (x[-1] - x[0]), values


def plot_concept_trajectory(shape="DOWN", term=None, smoothing=1.0, n_points=300,
                            color=None, line_width=3.0, show_band=True, band_alpha=0.22,
                            equal_spacing=False, adult_gap=4.0, fig_size=(3.0, 2.2),
                            title=None, x_label="Age", y_label="Expression",
                            age_ticks="ends", show_y_ticks=False, show_points=False,
                            point_size=24, show_zero_line=False, show_grid=False,
                            show_axis_break=False, dashed_adult_segment=False,
                            show_legend=False, show_term_label=False, title_size=12,
                            label_size=10, tick_size=9, legend_size=8, background="white",
                            ink="dark", dpi=300, formats=("png", "svg"),
                            file_name="concept/trajectory_decreasing"):
    """Smoothed schematic trajectory of one shape ("DOWN", "UP" or "TRANSIENT").

    `term` None uses TRAJECTORY_TERMS[shape]; `color` None uses the shape colour.
    `age_ticks` is "ends" (first and last age), "all" or None.
    """
    th = theme(background, ink)
    color = color or th["shapes"][shape]
    data = term_trajectory(term or TRAJECTORY_TERMS[shape])
    positions = (np.arange(len(AGES), dtype=float) if equal_spacing
                 else np.array([*AGE_DAYS, AGE_DAYS[-1] + adult_gap], dtype=float))
    x, mean = smooth_curve(positions, data["mean"], smoothing, n_points)
    with plt.rc_context(th["rc"]):
        fig, ax = plt.subplots(figsize=fig_size, layout="constrained")
        drawn = [mean]
        if show_band:
            _, low = smooth_curve(positions, data["low"], smoothing, n_points)
            _, high = smooth_curve(positions, data["high"], smoothing, n_points)
            ax.fill_between(x, low, high, color=color, alpha=band_alpha, lw=0, zorder=2)
            drawn += [low, high]
        adult = x >= positions[-2]
        if dashed_adult_segment:
            ax.plot(x[~adult], mean[~adult], color=color, lw=line_width, zorder=4,
                    label=SHAPE_NAMES[shape])
            ax.plot(x[adult], mean[adult], color=color, lw=line_width, zorder=4,
                    ls=(0, (2.5, 1.8)))
        else:
            ax.plot(x, mean, color=color, lw=line_width, zorder=4, label=SHAPE_NAMES[shape])
        if show_points:
            ax.scatter(positions, data["mean"], s=point_size, color=color,
                       edgecolor=th["marker_edge"], linewidth=.6, zorder=5)
            drawn.append(data["mean"])
        values = np.concatenate(drawn)
        margin = .08 * np.ptp(values)
        ax.set_ylim(values.min() - margin, values.max() + margin)
        span = positions[-1] - positions[0]
        ax.set_xlim(positions[0] - .04 * span, positions[-1] + .04 * span)
        if show_grid:
            ax.grid(axis="y", zorder=0)
        if show_zero_line and values.min() < 0 < values.max():
            ax.axhline(0, color=th["muted"], lw=.7, alpha=.6, zorder=0)
        if age_ticks == "all":
            ax.set_xticks(positions, AGES)
        elif age_ticks == "ends":
            ax.set_xticks(positions[[0, -1]], [AGES[0], AGES[-1]])
        elif age_ticks is None:
            ax.set_xticks([])
        else:
            raise ValueError("age_ticks must be 'ends', 'all' or None")
        ax.tick_params(axis="x", labelsize=tick_size)
        if show_y_ticks:
            ax.tick_params(axis="y", labelsize=tick_size)
        else:
            ax.set_yticks([])
        if x_label:
            ax.set_xlabel(x_label, fontsize=label_size)
        if y_label:
            ax.set_ylabel(y_label, fontsize=label_size)
        if show_axis_break and not equal_spacing:
            x_break = (positions[-2] + positions[-1]) / 2
            ax.plot([x_break], [0], transform=transforms.blended_transform_factory(
                        ax.transData, ax.transAxes), ls="", marker=[(-1, -1.8), (1, 1.8)],
                    markersize=7, mew=1, color=th["fg"], clip_on=False, zorder=6)
        if show_legend:
            handles = [Line2D([], [], color=color, lw=line_width, label=SHAPE_NAMES[shape])]
            if show_band:
                handles.append(Patch(color=color, alpha=band_alpha, label="Gene IQR (25–75%)"))
            ax.legend(handles=handles, fontsize=legend_size, loc="best")
        if title:
            ax.set_title(title, fontsize=title_size, loc="left", weight="bold",
                         pad=18 if show_term_label else 6)
        if show_term_label:
            ax.annotate(f"{data['label']} · {data['n']} leading-edge genes",
                        xy=(0, 1), xycoords="axes fraction", xytext=(0, 4),
                        textcoords="offset points", ha="left", va="bottom",
                        fontsize=legend_size, color=th["muted"])
        save_figure(fig, file_name, formats, dpi, background)


# %% [markdown]
# ### Decreasing

# %%
plot_concept_trajectory(
    shape="DOWN", term=None, smoothing=1.0, n_points=300, color=None, line_width=3.0,
    show_band=True, band_alpha=0.22, equal_spacing=False, adult_gap=4.0, fig_size=(3.0, 2.2),
    title=None, x_label="Age", y_label="Expression", age_ticks="ends", show_y_ticks=False,
    show_points=False, point_size=24, show_zero_line=False, show_grid=False,
    show_axis_break=False, dashed_adult_segment=False, show_legend=False,
    show_term_label=False, title_size=12, label_size=10, tick_size=9, legend_size=8,
    background="white", ink="dark", dpi=300, formats=("png", "svg"),
    file_name="concept/trajectory_decreasing")

# %% [markdown]
# ### Increasing

# %%
plot_concept_trajectory(
    shape="UP", term=None, smoothing=1.0, n_points=300, color=None, line_width=3.0,
    show_band=True, band_alpha=0.22, equal_spacing=False, adult_gap=4.0, fig_size=(3.0, 2.2),
    title=None, x_label="Age", y_label="Expression", age_ticks="ends", show_y_ticks=False,
    show_points=False, point_size=24, show_zero_line=False, show_grid=False,
    show_axis_break=False, dashed_adult_segment=False, show_legend=False,
    show_term_label=False, title_size=12, label_size=10, tick_size=9, legend_size=8,
    background="white", ink="dark", dpi=300, formats=("png", "svg"),
    file_name="concept/trajectory_increasing")

# %% [markdown]
# ### Transient

# %%
plot_concept_trajectory(
    shape="TRANSIENT", term=None, smoothing=1.0, n_points=300, color=None, line_width=3.0,
    show_band=True, band_alpha=0.22, equal_spacing=False, adult_gap=4.0, fig_size=(3.0, 2.2),
    title=None, x_label="Age", y_label="Expression", age_ticks="ends", show_y_ticks=False,
    show_points=False, point_size=24, show_zero_line=False, show_grid=False,
    show_axis_break=False, dashed_adult_segment=False, show_legend=False,
    show_term_label=False, title_size=12, label_size=10, tick_size=9, legend_size=8,
    background="white", ink="dark", dpi=300, formats=("png", "svg"),
    file_name="concept/trajectory_transient")
