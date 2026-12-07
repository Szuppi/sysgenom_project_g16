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
# # L4 presentation plots
#
# Run `Rscript codebase/analysis/L4_analysis.R` from the repository root first. It
# writes the tables this notebook reads to `results/final_results/plot_data/`.
#
# Every figure is made by a function defined in its own section. Each call lists
# all of the function's parameters, so you can change a figure by editing its call.
# Figures are saved as PNG and SVG (editable text) under
# `results/final_results/figures/`.
#
# Parameters shared by most functions:
#
# | Parameter | Meaning |
# | --- | --- |
# | `fig_size` | `(width, height)` in inches |
# | `title` | Title text, `None` hides it |
# | `title_size`, `label_size`, `tick_size`, `legend_size`, `annot_size` | Font sizes (pt) of the title, axis titles, tick labels, legend and other text |
# | `line_width`, `marker_size`, `show_markers` | Line and marker styling |
# | `band`, `band_alpha` | Shaded band: `"genes_iqr"` (IQR across the genes of a set), `"spread"` (range of the two mice) or `None` |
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
from textwrap import fill

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import transforms
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm, to_hex, to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, Patch, Rectangle
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import dendrogram
from scipy.stats import spearmanr

ROOT = next(path for path in [Path.cwd(), *Path.cwd().parents]
            if (path / "codebase/analysis/L4_analysis.R").is_file())
DATA = ROOT / "results/final_results/plot_data"
FIGURES = ROOT / "results/final_results/figures"
GENE_SET_FILE = ROOT / "codebase/analysis/presentation_gene_sets.csv"
ANNOTATION_FILE = ROOT / "data/preprocessed/L4_gene_annotation.csv"

TABLES = [
    "sample_metadata_used.csv", "pca_scores.csv", "pca_variance.csv", "sample_linkage.csv",
    "sample_clusters.csv", "age_heatmap.csv", "age_heatmap_profiles.csv",
    "age_heatmap_centroids.csv", "wald_stage_contrasts.csv", "GO_BP_GSEA_across_ages.csv",
    "GO_BP_members.csv", "vst_expression.csv", "log_normalized_counts.csv",
    "oligo_leading_edge_intersections.csv", "age_LRT.csv",
]
missing_tables = [name for name in TABLES if not (DATA / name).is_file()]
if missing_tables:
    raise FileNotFoundError(
        f"Missing tables in {DATA}: {', '.join(missing_tables)}. Run "
        "`Rscript codebase/analysis/L4_analysis.R` from the repository root first."
    )

# Keep SVG text as text so it stays editable in Figma.
mpl.rcParams["svg.fonttype"] = "none"
mpl.rcParams["svg.hashsalt"] = "l4-presentation"  # stable SVG element ids between runs

# %% [markdown]
# ### Palette and backgrounds
#
# Ages use an ordered viridis palette. Sex is shown by marker shape (● female,
# ▲ male). Blue means lower or decreasing and rust means higher or increasing;
# the same diverging map is used for heatmap z-scores and GO NES. Transient
# profiles are violet. Independent gene sets use teal, amber and plum.

# %%
AGES = ["P4", "P6", "P8", "P10", "P14", "Adult"]
AGE_DAYS = [4, 6, 8, 10, 14]  # Adult (P180) is placed after an axis break.
SEX_MARKERS = {"female": "o", "male": "^"}
SEX_LABELS = {"female": "Female", "male": "Male"}
SHAPES = ["DOWN", "UP", "TRANSIENT"]
SHAPE_NAMES = {"DOWN": "Decreasing", "UP": "Increasing", "TRANSIENT": "Transient"}

PALETTES = {
    "light": {
        "fg": "#1d1d1f", "muted": "#5f6368", "grid": "#e8e8e8", "solid": "#ffffff",
        "marker_edge": "#ffffff", "neutral": "#c5cbd1", "gene_line": "#c8c8c8",
        "lower": "#2a6a9e", "higher": "#b4472a", "transient": "#7b4fa6",
        "sets": ["#0e7c78", "#c98a0c", "#8b3f8e"],
        "sex": {"female": "#d7d7d7", "male": "#6e6e6e"},
        "significance": "#e0201b",
        "viridis": (0.0, 0.86),
        "diverging": ["#1f4f7a", "#5d93c2", "#f6f6f6", "#e0906b", "#8e2d16"],
    },
    "dark": {
        "fg": "#ececec", "muted": "#a3a3a3", "grid": "#303030", "solid": "#000000",
        "marker_edge": "#000000", "neutral": "#4f565c", "gene_line": "#5a5a5a",
        "lower": "#6aaee0", "higher": "#f08a5d", "transient": "#b48ddb",
        "sets": ["#3cc4bd", "#f2b33d", "#d07fd3"],
        "sex": {"female": "#5c5c5c", "male": "#cfcfcf"},
        "significance": "#ff3b30",
        "viridis": (0.38, 1.0),
        "diverging": ["#a8d0f0", "#3a76a8", "#141414", "#b0532f", "#f6b08e"],
    },
}


def theme(background="white", ink="dark"):
    """Colors and matplotlib settings for one background."""
    if background not in {"white", "black", "transparent"}:
        raise ValueError("background must be 'white', 'black' or 'transparent'")
    if ink not in {"dark", "light"}:
        raise ValueError("ink must be 'dark' or 'light'")
    dark = background == "black" or (background == "transparent" and ink == "light")
    th = dict(PALETTES["dark" if dark else "light"])
    lo, hi = th["viridis"]
    th["ages"] = [to_hex(mpl.colormaps["viridis"](v)) for v in np.linspace(lo, hi, len(AGES))]
    th["shapes"] = {"DOWN": th["lower"], "UP": th["higher"], "TRANSIENT": th["transient"]}
    th["cmap"] = LinearSegmentedColormap.from_list("diverging", th["diverging"])
    th["dark"] = dark
    face = {"white": "#ffffff", "black": "#000000", "transparent": "none"}[background]
    th["rc"] = {
        "figure.facecolor": face, "axes.facecolor": face, "savefig.facecolor": face,
        "text.color": th["fg"], "axes.labelcolor": th["fg"], "axes.titlecolor": th["fg"],
        "axes.edgecolor": th["fg"], "xtick.color": th["fg"], "ytick.color": th["fg"],
        "xtick.labelcolor": th["fg"], "ytick.labelcolor": th["fg"],
        "legend.labelcolor": th["fg"], "legend.frameon": False,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": 0.9, "grid.color": th["grid"], "grid.linewidth": 0.8,
        "xtick.major.width": 0.9, "ytick.major.width": 0.9,
        "xtick.major.size": 4, "ytick.major.size": 4,
        "xtick.major.pad": 4, "ytick.major.pad": 4,
        "lines.solid_capstyle": "round", "lines.dash_capstyle": "round",
    }
    return th


def save_figure(fig, file_name, formats, dpi, background):
    """Save one figure in every format and show it in the notebook."""
    paths = []
    for fmt in formats:
        path = FIGURES / f"{file_name}.{fmt}"
        path.parent.mkdir(parents=True, exist_ok=True)
        metadata = {"Date": None} if fmt in {"svg", "pdf"} else None
        fig.savefig(path, dpi=dpi, transparent=background == "transparent", metadata=metadata)
        paths.append(path)
    if "ipykernel" in sys.modules:
        from IPython.display import SVG, Image, display
        png = next((path for path in paths if path.suffix == ".png"), None)
        width = int(fig.get_figwidth() * 96)
        display(Image(filename=str(png), width=width) if png else SVG(filename=str(paths[0])))
    plt.close(fig)


def freeze_layout(fig):
    """Run the constrained layout once and fix the axes positions.

    Labels and boxes that are sized in points are added afterwards.
    """
    fig.draw_without_rendering()
    fig.set_layout_engine("none")


def place_labels(ax, xs, ys, labels, directions, fontsize, color, line_color, line_width,
                 avoid_xy=None, avoid_radius=5, obstacles=()):
    """Label points without overlapping each other (a small adjustText stand-in).

    `directions` is +1 to prefer labels on the right and -1 for the left.
    Labels also avoid the points in `avoid_xy` (radius in points) and the
    artists in `obstacles`. Call `freeze_layout` before using it.
    """
    fig = ax.figure
    renderer = fig.canvas.get_renderer()
    frame = ax.get_window_extent(renderer)
    placed = [artist.get_window_extent(renderer) for artist in obstacles]
    radius_px = avoid_radius * fig.dpi / 72
    points = ax.transData.transform(np.column_stack([xs, ys]) if avoid_xy is None
                                    else np.asarray(avoid_xy, dtype=float))
    point_boxes = [transforms.Bbox.from_extents(px - radius_px, py - radius_px,
                                                px + radius_px, py + radius_px)
                   for px, py in points]
    angles = [45, 20, 70, 0, 100, -25, 135, 160, -60, 180, -120, -90]
    own = ax.transData.transform(np.column_stack([xs, ys]))
    for x, y, label, direction, own_xy in zip(xs, ys, labels, directions, own):
        others = [b for b, (px, py) in zip(point_boxes, points)
                  if not np.allclose((px, py), own_xy)]
        candidates = [(r, a if direction > 0 else 180 - a)
                      for r in (12, 22, 34, 48, 64) for a in angles]
        chosen = None
        for radius, angle in candidates:
            dx = radius * np.cos(np.radians(angle))
            dy = radius * np.sin(np.radians(angle))
            ha = "left" if dx > 2 else "right" if dx < -2 else "center"
            va = "bottom" if dy > 2 else "top" if dy < -2 else "center"
            text = ax.annotate(
                label, (x, y), xytext=(dx, dy), textcoords="offset points",
                ha=ha, va=va, fontsize=fontsize, color=color, zorder=6,
                arrowprops=dict(arrowstyle="-", color=line_color, lw=line_width,
                                shrinkA=0, shrinkB=2.5),
            )
            # Text only (an Annotation's extent also covers its leader line).
            text.update_positions(renderer)
            box = mpl.text.Text.get_window_extent(text, renderer).expanded(1.08, 1.2)
            inside = (box.x0 >= frame.x0 and box.x1 <= frame.x1
                      and box.y0 >= frame.y0 and box.y1 <= frame.y1)
            if inside and not any(box.overlaps(other) for other in [*placed, *others]):
                placed.append(box)
                chosen = text
                break
            text.remove()
        if chosen is None:
            radius, angle = candidates[0]
            ax.annotate(label, (x, y),
                        xytext=(radius * np.cos(np.radians(angle)),
                                radius * np.sin(np.radians(angle))),
                        textcoords="offset points", fontsize=fontsize, color=color,
                        zorder=6, arrowprops=dict(arrowstyle="-", color=line_color,
                                                  lw=line_width, shrinkA=0, shrinkB=2.5))


# %% [markdown]
# ### Data

# %%
meta = pd.read_csv(DATA / "sample_metadata_used.csv", index_col=0)
SAMPLES = meta.index.tolist()
AGE_OF = meta["age"]
SEX_OF = meta["sex"]

pca_scores = pd.read_csv(DATA / "pca_scores.csv")
pca_variance = pd.read_csv(DATA / "pca_variance.csv")

# Sample tree, leaf order and the four stage blocks.
sample_linkage = pd.read_csv(DATA / "sample_linkage.csv")
LINKAGE = sample_linkage.to_numpy(dtype=float)
LEAF_ORDER = [SAMPLES[i] for i in dendrogram(LINKAGE, no_plot=True)["leaves"]]
sample_clusters = pd.read_csv(DATA / "sample_clusters.csv", index_col="sample")["cluster"]
leaf_clusters = sample_clusters.loc[LEAF_ORDER].to_numpy()
BLOCK_EDGES = [0, *(np.flatnonzero(np.diff(leaf_clusters)) + 1), len(LEAF_ORDER)]
BLOCK_NAMES = ["–".join(dict.fromkeys(AGE_OF.loc[LEAF_ORDER[a:b]])) if b - a > 2
               else AGE_OF.loc[LEAF_ORDER[a]]
               for a, b in zip(BLOCK_EDGES, BLOCK_EDGES[1:])]
BLOCK_NAMES = [name.replace("P6–P8–P10", "P6–P10") for name in BLOCK_NAMES]
if BLOCK_NAMES != ["P4", "P6–P10", "P14", "Adult"]:
    raise ValueError(f"The sample tree no longer gives the expected stage blocks: {BLOCK_NAMES}")

heatmap_z = pd.read_csv(DATA / "age_heatmap.csv", index_col=0)
heatmap_profiles = pd.read_csv(DATA / "age_heatmap_profiles.csv")
heatmap_centroids = pd.read_csv(DATA / "age_heatmap_centroids.csv", index_col="profile")
wald = pd.read_csv(DATA / "wald_stage_contrasts.csv")

# Expression matrices (stable Ensembl IDs, samples in metadata order).
vst = pd.read_csv(DATA / "vst_expression.csv", index_col=0)[SAMPLES]
log_counts = pd.read_csv(DATA / "log_normalized_counts.csv", index_col=0)[SAMPLES]
annotation = pd.read_csv(ANNOTATION_FILE)
SYMBOLS = dict(zip(annotation["gene_id"].str.replace(r"\.\d+$", "", regex=True),
                   annotation["gene_name"]))
gene_sets = pd.read_csv(GENE_SET_FILE)

# GO BP GSEA for the six age-vs-rest contrasts, as ID x age tables.
go_all = pd.read_csv(DATA / "GO_BP_GSEA_across_ages.csv")
AGE_CONTRASTS = {f"{age} vs rest": age for age in AGES}
go_age = go_all[go_all["contrast"].isin(AGE_CONTRASTS)].copy()
go_age["age"] = go_age["contrast"].map(AGE_CONTRASTS)
GO_NES = go_age.pivot(index="ID", columns="age", values="NES")[AGES]
GO_PADJ = go_age.pivot(index="ID", columns="age", values="p.adjust")[AGES]
GO_NAMES = go_age.drop_duplicates("ID").set_index("ID")["Description"]
GO_MEMBERS = (pd.read_csv(DATA / "GO_BP_members.csv")
              .groupby("ID")["gene"].apply(frozenset).to_dict())
# Leading edge (the fgsea core genes, in rank order) of each term in each
# age-vs-rest contrast, and the age-associated genes (LRT adjusted p < 0.05).
GO_LEADING_EDGE = {(row.ID, row.age): tuple(row.core_enrichment.split("/"))
                   for row in go_age.itertuples() if isinstance(row.core_enrichment, str)}
age_lrt = pd.read_csv(DATA / "age_LRT.csv")
AGE_GENES = frozenset(age_lrt.loc[age_lrt["padj"] < .05, "gene_id"]
                      .str.replace(r"\.\d+$", "", regex=True))

# Ranking used by the GO matrix and the trajectory picker: each term's best
# age-vs-rest contrast by adjusted p, then raw p, then |NES|, then GO ID.
go_best = (go_age.assign(abs_nes=go_age["NES"].abs())
           .sort_values(["p.adjust", "pvalue", "abs_nes", "ID"],
                        ascending=[True, True, False, True])
           .drop_duplicates("ID")
           .rename(columns={"p.adjust": "padj", "age": "best_age"})
           [["ID", "Description", "best_age", "padj", "pvalue", "NES"]]
           .reset_index(drop=True))
GO_BEST_AGE = go_best.set_index("ID")["best_age"]
print(f"{len(SAMPLES)} samples · {len(vst):,} genes · {len(GO_NES):,} GO terms tested · "
      f"{(go_best['padj'] < .05).sum():,} significant in an age-vs-rest contrast")

# %% [markdown]
# ## 1 · PCA
# Variance-stabilized expression of the 500 most variable genes (DESeq2 `plotPCA`).

# %%
def plot_pca(fig_size=(6.6, 4.6), title="PCA of the 12 L4 samples", point_size=90,
             marker_edge_width=0.8, age_colors=None, show_centroid_path=True,
             path_color=None, line_width=1.4, path_style="-", show_path_arrows=True,
             show_markers=True, centroid_marker_size=16, show_pair_lines=False,
             pair_line_width=0.8, show_point_labels=True, show_grid=True,
             title_size=14, label_size=11, tick_size=9.5, legend_size=9, annot_size=7.5,
             background="white", ink="dark", dpi=300, formats=("png", "svg"),
             file_name="pca/pca_scatter"):
    """PC1 vs PC2. `show_markers` marks the age centroids on the path."""
    th = theme(background, ink)
    colors = dict(zip(AGES, age_colors or th["ages"]))
    path_color = path_color or th["muted"]
    variance = pca_variance.set_index("component")["percent"]
    with plt.rc_context(th["rc"]):
        fig, ax = plt.subplots(figsize=fig_size, layout="constrained")
        if show_grid:
            ax.grid(alpha=.9, zorder=0)
        if show_pair_lines:
            for age in AGES:
                pair = pca_scores[pca_scores["age"] == age]
                ax.plot(pair["PC1"], pair["PC2"], color=colors[age], lw=pair_line_width,
                        alpha=.7, zorder=1)
        if show_centroid_path:
            centroids = pca_scores.groupby("age")[["PC1", "PC2"]].mean().loc[AGES]
            ax.plot(centroids["PC1"], centroids["PC2"], color=path_color, lw=line_width,
                    ls=path_style, alpha=.8, zorder=1)
            if show_path_arrows:
                for (x0, y0), (x1, y1) in zip(centroids.values[:-1], centroids.values[1:]):
                    mid = (x0 + (x1 - x0) * .55, y0 + (y1 - y0) * .55)
                    ax.add_patch(FancyArrowPatch(
                        (x0 + (x1 - x0) * .45, y0 + (y1 - y0) * .45), mid,
                        arrowstyle="-|>", mutation_scale=11, color=path_color,
                        lw=line_width, alpha=.8, zorder=1))
            if show_markers:
                ax.scatter(centroids["PC1"], centroids["PC2"], s=centroid_marker_size,
                           color=path_color, zorder=2, lw=0)
        for age in AGES:
            for sex, marker in SEX_MARKERS.items():
                point = pca_scores[(pca_scores["age"] == age) & (pca_scores["sex"] == sex)]
                ax.scatter(point["PC1"], point["PC2"], s=point_size, marker=marker,
                           color=colors[age], edgecolor=th["marker_edge"],
                           linewidth=marker_edge_width, zorder=3)
        ax.set_xlabel(f"PC1 ({variance['PC1']:.1f}% of variance)", fontsize=label_size)
        ax.set_ylabel(f"PC2 ({variance['PC2']:.1f}% of variance)", fontsize=label_size)
        ax.tick_params(labelsize=tick_size)
        ax.margins(.12)
        age_legend = ax.legend(
            handles=[Line2D([], [], marker="o", ls="", color=colors[a], markersize=8, label=a)
                     for a in AGES],
            title="Age", fontsize=legend_size, title_fontsize=legend_size,
            loc="upper left", bbox_to_anchor=(1.01, 1), alignment="left")
        ax.add_artist(age_legend)
        ax.legend(handles=[Line2D([], [], marker=m, ls="", color=th["muted"], markersize=8,
                                  label=SEX_LABELS[s]) for s, m in SEX_MARKERS.items()],
                  title="Sex", fontsize=legend_size, title_fontsize=legend_size,
                  loc="upper left", bbox_to_anchor=(1.01, .42), alignment="left")
        if title:
            ax.set_title(title, fontsize=title_size, loc="left", weight="bold", pad=12)
        if show_point_labels:
            freeze_layout(fig)
            centroid_xy = pca_scores.groupby("age")[["PC1", "PC2"]].mean().to_numpy()
            sample_xy = pca_scores[["PC1", "PC2"]].to_numpy()
            labels = [f"{a} {s[0].upper()}" for a, s in zip(pca_scores["age"], pca_scores["sex"])]
            place_labels(ax, pca_scores["PC1"], pca_scores["PC2"], labels,
                         np.sign(pca_scores["PC1"] - pca_scores["PC1"].mean()),
                         annot_size, th["muted"], th["neutral"], .6,
                         avoid_xy=np.vstack([sample_xy, centroid_xy]),
                         avoid_radius=np.sqrt(point_size) / 2 + 1)
        save_figure(fig, file_name, formats, dpi, background)


plot_pca(fig_size=(6.6, 4.6), title="PCA of the 12 L4 samples", point_size=90,
         marker_edge_width=0.8, age_colors=None, show_centroid_path=True, path_color=None,
         line_width=1.4, path_style="-", show_path_arrows=True, show_markers=True,
         centroid_marker_size=16, show_pair_lines=False, pair_line_width=0.8,
         show_point_labels=True, show_grid=True, title_size=14, label_size=11,
         tick_size=9.5, legend_size=9, annot_size=7.5, background="white", ink="dark",
         dpi=300, formats=("png", "svg"), file_name="pca/pca_scatter")


# %%
def plot_scree(n_pcs=11, fig_size=(6.4, 4.4), title="Variance explained by each component",
               per_pc_color=None, cumulative_color=None, line_width=2.0, marker_size=7,
               show_markers=True, show_fill=True, fill_alpha=0.14, show_values=True,
               value_decimals=1, show_grid=True, show_legend=True, legend_loc="center right",
               title_size=14, label_size=11, tick_size=9.5, legend_size=9, annot_size=8,
               background="white", ink="dark", dpi=300, formats=("png", "svg"),
               file_name="pca/pca_scree"):
    """Per-component and cumulative variance explained (same 500-gene PCA)."""
    th = theme(background, ink)
    per_pc_color = per_pc_color or th["sets"][0]
    cumulative_color = cumulative_color or th["sets"][1]
    percent = pca_variance["percent"].to_numpy()[:n_pcs]
    cumulative = np.cumsum(percent)
    x = np.arange(1, len(percent) + 1)
    with plt.rc_context(th["rc"]):
        fig, ax = plt.subplots(figsize=fig_size, layout="constrained")
        if show_grid:
            ax.grid(axis="y", zorder=0)
        if show_fill:
            ax.fill_between(x, percent, color=per_pc_color, alpha=fill_alpha, lw=0, zorder=1)
            ax.fill_between(x, percent, cumulative, color=cumulative_color,
                            alpha=fill_alpha * .6, lw=0, zorder=1)
        ax.plot(x, cumulative, color=cumulative_color, lw=line_width, zorder=2,
                marker="s" if show_markers else None, markersize=marker_size * .85,
                markeredgecolor=th["marker_edge"], label="Cumulative variance")
        ax.plot(x, percent, color=per_pc_color, lw=line_width, zorder=3,
                marker="o" if show_markers else None, markersize=marker_size,
                markeredgecolor=th["marker_edge"], label="Variance per component")
        if show_values:
            for xi, value, total in zip(x, percent, cumulative):
                ax.annotate(f"{value:.{value_decimals}f}", (xi, value), xytext=(6, 5),
                            textcoords="offset points", ha="left", fontsize=annot_size,
                            color=per_pc_color)
                if xi > 1:
                    ax.annotate(f"{total:.{value_decimals}f}", (xi, total), xytext=(0, 7),
                                textcoords="offset points", ha="center",
                                fontsize=annot_size, color=cumulative_color)
        ax.set_xticks(x, [f"PC{i}" for i in x])
        ax.set_xlim(.5, len(x) + .5)
        ax.set_ylim(0, 108)
        ax.set_xlabel("Principal component", fontsize=label_size)
        ax.set_ylabel("Variance explained (%)", fontsize=label_size)
        ax.tick_params(labelsize=tick_size)
        if show_legend:
            ax.legend(fontsize=legend_size, loc=legend_loc)
        if title:
            ax.set_title(title, fontsize=title_size, loc="left", weight="bold", pad=12)
        save_figure(fig, file_name, formats, dpi, background)


plot_scree(n_pcs=11, fig_size=(6.4, 4.4), title="Variance explained by each component",
           per_pc_color=None, cumulative_color=None, line_width=2.0, marker_size=7,
           show_markers=True, show_fill=True, fill_alpha=0.14, show_values=True,
           value_decimals=1, show_grid=True, show_legend=True, legend_loc="center right",
           title_size=14, label_size=11, tick_size=9.5, legend_size=9, annot_size=8,
           background="white", ink="dark", dpi=300, formats=("png", "svg"),
           file_name="pca/pca_scree")


# %% [markdown]
# ## 2 · Sample dendrogram
# Euclidean distance and average linkage on sex-adjusted VST expression of the
# age-associated genes (LRT FDR < 0.05). Cutting the tree into four clusters gives
# the stage blocks used by the contrasts.

# %%
def plot_dendrogram(fig_size=(7.0, 3.8), title="Hierarchical clustering of the samples",
                    line_width=1.6, block_colors=None, unclustered_color=None,
                    show_cut_line=True, cut_line_color=None, cut_line_width=1.0,
                    cut_line_style="--", show_markers=True, marker_size=55, age_colors=None,
                    show_leaf_labels=True, show_block_legend=True, show_cut_label=True,
                    title_size=14, label_size=11, tick_size=9.5, legend_size=9,
                    annot_size=8.5, background="white", ink="dark", dpi=300,
                    formats=("png", "svg"), file_name="clustering/sample_dendrogram"):
    """Sample tree with branches colored by the four stage blocks."""
    th = theme(background, ink)
    ages = dict(zip(AGES, age_colors or th["ages"]))
    blocks = block_colors or [ages["P4"], ages["P8"], ages["P14"], ages["Adult"]]
    unclustered_color = unclustered_color or th["muted"]
    n = len(SAMPLES)
    leaves = {i: {i} for i in range(n)}
    for k, (left, right, *_rest) in enumerate(LINKAGE):
        leaves[n + k] = leaves[int(left)] | leaves[int(right)]
    block_of = {cluster: i for i, cluster in enumerate(dict.fromkeys(leaf_clusters))}

    def link_color(node):
        found = {block_of[sample_clusters[SAMPLES[i]]] for i in leaves[node]}
        return to_hex(blocks[found.pop()]) if len(found) == 1 else to_hex(unclustered_color)

    tree = dendrogram(LINKAGE, no_plot=True, link_color_func=link_color)
    with plt.rc_context(th["rc"]):
        fig, ax = plt.subplots(figsize=fig_size, layout="constrained")
        for xs, ys, color in zip(tree["icoord"], tree["dcoord"], tree["color_list"]):
            ax.plot(np.array(xs) / 10, ys, color=color, lw=line_width,
                    solid_capstyle="butt", zorder=2)
        if show_markers:
            for i, sample in enumerate(LEAF_ORDER):
                ax.scatter(i + .5, 0, s=marker_size, marker=SEX_MARKERS[SEX_OF[sample]],
                           color=ages[AGE_OF[sample]], edgecolor=th["marker_edge"],
                           linewidth=.7, zorder=3, clip_on=False)
        if show_cut_line:
            cut = LINKAGE[n - len(BLOCK_NAMES) - 1:n - len(BLOCK_NAMES) + 1, 2].mean()
            ax.axhline(cut, color=cut_line_color or th["muted"], lw=cut_line_width,
                       ls=cut_line_style, zorder=1)
            if show_cut_label:
                ax.text(n, cut, " 4 clusters", va="center", ha="left",
                        fontsize=annot_size, color=cut_line_color or th["muted"])
        ax.set_xlim(0, n)
        ax.set_ylim(0, None)
        ax.spines["bottom"].set_visible(False)
        if show_leaf_labels:
            ax.set_xticks(np.arange(n) + .5,
                          [f"{AGE_OF[s]}\n{SEX_OF[s][0].upper()}" for s in LEAF_ORDER])
            for label, sample in zip(ax.get_xticklabels(), LEAF_ORDER):
                label.set_color(ages[AGE_OF[sample]])
            ax.tick_params(axis="x", length=0, pad=9, labelsize=tick_size)
        else:
            ax.set_xticks([])
        ax.tick_params(axis="y", labelsize=tick_size)
        ax.set_ylabel("Euclidean distance", fontsize=label_size)
        if show_block_legend:
            ax.legend(handles=[Patch(color=c, label=name) for c, name in zip(blocks, BLOCK_NAMES)],
                      title="Stage block", fontsize=legend_size, title_fontsize=legend_size,
                      loc="upper left", bbox_to_anchor=(1.06, 1), alignment="left")
        if title:
            ax.set_title(title, fontsize=title_size, loc="left", weight="bold", pad=12)
        save_figure(fig, file_name, formats, dpi, background)


plot_dendrogram(fig_size=(7.0, 3.8), title="Hierarchical clustering of the samples",
                line_width=1.6, block_colors=None, unclustered_color=None,
                show_cut_line=True, cut_line_color=None, cut_line_width=1.0,
                cut_line_style="--", show_markers=True, marker_size=55, age_colors=None,
                show_leaf_labels=True, show_block_legend=True, show_cut_label=True,
                title_size=14, label_size=11, tick_size=9.5, legend_size=9, annot_size=8.5,
                background="white", ink="dark", dpi=300, formats=("png", "svg"),
                file_name="clustering/sample_dendrogram")


# %% [markdown]
# ## 3 · Heatmap of the age-associated genes
# Row z-scores of sex-adjusted VST expression. Rows are ordered by three k-means
# profile groups of the six age means; columns follow the sample tree.

# %%
def profile_names():
    """Name the k-means profile groups from their centroid shapes."""
    names = {}
    for profile, centroid in heatmap_centroids[AGES].iterrows():
        rho = spearmanr(np.arange(len(AGES)), centroid.to_numpy()).statistic
        if rho >= .8:
            names[profile] = "Increasing"
        elif rho <= -.8:
            names[profile] = "Decreasing"
        else:
            names[profile] = f"Peak at {AGES[int(np.argmax(centroid.to_numpy()))]}"
    return names


def plot_heatmap(fig_size=(5.2, 6.4), title="Age-associated genes", vlim=2.5, cmap=None,
                 age_colors=None, sex_colors=None, profile_colors=None,
                 show_age_strip=True, show_sex_strip=True, show_profile_strip=True,
                 show_age_labels=True, show_column_labels=True, show_block_gaps=True,
                 line_width=1.5,
                 strip_height=0.035, profile_strip_width=0.05, show_legends=True,
                 show_gene_count=True, title_size=14, label_size=10.5, tick_size=8.5,
                 legend_size=8.5, background="white", ink="dark", dpi=300,
                 formats=("png", "svg"), file_name="clustering/age_heatmap"):
    """Heatmap with age, sex and profile annotation strips.

    `show_age_labels` writes each age once above the strips; `show_column_labels`
    writes F/M under each column. `line_width` sets the gaps between the stage
    blocks (`show_block_gaps`).
    """
    th = theme(background, ink)
    ages = dict(zip(AGES, age_colors or th["ages"]))
    sexes = sex_colors or th["sex"]
    names = profile_names()
    default_profile_colors = {"Decreasing": th["lower"], "Increasing": th["higher"]}
    profile_colors = profile_colors or {
        p: default_profile_colors.get(name, th["transient"]) for p, name in names.items()}
    matrix = heatmap_z[LEAF_ORDER].to_numpy()
    profiles = heatmap_profiles.set_index("gene_id").loc[heatmap_z.index, "profile"].to_numpy()
    strips = [("Age", [ages[AGE_OF[s]] for s in LEAF_ORDER])] if show_age_strip else []
    if show_sex_strip:
        strips.append(("Sex", [sexes[SEX_OF[s]] for s in LEAF_ORDER]))
    with plt.rc_context(th["rc"]):
        fig = plt.figure(figsize=fig_size, layout="constrained")
        grid = fig.add_gridspec(
            len(strips) + 1, 2, height_ratios=[strip_height] * len(strips) + [1],
            width_ratios=[profile_strip_width if show_profile_strip else 1e-3, 1],
            hspace=0.005, wspace=0.005)
        heat_ax = fig.add_subplot(grid[-1, 1])
        image = heat_ax.imshow(matrix, aspect="auto", cmap=cmap or th["cmap"],
                               vmin=-vlim, vmax=vlim, interpolation="antialiased",
                               extent=(0, len(LEAF_ORDER), len(matrix), 0))
        heat_ax.set_yticks([])
        for spine in heat_ax.spines.values():
            spine.set_visible(False)
        if show_gene_count:
            heat_ax.set_ylabel(f"{len(matrix):,} age-associated genes (LRT FDR < 0.05)",
                               fontsize=label_size)
        if show_column_labels:
            heat_ax.set_xticks(np.arange(len(LEAF_ORDER)) + .5,
                               [SEX_OF[s][0].upper() for s in LEAF_ORDER])
            heat_ax.tick_params(axis="x", length=0, labelsize=tick_size)
        else:
            heat_ax.set_xticks([])
        strip_axes = []
        for row, (name, colors) in enumerate(strips):
            strip_ax = fig.add_subplot(grid[row, 1], sharex=heat_ax)
            strip_ax.imshow([[to_rgb(c) for c in colors]], aspect="auto",
                            extent=(0, len(LEAF_ORDER), 1, 0), interpolation="nearest")
            strip_ax.set_yticks([])
            strip_ax.tick_params(length=0, labelbottom=False)
            strip_ax.text(-.012, .5, name, transform=strip_ax.transAxes, ha="right",
                          va="center", fontsize=tick_size).set_in_layout(False)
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
        if show_profile_strip:
            profile_ax = fig.add_subplot(grid[-1, 0], sharey=heat_ax)
            profile_ax.imshow([[to_rgb(profile_colors[p])] for p in profiles], aspect="auto",
                              extent=(0, 1, len(matrix), 0), interpolation="nearest")
            profile_ax.set_xticks([.5], ["Profile"], rotation=90, fontsize=tick_size)
            profile_ax.tick_params(length=0, labelleft=False)
            for spine in profile_ax.spines.values():
                spine.set_visible(False)
            if show_gene_count:
                heat_ax.set_ylabel("")
                profile_ax.set_ylabel(
                    f"{len(matrix):,} age-associated genes (LRT FDR < 0.05)",
                    fontsize=label_size)
        if show_block_gaps:
            for edge in BLOCK_EDGES[1:-1]:
                for axis in [heat_ax, *strip_axes]:
                    axis.axvline(edge, color=th["solid"], lw=line_width)
        colorbar = fig.colorbar(image, ax=heat_ax, location="right", shrink=.35,
                                aspect=14, pad=.02, ticks=[-vlim, 0, vlim])
        colorbar.set_label("Row z-score", fontsize=legend_size)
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
            if show_profile_strip:
                fig.legend(handles=[Patch(color=profile_colors[p], label=names[p])
                                    for p in sorted(names)],
                           title="Gene profile", fontsize=legend_size,
                           title_fontsize=legend_size, loc="outside right lower",
                           alignment="left")
        if title:
            fig.suptitle(title, fontsize=title_size, weight="bold", x=0.02, ha="left")
        save_figure(fig, file_name, formats, dpi, background)


plot_heatmap(fig_size=(9, 6), title="Age-associated genes", vlim=2.5, cmap=None,
             age_colors=None, sex_colors=None, profile_colors=None, show_age_strip=True,
             show_sex_strip=True, show_profile_strip=True, show_age_labels=True,
             show_column_labels=True, show_block_gaps=True, line_width=1.5, strip_height=0.035,
             profile_strip_width=0.05, show_legends=True, show_gene_count=True,
             title_size=14, label_size=10.5, tick_size=8.5, legend_size=8.5,
             background="white", ink="dark", dpi=300, formats=("png", "svg"),
             file_name="clustering/age_heatmap")


# %% [markdown]
# ## 4 · Stage contrasts (Wald tests)
# Sex-adjusted DESeq2 Wald contrasts from the six-age model. "P6–P10" is the
# equally weighted mean of the P6, P8 and P10 coefficients. All tested genes
# with an adjusted p-value are shown.

# %%
def plot_volcano(contrast, fig_size=(5.6, 4.8), title="P6–P10 vs P4",
                 x_label="log₂ fold change (P6–P10 / P4)", lower_label="lower in P6–P10",
                 higher_label="higher in P6–P10", significance_alpha=0.05, x_limit=None,
                 y_limit=None, point_size=7, point_alpha=0.7, lower_color=None,
                 higher_color=None, neutral_color=None, show_threshold=True,
                 line_width=0.9, show_counts=True, n_labels=8, label_line_width=0.6,
                 show_grid=False, title_size=14, label_size=11, tick_size=9.5,
                 annot_size=8, count_size=10, background="white", ink="dark", dpi=300,
                 formats=("png", "svg"), file_name="contrasts/volcano"):
    """Volcano plot of one stage contrast. Points above `y_limit` are drawn as
    triangles at the limit. `n_labels` genes per direction get their symbol."""
    th = theme(background, ink)
    lower_color = lower_color or th["lower"]
    higher_color = higher_color or th["higher"]
    neutral_color = neutral_color or th["neutral"]
    table = wald[wald["contrast"] == contrast].dropna(subset=["log2FoldChange", "padj"]).copy()
    table["y"] = -np.log10(table["padj"].clip(lower=1e-300))
    significant = table["padj"] < significance_alpha
    lower = significant & (table["log2FoldChange"] < 0)
    higher = significant & (table["log2FoldChange"] > 0)
    x_limit = x_limit or np.ceil(table["log2FoldChange"].abs().max())
    y_limit = y_limit or np.ceil(table["y"].max() * 1.05)
    capped = table["y"] > y_limit
    with plt.rc_context(th["rc"]):
        fig, ax = plt.subplots(figsize=fig_size, layout="constrained")
        if show_grid:
            ax.grid(zorder=0)
        for mask, color, z in [(~(lower | higher), neutral_color, 1), (lower, lower_color, 2),
                               (higher, higher_color, 2)]:
            for cap, marker in [(False, "o"), (True, "^")]:
                part = table[mask & (capped == cap)]
                ax.scatter(part["log2FoldChange"], part["y"].clip(upper=y_limit),
                           s=point_size * (2.2 if cap else 1), marker=marker, color=color,
                           alpha=point_alpha, linewidths=0, zorder=z, rasterized=True)
        if show_threshold:
            ax.axhline(-np.log10(significance_alpha), color=th["muted"], ls="--",
                       lw=line_width, zorder=0)
            ax.axvline(0, color=th["muted"], lw=line_width * .8, alpha=.5, zorder=0)
        ax.set_xlim(-x_limit, x_limit)
        ax.set_ylim(0, y_limit * 1.12)
        ax.set_xlabel(x_label, fontsize=label_size)
        ax.set_ylabel("−log₁₀ adjusted p-value", fontsize=label_size)
        ax.tick_params(labelsize=tick_size)
        counts = []
        if show_counts:
            counts.append(ax.text(.02, .98, f"↓ {lower.sum():,} {lower_label}",
                                  transform=ax.transAxes, ha="left", va="top",
                                  fontsize=count_size, color=lower_color, weight="bold"))
            counts.append(ax.text(.98, .98, f"{higher.sum():,} {higher_label} ↑",
                                  transform=ax.transAxes, ha="right", va="top",
                                  fontsize=count_size, color=higher_color, weight="bold"))
        if title:
            ax.set_title(title, fontsize=title_size, loc="left", weight="bold", pad=12)
        if n_labels:
            freeze_layout(fig)
            picks = pd.concat([table[lower].nsmallest(n_labels, "padj"),
                               table[higher].nsmallest(n_labels, "padj")])
            picks = picks.sort_values("y", ascending=False)
            names = picks["symbol"].fillna(picks["gene_id"]).tolist()
            place_labels(ax, picks["log2FoldChange"], picks["y"].clip(upper=y_limit), names,
                         np.sign(picks["log2FoldChange"]), annot_size, th["fg"],
                         th["muted"], label_line_width, avoid_radius=3, obstacles=counts)
        save_figure(fig, file_name, formats, dpi, background)


# Shared axis limits make the three contrasts directly comparable.
stage_table = wald.dropna(subset=["log2FoldChange", "padj"])
VOLCANO_X_LIMIT = float(np.ceil(stage_table["log2FoldChange"].abs().max()))
VOLCANO_Y_LIMIT = float(np.ceil(-np.log10(stage_table["padj"].clip(lower=1e-300)).max() * 1.05))

plot_volcano("Middle vs P4", fig_size=(5.6, 4.8), title="P6–P10 vs P4",
             x_label="log₂ fold change (P6–P10 / P4)", lower_label="lower in P6–P10",
             higher_label="higher in P6–P10", significance_alpha=0.05,
             x_limit=VOLCANO_X_LIMIT, y_limit=VOLCANO_Y_LIMIT, point_size=7, point_alpha=0.7,
             lower_color=None, higher_color=None, neutral_color=None, show_threshold=True,
             line_width=0.9, show_counts=True, n_labels=8, label_line_width=0.6,
             show_grid=False, title_size=14, label_size=11, tick_size=9.5, annot_size=8,
             count_size=10, background="white", ink="dark", dpi=300, formats=("png", "svg"),
             file_name="contrasts/volcano_p6-p10_vs_p4")

plot_volcano("P14 vs Middle", fig_size=(5.6, 4.8), title="P14 vs P6–P10",
             x_label="log₂ fold change (P14 / P6–P10)", lower_label="lower in P14",
             higher_label="higher in P14", significance_alpha=0.05,
             x_limit=VOLCANO_X_LIMIT, y_limit=VOLCANO_Y_LIMIT, point_size=7, point_alpha=0.7,
             lower_color=None, higher_color=None, neutral_color=None, show_threshold=True,
             line_width=0.9, show_counts=True, n_labels=8, label_line_width=0.6,
             show_grid=False, title_size=14, label_size=11, tick_size=9.5, annot_size=8,
             count_size=10, background="white", ink="dark", dpi=300, formats=("png", "svg"),
             file_name="contrasts/volcano_p14_vs_p6-p10")

plot_volcano("Adult vs P14", fig_size=(5.6, 4.8), title="Adult vs P14",
             x_label="log₂ fold change (Adult / P14)", lower_label="lower in Adult",
             higher_label="higher in Adult", significance_alpha=0.05,
             x_limit=VOLCANO_X_LIMIT, y_limit=VOLCANO_Y_LIMIT, point_size=7, point_alpha=0.7,
             lower_color=None, higher_color=None, neutral_color=None, show_threshold=True,
             line_width=0.9, show_counts=True, n_labels=8, label_line_width=0.6,
             show_grid=False, title_size=14, label_size=11, tick_size=9.5, annot_size=8,
             count_size=10, background="white", ink="dark", dpi=300, formats=("png", "svg"),
             file_name="contrasts/volcano_adult_vs_p14")


# %% [markdown]
# ## 5 · GO Biological Process enrichment across ages
# GSEA of each age against the mean of the other five ages (signed Wald
# statistic). Positive NES: enriched among genes higher at that age. Terms are
# ranked by their smallest BH-adjusted p-value; near-duplicate terms (gene-set
# Jaccard overlap ≥ `max_overlap` with a higher-ranked term) are skipped.

# %%
def drop_redundant(ids, max_overlap):
    """Keep terms in order, skipping those that overlap a kept term too much."""
    if max_overlap is None:
        return list(ids)
    kept = []
    for term in ids:
        genes = GO_MEMBERS.get(term, frozenset())
        if all(len(genes & GO_MEMBERS[k]) / len(genes | GO_MEMBERS[k]) < max_overlap
               for k in kept):
            kept.append(term)
    return kept


def top_go_terms(n_rows, max_overlap, significance_alpha):
    ranked = go_best.loc[go_best["padj"] < significance_alpha, "ID"]
    kept = []
    for term in ranked:  # Filter lazily: only as far as needed for n_rows.
        if len(kept) == n_rows:
            break
        kept = drop_redundant([*kept, term], max_overlap)
    return kept


SUPERSCRIPT = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")


def p_tick_label(log_p):
    """Write a −log10 p position as a p-value: 1 or 10⁻ⁿ."""
    log_p = abs(log_p)
    return "1" if log_p == 0 else "10" + f"{-round(log_p)}".translate(SUPERSCRIPT)


def plot_go_matrix(n_rows=20, terms=None, max_overlap=0.8, significance_alpha=0.05,
                   color_by="padj", show_nes=True, show_padj=False, outline_significant=True,
                   outline_color=None, outline_width=1.1, cell_gap=0.06, nes_limit=None,
                   padj_limit=None, cmap=None, age_colors=None, color_headers=True,
                   label_wrap=46, show_go_ids=False, show_colorbar=True, colorbar_shrink=0.5,
                   show_cutoff_on_colorbar=True, show_direction_labels=True,
                   fig_size=(7.4, 9.0),
                   title="GO Biological Processes: each age vs the other five",
                   title_size=14, label_size=9, tick_size=10.5, annot_size=7.5,
                   legend_size=9, background="white", ink="dark", dpi=300,
                   formats=("png", "svg"), file_name="go/go_matrix_top20"):
    """Age-vs-rest GSEA results, one row per GO term and one column per age.

    Both color modes use the blue–rust scale: rust = higher at that age, blue =
    lower. `color_by="padj"` sets the color strength by the BH-adjusted p
    (−log10 adj. p, signed by the NES direction; `padj_limit` is the p at the end
    of the scale, smaller values saturate). `color_by="nes"` sets it by the NES
    (`nes_limit` sets the range). `show_nes` and `show_padj` choose the numbers
    printed in the cells. `colorbar_shrink` is the bar's length as a fraction of
    the matrix width. Significant cells get an outline in `outline_color`
    (`None` = the palette's significance red).

    With `terms=None` the `n_rows` best-ranked terms are shown; otherwise the
    given terms, in that order (first `n_rows`).
    """
    if color_by not in {"padj", "nes"}:
        raise ValueError("color_by must be 'padj' or 'nes'")
    th = theme(background, ink)
    ages = dict(zip(AGES, age_colors or th["ages"]))
    cmap = cmap or th["cmap"]
    outline_color = outline_color or th["significance"]
    ids = list(terms)[:n_rows] if terms is not None else top_go_terms(
        n_rows, max_overlap, significance_alpha)
    nes = GO_NES.loc[ids, AGES]
    padj = GO_PADJ.loc[ids, AGES]
    if color_by == "nes":
        color_values = nes
        limit = nes_limit or np.ceil(np.nanmax(np.abs(nes.to_numpy())) * 2) / 2
    else:
        color_values = np.sign(nes) * -np.log10(padj.clip(lower=1e-300))
        limit = (-np.log10(padj_limit) if padj_limit
                 else max(np.ceil(np.nanmax(np.abs(color_values.to_numpy()))), 2.0))
    norm = TwoSlopeNorm(vmin=-limit, vcenter=0, vmax=limit)
    with plt.rc_context(th["rc"]):
        fig, ax = plt.subplots(figsize=fig_size, layout="constrained")
        for row, term in enumerate(ids):
            for col, age in enumerate(AGES):
                value, q = nes.at[term, age], padj.at[term, age]
                if np.isnan(value):
                    continue
                face = cmap(norm(np.clip(color_values.at[term, age], -limit, limit)))
                corner = (col - .5 + cell_gap / 2, row - .5 + cell_gap / 2)
                ax.add_patch(Rectangle(corner, 1 - cell_gap, 1 - cell_gap, facecolor=face,
                                       edgecolor="none", zorder=1))
                light_cell = np.dot(to_rgb(face), [.299, .587, .114]) > .55
                text_color = "#1d1d1f" if light_cell else "#ffffff"
                significant = q < significance_alpha
                lines = []
                if show_nes:
                    lines.append((f"{value:+.2f}", annot_size, "bold" if significant else "normal"))
                if show_padj:
                    lines.append((f"{q:.2g}", annot_size * .82, "normal"))
                offsets = [0] if len(lines) == 1 else [-.17, .2]
                for (text, size, weight), dy in zip(lines, offsets):
                    ax.text(col, row + dy, text, ha="center", va="center", fontsize=size,
                            color=text_color, weight=weight, zorder=2)
                if outline_significant and significant:
                    # On the cell edge, so the line sits half in the white gap and
                    # looks the same on light and dark cells.
                    ax.add_patch(Rectangle(corner, 1 - cell_gap, 1 - cell_gap, fill=False,
                                           edgecolor=outline_color, lw=outline_width,
                                           joinstyle="miter", zorder=3))
        ax.set_xlim(-.5, len(AGES) - .5)
        ax.set_ylim(len(ids) - .5, -.5)
        ax.xaxis.tick_top()
        ax.set_xticks(range(len(AGES)), AGES, fontsize=tick_size, weight="bold")
        if color_headers:
            for label, age in zip(ax.get_xticklabels(), AGES):
                label.set_color(ages[age])
        names = [fill(GO_NAMES[t] + (f" ({t})" if show_go_ids else ""), label_wrap) for t in ids]
        ax.set_yticks(range(len(ids)), names, fontsize=label_size)
        ax.tick_params(length=0, pad=6)
        for spine in ax.spines.values():
            spine.set_visible(False)
        if show_colorbar:
            values = color_values.to_numpy()
            above, below = np.nanmax(values) > limit, np.nanmin(values) < -limit
            extend = {(True, True): "both", (True, False): "max",
                      (False, True): "min"}.get((above, below), "neither")
            if color_by == "nes":
                ticks, label = [-limit, 0, limit], "NES"
            else:
                step = next(s for s in (1, 2, 5, 10, 20, 50, 100) if limit / s <= 2)
                half = list(np.arange(step, limit + 1e-9, step))
                ticks = [-t for t in reversed(half)] + [0] + half
                label = "BH-adjusted p, signed by NES (age vs rest)"
            colorbar = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cmap), ax=ax,
                                    location="bottom", shrink=colorbar_shrink, aspect=24,
                                    pad=.02, ticks=ticks, extend=extend)
            if color_by == "padj":
                colorbar.ax.set_xticklabels([p_tick_label(t) for t in ticks])
                cutoff = -np.log10(significance_alpha)
                if show_cutoff_on_colorbar and cutoff < limit:
                    for x in (-cutoff, cutoff):
                        colorbar.ax.axvline(x, color=th["fg"], lw=1.0)
            if show_direction_labels:
                # Start beyond the extend arrows, which are 5% of the bar long.
                left = .07 if extend in {"min", "both"} else .02
                right = .07 if extend in {"max", "both"} else .02
                for x, ha, text in [(-left, "right", "lower at this age"),
                                    (1 + right, "left", "higher at this age")]:
                    colorbar.ax.text(x, .5, text, transform=colorbar.ax.transAxes, ha=ha,
                                     va="center", fontsize=legend_size * .9,
                                     color=th["muted"])
            numbers = [name for name, shown in [("NES", show_nes), ("adj. p", show_padj)]
                       if shown]
            details = []
            if numbers:
                details.append("cells: " + " above ".join(numbers))
            if outline_significant:
                details.append(f"outline: adj. p < {significance_alpha:g}")
            colorbar.set_label("\n".join([label, " · ".join(details)] if details else [label]),
                               fontsize=legend_size)
            colorbar.ax.tick_params(labelsize=legend_size, length=0)
            colorbar.outline.set_visible(False)
        if title:
            fig.suptitle(title, fontsize=title_size, weight="bold", x=.02, ha="left")
        save_figure(fig, file_name, formats, dpi, background)
    return ids


# One color scale for the overview and the per-shape matrices. NES: the largest
# |NES| among significant terms. Adjusted p: cells below 1e-10 get the deepest
# color, so the few extreme values (down to ~1e-28) do not wash out the rest.
GO_NES_LIMIT = float(np.ceil(GO_NES.loc[go_best.loc[go_best["padj"] < .05, "ID"]]
                             .abs().max().max() * 2) / 2)
GO_PADJ_LIMIT = 1e-10

overview_terms = plot_go_matrix(
    n_rows=20, terms=None, max_overlap=0.8, significance_alpha=0.05, color_by="padj",
    show_nes=True, show_padj=False, outline_significant=False, outline_color=None,
    outline_width=1.1, cell_gap=0.06, nes_limit=GO_NES_LIMIT, padj_limit=GO_PADJ_LIMIT,
    cmap=None, age_colors=None, color_headers=True, label_wrap=46, show_go_ids=False,
    show_colorbar=True, colorbar_shrink=0.5, show_cutoff_on_colorbar=True,
    show_direction_labels=True, fig_size=(9, 6.0),
    title="GO Biological Processes: each age vs the other five", title_size=14,
    label_size=9, tick_size=10.5, annot_size=7.5, legend_size=9, background="white",
    ink="dark", dpi=300, formats=("png", "svg"), file_name="go/go_matrix_top20")


# %% [markdown]
# ## Trajectory helpers
# Shared by the GO, oligodendrocyte and barrel trajectory figures below. A gene
# set's score for one mouse is the mean of its genes' standardized expression
# (z-score across the 12 mice, or 0–1 scaling with `gene_scale="minmax"`).
# The thick line joins the age means; the thin background lines are the
# individual genes' age means (as in Fertuzinhos et al. 2014, Fig. 7A).

# %%
def set_profile(genes, values, gene_scale):
    """Per-gene and per-mouse values of one gene set."""
    if isinstance(genes, (set, frozenset)):
        genes = sorted(genes)  # sets have no fixed order; sorting keeps reruns identical
    genes = [g for g in dict.fromkeys(genes) if g in values.index]
    x = values.loc[genes]
    x = x[x.std(axis=1) > 0]
    if gene_scale == "zscore":
        x = x.sub(x.mean(axis=1), axis=0).div(x.std(axis=1), axis=0)
    elif gene_scale == "minmax":
        x = x.sub(x.min(axis=1), axis=0).div(x.max(axis=1) - x.min(axis=1), axis=0)
    elif gene_scale != "none":
        raise ValueError("gene_scale must be 'zscore', 'minmax' or 'none'")
    gene_means = x.T.groupby(AGE_OF.loc[x.columns].to_numpy()).mean().T[AGES]
    return {"genes": gene_means, "mouse": x.mean(axis=0), "mean": gene_means.mean(axis=0),
            "n": len(x)}


def y_axis_label(gene_scale, values_name):
    return {"zscore": "Mean gene z-score", "minmax": "Mean scaled expression (0–1)",
            "none": values_name}[gene_scale]


def age_positions(equal_spacing, adult_gap):
    if equal_spacing:
        return np.arange(len(AGES), dtype=float)
    return np.array([*AGE_DAYS, AGE_DAYS[-1] + adult_gap], dtype=float)


def lighter(color, th):
    """A color mixed halfway with the background (white, or black on dark themes)."""
    return to_hex([(a + b) / 2 for a, b in zip(to_rgb(color), to_rgb(th["solid"]))])


def draw_profile(ax, profile, positions, color, th, label, line_width, marker_size,
                 show_markers, band, band_alpha, show_gene_lines, gene_line_color,
                 gene_line_width, gene_line_alpha, max_gene_lines, dashed_adult_segment):
    """Draw one gene set on an axis. Returns the y-range of the profile (mean,
    band and mice) and the y-range of everything drawn, gene lines included."""
    drawn = [profile["mean"].to_numpy()]
    gene_values = None
    solid, dashed = slice(0, len(AGES) - 1), slice(len(AGES) - 2, len(AGES))
    if show_gene_lines and profile["n"]:
        lines = profile["genes"]
        if max_gene_lines and len(lines) > max_gene_lines:
            picks = np.sort(np.random.default_rng(0).choice(len(lines), max_gene_lines,
                                                            replace=False))
            lines = lines.iloc[picks]
        values = lines.to_numpy()
        adult_style = "dashed" if dashed_adult_segment else "solid"
        for part, style in [(solid, "solid"), (dashed, adult_style)]:
            segments = [np.column_stack([positions[part], row[part]]) for row in values]
            ax.add_collection(LineCollection(segments, colors=gene_line_color,
                                             linewidths=gene_line_width, alpha=gene_line_alpha,
                                             linestyles=style, zorder=1))
        gene_values = values.ravel()
    if band == "genes_iqr":
        low, high = (profile["genes"].quantile(q).to_numpy() for q in (.25, .75))
    elif band == "spread":
        by_age = profile["mouse"].groupby(AGE_OF.loc[profile["mouse"].index].to_numpy())
        low, high = by_age.min()[AGES].to_numpy(), by_age.max()[AGES].to_numpy()
    elif band is None:
        low = high = None
    else:
        raise ValueError("band must be 'genes_iqr', 'spread' or None")
    if low is not None:
        ax.fill_between(positions, low, high, color=color, alpha=band_alpha, lw=0, zorder=2)
        drawn += [low, high]
    mean = profile["mean"].to_numpy()
    ax.plot(positions[solid], mean[solid], color=color, lw=line_width, zorder=4, label=label)
    ax.plot(positions[dashed], mean[dashed], color=color, lw=line_width, zorder=4,
            ls=(0, (2.5, 1.8)) if dashed_adult_segment else "-")
    if show_markers:
        span = positions[-1] - positions[0]
        for sex, marker in SEX_MARKERS.items():
            mice = profile["mouse"][SEX_OF.loc[profile["mouse"].index] == sex]
            x = positions[[AGES.index(AGE_OF[s]) for s in mice.index]]
            ax.scatter(x + (-.012 if sex == "female" else .012) * span, mice, s=marker_size,
                       marker=marker, color=color, edgecolor=th["marker_edge"],
                       linewidth=.6, zorder=5)
        drawn.append(profile["mouse"].to_numpy())
    values = np.concatenate([np.ravel(v) for v in drawn])
    profile_range = (np.nanmin(values), np.nanmax(values))
    if gene_values is None:
        return profile_range, profile_range
    return profile_range, (min(profile_range[0], np.nanmin(gene_values)),
                           max(profile_range[1], np.nanmax(gene_values)))


def format_age_axis(ax, positions, th, tick_size, label_size, show_axis_break,
                    equal_spacing, show_x_label, x_label_pad=4):
    ax.set_xticks(positions, AGES, fontsize=tick_size)
    ax.tick_params(axis="y", labelsize=tick_size)
    span = positions[-1] - positions[0]
    ax.set_xlim(positions[0] - .05 * span, positions[-1] + .05 * span)
    if show_x_label:
        ax.set_xlabel("Age", fontsize=label_size, labelpad=x_label_pad)
    if show_axis_break and not equal_spacing:
        # Draw the bottom spine in two pieces with a // break before Adult.
        x_break = (positions[-2] + positions[-1]) / 2
        gap = .018 * span
        blend = transforms.blended_transform_factory(ax.transData, ax.transAxes)
        ax.spines["bottom"].set_visible(False)
        x0, x1 = ax.get_xlim()
        width = mpl.rcParams["axes.linewidth"]
        for a, b in [(x0, x_break - gap), (x_break + gap, x1)]:
            ax.plot([a, b], [0, 0], transform=blend, color=th["fg"], lw=width,
                    clip_on=False, solid_capstyle="butt")
        ax.plot([x_break - gap, x_break + gap], [0, 0], transform=blend, ls="",
                marker=[(-1, -1.8), (1, 1.8)], markersize=7, mew=width * 1.1,
                color=th["fg"], clip_on=False)


def draw_significance_boxes(ax, positions, sig_ages, profile, on_age_axis, width, height,
                            pad, color, line_width, style):
    """Boxes at significant ages, around the tick label or around both mice.

    Sizes are in points; `width` or `height` None fits the box to the tick
    label plus `pad`. Call after the layout is frozen and the limits are set.
    """
    fig = ax.figure
    renderer = fig.canvas.get_renderer()
    box = ax.get_position()
    ax_width_pt = box.width * fig.get_figwidth() * 72
    ax_height_pt = box.height * fig.get_figheight() * 72
    px_to_pt = 72 / fig.dpi
    (x0, x1), (y0, y1) = ax.get_xlim(), ax.get_ylim()
    labels = ax.get_xticklabels()
    # One height and center for all boxes on the axis, from the union of the labels.
    union = transforms.Bbox.union([label.get_window_extent(renderer) for label in labels])
    label_center = ax.transAxes.inverted().transform(
        [(union.x0 + union.x1) / 2, (union.y0 + union.y1) / 2])[1]
    for age in sig_ages:
        i = AGES.index(age)
        x = positions[i]
        extent = labels[i].get_window_extent(renderer)
        box_width = width or extent.width * px_to_pt + 2 * pad
        half_width = box_width / 2 / ax_width_pt * (x1 - x0)
        if on_age_axis:
            box_height = height or union.height * px_to_pt + pad
            center = label_center
            half = box_height / 2 / ax_height_pt
            ax.add_patch(Rectangle((x - half_width, center - half), 2 * half_width, 2 * half,
                                   transform=transforms.blended_transform_factory(
                                       ax.transData, ax.transAxes),
                                   fill=False, edgecolor=color, lw=line_width, ls=style,
                                   clip_on=False, zorder=6))
        else:
            mice = profile["mouse"][AGE_OF.loc[profile["mouse"].index] == age]
            pad_y = pad / ax_height_pt * (y1 - y0)
            low, high = mice.min() - pad_y, mice.max() + pad_y
            ax.add_patch(Rectangle((x - half_width, low), 2 * half_width, high - low,
                                   fill=False, edgecolor=color, lw=line_width, ls=style,
                                   clip_on=False, zorder=6))


def draw_trajectories(entries, layout, file_name, fig_size, n_cols, share_y, title,
                      title_size, panel_title_size, panel_title_wrap, label_size, tick_size,
                      legend_size, y_label, line_width, marker_size, show_markers, band,
                      band_alpha, show_gene_lines, gene_line_color, gene_line_width,
                      gene_line_alpha, max_gene_lines, gene_line_label, y_limits,
                      mean_label, other_line_color, other_line_width, other_line_alpha,
                      other_label, equal_spacing, adult_gap,
                      show_axis_break, dashed_adult_segment, show_zero_line, show_grid,
                      significance_marker, on_age_axis, sig_box_width, sig_box_height,
                      sig_box_pad, sig_box_color, sig_box_linewidth, sig_box_style,
                      significance_label, show_legend, legend_loc, th, background, dpi,
                      formats):
    """Lay out gene-set trajectories as one overlay axis, panels on one canvas,
    or separate figures. Each entry: dict(key, label, profile, color, sig_ages)
    and optionally a "subtitle" shown under the panel title and an
    "other_profile" drawn as a thinner, lighter mean line (`other_line_*`;
    color None = the entry color mixed halfway with the background).

    `y_limits`: "profile" fits the axis to the mean, band and mice (gene lines
    are cut at the axis edge), "genes" also fits the gene lines, and a
    (low, high) tuple fixes the range.
    """
    if isinstance(y_limits, str):
        if y_limits not in {"profile", "genes"}:
            raise ValueError("y_limits must be 'profile', 'genes' or a (low, high) tuple")
    elif len(y_limits) != 2:
        raise ValueError("y_limits must be 'profile', 'genes' or a (low, high) tuple")
    positions = age_positions(equal_spacing, adult_gap)
    groups = [entries] if layout in {"overlay", "panels"} else [[e] for e in entries]
    sig_color = sig_box_color or th["significance"]
    for group in groups:
        n_axes = len(group) if layout == "panels" else 1
        cols = min(n_cols, n_axes)
        rows = int(np.ceil(n_axes / cols))
        with plt.rc_context(th["rc"]):
            fig, axes = plt.subplots(rows, cols, figsize=fig_size, squeeze=False,
                                     sharey=share_y, layout="constrained")
            if significance_marker:  # Room for boxes at the canvas edges.
                fig.get_layout_engine().set(w_pad=(sig_box_pad + 4) / 72,
                                            h_pad=(sig_box_pad + 4) / 72)
            axes = axes.ravel()
            for extra in axes[n_axes:]:
                extra.set_visible(False)
            assignment = [(axes[i if layout == "panels" else 0], e) for i, e in enumerate(group)]
            extents = {}
            for ax, entry in assignment:
                lines_color = gene_line_color or (
                    entry["color"] if layout == "overlay" and len(group) > 1 else th["gene_line"])
                ranges = draw_profile(
                    ax, entry["profile"], positions, entry["color"], th, entry["label"],
                    line_width, marker_size, show_markers, band, band_alpha, show_gene_lines,
                    lines_color, gene_line_width, gene_line_alpha, max_gene_lines,
                    dashed_adult_segment)
                other = entry.get("other_profile")
                if other is not None:
                    other_mean = other["mean"].to_numpy()
                    for part, style in [(slice(0, len(AGES) - 1), "-"),
                                        (slice(len(AGES) - 2, len(AGES)),
                                         (0, (2.5, 1.8)) if dashed_adult_segment else "-")]:
                        ax.plot(positions[part], other_mean[part],
                                color=other_line_color or lighter(entry["color"], th),
                                lw=other_line_width, alpha=other_line_alpha, ls=style, zorder=3)
                    low, high = np.nanmin(other_mean), np.nanmax(other_mean)
                    ranges = tuple((min(lo, low), max(hi, high)) for lo, hi in ranges)
                extents.setdefault(ax, []).append(ranges)
                if layout != "overlay":
                    subtitle = entry.get("subtitle")
                    if subtitle:
                        subtitle = fill(subtitle, round(panel_title_wrap * 1.25))
                        sub_size = panel_title_size * .85
                        ax.annotate(subtitle, xy=(0, 1), xycoords="axes fraction",
                                    xytext=(0, 5), textcoords="offset points", ha="left",
                                    va="bottom", fontsize=sub_size, color=th["muted"])
                        pad = 9 + (subtitle.count("\n") + 1) * sub_size * 1.2
                    else:
                        pad = mpl.rcParams["axes.titlepad"]
                    ax.set_title(fill(entry["label"], panel_title_wrap),
                                 fontsize=panel_title_size, loc="left", weight="bold", pad=pad)
            used = list(dict.fromkeys(ax for ax, _ in assignment))
            fit = 0 if y_limits == "profile" else 1
            ranges = {ax: [r[fit] for r in extents[ax]] for ax in used}
            all_lows = [lo for ax in used for lo, _ in ranges[ax]]
            all_highs = [hi for ax in used for _, hi in ranges[ax]]
            for i, ax in enumerate(used):
                if isinstance(y_limits, str):
                    low = min(all_lows) if share_y else min(lo for lo, _ in ranges[ax])
                    high = max(all_highs) if share_y else max(hi for _, hi in ranges[ax])
                    margin = .08 * (high - low or 1)
                    ax.set_ylim(low - margin, high + margin)
                else:
                    low, high = y_limits
                    ax.set_ylim(low, high)
                if show_grid:
                    ax.grid(axis="y", zorder=0)
                if show_zero_line and low < 0 < high:
                    ax.axhline(0, color=th["muted"], lw=.7, alpha=.6, zorder=0)
                boxed_axis = significance_marker and on_age_axis and any(
                    e["sig_ages"] for e in group)
                format_age_axis(ax, positions, th, tick_size, label_size, show_axis_break,
                                equal_spacing, show_x_label=i >= len(used) - cols,
                                x_label_pad=10 if boxed_axis else 4)
                if i % cols == 0:
                    ax.set_ylabel(y_label, fontsize=label_size)
            if show_legend:
                handles = []
                if layout == "overlay":
                    used[0].legend(handles=[Line2D([], [], color=e["color"], lw=line_width,
                                                   label=e["label"])
                                            for e in group],
                                   fontsize=legend_size, loc=legend_loc)
                else:
                    handles.append(Line2D([], [], color=group[0]["color"], lw=line_width,
                                          label=mean_label))
                    if any(e.get("other_profile") is not None for e in group):
                        handles.append(Line2D(
                            [], [], lw=other_line_width, alpha=other_line_alpha,
                            color=other_line_color or lighter(group[0]["color"], th),
                            label=other_label))
                if show_markers:
                    handles += [Line2D([], [], marker=m, ls="", color=th["muted"],
                                       markersize=6, label=SEX_LABELS[s])
                                for s, m in SEX_MARKERS.items()]
                if band:
                    handles.append(Patch(color=th["muted"], alpha=.35,
                                         label={"genes_iqr": "Gene IQR (25–75%)",
                                                "spread": "Female–male range"}[band]))
                if show_gene_lines:
                    handles.append(Line2D([], [], color=th["gene_line"], lw=1,
                                          label=gene_line_label))
                if dashed_adult_segment:
                    handles.append(Line2D([], [], color=th["muted"], lw=1.4, ls=(0, (2.5, 1.8)),
                                          label="P14 → Adult (P180), compressed"))
                if significance_marker and any(e["sig_ages"] for e in group):
                    handles.append(Patch(fill=False, edgecolor=sig_color, lw=sig_box_linewidth,
                                         label=significance_label))
                fig.legend(handles=handles, fontsize=legend_size, loc="outside lower center",
                           ncol=min(len(handles), 3))
            if title:
                fig.suptitle(title, fontsize=title_size, weight="bold", x=.02, ha="left")
            freeze_layout(fig)
            if significance_marker:
                for ax, entry in assignment:
                    draw_significance_boxes(ax, positions, entry["sig_ages"], entry["profile"],
                                            on_age_axis, sig_box_width, sig_box_height,
                                            sig_box_pad, sig_color, sig_box_linewidth,
                                            sig_box_style)
            name = file_name if layout != "separate" else f"{file_name}_{group[0]['key']}"
            save_figure(fig, name, formats, dpi, background)


# %% [markdown]
# ## 6 · GO trajectories by shape
# Candidate terms: adjusted p < `significance_alpha` in at least one age-vs-rest
# contrast. Each trajectory averages the genes chosen by `genes`:
#
# * `"leading_edge"` (default): the term's leading edge in its most significant
#   age-vs-rest contrast, i.e. the core genes that produce the GSEA signal. These
#   genes are selected for being extreme at that age, so part of the trend comes
#   from the selection; each panel states the gene count.
# * `"all"`: every expressed gene of the term.
# * `"age_associated"`: the term's genes with LRT adjusted p < 0.05.
#
# Shapes use the six age means of the z-scored score of those genes, checked in
# this order:
#
# * **TRANSIENT**: peak at P6–P14 that exceeds both P4 and Adult by ≥ `min_peak`
# * **UP**: Spearman ρ(age order, means) ≥ `min_rho`; **DOWN**: ρ ≤ −`min_rho`
#
# Within each shape the `n_trajectories` most significant terms are kept,
# skipping near-duplicates. Red boxes mark ages whose age-vs-rest contrast has
# adjusted p < `significance_alpha` (either direction). `y_limits="profile"`
# fits the axis to the mean, band and mice; gene lines beyond it are cut off.

# %%
GENE_CHOICES = {"leading_edge": "Leading-edge genes (age means)",
                "all": "Individual genes (age means)",
                "age_associated": "Age-associated genes (age means)"}


def go_term_genes(term, genes):
    """The genes of a term that a trajectory averages, and a panel subtitle."""
    total = len(GO_MEMBERS[term])
    if genes == "leading_edge":
        age = GO_BEST_AGE[term]
        chosen = GO_LEADING_EDGE[(term, age)]
        return chosen, f"{len(chosen)} of {total} genes · leading edge at {age}"
    if genes == "age_associated":
        chosen = GO_MEMBERS[term] & AGE_GENES
        return chosen, f"{len(chosen)} of {total} genes · age-associated (LRT)"
    if genes == "all":
        return GO_MEMBERS[term], f"{total} genes"
    raise ValueError("genes must be 'leading_edge', 'all' or 'age_associated'")


_shape_cache = {}


def go_term_shape(term, genes, min_rho, min_peak):
    if (term, genes) not in _shape_cache:
        means = set_profile(go_term_genes(term, genes)[0], vst, "zscore")["mean"].to_numpy()
        rho = spearmanr(np.arange(len(AGES)), means).statistic
        peak = int(np.argmax(means))
        _shape_cache[term, genes] = (rho, peak, means[peak] - max(means[0], means[-1]))
    rho, peak, rise = _shape_cache[term, genes]
    if 0 < peak < len(AGES) - 1 and rise >= min_peak:
        shape = "TRANSIENT"
    elif rho >= min_rho:
        shape = "UP"
    elif rho <= -min_rho:
        shape = "DOWN"
    else:
        shape = None
    return shape, rho, AGES[peak], rise


def select_go_trajectories(shapes, n_trajectories, genes, min_rho, min_peak, max_overlap,
                           significance_alpha):
    """The most significant terms of each shape, as {shape: DataFrame}."""
    chosen = {shape: [] for shape in shapes}
    for row in go_best[go_best["padj"] < significance_alpha].itertuples():
        if all(len(rows) == n_trajectories for rows in chosen.values()):
            break
        shape, rho, peak_age, rise = go_term_shape(row.ID, genes, min_rho, min_peak)
        if shape not in chosen or len(chosen[shape]) == n_trajectories:
            continue
        kept = [r["ID"] for r in chosen[shape]]
        if drop_redundant([*kept, row.ID], max_overlap) != [*kept, row.ID]:
            continue
        chosen[shape].append({"ID": row.ID, "Description": row.Description,
                              "best_age": row.best_age, "padj": row.padj, "NES": row.NES,
                              "rho": round(rho, 3), "peak_age": peak_age,
                              "peak_rise": round(rise, 3),
                              "genes_used": set_profile(go_term_genes(row.ID, genes)[0], vst,
                                                        "zscore")["n"],
                              "genes_total": len(GO_MEMBERS[row.ID]),
                              "gene_choice": genes})
    for shape, rows in chosen.items():
        if len(rows) < n_trajectories:
            print(f"Only {len(rows)} {shape} terms meet the criteria.")
    return {shape: pd.DataFrame(rows) for shape, rows in chosen.items()}


def plot_go_trajectories(shapes=("DOWN", "UP", "TRANSIENT"), n_trajectories=3,
                         same_figure=None, genes="leading_edge", min_rho=0.8, min_peak=0.3,
                         max_overlap=0.8, significance_alpha=0.05, gene_scale="zscore",
                         y_limits="profile", show_gene_info=True, show_other_genes=True,
                         other_line_color=None, other_line_width=1.6, other_line_alpha=1.0,
                         colors=None, fig_size=(12.0, 4.2), separate_fig_size=(4.6, 4.0),
                         n_cols=3,
                         share_y=True, title="{shape} GO trajectories", title_size=14,
                         panel_title_size=10.5, panel_title_wrap=34, label_size=10.5,
                         tick_size=9, legend_size=9, line_width=2.6, marker_size=30,
                         show_markers=True, band="genes_iqr", band_alpha=0.22,
                         show_gene_lines=True, gene_line_color=None, gene_line_width=0.5,
                         gene_line_alpha=0.35, max_gene_lines=None, equal_spacing=False,
                         adult_gap=4.0, show_axis_break=True, dashed_adult_segment=True,
                         show_zero_line=True, show_grid=True, significance_marker=True,
                         on_age_axis=True, sig_box_width=None, sig_box_height=None, sig_box_pad=4,
                         sig_box_color=None, sig_box_linewidth=1.4, sig_box_style="-",
                         significance_label="Age vs rest: adj. p < 0.05", show_legend=True,
                         background="white", ink="dark", dpi=300, formats=("png", "svg"),
                         file_name="go/trajectories"):
    """Pick and draw the most significant GO terms of each trajectory shape.

    `same_figure[shape]` puts a shape's terms in panels on one canvas (`fig_size`);
    otherwise each term is its own figure (`separate_fig_size`). `genes` chooses
    the genes each trajectory averages; `show_gene_info` writes their count under
    each panel title. `show_other_genes` adds a thinner, lighter line for the mean
    of all the term's genes (skipped with `genes="all"`). Returns
    {shape: DataFrame} of the chosen terms.
    """
    shapes = list(shapes)
    same_figure = same_figure or {shape: True for shape in shapes}
    th = theme(background, ink)
    colors = colors or th["shapes"]
    selected = select_go_trajectories(shapes, n_trajectories, genes, min_rho, min_peak,
                                      max_overlap, significance_alpha)
    for shape in shapes:
        table = selected[shape]
        if table.empty:
            continue
        entries = []
        for term in table["ID"]:
            term_genes, info = go_term_genes(term, genes)
            entries.append({
                "key": term.replace(":", ""),
                "label": f"{GO_NAMES[term]} ({term})",
                "subtitle": info if show_gene_info else None,
                "profile": set_profile(term_genes, vst, gene_scale),
                "other_profile": (set_profile(GO_MEMBERS[term], vst, gene_scale)
                                  if show_other_genes and genes != "all" else None),
                "color": colors[shape],
                "sig_ages": [a for a in AGES if GO_PADJ.at[term, a] < significance_alpha],
            })
        together = same_figure.get(shape, True)
        draw_trajectories(
            entries, layout="panels" if together else "separate",
            file_name=f"{file_name}_{shape.lower()}",
            fig_size=fig_size if together else separate_fig_size, n_cols=n_cols,
            share_y=share_y, title=title.format(shape=SHAPE_NAMES[shape]) if title else None,
            title_size=title_size, panel_title_size=panel_title_size,
            panel_title_wrap=panel_title_wrap, label_size=label_size, tick_size=tick_size,
            legend_size=legend_size, y_label=y_axis_label(gene_scale, "VST expression"),
            line_width=line_width, marker_size=marker_size, show_markers=show_markers,
            band=band, band_alpha=band_alpha, show_gene_lines=show_gene_lines,
            gene_line_color=gene_line_color, gene_line_width=gene_line_width,
            gene_line_alpha=gene_line_alpha, max_gene_lines=max_gene_lines,
            gene_line_label=GENE_CHOICES[genes], y_limits=y_limits,
            mean_label=genes.replace("_", "-"), other_line_color=other_line_color,
            other_line_width=other_line_width, other_line_alpha=other_line_alpha,
            other_label="all", equal_spacing=equal_spacing, adult_gap=adult_gap,
            show_axis_break=show_axis_break,
            dashed_adult_segment=dashed_adult_segment, show_zero_line=show_zero_line,
            show_grid=show_grid, significance_marker=significance_marker,
            on_age_axis=on_age_axis, sig_box_width=sig_box_width,
            sig_box_height=sig_box_height, sig_box_pad=sig_box_pad,
            sig_box_color=sig_box_color, sig_box_linewidth=sig_box_linewidth,
            sig_box_style=sig_box_style, significance_label=significance_label,
            show_legend=show_legend, legend_loc="best", th=th, background=background,
            dpi=dpi, formats=formats)
    return selected


trajectory_terms = plot_go_trajectories(
    shapes=["DOWN", "UP", "TRANSIENT"], n_trajectories=3,
    same_figure={"DOWN": False, "UP": False, "TRANSIENT": False}, genes="leading_edge",
    min_rho=0.8, min_peak=0.3, max_overlap=0.8, significance_alpha=0.05, gene_scale="zscore",
    y_limits="profile", show_gene_info=True, show_other_genes=True, other_line_color=None,
    other_line_width=1.6, other_line_alpha=1.0, colors=None,
    fig_size=(12.0, 4.2), separate_fig_size=(3, 4.0), n_cols=3, share_y=True,
    title="{shape} GO trajectories", title_size=14, panel_title_size=10.5,
    panel_title_wrap=34, label_size=10.5, tick_size=9, legend_size=9, line_width=2.6,
    marker_size=30, show_markers=True, band="genes_iqr", band_alpha=0.22,
    show_gene_lines=True, gene_line_color=None, gene_line_width=0.5, gene_line_alpha=0.35,
    max_gene_lines=None, equal_spacing=False, adult_gap=4.0, show_axis_break=True,
    dashed_adult_segment=True, show_zero_line=True, show_grid=True, significance_marker=True,
    on_age_axis=True, sig_box_width=None, sig_box_height=None, sig_box_pad=4, sig_box_color=None,
    sig_box_linewidth=1.4, sig_box_style="-", significance_label="Age vs rest: adj. p < 0.05",
    show_legend=True, background="white", ink="dark", dpi=300, formats=("png", "svg"),
    file_name="go/trajectories")

# The GO matrix rows of the chosen terms, one figure per shape.
for shape, table in trajectory_terms.items():
    if table.empty:
        continue
    plot_go_matrix(
        n_rows=len(table), terms=table["ID"].tolist(), max_overlap=None,
        significance_alpha=0.05, color_by="padj", show_nes=True, show_padj=False,
        outline_significant=True, outline_color=None, outline_width=1.1, cell_gap=0.06,
        nes_limit=GO_NES_LIMIT, padj_limit=GO_PADJ_LIMIT, cmap=None, age_colors=None,
        color_headers=True, label_wrap=46, show_go_ids=False, show_colorbar=True,
        colorbar_shrink=0.5, show_cutoff_on_colorbar=True, show_direction_labels=True,
        fig_size=(7.4, 1.0 + 0.55 * len(table)),
        title=f"{SHAPE_NAMES[shape]} GO trajectories: enrichment", title_size=13,
        label_size=9, tick_size=10.5, annot_size=7.5, legend_size=9, background="white",
        ink="dark", dpi=300, formats=("png", "svg"),
        file_name=f"go/go_matrix_{shape.lower()}")

for shape, table in trajectory_terms.items():
    print(SHAPE_NAMES[shape])
    if "ipykernel" in sys.modules:
        from IPython.display import display
        display(table)
    else:
        print(table.to_string(index=False))


# %% [markdown]
# ## 7 · Oligodendrocytes
# The overlap of the Adult-vs-P4 leading edges of four myelin GO terms, and the
# expression of curated oligodendrocyte-lineage markers
# (`codebase/analysis/presentation_gene_sets.csv`).

# %%
def plot_upset(fig_size=(7.2, 4.4), title="Shared leading-edge genes of the myelin GO terms",
               bar_color=None, highlight_color=None, highlight_all=True,
               inactive_dot_color=None, set_bar_color=None, dot_size=70, line_width=2.2,
               bar_width=0.6, show_counts=True, show_set_sizes=True, show_stripes=True,
               label_wrap=26, title_size=14, label_size=10.5, tick_size=9.5,
               annot_size=9.5, background="white", ink="dark", dpi=300,
               formats=("png", "svg"), file_name="oligodendrocytes/upset_leading_edges"):
    """UpSet plot of exact leading-edge intersections (Adult vs P4 GSEA).

    `highlight_all` colors the intersection shared by all four terms.
    """
    th = theme(background, ink)
    bar_color = bar_color or th["sets"][0]
    highlight_color = highlight_color or th["sets"][1]
    inactive = inactive_dot_color or th["neutral"]
    set_bar_color = set_bar_color or th["muted"]
    table = pd.read_csv(DATA / "oligo_leading_edge_intersections.csv")
    terms = table.columns.drop("genes").tolist()
    membership = table[terms].astype(bool).to_numpy()
    counts = table["genes"].to_numpy()
    sizes = [int(counts[membership[:, j]].sum()) for j in range(len(terms))]
    colors = [highlight_color if highlight_all and row.all() else bar_color
              for row in membership]
    x = np.arange(len(table))
    with plt.rc_context(th["rc"]):
        fig = plt.figure(figsize=fig_size, layout="constrained")
        grid = fig.add_gridspec(2, 2, height_ratios=[1.3, 1],
                                width_ratios=[.32 if show_set_sizes else .001, 1])
        bars = fig.add_subplot(grid[0, 1])
        dots = fig.add_subplot(grid[1, 1], sharex=bars)
        bars.bar(x, counts, color=colors, width=bar_width, zorder=2)
        if show_counts:
            bars.bar_label(bars.containers[0], padding=3, fontsize=annot_size)
        bars.set_ylabel("Genes in intersection", fontsize=label_size)
        bars.set_ylim(0, counts.max() * 1.18)
        bars.tick_params(axis="x", bottom=False, labelbottom=False)
        bars.tick_params(axis="y", labelsize=tick_size)
        bars.spines["bottom"].set_visible(False)
        rows = np.arange(len(terms))
        if show_stripes:
            for r in rows[::2]:
                dots.axhspan(r - .5, r + .5, color=th["fg"], alpha=0.07, zorder=0, lw=0)
        for i, row in enumerate(membership):
            active = np.flatnonzero(row)
            dots.scatter([i] * len(terms), rows, s=dot_size, color=inactive, zorder=1, lw=0)
            dots.plot([i, i], [active.min(), active.max()], color=colors[i], lw=line_width,
                      zorder=2, solid_capstyle="round")
            dots.scatter([i] * len(active), active, s=dot_size, color=colors[i], zorder=3, lw=0)
        dots.set_ylim(len(terms) - .5, -.5)
        dots.set_yticks(rows, [fill(t, label_wrap) for t in terms], fontsize=label_size)
        dots.tick_params(length=0)
        dots.set_xticks([])
        for spine in dots.spines.values():
            spine.set_visible(False)
        if show_set_sizes:
            set_ax = fig.add_subplot(grid[1, 0], sharey=dots)
            set_ax.barh(rows, sizes, color=set_bar_color, height=.55)
            set_ax.invert_xaxis()
            set_ax.set_xlabel("Leading-edge size", fontsize=label_size)
            set_ax.tick_params(axis="y", left=False, labelleft=False)
            set_ax.tick_params(axis="x", labelsize=tick_size)
            set_ax.spines[["left", "top"]].set_visible(False)
            set_ax.spines["right"].set_visible(False)
            if show_counts:
                for r, size in zip(rows, sizes):
                    set_ax.text(size, r, f"{size} ", ha="right", va="center",
                                fontsize=annot_size * .9, color=th["muted"])
        if title:
            fig.suptitle(title, fontsize=title_size, weight="bold", x=.02, ha="left")
        save_figure(fig, file_name, formats, dpi, background)


plot_upset(fig_size=(7.2, 4.4), title="Shared leading-edge genes of the myelin GO terms",
           bar_color=None, highlight_color=None, highlight_all=True, inactive_dot_color=None,
           set_bar_color=None, dot_size=70, line_width=2.2, bar_width=0.6, show_counts=True,
           show_set_sizes=True, show_stripes=True, label_wrap=26, title_size=14,
           label_size=10.5, tick_size=9.5, annot_size=9.5, background="white", ink="dark",
           dpi=300, formats=("png", "svg"), file_name="oligodendrocytes/upset_leading_edges")


# %%
def plot_oligo_trajectories(sets=("Precursor markers", "Differentiation markers",
                                  "Myelin markers"),
                            layout="overlay", gene_scale="zscore", colors=None,
                            fig_size=(6.8, 4.6), n_cols=3, share_y=True,
                            title="Oligodendrocyte-lineage markers", title_size=14,
                            panel_title_size=10.5, panel_title_wrap=34, label_size=10.5,
                            tick_size=9, legend_size=9, line_width=2.6, marker_size=30,
                            show_markers=True, band="spread", band_alpha=0.18,
                            show_gene_lines=False, gene_line_color=None, gene_line_width=0.8,
                            gene_line_alpha=0.5, max_gene_lines=None, equal_spacing=False,
                            adult_gap=4.0, show_axis_break=True, dashed_adult_segment=True,
                            y_limits="profile", show_zero_line=True, show_grid=True,
                            show_legend=True,
                            legend_loc="best", background="white", ink="dark", dpi=300,
                            formats=("png", "svg"),
                            file_name="oligodendrocytes/marker_trajectories"):
    """Marker-set scores on log2 normalized counts. `layout`: "overlay",
    "panels" (one canvas) or "separate" (one figure per set)."""
    th = theme(background, ink)
    colors = colors or th["sets"]
    entries = []
    for name, color in zip(sets, colors):
        genes = gene_sets.loc[gene_sets["term"] == name]
        profile = set_profile(genes["ensembl"], log_counts, gene_scale)
        symbols = ", ".join(genes["symbol"])
        entries.append({"key": name.split()[0].lower(), "profile": profile, "color": color,
                        "label": f"{name} ({symbols})", "sig_ages": []})
    draw_trajectories(
        entries, layout=layout, file_name=file_name, fig_size=fig_size,
        y_label=y_axis_label(gene_scale, "log₂ normalized counts"),
        show_gene_lines=show_gene_lines, gene_line_color=gene_line_color,
        gene_line_width=gene_line_width, gene_line_alpha=gene_line_alpha,
        max_gene_lines=max_gene_lines, gene_line_label="Individual genes (age means)",
        y_limits=y_limits, show_zero_line=show_zero_line,
        mean_label="Set mean (age means)", other_line_color=None, other_line_width=0,
        other_line_alpha=0, other_label="",
        significance_marker=False, on_age_axis=True, sig_box_width=None, sig_box_height=None,
        sig_box_pad=0, sig_box_color=None, sig_box_linewidth=1, sig_box_style="-",
        significance_label="",
        n_cols=n_cols, share_y=share_y, title=title, title_size=title_size,
        panel_title_size=panel_title_size, panel_title_wrap=panel_title_wrap,
        label_size=label_size, tick_size=tick_size, legend_size=legend_size,
        line_width=line_width, marker_size=marker_size, show_markers=show_markers, band=band,
        band_alpha=band_alpha, equal_spacing=equal_spacing, adult_gap=adult_gap,
        show_axis_break=show_axis_break, dashed_adult_segment=dashed_adult_segment,
        show_grid=show_grid, show_legend=show_legend, legend_loc=legend_loc, th=th,
        background=background, dpi=dpi, formats=formats)


plot_oligo_trajectories(
    sets=("Precursor markers", "Differentiation markers", "Myelin markers"),
    layout="overlay", gene_scale="zscore", colors=None, fig_size=(6.8, 4.6), n_cols=3,
    share_y=True, title="Oligodendrocyte-lineage markers", title_size=14,
    panel_title_size=10.5, panel_title_wrap=34, label_size=10.5, tick_size=9,
    legend_size=9, line_width=2.6, marker_size=30, show_markers=True, band="spread",
    band_alpha=0.18, show_gene_lines=False, gene_line_color=None, gene_line_width=0.8,
    gene_line_alpha=0.5, max_gene_lines=None, equal_spacing=False, adult_gap=4.0,
    show_axis_break=True, dashed_adult_segment=True, y_limits="profile", show_zero_line=True,
    show_grid=True, show_legend=True, legend_loc="best", background="white", ink="dark",
    dpi=300, formats=("png", "svg"),
    file_name="oligodendrocytes/marker_trajectories")


# %% [markdown]
# Optional: each marker gene on its own axis (log₂ normalized counts). Set
# `show_marker_genes = True` to draw it.

# %%
def plot_oligo_marker_genes(sets=("Precursor markers", "Differentiation markers",
                                  "Myelin markers"),
                            colors=None, fig_size=(11.0, 7.5), n_cols=4, share_y=False,
                            title="Oligodendrocyte-lineage marker genes", title_size=14,
                            panel_title_size=10.5, label_size=10, tick_size=8.5,
                            legend_size=9, line_width=2.2, marker_size=26, show_markers=True,
                            band="spread", band_alpha=0.2, equal_spacing=False, adult_gap=4.0,
                            show_axis_break=True, dashed_adult_segment=True, show_grid=True,
                            y_limits="profile", show_legend=True, legend_loc="best",
                            background="white", ink="dark", dpi=300, formats=("png", "svg"),
                            file_name="oligodendrocytes/marker_genes"):
    """Small multiples of the individual marker genes, colored by their set."""
    th = theme(background, ink)
    colors = colors or th["sets"]
    entries = []
    for name, color in zip(sets, colors):
        for gene in gene_sets.loc[gene_sets["term"] == name].itertuples():
            entries.append({"key": gene.symbol, "label": f"{gene.symbol} · {name.split()[0]}",
                            "profile": set_profile([gene.ensembl], log_counts, "none"),
                            "color": color, "sig_ages": []})
    draw_trajectories(
        entries, layout="panels", file_name=file_name, fig_size=fig_size,
        y_label="log₂ normalized counts", show_gene_lines=False, gene_line_color=None,
        gene_line_width=0, gene_line_alpha=0, max_gene_lines=None,
        gene_line_label="Individual genes (age means)", y_limits=y_limits, show_zero_line=False,
        mean_label="Set mean (age means)", other_line_color=None, other_line_width=0,
        other_line_alpha=0, other_label="",
        panel_title_wrap=40,
        significance_marker=False, on_age_axis=True, sig_box_width=None, sig_box_height=None,
        sig_box_pad=0, sig_box_color=None, sig_box_linewidth=1, sig_box_style="-",
        significance_label="",
        n_cols=n_cols, share_y=share_y, title=title, title_size=title_size,
        panel_title_size=panel_title_size,
        label_size=label_size, tick_size=tick_size, legend_size=legend_size,
        line_width=line_width, marker_size=marker_size, show_markers=show_markers, band=band,
        band_alpha=band_alpha, equal_spacing=equal_spacing, adult_gap=adult_gap,
        show_axis_break=show_axis_break, dashed_adult_segment=dashed_adult_segment,
        show_grid=show_grid, show_legend=show_legend, legend_loc=legend_loc, th=th,
        background=background, dpi=dpi, formats=formats)


show_marker_genes = False
if show_marker_genes:
    plot_oligo_marker_genes(
        sets=("Precursor markers", "Differentiation markers", "Myelin markers"), colors=None,
        fig_size=(11.0, 7.5), n_cols=4, share_y=False,
        title="Oligodendrocyte-lineage marker genes", title_size=14, panel_title_size=10.5,
        label_size=10, tick_size=8.5, legend_size=9, line_width=2.2, marker_size=26,
        show_markers=True, band="spread", band_alpha=0.2, equal_spacing=False, adult_gap=4.0,
        show_axis_break=True, dashed_adult_segment=True, show_grid=True, y_limits="profile",
        show_legend=True, legend_loc="best", background="white", ink="dark", dpi=300,
        formats=("png", "svg"), file_name="oligodendrocytes/marker_genes")


# %% [markdown]
# ## 8 · Barrel cortex
# Literature gene sets scored on VST expression: L4 dendrite candidates
# (Fertuzinhos et al. 2014, Fig. 7C), barrel-hollow markers (Young et al. 2023)
# and experience-dependent activity genes (Fertuzinhos et al. 2014, Fig. 7A and
# Table S7).

# %%
def plot_barrel_trajectories(sets=("L4 dendrite candidates", "Barrel-hollow markers",
                                   "Experience-dependent activity"),
                             layout="overlay", gene_scale="zscore", colors=None,
                             fig_size=(7.4, 4.8), n_cols=3, share_y=True,
                             title="Barrel-cortex gene sets", title_size=14,
                             panel_title_size=10.5, panel_title_wrap=34, label_size=10.5,
                             tick_size=9, legend_size=9, line_width=2.6, marker_size=30,
                             show_markers=True, band="genes_iqr", band_alpha=0.18,
                             show_gene_lines=False, gene_line_color=None, gene_line_width=0.8,
                             gene_line_alpha=0.5, max_gene_lines=None, equal_spacing=False,
                             adult_gap=4.0, show_axis_break=True, dashed_adult_segment=True,
                             y_limits="profile", show_zero_line=True, show_grid=True,
                             show_legend=True,
                             legend_loc="best", background="white", ink="dark", dpi=300,
                             formats=("png", "svg"),
                             file_name="barrel/barrel_trajectories"):
    """Barrel-related gene-set scores. `layout`: "overlay", "panels" or "separate"."""
    th = theme(background, ink)
    colors = colors or th["sets"]
    entries = []
    for name, color in zip(sets, colors):
        genes = gene_sets.loc[gene_sets["term"] == name, "ensembl"]
        profile = set_profile(genes, vst, gene_scale)
        entries.append({"key": name.split()[0].lower(), "profile": profile, "color": color,
                        "label": f"{name} ({profile['n']} genes)", "sig_ages": []})
    draw_trajectories(
        entries, layout=layout, file_name=file_name, fig_size=fig_size,
        y_label=y_axis_label(gene_scale, "VST expression"),
        show_gene_lines=show_gene_lines, gene_line_color=gene_line_color,
        gene_line_width=gene_line_width, gene_line_alpha=gene_line_alpha,
        max_gene_lines=max_gene_lines, gene_line_label="Individual genes (age means)",
        y_limits=y_limits, show_zero_line=show_zero_line,
        mean_label="Set mean (age means)", other_line_color=None, other_line_width=0,
        other_line_alpha=0, other_label="",
        significance_marker=False, on_age_axis=True, sig_box_width=None, sig_box_height=None,
        sig_box_pad=0, sig_box_color=None, sig_box_linewidth=1, sig_box_style="-",
        significance_label="",
        n_cols=n_cols, share_y=share_y, title=title, title_size=title_size,
        panel_title_size=panel_title_size, panel_title_wrap=panel_title_wrap,
        label_size=label_size, tick_size=tick_size, legend_size=legend_size,
        line_width=line_width, marker_size=marker_size, show_markers=show_markers, band=band,
        band_alpha=band_alpha, equal_spacing=equal_spacing, adult_gap=adult_gap,
        show_axis_break=show_axis_break, dashed_adult_segment=dashed_adult_segment,
        show_grid=show_grid, show_legend=show_legend, legend_loc=legend_loc, th=th,
        background=background, dpi=dpi, formats=formats)


plot_barrel_trajectories(
    sets=("L4 dendrite candidates", "Barrel-hollow markers", "Experience-dependent activity"),
    layout="overlay", gene_scale="zscore", colors=None, fig_size=(7.4, 4.8), n_cols=3,
    share_y=True, title="Barrel-cortex gene sets", title_size=14, panel_title_size=10.5,
    panel_title_wrap=34, label_size=10.5, tick_size=9, legend_size=9, line_width=2.6,
    marker_size=30, show_markers=True, band="genes_iqr", band_alpha=0.18,
    show_gene_lines=False, gene_line_color=None, gene_line_width=0.8, gene_line_alpha=0.5,
    max_gene_lines=None, equal_spacing=False, adult_gap=4.0, show_axis_break=True,
    dashed_adult_segment=True, y_limits="profile", show_zero_line=True, show_grid=True,
    show_legend=True, legend_loc="best", background="white", ink="dark", dpi=300,
    formats=("png", "svg"), file_name="barrel/barrel_trajectories")
