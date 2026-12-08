"""Shared setup of the presentation and concept figures.

`presentation_plots.py` and `concept_visuals.py` import from here: paths, the
age and sex constants, the palettes and `theme`, `save_figure`, the label
placement helpers, and the tables both scripts use (samples, PCA, sample tree,
age heatmap).

Palette: ages use an ordered viridis palette. Sex is shown by marker shape
(● female, ▲ male). Blue means lower or decreasing and rust means higher or
increasing; the same diverging map is used for heatmap z-scores and GO NES.
Transient profiles are violet. Independent gene sets use teal, amber and plum.
"""
from pathlib import Path
import sys

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import transforms
from matplotlib.colors import LinearSegmentedColormap, to_hex
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import dendrogram
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "results/final_results/plot_data"
FIGURES = ROOT / "results/final_results/figures"
SETUP_TABLES = [
    "sample_metadata_used.csv", "pca_scores.csv", "pca_variance.csv", "sample_linkage.csv",
    "sample_clusters.csv", "age_heatmap.csv", "age_heatmap_profiles.csv",
    "age_heatmap_centroids.csv",
]


def require_tables(names):
    """Stop with a clear message if any table in `names` is missing from DATA."""
    missing = [name for name in names if not (DATA / name).is_file()]
    if missing:
        raise FileNotFoundError(
            f"Missing tables in {DATA}: {', '.join(missing)}. Run "
            "`Rscript codebase/analysis/L4_analysis.R` from the repository root first."
        )


require_tables(SETUP_TABLES)

# Keep SVG text as text so it stays editable in Figma.
mpl.rcParams["svg.fonttype"] = "none"
mpl.rcParams["svg.hashsalt"] = "l4-presentation"  # stable SVG element ids between runs


AGES = ["P4", "P6", "P8", "P10", "P14", "Adult"]
AGE_DAYS = [4, 6, 8, 10, 14]  # Adult (P180) is placed after an axis break.
SEX_MARKERS = {"female": "o", "male": "^"}
SEX_LABELS = {"female": "Female", "male": "Male"}
SHAPES = ["DOWN", "UP", "TRANSIENT"]
# "NONE": significant GO terms that match none of the three shapes.
SHAPE_NAMES = {"DOWN": "Decreasing", "UP": "Increasing", "TRANSIENT": "Transient",
               "NONE": "Unclassified"}

PALETTES = {
    "light": {
        "fg": "#1d1d1f", "muted": "#5f6368", "grid": "#e8e8e8", "solid": "#ffffff",
        "marker_edge": "#ffffff", "neutral": "#c5cbd1", "gene_line": "#c8c8c8",
        "lower": "#2a6a9e", "higher": "#b4472a", "transient": "#7b4fa6",
        "unclassified": "#5d6b7a",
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
        "unclassified": "#aab4bf",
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
    th["shapes"] = {"DOWN": th["lower"], "UP": th["higher"], "TRANSIENT": th["transient"],
                    "NONE": th["unclassified"]}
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


# Data shared by both scripts.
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
