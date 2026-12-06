# ---
# jupyter:
#   jupytext:
#     formats: ipynb,py:percent
#     text_representation:
#       extension: .py
#       format_name: percent
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Presentation figures for the L4 RNA-seq analysis
#
# Run `Rscript codebase/analysis/L4_analysis.R` from the repository root first.
# This notebook reads the resulting tables. It can also run as a Python script.

# %%
from pathlib import Path
import sys
from textwrap import fill

import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import dendrogram

root = next(path for path in [Path.cwd(), *Path.cwd().parents]
            if (path / "codebase/analysis/L4_analysis.R").is_file())
data = root / "results/final_results/plot_data"
figures = root / "results/final_results/figures"
figures.mkdir(parents=True, exist_ok=True)
tables = [
    "sample_metadata_used.csv", "pca_scores.csv", "pca_variance.csv", "sample_linkage.csv",
    "sample_clusters.csv", "age_heatmap.csv", "wald_stage_contrasts.csv",
    "GO_BP_GSEA_across_ages.csv", "GO_BP_top20.csv", "expression_trajectories.csv",
    "oligo_leading_edge_intersections.csv",
]
missing_tables = [name for name in tables if not (data / name).is_file()]
if missing_tables:
    raise FileNotFoundError(
        f"Missing tables in {data}: {', '.join(missing_tables)}. Run "
        "`Rscript codebase/analysis/L4_analysis.R` from the repository root first."
    )

ages = ["P4", "P6", "P8", "P10", "P14", "Adult"]
positions = np.array([4, 6, 8, 10, 14, 18])
age_colors = ["#684e98", "#3863a7", "#247d99", "#08746c", "#b16630", "#a83f36"]
sex_markers = {"female": "o", "male": "^"}
ink, muted, paper = "#182739", "#46596b", "#f9fafc"
teal, purple, rust = "#007772", "#6b50a1", "#a34e2b"
blue = "#186783"
diverging = LinearSegmentedColormap.from_list(
    "expression", [blue, "#9cc8d7", paper, "#edb38e", "#9d4024"]
)
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "text.color": ink,
    "axes.labelcolor": ink,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.color": muted,
    "ytick.color": muted,
    "figure.facecolor": paper,
    "axes.facecolor": paper,
    "savefig.facecolor": paper,
})


def save_figure(fig, name, source):
    fig.text(.055, .033, source, fontsize=8.5, color=muted)
    path = figures / f"{name}.png"
    fig.savefig(path, dpi=135)
    if "ipykernel" in sys.modules:
        from IPython.display import Image, display
        display(Image(filename=str(path)))
    plt.close(fig)


def slide(title, subtitle):
    fig = plt.figure(figsize=(13.6, 7.65))
    fig.text(.055, .925, title, fontsize=24, weight="bold")
    fig.text(.056, .875, subtitle, fontsize=12, color=muted)
    return fig


meta = pd.read_csv(data / "sample_metadata_used.csv", index_col=0)

# %% [markdown]
# ## 7 · PCA
# Source: Ece Sonar's analysis handover, Fig. 1. Compare Fertuzinhos et al.
# (2014), Fig. 2A and Supplementary Fig. S2.

# %%
pca = pd.read_csv(data / "pca_scores.csv")
variance = pd.read_csv(data / "pca_variance.csv").set_index("component")["percent"]
fig = slide("Age separates L4 samples in the PCA",
            "12 mice · 500 most variable genes after variance stabilization")
ax = fig.add_axes([.12, .18, .73, .60])
for age, color in zip(ages, age_colors):
    for sex, marker in sex_markers.items():
        point = pca[(pca.age == age) & (pca.sex == sex)]
        ax.scatter(point.PC1, point.PC2, c=color, marker=marker, s=115,
                   edgecolor=paper, linewidth=1)
ax.set(xlabel=f"PC1 ({variance['PC1']:.1f}%)", ylabel=f"PC2 ({variance['PC2']:.1f}%)")
ax.grid(alpha=.2)
age_legend = ax.legend(
    handles=[Line2D([], [], marker="o", color=color, ls="", label=age)
             for age, color in zip(ages, age_colors)],
    title="Age", frameon=False, loc="upper left", bbox_to_anchor=(1.03, 1)
)
ax.add_artist(age_legend)
ax.legend(handles=[Line2D([], [], ls="", marker=marker, color=muted, label=sex.capitalize())
                   for sex, marker in sex_markers.items()],
          title="Sex", frameon=False, loc="upper left", bbox_to_anchor=(1.03, .47))
save_figure(fig, "07_l4_pca", "Sources: Ece Sonar, analysis handover Fig. 1 · Fertuzinhos et al. (2014), Fig. 2A and Fig. S2")

# %% [markdown]
# ## 8–11 · Sample clustering and the three stage contrasts
# The tree, row order and color scale are fixed across all four slides.
# The Wald p-values are adjusted before restricting the display to the LRT genes.

# %%
sample_linkage = pd.read_csv(data / "sample_linkage.csv")
tree = dendrogram(sample_linkage.to_numpy(), no_plot=True)
sample_order = meta.index[tree["leaves"]]
sample_names = [f"{age}\n{sex[0].upper()}" for age, sex in
                zip(meta.loc[sample_order, "age"], meta.loc[sample_order, "sex"])]
heatmap = pd.read_csv(data / "age_heatmap.csv", index_col=0)[sample_order]
cluster = pd.read_csv(data / "sample_clusters.csv", index_col="sample").loc[sample_order, "cluster"]
boundaries = [0, *np.flatnonzero(np.diff(cluster.to_numpy())) + 1, len(cluster)]
blocks = [
    " / ".join(meta.loc[sample_order[left:right], "age"].unique())
    for left, right in zip(boundaries, boundaries[1:])
]
if blocks != ["P4", "P6 / P8 / P10", "P14", "Adult"]:
    raise ValueError(f"The sample dendrogram no longer supports the planned stage blocks: {blocks}")
wald = pd.read_csv(data / "wald_stage_contrasts.csv")
wald = wald[wald.gene_id.isin(heatmap.index)].dropna(subset=["log2FoldChange", "padj"]).copy()
wald["minus_log10_padj"] = -np.log10(wald.padj.clip(lower=1e-300))


def expression_heatmap(ax, selected_blocks=()):
    mesh = ax.imshow(heatmap, aspect="auto", cmap=diverging, vmin=-2.5, vmax=2.5,
                     interpolation="nearest", extent=(0, len(sample_order), 0, len(heatmap)))
    ax.set_xticks(np.arange(len(sample_order)) + .5, sample_names, fontsize=8.4)
    ax.tick_params(length=0)
    ax.set_yticks([])
    ax.set_ylabel("Age-associated genes")
    for i, (left, right) in enumerate(zip(boundaries, boundaries[1:])):
        ax.axvline(left, color=paper, lw=1.0)
        if i in selected_blocks:
            ax.add_patch(Rectangle((left, 0), right - left, len(heatmap),
                                   fill=False, lw=2.2, ec=ink))
    return mesh


fig = slide("Four sample blocks organize the stage comparisons",
            f"Sex-adjusted VST · Euclidean distance and average linkage · {len(heatmap):,} age-associated genes")
tree_ax = fig.add_axes([.15, .63, .70, .15])
for x, y in zip(tree["icoord"], tree["dcoord"]):
    tree_ax.plot(np.array(x) / 10, y, color=muted, lw=1.2)
tree_ax.set(xlim=(0, len(sample_order)), xticks=[], yticks=[])
last_merge_at_cut = len(sample_order) - len(blocks)
cut_height = sample_linkage.height.iloc[last_merge_at_cut - 1:last_merge_at_cut + 1].mean()
tree_ax.axhline(cut_height, color=teal, lw=.9, linestyle="--")
for spine in tree_ax.spines.values():
    spine.set_visible(False)
ax = fig.add_axes([.15, .16, .70, .40])
mesh = expression_heatmap(ax)
for name, left, right in zip(blocks, boundaries, boundaries[1:]):
    ax.text((left + right) / 2, 1.035, name, ha="center",
            transform=ax.get_xaxis_transform(), fontsize=10, weight="bold")
fig.colorbar(mesh, cax=fig.add_axes([.87, .24, .012, .25]), label="Row z-score")
save_figure(fig, "08_l4_sample_dendrogram", "Sources: Ece Sonar, age LRT · Fertuzinhos et al. (2014), Fig. S3A · Love et al. (2014), DESeq2")

# %%
stage_slides = [
    ("09", "P6 / P8 / P10 vs P4", "Middle vs P4", (0, 1)),
    ("10", "P14 vs P6 / P8 / P10", "P14 vs Middle", (1, 2)),
    ("11", "Adult vs P14", "Adult vs P14", (2, 3)),
]
maximum_fold_change = np.ceil(wald.log2FoldChange.abs().max())
maximum_significance = np.ceil(wald.minus_log10_padj.max())
for number, title, contrast, highlighted in stage_slides:
    fig = slide(title, "Sex-adjusted Wald contrast · fixed heatmap of the six-age LRT genes")
    heat_ax = fig.add_axes([.092, .19, .37, .55])
    mesh = expression_heatmap(heat_ax, highlighted)
    bar = fig.colorbar(mesh, cax=fig.add_axes([.16, .102, .23, .012]),
                       orientation="horizontal", ticks=[-2.5, 0, 2.5])
    bar.ax.tick_params(labelsize=7, length=0)
    bar.set_label("Row z-score", fontsize=7.5)
    bar.outline.set_visible(False)
    x = wald[wald.contrast == contrast]
    higher = (x.padj < .05) & (x.log2FoldChange > 0)
    lower = (x.padj < .05) & (x.log2FoldChange < 0)
    points = fig.add_axes([.57, .19, .37, .55])
    for mask, color in [(~(higher | lower), "#bdc7cf"), (lower, blue), (higher, rust)]:
        points.scatter(x.loc[mask, "log2FoldChange"], x.loc[mask, "minus_log10_padj"],
                       s=4.5, color=color, alpha=.64, linewidths=0)
    points.axhline(-np.log10(.05), color=muted, ls="--", lw=.8)
    points.axvline(0, color=muted, alpha=.35, lw=.8)
    points.set(xlim=(-maximum_fold_change, maximum_fold_change), ylim=(0, maximum_significance * 1.04),
               xlabel="log₂ fold change", ylabel="−log₁₀ adjusted p-value")
    points.set_title(f"{lower.sum():,} lower   ·   {higher.sum():,} higher at FDR < 0.05", fontsize=10, pad=10)
    save_figure(fig, f"{number}_l4_wald_{contrast.lower().replace(' ', '_')}",
                "Sources: Ece Sonar, analysis handover · Love et al. (2014) · Fertuzinhos et al. (2014), Table S2A")

# %% [markdown]
# ## 12–14 · GO enrichment and expression trajectories
# Rows come from the ranked analysis. The same top 20 are shown across
# contrasts. Colors in the matrix are NES. The curves use matched GO genes'
# mean standardized expression, with one point per mouse. These are two
# different quantities. Iacono et al. (2017), Fig. 2, motivated the displays.

# %%
go = pd.read_csv(data / "GO_BP_GSEA_across_ages.csv",
                 usecols=["ID", "contrast", "NES", "p.adjust"]).set_index(["ID", "contrast"])
top = pd.read_csv(data / "GO_BP_top20.csv").set_index("ID")
ids = top.index.tolist()
age_contrasts = [f"{age} vs rest" for age in ages]
intervals = list(zip(ages, ages[1:]))
adjacent = [f"{later} vs {earlier}" for earlier, later in intervals]
scores = pd.read_csv(data / "expression_trajectories.csv").join(
    meta[["age", "sex"]], on="sample"
)
nes_limit = np.ceil(go.loc[(ids, age_contrasts + adjacent), "NES"].abs().max() * 2) / 2
nes_norm = TwoSlopeNorm(vmin=-nes_limit, vcenter=0, vmax=nes_limit)
go_source = "Sources: Ece Sonar, GO BP GSEA · QuaDBio RNA-seq tutorial §3.6 · Iacono et al. (2017), Fig. 2C–D"


def go_heatmap(ax, contrasts, headers, show_labels=True, highlighted=()):
    nes = np.array([[go.loc[(term, contrast), "NES"] for contrast in contrasts] for term in ids])
    mesh = ax.imshow(nes, cmap=diverging, norm=nes_norm, aspect="auto")
    ax.set_xticks(range(len(headers)), headers, fontsize=8.5)
    ax.xaxis.tick_top()
    names = [fill(term, 53) for term in top.Description] if show_labels else [""] * len(ids)
    ax.set_yticks(range(len(ids)), names, fontsize=7.0)
    ax.tick_params(length=0, pad=5)
    for spine in ax.spines.values():
        spine.set_visible(False)
    for row, term in enumerate(ids):
        tick = ax.get_yticklabels()[row]
        if term in highlighted:
            tick.set_weight("bold")
            tick.set_color(ink)
        for col, contrast in enumerate(contrasts):
            item = go.loc[(term, contrast)]
            q = item["p.adjust"]
            dark = abs(item.NES) > .78 * nes_limit
            color = "white" if dark else ink
            significant = q < .05
            ax.text(col, row-.15, f"{item.NES:+.2f}", ha="center", va="center",
                    fontsize=7.2, color=color, weight="bold" if significant else "normal")
            ax.text(col, row+.19, f"{q:.2g}", ha="center", va="center", fontsize=6.0, color=color)
            if significant:
                ax.add_patch(Rectangle((col-.47, row-.44), .94, .88,
                                       fill=False, ec=color, lw=.55, alpha=.55))
        if term in highlighted:
            ax.add_patch(Rectangle((-.5, row-.5), len(contrasts), 1,
                                   fill=False, lw=1.3, ec=ink, clip_on=False))
    return mesh


def trajectory(ax, group, color, label=None):
    means = group.groupby("age")["score"].mean().reindex(ages)
    ax.plot(positions[:5], means.iloc[:5], color=color, lw=2, label=label)
    ax.plot(positions[4:], means.iloc[4:], color=color, lw=1.65, ls="--")
    for sex, marker in sex_markers.items():
        mouse = group[group.sex == sex].set_index("age").reindex(ages)
        offset = -.10 if sex == "female" else .10
        ax.scatter(positions + offset, mouse.score, s=32, marker=marker,
                   color=color, edgecolor=paper, linewidth=.6, zorder=3)


def trajectory_axes(ax):
    ax.set_xticks(positions, ages, fontsize=8.5)
    ax.grid(axis="y", alpha=.22)
    ax.axhline(0, lw=.65, color=muted, alpha=.65)
    ax.set_ylabel("Mean gene z-score", fontsize=9)
    ax.set_xlim(3.45, 18.6)
    ax.tick_params(axis="y", labelsize=8.5)


def go_key(fig, mesh):
    colorbar = fig.colorbar(mesh, cax=fig.add_axes([.32, .105, .15, .012]),
                            orientation="horizontal", ticks=[-nes_limit, 0, nes_limit])
    colorbar.outline.set_visible(False)
    colorbar.ax.tick_params(labelsize=7, length=0)
    fig.text(.055, .095, "Each cell shows NES above BH-adjusted p.\nThin outlines mark adjusted p < 0.05.",
             fontsize=8.5, color=muted)


fig = slide("Top 20 GO Biological Processes in L4 development",
            "Rows ordered by the best adjusted p-value across the six age-vs-rest contrasts")
left = fig.add_axes([.29, .16, .33, .58])
right = fig.add_axes([.65, .16, .30, .58])
fig.text(.29, .802, "Age vs mean of the other five", fontsize=12, weight="bold")
fig.text(.65, .802, "Adjacent sampled ages", fontsize=12, weight="bold")
mesh = go_heatmap(left, age_contrasts, ages)
go_heatmap(right, adjacent, [f"{a}→{b}" for a, b in intervals], show_labels=False)
go_key(fig, mesh)
save_figure(fig, "12_l4_go_top20_overview", go_source)

# %%
# Select illustrative trajectories only after the significance ranking.
# The Other panel uses the supported angiogenesis example.
trajectory_slides = [
    ("12", "Down", ["GO:0002181", "GO:0022613"]),
    ("13", "Other", ["GO:0001525"]),
    ("14", "Up", ["GO:0048167", "GO:0006813"]),
]
for number, pattern, examples in trajectory_slides:
    examples = [term for term in examples if term in ids]
    fig = slide(f"GO expression trajectories · {pattern}",
                "Ranked GO enrichment on the left · selected expression profiles on the right")
    left = fig.add_axes([.285, .16, .32, .60])
    mesh = go_heatmap(left, age_contrasts, ages, highlighted=examples)
    go_key(fig, mesh)
    profile_positions = [.43] if len(examples) == 1 else [.53, .26]
    for term, y, color in zip(examples, profile_positions, [teal, purple]):
        right = fig.add_axes([.67, y, .27, .18])
        group = scores[(scores.panel == "GO") & (scores.term == term)]
        trajectory(right, group, color)
        trajectory_axes(right)
        right.set_title(top.at[term, "Description"], fontsize=10, loc="left", weight="bold")
    fig.text(.67, .106, "● Female    ▲ Male    ·    Dashed to Adult (P180)", fontsize=8.7, color=muted)
    process_source = {
        "Down": "",
        "Other": " · Fertuzinhos et al. (2014), Fig. 4C",
        "Up": " · Fertuzinhos et al. (2014), Fig. 7A and Table S3A",
    }
    save_figure(fig, f"{number}_l4_go_{pattern.lower()}", go_source + process_source[pattern])

# %% [markdown]
# ## Oligodendrocyte follow-up
# Exact intersections of Adult-vs-P4 GSEA leading edges and three curated
# oligodendrocyte marker profiles. No new GO ranking is done here.

# %%
fig = slide("Shared myelin genes and distinct oligodendrocyte trajectories",
            "Adult vs P4 leading-edge overlap and marker expression across the six ages")
intersections = pd.read_csv(data / "oligo_leading_edge_intersections.csv")
terms = intersections.columns.drop("genes").tolist()
x = np.arange(len(intersections))
overlap = intersections[terms].astype(bool).to_numpy()
highlight = [rust if row.all() else teal for row in overlap]
bars = fig.add_axes([.223, .46, .26, .26])
bars.bar(x, intersections.genes, color=highlight, width=.55)
bars.bar_label(bars.containers[0], padding=3, fontsize=9)
bars.set(xticks=[], ylabel="Genes", ylim=(0, intersections.genes.max() * 1.25))
dots = fig.add_axes([.223, .23, .26, .20], sharex=bars)
for i, row in enumerate(overlap):
    selected = np.flatnonzero(row)
    dots.scatter([i] * len(terms), np.arange(len(terms)), c="#d1d9e1", s=24)
    dots.plot([i, i], [selected.min(), selected.max()], color=highlight[i], lw=1.5)
    dots.scatter([i] * len(selected), selected, color=highlight[i], s=32, zorder=3)
plot_labels = [fill(term, 24) for term in terms]
dots.set_yticks(range(len(terms)), plot_labels, fontsize=8.5)
dots.invert_yaxis()
dots.set_xticks([])
dots.tick_params(length=0)
dots.spines[["left", "bottom"]].set_visible(False)
profile = fig.add_axes([.58, .24, .35, .48])
oligo = scores[scores.panel == "Oligodendrocyte"]
for term, color in zip(["Precursor markers", "Differentiation markers", "Myelin markers"], [purple, rust, teal]):
    trajectory(profile, oligo[oligo.term == term], color, term)
trajectory_axes(profile)
profile.legend(loc="best", frameon=False, fontsize=8.7)
shared = intersections.loc[overlap.all(axis=1), "genes"].sum()
fig.text(.069, .128, f"{shared} leading-edge genes are shared by all four GO terms.",
         fontsize=9.0, color=muted)
fig.text(.58, .150, "● Female    ▲ Male    ·    Dashed to Adult (P180)", fontsize=8.7, color=muted)
save_figure(fig, "15_l4_upset_oligodendrocytes",
            "Sources: Ece Sonar, Adult vs P4 GSEA · Lex et al. (2014) · Fertuzinhos et al. (2014), Figs. 4–5 · Marques et al. (2016)")

# %% [markdown]
# ## Barrel cortex (+1)
# Literature-defined gene sets with expression measured in the project samples.
# This is a standalone follow-up.

# %%
fig = slide("Barrel-related gene sets follow different timelines in L4",
            "L4 bulk RNA-seq · two mice per sampled age")
profile = fig.add_axes([.12, .20, .78, .57])
barrel = scores[scores.panel == "Barrel"]
for term, color in zip(["L4 dendrite candidates", "Barrel-hollow markers", "Experience-dependent activity"],
                       [rust, teal, purple]):
    group = barrel[barrel.term == term]
    trajectory(profile, group, color, f"{term} ({group.genes.iloc[0]} genes)")
trajectory_axes(profile)
profile.legend(loc="upper center", ncol=3, frameon=False, fontsize=9)
fig.text(.12, .116, "● Female    ▲ Male    ·    Dashed to Adult (P180)", fontsize=8.7, color=muted)
save_figure(fig, "16_l4_barrel_cortex",
            "Sources: Fertuzinhos et al. (2014), Fig. 7A–C and Table S7 · Young et al. (2023), Fig. 2A · Takatoh et al. (2013)")
