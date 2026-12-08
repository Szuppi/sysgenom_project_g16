# Reproduce the presentation figures

From the repository root, in the `sysgenomics` environment with the R packages installed:

```bash
Rscript codebase/analysis/L4_analysis.R
python codebase/visualize/presentation_plots.py
```

R fits the models and writes the tables to `results/final_results/plot_data` (gitignored, about 6 minutes). Python reads those tables and saves the figures under `results/final_results/figures`. The Python packages, including Jupytext and the notebook kernel, are pinned in `environment.yml`.

Instead of the script, you can run `presentation_plots.ipynb` with the `sysgenomics` kernel. It displays each saved figure. It finds the repository root from its own folder, but it stops with an error until the R tables exist.

Edit `presentation_plots.py` and update its paired notebook with:

```bash
jupytext --sync codebase/visualize/presentation_plots.py
```

`--sync` copies the code changes into the notebook and keeps its outputs. Do not use `jupytext --to ipynb`: it rewrites the notebook from scratch and deletes every output.

## How the notebook is organized

R exports raw ingredients only: PCA scores and the variance of every component, the sample linkage, the heatmap matrix with its k-means profiles, the Wald and GSEA tables, the VST and log-normalized expression matrices, and the genes of every tested GO term. Python computes everything descriptive from them: gene-set means, bands, trajectory shapes and term rankings.

The palette, the age and sex constants, `save_figure`, the label helpers and the tables shared with the concept figures (samples, PCA, sample tree, age heatmap) are defined in [`plot_setup.py`](plot_setup.py), which both notebooks import. The setup sections of `presentation_plots` load the remaining tables. Every figure is then made by a function defined in the section where it is used, and every call lists all of the function's parameters with their values. To change a figure, edit its call. The parameters shared by most functions (`fig_size`, font sizes, line widths, colors, `show_markers`, `band`, `background`, `ink`, `dpi`, `formats`, `file_name`) are explained in the notebook's first cell.

Each figure is saved as PNG and as SVG. SVG text stays text, so it can be edited in Figma. Reruns give byte-identical files.

| Section | Function | Files in `results/final_results/figures/` |
| --- | --- | --- |
| 1 PCA | `plot_pca`, `plot_scree` | `pca/pca_scatter`, `pca/pca_scree` |
| 2 Clustering | `plot_dendrogram` | `clustering/sample_dendrogram` |
| 3 Heatmap | `plot_heatmap` | `clustering/age_heatmap` |
| 4 Stage contrasts | `plot_volcano` | `contrasts/volcano_p6-p10_vs_p4`, `volcano_p14_vs_p6-p10`, `volcano_adult_vs_p14` |
| 5 GO overview | `plot_go_matrix` | `go/go_matrix_top20` |
| 6 GO trajectories | `select_go_trajectories`, `plot_go_trajectories` | `go/trajectories_{shape}_{GO ID}` (one file per term) or `go/trajectories_{shape}` (one canvas per shape, with `same_figure`), `go/go_matrix_{down,up,transient,none}`, `go/go_matrix_trajectories` |
| 7 Oligodendrocytes | `plot_upset`, `plot_oligo_trajectories`, `plot_oligo_marker_genes` | `oligodendrocytes/upset_leading_edges`, `oligodendrocytes/marker_trajectories` |
| 8 Barrel cortex | `plot_barrel_trajectories` | `barrel/barrel_trajectories` |

## Concept figures

[`concept_visuals.py`](concept_visuals.py) (paired with `concept_visuals.ipynb`, same `jupytext --sync` rule) draws the figures that introduce the two questions of the talk. It follows the same conventions and saves to `results/final_results/figures/concept/`.

| Function | Files | What it shows |
| --- | --- | --- |
| `plot_concept_pca(structured_points(...))` | `concept/pca_structured` | The real PC1/PC2 scores rescaled to −1…1 per axis, with Gaussian `jitter`: one clear direction |
| `plot_concept_pca(unstructured_points(...))` | `concept/pca_unstructured` | Synthetic points spread over a jittered 4 × 3 grid with ages dealt at random: no main axis, and the age path zig-zags |
| `plot_concept_heatmap(row_order="shuffled", blur=25)` | `concept/heatmap_blurred` | The real heatmap z-scores with the genes in random order and smoothed along the genes |
| `plot_concept_heatmap(row_order="profile", blur=0)` | `concept/heatmap_sharp` | The real heatmap, genes in k-means profile order |
| `plot_concept_trajectory(shape=...)` | `concept/trajectory_{decreasing,increasing,transient}` | The first GO term `plot_go_trajectories` picks for each shape (leading-edge genes, z-scored VST age means, gene IQR band), smoothed with a smoothing spline |

- The PCA points are synthetic, so the axes carry no numbers. `variance=(a, b)` writes made-up percentages into the axis titles.
- `unstructured_points` redraws layouts (seeded) until the two mice of an age are `pair_distance` apart, the age centroids have no trend along either axis (`max_age_trend`), no direction holds more than `max_main_axis` of the variance, and the centroid path crosses itself at least `min_crossings` times.
- The trajectory terms are fixed in `TRAJECTORY_TERMS` (GO:0022613, GO:0048167, GO:0001525); `term=` picks another. `smoothing` (default 1) is the spline penalty on the age axis rescaled to 0–1, and 0 runs the curve through the age means. By default only the axis titles and the first and last age are shown; the labels of the real trajectories (all ages, y ticks, age means, zero line, axis break, dashed Adult segment, legend, term label, title) are options.
- Smoothing genes in random order averages the colours away, so `keep_intensity=True` (default) rescales the smoothed values to the spread of the unsmoothed matrix. The blurred heatmap's colours are then no longer the genes' z-scores. `contrast` multiplies the values afterwards (1 = unchanged).

## Choices worth knowing

- **GO ranking.** Terms are ranked by their smallest BH-adjusted p-value in the six age-vs-rest contrasts. `max_overlap` (default 0.8) drops a term whose genes overlap a higher-ranked term by more than this Jaccard index; `None` turns the filter off.
- **GO matrix colours.** Both modes use the blue–rust scale (rust = higher at that age, blue = lower). `color_by="padj"` (default) sets the colour strength by the BH-adjusted p, signed by the NES direction. p values below `padj_limit` (1e-10) all get the deepest colour. `color_by="nes"` sets it by the NES instead. The cells print the NES by default (`show_nes=True`, `show_padj=False`), and significant cells get an outline in `outline_color` (default: the significance red of the trajectory figures).
- **Genes in a GO trajectory.** By default (`genes="leading_edge"`) a trajectory averages the term's leading edge in its most significant age-vs-rest test. These are the core genes that produce the GSEA signal: the term's genes ranked before the point where the running enrichment score peaks. Because these genes were picked for being extreme at one age, part of the trend comes from the selection, so each panel states how many of the term's genes are used. `genes="all"` uses every expressed gene of the term, and `genes="age_associated"` only those with LRT adjusted p < 0.05. Large terms mix rising and falling genes, so their all-gene average is often nearly flat. With `show_other_genes=True` (default) a thinner, lighter line shows that all-gene average next to the plotted genes; the legend calls the two lines "leading-edge" and "all".
- **Trajectory shapes.** Each term's shape is classified from the same genes as are plotted: their z-scored VST expression, averaged per age. TRANSIENT is checked first. It needs a peak at P6–P14 that exceeds both P4 and Adult by at least `min_peak` (0.3). UP and DOWN then need a Spearman correlation with age of at least `min_rho` (0.8) or at most −0.8. Everything else is NONE, drawn in slate grey and titled "Unclassified". With leading-edge genes these are mostly dips with their lowest point at P10 (135 of 155 terms); with all genes they are mostly flat or weakly trending profiles. Only terms with adjusted p < 0.05 are candidates, and the `n_trajectories` most significant terms are returned for each shape.
- **Combined trajectory matrix.** With `combined_matrix=True` (default), `plot_go_trajectories` also draws one GO matrix of all the terms it picked, one block per shape, separated by rules and named on the right. `matrix_shape_order` sets the block order (default decreasing, unclassified, transient, increasing); shapes without terms are skipped, and plotted shapes missing from the order come last. `within_block="significance"` keeps the order of the trajectory figures, and `"best_age"` sorts each block from P4 to Adult. `matrix_options` passes every other setting to `plot_go_matrix`; significant cells are not outlined by default.
- **Y-axis of the trajectories.** `y_limits="profile"` (default) fits the axis to the mean, the band and the mice, and gene lines beyond it are cut off at the edge. `"genes"` also fits the gene lines, and a `(low, high)` tuple fixes the range. The oligodendrocyte and barrel figures take the same parameter. They draw no gene lines by default, so `"profile"` leaves them as they were.
- **Significance marks.** With `significance_marker=True`, an age is boxed when its age-vs-rest GSEA test has adjusted p < `significance_alpha`, whatever the direction.
- **Time axis.** Ages are spaced by their true day. Adult (P180) sits after a `//` break, and the P14 → Adult segment is dashed. `equal_spacing=True` spaces the ages evenly instead.
- **Volcanoes** show every tested gene. The three panels share their axis limits, so they can be compared directly.
- **Label placement** (volcano and PCA labels) uses a small built-in routine, so no extra package is needed.
- The marker sets of the barrel follow-up are listed in `codebase/analysis/presentation_gene_sets.csv`. Oligodendrocyte markers are plotted on log-normalized counts; GO and barrel sets on VST expression.
