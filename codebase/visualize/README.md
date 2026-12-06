# Reproduce the presentation figures

From the repository root, in the `sysgenomics` environment with the R packages installed:

```bash
Rscript codebase/analysis/L4_analysis.R
python codebase/visualize/presentation_plots.py
```

R fits the models and writes the tables to `results/final_results/plot_data` (gitignored, about 6 minutes). Python reads those tables and saves the figures under `results/final_results/figures`. The Python packages, including Jupytext and the notebook kernel, are pinned in `environment.yml`.

Instead of the script, you can run `presentation_plots.ipynb` with the `sysgenomics` kernel. It displays each saved figure. It finds the repository root from its own folder, but it stops with an error until the R tables exist.

Edit `presentation_plots.py` and regenerate its paired notebook with:

```bash
jupytext --to ipynb codebase/visualize/presentation_plots.py
```

The GO overview ranks terms by their smallest BH-adjusted p-value in the six age-vs-rest contrasts. On the three following figures, the left panel repeats that ranking and the right panel displays selected mouse-level expression trajectories. The barrel follow-up uses published marker sets listed in `codebase/analysis/presentation_gene_sets.csv`.
