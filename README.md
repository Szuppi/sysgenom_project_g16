# Developmental stages of mouse neocortical layer 4: a bulk RNA-seq analysis

This repository holds the code and results of group 16's project for the *Systems Genomics* course (HS26, ETH Zürich D-BSSE).

## Project

We reanalyze part of the data from Fertuzinhos et al. (2014), *Laminar and temporal expression dynamics of coding and noncoding RNAs in the mouse neocortex*, *Cell Reports* 6(5):938–950. Our assigned task is to compare **developmental stages of neocortical layer 4 (L4)**. The dataset has 12 L4 samples covering six ages (P4, P6, P8, P10, P14 and adult), with one female and one male mouse at each age.

We started from the raw sequencing reads, built our own gene-level count matrix and then tested how gene expression in L4 changes with age.

## Repository structure

```
.
├── codebase/
│   ├── preprocess/      # Download reads, build the reference index, align and quantify (SLURM scripts)
│   ├── analysis/        # Differential expression and gene set enrichment in R
│   ├── setup/           # Installs the pinned R packages
│   └── visualize/       # Plotting code for the final figures
├── data/
│   └── preprocessed/
│       ├── L4_txi_rsem.rds          # tximport object: gene-level counts, TPM and effective lengths (12 samples)
│       ├── L4_sample_metadata.csv   # SRA run, age, sex and mouse ID of each sample
│       └── L4_gene_annotation.csv   # Gene IDs and symbols from GENCODE M25
├── references/
│   ├── original_paper/       # Fertuzinhos et al. 2014 with supplement, and Supplementary Tables S1–S7
│   └── utilized_literature/  # Other publications we used
├── results/
│   ├── prelim_results/       # Outputs of the initial analysis
│   └── final_results/        # Figures and tables shown in the final presentation
├── environment.yml           # Conda environment (`sysgenomics`)
└── AGENTS.md                 # Instructions given to the AI agents we used
```

Only these preprocessed files are tracked under `data/`. The raw reads and intermediate files are too large for git and can be regenerated with the scripts in `codebase/preprocess/`.

## Workflow

1. **Download reads.** [`download_one.sh`](codebase/preprocess/download_one.sh) fetches the FASTQ files for one SRA run from ENA.
2. **Build the reference.** [`build_index.sh`](codebase/preprocess/build_index.sh) builds a STAR index and an RSEM reference from the GRCm38 genome with the GENCODE M25 annotation.
3. **Align and quantify.** [`run_sample.sh`](codebase/preprocess/run_sample.sh) aligns each sample to the transcriptome with STAR and quantifies expression with RSEM. It runs as a SLURM array, one task per sample.
4. **Import to R.** The RSEM gene results were combined with tximport into [`L4_txi_rsem.rds`](data/preprocessed/L4_txi_rsem.rds). [`build_gene_annotation.sh`](codebase/preprocess/build_gene_annotation.sh) extracts the matching gene symbols from GENCODE M25.
5. **Preliminary analysis.** [`L4_analysis_orig.R`](codebase/analysis/L4_analysis_orig.R), run from the repo root, fits DESeq2 models with the design `~ sex + age`:
   - PCA on variance-stabilized expression of the 500 most variable genes
   - a likelihood-ratio test for any effect of age, with sex as the reduced model
   - a Wald test comparing adult with P4
   - GO Biological Process gene set enrichment analysis (clusterProfiler) ranked by the adult-vs-P4 Wald statistic
6. **Final analysis.** [`L4_analysis.R`](codebase/analysis/L4_analysis.R) fits the same models and adds:
   - sample clustering on sex-adjusted expression of the age-associated genes
   - Wald contrasts between developmental stages (P6–P10 vs P4, P14 vs P6–P10, adult vs P14)
   - GO Biological Process enrichment (fgsea) for each age against the others and for each pair of adjacent ages
   - the expression matrices and GO term memberships needed to plot gene set trajectories, including the literature gene sets listed in [`presentation_gene_sets.csv`](codebase/analysis/presentation_gene_sets.csv)

   It writes its tables to `results/final_results/plot_data/`.
7. **Plot.** [`presentation_plots.py`](codebase/visualize/presentation_plots.py), or its paired notebook, computes the gene set trajectories and draws the final figures from those tables. It saves them as PNG and SVG into `results/final_results/figures/`.

## Environment

The code runs in the `sysgenomics` conda environment, which also pins the Python plotting packages. The R packages are pinned to the versions used for the preliminary results (R 4.5.1, Bioconductor 3.21). Bioconda has no Bioconductor 3.21 builds, so a script installs them after the environment is created:

```bash
conda env create -f environment.yml
conda activate sysgenomics
Rscript codebase/setup/install_r_packages.R
```

## Disclaimer

We used AI agents and LLMs to help with coding, cross-referencing the literature and structuring this repository. The guidelines these tools had to follow are in [`AGENTS.md`](AGENTS.md). The prompts we used are available on request.

We take full responsibility for the results and code in this repository.
