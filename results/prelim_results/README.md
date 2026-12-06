# Preliminary results

These are the outputs of the initial analysis, produced by [`codebase/analysis/L4_analysis_orig.R`](../../codebase/analysis/L4_analysis_orig.R) from [`data/preprocessed/L4_txi_rsem.rds`](../../data/preprocessed/L4_txi_rsem.rds). Rerunning the script in the pinned `sysgenomics` environment reproduces them: the same significant genes and GO terms, with numerical differences only in the last digits. The rerun writes to the gitignored `reproduced/` folder.

All tests use the DESeq2 design `~ sex + age`. Before testing, we kept the genes with at least 10 counts in at least two samples, which left **16,893 genes**. The significance cutoff is a Benjamini–Hochberg FDR below 0.05.

## Tables (`analysis_outputs/`)

| File | Contents |
|---|---|
| `sample_metadata_used.csv` | The 12 samples (SRA run, age, sex, mouse ID) in the order used by the models. |
| `pca_scores.csv` | PC1 and PC2 scores per sample, from variance-stabilized expression of the 500 most variable genes. |
| `age_LRT.csv` | Likelihood-ratio test for any effect of age, with sex as the reduced model. **8,576** genes have FDR < 0.05. |
| `adult_vs_P4.csv` | Wald test of adult versus P4 (positive log₂ fold change = higher in adult). **7,867** genes have FDR < 0.05. |
| `GO_BP_GSEA_adult_vs_P4.csv` | GO Biological Process gene set enrichment analysis, ranked by the adult-vs-P4 Wald statistic. Positive NES = enriched toward adult. |

All gene tables have Ensembl gene IDs (GENCODE M25) and gene symbols, and they are sorted by adjusted p-value.

## Figures (`figures/`)

| File | Contents |
|---|---|
| `age_heatmap.jpeg` | Row z-scores of the 40 most significant age-associated genes (from the likelihood-ratio test) across the 12 samples. |
| `volcano_adult_vs_P4.jpeg` | Volcano plot of the adult-vs-P4 comparison. |
| `GO_BP_GSEA_adult_vs_P4.jpeg` | The 15 most significant GO Biological Process terms. Synaptic signalling and myelination terms are enriched toward adult; ribosome biogenesis and translation terms are enriched toward P4. |

The figures are image captures of the plots the script writes as PNG files.
