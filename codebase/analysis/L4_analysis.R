# Mouse neocortex L4 RNA-seq analysis
# Run from the directory containing the handover files.
# In RStudio: source("L4_analysis.R")
# Optional: set run_gsea or run_heatmap to FALSE to skip those sections.

input_dir <- "."
output_dir <- "L4_results"
run_gsea <- TRUE
run_heatmap <- TRUE
fdr <- 0.05

# Install packages once, if needed:
# install.packages(c("BiocManager", "ggplot2", "pheatmap"))
# BiocManager::install(c("DESeq2", "clusterProfiler", "org.Mm.eg.db"))

packages <- c("DESeq2", "ggplot2",
              if (run_heatmap) "pheatmap",
              if (run_gsea) c("clusterProfiler", "org.Mm.eg.db", "AnnotationDbi"))
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install these R packages first: ", paste(missing, collapse = ", "))
library(DESeq2)
library(ggplot2)

# 3-2. Import the tximport object and match metadata by sample ID.
txi <- readRDS(file.path(input_dir, "L4_txi_rsem.rds"))
meta <- read.csv(file.path(input_dir, "L4_sample_metadata.csv"), check.names = FALSE)
names(meta) <- tolower(trimws(names(meta)))

sample_ids <- colnames(txi$counts)
if (is.null(sample_ids) || anyDuplicated(sample_ids) || anyNA(sample_ids)) {
  stop("Expected unique sample IDs in colnames(txi$counts).")
}

# Identify the metadata column that contains all count-matrix sample IDs.
id_columns <- vapply(meta, function(x) {
  ids <- trimws(as.character(x))
  length(ids) == length(sample_ids) && !anyDuplicated(ids) && setequal(ids, sample_ids)
}, logical(1))
if (!any(id_columns)) {
  stop("No metadata column matches the tximport sample IDs. Check colnames(txi$counts) and the CSV.")
}
if (!all(c("age", "sex") %in% names(meta))) {
  stop("Rename the metadata age and sex columns to 'age' and 'sex'.")
}
ids <- trimws(as.character(meta[[which(id_columns)[1]]]))
meta <- meta[match(sample_ids, ids), , drop = FALSE]
rownames(meta) <- sample_ids

ages <- c("P4", "P6", "P8", "P10", "P14", "Adult")
age <- toupper(trimws(meta$age))
age[age %in% c("ADULT", "P180", "180")] <- "Adult"
age[age %in% c("4", "6", "8", "10", "14")] <-
  paste0("P", age[age %in% c("4", "6", "8", "10", "14")])
sex <- tolower(trimws(meta$sex))
sex[sex %in% "f"] <- "female"
sex[sex %in% "m"] <- "male"
meta$age <- factor(age, levels = ages)
meta$sex <- factor(sex, levels = c("female", "male"))
if (anyNA(meta$age) || anyNA(meta$sex) || any(table(meta$age, meta$sex) != 1L)) {
  stop("Expected one female and one male at each of P4, P6, P8, P10, P14, Adult.")
}

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
write.csv(meta, file.path(output_dir, "sample_metadata_used.csv"))

# Annotation adds readable gene symbols when the handover CSV is present.
stable_id <- function(x) sub("\\.[0-9]+$", "", x)
annotation_path <- file.path(input_dir, "L4_gene_annotation.csv")
annotation <- if (file.exists(annotation_path)) read.csv(annotation_path) else NULL
if (!is.null(annotation)) names(annotation) <- tolower(names(annotation))
id_col <- intersect(c("gene_id", "ensembl_gene_id", "ensembl_id", "geneid"), names(annotation))
symbol_col <- intersect(c("gene_name", "gene_symbol", "symbol"), names(annotation))

as_table <- function(result) {
  tab <- as.data.frame(result)
  tab <- data.frame(gene_id = rownames(tab), tab, row.names = NULL)
  if (length(id_col) && length(symbol_col)) {
    index <- match(tab$gene_id, annotation[[id_col[1]]])
    missing <- is.na(index)
    stable_ann <- stable_id(annotation[[id_col[1]]])
    unique_ann <- !duplicated(stable_ann) & !duplicated(stable_ann, fromLast = TRUE)
    index[missing] <- which(unique_ann)[match(stable_id(tab$gene_id[missing]), stable_ann[unique_ann])]
    tab$symbol <- annotation[[symbol_col[1]]][index]
  }
  tab[order(tab$padj, tab$pvalue, na.last = TRUE), ]
}

dds <- DESeqDataSetFromTximport(txi, colData = meta, design = ~ sex + age)
# Keep genes with at least 10 counts in at least two samples.
dds <- dds[rowSums(counts(dds) >= 10) >= 2, ]

# 3-3. PCA on variance-stabilized expression (500 most variable genes).
# blind = FALSE uses the design to estimate the dispersion trend.
# The transformed matrix still contains both age and sex variation.
vsd <- varianceStabilizingTransformation(dds, blind = FALSE)
pca <- plotPCA(vsd, intgroup = c("age", "sex"), returnData = TRUE)
pct <- round(100 * attr(pca, "percentVar"), 1)
write.csv(pca, file.path(output_dir, "pca_scores.csv"), row.names = FALSE)
pca_plot <- ggplot(pca, aes(PC1, PC2, color = age, shape = sex)) +
  geom_point(size = 3.5) +
  labs(title = "Mouse neocortex L4", x = paste0("PC1 (", pct[1], "%)"),
       y = paste0("PC2 (", pct[2], "%)")) +
  theme_classic()
ggsave(file.path(output_dir, "pca.png"), pca_plot, width = 7, height = 5, dpi = 300)

# 3-4a. Overall age effect, controlling for sex.
# The LRT p-value tests all age terms together. Drop the single
# coefficient shown by default because it is not an overall effect size.
age_fit <- DESeq(dds, test = "LRT", reduced = ~ sex)
age_results <- as_table(results(age_fit, alpha = fdr))
age_results$log2FoldChange <- NULL
age_results$lfcSE <- NULL
write.csv(age_results, file.path(output_dir, "age_LRT.csv"), row.names = FALSE)

# 3-4b. Adult vs P4, using a separate Wald fit for this specific contrast.
wald_fit <- DESeq(dds, test = "Wald")
adult_results <- as_table(results(wald_fit, contrast = c("age", "Adult", "P4"), alpha = fdr))
write.csv(adult_results, file.path(output_dir, "adult_vs_P4.csv"), row.names = FALSE)
volcano <- subset(adult_results, is.finite(log2FoldChange) & is.finite(padj))
volcano$significant <- volcano$padj < fdr
volcano_plot <- ggplot(volcano, aes(log2FoldChange, -log10(pmax(padj, .Machine$double.xmin)),
                                   color = significant)) +
  geom_point(alpha = 0.5, size = 1.25) +
  geom_hline(yintercept = -log10(fdr), linetype = "dashed") +
  scale_color_manual(values = c("FALSE" = "grey65", "TRUE" = "#237b83")) +
  labs(title = "Adult vs P4", x = "log2 fold change (Adult / P4)",
       y = "-log10 adjusted p-value", color = "FDR < 0.05") +
  theme_classic()
ggsave(file.path(output_dir, "volcano_adult_vs_P4.png"), volcano_plot,
       width = 7, height = 5, dpi = 300)

# 3-5. Optional heatmap of up to 40 significant age-associated genes.
if (run_heatmap) {
  top <- head(subset(age_results, is.finite(padj) & padj < fdr), 40)
  if (nrow(top) >= 2) {
    sample_order <- order(meta$age, meta$sex)
    mat <- assay(vsd)[top$gene_id, sample_order, drop = FALSE]
    labels <- top$gene_id
    if ("symbol" %in% names(top)) {
      has_symbol <- !is.na(top$symbol) & nzchar(top$symbol)
      labels[has_symbol] <- top$symbol[has_symbol]
    }
    pheatmap::pheatmap(
      mat, scale = "row", cluster_cols = FALSE,
      annotation_col = meta[sample_order, c("age", "sex"), drop = FALSE],
      labels_row = labels, main = "Age-associated genes (row z-scores)",
      filename = file.path(output_dir, "age_heatmap.png"), width = 9, height = 10
    )
  } else {
    message("Heatmap skipped: fewer than two age-associated genes passed the FDR threshold.")
  }
}

# 3-6. GO Biological Process GSEA using signed Adult-vs-P4 Wald statistics.
# Include genes with valid tests even if independent filtering set padj to NA.
if (run_gsea) {
  ranked <- subset(adult_results, is.finite(stat) & is.finite(pvalue))
  ranked$ensembl <- stable_id(ranked$gene_id)
  org_db <- org.Mm.eg.db::org.Mm.eg.db
  valid_keys <- AnnotationDbi::keys(org_db, keytype = "ENSEMBL")
  ranked <- ranked[ranked$ensembl %in% valid_keys, ]
  ranked <- ranked[order(-abs(ranked$stat), ranked$gene_id), ]
  ranked <- ranked[!duplicated(ranked$ensembl), ]
  ranks <- sort(setNames(ranked$stat, ranked$ensembl), decreasing = TRUE)
  message("Genes available for GO GSEA: ", length(ranks))
  if (length(ranks) < 10L) stop("Too few mouse Ensembl IDs mapped for GSEA.")

  set.seed(42)
  go <- clusterProfiler::gseGO(
    geneList = ranks, OrgDb = org_db, keyType = "ENSEMBL", ont = "BP",
    minGSSize = 15, maxGSSize = 500, pvalueCutoff = 1,
    pAdjustMethod = "BH", verbose = FALSE
  )
  go_table <- as.data.frame(go)
  write.csv(go_table, file.path(output_dir, "GO_BP_GSEA_adult_vs_P4.csv"), row.names = FALSE)
  go_hits <- go_table
  if (nrow(go_table)) {
    go_hits <- head(subset(go_table, is.finite(p.adjust) & p.adjust < fdr), 15)
  }
  if (nrow(go_hits)) {
    go_hits$term <- paste0(go_hits$Description, " (", go_hits$ID, ")")
    go_plot <- ggplot(go_hits, aes(NES, reorder(term, NES), color = NES > 0)) +
      geom_vline(xintercept = 0, color = "grey65") +
      geom_point(size = 3) +
      scale_color_manual(values = c("FALSE" = "#b66436", "TRUE" = "#237b83"),
                         labels = c("P4", "Adult")) +
      labs(title = "GO Biological Process enrichment", x = "Normalized enrichment score",
           y = NULL, color = "Enriched toward") +
      theme_classic()
    ggsave(file.path(output_dir, "GO_BP_GSEA_adult_vs_P4.png"), go_plot,
           width = 11, height = 6, dpi = 300)
  } else {
    message("No GO Biological Process terms passed the FDR threshold.")
  }
}

capture.output(sessionInfo(), file = file.path(output_dir, "sessionInfo.txt"))
message("Age LRT genes at FDR < ", fdr, ": ", sum(age_results$padj < fdr, na.rm = TRUE))
message("Adult vs P4 genes at FDR < ", fdr, ": ", sum(adult_results$padj < fdr, na.rm = TRUE))
message("Results written to ", normalizePath(output_dir))
