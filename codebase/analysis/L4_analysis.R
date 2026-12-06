# Mouse neocortex L4 RNA-seq analysis
# Run from the repo root: Rscript codebase/analysis/L4_analysis.R
# Plotting inputs are read by codebase/visualize/presentation_plots.py.

input_dir <- "data/preprocessed"
output_dir <- "results/final_results/plot_data"
run_gsea <- TRUE
fdr <- 0.05

# Packages: install them once with codebase/setup/install_r_packages.R

packages <- c("DESeq2",
              if (run_gsea) c("fgsea", "org.Mm.eg.db", "GO.db", "AnnotationDbi"))
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install these R packages first: ", paste(missing, collapse = ", "))
library(DESeq2)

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
write.csv(data.frame(component = c("PC1", "PC2"), percent = pct),
          file.path(output_dir, "pca_variance.csv"), row.names = FALSE)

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

# 3-5. Sample clustering and the expression heatmap for the age-LRT genes.
age_genes <- subset(age_results, is.finite(padj) & padj < fdr)$gene_id
expression <- assay(vsd)
design_matrix <- model.matrix(~ sex + age, meta)
sex_effect <- qr.coef(qr(design_matrix), t(expression))["sexmale", ]
sex_indicator <- design_matrix[, "sexmale"]
adjusted <- expression - outer(sex_effect, sex_indicator - mean(sex_indicator))
sample_tree <- hclust(dist(t(adjusted[age_genes, ])), method = "average")

# Export hclust's merges using zero-based node IDs for SciPy. Orient each
# branch toward the earlier sample where the tree permits it.
sample_rank <- rank(2 * as.integer(meta$age) + as.integer(meta$sex))
n_samples <- nrow(meta)
node_size <- rep(1L, 2 * n_samples - 1L)
first_sample <- c(sample_rank, rep(NA, n_samples - 1L))
linkage <- data.frame(left = integer(n_samples - 1L),
                      right = integer(n_samples - 1L), height = sample_tree$height,
                      size = integer(n_samples - 1L))
for (i in seq_len(nrow(linkage))) {
  children <- sample_tree$merge[i, ]
  children <- ifelse(children < 0, -children, n_samples + children)
  children <- children[order(first_sample[children])]
  node <- n_samples + i
  first_sample[node] <- min(first_sample[children])
  node_size[node] <- sum(node_size[children])
  linkage[i, c("left", "right", "size")] <- c(children - 1L, node_size[node])
}
write.csv(linkage, file.path(output_dir, "sample_linkage.csv"), row.names = FALSE)
write.csv(data.frame(sample = rownames(meta), cluster = cutree(sample_tree, k = 4)),
          file.path(output_dir, "sample_clusters.csv"), row.names = FALSE)

# Ordering genes by the three mean expression profiles makes the same full
# heatmap readable next to all three volcanoes.
age_expression <- adjusted[age_genes, ]
age_means <- sapply(ages, function(day) rowMeans(age_expression[, meta$age == day, drop = FALSE]))
set.seed(786)
profiles <- kmeans(t(scale(t(age_means))), centers = 3, nstart = 50, iter.max = 100)
profile_order <- order(profiles$centers[, "Adult"] - profiles$centers[, "P4"])
row_order <- order(match(profiles$cluster, profile_order))
heatmap <- t(scale(t(age_expression)))[row_order, ]
write.csv(heatmap, file.path(output_dir, "age_heatmap.csv"))

# 3-6. Use the single six-level Wald fit for all stage contrasts.
age_coefficients <- matrix(0, length(ages), length(resultsNames(wald_fit)),
                           dimnames = list(ages, resultsNames(wald_fit)))
for (day in ages[-1]) age_coefficients[day, paste0("age_", day, "_vs_P4")] <- 1
middle <- colMeans(age_coefficients[c("P6", "P8", "P10"), ])
stage_contrasts <- list(
  "Middle vs P4" = middle - age_coefficients["P4", ],
  "P14 vs Middle" = age_coefficients["P14", ] - middle,
  "Adult vs P14" = age_coefficients["Adult", ] - age_coefficients["P14", ]
)
wald_table <- function(contrast) as_table(results(wald_fit, contrast = contrast, alpha = fdr))
stage_results <- lapply(names(stage_contrasts), function(label) {
  data.frame(contrast = label, wald_table(stage_contrasts[[label]]))
})
write.csv(do.call(rbind, stage_results), file.path(output_dir, "wald_stage_contrasts.csv"),
          row.names = FALSE)

# 3-7. Ranked GO BP GSEA. Use the same annotations, ranks, set sizes and
# fgsea backend as Ece's gseGO call. Retain leading-edge genes for the UpSet.
if (run_gsea) {
  org_db <- org.Mm.eg.db::org.Mm.eg.db
  valid_keys <- AnnotationDbi::keys(org_db, keytype = "ENSEMBL")
  go_ontology <- AnnotationDbi::Ontology(GO.db::GOTERM)
  bp_ids <- names(go_ontology)[go_ontology == "BP"]
  go_genes <- suppressMessages(AnnotationDbi::mapIds(
    org_db, keys = bp_ids, keytype = "GOALL", column = "ENSEMBL", multiVals = "list"
  ))
  go_genes <- lapply(go_genes, function(genes) unique(genes[!is.na(genes)]))
  go_genes <- go_genes[sort(names(go_genes))]
  go_names <- AnnotationDbi::Term(GO.db::GOTERM)

  run_go <- function(wald_results, epsilon) {
    ranked <- subset(wald_results, is.finite(stat) & is.finite(pvalue))
    ranked$ensembl <- stable_id(ranked$gene_id)
    ranked <- ranked[ranked$ensembl %in% valid_keys, ]
    ranked <- ranked[order(-abs(ranked$stat), ranked$gene_id), ]
    ranked <- ranked[!duplicated(ranked$ensembl), ]
    ranks <- sort(setNames(ranked$stat, ranked$ensembl), decreasing = TRUE)
    set.seed(42)
    go <- as.data.frame(fgsea::fgseaMultilevel(
      pathways = go_genes, stats = ranks, minSize = 15, maxSize = 500,
      eps = epsilon, gseaParam = 1, BPPARAM = BiocParallel::SerialParam()
    ))
    data.frame(ID = go$pathway, Description = unname(go_names[go$pathway]),
               setSize = go$size, enrichmentScore = go$ES, NES = go$NES,
               pvalue = go$pval, p.adjust = go$padj,
               core_enrichment = vapply(go$leadingEdge, paste, "", collapse = "/"))
  }

  endpoint_go <- run_go(adult_results, epsilon = 1e-10)
  endpoint_go <- endpoint_go[order(endpoint_go$p.adjust, -abs(endpoint_go$NES)), ]
  write.csv(endpoint_go, file.path(output_dir, "GO_BP_GSEA_adult_vs_P4.csv"), row.names = FALSE)

  # Count exact intersections of the four endpoint leading-edge lists.
  oligo_terms <- c("GO:0008366", "GO:0042552", "GO:0022010", "GO:0048709")
  oligo_go <- endpoint_go[match(oligo_terms, endpoint_go$ID), ]
  leading_edge <- strsplit(oligo_go$core_enrichment, "/", fixed = TRUE)
  all_members <- sort(unique(unlist(leading_edge)))
  membership <- sapply(leading_edge, function(genes) as.integer(all_members %in% genes))
  colnames(membership) <- oligo_go$Description
  intersections <- aggregate(list(genes = rep(1L, nrow(membership))),
                             by = as.data.frame(membership), FUN = sum)
  intersections <- intersections[order(-intersections$genes), ]
  write.csv(intersections, file.path(output_dir, "oligo_leading_edge_intersections.csv"),
            row.names = FALSE)

  # Use eps = 0 for the presentation matrix so the most significant terms
  # can be ordered even when their p-values fall below Ece's default floor.
  age_labels <- paste(ages, "vs rest")
  age_vs_rest <- lapply(ages, function(day) {
    age_coefficients[day, ] - colMeans(age_coefficients[setdiff(ages, day), ])
  })
  adjacent_labels <- paste(ages[-1], "vs", ages[-length(ages)])
  adjacent <- lapply(seq_along(adjacent_labels), function(i) {
    c("age", ages[i + 1L], ages[i])
  })
  go_contrasts <- setNames(c(age_vs_rest, adjacent), c(age_labels, adjacent_labels))
  go_results <- lapply(names(go_contrasts), function(label) {
    message("GO Biological Process GSEA: ", label)
    data.frame(contrast = label, run_go(wald_table(go_contrasts[[label]]), epsilon = 0))
  })
  go_table <- do.call(rbind, go_results)
  write.csv(go_table, file.path(output_dir, "GO_BP_GSEA_across_ages.csv"), row.names = FALSE)

  # Rank once using the six age-vs-rest contrasts. The adjacent panel reuses
  # these rows. Resolve exact significance ties by |NES| and then GO ID.
  top <- subset(go_table, contrast %in% age_labels & is.finite(p.adjust) & p.adjust < fdr)
  top <- top[order(top$p.adjust, top$pvalue, -abs(top$NES), top$ID), ]
  top <- head(top[!duplicated(top$ID), ], 20)
  write.csv(top[, c("ID", "Description", "contrast", "NES", "p.adjust")],
            file.path(output_dir, "GO_BP_top20.csv"), row.names = FALSE)

  # Expression profiles are a descriptive display. Use one score per
  # mouse, averaging the across-mouse gene z-scores for all matched genes.
  rownames(expression) <- stable_id(rownames(expression))
  stopifnot(!anyDuplicated(rownames(expression)))
  score_set <- function(genes, term, panel, values = expression) {
    members <- intersect(unique(genes), rownames(values))
    if (!length(members)) stop("No matched expression genes for ", term)
    gene_expression <- values[members, , drop = FALSE]
    varies <- apply(gene_expression, 1, sd) > 0
    z_scores <- t(scale(t(gene_expression[varies, , drop = FALSE])))
    data.frame(panel = panel, term = term, genes = nrow(z_scores),
               sample = colnames(values), score = colMeans(z_scores))
  }
  go_scores <- lapply(top$ID, function(term) {
    score_set(intersect(go_genes[[term]], valid_keys), term, "GO")
  })
  markers <- read.csv("codebase/analysis/presentation_gene_sets.csv")
  marker_sets <- unique(markers[, c("panel", "term")])
  # Retain the normalization of the original oligodendrocyte marker panel.
  log_counts <- log2(counts(wald_fit, normalized = TRUE) + 1)
  rownames(log_counts) <- stable_id(rownames(log_counts))
  marker_scores <- lapply(seq_len(nrow(marker_sets)), function(i) {
    entry <- marker_sets[i, ]
    selected <- subset(markers, panel == entry$panel & term == entry$term)
    values <- if (entry$panel == "Oligodendrocyte") log_counts else expression
    score_set(selected$ensembl, entry$term, entry$panel, values)
  })
  scores <- do.call(rbind, c(go_scores, marker_scores))
  write.csv(scores, file.path(output_dir, "expression_trajectories.csv"), row.names = FALSE)
}

capture.output(sessionInfo(), file = file.path(output_dir, "sessionInfo.txt"))
message("Age LRT genes at FDR < ", fdr, ": ", sum(age_results$padj < fdr, na.rm = TRUE))
message("Adult vs P4 genes at FDR < ", fdr, ": ", sum(adult_results$padj < fdr, na.rm = TRUE))
message("Results written to ", normalizePath(output_dir))
