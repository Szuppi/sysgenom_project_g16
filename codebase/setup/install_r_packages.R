# Install the R packages at the versions used for the preliminary results
# (R 4.5.1, Bioconductor 3.21). Run once from the repo root, inside the
# activated sysgenomics environment:
#   Rscript codebase/setup/install_r_packages.R
# Packages come from the Bioconductor 3.21 repositories and a dated CRAN
# snapshot, which together hold every pinned version below.

if (getRversion() != "4.5.1") stop("R 4.5.1 is required: activate the sysgenomics environment.")

bioc <- "https://bioconductor.org/packages/3.21"
repos <- c(
  CRAN = "https://packagemanager.posit.co/cran/2026-11-27",
  BioCsoft = file.path(bioc, "bioc"),
  BioCann = file.path(bioc, "data/annotation"),
  BioCexp = file.path(bioc, "data/experiment")
)

pins <- c(
  "AnnotationDbi" = "1.70.0",
  "Biobase" = "2.68.0",
  "BiocGenerics" = "0.54.1",
  "BiocManager" = "1.30.27",
  "BiocParallel" = "1.42.2",
  "Biostrings" = "2.76.0",
  "DBI" = "1.3.0",
  "DESeq2" = "1.48.2",
  "DOSE" = "4.2.0",
  "DelayedArray" = "0.34.1",
  "GO.db" = "3.21.0",
  "GOSemSim" = "2.34.0",
  "GenomeInfoDb" = "1.44.3",
  "GenomeInfoDbData" = "1.2.14",
  "GenomicRanges" = "1.60.0",
  "IRanges" = "2.42.0",
  "KEGGREST" = "1.48.1",
  "Matrix" = "1.7-6",
  "MatrixGenerics" = "1.20.0",
  "R.methodsS3" = "1.8.2",
  "R.oo" = "1.27.1",
  "R.utils" = "2.13.0",
  "R6" = "2.6.1",
  "RColorBrewer" = "1.1-3",
  "RSQLite" = "3.53.3",
  "RUnit" = "0.4.33.1",
  "Rcpp" = "1.1.2",
  "S4Arrays" = "1.8.1",
  "S4Vectors" = "0.46.0",
  "S7" = "1.0.0",
  "SparseArray" = "1.8.1",
  "SummarizedExperiment" = "1.38.1",
  "UCSC.utils" = "1.4.0",
  "XVector" = "0.48.0",
  "abind" = "1.4-8",
  "ape" = "5.8-1",
  "aplot" = "0.3.2",
  "bit" = "4.6.0",
  "bit64" = "4.8.6",
  "blob" = "1.3.0",
  "cachem" = "1.1.0",
  "cli" = "3.6.6",
  "clusterProfiler" = "4.16.0",
  "codetools" = "0.2-20",
  "colorspace" = "2.1-4",
  "cowplot" = "1.2.0",
  "crayon" = "1.5.3",
  "data.table" = "1.18.6.1",
  "digest" = "0.6.39",
  "dplyr" = "1.2.1",
  "enrichplot" = "1.28.4",
  "farver" = "2.1.2",
  "fastmap" = "1.2.0",
  "fastmatch" = "1.1-8",
  "fgsea" = "1.34.2",
  "fs" = "2.1.0",
  "generics" = "0.1.4",
  "ggfun" = "0.2.2",
  "ggplot2" = "4.0.4",
  "ggplotify" = "0.1.4",
  "ggrepel" = "0.9.8",
  "ggtangle" = "0.1.5",
  "ggtree" = "3.16.3",
  "glue" = "1.8.1",
  "gridGraphics" = "0.5-1",
  "gson" = "0.2.2",
  "gtable" = "0.3.6",
  "httr" = "1.4.9",
  "igraph" = "2.3.4",
  "jsonlite" = "2.0.0",
  "labeling" = "0.4.3",
  "lattice" = "0.23-1",
  "lazyeval" = "0.2.3",
  "lifecycle" = "1.0.5",
  "locfit" = "1.5-9.12",
  "magrittr" = "2.0.5",
  "matrixStats" = "1.5.0",
  "memoise" = "2.0.1",
  "nlme" = "3.1-172",
  "org.Mm.eg.db" = "3.21.0",
  "otel" = "0.3.0",
  "patchwork" = "1.3.2",
  "pheatmap" = "1.0.13",
  "pillar" = "1.11.1",
  "pkgconfig" = "2.0.3",
  "plyr" = "1.8.9",
  "png" = "0.1-9",
  "purrr" = "1.2.2",
  "qvalue" = "2.40.0",
  "ragg" = "1.5.2",
  "reshape2" = "1.4.5",
  "rlang" = "1.3.0",
  "rstudioapi" = "0.19.0",
  "scales" = "1.4.0",
  "stringi" = "1.8.9",
  "stringr" = "1.6.0",
  "systemfonts" = "1.3.4",
  "textshaping" = "1.1.0",
  "tibble" = "3.3.1",
  "tidyr" = "1.3.2",
  "tidyselect" = "1.2.1",
  "tidytree" = "0.4.9",
  "treeio" = "1.32.0",
  "vctrs" = "0.7.3",
  "withr" = "3.0.3",
  "yulab.utils" = "0.2.7"
)

version_ok <- function(pkg) {
  tryCatch(packageVersion(pkg) == pins[[pkg]], error = function(e) FALSE)
}

todo <- names(pins)[!vapply(names(pins), version_ok, logical(1))]
if (length(todo)) {
  options(Ncpus = max(1L, parallel::detectCores() - 1L))
  install.packages(todo, repos = repos, dependencies = c("Depends", "Imports", "LinkingTo"))
}

bad <- names(pins)[!vapply(names(pins), version_ok, logical(1))]
if (length(bad)) {
  found <- vapply(bad, function(p) tryCatch(as.character(packageVersion(p)), error = function(e) "missing"), "")
  print(data.frame(package = bad, pinned = pins[bad], installed = found, row.names = NULL))
  stop(length(bad), " package(s) do not match their pinned version.")
}
message("All ", length(pins), " R packages match their pinned versions.")
