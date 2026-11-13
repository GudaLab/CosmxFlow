#!/usr/bin/env Rscript

options(repos = c(CRAN = "https://cloud.r-project.org"), timeout = 3600)

cran <- c(
  "shiny", "shinydashboard", "shinyjs", "shinyWidgets", "shinycssloaders",
  "DT", "ggplot2", "Matrix", "Seurat", "SeuratObject", "data.table",
  "magick", "tiff", "png", "jpeg", "sf", "arrow", "zip", "svglite",
  "ragg", "FNN", "igraph", "filelock", "ggnewscale", "later", "statmod",
  "jsonlite", "httr", "BiocManager", "plotly", "patchwork", "base64enc",
  "hdf5r", "R.utils", "RhpcBLASctl", "msigdbr", "callr", "curl", "xml2", "digest", "ggrepel"
)
missing <- cran[!vapply(cran, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing)

bioc <- c("clusterProfiler", "org.Hs.eg.db", "org.Mm.eg.db", "AnnotationDbi", "edgeR",
          "SingleR", "celldex")
missing_bioc <- bioc[!vapply(bioc, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_bioc)) BiocManager::install(missing_bioc, ask = FALSE, update = FALSE)

# Fetch both default SingleR references during setup. This one-time online step
# leaves the ExperimentHub resources in celldex's local cache for later offline
# browser sessions.
if (all(vapply(c("SingleR", "celldex"), requireNamespace, logical(1), quietly = TRUE))) {
  for (getter in c("MouseRNAseqData", "ImmGenData",
                   "HumanPrimaryCellAtlasData", "BlueprintEncodeData")) {
    tryCatch(get(getter, asNamespace("celldex"))(),
             error = function(e) warning("Could not pre-cache ", getter, ": ", conditionMessage(e)))
  }
}

all <- c(cran, bioc)
status <- data.frame(
  package = all,
  installed = vapply(all, requireNamespace, logical(1), quietly = TRUE),
  version = vapply(all, function(p) if (requireNamespace(p, quietly = TRUE))
    as.character(packageVersion(p)) else NA_character_, character(1))
)
print(status, row.names = FALSE)
if (!all(status$installed)) quit(status = 1)
if ("--with-monocle3" %in% commandArgs(trailingOnly = TRUE) &&
    !requireNamespace("monocle3", quietly = TRUE)) {
  if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
  remotes::install_github("cole-trapnell-lab/monocle3", upgrade = "never")
}
if (!requireNamespace("monocle3", quietly = TRUE))
  message("Monocle3 is optional; rerun this installer with --with-monocle3 for principal-graph trajectories.")

if ("--with-doublet-review" %in% commandArgs(trailingOnly=TRUE) &&
    !requireNamespace("scDblFinder",quietly=TRUE))
  BiocManager::install("scDblFinder",ask=FALSE,update=FALSE)

if ("--with-cellchat" %in% commandArgs(trailingOnly = TRUE)) {
  if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
  for (pkg in c("ggplotify", "ggalluvial")) if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
  if (!requireNamespace("CellChat", quietly = TRUE))
    remotes::install_github("jinworks/CellChat", upgrade = "never")
}
