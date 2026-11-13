#!/usr/bin/env Rscript
# Creates hosting artifacts only; never changes the source example.
source("global.R")
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1] else "dist/CSMI-DAVis_example_liver_FOV001.zip"
if (file.exists(out)) stop("Destination exists. Choose a new archive filename.")
ds <- xs_load_condition_example()
stopifnot(ncol(ds$object) == sum(ds$provenance$cells), length(ds$images) >= 2L)
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
out <- file.path(normalizePath(dirname(out)), basename(out))
zip::zipr(out, "example", root = dirname(XS_EXAMPLE_DIR), mode = "mirror")
manifest <- list(file = basename(out), cells = ncol(ds$object),
  sha256 = digest::digest(file = out, algo = "sha256"), bytes = file.info(out)$size,
  assay = "CosMx", source = "Bruker public CosMx liver, FOV001 per tissue")
jsonlite::write_json(manifest, paste0(out, ".json"), pretty = TRUE, auto_unbox = TRUE)
message("Upload the ZIP to the CosmxFlow hosting location; copy its HTTPS URL and checksum into config/example_download.json.")
print(manifest)
