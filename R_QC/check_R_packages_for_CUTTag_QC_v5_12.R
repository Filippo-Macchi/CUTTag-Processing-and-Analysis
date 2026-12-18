#!/usr/bin/env Rscript

required_basic <- c("ggplot2", "pheatmap")
optional_bioc <- c("GenomicRanges", "IRanges", "S4Vectors", "chromVAR", "SummarizedExperiment")

check_pkgs <- function(pkgs) {
  data.frame(
    package = pkgs,
    installed = vapply(pkgs, requireNamespace, logical(1), quietly = TRUE),
    stringsAsFactors = FALSE
  )
}

cat("R executable:\n")
cat(file.path(R.home("bin"), "R"), "\n\n")
cat("Rscript executable:\n")
cat(file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript"), "\n\n")
cat("R version:\n")
cat(R.version.string, "\n\n")
cat("Library paths:\n")
cat(paste(.libPaths(), collapse = "\n"), "\n\n")

basic_status <- check_pkgs(required_basic)
bioc_status <- check_pkgs(optional_bioc)

cat("Basic packages needed for CUTTag_QC_local_full_v5_12.R:\n")
print(basic_status, row.names = FALSE)
cat("\n")

cat("Optional Bioconductor packages needed for DO_FRIP=TRUE and peak-overlap plots:\n")
print(bioc_status, row.names = FALSE)
cat("\n")

missing_basic <- basic_status$package[!basic_status$installed]
missing_bioc <- bioc_status$package[!bioc_status$installed]

if (length(missing_basic) == 0) {
  cat("OK: basic QC plots should run.\n")
} else {
  cat("Missing basic packages:\n")
  cat(paste(missing_basic, collapse = ", "), "\n\n")
  cat("Suggested install command:\n")
  cat("install.packages(c(\"", paste(missing_basic, collapse = "\", \""), "\"), repos = \"https://cloud.r-project.org\")\n", sep = "")
}

if (length(missing_bioc) == 0) {
  cat("\nOK: FRiP/chromVAR and peak-overlap dependencies appear to be installed.\n")
} else {
  cat("\nMissing optional Bioconductor packages:\n")
  cat(paste(missing_bioc, collapse = ", "), "\n\n")
  cat("Suggested optional install command:\n")
  cat("if (!requireNamespace(\"BiocManager\", quietly = TRUE)) install.packages(\"BiocManager\", repos = \"https://cloud.r-project.org\")\n")
  cat("BiocManager::install(c(\"", paste(missing_bioc, collapse = "\", \""), "\"))\n", sep = "")
}
