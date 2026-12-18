# RStudio launcher for the shared CUT&Tag local QC report (v5.12)
# Runs on mouse, zebrafish, or octopus QC bundles without editing species paths.
#
# Example RStudio layout (not mandatory):
#   Your_RStudio_Project/
#     Input_Data/cuttag_qc_bundle/
#       sample_metadata.tsv
#       kmetstat_barcodes.tsv             # optional; enriches spike-in QC plots
#       analysis_<cohort>/                # actual folder name can be anything
#         <sample_id>/...
#         qc/...
#     Results/QC_report/
#
# Open the .Rproj, then Source this script in RStudio.
# If discovery is ambiguous, set the two optional overrides below.

# ----------------------- SETTINGS ------------------------------------------
# Leave blank for automatic detection. These may be full or relative paths.
INPUT_ROOT_OVERRIDE <- ""             # folder with sample_metadata.tsv
ANALYSIS_ROOT_OVERRIDE <- ""          # folder with sample folders and qc/
OUT_DIR_OVERRIDE <- ""                # default: Results/QC_report in RStudio project

BASE_SIZE <- 16
ROW_HEIGHT <- 0.48
PEAK_SETS <- "auto"
# Requires locally downloaded BAMs and chromVAR/GenomicRanges dependencies.
DO_FRIP <- TRUE
FRIP_PEAK_SETS <- "auto"
DO_PEAK_OVERLAP <- TRUE
CAP_KMET_HEATMAP <- TRUE
MAX_WIDTHS_PER_PEAKSET_SAMPLE <- 50000
# ---------------------------------------------------------------------------

PROJECT_ROOT <- normalizePath(getwd(), mustWork = TRUE)

resolve_from_project <- function(path) {
  if (!nzchar(path)) return("")
  if (grepl("^(~|/|[A-Za-z]:)", path)) return(path.expand(path))
  file.path(PROJECT_ROOT, path)
}

input_candidates <- c(
  file.path(PROJECT_ROOT, "Input_Data", "cuttag_qc_bundle"),
  file.path(PROJECT_ROOT, "cuttag_qc_bundle"),
  PROJECT_ROOT
)
input_candidates <- unique(input_candidates[file.exists(file.path(input_candidates, "sample_metadata.tsv"))])
INPUT_ROOT <- if (nzchar(INPUT_ROOT_OVERRIDE)) {
  normalizePath(resolve_from_project(INPUT_ROOT_OVERRIDE), mustWork = TRUE)
} else if (length(input_candidates)) {
  normalizePath(input_candidates[[1]], mustWork = TRUE)
} else {
  stop("Cannot locate sample_metadata.tsv. Set INPUT_ROOT_OVERRIDE to your extracted QC bundle directory.", call. = FALSE)
}

ANALYSIS_ROOT <- if (nzchar(ANALYSIS_ROOT_OVERRIDE)) {
  normalizePath(resolve_from_project(ANALYSIS_ROOT_OVERRIDE), mustWork = TRUE)
} else {
  ""  # The main script validates/detects exactly one analysis folder.
}

METADATA_FILE <- file.path(INPUT_ROOT, "sample_metadata.tsv")
BARCODES_FILE <- file.path(INPUT_ROOT, "kmetstat_barcodes.tsv")
OUT_DIR <- if (nzchar(OUT_DIR_OVERRIDE)) {
  resolve_from_project(OUT_DIR_OVERRIDE)
} else {
  file.path(PROJECT_ROOT, "Results", "QC_report")
}

# Find the shared core beside this launcher (Source), with project-root fallbacks.
this_source <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
source_dir <- if (!is.null(this_source) && nzchar(this_source)) {
  dirname(normalizePath(this_source, mustWork = TRUE))
} else {
  NA_character_
}
script_candidates <- c(
  if (!is.na(source_dir)) file.path(source_dir, "CUTTag_QC_local_full_v5_12.R"),
  file.path(PROJECT_ROOT, "R_QC", "CUTTag_QC_local_full_v5_12.R"),
  file.path(PROJECT_ROOT, "CUTTag_QC_local_full_v5_12.R"),
  file.path(INPUT_ROOT, "CUTTag_QC_local_full_v5_12.R")
)
script_hits <- script_candidates[file.exists(script_candidates)]
if (!length(script_hits)) {
  stop("Cannot find CUTTag_QC_local_full_v5_12.R. Keep the shared core next to the RStudio launcher, or place R_QC/ in your RStudio project.", call. = FALSE)
}
SCRIPT <- normalizePath(script_hits[[1]], mustWork = TRUE)
if (!file.exists(METADATA_FILE)) stop("Missing metadata: ", METADATA_FILE, call. = FALSE)
if (!file.exists(BARCODES_FILE)) {
  message("Optional barcode TSV not found; some K-MetStat specificity comparisons may be unavailable: ", BARCODES_FILE)
}
if (nzchar(ANALYSIS_ROOT) && !dir.exists(ANALYSIS_ROOT)) stop("Missing analysis folder: ", ANALYSIS_ROOT, call. = FALSE)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
if (!file.exists(rscript)) stop("Cannot locate Rscript: ", rscript, call. = FALSE)

args <- c(
  SCRIPT,
  "--input-root", INPUT_ROOT,
  "--metadata", METADATA_FILE,
  "--barcodes", BARCODES_FILE,
  "--out-dir", OUT_DIR,
  "--base-size", as.character(BASE_SIZE),
  "--row-height", as.character(ROW_HEIGHT),
  "--peak-sets", PEAK_SETS,
  "--do-frip", if (DO_FRIP) "TRUE" else "FALSE",
  "--frip-peak-sets", FRIP_PEAK_SETS,
  "--do-peak-overlap", if (DO_PEAK_OVERLAP) "TRUE" else "FALSE",
  "--cap-kmet-heatmap", if (CAP_KMET_HEATMAP) "TRUE" else "FALSE",
  "--max-widths-per-peakset-sample", as.character(MAX_WIDTHS_PER_PEAKSET_SAMPLE)
)
if (nzchar(ANALYSIS_ROOT)) args <- c(args, "--analysis-root", ANALYSIS_ROOT)

quote_for_shell <- function(x) {
  if (.Platform$OS.type == "windows") shQuote(x, type = "cmd") else shQuote(x)
}
safe_args <- vapply(args, quote_for_shell, character(1))
message("RStudio project root: ", PROJECT_ROOT)
message("Input bundle:         ", INPUT_ROOT)
message("Analysis folder:      ", if (nzchar(ANALYSIS_ROOT)) ANALYSIS_ROOT else "auto-detect in main script")
message("QC report:            ", OUT_DIR)
message("FRiP enabled:         ", DO_FRIP)
message("Running: ", paste(c(quote_for_shell(rscript), safe_args), collapse = " "))

out <- suppressWarnings(system2(rscript, args = safe_args, stdout = TRUE, stderr = TRUE))
cat(paste(out, collapse = "\n"), "\n")
status <- attr(out, "status")
if (!is.null(status) && status != 0) stop("QC failed (Rscript exit code ", status, ")", call. = FALSE)
message("QC outputs: ", OUT_DIR)
