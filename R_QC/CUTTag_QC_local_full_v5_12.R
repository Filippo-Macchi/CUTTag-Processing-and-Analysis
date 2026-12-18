#!/usr/bin/env Rscript

# CUT&Tag QC local-full plotting script v5.12
# ------------------------------------------------------------
# Metadata-driven local QC plotting after downloading a bundle from the HPC.
# Basic plots use only ggplot2 and pheatmap. Optional FRiP and peak overlap
# use Bioconductor packages if requested/available.

options(stringsAsFactors = FALSE)

# -----------------------------
# 0. Command line arguments
# -----------------------------
args <- commandArgs(trailingOnly = TRUE)
arg_value <- function(flag, default = NULL) {
  idx <- match(flag, args)
  if (!is.na(idx) && length(args) >= idx + 1) return(args[[idx + 1]])
  default
}
arg_bool <- function(flag, default = FALSE) {
  value <- arg_value(flag, NA_character_)
  if (is.na(value)) return(default)
  tolower(value) %in% c("1", "true", "yes", "y", "on")
}
arg_csv <- function(flag, default) {
  value <- arg_value(flag, default)
  value <- gsub("[[:space:]]+", "", value)
  if (identical(tolower(value), "auto")) return("auto")
  out <- unlist(strsplit(value, ",", fixed = TRUE))
  out[nchar(out) > 0]
}
arg_num <- function(flag, default) {
  x <- suppressWarnings(as.numeric(arg_value(flag, as.character(default))))
  if (is.na(x)) default else x
}
arg_int <- function(flag, default) {
  x <- suppressWarnings(as.integer(arg_value(flag, as.character(default))))
  if (is.na(x)) default else x
}

if ("--help" %in% args || "-h" %in% args) {
  cat("\nCUTTag_QC_local_full_v5_12.R\n\n",
      "Usage:\n",
      "  Rscript CUTTag_QC_local_full_v5_12.R --input-root ./Input_Data/cuttag_qc_bundle --out-dir ./Results/QC_report\n\n",
      "Main arguments:\n",
      "  --project-root       Folder containing sample_metadata.tsv and the analysis output folder. Default: current folder\n",
      "  --input-root         Alias for --project-root. Useful when the bundle is inside Input_Data/cuttag_qc_bundle\n",
      "  --analysis-root      Workflow analysis folder. Default: auto-detect one analysis directory under input-root\n",
      "  --metadata           sample_metadata.tsv. Default: project-root/sample_metadata.tsv\n",
      "  --barcodes           kmetstat_barcodes.tsv. Default: project-root/kmetstat_barcodes.tsv\n",
      "  --out-dir            Output report folder. Default: analysis-root/qc_R_report_local\n",
      "  --base-size          ggplot base font size. Default: 16\n",
      "  --row-height         PDF height added per sample row. Default: 0.48\n",
      "\nPeak/FRiP arguments:\n",
      "  --peak-sets          Comma-separated peak sets, or auto. Default: auto\n",
      "  --do-frip TRUE       Calculate FRiP using chromVAR::getCounts. Default: FALSE\n",
      "  --frip-peak-sets     Comma-separated peak sets, or auto. Default: auto\n",
      "  --do-peak-overlap    Calculate peak-overlap Jaccard plots if GenomicRanges is available. Default: TRUE\n",
      "  --max-widths-per-peakset-sample  Widths sampled per sample/peak-set for violin plots. Default: 50000\n",
      "\nKMetStat arguments:\n",
      "  --cap-kmet-heatmap TRUE    Cap plotted KMetStat heatmap values at 100. Tables keep uncapped values. Default: TRUE\n\n",
      sep = "")
  quit(status = 0)
}

# No organism or private HPC paths are embedded: all locations are supplied by
# the caller, inferred from the local bundle, or validated before proceeding.
INPUT_ROOT_VALUE <- arg_value("--input-root", arg_value("--project-root", getwd()))
PROJECT_ROOT <- normalizePath(INPUT_ROOT_VALUE, mustWork = TRUE)

looks_like_analysis <- function(path) {
  if (!dir.exists(path)) return(FALSE)
  if (dir.exists(file.path(path, "qc", "fragmentLen")) ||
      dir.exists(file.path(path, "qc", "fragmentsCount"))) return(TRUE)
  subdirs <- list.dirs(path, recursive = FALSE, full.names = TRUE)
  if (!length(subdirs)) return(FALSE)
  any(vapply(subdirs, function(sample_dir) {
    any(dir.exists(file.path(sample_dir,
      c("bowtie2", "picard", "kmetstat", "samtools_keep_mapped_reads", "seacr", "macs2"))))
  }, logical(1)))
}

auto_analysis_root <- function(input_root) {
  candidates <- c(input_root, list.dirs(input_root, recursive = FALSE, full.names = TRUE))
  candidates <- candidates[vapply(candidates, looks_like_analysis, logical(1))]
  if (length(candidates) == 1L) return(normalizePath(candidates[[1]], mustWork = TRUE))
  if (length(candidates) == 0L) {
    stop("No BioSAILs analysis folder detected under: ", input_root,
         ". Set --analysis-root explicitly (the folder containing sample outputs and qc/).", call. = FALSE)
  }
  stop("More than one analysis folder detected under: ", input_root,
       "\n  ", paste(candidates, collapse = "\n  "),
       "\nSpecify the desired folder using --analysis-root.", call. = FALSE)
}

ANALYSIS_ROOT_VALUE <- arg_value("--analysis-root", NULL)
ANALYSIS_ROOT <- if (!is.null(ANALYSIS_ROOT_VALUE) && nzchar(ANALYSIS_ROOT_VALUE)) {
  normalizePath(ANALYSIS_ROOT_VALUE, mustWork = TRUE)
} else {
  auto_analysis_root(PROJECT_ROOT)
}
METADATA_FILE <- normalizePath(arg_value("--metadata", file.path(PROJECT_ROOT, "sample_metadata.tsv")), mustWork = FALSE)
BARCODES_FILE <- normalizePath(arg_value("--barcodes", file.path(PROJECT_ROOT, "kmetstat_barcodes.tsv")), mustWork = FALSE)
OUT_DIR <- normalizePath(arg_value("--out-dir", file.path(ANALYSIS_ROOT, "qc_R_report_local")), mustWork = FALSE)
PLOTS_DIR <- file.path(OUT_DIR, "plots")
TABLES_DIR <- file.path(OUT_DIR, "tables")
FRIP_DIR <- file.path(OUT_DIR, "frip")
DO_FRIP <- arg_bool("--do-frip", FALSE)
FRIP_PEAK_SETS <- arg_csv("--frip-peak-sets", "auto")
PEAK_SETS <- arg_csv("--peak-sets", "auto")
CAP_KMET_HEATMAP <- arg_bool("--cap-kmet-heatmap", TRUE)
DO_PEAK_OVERLAP <- arg_bool("--do-peak-overlap", TRUE)
BASE_SIZE <- arg_num("--base-size", 16)
ROW_HEIGHT <- arg_num("--row-height", 0.48)
MAX_WIDTHS_PER_PEAKSET_SAMPLE <- arg_int("--max-widths-per-peakset-sample", 50000)

# Reproducibility for down-sampling peak-widths in violin plots.
set.seed(1)

dir.create(PLOTS_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLES_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FRIP_DIR, recursive = TRUE, showWarnings = FALSE)

# -----------------------------
# 1. Package checks
# -----------------------------
needed <- c("ggplot2", "pheatmap")
missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  stop("Missing R package(s): ", paste(missing, collapse = ", "),
       "\nInstall locally with:\ninstall.packages(c(",
       paste(sprintf('"%s"', missing), collapse = ", "),
       "), repos = \"https://cloud.r-project.org\")",
       call. = FALSE)
}
suppressPackageStartupMessages({
  library(ggplot2)
  library(pheatmap)
})

optional_frip_pkgs <- c("chromVAR", "GenomicRanges", "IRanges", "SummarizedExperiment")
have_frip_pkgs <- all(vapply(optional_frip_pkgs, requireNamespace, logical(1), quietly = TRUE))
if (DO_FRIP && !have_frip_pkgs) {
  stop("--do-frip TRUE was requested, but these Bioconductor package(s) are missing: ",
       paste(optional_frip_pkgs[!vapply(optional_frip_pkgs, requireNamespace, logical(1), quietly = TRUE)], collapse = ", "),
       "\nInstall in local R with:\n",
       "if (!requireNamespace(\"BiocManager\", quietly=TRUE)) install.packages(\"BiocManager\")\n",
       "BiocManager::install(c(\"chromVAR\",\"GenomicRanges\",\"IRanges\",\"SummarizedExperiment\"))",
       call. = FALSE)
}

message("Project root:  ", PROJECT_ROOT)
message("Analysis root: ", ANALYSIS_ROOT)
message("Metadata:      ", METADATA_FILE)
message("Output:        ", OUT_DIR)
message("FRiP enabled:  ", DO_FRIP)
message("Peak overlap:  ", DO_PEAK_OVERLAP)

# -----------------------------
# 2. Small helper functions
# -----------------------------
nonempty_file <- function(path) {
  length(path) == 1 && !is.na(path) && file.exists(path) && file.info(path)$size > 0
}

read_tsv <- function(path, ...) {
  read.delim(path, sep = "\t", header = TRUE, check.names = FALSE, quote = "", comment.char = "", ...)
}

write_tsv <- function(df, filename) {
  path <- file.path(TABLES_DIR, filename)
  write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  message("Wrote ", path)
  invisible(path)
}

write_matrix_tsv <- function(mat, filename) {
  path <- file.path(TABLES_DIR, filename)
  write.table(mat, path, sep = "\t", quote = FALSE, col.names = NA)
  message("Wrote ", path)
  invisible(path)
}

save_pdf <- function(plot, filename, width = 12, height = 7) {
  path <- file.path(PLOTS_DIR, filename)
  grDevices::pdf(path, width = width, height = height, paper = "special", onefile = FALSE)
  print(plot)
  grDevices::dev.off()
  message("Wrote ", path)
  invisible(path)
}

safe_num <- function(x) suppressWarnings(as.numeric(x))

clean_text <- function(x) {
  x <- as.character(x)
  x[is.na(x) | x == "" | tolower(x) %in% c("na", "nan", "none", "null")] <- NA_character_
  x
}

first_existing <- function(paths, require_nonempty = TRUE) {
  paths <- paths[!is.na(paths)]
  if (require_nonempty) {
    hits <- paths[vapply(paths, nonempty_file, logical(1))]
  } else {
    hits <- paths[file.exists(paths)]
  }
  if (length(hits) > 0) hits[1] else NA_character_
}

find_recursive <- function(root, pattern, require_nonempty = TRUE) {
  if (!dir.exists(root)) return(NA_character_)
  hits <- list.files(root, pattern = pattern, recursive = TRUE, full.names = TRUE)
  if (require_nonempty) hits <- hits[vapply(hits, nonempty_file, logical(1))] else hits <- hits[file.exists(hits)]
  if (length(hits) > 0) hits[1] else NA_character_
}

sample_meta_cols <- function(cols = NULL) {
  wanted <- c("sample_id", "sample_index", "sample_label", "mark", "brand", "expected_ptm", "use_kmetstat", "peak_class",
              "replicate", "condition", "genotype", "treatment", "antibody", "batch")
  if (!is.null(cols)) wanted <- cols
  wanted[wanted %in% names(metadata)]
}

add_metadata <- function(df, all.x = TRUE, all.y = FALSE) {
  out <- merge(metadata[, sample_meta_cols(), drop = FALSE], df, by = "sample_id", all.x = all.x, all.y = all.y, sort = FALSE)
  if ("sample_index" %in% names(out)) out <- out[order(out$sample_index), , drop = FALSE]
  rownames(out) <- NULL
  out
}

sample_y <- function(x) factor(x, levels = rev(SAMPLE_LABELS))
sample_x <- function(x) factor(x, levels = SAMPLE_LABELS)
plot_height <- function(n_rows = length(SAMPLE_LABELS), extra = 2.8, min_height = 6) max(min_height, extra + ROW_HEIGHT * max(1, n_rows))
base_theme <- function() theme_bw(base_size = BASE_SIZE) + theme(plot.title = element_text(face = "bold"))

format_big <- function(x) {
  ifelse(is.na(x), NA_character_, format(round(x), big.mark = ",", scientific = FALSE, trim = TRUE))
}

format_m <- function(x, digits = 2, suffix = " M") {
  ifelse(is.na(x), "", paste0(format(round(x / 1e6, digits), nsmall = digits, trim = TRUE), suffix))
}

format_pct <- function(x, digits = 1) {
  ifelse(is.na(x), "", paste0(format(round(x, digits), nsmall = digits, trim = TRUE), "%"))
}

format_count_short <- function(x) {
  ifelse(is.na(x), "", ifelse(abs(x) >= 1e6, format_m(x), format_big(x)))
}

# Fixed KMetStat panel order; used for rows and columns whenever possible.
kmet_panel_order <- c("Unmodified", "H3K4me1", "H3K4me2", "H3K4me3",
                      "H3K9me1", "H3K9me2", "H3K9me3",
                      "H3K27me1", "H3K27me2", "H3K27me3",
                      "H3K36me1", "H3K36me2", "H3K36me3",
                      "H4K20me1", "H4K20me2", "H4K20me3")

# Prefer biologically readable ordering for peak sets, while still allowing
# arbitrary newly discovered MACS2/SEACR variants.
peak_set_rank <- function(x) {
  xl <- tolower(gsub("_", ".", x))
  rank <- rep(900L, length(xl))
  rank[grepl("^macs2.*narrow", xl)] <- 100L
  rank[grepl("^macs2.*broad", xl)] <- 200L
  rank[grepl("^seacr.*norm.*stringent", xl)] <- 300L
  rank[grepl("^seacr.*norm.*relaxed", xl)] <- 400L
  rank[grepl("^seacr.*top.*stringent", xl)] <- 500L
  rank[grepl("^seacr.*top.*relaxed", xl)] <- 600L
  rank[grepl("^seacr", xl) & rank == 900L] <- 700L
  rank[grepl("^macs2", xl) & rank == 900L] <- 250L
  rank
}

sort_peak_sets <- function(x) {
  x[order(peak_set_rank(x), x)]
}

peak_set_label <- function(x) gsub("_", ".", as.character(x))

peak_class_label <- function(x) {
  x <- clean_text(x)
  out <- ifelse(is.na(x), "Peak class not set", x)
  out <- ifelse(tolower(out) %in% c("broad", "broad marks", "broad_mark", "broad_mark_or_domain"), "Broad marks", out)
  out <- ifelse(tolower(out) %in% c("narrow", "narrow marks", "narrow_mark", "punctate"), "Narrow marks", out)
  out
}

is_control_like <- function(mark, expected_ptm) {
  mark_l <- tolower(ifelse(is.na(mark), "", as.character(mark)))
  exp_l <- tolower(ifelse(is.na(expected_ptm), "", as.character(expected_ptm)))
  mark_l %in% c("igg", "control", "input") | exp_l %in% c("igg", "none", "control", "input")
}

# For horizontal dodged bars, position_dodge2(reverse=TRUE) makes the top-to-bottom
# order of bars match the legend order for peak sets in most ggplot2 versions.
peak_dodge <- function() position_dodge2(width = 0.85, preserve = "single", reverse = TRUE)

# BED files are 0-based half-open. GRanges are 1-based closed.
bed_to_granges <- function(df) {
  GenomicRanges::GRanges(
    seqnames = df$chrom,
    ranges = IRanges::IRanges(start = df$start + 1, end = df$end),
    strand = "*"
  )
}

# -----------------------------
# 3. Read metadata
# -----------------------------
if (!nonempty_file(METADATA_FILE)) stop("Metadata file not found: ", METADATA_FILE, call. = FALSE)
metadata <- read_tsv(METADATA_FILE)
if (!"sample_id" %in% names(metadata)) stop("sample_metadata.tsv must contain a sample_id column", call. = FALSE)

optional_cols <- c("display_name", "mark", "brand", "expected_ptm", "use_kmetstat", "peak_class",
                   "replicate", "condition", "genotype", "treatment", "antibody", "batch")
for (col in optional_cols) if (!col %in% names(metadata)) metadata[[col]] <- NA_character_
metadata$display_name <- clean_text(metadata$display_name)
metadata$mark <- clean_text(metadata$mark)
metadata$brand <- clean_text(metadata$brand)
metadata$expected_ptm <- clean_text(metadata$expected_ptm)
metadata$peak_class <- clean_text(metadata$peak_class)
metadata$sample_label <- ifelse(is.na(metadata$display_name), metadata$sample_id, metadata$display_name)
metadata$sample_label <- make.unique(metadata$sample_label)
metadata$sample_original_index <- seq_len(nrow(metadata))

# Detect which metadata samples are actually present in this local bundle / analysis root.
# This lets one metadata file contain future conditions (for example 2M and 24M), while
# QC plots automatically show only the samples that have workflow outputs in the bundle.
detect_sample_run_outputs <- function(sample_id) {
  sample_dir <- file.path(ANALYSIS_ROOT, sample_id)
  direct_candidates <- c(
    file.path(sample_dir, "bowtie2", paste0(sample_id, "_bowtie2.txt")),
    file.path(sample_dir, "picard", paste0(sample_id, "_markDup_metrics_file.txt")),
    file.path(sample_dir, "kmetstat", paste0(sample_id, ".kmetstat_summary.tsv")),
    file.path(ANALYSIS_ROOT, "qc", "fragmentLen", paste0(sample_id, "_fragmentLen_rawMapped.txt")),
    file.path(ANALYSIS_ROOT, "qc", "fragmentLen", paste0(sample_id, "_fragmentLen_dedupMapped.txt")),
    file.path(ANALYSIS_ROOT, "qc", "fragmentsCount", paste0(sample_id, "_bowtie2.fragmentsCount.bin500.bed")),
    file.path(sample_dir, "samtools_keep_mapped_reads", paste0(sample_id, "_mapped_pairs_bowtie2.bam.sorted_coord.bam")),
    file.path(sample_dir, "deeptools", paste0(sample_id, ".raw.bw")),
    file.path(sample_dir, "deeptools", paste0(sample_id, ".RPKM.bw")),
    file.path(sample_dir, "deeptools", paste0(sample_id, ".KMetStat.bw"))
  )

  direct_hits <- direct_candidates[vapply(direct_candidates, nonempty_file, logical(1))]
  recursive_hit <- find_recursive(
    sample_dir,
    "(_bowtie2\\.txt$|markDup_metrics_file\\.txt$|\\.kmetstat_summary\\.tsv$|fragmentLen_.*\\.txt$|fragmentsCount.*\\.bed$|\\.raw\\.bw$|\\.RPKM\\.bw$|\\.KMetStat\\.bw$|\\.bam$|\\.narrowPeak$|\\.broadPeak$|\\.bed$)",
    require_nonempty = TRUE
  )

  hit <- NA_character_
  if (length(direct_hits) > 0) hit <- direct_hits[1]
  if (is.na(hit) && !is.na(recursive_hit)) hit <- recursive_hit

  data.frame(
    sample_id = sample_id,
    detected_run_outputs = !is.na(hit),
    detected_by = ifelse(is.na(hit), "", hit),
    stringsAsFactors = FALSE
  )
}

metadata_detection <- do.call(rbind, lapply(metadata$sample_id, detect_sample_run_outputs))
metadata_detection <- merge(
  metadata[, c("sample_id", "sample_original_index", "sample_label", "mark", "expected_ptm"), drop = FALSE],
  metadata_detection,
  by = "sample_id",
  all.x = TRUE,
  sort = FALSE
)
metadata_detection <- metadata_detection[order(metadata_detection$sample_original_index), , drop = FALSE]
rownames(metadata_detection) <- NULL
write_tsv(metadata_detection, "00_metadata_sample_detection.tsv")

detected_ids <- metadata_detection$sample_id[metadata_detection$detected_run_outputs]
if (length(detected_ids) > 0 && length(detected_ids) < nrow(metadata)) {
  message(
    "Detected workflow outputs for ", length(detected_ids), " of ", nrow(metadata),
    " metadata samples; filtering QC plots/tables to detected samples only."
  )
  metadata <- metadata[metadata$sample_id %in% detected_ids, , drop = FALSE]
} else if (length(detected_ids) == 0) {
  warning(
    "No workflow outputs were detected for any metadata sample. Keeping all metadata samples; ",
    "plots may contain empty rows if the analysis bundle is incomplete.",
    call. = FALSE
  )
}

metadata$sample_label <- ifelse(is.na(metadata$display_name), metadata$sample_id, metadata$display_name)
metadata$sample_label <- make.unique(metadata$sample_label)
metadata$sample_index <- seq_len(nrow(metadata))
SAMPLE_IDS <- metadata$sample_id
SAMPLE_LABELS <- metadata$sample_label

write_tsv(metadata, "00_metadata_used.tsv")

run_settings <- data.frame(
  setting = c("input_root", "analysis_root", "metadata_file", "barcodes_file", "out_dir", "do_frip", "frip_peak_sets", "peak_sets", "do_peak_overlap", "cap_kmet_heatmap", "base_size", "row_height", "max_widths_per_peakset_sample"),
  value = c(PROJECT_ROOT, ANALYSIS_ROOT, METADATA_FILE, BARCODES_FILE, OUT_DIR, as.character(DO_FRIP), paste(FRIP_PEAK_SETS, collapse = ","), paste(PEAK_SETS, collapse = ","), as.character(DO_PEAK_OVERLAP), as.character(CAP_KMET_HEATMAP), as.character(BASE_SIZE), as.character(ROW_HEIGHT), as.character(MAX_WIDTHS_PER_PEAKSET_SAMPLE)),
  stringsAsFactors = FALSE
)
write_tsv(run_settings, "00_run_settings.tsv")

# -----------------------------
# 4. Bowtie2 alignment summaries
# -----------------------------
parse_bowtie2 <- function(sample_id) {
  path <- first_existing(c(
    file.path(ANALYSIS_ROOT, sample_id, "bowtie2", paste0(sample_id, "_bowtie2.txt")),
    find_recursive(file.path(ANALYSIS_ROOT, sample_id), paste0(sample_id, ".*bowtie2.*\\.txt$"))
  ))
  out <- data.frame(
    sample_id = sample_id,
    bowtie2_log = path,
    input_read_pairs = NA_real_,
    concordant_0 = NA_real_,
    concordant_1 = NA_real_,
    concordant_gt1 = NA_real_,
    mapped_fragments_concordant = NA_real_,
    overall_alignment_rate = NA_real_,
    stringsAsFactors = FALSE
  )
  if (!nonempty_file(path)) return(out)
  txt <- readLines(path, warn = FALSE)
  first_reads <- grep("^[[:space:]]*[0-9]+ reads; of these:", txt, value = TRUE)
  if (length(first_reads) > 0) out$input_read_pairs <- safe_num(sub("^[[:space:]]*([0-9]+).*", "\\1", first_reads[1]))
  get_count <- function(pattern) {
    hit <- grep(pattern, txt, value = TRUE)
    if (length(hit) == 0) return(NA_real_)
    safe_num(sub("^[[:space:]]*([0-9]+).*", "\\1", hit[1]))
  }
  out$concordant_0 <- get_count("aligned concordantly 0 times")
  out$concordant_1 <- get_count("aligned concordantly exactly 1 time")
  out$concordant_gt1 <- get_count("aligned concordantly >1 times")
  if (!is.na(out$concordant_1) || !is.na(out$concordant_gt1)) {
    out$mapped_fragments_concordant <- sum(c(out$concordant_1, out$concordant_gt1), na.rm = TRUE)
  }
  overall <- grep("overall alignment rate", txt, value = TRUE)
  if (length(overall) > 0) out$overall_alignment_rate <- safe_num(sub("^[[:space:]]*([0-9.]+)%.*", "\\1", overall[length(overall)]))
  out
}

bowtie_df <- do.call(rbind, lapply(SAMPLE_IDS, parse_bowtie2))
bowtie_df <- add_metadata(bowtie_df, all.x = TRUE)
bowtie_df$sample_y <- sample_y(bowtie_df$sample_label)
write_tsv(bowtie_df, "01_bowtie2_alignment_summary.tsv")

if (any(!is.na(bowtie_df$input_read_pairs))) {
  # 01a: three independent bars per sample: total input, concordant mapped,
  # and unmapped/0-concordant read pairs. Labels are in millions of read pairs.
  depth_bars <- do.call(rbind, list(
    data.frame(sample_id = bowtie_df$sample_id, sample_label = bowtie_df$sample_label, sample_y = bowtie_df$sample_y, mark = bowtie_df$mark,
               metric = "Total input read pairs", value = bowtie_df$input_read_pairs, stringsAsFactors = FALSE),
    data.frame(sample_id = bowtie_df$sample_id, sample_label = bowtie_df$sample_label, sample_y = bowtie_df$sample_y, mark = bowtie_df$mark,
               metric = "Concordant mapped (1 + >1)", value = bowtie_df$mapped_fragments_concordant, stringsAsFactors = FALSE),
    data.frame(sample_id = bowtie_df$sample_id, sample_label = bowtie_df$sample_label, sample_y = bowtie_df$sample_y, mark = bowtie_df$mark,
               metric = "Unmapped / 0 concordant", value = bowtie_df$concordant_0, stringsAsFactors = FALSE)
  ))
  depth_bars$metric <- factor(depth_bars$metric, levels = c("Total input read pairs", "Concordant mapped (1 + >1)", "Unmapped / 0 concordant"))
  depth_bars$value_label <- format_m(depth_bars$value)
  write_tsv(depth_bars[, c("sample_id", "sample_label", "metric", "value")], "01a_bowtie2_depth_total_mapped_unmapped.tsv")
  depth_x_max <- max(depth_bars$value[depth_bars$metric == "Total input read pairs"], na.rm = TRUE)
  if (!is.finite(depth_x_max) || depth_x_max <= 0) depth_x_max <- max(depth_bars$value, na.rm = TRUE)
  if (!is.finite(depth_x_max) || depth_x_max <= 0) depth_x_max <- 1
  depth_x_limit <- depth_x_max * 1.18
  p <- ggplot(depth_bars, aes(y = sample_y, x = value, fill = mark)) +
    geom_col(width = 0.72, na.rm = TRUE) +
    geom_text(aes(label = value_label), hjust = -0.08, size = BASE_SIZE / 3.7, na.rm = TRUE) +
    facet_wrap(~ metric, ncol = 3) +
    scale_x_continuous(limits = c(0, depth_x_limit), expand = expansion(mult = c(0, 0.02))) +
    base_theme() +
    labs(x = "Read pairs", y = NULL, fill = "Mark",
         title = "Bowtie2 sequencing depth: total, mapped, and unmapped read pairs",
         subtitle = "All three facets use the total-read-pair scale; labels are millions of read pairs") +
    theme(legend.position = "bottom")
  save_pdf(p, "01a_bowtie2_depth_total_mapped_unmapped.pdf", width = 17, height = plot_height(extra = 4.0))
}

status_cols <- c("concordant_0", "concordant_1", "concordant_gt1")
if (all(status_cols %in% names(bowtie_df)) && any(!is.na(bowtie_df$concordant_0))) {
  bowtie_long <- do.call(rbind, lapply(status_cols, function(col) {
    data.frame(
      sample_id = bowtie_df$sample_id,
      sample_label = bowtie_df$sample_label,
      sample_y = bowtie_df$sample_y,
      status = col,
      count = safe_num(bowtie_df[[col]]),
      input_read_pairs = bowtie_df$input_read_pairs,
      mapped_fragments_concordant = bowtie_df$mapped_fragments_concordant,
      overall_alignment_rate = bowtie_df$overall_alignment_rate,
      stringsAsFactors = FALSE
    )
  }))
  bowtie_long$status <- factor(bowtie_long$status, levels = status_cols, labels = c("0 concordant", "1 concordant", ">1 concordant"))
  bowtie_long$percent <- bowtie_long$count / bowtie_long$input_read_pairs * 100
  write_tsv(bowtie_long[, c("sample_id", "sample_label", "status", "count", "percent")], "01b_bowtie2_concordant_status_long.tsv")

  p <- ggplot(bowtie_long, aes(y = sample_y, x = count, fill = status)) +
    geom_col(na.rm = TRUE) +
    geom_point(data = bowtie_df, aes(y = sample_y, x = mapped_fragments_concordant), inherit.aes = FALSE, shape = 124, size = 8, na.rm = TRUE) +
    geom_text(data = bowtie_df, aes(y = sample_y, x = mapped_fragments_concordant, label = format_m(mapped_fragments_concordant)),
              inherit.aes = FALSE, hjust = -0.18, size = BASE_SIZE / 3.8, na.rm = TRUE) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.20))) +
    base_theme() +
    labs(x = "Input read pairs split by Bowtie2 concordant alignment status", y = NULL, fill = NULL,
         title = "Bowtie2 concordant alignment counts", subtitle = "Black tick / label = concordant mapped fragments = 1 concordant + >1 concordant") +
    theme(legend.position = "bottom")
  save_pdf(p, "01b_bowtie2_concordant_alignment_counts.pdf", width = 15, height = plot_height(extra = 3.6))

  p <- ggplot(bowtie_long, aes(y = sample_y, x = percent, fill = status)) +
    geom_col(na.rm = TRUE) +
    geom_point(data = bowtie_df, aes(y = sample_y, x = overall_alignment_rate), inherit.aes = FALSE, shape = 124, size = 8, na.rm = TRUE) +
    geom_text(data = bowtie_df, aes(y = sample_y, x = pmin(99, overall_alignment_rate + 1), label = ifelse(is.na(overall_alignment_rate), "", sprintf("%.1f%%", overall_alignment_rate))), inherit.aes = FALSE, hjust = 0, size = BASE_SIZE / 3.7, na.rm = TRUE) +
    scale_x_continuous(limits = c(0, 105), breaks = seq(0, 100, 25), expand = expansion(mult = c(0, 0.02))) +
    base_theme() +
    labs(x = "Percent of input read pairs", y = NULL, fill = NULL,
         title = "Bowtie2 concordant alignment percentages", subtitle = "Black tick / label = overall alignment rate = 1 concordant + >1 concordant") +
    theme(legend.position = "bottom")
  save_pdf(p, "01c_bowtie2_concordant_alignment_percent.pdf", width = 14, height = plot_height(extra = 3.4))
}

# -----------------------------
# 5. Picard duplicate metrics
# -----------------------------
parse_picard <- function(sample_id) {
  path <- first_existing(c(
    file.path(ANALYSIS_ROOT, sample_id, "picard", paste0(sample_id, "_markDup_metrics_file.txt")),
    find_recursive(file.path(ANALYSIS_ROOT, sample_id), "markDup.*metrics.*\\.txt$")
  ))
  out <- data.frame(
    sample_id = sample_id,
    picard_metrics = path,
    read_pairs_examined = NA_real_,
    percent_duplication = NA_real_,
    estimated_library_size = NA_real_,
    unique_fragments_picard = NA_real_,
    stringsAsFactors = FALSE
  )
  if (!nonempty_file(path)) return(out)
  txt <- readLines(path, warn = FALSE)
  header_idx <- grep("^LIBRARY[\t ]", txt)
  if (length(header_idx) == 0 || length(txt) < header_idx[1] + 1) return(out)
  tab <- try(read.delim(text = paste(txt[header_idx[1]:(header_idx[1] + 1)], collapse = "\n"), sep = "\t", header = TRUE, check.names = FALSE), silent = TRUE)
  if (inherits(tab, "try-error") || nrow(tab) < 1) return(out)
  if ("READ_PAIRS_EXAMINED" %in% names(tab)) out$read_pairs_examined <- safe_num(tab$READ_PAIRS_EXAMINED[1])
  if ("PERCENT_DUPLICATION" %in% names(tab)) out$percent_duplication <- safe_num(tab$PERCENT_DUPLICATION[1]) * 100
  if ("ESTIMATED_LIBRARY_SIZE" %in% names(tab)) out$estimated_library_size <- safe_num(tab$ESTIMATED_LIBRARY_SIZE[1])
  if (!is.na(out$read_pairs_examined) && !is.na(out$percent_duplication)) {
    out$unique_fragments_picard <- out$read_pairs_examined * (1 - out$percent_duplication / 100)
  }
  out
}

picard_df <- do.call(rbind, lapply(SAMPLE_IDS, parse_picard))
picard_df <- add_metadata(picard_df, all.x = TRUE)
picard_df$sample_y <- sample_y(picard_df$sample_label)
write_tsv(picard_df, "02_picard_duplicate_summary.tsv")
if (any(!is.na(picard_df$percent_duplication))) {
  p <- ggplot(picard_df, aes(y = sample_y, x = percent_duplication, fill = mark)) +
    geom_col(na.rm = TRUE) +
    geom_text(aes(label = format_pct(percent_duplication)), hjust = -0.08, size = BASE_SIZE / 3.7, na.rm = TRUE) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
    base_theme() +
    labs(y = NULL, x = "Duplicate reads (%)", title = "Picard duplicate rate") +
    theme(legend.position = "bottom")
  save_pdf(p, "02a_picard_duplicate_rate.pdf", width = 13, height = plot_height())
}
if (any(!is.na(picard_df$unique_fragments_picard))) {
  unique_df <- picard_df
  unique_df$value_label <- format_m(unique_df$unique_fragments_picard)
  write_tsv(unique_df[, intersect(c("sample_id", "sample_label", "read_pairs_examined", "percent_duplication", "unique_fragments_picard"), names(unique_df)), drop = FALSE], "02b_picard_unique_fragments.tsv")
  p <- ggplot(unique_df, aes(y = sample_y, x = unique_fragments_picard, fill = mark)) +
    geom_col(na.rm = TRUE) +
    geom_text(aes(label = value_label), hjust = -0.08, size = BASE_SIZE / 3.7, na.rm = TRUE) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.20))) +
    base_theme() +
    labs(y = NULL, x = "Unique fragments / read pairs", title = "Picard unique fragment estimate",
         subtitle = "Calculated from READ_PAIRS_EXAMINED × (1 - PERCENT_DUPLICATION)") +
    theme(legend.position = "bottom")
  save_pdf(p, "02b_picard_unique_fragments.pdf", width = 13, height = plot_height(extra = 3.2))
}
if (any(!is.na(picard_df$estimated_library_size))) {
  lib_df <- picard_df
  lib_df$value_label <- format_m(lib_df$estimated_library_size)
  write_tsv(lib_df[, intersect(c("sample_id", "sample_label", "estimated_library_size"), names(lib_df)), drop = FALSE], "02c_picard_estimated_library_size.tsv")
  p <- ggplot(lib_df, aes(y = sample_y, x = estimated_library_size, fill = mark)) +
    geom_col(na.rm = TRUE) +
    geom_text(aes(label = value_label), hjust = -0.08, size = BASE_SIZE / 3.7, na.rm = TRUE) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.20))) +
    base_theme() +
    labs(y = NULL, x = "Estimated library size", title = "Picard estimated library size",
         subtitle = "Extrapolated library complexity; can exceed observed read pairs when duplication is low") +
    theme(legend.position = "bottom")
  save_pdf(p, "02c_picard_estimated_library_size.pdf", width = 13, height = plot_height(extra = 3.2))
}

# -----------------------------
# 6. Fragment length distributions
# -----------------------------
read_fragment_length <- function(sample_id, type) {
  suffix <- if (type == "raw") "fragmentLen_rawMapped.txt" else "fragmentLen_dedupMapped.txt"
  path <- file.path(ANALYSIS_ROOT, "qc", "fragmentLen", paste0(sample_id, "_", suffix))
  if (!nonempty_file(path)) return(NULL)
  df <- read.delim(path, sep = "\t", header = FALSE, col.names = c("fragment_length", "count"), check.names = FALSE)
  df$sample_id <- sample_id
  df$type <- type
  df
}
frag_df <- data.frame()
fragment_total_df <- data.frame(sample_id = character(), type = character(), fragment_total_from_qc = numeric(), stringsAsFactors = FALSE)
frag_list <- list()
for (s in SAMPLE_IDS) {
  frag_list[[length(frag_list) + 1]] <- read_fragment_length(s, "raw")
  frag_list[[length(frag_list) + 1]] <- read_fragment_length(s, "dedup")
}
frag_list <- frag_list[!vapply(frag_list, is.null, logical(1))]
if (length(frag_list) > 0) {
  frag_df <- do.call(rbind, frag_list)
  frag_df <- add_metadata(frag_df, all.x = FALSE, all.y = TRUE)
  frag_df$sample_y <- sample_y(frag_df$sample_label)
  frag_df$sample_x <- sample_x(frag_df$sample_label)
  frag_df$fragment_length <- safe_num(frag_df$fragment_length)
  frag_df$count <- safe_num(frag_df$count)
  # Henikoff-style normalized weight for fragment-length violin plots:
  # Weight = fragCount / sum(fragCount) calculated separately for each sample
  # and each fragment table type (raw or dedup). This keeps each sample/type
  # as a probability distribution while avoiding expansion to millions of rows.
  frag_df$fragment_count_total_for_weight <- ave(
    frag_df$count,
    paste(frag_df$sample_id, frag_df$type, sep = "||"),
    FUN = function(x) sum(x, na.rm = TRUE)
  )
  frag_df$fragment_weight <- ifelse(
    !is.na(frag_df$fragment_count_total_for_weight) & frag_df$fragment_count_total_for_weight > 0,
    frag_df$count / frag_df$fragment_count_total_for_weight,
    NA_real_
  )
  write_tsv(frag_df, "03_fragment_length_long.tsv")

  fragment_weight_check <- aggregate(
    fragment_weight ~ sample_id + sample_label + type,
    data = frag_df,
    FUN = function(x) sum(x, na.rm = TRUE)
  )
  names(fragment_weight_check)[names(fragment_weight_check) == "fragment_weight"] <- "sum_fragment_weight_should_be_1"
  write_tsv(fragment_weight_check, "03c_fragment_length_weight_check.tsv")

  fragment_total_df <- aggregate(count ~ sample_id + type, data = frag_df, FUN = sum, na.rm = TRUE)
  names(fragment_total_df)[names(fragment_total_df) == "count"] <- "fragment_total_from_qc"
  write_tsv(fragment_total_df, "03_fragment_length_total_fragments.tsv")

  frag_plot_df <- frag_df[!is.na(frag_df$fragment_length) & frag_df$fragment_length <= 1000, ]
  frag_plot_df$type <- factor(frag_plot_df$type, levels = c("raw", "dedup"))

  # Long horizontal panels are easier for seeing the jigsaw/nucleosomal pattern.
  # The y-axis is fixed across raw/dedup so absolute count differences remain visible.
  p <- ggplot(frag_plot_df, aes(x = fragment_length, y = count, color = mark, linetype = sample_label, group = sample_label)) +
    geom_line(linewidth = 0.90, na.rm = TRUE) +
    facet_wrap(~ type, ncol = 1, scales = "fixed") +
    base_theme() +
    labs(x = "Fragment length (bp)", y = "Fragment count", color = "Mark", linetype = "Sample",
         title = "Fragment length distribution") +
    guides(color = guide_legend(nrow = 2),
           linetype = guide_legend(nrow = 2, override.aes = list(linewidth = 1.1))) +
    theme(legend.position = "bottom", legend.box = "vertical")
  save_pdf(p, "03a_fragment_length_distribution_lineplot.pdf", width = 18, height = 10.5)

  # Count-scaled violin: this intentionally uses raw fragment counts as the
  # weight and scale='count' so low-depth samples such as IgG draw thinner
  # violins. The normalized Henikoff-style fragment_weight is still written to
  # 03_fragment_length_long.tsv and checked in 03c_fragment_length_weight_check.tsv.
  p <- ggplot(frag_plot_df, aes(x = sample_y, y = fragment_length, weight = count, fill = mark)) +
    geom_violin(bw = 5, scale = "count", trim = FALSE, na.rm = TRUE) +
    coord_flip() +
    facet_wrap(~ type, ncol = 1) +
    scale_y_continuous(breaks = seq(0, 1000, 50)) +
    base_theme() +
    labs(x = NULL, y = "Fragment length (bp)", fill = "Mark",
         title = "Fragment length distribution by sample",
         subtitle = "Violin width is count-scaled; low-depth samples draw thinner violins") +
    theme(legend.position = "bottom")
  save_pdf(p, "03b_fragment_length_distribution_violin.pdf", width = 15, height = plot_height(extra = 3.8) * 1.55)
}

# -----------------------------
# 7. 500 bp fragment-count correlation
# -----------------------------
read_bin_counts <- function(sample_id) {
  path <- file.path(ANALYSIS_ROOT, "qc", "fragmentsCount", paste0(sample_id, "_bowtie2.fragmentsCount.bin500.bed"))
  if (!nonempty_file(path)) return(NULL)
  df <- read.delim(path, sep = "\t", header = FALSE, col.names = c("chrom", "bin_midpoint", "count"), check.names = FALSE)
  df$key <- paste(df$chrom, df$bin_midpoint, sep = ":")
  out <- data.frame(key = df$key, count = safe_num(df$count), check.names = FALSE)
  names(out)[2] <- sample_id
  out
}
bin_list <- lapply(SAMPLE_IDS, read_bin_counts)
bin_list <- bin_list[!vapply(bin_list, is.null, logical(1))]
if (length(bin_list) >= 2) {
  bin_mat_df <- Reduce(function(x, y) merge(x, y, by = "key", all = TRUE), bin_list)
  rownames(bin_mat_df) <- bin_mat_df$key
  bin_mat_df$key <- NULL
  bin_mat_df <- bin_mat_df[, intersect(SAMPLE_IDS, colnames(bin_mat_df)), drop = FALSE]
  bin_mat_df[is.na(bin_mat_df)] <- 0

  # Henikoff-style calculation: cor(log2(counts), use = "complete.obs").
  # Zero-count bins become -Inf, are converted to NA, and are removed by complete.obs.
  log_counts <- log2(as.matrix(bin_mat_df))
  log_counts[!is.finite(log_counts)] <- NA_real_
  bin_cor <- cor(log_counts, method = "pearson", use = "complete.obs")
  label_map <- setNames(metadata$sample_label, metadata$sample_id)
  rownames(bin_cor) <- label_map[rownames(bin_cor)]
  colnames(bin_cor) <- label_map[colnames(bin_cor)]
  # Keep the full matrix but let the heatmap cluster rows/columns, as in the
  # Henikoff/corrplot-style QC.
  write_matrix_tsv(bin_cor, "04_fragment_bin500_correlation_log2_complete_obs.tsv")
  # Backward-compatible filename with the same updated Henikoff-style calculation.
  write_matrix_tsv(bin_cor, "04_fragment_bin500_correlation.tsv")

  finite_cor <- bin_cor[is.finite(bin_cor)]
  has_negative_cor <- length(finite_cor) > 0 && min(finite_cor, na.rm = TRUE) < 0
  if (has_negative_cor) {
    cor_colors <- grDevices::colorRampPalette(c("midnightblue", "white", "darkred"))(100)
    cor_breaks <- seq(-1, 1, length.out = 101)
  } else {
    cor_colors <- grDevices::colorRampPalette(c("white", "gold", "darkred"))(100)
    cor_breaks <- seq(0, 1, length.out = 101)
  }
  grDevices::pdf(file.path(PLOTS_DIR, "04_fragment_bin500_correlation_heatmap.pdf"),
                 width = max(8, 0.50 * ncol(bin_cor) + 5),
                 height = max(7, 0.50 * nrow(bin_cor) + 4), paper = "special")
  pheatmap::pheatmap(
    bin_cor,
    main = "500 bp bin fragment-count correlation",
    color = cor_colors,
    breaks = cor_breaks,
    border_color = "grey70",
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    fontsize = BASE_SIZE * 0.78,
    fontsize_number = BASE_SIZE * 0.90,
    number_color = "black",
    display_numbers = if (nrow(bin_cor) <= 24) TRUE else FALSE,
    number_format = "%.2f"
  )
  grDevices::dev.off()
  message("Wrote ", file.path(PLOTS_DIR, "04_fragment_bin500_correlation_heatmap.pdf"))
}

# -----------------------------
# 8. KMetStat summary and Epicypher-style heatmap
# -----------------------------
read_kmet_summary <- function(sample_id) {
  path <- file.path(ANALYSIS_ROOT, sample_id, "kmetstat", paste0(sample_id, ".kmetstat_summary.tsv"))
  if (!nonempty_file(path)) return(NULL)
  df <- read_tsv(path)
  df$source_file <- path
  df
}

ptm_family <- function(ptm) {
  if (is.na(ptm) || ptm == "") return("Other")
  if (ptm == "Unmodified") return("Unmodified")
  m <- regmatches(ptm, regexpr("^H[0-9]+K[0-9]+", ptm))
  if (length(m) == 0 || m == "") "Other" else m
}

kmet_list <- lapply(SAMPLE_IDS, read_kmet_summary)
kmet_list <- kmet_list[!vapply(kmet_list, is.null, logical(1))]
if (length(kmet_list) > 0) {
  kmet_raw <- do.call(rbind, kmet_list)
  meta_cols_for_kmet <- sample_meta_cols()
  duplicate_meta_cols <- intersect(setdiff(meta_cols_for_kmet, "sample_id"), names(kmet_raw))
  if (length(duplicate_meta_cols) > 0) {
    kmet_raw <- kmet_raw[, setdiff(names(kmet_raw), duplicate_meta_cols), drop = FALSE]
  }
  kmet_df <- merge(metadata[, meta_cols_for_kmet, drop = FALSE], kmet_raw, by = "sample_id", all.y = TRUE, sort = FALSE)
  if ("sample_index" %in% names(kmet_df)) kmet_df <- kmet_df[order(kmet_df$sample_index), , drop = FALSE]
  for (col in c("sample_label", "mark", "brand", "expected_ptm", "use_kmetstat", "peak_class")) {
    if (!col %in% names(kmet_df)) kmet_df[[col]] <- NA_character_
  }
  kmet_df$sample_label <- clean_text(kmet_df$sample_label)
  kmet_df$sample_label <- ifelse(is.na(kmet_df$sample_label), kmet_df$sample_id, kmet_df$sample_label)
  kmet_df$sample_y <- sample_y(kmet_df$sample_label)
  numeric_cols <- c("total_trimmed_read_ends", "total_barcode_read_ends", "pct_total_barcode_read_ends", "scale_support", "scale_effective")
  for (col in intersect(numeric_cols, names(kmet_df))) kmet_df[[col]] <- safe_num(kmet_df[[col]])
  write_tsv(kmet_df, "05_kmetstat_summary.tsv")

  # Scaling and normalized fragment-count QC.
  dedup_totals_for_kmet <- fragment_total_df[fragment_total_df$type == "dedup", c("sample_id", "fragment_total_from_qc"), drop = FALSE]
  kmet_scaling <- merge(kmet_df, dedup_totals_for_kmet, by = "sample_id", all.x = TRUE, sort = FALSE)
  if ("sample_index" %in% names(kmet_scaling)) kmet_scaling <- kmet_scaling[order(kmet_scaling$sample_index), , drop = FALSE]
  kmet_scaling$kmetstat_normalized_fragment_count <- safe_num(kmet_scaling$fragment_total_from_qc) * safe_num(kmet_scaling$scale_effective)
  write_tsv(kmet_scaling[, intersect(c("sample_id", "sample_label", "mark", "brand", "expected_ptm", "use_kmetstat", "pct_total_barcode_read_ends", "scale_support", "scale_effective", "fragment_total_from_qc", "kmetstat_normalized_fragment_count"), names(kmet_scaling)), drop = FALSE], "05b_kmetstat_scaling_normalized_fragments.tsv")

  kmet_scale_long <- do.call(rbind, list(
    data.frame(sample_id = kmet_scaling$sample_id, sample_label = kmet_scaling$sample_label, sample_y = sample_y(kmet_scaling$sample_label), mark = kmet_scaling$mark, metric = "Spike-in support (% barcode-positive read ends)", value = kmet_scaling$pct_total_barcode_read_ends, value_label = format_pct(kmet_scaling$pct_total_barcode_read_ends, 2), stringsAsFactors = FALSE),
    data.frame(sample_id = kmet_scaling$sample_id, sample_label = kmet_scaling$sample_label, sample_y = sample_y(kmet_scaling$sample_label), mark = kmet_scaling$mark, metric = "Support-derived scale factor", value = kmet_scaling$scale_support, value_label = ifelse(is.na(kmet_scaling$scale_support), "", sprintf("%.2f", kmet_scaling$scale_support)), stringsAsFactors = FALSE),
    data.frame(sample_id = kmet_scaling$sample_id, sample_label = kmet_scaling$sample_label, sample_y = sample_y(kmet_scaling$sample_label), mark = kmet_scaling$mark, metric = "Effective scale factor used for BigWig", value = kmet_scaling$scale_effective, value_label = ifelse(is.na(kmet_scaling$scale_effective), "", sprintf("%.2f", kmet_scaling$scale_effective)), stringsAsFactors = FALSE),
    data.frame(sample_id = kmet_scaling$sample_id, sample_label = kmet_scaling$sample_label, sample_y = sample_y(kmet_scaling$sample_label), mark = kmet_scaling$mark, metric = "KMetStat-normalized dedup fragments", value = kmet_scaling$kmetstat_normalized_fragment_count, value_label = format_m(kmet_scaling$kmetstat_normalized_fragment_count), stringsAsFactors = FALSE)
  ))
  kmet_scale_long$metric <- factor(kmet_scale_long$metric, levels = c("Spike-in support (% barcode-positive read ends)", "Support-derived scale factor", "Effective scale factor used for BigWig", "KMetStat-normalized dedup fragments"))
  if (any(!is.na(kmet_scale_long$value))) {
    p <- ggplot(kmet_scale_long, aes(y = sample_y, x = value, fill = mark)) +
      geom_col(na.rm = TRUE) +
      geom_text(aes(label = value_label), hjust = -0.08, size = BASE_SIZE / 4.0, na.rm = TRUE) +
      facet_wrap(~ metric, scales = "free_x", ncol = 2) +
      scale_x_continuous(expand = expansion(mult = c(0, 0.25))) +
      base_theme() +
      labs(y = NULL, x = NULL, fill = "Mark", title = "KMetStat spike-in scaling and normalized fragment count") +
      theme(legend.position = "bottom")
    save_pdf(p, "05b_kmetstat_scaling_and_normalized_fragments.pdf", width = 16, height = plot_height(extra = 4) * 1.35)
  }

  if (nonempty_file(BARCODES_FILE)) {
    barcodes <- read_tsv(BARCODES_FILE)
    target_cols <- unique(barcodes$target)
    target_cols <- target_cols[target_cols %in% names(kmet_df)]
  } else {
    known <- c(sample_meta_cols(), "display_name", "kmetstat_status", "source_file",
               "total_trimmed_read_ends", "total_barcode_read_ends", "pct_total_barcode_read_ends", "scale_support", "scale_effective")
    target_cols <- setdiff(names(kmet_df), known)
  }

  if (length(target_cols) >= 2) {
    count_mat <- as.matrix(kmet_df[, target_cols, drop = FALSE])
    storage.mode(count_mat) <- "numeric"
    rownames(count_mat) <- kmet_df$sample_label
    count_mat[is.na(count_mat)] <- 0
    total <- rowSums(count_mat)

    expected <- clean_text(kmet_df$expected_ptm)
    on_target_norm_pct <- matrix(NA_real_, nrow = nrow(count_mat), ncol = ncol(count_mat), dimnames = dimnames(count_mat))
    denominator_used <- rep(NA_character_, nrow(count_mat))
    denominator_count <- rep(NA_real_, nrow(count_mat))
    denominator_mode <- rep(NA_character_, nrow(count_mat))

    for (i in seq_len(nrow(count_mat))) {
      exp_i <- expected[i]
      has_expected_target <- !is.na(exp_i) && !(tolower(exp_i) %in% c("none", "igg", "control")) && exp_i %in% colnames(count_mat)
      if (has_expected_target && count_mat[i, exp_i] > 0) {
        denom <- count_mat[i, exp_i]
        on_target_norm_pct[i, ] <- count_mat[i, ] / denom * 100
        denominator_used[i] <- exp_i
        denominator_count[i] <- denom
        denominator_mode[i] <- "expected_ptm_count"
      } else {
        denom <- sum(count_mat[i, ], na.rm = TRUE)
        on_target_norm_pct[i, ] <- if (denom > 0) count_mat[i, ] / denom * 100 else NA_real_
        denominator_used[i] <- ifelse(is.na(exp_i), "none_or_missing", exp_i)
        denominator_count[i] <- denom
        denominator_mode[i] <- "total_barcode_count_for_none_control"
      }
    }

    kmet_denoms <- data.frame(sample_id = kmet_df$sample_id, sample_label = kmet_df$sample_label, expected_ptm = expected, denominator_mode = denominator_mode, denominator_used = denominator_used, denominator_count = denominator_count, stringsAsFactors = FALSE)
    write_tsv(kmet_denoms, "07_kmetstat_epicypher_denominators.tsv")
    write_matrix_tsv(on_target_norm_pct, "07_kmetstat_epicypher_on_target_percent_uncapped.tsv")

    specificity_rows <- list()
    for (i in seq_len(nrow(on_target_norm_pct))) {
      exp_i <- expected[i]
      off <- on_target_norm_pct[i, ]
      if (!is.na(exp_i) && exp_i %in% names(off)) off <- off[names(off) != exp_i]
      max_off <- if (all(is.na(off))) NA_real_ else max(off, na.rm = TRUE)
      max_name <- if (all(is.na(off))) NA_character_ else names(off)[which.max(ifelse(is.na(off), -Inf, off))]
      sum_off <- sum(off, na.rm = TRUE)
      specificity_rows[[length(specificity_rows) + 1]] <- data.frame(sample_id = kmet_df$sample_id[i], sample_label = kmet_df$sample_label[i], expected_ptm = exp_i, max_off_target_ptm = max_name, max_off_target_percent = max_off, sum_off_target_percent = sum_off, off_targets_ge_10_percent = sum(off >= 10, na.rm = TRUE), off_targets_ge_20_percent = sum(off >= 20, na.rm = TRUE), stringsAsFactors = FALSE)
    }
    specificity_summary <- do.call(rbind, specificity_rows)
    write_tsv(specificity_summary, "07_kmetstat_specificity_summary.tsv")

    # Column and row order follow the SNAP-CUTANA K-MetStat panel order.
    panel_order_present <- kmet_panel_order[kmet_panel_order %in% colnames(on_target_norm_pct)]
    extra_targets <- setdiff(colnames(on_target_norm_pct), panel_order_present)
    col_order <- c(panel_order_present, extra_targets)
    col_families <- vapply(col_order, ptm_family, character(1))
    col_gaps <- which(col_families[-length(col_families)] != col_families[-1])

    row_group <- ifelse(is.na(expected), "IgG/none", expected)
    row_group[tolower(row_group) %in% c("none", "igg", "control")] <- "IgG/none"
    group_order <- c("IgG/none", kmet_panel_order, setdiff(unique(row_group), c("IgG/none", kmet_panel_order)))
    group_rank <- match(row_group, group_order)
    row_order <- order(group_rank, kmet_df$sample_index)

    heat_mat <- on_target_norm_pct[row_order, col_order, drop = FALSE]
    heat_mat_plot <- heat_mat
    if (CAP_KMET_HEATMAP) heat_mat_plot <- pmin(heat_mat_plot, 100)
    heat_max <- if (CAP_KMET_HEATMAP) 100 else max(100, ceiling(max(heat_mat_plot, na.rm = TRUE)))
    # Epicypher-style color scale for antibody specificity.
    # This is not a hard threshold. It is a continuous scale with 20% as the
    # visual pivot: low/off-target signal is yellow-orange, ~20% is a muted
    # yellow/olive transition, and stronger signal moves progressively to blue.
    if (heat_max <= 20) {
      heat_colors <- c("#F2B701", "#9DB9E8")
      heat_values <- c(0, 1)
    } else {
      heat_colors <- c("#F2B701", "#9DB9E8", "#2B8CBE")
      heat_values <- c(0, min(30 / heat_max, 1), 1)
    }

    plot_long <- as.data.frame(as.table(heat_mat_plot), stringsAsFactors = FALSE)
    colnames(plot_long) <- c("sample_label", "target", "percent")
    plot_long$sample_label <- factor(plot_long$sample_label, levels = rev(rownames(heat_mat_plot)))
    plot_long$target <- factor(plot_long$target, levels = colnames(heat_mat_plot))
    row_group_map <- setNames(row_group[row_order], rownames(heat_mat_plot))
    plot_long$expected_group <- row_group_map[as.character(plot_long$sample_label)]
    plot_long$expected_group <- factor(plot_long$expected_group, levels = group_order[group_order %in% row_group[row_order]])
    p <- ggplot(plot_long, aes(x = target, y = sample_label, fill = percent)) +
      geom_tile(color = "white", linewidth = 0.2) +
      facet_grid(expected_group ~ ., scales = "free_y", space = "free_y") +
      scale_fill_gradientn(colors = heat_colors, values = heat_values, limits = c(0, heat_max), breaks = c(0, 20, 40, 60, 80, 100), name = "% On-target") +
      base_theme() +
      labs(x = "SNAP-CUTANA K-MetStat panel nucleosomes", y = "Antibodies / samples", title = "KMetStat specificity grouped by expected PTM") +
      theme(axis.text.x = element_text(angle = 55, hjust = 1), strip.text.y = element_text(angle = 0, face = "bold"), legend.position = "right")
    save_pdf(p, "07b_kmetstat_epicypher_grouped_tile_heatmap.pdf", width = 15, height = plot_height(nrow(heat_mat_plot), extra = 4))
  }
}

# -----------------------------
# 9. Peak counts, widths, and caller discovery
# -----------------------------
canonical_peak_set <- function(filename, sample_id) {
  b <- basename(filename)
  b <- sub(paste0("^", sample_id, "_"), "", b)
  if (grepl("narrowPeak$", b)) {
    b <- sub("_peaks\\.narrowPeak$", "", b)
    b <- sub("\\.narrowPeak$", "", b)
    b <- sub("^macs2_peak_", "macs2_", b)
    return(b)
  }
  if (grepl("broadPeak$", b)) {
    b <- sub("_peaks\\.broadPeak$", "", b)
    b <- sub("\\.broadPeak$", "", b)
    b <- sub("^macs2_peak_", "macs2_", b)
    return(b)
  }
  if (grepl("_seacr_.*\\.bed$", b)) {
    b <- sub("\\.bed$", "", b)
    b <- sub(paste0("^", sample_id, "_"), "", b)
    b <- gsub("\\.", "_", b)
    return(b)
  }
  sub("\\.bed$|\\.narrowPeak$|\\.broadPeak$", "", b)
}

peak_family_from_set <- function(peak_set) {
  ifelse(grepl("^macs2", peak_set, ignore.case = TRUE), "MACS2",
         ifelse(grepl("^seacr", peak_set, ignore.case = TRUE), "SEACR", "Other"))
}

discover_peak_files <- function(sample_id) {
  rows <- list()
  macs2_dir <- file.path(ANALYSIS_ROOT, sample_id, "macs2")
  if (dir.exists(macs2_dir)) {
    files <- list.files(macs2_dir, pattern = "(narrowPeak|broadPeak)$", full.names = TRUE)
    files <- files[file.exists(files)]
    for (f in files) {
      ps <- canonical_peak_set(f, sample_id)
      rows[[length(rows) + 1]] <- data.frame(sample_id = sample_id, peak_set = ps, peak_family = peak_family_from_set(ps), peak_file = f, stringsAsFactors = FALSE)
    }
  }
  seacr_dir <- file.path(ANALYSIS_ROOT, sample_id, "seacr")
  if (dir.exists(seacr_dir)) {
    files <- list.files(seacr_dir, pattern = "\\.bed$", full.names = TRUE)
    files <- files[file.exists(files)]
    for (f in files) {
      ps <- canonical_peak_set(f, sample_id)
      rows[[length(rows) + 1]] <- data.frame(sample_id = sample_id, peak_set = ps, peak_family = peak_family_from_set(ps), peak_file = f, stringsAsFactors = FALSE)
    }
  }
  if (length(rows) == 0) return(NULL)
  do.call(rbind, rows)
}

read_peak_file <- function(path) {
  if (!nonempty_file(path)) return(NULL)
  df <- try(read.delim(path, sep = "\t", header = FALSE, quote = "", comment.char = "", check.names = FALSE), silent = TRUE)
  if (inherits(df, "try-error") || nrow(df) == 0 || ncol(df) < 3) return(NULL)
  out <- data.frame(chrom = df[[1]], start = safe_num(df[[2]]), end = safe_num(df[[3]]), stringsAsFactors = FALSE)
  out <- out[!is.na(out$start) & !is.na(out$end) & out$end > out$start, ]
  if (nrow(out) == 0) return(NULL)
  out
}

peak_file_table_list <- lapply(SAMPLE_IDS, discover_peak_files)
peak_file_table_list <- peak_file_table_list[!vapply(peak_file_table_list, is.null, logical(1))]
peak_file_table <- if (length(peak_file_table_list) > 0) do.call(rbind, peak_file_table_list) else data.frame(sample_id = character(), peak_set = character(), peak_family = character(), peak_file = character(), stringsAsFactors = FALSE)

if (!identical(PEAK_SETS, "auto") && nrow(peak_file_table) > 0) {
  peak_file_table <- peak_file_table[peak_file_table$peak_set %in% PEAK_SETS, , drop = FALSE]
}

peak_sets_order <- sort_peak_sets(unique(peak_file_table$peak_set))
peak_rows <- list()
peak_width_rows <- list()
peak_width_summary_rows <- list()

if (length(peak_sets_order) > 0) {
  for (s in SAMPLE_IDS) {
    for (ps in peak_sets_order) {
      candidate <- peak_file_table$peak_file[peak_file_table$sample_id == s & peak_file_table$peak_set == ps]
      path <- if (length(candidate) > 0) candidate[1] else NA_character_
      family <- peak_family_from_set(ps)
      peaks <- read_peak_file(path)
      n <- if (is.null(peaks)) ifelse(!is.na(path) && file.exists(path), 0L, NA_integer_) else nrow(peaks)
      widths <- if (is.null(peaks)) numeric(0) else peaks$end - peaks$start
      med_width <- if (length(widths) == 0) NA_real_ else median(widths, na.rm = TRUE)
      peak_rows[[length(peak_rows) + 1]] <- data.frame(sample_id = s, peak_set = ps, peak_family = family, peak_file = path, peak_count = n, median_peak_width = med_width, stringsAsFactors = FALSE)
      if (length(widths) > 0) {
        peak_width_summary_rows[[length(peak_width_summary_rows) + 1]] <- data.frame(sample_id = s, peak_set = ps, peak_family = family, n_widths = length(widths), width_mean = mean(widths), width_q10 = as.numeric(stats::quantile(widths, 0.10)), width_median = median(widths), width_q90 = as.numeric(stats::quantile(widths, 0.90)), stringsAsFactors = FALSE)
        if (length(widths) > MAX_WIDTHS_PER_PEAKSET_SAMPLE) widths_plot <- sample(widths, MAX_WIDTHS_PER_PEAKSET_SAMPLE) else widths_plot <- widths
        peak_width_rows[[length(peak_width_rows) + 1]] <- data.frame(sample_id = s, peak_set = ps, peak_family = family, peak_width = widths_plot, stringsAsFactors = FALSE)
      }
    }
  }
}

if (length(peak_rows) > 0) {
  peak_df <- do.call(rbind, peak_rows)
  peak_df <- add_metadata(peak_df, all.x = FALSE, all.y = TRUE)
  peak_df$sample_y <- sample_y(peak_df$sample_label)
  peak_df$peak_family <- factor(peak_df$peak_family, levels = c("MACS2", "SEACR", "Other"))
  peak_df$peak_set <- factor(peak_df$peak_set, levels = peak_sets_order)
  peak_df$peak_set_label <- factor(peak_set_label(peak_df$peak_set), levels = peak_set_label(peak_sets_order))
  peak_df$peak_class_plot <- factor(peak_class_label(peak_df$peak_class),
                                    levels = unique(peak_class_label(metadata$peak_class)))
  peak_df$peak_count_label <- format_count_short(peak_df$peak_count)
  write_tsv(peak_df, "08_peak_counts_and_widths.tsv")

  if (any(!is.na(peak_df$peak_count))) {
    # MACS2 and SEACR can differ by orders of magnitude, so write separate PDFs
    # while preserving one adaptive code path for any future peak-calling variants.
    peak_families_for_plot <- c("MACS2", "SEACR", "Other")
    peak_families_for_plot <- c(peak_families_for_plot[peak_families_for_plot %in% as.character(unique(peak_df$peak_family))],
                                setdiff(as.character(unique(peak_df$peak_family)), peak_families_for_plot))
    peak_families_for_plot <- peak_families_for_plot[!is.na(peak_families_for_plot) & nzchar(peak_families_for_plot)]
    for (fam in peak_families_for_plot) {
      sub_df <- peak_df[as.character(peak_df$peak_family) == fam & !is.na(peak_df$peak_count), , drop = FALSE]
      if (nrow(sub_df) == 0) next
      fam_sets <- sort_peak_sets(unique(as.character(sub_df$peak_set)))
      sub_df$peak_set_label <- factor(peak_set_label(sub_df$peak_set), levels = peak_set_label(fam_sets))
      p <- ggplot(sub_df, aes(y = sample_y, x = peak_count, fill = peak_set_label)) +
        geom_col(position = peak_dodge(), width = 0.75, na.rm = TRUE) +
        geom_text(aes(label = peak_count_label), position = peak_dodge(),
                  hjust = -0.08, size = BASE_SIZE / 4.2, na.rm = TRUE) +
        facet_grid(peak_class_plot ~ ., scales = "free_y", space = "free_y") +
        scale_x_continuous(expand = expansion(mult = c(0, 0.35))) +
        base_theme() +
        labs(y = NULL, x = "Peak count", fill = "Peak set", title = paste("Peak counts:", fam),
             subtitle = "Peak sets are ordered biologically; labels show peak counts") +
        guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
        theme(legend.position = "bottom", strip.text.y = element_text(angle = 0, face = "bold"))
      out_name <- paste0("08a_peak_counts_", tolower(fam), ".pdf")
      save_pdf(p, out_name, width = 16, height = plot_height(length(unique(sub_df$sample_label)), extra = 5))
    }
  }

  if (length(peak_width_summary_rows) > 0) {
    peak_width_summary <- do.call(rbind, peak_width_summary_rows)
    peak_width_summary <- add_metadata(peak_width_summary, all.x = FALSE, all.y = TRUE)
    write_tsv(peak_width_summary, "08b_peak_width_summary.tsv")
  }

  if (length(peak_width_rows) > 0) {
    peak_width_df <- do.call(rbind, peak_width_rows)
    peak_width_df <- add_metadata(peak_width_df, all.x = FALSE, all.y = TRUE)
    peak_width_df$sample_y <- sample_y(peak_width_df$sample_label)
    peak_width_df$sample_x <- sample_x(peak_width_df$sample_label)
    peak_width_df$peak_set <- factor(peak_width_df$peak_set, levels = peak_sets_order)
    peak_width_df$peak_set_label <- factor(peak_set_label(peak_width_df$peak_set), levels = peak_set_label(peak_sets_order))
    peak_width_df$peak_class_plot <- factor(peak_class_label(peak_width_df$peak_class),
                                            levels = unique(peak_class_label(metadata$peak_class)))
    write_tsv(peak_width_df, "08c_peak_widths_long_sampled_for_plot.tsv")
    # Plot peak widths per sample rather than per mark. This keeps biological/technical
    # antibody variants separate (for example H3K27me3_Epi versus H3K27me3_ActMot)
    # instead of merging them into one H3K27me3 violin.
    p <- ggplot(peak_width_df, aes(x = sample_x, y = peak_width, fill = mark)) +
      geom_violin(trim = FALSE, na.rm = TRUE) +
      facet_grid(peak_class_plot ~ peak_set_label, scales = "free_x", space = "free_x") +
      scale_y_continuous(trans = "log10", breaks = c(100, 400, 1000, 3000, 10000, 22000, 100000)) +
      base_theme() +
      labs(x = NULL, y = "Width of peaks (bp, log10 scale)", fill = "Mark", title = "Peak width distribution by sample") +
      theme(legend.position = "bottom", axis.text.x = element_text(angle = 45, hjust = 1), strip.text.y = element_text(angle = 0, face = "bold"))
    n_peak_width_samples <- length(unique(peak_width_df$sample_label))
    save_pdf(p, "08b_peak_width_distribution_violin.pdf", width = max(16, 1.25 * n_peak_width_samples, 2.9 * length(peak_sets_order)), height = plot_height(extra = 5))
  }
}

# -----------------------------
# 10. Optional peak-overlap reproducibility
# -----------------------------
have_granges <- all(vapply(c("GenomicRanges", "IRanges"), requireNamespace, logical(1), quietly = TRUE))
peak_gr_cache <- new.env(parent = emptyenv())
get_peak_gr <- function(sample_id, peak_set) {
  key <- paste(sample_id, peak_set, sep = "||")
  if (exists(key, envir = peak_gr_cache, inherits = FALSE)) return(get(key, envir = peak_gr_cache, inherits = FALSE))
  f <- peak_file_table$peak_file[peak_file_table$sample_id == sample_id & peak_file_table$peak_set == peak_set]
  f <- if (length(f) > 0) f[1] else NA_character_

  # Distinguish a truly missing file from an intentionally empty placeholder
  # peak file. Phase-2 writes empty peak files for IgG/control samples. Those
  # should behave like empty peak sets in Jaccard calculations rather than as
  # missing data, otherwise clustering can fail on all-NA rows/columns.
  if (is.na(f) || !file.exists(f)) {
    gr <- NULL
  } else if (!nonempty_file(f)) {
    gr <- GenomicRanges::GRanges()
  } else {
    peaks <- read_peak_file(f)
    gr <- if (is.null(peaks)) GenomicRanges::GRanges() else GenomicRanges::reduce(bed_to_granges(peaks), ignore.strand = TRUE)
  }
  assign(key, gr, envir = peak_gr_cache)
  gr
}

jaccard_bp <- function(gr1, gr2) {
  # NULL means the file/set was missing. Empty GRanges means the peak caller ran
  # but returned no peaks. For QC plotting, empty vs non-empty is zero overlap;
  # empty vs empty is treated as 1 on the diagonal/exact-empty-set comparison.
  if (is.null(gr1) || is.null(gr2)) return(NA_real_)
  if (length(gr1) == 0 && length(gr2) == 0) return(1.0)
  if (length(gr1) == 0 || length(gr2) == 0) return(0.0)
  inter <- GenomicRanges::intersect(gr1, gr2, ignore.strand = TRUE)
  uni <- GenomicRanges::union(gr1, gr2, ignore.strand = TRUE)
  denom <- sum(IRanges::width(uni))
  if (denom <= 0) return(NA_real_)
  sum(IRanges::width(inter)) / denom
}

safe_jaccard_hclust <- function(mat) {
  # pheatmap's internal hclust fails if a matrix contains NA/Inf. We still want
  # NA cells to be visible in the plotted matrix, so only the clustering copy is
  # made finite. Missing peak sets are treated as zero similarity for ordering.
  if (is.null(mat) || nrow(mat) < 2 || ncol(mat) < 2) return(FALSE)
  m <- as.matrix(mat)
  storage.mode(m) <- "numeric"
  m[!is.finite(m)] <- 0
  m[m < 0] <- 0
  m[m > 1] <- 1
  diag(m) <- 1
  d <- as.dist(1 - m)
  if (any(!is.finite(d))) return(FALSE)
  tryCatch(stats::hclust(d, method = "complete"), error = function(e) FALSE)
}

if (DO_PEAK_OVERLAP && have_granges && nrow(peak_file_table) > 0 && length(peak_sets_order) > 0) {
  suppressPackageStartupMessages({ library(GenomicRanges); library(IRanges) })

  peak_overlap_metadata <- metadata[!is_control_like(metadata$mark, metadata$expected_ptm), , drop = FALSE]
  if (nrow(peak_overlap_metadata) == 0) peak_overlap_metadata <- metadata
  PEAK_OVERLAP_SAMPLE_IDS <- peak_overlap_metadata$sample_id
  PEAK_OVERLAP_SAMPLE_LABELS <- peak_overlap_metadata$sample_label

  # Same peak set across non-control samples: useful for biological/technical reproducibility.
  # This is a base-pair Jaccard overlap of reduced peak intervals:
  # intersection_bp / union_bp. It is analogous in spirit to the bin-count
  # correlation heatmap, but uses called genomic peak intervals rather than
  # binned fragment counts.
  overlap_rows <- list()
  for (ps in peak_sets_order) {
    for (i in seq_along(PEAK_OVERLAP_SAMPLE_IDS)) {
      for (j in seq_along(PEAK_OVERLAP_SAMPLE_IDS)) {
        gr1 <- get_peak_gr(PEAK_OVERLAP_SAMPLE_IDS[i], ps)
        gr2 <- get_peak_gr(PEAK_OVERLAP_SAMPLE_IDS[j], ps)
        overlap_rows[[length(overlap_rows) + 1]] <- data.frame(peak_set = ps, sample_id_1 = PEAK_OVERLAP_SAMPLE_IDS[i], sample_id_2 = PEAK_OVERLAP_SAMPLE_IDS[j], jaccard_bp = jaccard_bp(gr1, gr2), stringsAsFactors = FALSE)
      }
    }
  }
  if (length(overlap_rows) > 0) {
    overlap_df <- do.call(rbind, overlap_rows)
    overlap_df$sample_label_1 <- setNames(metadata$sample_label, metadata$sample_id)[overlap_df$sample_id_1]
    overlap_df$sample_label_2 <- setNames(metadata$sample_label, metadata$sample_id)[overlap_df$sample_id_2]
    overlap_df$peak_set_label <- peak_set_label(overlap_df$peak_set)
    write_tsv(overlap_df, "10a_peak_reproducibility_jaccard_by_peakset.tsv")

    pdf_path <- file.path(PLOTS_DIR, "10a_peak_reproducibility_jaccard_by_peakset.pdf")
    grDevices::pdf(pdf_path, width = max(8, 0.55 * length(PEAK_OVERLAP_SAMPLE_LABELS) + 5), height = max(7, 0.55 * length(PEAK_OVERLAP_SAMPLE_LABELS) + 4), paper = "special", onefile = TRUE)
    for (ps in peak_sets_order) {
      sub <- overlap_df[overlap_df$peak_set == ps, , drop = FALSE]
      mat <- matrix(NA_real_, nrow = length(PEAK_OVERLAP_SAMPLE_LABELS), ncol = length(PEAK_OVERLAP_SAMPLE_LABELS), dimnames = list(PEAK_OVERLAP_SAMPLE_LABELS, PEAK_OVERLAP_SAMPLE_LABELS))
      for (ii in seq_len(nrow(sub))) mat[sub$sample_label_2[ii], sub$sample_label_1[ii]] <- sub$jaccard_bp[ii]
      hc <- safe_jaccard_hclust(mat)
      # pheatmap handles the display; safe_jaccard_hclust avoids failures when
      # one peak set has empty or missing files for some samples.
      pheatmap::pheatmap(
        mat,
        main = paste0("Peak overlap reproducibility: ", peak_set_label(ps)),
        color = grDevices::colorRampPalette(c("white", "steelblue"))(100),
        breaks = seq(0, 1, length.out = 101),
        border_color = "grey90",
        cluster_rows = hc,
        cluster_cols = hc,
        fontsize = BASE_SIZE * 0.70,
        fontsize_number = BASE_SIZE * 0.72,
        display_numbers = if (nrow(mat) <= 24) TRUE else FALSE,
        number_format = "%.2f",
        na_col = "grey90"
      )
    }
    grDevices::dev.off()
    message("Wrote ", pdf_path)
  }

  # Peak-set comparison within each sample. This QC asks whether different peak
  # callers/settings for the same sample identify the same genomic intervals.
  within_rows <- list()
  for (s in PEAK_OVERLAP_SAMPLE_IDS) {
    for (i in seq_along(peak_sets_order)) {
      for (j in seq_along(peak_sets_order)) {
        gr1 <- get_peak_gr(s, peak_sets_order[i])
        gr2 <- get_peak_gr(s, peak_sets_order[j])
        within_rows[[length(within_rows) + 1]] <- data.frame(sample_id = s, peak_set_1 = peak_sets_order[i], peak_set_2 = peak_sets_order[j], jaccard_bp = jaccard_bp(gr1, gr2), stringsAsFactors = FALSE)
      }
    }
  }
  if (length(within_rows) > 0) {
    within_df <- do.call(rbind, within_rows)
    within_df$sample_label <- setNames(metadata$sample_label, metadata$sample_id)[within_df$sample_id]
    within_df$peak_set_1_label <- peak_set_label(within_df$peak_set_1)
    within_df$peak_set_2_label <- peak_set_label(within_df$peak_set_2)
    write_tsv(within_df, "10b_peakset_overlap_within_sample_jaccard.tsv")

    pdf_path <- file.path(PLOTS_DIR, "10b_peakset_overlap_within_sample_jaccard_heatmaps.pdf")
    grDevices::pdf(pdf_path, width = max(8, 0.55 * length(peak_sets_order) + 5), height = max(7, 0.55 * length(peak_sets_order) + 4), paper = "special", onefile = TRUE)
    for (s in PEAK_OVERLAP_SAMPLE_IDS) {
      lab <- setNames(metadata$sample_label, metadata$sample_id)[s]
      sub <- within_df[within_df$sample_id == s, , drop = FALSE]
      mat <- matrix(NA_real_, nrow = length(peak_sets_order), ncol = length(peak_sets_order),
                    dimnames = list(peak_set_label(peak_sets_order), peak_set_label(peak_sets_order)))
      for (ii in seq_len(nrow(sub))) mat[peak_set_label(sub$peak_set_2[ii]), peak_set_label(sub$peak_set_1[ii])] <- sub$jaccard_bp[ii]
      pheatmap::pheatmap(
        mat,
        main = paste0("Peak-caller overlap within sample: ", lab),
        color = grDevices::colorRampPalette(c("white", "steelblue"))(100),
        breaks = seq(0, 1, length.out = 101),
        border_color = "grey90",
        cluster_rows = FALSE,
        cluster_cols = FALSE,
        fontsize = BASE_SIZE * 0.70,
        fontsize_number = BASE_SIZE * 0.60,
        display_numbers = if (nrow(mat) <= 24) TRUE else FALSE,
        number_format = "%.2f",
        na_col = "grey90"
      )
    }
    grDevices::dev.off()
    message("Wrote ", pdf_path)
  }
} else if (DO_PEAK_OVERLAP && !have_granges) {
  message("Skipping peak-overlap reproducibility because GenomicRanges/IRanges are not installed.")
}

# -----------------------------
# 11. Optional FRiP using BAM files and chromVAR
# -----------------------------
get_frip_bam <- function(sample_id) {
  file.path(ANALYSIS_ROOT, sample_id, "samtools_keep_mapped_reads", paste0(sample_id, "_mapped_pairs_bowtie2.bam.sorted_coord.bam"))
}

if (DO_FRIP) {
  suppressPackageStartupMessages({
    library(chromVAR)
    library(GenomicRanges)
    library(IRanges)
    library(SummarizedExperiment)
  })

  frip_peak_sets <- if (identical(FRIP_PEAK_SETS, "auto")) peak_sets_order else sort_peak_sets(FRIP_PEAK_SETS)
  if (length(frip_peak_sets) == 0) {
    message("Skipping FRiP: no peak sets were discovered.")
  } else {
    dedup_totals <- fragment_total_df[fragment_total_df$type == "dedup", c("sample_id", "fragment_total_from_qc"), drop = FALSE]
    names(dedup_totals)[names(dedup_totals) == "fragment_total_from_qc"] <- "dedup_mapped_fragments_from_fragmentLen"
    denom_df <- merge(picard_df[, c("sample_id", "unique_fragments_picard")], bowtie_df[, c("sample_id", "mapped_fragments_concordant")], by = "sample_id", all = TRUE)
    denom_df <- merge(denom_df, dedup_totals, by = "sample_id", all.x = TRUE)
    denom_df$frip_denominator <- NA_real_
    denom_df$frip_denominator_mode <- NA_character_
    use_qc <- !is.na(denom_df$dedup_mapped_fragments_from_fragmentLen) & denom_df$dedup_mapped_fragments_from_fragmentLen > 0
    denom_df$frip_denominator[use_qc] <- denom_df$dedup_mapped_fragments_from_fragmentLen[use_qc]
    denom_df$frip_denominator_mode[use_qc] <- "fragmentLen_dedupMapped_total"
    use_picard <- !use_qc & !is.na(denom_df$unique_fragments_picard) & denom_df$unique_fragments_picard > 0
    denom_df$frip_denominator[use_picard] <- denom_df$unique_fragments_picard[use_picard]
    denom_df$frip_denominator_mode[use_picard] <- "picard_unique_fragments_estimate"
    use_bowtie <- !use_qc & !use_picard & !is.na(denom_df$mapped_fragments_concordant) & denom_df$mapped_fragments_concordant > 0
    denom_df$frip_denominator[use_bowtie] <- denom_df$mapped_fragments_concordant[use_bowtie]
    denom_df$frip_denominator_mode[use_bowtie] <- "bowtie2_concordant_mapped_fragments"

    frip_rows <- list()
    for (s in SAMPLE_IDS) {
      bam <- get_frip_bam(s)
      denom <- denom_df$frip_denominator[match(s, denom_df$sample_id)]
      denom_mode <- denom_df$frip_denominator_mode[match(s, denom_df$sample_id)]
      for (ps in frip_peak_sets) {
        path <- peak_file_table$peak_file[peak_file_table$sample_id == s & peak_file_table$peak_set == ps]
        path <- if (length(path) > 0) path[1] else NA_character_
        peaks <- read_peak_file(path)
        row <- data.frame(sample_id = s, peak_set = ps, peak_family = peak_family_from_set(ps), bam_file = bam, peak_file = path, frip_denominator = denom, denominator_mode = denom_mode, fragments_in_peaks = NA_real_, frip_percent = NA_real_, frip_status = "not_run", stringsAsFactors = FALSE)
        if (!nonempty_file(bam)) {
          row$frip_status <- "missing_bam"
        } else if (is.null(peaks) || nrow(peaks) == 0) {
          row$frip_status <- "missing_or_empty_peak_file"
          row$fragments_in_peaks <- 0
          if (!is.na(denom) && denom > 0) row$frip_percent <- 0
        } else if (is.na(denom) || denom <= 0) {
          row$frip_status <- "missing_denominator"
        } else {
          peak_gr <- bed_to_granges(peaks)
          counts_obj <- try(chromVAR::getCounts(bam, peak_gr, paired = TRUE, by_rg = FALSE, format = "bam"), silent = TRUE)
          if (inherits(counts_obj, "try-error")) {
            row$frip_status <- paste0("chromVAR_error: ", as.character(counts_obj)[1])
          } else {
            cnt <- SummarizedExperiment::assay(counts_obj)
            row$fragments_in_peaks <- sum(cnt[, 1], na.rm = TRUE)
            row$frip_percent <- row$fragments_in_peaks / denom * 100
            row$frip_status <- "ok"
          }
        }
        frip_rows[[length(frip_rows) + 1]] <- row
      }
    }

    frip_df <- do.call(rbind, frip_rows)
    frip_df <- add_metadata(frip_df, all.x = FALSE, all.y = TRUE)
    frip_df$sample_y <- sample_y(frip_df$sample_label)
    frip_df$peak_family <- factor(frip_df$peak_family, levels = c("MACS2", "SEACR", "Other"))
    frip_df$peak_set <- factor(frip_df$peak_set, levels = frip_peak_sets)
    frip_df$peak_set_label <- factor(peak_set_label(frip_df$peak_set), levels = peak_set_label(frip_peak_sets))
    frip_df$peak_class_plot <- factor(peak_class_label(frip_df$peak_class),
                                      levels = unique(peak_class_label(metadata$peak_class)))
    frip_df$frip_label <- format_pct(frip_df$frip_percent, 1)
    write_tsv(frip_df, "09_frip_chromvar_summary.tsv")
    write.table(frip_df, file.path(FRIP_DIR, "09_frip_chromvar_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")

    if (any(!is.na(frip_df$frip_percent))) {
      frip_families_for_plot <- c("MACS2", "SEACR", "Other")
      frip_families_for_plot <- c(frip_families_for_plot[frip_families_for_plot %in% as.character(unique(frip_df$peak_family))],
                                  setdiff(as.character(unique(frip_df$peak_family)), frip_families_for_plot))
      frip_families_for_plot <- frip_families_for_plot[!is.na(frip_families_for_plot) & nzchar(frip_families_for_plot)]
      for (fam in frip_families_for_plot) {
        sub_df <- frip_df[as.character(frip_df$peak_family) == fam & !is.na(frip_df$frip_percent), , drop = FALSE]
        if (nrow(sub_df) == 0) next
        fam_sets <- sort_peak_sets(unique(as.character(sub_df$peak_set)))
        sub_df$peak_set_label <- factor(peak_set_label(sub_df$peak_set), levels = peak_set_label(fam_sets))
        p <- ggplot(sub_df, aes(y = sample_y, x = frip_percent, fill = peak_set_label)) +
          geom_col(position = peak_dodge(), width = 0.75, na.rm = TRUE) +
          geom_text(aes(label = frip_label), position = peak_dodge(),
                    hjust = -0.08, size = BASE_SIZE / 4.2, na.rm = TRUE) +
          facet_grid(peak_class_plot ~ ., scales = "free_y", space = "free_y") +
          scale_x_continuous(expand = expansion(mult = c(0, 0.30))) +
          base_theme() +
          labs(y = NULL, x = "FRiP (%)", fill = "Peak set", title = paste("FRiP from chromVAR::getCounts:", fam)) +
          guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
          theme(legend.position = "bottom", strip.text.y = element_text(angle = 0, face = "bold"))
        out_name <- paste0("09_frip_chromvar_", tolower(fam), ".pdf")
        save_pdf(p, out_name, width = 16, height = plot_height(length(unique(sub_df$sample_label)), extra = 5))
      }
    }
  }
}

message("Done. Main plots are in: ", PLOTS_DIR)
message("Main tables are in: ", TABLES_DIR)
