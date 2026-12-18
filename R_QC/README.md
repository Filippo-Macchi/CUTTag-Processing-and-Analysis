# Local R quality control (v5.12)

This is a **single shared set of three R scripts** for QC of CUT&Tag data from mouse, zebrafish and octopus.

## Files

- `CUTTag_QC_local_full_v5_12.R`: reads local BioSAILs workflow outputs and writes QC tables and PDF figures.
- `check_R_packages_for_CUTTag_QC_v5_12.R`: checks required R packages (`ggplot2`, `pheatmap`) and optional Bioconductor libraries.
- `run_CUTTag_QC_in_RStudio_v5_12.R`: an RStudio launcher with optional directory overrides and figure settings.

## Expected local input

The downloaded/extracted local QC bundle should include `sample_metadata.tsv` and a *single cohort* analysis folder containing each sample's BioSAILs outputs, plus `qc/` tables where available. `kmetstat_barcodes.tsv` is optional for barcode-level reference-label comparisons but must be supplied locally if you want these plots; it is intentionally excluded from the repository (see vendor documentation). The QC workflow reads the actual output files, so unavailable sections are omitted or reported as missing.

Example:

```text
Your_RStudio_Project/
  Input_Data/
    cuttag_qc_bundle/
      sample_metadata.tsv
      kmetstat_barcodes.tsv         # generated locally from vendor's barcode source
      analysis_my_cohort/
        sample_A/...
        sample_B/...
        qc/...
  Results/
    QC_report/
```

The QC bundle is an *analysis input* and is not included in this public repository. Do not commit private sample metadata, BAMs or sequencing files.

## RStudio

1. In RStudio, open your project and confirm `getwd()` is its root.
2. Keep the `R_QC/` folder from this repository available beside your `.Rproj` (or source the runner directly from the repository).
3. Source `R_QC/run_CUTTag_QC_in_RStudio_v5_12.R`.
4. The launcher looks for `Input_Data/cuttag_qc_bundle`, `cuttag_qc_bundle`, or the project root if `sample_metadata.tsv` is there. It then auto-detects the analysis folder from its contents.
5. If there is no match or multiple analysis folders (e.g. separate cohorts), set `INPUT_ROOT_OVERRIDE` and/or `ANALYSIS_ROOT_OVERRIDE` at the top of the launcher. You can use relative paths from the RStudio project root or full paths. `OUT_DIR_OVERRIDE` customizes the output location.

The uploaded RStudio launchers had `DO_FRIP <- TRUE`; this is kept as the default. **Set `DO_FRIP <- FALSE`** if the bundle lacks mapped BAMs or if chromVAR/GenomicRanges dependencies are not installed. `DO_PEAK_OVERLAP` can be disabled separately.

## Command line (any organism)

```bash
Rscript R_QC/check_R_packages_for_CUTTag_QC_v5_12.R
Rscript R_QC/CUTTag_QC_local_full_v5_12.R \
  --input-root ./Input_Data/cuttag_qc_bundle \
  --analysis-root ./Input_Data/cuttag_qc_bundle/analysis_my_cohort \
  --metadata ./Input_Data/cuttag_qc_bundle/sample_metadata.tsv \
  --out-dir ./Results/QC_report \
  --do-frip FALSE
```

`--analysis-root` may be omitted when the input bundle contains exactly one recognizable analysis folder. Set it explicitly if multiple cohorts are present. `--barcodes` can point to a locally created vendor barcode TSV. Run `Rscript R_QC/CUTTag_QC_local_full_v5_12.R --help` for further plotting options.

## Outputs

Outputs are written to `plots/`, `tables/` and `frip/` below the chosen report directory. Depending on available workflow outputs, these cover Bowtie2 read-depth/alignment, Picard duplicate and library-size estimates, fragment lengths, 500-bp fragment-count correlations, K-MetStat barcode-specificity and normalization summaries, and MACS2/SEACR peak metrics. Optional FRiP requires BAMs and Bioconductor packages. Peak-overlap analysis also needs suitable peak BEDs and GenomicRanges.

This is **local workflow QC**, use it on an extracted QC bundle; it does not modify the upstream BioSAILs YAML analyses.
