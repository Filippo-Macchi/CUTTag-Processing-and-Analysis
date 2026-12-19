# CUTTag-Processing-and-Analysis

**Scientific workflow archive for mouse, zebrafish and octopus CUT&Tag experiments**

**GitHub repository name:** `CUTTag-Processing-and-Analysis`.

Workflow development and implementation: **Filippo Macchi**, at Kirsten Sadler Edepli Laboratory, New York University Abu Dhabi (NYUAD). These organism- and cohort-specific workflows build on the BioSAILs workflow framework and established CUT&Tag analysis approaches. The development and implementation integrate K-MetStat spike-in barcode recovery and optional scaling, matched-IgG background comparisons, and complementary quality-control and visualization outputs.

This repository is intended principally as a **documented scientific code archive**. It contains directly readable, organism- and cohort-specific YAML files adapted from research workflows. It is not a hosted analysis platform or a promise of ongoing maintenance. The files preserve analytical commands but replace private computational paths and sequencing IDs; new users must edit a small number of global settings before running them.

## Development and scientific contributions

**Filippo Macchi** — workflow development, computational implementation, scientific integration and documentation (at Kirsten Sadler Edepli Laboratory, New York University Abu Dhabi).

The CUT&Tag-specific implementation includes:

- Development and integration of K-MetStat spike-in barcode recovery into sample-level quality control, antibody-specificity assessment and optional coverage scaling.
- Generation and comparison of unnormalized, RPKM-normalized and K-MetStat-scaled genome-wide BigWig signal tracks.
- Implementation of matched-IgG subtraction, non-negative background-corrected signal tracks and side-by-side sample/control visualizations, especially useful with non-model organism.
- Integration of complementary SEACR and MACS2 peak-calling strategies, including control-dependent and control-independent analyses.
- Expanded alignment, fragment-length, duplication, 500-bp fragment-count, gene-centered and peak-centered quality-control outputs for downstream R-based QC assessment.
- Adaptation and documentation of the three-phase workflow for mouse, zebrafish and octopus datasets.

## Methodological foundations and acknowledgments

**Workflow-management framework.** The YAML workflows run within [BioSAILs](https://github.com/biosails/BioSAILs), developed by Jillian Rowe and the NYUAD Bioinformatics Core. BioSAILs provides shared functionality integrating BioX::Workflow and HPC::Runner; this repository contains CUT&Tag-specific workflow definitions, not a fork or copy of the BioSAILs framework. See also the [NYUAD Bioinformatics Core](https://nyuad.nyu.edu/en/research/faculty-labs-and-projects/nyuad-cgsb/cgsb-cores/bioinformatics-core.html).

**CUT&Tag analytical foundation.** The processing strategy draws on the published [CUT&Tag Data Processing and Analysis Tutorial](https://www.protocols.io/view/cut-amp-tag-data-processing-and-analysis-tutorial-e6nvw93x7gmk/v1) by Ye Zheng, Kami Ahmad and Steven Henikoff (2020), including established paired-end alignment, fragment-level processing, QC steps and SEACR/deepTools approaches. Cite the original tutorial as: Zheng Y, Ahmad K, Henikoff S (2020). *CUT&Tag Data Processing and Analysis Tutorial*. protocols.io. [doi:10.17504/protocols.io.bjk2kkye](https://doi.org/10.17504/protocols.io.bjk2kkye). The original protocol is also described in [Kaya-Okur et al., *Nature Communications* (2019)](https://doi.org/10.1038/s41467-019-09982-5) and [Kaya-Okur et al., *Nature Protocols* (2020)](https://doi.org/10.1038/s41596-020-0373-x).

**Spike-in reference resources.** K-MetStat nucleosome barcodes and the vendor's original shell-script instructions are provided by [EpiCypher](https://www.epicypher.com/product/cutana-cuttag-kit/). The custom Python counting and scaling integration in this repository is distinct from the vendor-provided script. Vendor sequences are not redistributed here.

The cited framework, tutorial, assay methods and vendor resources remain attributable to their original developers. The CUT&Tag-specific workflow adaptations and additions are documented in [AUTHORS.md](AUTHORS.md).

## Repository structure

```text
mouse/
  young/                phase1.yml, phase2.yml, phase3.yml
  aged_24M/             phase1.yml, phase2.yml, phase3.yml
zebrafish/
  ctrl/                 phase1.yml, phase2.yml, phase3.yml
  hUHRF1highs/          phase1.yml, phase2.yml, phase3.yml
octopus/                phase1.yml, phase2.yml, phase3.yml
scripts/                kmetstat_count.py, extract_vendor_barcodes.py
R_QC/                   local R QC, RStudio runner and package checker
metadata/               sample_metadata.template.tsv
docs/                   workflow setup, scientific notes, attribution and licensing
LICENSE                 MIT
CITATION.cff            repository citation metadata
```

### Reference assemblies preserved in the source workflows

| Dataset | Alignment reference | Annotation | MACS2 genome size |
|---|---|---|---|
| Mouse, young | *Mus musculus* GRCm38/mm10 | Ensembl release 82 GTF | `mm` |
| Mouse, aged (24 months) | *Mus musculus* GRCm38/mm10 | Ensembl release 82 GTF | `mm` |
| Zebrafish, ctrl | *Danio rerio* GRCz10/danRer10 | Ensembl release 84 GTF | numerical value in phase 2 |
| Zebrafish, hUHRF1highs | GRCz10/danRer10 | Ensembl release 84 GTF | numerical value in phase 2 |
| Octopus | *Octopus bimaculoides* CurrBio v2.1.2, ASM4686630v1, [Current Biology (2025)](https://doi.org/10.1016/j.cub.2025.01.005); [Zenodo repository v2.2](https://doi.org/10.5281/zenodo.15685677) | CurrBio gene GTF, ASM4686630v1, [Current Biology (2025)](https://doi.org/10.1016/j.cub.2025.01.005); [Zenodo repository v2.2](https://doi.org/10.5281/zenodo.15685677) | numerical value in phase 2 |

The genome names, GTF release labels, MACS2 effective-genome-size settings, and biological processing steps are retained in the YAML files. **Absolute file paths are illustrative placeholders**; they are not download locations. Both mouse cohorts and both zebrafish cohorts retain distinct sample-selection and single-IgG configuration placeholders.

## Workflow overview

**Input:** paired-end FASTQs already processed by `fastp` in the expected BioSAILs directory layout. **The fastp step is upstream and is not part of these three YAML phases.**

| Phase | Analysis | Main software |
|---|---|---|
| 1 | K-MetStat barcode counting, alignment, duplication/fragment QC, mapped paired-end BAMs, fragment BED and bedGraph, raw/RPKM/K-MetStat BigWigs, gene-level heatmaps and 500-bp bin QC counts | Python, Bowtie2, SAMtools, Picard, BEDTools, deepTools |
| 2 | Matched-IgG subtraction, SEACR and MACS2 alternative peak calls, enriched-region visualizations | deepTools, kent-tools, SEACR, MACS2 |
| 3 (optional) | Expanded peak-centered matrices/heatmaps for RPKM and K-MetStat tracks, including sample/IgG/subtracted comparisons | deepTools |

The source rules were built for the NYUAD HPC environment and explicitly load `gencore/2` or `gencore/3` and other versioned modules as needed. Porting to another cluster may require updating those module commands. The repository also includes a shared local RStudio QC workflow in [`R_QC/`](R_QC/) for plotting and summarizing outputs from these YAML analyses. Separate custom scripts for downstream multi-omics integration are not included.

## Using an archived workflow

1. Select the **organism and biological cohort** directory, and read its three YAML files directly. Do not combine two cohorts into the same analysis directory or reuse the wrong IgG control.
2. Replace `project_root: /EDIT/PROJECT_ROOT` (phase 1), each `REPLACE_WITH_..._SAMPLE_REGEX` (all phases), and `REPLACE_WITH_..._IGG_SAMPLE_ID` (phases 2 and 3). Set an actual sample-selection regular expression that matches only the desired cohort; the placeholder is deliberately **not** a working sample selector.
3. Set `REFERENCE` to the actual Bowtie2 **index prefix** (not the FASTA file), `ANNOTATION` to the matching GTF and `CHROM_SIZES` to the matching two-column genome-size file in phases 1 and 2. Check all output directory names, `MACS2_GSIZE`, and the module environment.
4. Place `kmetstat_count.py`, `sample_metadata.tsv` and `kmetstat_barcodes.tsv` together in the configured project root. Populate metadata from `metadata/sample_metadata.template.tsv`. Sample identifiers must match the BioSAILs names; include the cohort's matched IgG. Use UTF-8, tab-separated text and Unix LF endings.
5. Download EpiCypher's K-MetStat shell script directly from the vendor and generate your local TSV using `scripts/extract_vendor_barcodes.py` (instructions below). The vendor sequence table is not distributed in this archive.
6. Ensure that each sample has trimmed FASTQs at `data/processed/<sample>/fastp/<sample>_fastp_read{1,2}.fastq.gz` relative to the BioSAILs project, unless input settings are updated. Run phase 1, verify outputs, then phase 2, and optionally phase 3 using your local BioSAILs installation.

For the more detailed directory checks and run sequence see [docs/SETUP.md](docs/SETUP.md). The repository does not assume a universal BioSAILs launcher command.

## Local R quality-control reporting

The three scripts in [`R_QC/`](R_QC/) are **shared across mouse, zebrafish and octopus**, rather than duplicated for each species. They generate metadata-driven QC tables and PDF figures from a downloaded BioSAILs output bundle: Bowtie2 alignment and sequencing-depth summaries, Picard duplication metrics, raw/deduplicated fragment-length distributions, 500-bp fragment-count correlations, K-MetStat spike-in recovery and antibody-specificity plots, and MACS2/SEACR peak statistics. Optional modules compute FRiP (requires local BAM files and Bioconductor dependencies) and peak-overlap comparisons.

Use `check_R_packages_for_CUTTag_QC_v5_12.R` to check R dependencies, and `run_CUTTag_QC_in_RStudio_v5_12.R` to run the report inside an RStudio project. The runner locates a conventional `Input_Data/cuttag_qc_bundle` folder automatically and the main script detects an unambiguous analysis directory; both locations can be supplied explicitly when needed. See [R_QC/README.md](R_QC/README.md) for inputs, options and command-line examples.

## K-MetStat recovery and normalization

The original Python helper counts exact barcode-sequence occurrences in both *post-fastp* R1 and R2 read sequences. Two vendor-defined barcode sequences encode each of 16 nucleosome types. The script writes per-barcode and per-PTM counts, a normalization-support value, and the effective scaling value.

```text
barcode_fraction_percent = 100 * (barcode_positive_read_ends / all_trimmed_read_ends)
scale_support = 1 / barcode_fraction_percent   # if barcode_fraction_percent > 0
scale_effective = scale_support if use_kmetstat=1 else 1
```

If `use_kmetstat=0`, barcode counts are still produced for specificity QC, and BigWig scaling is neutral (factor 1). If `use_kmetstat=1` but no barcodes are recovered, the script records `applied_zero_barcode_fraction` and writes zero as its effective factor: **this is a QC failure/interpretation flag, not a valid biological zero**. If the IgG control has an extreme scaling factor or zero recovered barcodes, any corresponding K-MetStat-normalized IgG comparison also requires caution. These factors should not automatically be treated as absolute global histone-abundance measurements.

For each dataset, phase 1 produces three signal tracks (`raw.bw`, `RPKM.bw`, `KMetStat.bw`); phase 2 additionally generates their matched-IgG-subtracted versions with negative values floored at zero. The IgG self-subtracted tracks are zero by design.

**Vendor barcode source:** [EpiCypher CUTANA CUT&Tag Kit](https://www.epicypher.com/product/cutana-cuttag-kit/) (Resources, SNAP-CUTANA K-MetStat Panel Shell Script) or the [EpiCypher spike-in analysis instructions](https://support.epicypher.com/docs/analyzing-snap-cutana-spike-in-controls-and-results-cut-and-tag).

After downloading the vendor shell script, from the project root run:

```bash
python3 path/to/repository/scripts/extract_vendor_barcodes.py /path/to/SNAP-CUTANA_K-MetStat_Panel_ShellScript.sh --output kmetstat_barcodes.tsv
```

The converter does not include vendor barcode sequences. Its output format is `target`, `barcode_id`, `sequence`. Verify that the vendor version matches your panel before use.

## IgG subtraction and peak callers

The pipeline uses **one specified IgG library per analysis cohort**. SEACR operates on BEDTools fragment-coverage bedGraphs created from queryname-sorted mapped BAMs. MACS2 instead processes coordinate-sorted, deduplicated paired-end BAMs. Both include matched-IgG control-dependent analyses; SEACR also generates control-independent top-fraction calls. The IgG sample itself has empty control-based peak placeholders and is excluded from its own peak-centered heatmap comparisons. Empty placeholders are not results to be used.

See [docs/SCIENTIFIC_NOTES.md](docs/SCIENTIFIC_NOTES.md) for exact algorithmic qualifications and distinctions between read depth, background correction and antibody specificity.

## Validation and scope

The YAML files are directly readable research-archive copies with experiment-specific reference builds and analytical rules. Cohort selectors, IgG IDs, private HPC locations and reference file paths were replaced with editable placeholders. The archive was checked for YAML syntax and structural consistency. The workflow requires a compatible cluster environment and appropriate input files. No original sequencing reads, private paths, BAMs or study-specific metadata are distributed.

## Authorship, citation, and software license

Workflow design and technical implementation are attributed in [AUTHORS.md](AUTHORS.md), with citation metadata in [CITATION.cff](CITATION.cff). Please cite this repository's version/release and any related studies that provide the biological data. Please also consider to cite the original BioSAILs framework and the Zheng–Ahmad–Henikoff CUT&Tag analysis tutorial when relevant.

An MIT license is supplied for the repository's original authored code and documentation; it **does not license BioSAILs, EpiCypher barcode resources, proprietary datasets or third-party dependencies**. See [docs/LICENSING_AND_VENDOR_DATA.md](docs/LICENSING_AND_VENDOR_DATA.md).
