# Setup and reproducibility checklist

These are archives of site-specific BioSAILs research rules with *directly editable* YAML global settings.

## Pick one directory

- `mouse/young` - younger mouse cohort.
- `mouse/aged_24M` - 24-month-old mice.
- `zebrafish/ctrl` and `zebrafish/hUHRF1highs` - separately selected cohorts, each with its own matched IgG.
- `octopus` - CurrBio Octopus bimaculoides assembly v2.1.2.

Run all three phases using the *same* output directory and matching control for that cohort. Phase 3 is optional.

## Global YAML values to edit

- **Phase 1**: `project_root`, `sample_rule`, `REFERENCE` (Bowtie2 index *prefix*), `ANNOTATION` GTF, `CHROM_SIZES`, `indir`, `outdir`, `root_in_dir`, `root_out_dir` if needed.
- **Phase 2**: `sample_rule`, `igg_sample_id`, `MACS2_GSIZE`, `ANNOTATION`, `CHROM_SIZES`, analysis/output directory names.
- **Phase 3**: `sample_rule`, `igg_sample_id`, analysis/output directory names.
- All phases: check HPC module names for gencore/BioSAILs, Python, SAMtools, Bowtie2, Picard, bedtools, deepTools, kent-tools, MACS2, and SEACR. Modules in this archive represent the original execution environment.

Examples use `/EDIT/PROJECT_ROOT` and `/EDIT/REFERENCES/...` deliberately so that they cannot silently point into someone else's HPC scratch area. **The reference names and GTF versions in those examples identify the actual biological reference builds**, but paths must be replaced with locally installed files.

## Input and metadata

`fastp` preprocessing occurs before these YAML phases; it is NOT a rule in this repository. The default FASTQ paths are:

```text
data/processed/<sample>/fastp/<sample>_fastp_read1.fastq.gz
data/processed/<sample>/fastp/<sample>_fastp_read2.fastq.gz
```

Copy `scripts/kmetstat_count.py` into the selected BioSAILs project root. Build `kmetstat_barcodes.tsv` locally from the vendor shell script (see README), and prepare `sample_metadata.tsv` from `metadata/sample_metadata.template.tsv`. Its minimum fields for the Python helper are `sample_id`, `display_name`, `expected_ptm`, and `use_kmetstat`; the additional columns support downstream QC interpretation. The exact `sample_id` must match the BioSAILs sample identifier; the IgG control must be included in the cohort data.

Do not use the published placeholder `sample_rule` verbatim. Replace it with a cohort-specific regular expression that selects exactly the intended samples. Confirm the single-IgG ID separately in phases 2 and 3; for example mouse young and mouse 24M have *different* IgG controls in the original research workflows.

## Recommended preflight

1. Check that BioSAILs is installed and its expected YAML syntax is supported.
2. Validate every reference index, GTF, chrom.sizes and two preprocessed FASTQ files before scheduling compute.
3. Verify that the module commands load on the target cluster; the Picard rules are site-specific.
4. Run phase 1 for the exact cohort, then inspect its `.bam`, `.bedgraph`, `.bw`, and `.kmetstat_summary.tsv` outputs.
5. Review any `applied_zero_barcode_fraction` QC flags before interpreting K-MetStat tracks.
6. Only then run phase 2; confirm the IgG control is present and its outputs are valid.
7. Run optional phase 3 if expanded peak-centered heatmaps are required.

Rule commands/parameter values were retained to preserve the historical scientific processing logic. New users may need to revise resource requests and module commands for their cluster before execution.
