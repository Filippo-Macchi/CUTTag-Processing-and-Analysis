# Scientific and algorithmic notes

- BioSAILs YAMLs are post-fastp processing stages; no raw-read trimming rule is included.
- `bowtie2 --local --very-sensitive --no-mixed --no-discordant --phred33 -I 10 -X 700` is retained with its original module settings.
- Picard removes duplicates before mapped-read BAM and downstream BigWig/fragment computation.
- BEDTools constructs fragment-level BED and bedGraph from queryname-sorted paired-end BAMs; phase-2 SEACR consumes those bedGraphs.
- deepTools builds raw, RPKM and K-MetStat BigWigs from coordinate-sorted mapped BAMs; phase-2 MACS2 consumes the BAMs, not the subtracted BigWig tracks.
- `kmetstat_count.py` scans post-fastp mates for exact vendor barcodes, always records barcode recovery, and optionally applies scaling using `use_kmetstat` metadata. The scaling formula is `1 / (100 * positive_read_ends / total_read_ends)` for a nonzero positive fraction.
- Zero barcode recovery with enabled normalization is flagged `applied_zero_barcode_fraction` and must not be interpreted as genuine zero histone signal.
- IgG subtraction of raw/RPKM/KMetStat BigWigs floors negative signal to zero, and the IgG self-subtracted control is a zero track. A single IgG sample is used per cohort.
- MACS2 has broad and narrow calls with specified genome-size parameters, IgG control and paired-end mode. SEACR has control-dependent stringent/relaxed and control-independent top-fraction modes.
- Peak-calling output does not establish biochemical specificity. A high peak count or FRiP value alone should not be used to rank antibodies.
- `qc_fragments_count_bin500` produces inputs for cross-library R QC and correlation. The included `R_QC/` scripts summarize these counts alongside alignment, duplication, fragment-length, K-MetStat and peak-calling metrics. FRiP and peak-overlap QC are optional, depending on locally available BAM/peak files and R packages.
- The phase-3 expanded plots depend on phase-2 peak representations and should be run only after phase 2.
