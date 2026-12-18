# Authors and scientific contributions

**Filippo Macchi, PhD**  
at Kirsten Sadler Edepli Laboratory  
New York University Abu Dhabi (NYUAD)

**CUT&Tag workflow development and implementation**

- Development and integration of K-MetStat spike-in barcode quantification, antibody-specificity QC and optional sample-specific coverage scaling into the BioSAILs workflow.
- Implemented raw, RPKM and K-MetStat-scaled genome-wide tracks and matched-IgG subtraction and comparative visualization.
- Combined SEACR and MACS2 control-dependent and control-independent peak-calling branches.
- Extended fragment-length, alignment, duplication, 500-bp genomic-bin, gene-centered and peak-centered quality-control outputs.
- Adapted and documented workflow configurations for mouse, zebrafish and octopus analyses.

**Framework and methodological acknowledgments**

These workflows use as workflow management system (WMS) [BioSAILs](https://github.com/biosails/BioSAILs), developed by Jillian Rowe and the NYUAD Bioinformatics Core. CUT&Tag processing and analysis methods build on the [Zheng, Ahmad and Henikoff (2020) tutorial](https://doi.org/10.17504/protocols.io.bjk2kkye) and published CUT&Tag methods. EpiCypher supplies the K-MetStat reference barcode materials; the counting and integration code here is separately authored in this release.

Biological experiments, datasets and third-party software should receive their corresponding study-specific and original developer attributions. Scientific authorship for particular publications is documented in those publications.
