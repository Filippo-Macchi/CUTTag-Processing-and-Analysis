# Software licensing and vendor material

The repository includes an MIT license for original workflow code, helper scripts and documentation **only to the extent the releasing contributors have authority to license them**.

EpiCypher provides K-MetStat barcode identities in a publicly downloadable shell script (CUTANA CUT&Tag Kit / SNAP-CUTANA K-MetStat Panel resources). Public availability is dependent on EpiCypher vendor website. This repository intentionally does not bundle that original script or a barcode sequence table. `scripts/extract_vendor_barcodes.py` transforms a separate, user-downloaded vendor script to a local, git-ignored TSV; no barcode sequences are embedded in the extraction tool.

Source product page: https://www.epicypher.com/product/cutana-cuttag-kit/

Vendor support instructions: https://support.epicypher.com/docs/analyzing-snap-cutana-spike-in-controls-and-results-cut-and-tag

BioSAILs, Bowtie2, SAMtools, Picard, BEDTools, deepTools, kent-tools, SEACR, and MACS2 remain governed by their own authors' licensing and citation terms. The repository's MIT file does not relicense third-party programs, software, biological data, or vendor resources.
