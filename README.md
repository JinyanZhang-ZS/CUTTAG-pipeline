# CUTTAG_pipeline

An R pipeline for analyzing **CUT&Tag** data with [DiffBind](https://bioconductor.org/packages/DiffBind).  
It performs consensus peak calling, read counting, differential binding analysis, and generates volcano/MA plots.  
Optional peak annotation is supported via [ChIPseeker](https://bioconductor.org/packages/ChIPseeker).

---

## Requirements

- R (≥ 4.1)
- Packages: `data.table`, `DiffBind`, `ggplot2`, `edgeR`  
    (optional: `ChIPseeker`, `TxDb.*`, `org.*` for annotation)
- Before running differential analysis, you need to call peaks for each sample using **MACS2**. 
This repository provides a script to do this: **callpeak.sh**

---



## Input

### `sample_meta.txt` 

**(5 columns: bam_file/group/protein/peak_type/rep, no header)**

e.g.

sample1.bam Ctrl   H3K27me3 narrow      1

### `comparison.txt` 

**(2 columns: Ctrl/Case, no header)**

e.g.

Ctrl_H3K27me3   OE_H3K27me3

---



## Usage

```bash
Rscript run_cuttag_diffbind.R \
  samples=sample_meta.txt \
  comparisons=comparison.txt \
  bams_dir=2.bam \
  peaks_dir=5.peaks \
  outdir=diffbind_out



# Output

diffbind_out/
├── diff/     # Differential results (tsv, bed, plots)
├── counts/   # Consensus peaks and count matrices
├── plots/    # Volcano / MA plots
├── meta/     # Saved DiffBind objects
└── annot/    # (optional) ChIPseeker annotation


```
