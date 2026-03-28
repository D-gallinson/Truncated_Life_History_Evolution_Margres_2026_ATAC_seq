# ATAC-seq Processing Pipeline

Scripts for processing ATAC-seq data from aligned BAMs for **"Truncated life history underlies rapid local adaptation in island rattlesnake venom expression"** (Margres et al. 2026).

## Description
The full pipeline is designed to be run in order on a **clustered computing environment**, though these scripts can easily be adapted for serial processing. The final step (22_DA_analysis.R) is intended be run locally in Rstudio.

### Primary Pipeline Outputs:
1. **Joint-genotyped VCFs**
2. **ATAC-seq peaks**
3. **HTSeq read counts within peaks** > **Note:** Only the HTSeq read counts are necessary for input into the differential accessibility (DA) analysis.

---

## Required Software
The following software and versions are required to run the full pipeline and differential accessibility analysis:

* **BCFtools** v1.12
* **bedtools** v2.25.0
* **deepTools** v3.5.5
* **GATK** v4.2.0.0
* **HTSeq** v2.0.3
* **htslib** v1.12
* **MACS2** v2.2.6
* **MultiQC**
* **Picard MarkDuplicates** v2.25.4
* **R** v4.4.1
    * cowplot
    * DESeq2
    * dplyr
    * EnhancedVolcano
    * ggplot2
    * ggpubr
    * ggrepel
    * RColorBrewer
    * stringr
    * tidyverse
* **Samtools** v1.3.1
* **StingTie** v1.3.4b
* **VCFtools** v0.1.14