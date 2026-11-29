# PANFORTE-scRNAseq-analysis
Single-cell RNA-seq analysis and figure-generation code for the PANFORTE phase II trial.

# PANFORTE: Single-cell RNA-seq Analysis

This repository is intended to provide the analysis and figure-generation code for the exploratory single-cell RNA sequencing analyses conducted as part of the PANFORTE phase II clinical trial.

# Study overview

Pretreatment tumor samples from 48 patients with pMMR/MSS low-lying locally advanced rectal cancer were analyzed, including 32 complete responders (CR) and 16 non-complete responders (non-CR). Following quality control, 229,437 cells were retained for downstream analyses.

# Analysis workflow

The computational analyses include:

- Single-cell quality control and data integration
- Cell-type annotation and patient-level composition analysis
- MiloR differential neighborhood abundance analysis
- T-cell enrichment and functional-state analysis
- CellChat-based cell-cell communication analysis
- Clinical matching and quality-control sensitivity analyses

# Data availability

The processed single-cell RNA sequencing gene expression matrix and accompanying cell-level metadata from 48 pretreatment rectal tumor samples in the PANFORTE trial have been deposited in OMIX at the China National Center for Bioinformation under accession OMIX024174 (BioProject PRJCA081655). The dataset comprises 229,437 cells. Access to the files is controlled and may be requested through OMIX.

# Software

Analyses were performed using R 4.3.1, Seurat 5.4.0, Harmony 1.2.4, miloR 1.8.1, speckle 1.0.0, CellChat 1.6.1, Monocle 2.28.0, celda 1.16.1, MatchIt 4.8.0, OmicVerse 1.6.8, and Scanpy 1.10.3.
