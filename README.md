# GI_PDOs_glycoprofiling_CGR_2026

## Repository overview

This repository contains the analysis workflows used for the manuscript investigating glycosylation profiles of human gastrointestinal patient-derived organoids (PDOs). It includes complementary proteomics, O-glycomics, N-glycomics and single-cell RNA sequencing (scRNA-seq) analyses used to characterize regional differences across stomach, jejunum and colon organoids.

Each analysis module is self-contained and includes the primary analysis script together with documentation describing the corresponding workflow.

---

## Repository structure

### 1. Proteomics

Contains the quantitative proteomics workflow and processed input files.

Contents include:

- Peptide and protein-group reports exported from Skyline/Proteome Discoverer.
- Perseus analysis workflow.
- Protein grouping tables.
- Lists of proteins highlighted in downstream analyses.

### 2. O-glycomics

Main script:

`Oglycans_analysis_classification.R`

Performs processing of LC-MS O-glycan data, glycan classification, relative abundance calculations, heatmap generation and PCA analyses.

Documentation:

`README_Oglycans.txt`

---

### 3. N-glycomics

Main script:

`Nglycans_analysis_classification.R`

Processes LC-MS N-glycan datasets, performs structural classification, MS2-supported validation, abundance calculations and exports manuscript-ready summary tables and figures.

Documentation:

`README_Nglycans.txt`

---

### 4. Single-cell RNA sequencing

Main script:

`Single_cell_RNAseq.R`

Contains the scRNA-seq analyses used to identify gastrointestinal epithelial cell populations and investigate expression of glycosylation-associated genes.

Supporting files include curated glycoenzyme gene lists and manuscript-specific annotations.

Documentation:

`README_scRNAseq.txt`

---

## Software requirements

The workflows are implemented in R and rely on package sets documented within each analysis module. Individual README files list the package requirements specific to each workflow.

---

## Analysis scope

The repository contains the analyses retained for the manuscript together with the processed input tables required to reproduce the reported results. Each module can be executed independently and focuses on one experimental modality while contributing to the integrated characterization of gastrointestinal PDO glycoprofiles.
