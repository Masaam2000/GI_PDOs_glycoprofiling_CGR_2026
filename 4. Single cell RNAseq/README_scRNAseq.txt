# ==============================================================================

# Integrated Gastrointestinal Organoid scRNA-seq Analysis Pipeline

# Manuscript-aligned version

# ==============================================================================

## Project

Regional transcriptional characterization of human gastrointestinal
patient-derived organoids using single-cell RNA sequencing.

## Main script

`Single_cell_RNAseq.R`

## Purpose

This script reproduces the analyses retained for the manuscript. It
integrates the original analyses performed separately for colon, jejunum
and stomach public available datasets, together with the downstream figure-generation
scripts used for the final manuscript.

The pipeline includes:

-   preprocessing and quality control of individual datasets
-   normalization and dimensionality reduction
-   clustering and visualization
-   marker-gene analysis
-   Figure 1 marker generation
-   glycoenzyme expression analysis

Only analyses and figures retained for the manuscript are included in
this integrated version.

------------------------------------------------------------------------

## Input data

The pipeline starts from processed Seurat objects generated from the
single-cell RNA sequencing datasets.

Required inputs include:

-   Colon dataset
-   Jejunum dataset
-   Stomach dataset

Optional inputs:

-   Cell annotation tables
-   Metadata tables
-   Marker gene lists
-   Glycoenzyme gene lists

Each Seurat object should contain:

-   normalized expression matrix
-   metadata
-   dimensional reductions
-   clustering information

------------------------------------------------------------------------

## Workflow overview

### STEP 1 --- Colon analysis

Processes the colonic organoid dataset, including preprocessing, quality
control, visualization and differential expression analyses.

### STEP 2 --- Jejunum analysis

Performs the equivalent workflow for the jejunal organoid dataset.

### STEP 3 --- Stomach analysis

Processes the gastric organoid dataset.

### STEP 4 --- Figure 1 marker visualization

Generates the marker expression panels used in Figure 1 of the
manuscript, including DotPlots, FeaturePlots, Violin plots and
associated visualizations.

### STEP 5 --- Glycoenzyme analysis

Generates expression analyses of glycosylation-related genes, including
publication-ready figures and supplementary outputs.

------------------------------------------------------------------------

## Output files

The script exports organized output folders containing:

``` text
Output/
    Colon/
    Jejunum/
    Stomach/
    Figure1/
    Glycoenzymes/
```

Each folder contains processed objects, figures and exported tables
generated during the corresponding analysis stage.

------------------------------------------------------------------------

## Required R packages

-   Seurat
-   tidyverse
-   ggplot2
-   patchwork
-   dplyr
-   openxlsx

Additional packages may be required depending on the analyses enabled
within the integrated pipeline.

------------------------------------------------------------------------

## Analysis scope and interpretation

-   The pipeline reproduces the analyses used in the manuscript.
-   Marker genes correspond to canonical gastrointestinal epithelial
    cell types.
-   Glycoenzyme analyses are restricted to the predefined
    glycosylation-related gene set.
-   All figures are generated directly from the processed Seurat objects
    supplied as input.
