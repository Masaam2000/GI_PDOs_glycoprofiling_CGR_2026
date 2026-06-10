# ============================================================================== 
# Proteomics_DIA_PDO_analysis_clean.R
# Manuscript-focused DIA proteomics workflow for gastrointestinal PDOs
# ============================================================================== 

## Purpose

This script analyzes log2-transformed DIA protein abundances from gastric,
jejunal and colonic patient-derived organoids (PDOs) cultured under proliferative
and differentiated conditions. The workflow is restricted to the analyses used in
the manuscript figures/supporting material:

- highlighted-protein heatmap from `HighlightPlots_v2_blue_green_yellow_relative`
- PCA clustering of NM and differentiated conditions
- number of detected proteins per group
- Venn diagrams and exported protein-overlap lists
- peptide/protein coverage summary

Volcano plots, correlation plots and functional enrichment analyses are not
included in this repository version.

## Experimental groups

- Stomach: NM (proliferative) and NIC (differentiated)
- Jejunum: NM (proliferative) and EIF (differentiated)
- Colon: NM (proliferative) and EIF (differentiated)

## Required input files

Place these files in the working directory before running the script:

1. `PerseusAnalysis.txt`
   - Spectronaut/Perseus-style protein-group export.
   - Quantitative columns should end in `.raw.PG.Quantity`.
   - Values are expected to be log2-transformed protein abundances.
   - Sample-level unique peptide columns are used when available:
     `.raw.PG.NrOfStrippedSequencesIdentified`.

2. `Proteins_to_highlight.xlsx`
   - First column contains the ordered gene list for the targeted heatmap.
   - Blank rows can be used to create visual separators between gene groups.

## Main filtering and processing steps

1. Load the protein-group table.
2. Retain only human entries (`PG.Organisms == "Homo sapiens"`).
3. Retain only single-protein entries by removing protein groups containing `;`.
4. Automatically identify and remove two Colon EIF outlier replicates using a
   preliminary PCA, selecting the two Colon EIF samples with the lowest PC2
   positions.
5. Apply condition-specific filtering separately for each group:
   - protein must be detected in at least two thirds of replicates in that group;
   - among detected samples, at least 75% must have both:
     - `PG.NrOfStrippedSequencesIdentified >= 2`
     - `log2 PG.Quantity > 1`
6. Set failed condition-specific values to missing before downstream detection,
   protein-count and Venn analyses.
7. Impute retained zero/missing values using a Perseus-like left-shifted normal
   distribution:
   - width = 0.3
   - down-shift = 1.8
   - seed = 42

## Output folders

The script creates only the following folders:

### `1. Heat-maps with Glyco-genes/HighlightPlots_v2_blue_green_yellow_relative`

Contains the final highlighted-protein heatmaps and the corresponding Excel
summary table. The heatmap uses per-protein Z-scores, with the palette:

- low: `#08306B`
- midpoint: `#F0F0F0` (light grey, not white)
- high: `#99000D`

Highlighted proteins that do not retain enough usable values after the
condition-specific filter are removed from the heatmap instead of being displayed
as artificial Z-score 0 values.

### `2. PCA clustering`

Contains PCA plots for the retained PDO groups and PCA loadings. The PCA uses the
filtered/imputed quantitative matrix and displays NM as `(N)` and NIC/EIF as
`(D)` in the plot labels.

### `3. Number of proteins`

Contains:

- protein counts per group
- protein-count histogram
- sample-to-group mapping
- condition-specific filter details
- QC summary for filtering and imputation

Protein counts are based on the pre-imputation detection matrix after
condition-specific filtering, so failed or imputed-only values are not counted as
detected proteins.

### `4. Venn diagrams`

Contains Venn diagrams and Excel workbooks with protein lists for:

- NM groups across stomach, jejunum and colon
- differentiated groups across stomach NIC, jejunum EIF and colon EIF
- within-organ NM vs differentiated comparisons
- union of all NM groups vs union of all differentiated groups

Venn lists are based on detected proteins before imputation and after the
condition-specific filter.

### `5. Peptide coverage`

Contains peptide/protein coverage summaries generated from raw, non-imputed
protein values. The workbook reports:

- protein detection coverage across all samples
- detection coverage by group
- highlighted-protein coverage in the same order as `Proteins_to_highlight.xlsx`
- peptide-count or sequence-coverage metadata when these columns are present in
  the input file

## Notes for interpretation

- Differential abundance volcano plots are intentionally not generated in this
  version.
- Correlation plots are intentionally not generated in this version.
- Functional enrichment analysis is intentionally not generated in this version.
- Peptide/protein coverage outputs use raw/non-imputed values, so imputation does
  not artificially increase coverage.
- The heatmap is targeted to the supplied highlighted-protein list and should be
  interpreted as a curated visualization rather than an unsupervised proteome-wide
  clustering analysis.

## R packages

Required packages:

```r
tidyverse
readr
readxl
openxlsx
writexl
ggplot2
pheatmap
grid
VennDiagram
```

Set `.auto_install_optional <- TRUE` at the top of the script if packages should
be installed automatically.
