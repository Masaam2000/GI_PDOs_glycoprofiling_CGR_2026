# ==============================================================================
# Integrated O-GalNAc Glycomics Analysis Pipeline
# Manuscript-aligned version
# ==============================================================================

Project:
  Region-associated O-GalNAc glycosylation in human gastrointestinal
  patient-derived organoids (PDOs)

Main script:
  Oglycans_analysis_classification_MANUSCRIPT_USED.R

Purpose:
  This script processes O-glycan LC-MS data exported from Skyline and generates
  the O-GalNAc outputs retained for the manuscript. It keeps the original import,
  merging, relative-abundance calculation, O-GalNAc classification summaries, and
  classification-level plots from the original script. The final structure-level
  plotting section was updated to keep only the manuscript-used heatmap and PCA
  outputs added/refined in:

    - O_glycan_heatmaps_PCA_fixed_export_tables.R
    - Oglycan_heatmaps_log_percentage.R

  The structure-level outputs are restricted to:

    - Clustered_Log10 heatmaps
    - PCA_HotellingT2_allGlycans
    - PCA_HotellingT2_allGlycans_loadings_glycanDots_bySample_colored
    - The corresponding Excel and CSV export tables

# ------------------------------------------------------------------------------
# Input data
# ------------------------------------------------------------------------------

The pipeline starts from four Excel files exported from Skyline after targeted
analysis of 2-AB-labelled O-glycans:

  - Stomach_Skyline.xlsx
      Skyline report containing O-glycan features detected in gastric PDOs.

  - Jejunum_Skyline.xlsx
      Skyline report containing O-glycan features detected in jejunal PDOs.

  - Colon_Skyline.xlsx
      Skyline report containing O-glycan features detected in colonic PDOs.

  - Fetuin_Skyline.xlsx
      Skyline report containing O-glycan features detected in the fetuin control.

Each workbook should follow the same Skyline report layout and include glycan
annotation/metadata columns such as:

  - Peptide
  - Peptide Note
  - O-GalNAc
  - Precursor Mz
  - Precursor Charge
  - Core / sialylation / fucosylation annotations where available

The Skyline quantitative/QC columns should include:

  - Best Retention Time
  - Isotope Dot Product
  - Average Mass Error PPM
  - Total Area MS1
  - Normalized Area

Only Normalized Area values are used for relative abundance calculations and
downstream O-GalNAc comparisons. Total Area MS1, retention time, mass error and
isotope dot product are retained as supporting Skyline information.

Sample names should identify the experimental condition:

  - NM  = proliferative / non-differentiated PDO condition
  - NIC = differentiated gastric PDO condition
  - EIF = differentiated jejunal or colonic PDO condition

# ------------------------------------------------------------------------------
# Workflow overview
# ------------------------------------------------------------------------------

STEP 1 — Merge and reformat Skyline exports

  The four Skyline exports are imported and reformatted into:

    O_Glycan_Output/Merged_Skyline_OneSheetPerInput.xlsx

  This workbook contains one sheet per input group:

    - Stomach
    - Jejunum
    - Colon
    - Fetuin

  Rows correspond to glycan features. Annotation columns are placed first, and
  Skyline measurements are grouped into blocks for retention time, isotope dot
  product, mass error, total MS1 area, and normalized area.

STEP 2 — Calculate relative abundances and O-GalNAc summaries

  For each input group, Normalized Area values are converted into relative glycan
  abundances within each sample. The script exports regional workbooks containing:

    - Normalized Area values
    - Ratios for all detected glycan features
    - Ratios restricted to mucin-type O-GalNAc glycans
    - Core-type summaries
    - Overall sialylation summaries
    - Overall fucosylation summaries

  Fetuin is retained as a technical/control reference during this stage.

STEP 3 — Generate classification-level heatmaps

  This section is kept from the original script. O-GalNAc ratios from gastric,
  jejunal and colonic PDOs are summarized according to biologically relevant
  structural features:

    - Charged versus neutral glycans
    - Number of fucose residues
    - Number of sialic acid residues
    - Inferred alpha2,3- versus alpha2,6-associated sialylation
    - Number of LacNAc extensions

  The script exports both percent-scaled and row-wise z-score classification
  heatmaps, together with the Excel table containing the values used for those
  heatmaps.

STEP 4 — Generate manuscript-used structure-level heatmaps and PCA plots

  Individual O-GalNAc glycan features from stomach, jejunum and colon are combined
  into one structure-level matrix. This section was updated to keep only the
  structure-level outputs used in the manuscript.

  Included heatmap output:

    O_Glycan_Output/Structure_Heatmaps/Clustered_Log10/
      - Heatmap1_clustered_log10.png
      - Heatmap2_clustered_log10.png
      - Heatmap3_clustered_log10.png
      - Heatmap4_clustered_log10.png
      - Heatmap5_clustered_log10.png
      - Heatmap6_FSclasses_clustered_log10.png

  Included PCA outputs:

    O_Glycan_Output/PCA/
      - PCA_HotellingT2_allGlycans.png
      - PCA_HotellingT2_allGlycans.pdf
      - PCA_HotellingT2_allGlycans_loadings_glycanDots_bySample_colored.png
      - PCA_HotellingT2_allGlycans_loadings_glycanDots_bySample_colored.pdf

  The PCA uses all detected O-GalNAc glycans and includes Hotelling's T2 confidence
  ellipses. The glycan-dot loading plot shows each glycan within each sample,
  colored by sample/condition, rather than assigning one glycan to only one
  dominant sample.

# ------------------------------------------------------------------------------
# Excel and CSV exports
# ------------------------------------------------------------------------------

The script exports the original analysis workbooks and classification tables, plus
manuscript-aligned structure/PCA export tables.

Main output folders:

  O_Glycan_Output/

    Merged_Skyline_OneSheetPerInput.xlsx
      Reformatted Skyline data with one sheet per input group.

    Analysis_Workbooks/
      Stomach_OglycanAnalysis.xlsx
      Jejunum_OglycanAnalysis.xlsx
      Colon_OglycanAnalysis.xlsx
      Fetuin_OglycanAnalysis.xlsx

    Classification_Heatmaps/
      Percent/
        Classifications_3col_Percent.png
        Classifications_6col_Percent.png
      Zscore/
        Classifications_3col_Zscore.png
        Classifications_6col_Zscore.png
      Classification_heatmap_values.xlsx

    Structure_Heatmaps/
      Clustered_Log10/
        Manuscript-used structure-level log10 percentage heatmaps.

      Glycan_Numbering_and_Heatmap_Order.xlsx
        Glycan numbering and Clustered_Log10 heatmap ordering tables.

    PCA/
      PCA_HotellingT2_allGlycans.png
      PCA_HotellingT2_allGlycans.pdf
      PCA_HotellingT2_allGlycans_loadings_glycanDots_bySample_colored.png
      PCA_HotellingT2_allGlycans_loadings_glycanDots_bySample_colored.pdf
      PCA_loadings_tables.xlsx
      PCA_AllGlycans_Loadings.csv
      PCA_AllGlycans_Scores.csv
      PCA_AllGlycans_SampleGlycan_Loadings.csv

# ------------------------------------------------------------------------------
# Outputs intentionally not generated in STEP 4
# ------------------------------------------------------------------------------

The final structure-level section no longer generates additional exploratory
outputs that were not used in the manuscript, including:

  - Clustered_Log2 structure-level heatmaps
  - Non-clustered structure-level percentage/log/z-score heatmaps
  - Common-glycan-only PCA plots
  - Patient-label PCA variants
  - Labeled glycan-dot loading plots

The original classification heatmaps and classification Excel exports are still
kept.

# ------------------------------------------------------------------------------
# Required R packages
# ------------------------------------------------------------------------------

  tidyverse, readxl, openxlsx, writexl, scales, viridis, rlang

# ------------------------------------------------------------------------------
# Analysis scope and interpretation
# ------------------------------------------------------------------------------

  - Downstream PDO comparisons are restricted to features annotated as mucin-type
    O-GalNAc glycans.
  - Fetuin is analyzed as a control during import and ratio calculation, but is
    not included in regional PDO heatmaps or PCA analyses.
  - Glycan ratios represent relative abundances within each sample and should be
    interpreted compositionally.
  - Linkage-associated sialylation categories are based on the annotations in the
    Skyline input files and should be interpreted according to the structural
    confidence of those annotations.

# ==============================================================================
