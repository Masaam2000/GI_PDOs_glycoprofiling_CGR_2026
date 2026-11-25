N-GLYCAN ANALYSIS

Purpose
Nglycans_analysis.R combines Skyline MS1 quantification with MS2-supported annotations and generates manuscript Matrigel abundance, relative-abundance heatmap, donor-condition CLR PCA and glycan overlap panels. Source tables support class, terminal-feature and detection summaries. Matrigel overlap is interpreted qualitatively; the workflow does not estimate or subtract a matrix-derived fraction from PDO signals.

Inputs and execution
The input root must contain these folders:
N-glycans (matrigel)
N-glycans (PDOs)
N-glycans classification (exclusive PDO)

The workflow discovers one reference MS1 report, three shared PDO MS1 reports and three exclusive PDO MS1 reports. Reference and exclusive PDO reports require their corresponding MS2 exports. The updated Matrigel MS2 export belongs in the Matrigel folder. Shared PDO reports are MS1-only and use exact-glycan reference annotations. Preserve curated glycan names, isomer suffixes and sample identifiers.

Install packages once:
install.packages(c("dplyr", "tidyr", "stringr", "purrr", "tibble", "readr", "ggplot2", "ggrepel", "readxl", "openxlsx", "zip"))
Use dplyr >=1.1.0. Optional sysfonts/showtext support preserves Raleway styling.

Rscript Nglycans_analysis.R /path/to/input /path/to/N_Glycan_Output

An optional third argument identifies the supplementary annotation workbook. It is used for annotation comparisons and identifiers, not to replace the MS2 classification rules. Alternatively, edit INPUT_ROOT and source the complete script in a fresh RStudio session. Use a separate output directory for each run.

Quantification
Repeated Normalized Area values across precursor charges are counted once per curated glycan and injection. Shared and exclusive PDO quantities are combined before normalization. Technical injection intensities are averaged within preparation and then normalized to 100%; arithmetic means and SD of injection percentages are also exported separately. This differs from averaging replicate ratios. Missing numeric measurements remain NA. Unassayed targets are not treated as demonstrated biological absences.

The final denominators exclude H1-10N2 features carrying Am/E/S modifications, H3 features with N>4, and H1-10N2 features with F>1. Excluded targets and reasons are exported. No Matrigel subtraction is applied.

Structural annotations
Diagnostic support requires positive fragment area, IDOTP >=0.8 and ppm between -2 and 2. Missing quality metrics fail. At least one qualifying technical injection within a preparation supplies fragment support. Evidence is matched to the exact curated peak/isomer.

Putative alpha-galactosylation requires a complex-like parent of at least H5N3, absence of specified hybrid/oligomannose diagnostic blockers, and a paired exact H2N1/H1N1 ratio within the same injection and parent charge. The ratio is rounded half-up to one decimal and must be >=0.3 in at least one injection: 0.25 rounds to 0.3; 0.24 rounds to 0.2. Raw ratios and quality metrics are exported. This remains a putative structural annotation.

Lewis-like assignment uses fucosylated composition with core-fucose accounting; direct fragment support is reported separately. Classification scores are heuristic scores, not probabilities. Shared PDO annotations are transferred by exact glycan identity from Matrigel; this neither supplies PDO-specific fragment evidence nor establishes the origin of a PDO signal.

Manuscript plots and source data
The Matrigel top-20 abundance panel and two relative-abundance heatmaps use the twenty most abundant Matrigel glycans, ordered from highest to lowest Matrigel abundance. Heatmaps summarize region/condition and donor/condition, with merged-pool denominators. The paired donor-condition CLR PCA includes a Matrigel reference centroid; transformation matrices, scores and loadings accompany it. Zero handling is recorded in the analysis settings and exports.

The isomer-level UpSet panel summarizes detected glycan overlap. Detection requires normalized area >50,000 after technical averaging and averaging preparations within donor/condition. Coverage tables distinguish unassayed entries. Numeric class, terminal-feature, glycan abundance and detection tables support the remaining manuscript panels.

Outputs include replicate/preparation ratio workbooks, supplementary quantification and annotation tables, exclusions and MS2 coverage, per-sample MS1-MS2 links and exact/rounded fragment ratios, plotted matrices and figure files. These supporting tables make inclusion, normalization and annotation decisions inspectable. Transition-list generation is disabled by default; it is not required for manuscript figure generation.

Interpretation and validation
Technical injections and passages are not independent donors. Common glycan detection cannot assign the fraction of PDO abundance contributed by Matrigel. Structural annotations remain subject to the available MS2 evidence.

The consolidated script was checked for R syntax. Full execution requires the Skyline reports and an R environment with the listed packages; numerical reproduction was not performed during preparation of this file.
