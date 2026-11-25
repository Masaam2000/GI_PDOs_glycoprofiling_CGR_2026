PROTEOMICS ANALYSIS FOR THE MANUSCRIPT
====================================

Purpose and figure panels
-------------------------
Proteomics_analysis.R generates the proteomic panels used in the manuscript
and their numerical source data:

Figure 1c
  PCA of all N and LC PDOs, with one point per donor-condition preparation
  after averaging technical runs. Labelled and unlabelled renderings use the
  same fit. Source workbooks include scores, loadings and fitted matrices.
Figure 1d
  LC-versus-N volcano plots for stomach, jejunum and colon.
Figure 1e and Supplementary Figure 1d
  Donor-resolved heatmap of highlighted proteins under LC conditions, using
  per-protein z-scores. The ordered highlighted-gene list defines the marker
  or glycosylation-enzyme panel and its gene-block separators.
Supplementary Figure 1a
  Protein counts for the six organ/condition groups and regional detection
  overlaps under N and LC conditions.
Supplementary Figure 1c
  LC-versus-N volcano plots for gastric donors #1.1 and #1.2 and colonic
  donors #3.1 and #3.2.
Figure 4b
  Murine-assigned protein signal relative to the whole quantified proteome,
  partitioned into the Matrigel top five proteins and other murine proteins.

Native-tissue RNA dotplots, UMAPs, microscopy and glycan panels use their
respective source datasets and are outside this proteomics workflow.

Required files
--------------
PerseusAnalysis.txt
  Tab-separated export with LOG2 PG.Quantity. Required annotations:
  PG.ProteinGroups, PG.Genes, PG.Organisms and PG.ProteinDescriptions.
  Quantity-column names end in .raw.PG.Quantity. Matching sample-level
  .raw.PG.NrOfStrippedSequencesIdentified columns support peptide filtering.
Proteins_to_highlight.xlsx
  First worksheet, first column: ordered gene symbols with a header row.
  Blank rows separate gene blocks. A missing, unreadable or empty list stops
  the human analysis. Use the gene list corresponding to the intended panel.
20251015_ProteinGroup_Report.tsv
  Default unfiltered ProteinGroup report with LINEAR PG.Quantity and organism
  annotations. List every applicable report in PROTEIN_GROUP_FILES to cover
  the PDO acquisitions used for murine estimates.
Proteomic_sample_names.xlsx
  Reference key containing exact source names, original organ/patient groups,
  figure donor labels, N/LC conditions, preparation numbers and acquisition
  dates. Original names and row order are retained. The R script parses the
  quantitative input names directly; it does not read this reference key.

Labels and experimental units
-----------------------------
NM = N (maintenance). Gastric NIC and intestinal EIF = LC (lineage commitment).
Donors: 71=#1.1; 72=#1.2; 84=#2; 96=#3.1; 125=#3.2.
The numeric suffix in Pat96_NM2 identifies preparation 2. Acquisition dates,
instrument identifiers and bracketed column indices do not identify donors.
The key lists 66 PDO acquisition columns for 33 numbered donor-condition
preparations and one Matrigel acquisition; these are not independent donor n.

Explicit R1/R3 tokens identify technical replicate 1, and R2/R4 identify
technical replicate 2. Human preparation means average reinjections within
technical replicate, then technical replicates equally. Without R tokens,
available runs within a preparation are averaged equally and this mode is
recorded. Mixed known/unknown technical IDs in one preparation stop execution.

Execution
---------
Set input paths and OUTPUT_ROOT at the beginning of the script, then run:
  Rscript Proteomics_analysis.R
Both human and murine modules are enabled by default. RUN_HUMAN_ANALYSIS and
RUN_MURINE_ANALYSIS select modules. MAKE_PLOTS controls the Fig. 4b plot export.
EXCLUDE_QUANT_COLUMNS lists exact quantity-column names for documented QC
exclusions; its default is empty. PCA position does not trigger exclusion.
GROUP_OVERRIDE and REPLICATE_OVERRIDE provide named murine parsing overrides.

Required human packages: tidyverse, readr, readxl, openxlsx, writexl, ggplot2,
ggrepel, pheatmap, VennDiagram, systemfonts and ragg. Murine analysis requires
openxlsx, plus sysfonts and showtext for plotting. grid is supplied with R.
Dependencies are checked but not installed automatically. Embedded Raleway
font data include their SIL Open Font License.

Processing and interpretation
-----------------------------
Human single-accession protein entries are retained. Within each organ/condition,
at least two thirds of runs must have finite log2 abundance >0. Among present
runs, at least 75% must have reported stripped-sequence count >=2 and log2
abundance >1; required counts are rounded up. Sample-level peptide counts are
used when complete, with an experiment-wide fallback. If neither is available,
the peptide-count component is skipped with a warning and recorded in QC.
For semicolon-delimited quantitative cells, the first numeric field is read.

Retained zero/NA values use condition-wide downshifted-normal imputation
(width 0.3, downshift 1.8, seed 42). Failed conditions remain unavailable.
Counts and overlaps use detection before imputation, after filtering. Overlap
sets collapse repeated gene symbols; protein counts retain protein entries.
PCA fills remaining unavailable preparation means with protein means, then
centers and scales proteins. Enclosures are descriptive, not confidence regions.
The Before_PCA_mean_fill export is downstream of condition-specific imputation.
Heatmap z-scores use sample SD across LC donors; unavailable values remain white,
and genes with insufficient finite values or no variation are omitted.

Volcanoes use two-sided unpaired Welch tests of processed log2 preparation means.
They are exploratory: donor clustering and matched N/LC sampling are not modelled.
Log2FC is LC minus N. Colours use unadjusted P<0.05 and |log2FC|>=1 (twofold).
BH-adjusted P values are exported per comparison. Highlight labels follow the
plotting criteria. Axis limits affect the visible window, not the tests.

Murine PDO estimates use exclusively Mus musculus groups in the numerator and
all quantified groups, including mixed-species groups, in the denominator.
They use unfiltered linear reports independently of human filtering/imputation.
All Matrigel signal is assigned to the matrix by assumption. If Matrigel comes
only from a human-filtered Perseus export, back-transformed values describe
retained entries and do not establish complete Matrigel composition.

Repeat acquisition dates are averaged within numbered murine units, then units
are averaged within donor and donors equally within organ/condition. SD is
descriptive; a single Matrigel control has no SD. Top-five counterparts are
matched by unambiguous gene symbols ignoring case. Missing reports remain
unavailable. Exported fractions and SD use 0-1 decimals; plot axes show percent.

Outputs beneath OUTPUT_ROOT
---------------------------
1. Volcano plots: seven comparisons, test results and plot-value workbooks.
2. PCA: preparation-level Fig. 1c panel, scores, loadings and matrices.
3. Donor LC heatmaps: highlighted-gene donor panel and plotted values.
4. Protein counts: group counts, sample mapping and filtering/imputation QC.
5. Regional overlaps: N and LC Venn diagrams and detection lists.
6. Murine and Matrigel: Fig. 4b panel/legend, plotted fractions, species-assignment
   source data, input coverage and reference protein rankings.
7. Analysis documentation: input checksums, settings, session information and status.

Matching output filenames are overwritten. Use a separate OUTPUT_ROOT to keep
runs distinct. Existing unrelated files in an output directory are not removed.
Review filtering QC, run mappings and input coverage before interpreting plots.
Syntax and sample-name checks are available; full numerical execution requires
the quantitative reports and highlighted-gene input.
