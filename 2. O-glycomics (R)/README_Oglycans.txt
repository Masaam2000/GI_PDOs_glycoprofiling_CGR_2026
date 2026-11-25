O-GLYCAN ANALYSIS

Purpose
Oglycans_analysis.R processes Skyline reports, writes technical-replicate and preparation-mean ratio workbooks, and generates the manuscript regional and donor-resolved CLR heatmaps and paired donor-condition PCA. Numeric ratio worksheets support the glycan, core and terminal-feature abundance panels. The script does not generate statistical annotations for externally assembled abundance panels.

Inputs and execution
Place the gastric, jejunal and colonic Skyline CSV or Excel reports in one folder. Reports must contain Normalized Area and the glycan/sample annotations used by the embedded organ-specific inclusion table. Automatic file selection uses organ names; explicit input_files paths can be set near the start of the script.

Install packages once:
install.packages(c("openxlsx", "readxl", "writexl", "ggplot2", "viridis", "ggrepel"))

Run from a terminal:
Rscript Oglycans_analysis.R /path/to/reports /path/to/O_Glycan_Output

Alternatively, set input_dir and output_dir and source the complete script in RStudio. Use a new output folder for each run. Raleway font support is configured in the CLR section; font installation/download may need internet access. A fallback font is reported if Raleway is unavailable.

Quantification and annotation
Only curated O-GalNAc features are included. Glycan identifiers, isomer suffixes and organ-specific core assignments are retained. For colonic H2N2, the first and second distinct measurement profiles in report order correspond to _a/core1 and _b/core2, respectively; preserve the input ordering.

Normalized Area is counted once for identical peptide/note/area profiles across charge rows. Distinct profiles are summed. Each technical replicate is normalized within its organ/sample glycan pool. Preparation means are arithmetic means of the three technical replicate ratios, not ratios calculated from averaged intensities. Passage preparations remain separate in the means workbook. Missing values and zero denominators return NA; an absent category is zero only when the sample has a positive glycan total. Fetuin controls are excluded.

NM is labelled N; NIC/EIF are labelled LC. Donor, passage and replicate identities remain distinct. Linkage assignments are annotation-based. Missing sialylated linkage annotations default to the a2,3 category and do not constitute experimental linkage confirmation. Core-normalized feature ratios use all cores in the numerator by default and may exceed one; they must not be interpreted as within-core fractions. The setting core_ratio_numerator="within_core" changes that definition and therefore changes results.

Manuscript plots
The two clustered CLR heatmaps show all included structures by region/condition and donor/condition. Their organ-specific CLR reference pools differ; missing cross-organ entries are displayed separately from measured abundance. The paired PCA uses the shared glycan subcomposition, with passage preparations averaged within donor and condition. N and LC points are connected for the same donor.

CLR inputs are reclosed to 100%. Zero replacement uses half the smallest positive value in the relevant sample before the log2 centred transformation. The configured NA_AS_ZERO setting treats blank matrix entries as zeros for this transformation; exported audits identify them. PCA uses CLR values without variable scaling. Transformation assumptions do not establish biological absence.

Outputs
O_GalNAc_Ratios_Replicates.xlsx: technical replicate glycan and classification ratios.
O_GalNAc_Ratios_Means.xlsx: preparation means; input to the CLR analysis.
CLR/: manuscript heatmaps and paired donor PCA, associated input/transformed matrices, plot-order values, scores/loadings and audits.
Session_Info.txt: R and package versions.

Ratios are fractions unless a column or plot explicitly states percent. Preserve units when using the workbooks in figure assembly. Technical injections and repeated passages are not independent donors.

Validation
The consolidated script was checked for R syntax. Full execution requires the Skyline reports and an R environment with the listed packages; numerical reproduction was not performed during preparation of this file.
