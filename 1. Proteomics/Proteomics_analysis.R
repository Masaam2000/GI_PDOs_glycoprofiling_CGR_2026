# ==============================================================================
# Proteomics_DIA_PDO_analysis_clean.R
# Manuscript-focused DIA proteomics workflow for gastrointestinal PDOs
# ==============================================================================
#
# Purpose
#   Analyze log2-transformed DIA protein abundances from gastric, jejunal and
#   colonic patient-derived organoids (PDOs) cultured under proliferative and
#   differentiated conditions. This version keeps only the manuscript-relevant
#   outputs: highlighted-protein heatmap, PCA clustering, protein counts, Venn
#   diagrams, and peptide/protein coverage summaries.
#
# Key filtering
#   - Human proteins only.
#   - Single-protein entries only.
#   - Condition-specific presence filtering.
#   - 75% quality rule among present samples using sample-level unique peptide
#     counts and log2 abundance.
#   - Zero/missing retained values are imputed using Perseus-like settings.
# ==============================================================================

# --------- Optional: install-once helper (set TRUE if you need it) ----------
.auto_install_optional <- FALSE
.install_if_missing <- function(pkgs){
  miss <- pkgs[!pkgs %in% rownames(installed.packages())]
  if (length(miss) > 0){
    message("Installing missing packages: ", paste(miss, collapse=", "))
    install.packages(miss, dependencies = TRUE)
  }
}
if (.auto_install_optional) {
  .install_if_missing(c(
    "tidyverse","readr","readxl","openxlsx","writexl","ggplot2",
    "pheatmap","grid","VennDiagram"
  ))
}

suppressPackageStartupMessages({
  library(tidyverse)
  library(readr)
  library(readxl)
  library(openxlsx)
  library(writexl)
  library(ggplot2)
  library(pheatmap)
  library(grid)
  library(VennDiagram)
})

# Explicit dplyr aliases used throughout the pipeline
select    <- dplyr::select
filter    <- dplyr::filter
mutate    <- dplyr::mutate
arrange   <- dplyr::arrange
summarise <- dplyr::summarise
rename    <- dplyr::rename
distinct  <- dplyr::distinct
pull      <- dplyr::pull
left_join <- dplyr::left_join

set.seed(42)

# ------------------------- Inputs ------------------------------
perseus_file   <- "PerseusAnalysis.txt"           # Spectronaut / Perseus export (already log2)
highlight_file <- "Proteins_to_highlight.xlsx"    # 1st column = gene list with optional blank separators

# ---------------------- Output folders -------------------------
main_dirs <- c(
  "1. Heat-maps with Glyco-genes",
  "2. PCA clustering",
  "3. Number of proteins",
  "4. Venn diagrams",
  "5. Peptide coverage"
)
invisible(lapply(main_dirs, dir.create, showWarnings = FALSE))

# Manuscript heatmap folder: keep only the final highlighted-protein relative heatmap.
heat_root <- main_dirs[1]
hl_dirs_bgy_rel <- file.path(heat_root, "HighlightPlots_v2_blue_green_yellow_relative")
dir.create(hl_dirs_bgy_rel, showWarnings = FALSE, recursive = TRUE)

# Venn folder
venn_dir <- file.path(main_dirs[4], "VennPlots")
dir.create(venn_dir, showWarnings = FALSE, recursive = TRUE)

# --------------------- Group definitions -----------------------
groups_regex <- list(
  "Stomach NM"  = "Stomach_.*NM",
  "Stomach NIC" = "Stomach_.*NIC",
  "Jejunum NM"  = "Jejunum_.*NM",
  "Jejunum EIF" = "Jejunum_.*EIF",
  "Colon NM"    = "Colon_.*NM",
  "Colon EIF"   = "Colon_.*EIF"
)

# for protein counts – region-level groups
groups_regex_core <- groups_regex

assign_groups <- function(samples, regex_named) {
  grp <- rep(NA_character_, length(samples))
  for (g in names(regex_named)) {
    hits <- stringr::str_detect(samples, regex_named[[g]])
    grp[is.na(grp) & hits] <- g
  }
  grp
}

# --------------------- Helper: numeric coercers ----------------
strip_first_num <- function(x) suppressWarnings(as.numeric(stringr::str_replace(x, ";.*$", "")))
comma2dot_num  <- function(x){
  x <- stringr::str_replace_all(as.character(x), ",", ".")
  suppressWarnings(as.numeric(x))
}

# ===============================================================
# 1) LOAD + BASIC CLEAN (human-only, single protein id)
# ===============================================================
df_raw <- readr::read_tsv(
  perseus_file, guess_max = 300000,
  na = c("", "NA", "#N/A", "#NUM!", "NaN", "NULL")
)

# ===============================================================
# 1a) AUTO-DETECT & REMOVE Colon EIF OUTLIER REPLICATES (GLOBAL)
#     - Uses a preliminary PCA
#     - Removes the TWO Colon EIF samples with lowest PC2
# ===============================================================

message("🔍 Detecting Colon EIF outliers via preliminary PCA...")

quant_cols_tmp <- grep("\\.raw\\.PG\\.Quantity$", names(df_raw), value = TRUE)

if (length(quant_cols_tmp) >= 2) {
  
  df_tmp <- df_raw %>%
    dplyr::filter(`PG.Organisms` == "Homo sapiens") %>%
    dplyr::filter(!stringr::str_detect(`PG.ProteinGroups`, ";"))
  
  if (nrow(df_tmp) > 10) {
    
    mat_tmp <- df_tmp[, quant_cols_tmp, drop = FALSE]
    
    mat_tmp <- as.matrix(
      sapply(mat_tmp, function(x) {
        suppressWarnings(as.numeric(stringr::str_replace(as.character(x), ";.*$", "")))
      })
    )
    
    rownames(mat_tmp) <- make.unique(
      ifelse(is.na(df_tmp$`PG.Genes`) | df_tmp$`PG.Genes` == "",
             "NoGene",
             as.character(df_tmp$`PG.Genes`))
    )
    
    for (j in seq_len(ncol(mat_tmp))) {
      col_j <- mat_tmp[, j]
      finite_idx <- is.finite(col_j)
      mu <- mean(col_j[finite_idx], na.rm = TRUE)
      col_j[!finite_idx] <- mu
      mat_tmp[, j] <- col_j
    }
    
    keep_rows_tmp <- apply(mat_tmp, 1, function(v) sd(v, na.rm = TRUE) > 0)
    mat_tmp <- mat_tmp[keep_rows_tmp, , drop = FALSE]
    
    if (nrow(mat_tmp) > 10) {
      
      pca_tmp <- tryCatch(prcomp(t(mat_tmp), scale. = TRUE), error = function(e) NULL)
      
      if (!is.null(pca_tmp)) {
        
        pca_df_tmp <- as.data.frame(pca_tmp$x) %>%
          tibble::rownames_to_column("Sample")
        
        pca_df_tmp$Group <- assign_groups(pca_df_tmp$Sample, groups_regex)
        
        # --- NEW RULE: drop the TWO Colon EIF replicates with lowest PC2 ---
        colon_eif_df <- pca_df_tmp %>%
          dplyr::filter(Group == "Colon EIF")
        
        if (nrow(colon_eif_df) >= 2) {
          colon_eif_outliers <- colon_eif_df %>%
            dplyr::arrange(PC2) %>%      # most negative PC2 on top
            dplyr::slice_head(n = 2) %>% # take 2 worst
            dplyr::pull(Sample)
        } else {
          colon_eif_outliers <- character(0)
        }
        
        if (length(colon_eif_outliers) > 0) {
          message("❗ Removing Colon EIF outliers from ALL analyses:")
          print(colon_eif_outliers)
          
          df_raw <- df_raw %>%
            dplyr::select(-dplyr::all_of(colon_eif_outliers))
        } else {
          message("✔ No Colon EIF outliers detected (Colon EIF < 2 samples).")
        }
        
      } else {
        message("⚠️ Preliminary PCA failed — skipping outlier detection.")
      }
    } else {
      message("⚠️ Too few variable proteins for preliminary PCA — skipping outlier detection.")
    }
  } else {
    message("⚠️ Too few rows after minimal filtering — skipping outlier detection.")
  }
} else {
  message("⚠️ No quantitative columns found for preliminary PCA — skipping outlier detection.")
}

# ---- After outlier removal, define quant / Welch columns ----
quant_cols  <- grep("\\.raw\\.PG\\.Quantity$", names(df_raw), value = TRUE)
welch_cols  <- grep("Welch", names(df_raw), value = TRUE)

# ---- Normal processing continues ----
df0 <- df_raw %>%
  dplyr::filter(`PG.Organisms` == "Homo sapiens") %>%
  dplyr::filter(!stringr::str_detect(`PG.ProteinGroups`, ";")) %>%
  dplyr::mutate(
    Gene        = stringr::str_to_upper(stringr::str_extract(`PG.Genes`, "^[^;]+")),
    Description = `PG.ProteinDescriptions`
  )

if (length(quant_cols) > 0) df0[quant_cols] <- lapply(df0[quant_cols], strip_first_num)
if (length(welch_cols) > 0) df0[welch_cols] <- lapply(df0[welch_cols], comma2dot_num)

orig_quant <- df0[, quant_cols, drop = FALSE]

# ===============================================================
# 2) HIGHLIGHT LIST WITH GROUP SEPARATORS
# ===============================================================
highlight_raw <- tryCatch({
  readxl::read_excel(highlight_file) %>%
    dplyr::pull(1)
}, error = function(e) character(0))

gene_order <- character()
gap_gene_indices <- integer()

if (length(highlight_raw) > 0) {
  for (x in highlight_raw) {
    x_trim <- stringr::str_trim(as.character(x))
    if (is.na(x_trim) || x_trim == "") {
      if (length(gene_order) > 0) {
        gap_gene_indices <- c(gap_gene_indices, length(gene_order))
      }
    } else {
      g <- stringr::str_to_upper(x_trim)
      if (!(g %in% gene_order)) {
        gene_order <- c(gene_order, g)
      }
    }
  }
}

highlight_genes <- gene_order
message("⭐ Highlight genes loaded: ", length(highlight_genes))
if (length(gap_gene_indices) > 0) {
  message("📏 Gene gaps after positions: ", paste(gap_gene_indices, collapse = ", "))
} else {
  message("📏 No gene separators detected in highlight list.")
}

# ===============================================================
# 3) CONDITION-SPECIFIC FILTERING + PRESENCE/QUALITY RULE + IMPUTATION
# ===============================================================
# Filters are applied SEPARATELY per biological condition/group.
# A protein can be retained in one condition and removed in another.
#
# Rule per condition:
#   1) Presence rule:
#        protein must be present in at least 2/3 of replicates in that condition
#        Presence = raw PG.Quantity is finite and > 0
#   2) Quality rule among PRESENT samples only:
#        at least 75% of present samples must have BOTH:
#          - PG.NrOfStrippedSequencesIdentified >= 2
#          - log2 PG.Quantity > 1
#
# Examples:
#   3 replicates total: must be present in >= 2/3.
#      If present in 2 samples, 2/2 present samples must pass quality.
#      If present in 3 samples, 3/3 present samples must pass quality.
#   4 replicates total: must be present in >= 3/4.
#      If present in 4 samples, 3/4 present samples must pass quality.
# ===============================================================

width     <- 0.3
downshift <- 1.8

MIN_UNIQUE_PEPTIDES <- 2
MIN_LOG2_PG_QUANTITY_SAMPLE <- 1
MIN_PRESENT_FRACTION <- 2/3
MIN_QUALITY_FRACTION_AMONG_PRESENT <- 3/4

message("🔎 Applying condition-specific filters:")
message("   - presence in at least ", MIN_PRESENT_FRACTION * 100, "% of replicates per condition")
message("   - among present samples, at least ", MIN_QUALITY_FRACTION_AMONG_PRESENT * 100, "% must have:")
message("       unique stripped sequences >= ", MIN_UNIQUE_PEPTIDES)
message("       AND log2 PG.Quantity > ", MIN_LOG2_PG_QUANTITY_SAMPLE)

# Keep all non-quantity columns; group-specific quantity columns are filled below.
df_proc <- df0[, setdiff(names(df0), quant_cols), drop = FALSE]

# Raw quantity columns after human/single-protein filtering.
quant_only <- grep("\\.PG\\.Quantity$", names(df0), value = TRUE)
orig_quant <- df0[, quant_only, drop = FALSE]
orig_quant[] <- lapply(orig_quant, strip_first_num)

# Condition/sample-specific unique peptide columns from Spectronaut protein-group export.
# These usually look like:
#   [sample].raw.PG.NrOfStrippedSequencesIdentified
unique_pep_cols_all <- grep("\\.raw\\.PG\\.NrOfStrippedSequencesIdentified$", names(df0), value = TRUE)
if (length(unique_pep_cols_all) > 0) {
  df0[unique_pep_cols_all] <- lapply(df0[unique_pep_cols_all], strip_first_num)
} else {
  warning("⚠️ No sample-level PG.NrOfStrippedSequencesIdentified columns found. Unique peptide filter cannot be applied per sample/condition.")
}

# Optional experiment-wide column, exported for reference only. It is NOT used for the
# condition-specific 75% quality rule unless no sample-level peptide columns exist.
unique_pep_global_col <- grep(
  "^PG\\.NrOfStrippedSequencesIdentified \\(Experiment-wide\\)$",
  names(df0),
  value = TRUE
)
if (length(unique_pep_global_col) > 0) {
  df0[unique_pep_global_col] <- lapply(df0[unique_pep_global_col], strip_first_num)
}

# Pre-imputation detection matrix used later for protein counts and Venn diagrams.
# Failed proteins are set to NA for that condition, so they do not count downstream.
detect_mat <- as.data.frame(matrix(NA, nrow = nrow(df0), ncol = length(quant_only)))
colnames(detect_mat) <- quant_only
safe_names <- ifelse(is.na(df0$Gene) | df0$Gene == "", "NoGene", as.character(df0$Gene))
rownames(detect_mat) <- make.unique(safe_names)

# Detailed QC tables.
qc_summary <- list()
condition_filter_tables <- list()

for (g in names(groups_regex)) {
  cols_g <- grep(groups_regex[[g]], quant_only, value = TRUE)
  if (length(cols_g) == 0) next

  # Match each PG.Quantity sample column to its corresponding unique peptide column.
  pep_cols_g_expected <- stringr::str_replace(
    cols_g,
    "\\.raw\\.PG\\.Quantity$",
    ".raw.PG.NrOfStrippedSequencesIdentified"
  )
  pep_cols_g <- pep_cols_g_expected[pep_cols_g_expected %in% names(df0)]

  sub <- df0[, c("Gene", cols_g), drop = FALSE]
  sub[, cols_g] <- lapply(sub[, cols_g, drop = FALSE], strip_first_num)

  # -------------------------------
  # A) Presence rule per condition
  # -------------------------------
  present_mat <- as.data.frame(sub[, cols_g, drop = FALSE])
  present_mat[] <- lapply(present_mat, function(x) is.finite(x) & x > 0)
  n_present <- rowSums(present_mat, na.rm = TRUE)
  min_present_required <- ceiling(MIN_PRESENT_FRACTION * length(cols_g))
  keep_presence <- n_present >= min_present_required

  # -------------------------------
  # B) Quality rule among PRESENT samples only
  #    A present sample passes quality only if:
  #      log2 PG.Quantity > 1 AND unique peptides >= 2
  # -------------------------------
  abundance_quality_mat <- as.data.frame(sub[, cols_g, drop = FALSE])
  abundance_quality_mat[] <- lapply(abundance_quality_mat, function(x) is.finite(x) & x > MIN_LOG2_PG_QUANTITY_SAMPLE)

  if (length(pep_cols_g) == length(cols_g)) {
    pep_mat <- as.data.frame(df0[, pep_cols_g, drop = FALSE])
    pep_mat[] <- lapply(pep_mat, function(x) is.finite(x) & x >= MIN_UNIQUE_PEPTIDES)
    names(pep_mat) <- cols_g
    peptide_filter_mode <- "sample-level"
  } else if (length(unique_pep_global_col) > 0) {
    warning("⚠️ ", g, ": no complete matching sample-level unique peptide columns found; using experiment-wide peptide count as fallback for all samples.")
    global_pep_ok <- is.finite(df0[[unique_pep_global_col[1]]]) & df0[[unique_pep_global_col[1]]] >= MIN_UNIQUE_PEPTIDES
    pep_mat <- as.data.frame(matrix(global_pep_ok, nrow = nrow(df0), ncol = length(cols_g)))
    names(pep_mat) <- cols_g
    peptide_filter_mode <- "experiment-wide fallback"
  } else {
    warning("⚠️ ", g, ": unique peptide filter skipped because no peptide-count columns were found.")
    pep_mat <- as.data.frame(matrix(TRUE, nrow = nrow(df0), ncol = length(cols_g)))
    names(pep_mat) <- cols_g
    peptide_filter_mode <- "not applied"
  }

  quality_pass_mat <- present_mat & abundance_quality_mat & pep_mat
  n_quality_pass <- rowSums(quality_pass_mat, na.rm = TRUE)
  min_quality_required <- ifelse(n_present > 0, ceiling(MIN_QUALITY_FRACTION_AMONG_PRESENT * n_present), NA_real_)
  quality_fraction_among_present <- ifelse(n_present > 0, n_quality_pass / n_present, NA_real_)
  keep_quality <- n_present > 0 & n_quality_pass >= min_quality_required

  # For reporting only: mean log2 PG.Quantity among present samples and mean/max unique peptides.
  mean_log2_pg_present <- apply(
    sub[, cols_g, drop = FALSE],
    1,
    function(x) {
      x <- suppressWarnings(as.numeric(x))
      x <- x[is.finite(x) & x > 0]
      if (length(x) == 0) NA_real_ else mean(x, na.rm = TRUE)
    }
  )

  if (length(pep_cols_g) > 0) {
    pep_values <- df0[, pep_cols_g, drop = FALSE]
    pep_values[] <- lapply(pep_values, strip_first_num)
    unique_peptides_mean_present <- apply(
      pep_values,
      1,
      function(x) {
        x <- suppressWarnings(as.numeric(x))
        x <- x[is.finite(x)]
        if (length(x) == 0) NA_real_ else mean(x, na.rm = TRUE)
      }
    )
    unique_peptides_max_present <- apply(
      pep_values,
      1,
      function(x) {
        x <- suppressWarnings(as.numeric(x))
        x <- x[is.finite(x)]
        if (length(x) == 0) NA_real_ else max(x, na.rm = TRUE)
      }
    )
  } else if (length(unique_pep_global_col) > 0) {
    unique_peptides_mean_present <- suppressWarnings(as.numeric(df0[[unique_pep_global_col[1]]]))
    unique_peptides_max_present  <- suppressWarnings(as.numeric(df0[[unique_pep_global_col[1]]]))
  } else {
    unique_peptides_mean_present <- NA_real_
    unique_peptides_max_present  <- NA_real_
  }

  # Combined condition-specific keep rule.
  keep_rows <- keep_presence & keep_quality

  removed_presence <- sum(!keep_presence, na.rm = TRUE)
  removed_quality <- sum(keep_presence & !keep_quality, na.rm = TRUE)
  deleted_total <- sum(!keep_rows, na.rm = TRUE)
  retained_total <- sum(keep_rows, na.rm = TRUE)

  # Detection matrix: failed proteins are NA for this condition.
  det_sub <- orig_quant[, cols_g, drop = FALSE]
  det_sub[!keep_rows, ] <- NA
  detect_mat[, cols_g] <- det_sub > 0

  # Exportable per-condition filter table.
  condition_filter_tables[[g]] <- tibble::tibble(
    ProteinGroups = if ("PG.ProteinGroups" %in% names(df0)) df0$`PG.ProteinGroups` else NA_character_,
    Gene = df0$Gene,
    Description = if ("Description" %in% names(df0)) df0$Description else if ("PG.ProteinDescriptions" %in% names(df0)) df0$`PG.ProteinDescriptions` else NA_character_,
    Group = g,
    N_Replicates_Group = length(cols_g),
    N_Present_Group = n_present,
    Min_Present_Required = min_present_required,
    Pass_Presence_2of3 = keep_presence,
    Mean_Log2_PG_Quantity_PresentSamples = mean_log2_pg_present,
    UniquePeptides_Group_Mean = unique_peptides_mean_present,
    UniquePeptides_Group_Max = unique_peptides_max_present,
    Peptide_Filter_Mode = peptide_filter_mode,
    N_QualityPass_Group = n_quality_pass,
    Min_QualityPass_Required = min_quality_required,
    QualityPass_Fraction_AmongPresent = quality_fraction_among_present,
    Pass_Quality_75pct_AmongPresent = keep_quality,
    Retained_For_This_Group = keep_rows,
    Filter_Reason = dplyr::case_when(
      keep_rows ~ "Retained",
      !keep_presence ~ "Removed: presence < 2/3 replicates",
      keep_presence & !keep_quality ~ "Removed: <75% of present samples have both unique peptides >=2 and log2 PG.Quantity >1",
      TRUE ~ "Removed"
    )
  )

  # Subset to retained proteins for this condition before imputation.
  sub <- sub[keep_rows, , drop = FALSE]

  v_all <- as.numeric(unlist(sub[, cols_g, drop = FALSE]))
  v_all <- v_all[is.finite(v_all) & v_all > 0]

  imputed_total <- 0

  if (length(v_all) > 0 && nrow(sub) > 0) {
    mu  <- mean(v_all, na.rm = TRUE)
    sdv <- sd(v_all,  na.rm = TRUE)
    if (!is.finite(sdv) || sdv == 0) sdv <- 0.1
    mu_imp <- mu - downshift * sdv
    sd_imp <- width * sdv

    for (c in cols_g) {
      z_idx <- which(sub[[c]] == 0 | is.na(sub[[c]]))
      if (length(z_idx) > 0) {
        sub[[c]][z_idx] <- stats::rnorm(length(z_idx), mean = mu_imp, sd = sd_imp)
        imputed_total <- imputed_total + length(z_idx)
      }
    }

    for (cc in cols_g) if (!cc %in% names(df_proc)) df_proc[[cc]] <- NA_real_
    idx <- match(df_proc$Gene, sub$Gene)
    for (cc in cols_g) df_proc[[cc]] <- sub[[cc]][idx]
  } else {
    for (cc in cols_g) if (!cc %in% names(df_proc)) df_proc[[cc]] <- NA_real_
    warning("⚠️ ", g, ": no retained proteins with finite PG.Quantity after condition-specific filtering.")
  }

  qc_summary[[g]] <- tibble::tibble(
    Group = g,
    RepCount = length(cols_g),
    Retained = retained_total,
    Removed_Total = deleted_total,
    Removed_Presence_lt_2of3 = removed_presence,
    Removed_Quality_lt_75pct = removed_quality,
    Imputed = imputed_total,
    ImputedPct = 100 * imputed_total / max(1, retained_total * length(cols_g)),
    Presence_Fraction_Cutoff = MIN_PRESENT_FRACTION,
    Quality_Fraction_AmongPresent_Cutoff = MIN_QUALITY_FRACTION_AMONG_PRESENT,
    Sample_Log2PGQuantity_Cutoff = MIN_LOG2_PG_QUANTITY_SAMPLE,
    UniquePeptide_Cutoff = MIN_UNIQUE_PEPTIDES,
    Peptide_Filter_Mode = peptide_filter_mode
  )

  message(sprintf(
    "✔ %s — retained %d; removed %d total (%d low presence, %d low quality); imputed %d zeros (%.2f%%).",
    g,
    retained_total,
    deleted_total,
    removed_presence,
    removed_quality,
    imputed_total,
    100 * imputed_total / max(1, retained_total * length(cols_g))
  ))
}

qc_table <- bind_rows(qc_summary)
qc_out <- file.path(main_dirs[3], "QC_ConditionSpecific_Filter_Imputation_Summary.xlsx")
writexl::write_xlsx(qc_table, qc_out)
message("📘 Condition-specific QC summary saved → ", qc_out)

condition_filter_out <- file.path(main_dirs[3], "ConditionSpecific_Filter_Details_By_Group.xlsx")
if (length(condition_filter_tables) > 0) {
  condition_filter_tables_xlsx <- condition_filter_tables
  names(condition_filter_tables_xlsx) <- substr(gsub("[^A-Za-z0-9_]+", "_", names(condition_filter_tables_xlsx)), 1, 31)
  writexl::write_xlsx(condition_filter_tables_xlsx, condition_filter_out)
  message("📘 Condition-specific filter details saved → ", condition_filter_out)
}

# ===============================================================
# 4) GROUP MAPPING for downstream analyses
# ===============================================================
quant_cols_proc <- grep("\\.PG\\.Quantity$", names(df_proc), value = TRUE)
message(sprintf("📊 Detected %d processed quantitative columns.", length(quant_cols_proc)))

sample_groups <- assign_groups(quant_cols_proc, groups_regex)

group_map_df <- tibble(
  Sample = quant_cols_proc,
  Group  = sample_groups
) %>% filter(!is.na(Group))

write_xlsx(group_map_df, file.path(main_dirs[3], "Sample_Group_Mapping.xlsx"))
message("📘 Sample-to-Group mapping saved → Sample_Group_Mapping.xlsx")

# ===============================================================
# 5) BUILD CLEAN QUANTITATIVE MATRIX
# ===============================================================
names(df_proc) <- make.unique(names(df_proc))
df_proc <- df_proc[, !duplicated(names(df_proc))]

if (sum(names(df_proc) == "Description") > 1) {
  keep_first <- match("Description", names(df_proc))
  df_proc <- df_proc[, -setdiff(which(names(df_proc) == "Description"), keep_first)]
}

rename_safe <- function(data, new, old) {
  if (old %in% names(data) && !(new %in% names(data))) {
    dplyr::rename(data, !!new := !!sym(old))
  } else {
    data
  }
}

df_proc <- df_proc %>%
  rename_safe("ProteinGroups",  "PG.ProteinGroups") %>%
  rename_safe("Genes",          "PG.Genes") %>%
  rename_safe("Organism",       "PG.Organisms") %>%
  rename_safe("Description",    "PG.ProteinDescriptions")

df_quant <- df_proc %>%
  dplyr::select(ProteinGroups, Genes, Organism, Description, dplyr::all_of(quant_cols_proc)) %>%
  dplyr::filter(Organism == "Homo sapiens") %>%
  dplyr::filter(!stringr::str_detect(ProteinGroups, ";"))

message(sprintf("✅ Retained %d human single-protein entries after cleaning.", nrow(df_quant)))

# ===============================================================
# Helper: get replicate columns for a given condition
# ===============================================================
get_cols <- function(condition_name, quant_df = df_quant, regex_map = groups_regex) {
  regx <- regex_map[[condition_name]]
  if (is.null(regx)) {
    warning(sprintf("⚠️ No regex found for condition: %s", condition_name))
    return(character(0))
  }
  cols <- grep(regx, names(quant_df), value = TRUE)
  if (length(cols) == 0)
    warning(sprintf("⚠️ No columns matched for condition: %s (pattern: %s)", condition_name, regx))
  return(cols)
}


# ===============================================================
# 6) HIGHLIGHTED-PROTEIN HEATMAP
#    Final manuscript heatmap only:
#    HighlightPlots_v2_blue_green_yellow_relative
# ===============================================================

# -------------------------------
# EDIT HERE: heatmap export quality
# -------------------------------
HM_FORMAT    <- "png"   # "png" for presentations; "pdf" for vector export
HM_WIDTH_IN  <- 18
HM_HEIGHT_IN <- 10
HM_RES       <- 600

# -------------------------------
# EDIT HERE: heatmap readability
# -------------------------------
HM_FONTSIZE_ROW <- 11
HM_FONTSIZE_COL <- 10
HM_CELLH        <- 20
HM_CELLW        <- 20
HM_ANGLE_COL    <- 45

# Middle colour is intentionally light grey instead of white, so Z-score 0 is visible.
HM_MID_COLOUR <- "#F0F0F0"
palette_bgy <- c("#08306B", HM_MID_COLOUR, "#99000D")

ab_long <- df_proc %>%
  dplyr::filter(Gene %in% highlight_genes) %>%
  tidyr::pivot_longer(
    cols = dplyr::all_of(quant_cols_proc),
    names_to = "Sample",
    values_to = "log2Abundance"
  )

group_map <- tibble::tibble(
  Sample = quant_cols_proc,
  Group  = assign_groups(quant_cols_proc, groups_regex)
) %>% dplyr::filter(!is.na(Group))

highlight_order <- highlight_genes[highlight_genes %in% unique(ab_long$Gene)]
if (length(highlight_order) == 0) highlight_order <- unique(ab_long$Gene)

build_group_agg <- function(long_df, groups_keep, order_lvls) {
  long_df %>%
    dplyr::inner_join(group_map %>% dplyr::filter(Group %in% groups_keep), by = "Sample") %>%
    dplyr::group_by(Gene, Group) %>%
    dplyr::summarise(log2Abundance = mean(log2Abundance, na.rm = TRUE), .groups = "drop") %>%
    dplyr::mutate(
      Group = factor(Group, levels = order_lvls),
      Gene  = factor(Gene,  levels = highlight_order)
    ) %>%
    dplyr::ungroup()
}

matrix_from_grouped <- function(grouped_df) {
  group_order <- levels(grouped_df$Group)
  gene_order  <- highlight_order

  wide <- grouped_df %>%
    dplyr::select(Gene, Group, log2Abundance) %>%
    dplyr::distinct(Gene, Group, .keep_all = TRUE) %>%
    tidyr::pivot_wider(names_from = Gene, values_from = log2Abundance) %>%
    dplyr::arrange(factor(Group, levels = group_order))

  for (g in gene_order) {
    if (!g %in% names(wide)) wide[[g]] <- NA_real_
  }
  wide <- wide %>% dplyr::select(Group, dplyr::all_of(gene_order))

  mat <- as.matrix(wide[, -1, drop = FALSE])
  rownames(mat) <- as.character(wide$Group)
  storage.mode(mat) <- "numeric"
  attr(mat, "gap_cols") <- gap_gene_indices
  mat
}

# Remove highlighted proteins that failed filtering or have no useful variation.
filter_heatmap_genes <- function(mat, min_finite = 1, require_variation = FALSE) {
  if (is.null(mat) || nrow(mat) == 0 || ncol(mat) == 0) return(mat)
  original_cols <- colnames(mat)
  keep <- apply(mat, 2, function(x) {
    x <- suppressWarnings(as.numeric(x))
    x <- x[is.finite(x)]
    if (length(x) < min_finite) return(FALSE)
    if (require_variation) {
      sdv <- stats::sd(x, na.rm = TRUE)
      if (!is.finite(sdv) || sdv == 0) return(FALSE)
    }
    TRUE
  })
  keep[is.na(keep)] <- FALSE
  mat2 <- mat[, keep, drop = FALSE]
  kept_cols <- colnames(mat2)
  if (length(kept_cols) > 0 && length(gap_gene_indices) > 0) {
    kept_original_pos <- match(kept_cols, original_cols)
    new_gaps <- unique(vapply(gap_gene_indices, function(g) sum(kept_original_pos <= g), integer(1)))
    new_gaps <- new_gaps[new_gaps > 0 & new_gaps < ncol(mat2)]
  } else {
    new_gaps <- integer(0)
  }
  attr(mat2, "gap_cols") <- new_gaps
  mat2
}

zscore_cols <- function(mat) {
  mat <- filter_heatmap_genes(mat, min_finite = 2, require_variation = TRUE)
  if (is.null(mat) || nrow(mat) == 0 || ncol(mat) == 0) return(mat)
  gap_cols <- attr(mat, "gap_cols")
  mat_z <- mat
  for (j in seq_len(ncol(mat_z))) {
    col_j <- suppressWarnings(as.numeric(mat_z[, j]))
    mu  <- mean(col_j, na.rm = TRUE)
    sdv <- stats::sd(col_j, na.rm = TRUE)
    if (!is.finite(sdv) || sdv == 0) {
      mat_z[, j] <- NA_real_
    } else {
      mat_z[, j] <- (col_j - mu) / sdv
    }
  }
  attr(mat_z, "gap_cols") <- gap_cols
  mat_z
}

hm_force_ext <- function(path, ext) {
  path_noext <- sub("\\.[A-Za-z0-9]+$", "", path)
  paste0(path_noext, ".", ext)
}

save_pheatmap <- function(ph, file_out, width_in = HM_WIDTH_IN, height_in = HM_HEIGHT_IN, res = HM_RES) {
  ext <- tolower(tools::file_ext(file_out))
  if (ext == "pdf") {
    grDevices::pdf(file_out, width = width_in, height = height_in, useDingbats = FALSE)
    grid::grid.newpage(); grid::grid.draw(ph$gtable); grDevices::dev.off()
  } else {
    grDevices::png(file_out, width = width_in, height = height_in, units = "in", res = res, type = "cairo-png")
    grid::grid.newpage(); grid::grid.draw(ph$gtable); grDevices::dev.off()
  }
}

make_heatmap_relative_bgy <- function(grouped_df, file_out, title, palette) {
  mat <- matrix_from_grouped(grouped_df)
  mat_z <- zscore_cols(mat)
  if (is.null(mat_z) || nrow(mat_z) == 0 || ncol(mat_z) == 0) {
    message("⚠️ Skipping Z-score heatmap: no retained highlighted proteins with >=2 variable values for ", title)
    return(invisible(NULL))
  }

  finite_vals <- mat_z[is.finite(mat_z)]
  lim <- if (length(finite_vals) == 0) 1 else max(abs(finite_vals))
  if (!is.finite(lim) || lim == 0) lim <- 1
  breaks <- seq(-lim, lim, length.out = 201)
  file_out <- hm_force_ext(file_out, HM_FORMAT)

  ph <- pheatmap::pheatmap(
    mat_z,
    color        = colorRampPalette(palette)(200),
    na_col       = "white",
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    breaks       = breaks,
    main         = paste0(title, " (Z-score per protein)"),
    fontsize_row = HM_FONTSIZE_ROW,
    fontsize_col = HM_FONTSIZE_COL,
    angle_col    = HM_ANGLE_COL,
    cellheight   = HM_CELLH,
    cellwidth    = HM_CELLW,
    border_color = NA,
    gaps_col     = attr(mat_z, "gap_cols"),
    filename     = NA
  )

  save_pheatmap(ph, file_out)
  invisible(file_out)
}

export_excel <- function(outdir, name, data_list) {
  file_xlsx <- file.path(outdir, paste0("Summary_", name, ".xlsx"))
  writexl::write_xlsx(data_list, file_xlsx)
}

generate_highlight_heatmaps <- function(outdir) {
  defs_plot1 <- c("Stomach NIC", "Jejunum EIF", "Colon EIF")
  defs_plot2 <- c("Stomach NM", "Stomach NIC", "Jejunum NM", "Jejunum EIF", "Colon NM", "Colon EIF")

  agg1 <- build_group_agg(ab_long, defs_plot1, defs_plot1)
  agg2 <- build_group_agg(ab_long, defs_plot2, defs_plot2)

  plots <- list(
    list(agg = agg1, nm = "Plot1_NIC_EIF",
         title = "Highlighted Proteins: Stomach NIC, Jejunum EIF, Colon EIF"),
    list(agg = agg2, nm = "Plot2_NM_NIC_EIF_AllOrgans",
         title = "Highlighted Proteins: NM vs NIC/EIF (All Regions)")
  )

  excel_data <- list()
  for (p in plots) {
    hm_path_stub <- file.path(outdir, paste0("Heatmap_", p$nm, ".", HM_FORMAT))
    make_heatmap_relative_bgy(p$agg, hm_path_stub, p$title, palette_bgy)
    excel_data[[p$nm]] <- p$agg
  }

  export_excel(outdir, "v2_blue_green_yellow_relative", excel_data)
}

generate_highlight_heatmaps(hl_dirs_bgy_rel)

# ===============================================================
# 7) NUMBER OF PROTEINS – histogram
# ===============================================================
count_list <- list()
for (g in names(groups_regex_core)) {
  cols_g <- group_map_df$Sample[group_map_df$Group == g]
  if (length(cols_g) == 0) next
  present <- rowSums(detect_mat[, cols_g, drop = FALSE], na.rm = TRUE) > 0
  n_prot  <- sum(present, na.rm = TRUE)
  count_list[[g]] <- tibble(Group = g, Proteins = n_prot)
}
prot_counts <- bind_rows(count_list)
writexl::write_xlsx(
  list(Protein_Counts = prot_counts),
  file.path(main_dirs[3], "Protein_Counts_By_Group.xlsx")
)

g_counts <- ggplot2::ggplot(prot_counts,
                            ggplot2::aes(x = Group, y = Proteins)) +
  ggplot2::geom_col(fill = "grey50") +
  ggplot2::labs(title = "Number of proteins per group",
                x = "Group", y = "Proteins detected") +
  ggplot2::theme_classic(base_size = 12) +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
ggplot2::ggsave(file.path(main_dirs[3], "Protein_Counts_Histogram.jpeg"),
                g_counts, width = 6, height = 4, dpi = 300)

# ===============================================================
# 8) PCA (global PCA, same axis % for all variants)
#     - Show (N) instead of NM; (D) instead of NIC/EIF
#     - Keep original plot look, only DOUBLE text sizes (axis + labels)
# ===============================================================

pca_group_display <- function(g){
  dplyr::case_when(
    g == "Stomach NM"  ~ "Stomach (N)",
    g == "Jejunum NM"  ~ "Jejunum (N)",
    g == "Colon NM"    ~ "Colon (N)",
    g == "Stomach NIC" ~ "Stomach (D)",
    g == "Jejunum EIF" ~ "Jejunum (D)",
    g == "Colon EIF"   ~ "Colon (D)",
    TRUE ~ g
  )
}

# PCA uses only the six PDO groups.
pca_cols <- quant_cols_proc[!is.na(assign_groups(quant_cols_proc, groups_regex))]

if (length(pca_cols) >= 2) {
  mat <- as.matrix(df_proc[, pca_cols, drop = FALSE])
  storage.mode(mat) <- "numeric"

  # Keep proteins with at least two finite retained values and some variance.
  # This prevents svd/prcomp errors when strict condition-specific filters leave
  # empty or all-NA rows.
  finite_n <- rowSums(is.finite(mat))
  row_sds <- apply(mat, 1, function(v) {
    v <- v[is.finite(v)]
    if (length(v) < 2) return(NA_real_)
    stats::sd(v)
  })
  keep_rows <- finite_n >= 2 & is.finite(row_sds) & row_sds > 0
  mat <- mat[keep_rows, , drop = FALSE]

  if (nrow(mat) >= 2 && ncol(mat) >= 2) {
    # Impute remaining missing retained values with the row mean only for PCA.
    for (i in seq_len(nrow(mat))) {
      row_i <- mat[i, ]
      mu <- mean(row_i[is.finite(row_i)], na.rm = TRUE)
      row_i[!is.finite(row_i)] <- mu
      mat[i, ] <- row_i
    }

    rownames(mat) <- make.unique(ifelse(is.na(df_proc$Gene[keep_rows]) | df_proc$Gene[keep_rows] == "", "NoGene", df_proc$Gene[keep_rows]))

    pca <- tryCatch(
      prcomp(t(mat), scale. = TRUE),
      error = function(e) {
        warning("⚠️ PCA skipped because prcomp failed: ", conditionMessage(e))
        NULL
      }
    )

    if (!is.null(pca)) {
      pca_df <- as.data.frame(pca$x) %>%
        tibble::rownames_to_column("Sample") %>%
        dplyr::mutate(Group = assign_groups(Sample, groups_regex)) %>%
        dplyr::filter(!is.na(Group)) %>%
        dplyr::mutate(GroupDisp = pca_group_display(Group))

      cols_pca <- c(
        "Stomach (N)"  = "#FFB347", "Stomach (D)" = "#CC5500",
        "Jejunum (N)"  = "#5DADE2", "Jejunum (D)" = "#154360",
        "Colon (N)"    = "#C39BD3", "Colon (D)"   = "#4A235A"
      )

      pc1_var <- 100 * summary(pca)$importance[2, 1]
      pc2_var <- 100 * summary(pca)$importance[2, 2]

      plot_pca <- function(df_p, stub, title_suffix) {
        if (nrow(df_p) < 3) {
          message("ℹ️ PCA plot skipped for ", title_suffix, " because fewer than 3 samples are available.")
          return(NULL)
        }

        df_p <- df_p %>% dplyr::mutate(GroupDisp = pca_group_display(Group))

        base_size <- 12
        axis_title_size <- 16
        axis_text_size  <- 16
        group_label_size <- 4.8

        g <- ggplot2::ggplot(df_p, ggplot2::aes(x = PC1, y = PC2, color = GroupDisp)) +
          ggplot2::geom_point(size = 3.2) +
          ggplot2::scale_color_manual(values = cols_pca) +
          ggplot2::theme_bw(base_size = base_size) +
          ggplot2::labs(
            title = paste0("PCA: ", title_suffix),
            x = sprintf("PC1 (%.1f%%)", pc1_var),
            y = sprintf("PC2 (%.1f%%)", pc2_var)
          ) +
          ggplot2::theme(
            plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
            axis.title.x = ggplot2::element_text(size = axis_title_size),
            axis.title.y = ggplot2::element_text(size = axis_title_size),
            axis.text.x  = ggplot2::element_text(size = axis_text_size),
            axis.text.y  = ggplot2::element_text(size = axis_text_size),
            legend.position = "none"
          )

        for (grp in unique(df_p$GroupDisp)) {
          df_g <- df_p %>% dplyr::filter(GroupDisp == grp)
          if (nrow(df_g) >= 3) {
            g <- g + ggplot2::stat_ellipse(
              data = df_g,
              geom = "polygon",
              fill = cols_pca[grp],
              alpha = 0.25,
              color = "black",
              linewidth = 0.3
            )
          }
        }

        labs_df <- df_p %>%
          dplyr::group_by(GroupDisp) %>%
          dplyr::summarise(
            PC1 = mean(PC1),
            PC2 = mean(PC2),
            sd1 = sd(PC1),
            sd2 = sd(PC2),
            .groups = "drop"
          ) %>%
          dplyr::mutate(
            sd1 = dplyr::if_else(is.finite(sd1), sd1, 0),
            sd2 = dplyr::if_else(is.finite(sd2), sd2, 0),
            PC1_lab = PC1 + 1.2 * sign(PC1) * sd1,
            PC2_lab = PC2 + 1.2 * sign(PC2) * sd2
          )

        g <- g + ggplot2::geom_text(
          data = labs_df,
          ggplot2::aes(x = PC1_lab, y = PC2_lab, label = GroupDisp, color = GroupDisp),
          fontface = "bold",
          size = group_label_size
        )

        ggplot2::ggsave(
          file.path(main_dirs[2], paste0("PCA_", stub, ".jpeg")),
          g,
          width = 7,
          height = 6,
          dpi = 300
        )
      }

      plot_pca(pca_df, "All_samples", "All samples")

      nm_groups <- c("Stomach NM","Jejunum NM","Colon NM")
      pca_nm <- pca_df %>% dplyr::filter(Group %in% nm_groups)
      plot_pca(pca_nm, "All_N_only", "N only (Stomach/Jejunum/Colon)")

      alt_groups <- c("Stomach NIC","Jejunum EIF","Colon EIF")
      pca_alt <- pca_df %>% dplyr::filter(Group %in% alt_groups)
      plot_pca(pca_alt, "All_D_only", "D only (Stomach/Jejunum/Colon)")

      load_df <- as.data.frame(pca$rotation)
      load_df$ProteinGroups <- rownames(load_df)
      writexl::write_xlsx(load_df, file.path(main_dirs[2], "PCA_loadings.xlsx"))
    }
  } else {
    message("ℹ️ PCA skipped: no proteins remained with at least two finite retained values and non-zero variance.")
  }
} else {
  message("ℹ️ PCA skipped (need at least 2 quantitative columns).")
}

# ===============================================================
# 9) VENN DIAGRAMS + Excel exports
# ===============================================================
detected_genes_in_group <- function(group_name){
  cols <- grep(groups_regex[[group_name]], colnames(detect_mat), value = TRUE)
  if (length(cols) == 0) return(character(0))
  present <- rowSums(detect_mat[, cols, drop = FALSE], na.rm = TRUE) > 0
  genes <- rownames(detect_mat)[present]
  genes[genes != "NoGene" & !is.na(genes)]
}

org_cols <- c("Stomach"="#E67E22","Jejunum"="#2980B9","Colon"="#7D3C98")

save_venn <- function(sets_named, title_stub, fills, labels_named){
  png(
    file.path(venn_dir, paste0("Venn_", gsub(" ","_",title_stub), ".png")),
    width = 1800, height = 1400, res = 200
  )
  grid.newpage()
  if (length(sets_named) == 3) {
    draw.triple.venn(
      area1 = length(sets_named[[1]]),
      area2 = length(sets_named[[2]]),
      area3 = length(sets_named[[3]]),
      n12   = length(intersect(sets_named[[1]], sets_named[[2]])),
      n23   = length(intersect(sets_named[[2]], sets_named[[3]])),
      n13   = length(intersect(sets_named[[1]], sets_named[[3]])),
      n123  = length(Reduce(intersect, sets_named)),
      category = labels_named,
      fill = fills, alpha = 0.45, lwd = 2,
      cex = 1.6, cat.cex = 1.8
    )
  } else if (length(sets_named) == 2) {
    draw.pairwise.venn(
      area1      = length(sets_named[[1]]),
      area2      = length(sets_named[[2]]),
      cross.area = length(intersect(sets_named[[1]], sets_named[[2]])),
      category   = labels_named,
      fill       = fills,
      alpha      = 0.45, lwd = 2,
      cex = 1.8, cat.cex = 2.0
    )
  }
  dev.off()
  
  wb <- openxlsx::createWorkbook()
  add_sheet <- function(name, genes){
    openxlsx::addWorksheet(wb, name)
    openxlsx::writeData(wb, name, tibble(Gene = sort(unique(genes))))
  }
  if (length(sets_named) == 3) {
    A <- sets_named[[1]]; B <- sets_named[[2]]; C <- sets_named[[3]]
    add_sheet(paste0(labels_named[1], "_only"), setdiff(A, union(B, C)))
    add_sheet(paste0(labels_named[2], "_only"), setdiff(B, union(A, C)))
    add_sheet(paste0(labels_named[3], "_only"), setdiff(C, union(A, B)))
    add_sheet("All_3", Reduce(intersect, list(A, B, C)))
    add_sheet("Union_All", union(A, union(B, C)))
  } else if (length(sets_named) == 2) {
    A <- sets_named[[1]]; B <- sets_named[[2]]
    add_sheet(paste0(labels_named[1], "_only"), setdiff(A, B))
    add_sheet(paste0(labels_named[2], "_only"), setdiff(B, A))
    add_sheet("Intersection", intersect(A, B))
    add_sheet("Union", union(A, B))
  }
  openxlsx::saveWorkbook(
    wb,
    file.path(venn_dir, paste0("VennLists_", gsub(" ","_",title_stub), ".xlsx")),
    overwrite = TRUE
  )
}

sNM  <- detected_genes_in_group("Stomach NM")
sNIC <- detected_genes_in_group("Stomach NIC")
jNM  <- detected_genes_in_group("Jejunum NM")
jEIF <- detected_genes_in_group("Jejunum EIF")
cNM  <- detected_genes_in_group("Colon NM")
cEIF <- detected_genes_in_group("Colon EIF")

save_venn(
  list(sNM, jNM, cNM),
  "All_NM_Organs",
  org_cols[c("Stomach","Jejunum","Colon")],
  c("Stomach NM","Jejunum NM","Colon NM")
)
save_venn(
  list(sNIC, jEIF, cEIF),
  "All_EIF_NIC_Organs",
  org_cols[c("Stomach","Jejunum","Colon")],
  c("Stomach NIC","Jejunum EIF","Colon EIF")
)
save_venn(
  list(cNM, cEIF),
  "Colon_NM_vs_EIF",
  rep(org_cols["Colon"], 2),
  c("Colon NM","Colon EIF")
)
save_venn(
  list(jNM, jEIF),
  "Jejunum_NM_vs_EIF",
  rep(org_cols["Jejunum"], 2),
  c("Jejunum NM","Jejunum EIF")
)
save_venn(
  list(sNM, sNIC),
  "Stomach_NM_vs_NIC",
  rep(org_cols["Stomach"], 2),
  c("Stomach NM","Stomach NIC")
)

union_NM   <- union(sNM, union(jNM, cNM))
union_EIFN <- union(sNIC, union(jEIF, cEIF))
save_venn(
  list(union_NM, union_EIFN),
  "Union_NM_vs_Union_EIFNIC",
  c("#95A5A6", "#7F8C8D"),
  c("All NM", "All EIF/NIC")
)

message(sprintf("✅ Retained %d human single-protein entries after cleaning.", nrow(df_quant)))

# ===============================================================
# 10) PEPTIDE / PROTEIN COVERAGE ANALYSIS
  #     - Creates folder 5
  #     - Uses raw/non-imputed PG.Quantity values
  #     - Reports:
  #         1) protein detection coverage across all samples
  #         2) detection coverage by group
  #         3) highlight protein coverage in SAME ORDER as input file
  #         4) peptide-count / sequence-coverage metadata IF present
  # ===============================================================
  
  # -------------------------------
  # Create Folder 8
  # -------------------------------
  pep_dir <- main_dirs[5]
  dir.create(pep_dir, showWarnings = FALSE, recursive = TRUE)
  
  message("📌 Starting peptide/protein coverage analysis...")
  
  # -------------------------------
  # Helpers
  # -------------------------------
  clean_col_for_excel <- function(x) {
    x <- as.character(x)
    x <- stringr::str_replace_all(x, "\\.raw\\.PG\\.Quantity$", "")
    x <- stringr::str_replace_all(x, "[^A-Za-z0-9_]+", "_")
    x <- stringr::str_replace_all(x, "_+", "_")
    x <- stringr::str_replace_all(x, "^_|_$", "")
    x
  }
  
  make_sheet_name <- function(x) {
    x <- gsub("[\\[\\]\\*\\?/\\\\:]", "_", x)
    substr(x, 1, 31)
  }
  
  num_first <- function(x) {
    suppressWarnings(as.numeric(stringr::str_replace(as.character(x), ";.*$", "")))
  }
  
  safe_upper_gene <- function(x) {
    stringr::str_to_upper(stringr::str_extract(as.character(x), "^[^;]+"))
  }
  
  # -------------------------------
  # Use RAW/non-imputed quantitative values from df0
  # -------------------------------
  quant_cols_raw <- grep("\\.raw\\.PG\\.Quantity$", names(df0), value = TRUE)
  
  if (length(quant_cols_raw) == 0) {
    warning("⚠️ No raw PG.Quantity columns found. Folder 8 will be created, but coverage cannot be calculated.")
  } else {
    message("📊 Raw quantitative columns detected for coverage: ", length(quant_cols_raw))
  }
  
  # Raw quant matrix
  raw_quant_mat <- NULL
  raw_detect_mat <- NULL
  
  if (length(quant_cols_raw) > 0) {
    
    raw_quant_mat <- as.data.frame(df0[, quant_cols_raw, drop = FALSE])
    raw_quant_mat[] <- lapply(raw_quant_mat, num_first)
    
    raw_detect_mat <- raw_quant_mat
    raw_detect_mat[] <- lapply(raw_detect_mat, function(x) is.finite(x) & x > 0)
    
    rownames(raw_quant_mat)  <- make.unique(ifelse(is.na(df0$Gene) | df0$Gene == "", "NoGene", df0$Gene))
    rownames(raw_detect_mat) <- rownames(raw_quant_mat)
  }
  
  # -------------------------------
  # Protein metadata
  # -------------------------------
  protein_meta <- tibble::tibble(
    ProteinGroups = if ("PG.ProteinGroups" %in% names(df0)) df0$`PG.ProteinGroups` else NA_character_,
    Gene = if ("Gene" %in% names(df0)) df0$Gene else safe_upper_gene(df0$`PG.Genes`),
    Genes_All = if ("PG.Genes" %in% names(df0)) df0$`PG.Genes` else NA_character_,
    Description = if ("Description" %in% names(df0)) df0$Description else if ("PG.ProteinDescriptions" %in% names(df0)) df0$`PG.ProteinDescriptions` else NA_character_,
    Organism = if ("PG.Organisms" %in% names(df0)) df0$`PG.Organisms` else NA_character_
  )
  
  # -------------------------------
  # Detect peptide-related columns if present
  # -------------------------------
  all_cols <- names(df0)
  
  peptide_like_cols <- grep(
    "peptide|pep\\.|pep_|sequence coverage|sequencecoverage|coverage|unique peptides|razor|stripped sequence|modified sequence",
    all_cols,
    ignore.case = TRUE,
    value = TRUE
  )
  
  # Exclude sample PG.Quantity columns from peptide metadata
  peptide_like_cols <- setdiff(peptide_like_cols, quant_cols_raw)
  
  # Separate possible peptide-count and sequence-coverage columns
  peptide_count_cols <- grep(
    "peptide.*count|count.*peptide|unique peptides|unique_peptides|razor.*peptide|peptides$|^peptides$|pg\\.quantity\\.peptides",
    peptide_like_cols,
    ignore.case = TRUE,
    value = TRUE
  )
  
  sequence_coverage_cols <- grep(
    "sequence.*coverage|coverage.*sequence|protein.*coverage|coverage",
    peptide_like_cols,
    ignore.case = TRUE,
    value = TRUE
  )
  
  message("🧩 Peptide-like metadata columns detected: ", length(peptide_like_cols))
  if (length(peptide_like_cols) > 0) {
    message("   ", paste(peptide_like_cols, collapse = " | "))
  }
  
  # Raw peptide metadata export
  pep_meta <- tibble::tibble()
  
  if (length(peptide_like_cols) > 0) {
    pep_meta <- df0[, peptide_like_cols, drop = FALSE] %>%
      as.data.frame()
    
    names(pep_meta) <- clean_col_for_excel(names(pep_meta))
  }
  
  # Numeric peptide count columns
  pep_count_numeric <- list()
  
  if (length(peptide_count_cols) > 0) {
    for (cc in peptide_count_cols) {
      vals <- num_first(df0[[cc]])
      if (sum(is.finite(vals), na.rm = TRUE) > 0) {
        pep_count_numeric[[clean_col_for_excel(cc)]] <- vals
      }
    }
  }
  
  # Numeric sequence coverage columns
  seq_cov_numeric <- list()
  
  if (length(sequence_coverage_cols) > 0) {
    for (cc in sequence_coverage_cols) {
      vals <- num_first(df0[[cc]])
      if (sum(is.finite(vals), na.rm = TRUE) > 0) {
        
        # If coverage exported as 0–1, convert to %
        if (max(vals, na.rm = TRUE) <= 1) {
          vals <- vals * 100
        }
        
        seq_cov_numeric[[clean_col_for_excel(cc)]] <- vals
      }
    }
  }
  
  # -------------------------------
  # Overall protein detection coverage
  # -------------------------------
  coverage_summary <- protein_meta
  
  if (!is.null(raw_detect_mat) && ncol(raw_detect_mat) > 0) {
    
    coverage_summary <- coverage_summary %>%
      dplyr::mutate(
        N_Samples_Total = ncol(raw_detect_mat),
        N_Samples_Detected = rowSums(raw_detect_mat, na.rm = TRUE),
        Detection_Coverage_Pct_AllSamples = 100 * N_Samples_Detected / pmax(N_Samples_Total, 1),
        Mean_Log2Abundance_DetectedOnly = apply(raw_quant_mat, 1, function(x) {
          x <- x[is.finite(x) & x > 0]
          if (length(x) == 0) NA_real_ else mean(x, na.rm = TRUE)
        }),
        Median_Log2Abundance_DetectedOnly = apply(raw_quant_mat, 1, function(x) {
          x <- x[is.finite(x) & x > 0]
          if (length(x) == 0) NA_real_ else median(x, na.rm = TRUE)
        })
      )
    
  } else {
    
    coverage_summary <- coverage_summary %>%
      dplyr::mutate(
        N_Samples_Total = NA_integer_,
        N_Samples_Detected = NA_integer_,
        Detection_Coverage_Pct_AllSamples = NA_real_,
        Mean_Log2Abundance_DetectedOnly = NA_real_,
        Median_Log2Abundance_DetectedOnly = NA_real_
      )
  }
  
  # -------------------------------
  # Add peptide count information if available
  # -------------------------------
  if (length(pep_count_numeric) > 0) {
    
    for (nm in names(pep_count_numeric)) {
      coverage_summary[[paste0("PeptideCount_", nm)]] <- pep_count_numeric[[nm]]
    }
    
    coverage_summary$Best_Available_Peptide_Count <- apply(
      as.data.frame(pep_count_numeric),
      1,
      function(x) {
        x <- suppressWarnings(as.numeric(x))
        if (all(!is.finite(x))) NA_real_ else max(x, na.rm = TRUE)
      }
    )
    
  } else {
    
    coverage_summary$Best_Available_Peptide_Count <- NA_real_
  }
  
  # -------------------------------
  # Add sequence coverage information if available
  # -------------------------------
  if (length(seq_cov_numeric) > 0) {
    
    for (nm in names(seq_cov_numeric)) {
      coverage_summary[[paste0("SequenceCoveragePct_", nm)]] <- seq_cov_numeric[[nm]]
    }
    
    coverage_summary$Best_Available_Sequence_Coverage_Pct <- apply(
      as.data.frame(seq_cov_numeric),
      1,
      function(x) {
        x <- suppressWarnings(as.numeric(x))
        if (all(!is.finite(x))) NA_real_ else max(x, na.rm = TRUE)
      }
    )
    
  } else {
    
    coverage_summary$Best_Available_Sequence_Coverage_Pct <- NA_real_
  }
  
  coverage_summary <- coverage_summary %>%
    dplyr::arrange(
      dplyr::desc(Detection_Coverage_Pct_AllSamples),
      dplyr::desc(Best_Available_Peptide_Count),
      Gene
    )
  
  # -------------------------------
  # Group-level detection coverage
  # -------------------------------
  group_coverage_long <- tibble::tibble()
  group_coverage_wide <- tibble::tibble()
  sample_group_map_raw <- tibble::tibble()
  
  if (!is.null(raw_detect_mat) && ncol(raw_detect_mat) > 0) {
    
    sample_group_map_raw <- tibble::tibble(
      Sample = quant_cols_raw,
      CleanSample = clean_col_for_excel(quant_cols_raw),
      Group = assign_groups(quant_cols_raw, groups_regex)
    ) %>%
      dplyr::filter(!is.na(Group))
    
    group_coverage_long <- purrr::map_dfr(names(groups_regex), function(g) {
      
      cols_g <- sample_group_map_raw$Sample[sample_group_map_raw$Group == g]
      
      if (length(cols_g) == 0) {
        return(NULL)
      }
      
      det_g <- raw_detect_mat[, cols_g, drop = FALSE]
      
      tibble::tibble(
        ProteinGroups = protein_meta$ProteinGroups,
        Gene = protein_meta$Gene,
        Description = protein_meta$Description,
        Group = g,
        N_Samples_Group = length(cols_g),
        N_Detected_Group = rowSums(det_g, na.rm = TRUE),
        Detection_Coverage_Pct_Group = 100 * N_Detected_Group / pmax(N_Samples_Group, 1),
        Detected_In_Group = N_Detected_Group > 0
      )
    })
    
    if (nrow(group_coverage_long) > 0) {
      
      group_coverage_wide <- group_coverage_long %>%
        dplyr::select(
          ProteinGroups,
          Gene,
          Group,
          Detection_Coverage_Pct_Group
        ) %>%
        tidyr::pivot_wider(
          names_from = Group,
          values_from = Detection_Coverage_Pct_Group,
          names_prefix = "CoveragePct_"
        )
    }
  }
  
  # -------------------------------
  # Sample-level detected/not detected matrix
  # -------------------------------
  sample_detection_matrix <- tibble::tibble()
  
  if (!is.null(raw_detect_mat) && ncol(raw_detect_mat) > 0) {
    
    sample_detection_matrix <- dplyr::bind_cols(
      protein_meta %>%
        dplyr::select(ProteinGroups, Gene, Description),
      as.data.frame(raw_detect_mat)
    )
    
    names(sample_detection_matrix) <- clean_col_for_excel(names(sample_detection_matrix))
  }
  
  # -------------------------------
  # Highlight-only coverage
  #   - Keeps same order as Proteins_to_highlight.xlsx
  #   - Keeps proteins even if they were not found in the dataset
  # -------------------------------
  highlight_coverage <- tibble::tibble()
  
  if (exists("highlight_genes") && length(highlight_genes) > 0) {
    
    highlight_order_tbl <- tibble::tibble(
      Gene = highlight_genes,
      Highlight_Input_Order = seq_along(highlight_genes)
    )
    
    highlight_coverage <- highlight_order_tbl %>%
      dplyr::left_join(
        coverage_summary,
        by = "Gene"
      ) %>%
      dplyr::mutate(
        Found_In_Protein_File = !is.na(ProteinGroups)
      ) %>%
      dplyr::arrange(Highlight_Input_Order)
  }
  
  # -------------------------------
  # README sheet
  # -------------------------------
  has_real_peptide_info <- length(pep_count_numeric) > 0 || length(seq_cov_numeric) > 0
  
  readme_tbl <- tibble::tibble(
    Item = c(
      "What this file reports",
      "True peptide sequence coverage possible?",
      "Reason",
      "Input needed for true peptide sequence coverage",
      "Detection coverage definition",
      "Best_Available_Peptide_Count",
      "Best_Available_Sequence_Coverage_Pct",
      "Important note about imputation",
      "Highlight_Proteins sheet"
    ),
    Explanation = c(
      "Per-protein peptide/coverage metadata when present, plus raw protein detection coverage across samples and groups.",
      ifelse(
        has_real_peptide_info,
        "Yes, based on peptide-count/coverage columns detected in the input file.",
        "No, not from the provided protein-level PG.Quantity columns alone."
      ),
      ifelse(
        has_real_peptide_info,
        paste0(
          "Detected peptide/coverage columns: ",
          paste(clean_col_for_excel(c(names(pep_count_numeric), names(seq_cov_numeric))), collapse = "; ")
        ),
        "The visible input contains PG.Quantity sample columns and protein metadata, but no peptide sequences, peptide counts, protein length, or sequence coverage columns."
      ),
      "A peptide-level export with peptide sequences mapped to proteins, or a protein-level export containing peptide count / sequence coverage columns.",
      "For each protein, the percentage of raw samples where PG.Quantity was finite and > 0 before imputation.",
      "Maximum numeric value extracted from detected peptide-count-like columns, if any.",
      "Maximum numeric value extracted from detected sequence-coverage-like columns, converted to percent if exported as 0-1.",
      "This coverage block uses df0/raw PG.Quantity values before Perseus-style imputation, so imputed values do not artificially increase coverage.",
      "This sheet follows the same order as Proteins_to_highlight.xlsx. Proteins not found in the protein file are kept with Found_In_Protein_File = FALSE."
    )
  )
  
  # -------------------------------
  # Export workbook
  # -------------------------------
  wb_cov <- openxlsx::createWorkbook()
  
  add_ws_safe <- function(wb, sheet, data) {
    sheet <- make_sheet_name(sheet)
    openxlsx::addWorksheet(wb, sheet)
    openxlsx::writeData(wb, sheet, data)
  }
  
  add_ws_safe(wb_cov, "README", readme_tbl)
  add_ws_safe(wb_cov, "Protein_Coverage_Summary", coverage_summary)
  
  if (nrow(group_coverage_long) > 0) {
    add_ws_safe(wb_cov, "Group_Coverage_Long", group_coverage_long)
  }
  
  if (nrow(group_coverage_wide) > 0) {
    add_ws_safe(wb_cov, "Group_Coverage_Wide", group_coverage_wide)
  }
  
  if (nrow(highlight_coverage) > 0) {
    add_ws_safe(wb_cov, "Highlight_Proteins", highlight_coverage)
  }
  
  if (nrow(sample_detection_matrix) > 0) {
    add_ws_safe(wb_cov, "Sample_Detection_Matrix", sample_detection_matrix)
  }
  
  if (nrow(pep_meta) > 0) {
    
    pep_meta_export <- dplyr::bind_cols(
      protein_meta %>%
        dplyr::select(ProteinGroups, Gene, Description),
      pep_meta
    )
    
    add_ws_safe(wb_cov, "Detected_Peptide_Metadata", pep_meta_export)
  }
  
  coverage_out <- file.path(pep_dir, "Peptide_Protein_Coverage_By_Protein.xlsx")
  
  openxlsx::saveWorkbook(
    wb_cov,
    coverage_out,
    overwrite = TRUE
  )
  
  message("✅ Peptide/protein coverage workbook saved → ", coverage_out)
  
  # -------------------------------
  # Plot 1: histogram of coverage across all samples
  # -------------------------------
  if (
    nrow(coverage_summary) > 0 &&
    "Detection_Coverage_Pct_AllSamples" %in% names(coverage_summary) &&
    any(is.finite(coverage_summary$Detection_Coverage_Pct_AllSamples))
  ) {
    
    p_cov_hist <- ggplot2::ggplot(
      coverage_summary,
      ggplot2::aes(x = Detection_Coverage_Pct_AllSamples)
    ) +
      ggplot2::geom_histogram(
        bins = 30,
        fill = "grey60",
        color = "black"
      ) +
      ggplot2::theme_classic(base_size = 12) +
      ggplot2::labs(
        title = "Protein detection coverage across all samples",
        x = "Detection coverage across samples (%)",
        y = "Number of proteins"
      )
    
    ggplot2::ggsave(
      file.path(pep_dir, "Protein_Detection_Coverage_Histogram.jpeg"),
      p_cov_hist,
      width = 7,
      height = 5,
      dpi = 300
    )
  }
  
  # -------------------------------
  # Plot 2: number of detected proteins per group
  # -------------------------------
  if (nrow(group_coverage_long) > 0) {
    
    group_summary_plot <- group_coverage_long %>%
      dplyr::group_by(Group) %>%
      dplyr::summarise(
        Median_Coverage_Pct = median(Detection_Coverage_Pct_Group, na.rm = TRUE),
        N_Proteins_Detected = sum(Detected_In_Group, na.rm = TRUE),
        .groups = "drop"
      )
    
    p_group_cov <- ggplot2::ggplot(
      group_summary_plot,
      ggplot2::aes(x = Group, y = N_Proteins_Detected)
    ) +
      ggplot2::geom_col(fill = "grey55") +
      ggplot2::theme_classic(base_size = 12) +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)
      ) +
      ggplot2::labs(
        title = "Detected proteins per group",
        x = "Group",
        y = "Number of detected proteins"
      )
    
    ggplot2::ggsave(
      file.path(pep_dir, "Detected_Proteins_Per_Group.jpeg"),
      p_group_cov,
      width = 7,
      height = 5,
      dpi = 300
    )
    
    writexl::write_xlsx(
      list(Group_Detection_Summary = group_summary_plot),
      file.path(pep_dir, "Group_Detection_Summary.xlsx")
    )
  }
  
  message("📌 Peptide/protein coverage analysis finished.")