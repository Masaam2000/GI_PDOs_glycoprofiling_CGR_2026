# ==============================================================================
# Integrated N-Glycan MS1/MS2 Classification and Validation Pipeline
# ==============================================================================
# Merged version: integrates the updated MS2 fragment-classification script
# (v33 lewis-size/sialyl-parent/alpha-gal rules) and the final sample-specific
# ratio-remake script (v3; ratios kept as decimals 0-1).
#
# Main additions relative to the older combined script:
#   - Stage 3 now uses exact glycan/isomer MS2 fragment matching.
#   - H4N2-2AB is the decisive hybrid-like support for N > 2 glycans.
#   - Potential alpha-galactosylation is a post-classification flag, not a
#     replacement for complex/hybrid/high-mannose class.
#   - Lewis-like calls use the new size gates and parent-sialylation rule.
#   - Stage 4 recalculates all ratios using sample-specific MS2 classes and
#     adds alpha-galactosylation ratios.
#

suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(openxlsx)
})

# ==============================================================================
# Configuration
# ==============================================================================

input_folder <- "."
output_folder_main <- "N_Glycan_Output"
ms2_transition_folder <- file.path(output_folder_main, "MS2_Transition_List")

# Skyline-derived input files
ms1_input_file      <- file.path(input_folder, "Matrigel and Fetuin (Skyline Report).csv")
ms1_ms2_match_file  <- file.path(input_folder, "Match MS1 and MS2.csv")
ms2_input_file      <- file.path(input_folder, "MS2 report.csv")

# Files produced by this workflow
ms1_ordered_output_xlsx <- file.path(
  output_folder_main, "N_Glycan_Ordered_RT_IDOTP_bySampleType.xlsx"
)
ms1_classification_output_xlsx <- file.path(
  output_folder_main, "N_Glycan_Classifications_and_Ratios.xlsx"
)
ms2_transition_list_output <- file.path(
  ms2_transition_folder,
  "Skyline_SMALL_MOLECULE_MS2_ONLY_TL_with_Molecules2_RT_isomers_plus_H3N4_2AB.tsv"
)
ms2_rt_target_output <- file.path(
  ms2_transition_folder, "Molecules2_RT_isomer_targets_used.tsv"
)
ms2_transition_report_output <- file.path(
  ms2_transition_folder, "Skyline_SMALL_MOLECULE_MS2_ONLY_report.tsv"
)
ms2_classification_output_xlsx <- file.path(
  output_folder_main, "N_Glycan_MS2_Classification_Check_v33_lewis_size_sialyl_parent_fixed.xlsx"
)
validated_output_xlsx <- file.path(
  output_folder_main, "N_Glycan_Classifications_and_Ratios_MS2_checked_sample_specific.xlsx"
)

# Stages to run
run_stage_1_ms1_classification <- TRUE
run_stage_2_transition_list    <- TRUE
run_stage_3_ms2_classification <- TRUE
run_stage_4_final_validation   <- TRUE

dir.create(output_folder_main, recursive = TRUE, showWarnings = FALSE)
dir.create(ms2_transition_folder, recursive = TRUE, showWarnings = FALSE)


# ==============================================================================
# STAGE 1 — MS1 N-glycan processing, composition-based classification and ratios
# ==============================================================================

if (run_stage_1_ms1_classification) {
  if (!file.exists(ms1_input_file)) {
    stop("STAGE 1 input file not found: ", ms1_input_file)
  }
  local({
    ############################################################
    # 1. Settings
    ############################################################

    input_file <- ms1_input_file
    output_folder <- output_folder_main

    ordered_output_xlsx <- ms1_ordered_output_xlsx

    classification_output_xlsx <- ms1_classification_output_xlsx

    matrigel_pattern <- regex("matrigel", ignore_case = TRUE)

    dir.create(output_folder, showWarnings = FALSE, recursive = TRUE)

    ############################################################
    # 2. Helper functions
    ############################################################

    clean_text <- function(x) {
      x <- as.character(x)
      x <- str_trim(x)
      x[x == "" | x == "NA" | x == "#N/A" | x == "NaN"] <- NA_character_
      x
    }

    safe_sheet_name <- function(x) {
      x <- str_replace_all(x, "[\\\\/\\?\\*\\[\\]:]", "_")
      x <- str_replace_all(x, "\\s+", "_")
      str_sub(x, 1, 31)
    }

    parse_number_flexible <- function(x) {
      x <- clean_text(x)
      out <- rep(NA_real_, length(x))
  
      for (i in seq_along(x)) {
        val <- x[i]
        if (is.na(val)) next
    
        val <- str_replace_all(val, "\\s", "")
    
        # Skyline RT can be exported as 21,64+/-0,17.
        # For numeric RT, keep the first value.
        val <- str_replace(val, "\\+/-.*$", "")
        val <- str_replace(val, "±.*$", "")
    
        has_comma <- str_detect(val, ",")
        has_dot <- str_detect(val, "\\.")
    
        if (has_comma && has_dot) {
          last_comma <- max(str_locate_all(val, ",")[[1]][, 1])
          last_dot <- max(str_locate_all(val, "\\.")[[1]][, 1])
      
          if (last_comma > last_dot) {
            val <- str_replace_all(val, "\\.", "")
            val <- str_replace(val, ",", ".")
          } else {
            val <- str_replace_all(val, ",", "")
          }
        } else if (has_comma && !has_dot) {
          val <- str_replace(val, ",", ".")
        }
    
        out[i] <- suppressWarnings(as.numeric(val))
      }
  
      out
    }

    max_or_na <- function(x) {
      x <- x[is.finite(x) & !is.na(x)]
      if (length(x) == 0) return(NA_real_)
      max(x)
    }

    mean_or_na <- function(x) {
      x <- x[is.finite(x) & !is.na(x)]
      if (length(x) == 0) return(NA_real_)
      mean(x)
    }

    median_or_na <- function(x) {
      x <- x[is.finite(x) & !is.na(x)]
      if (length(x) == 0) return(NA_real_)
      median(x)
    }

    sd_or_na <- function(x) {
      x <- x[is.finite(x) & !is.na(x)]
      if (length(x) <= 1) return(NA_real_)
      sd(x)
    }

    collapse_unique <- function(x) {
      x <- clean_text(x)
      x <- x[!is.na(x)]
      x <- unique(x)
      if (length(x) == 0) return(NA_character_)
      paste(x, collapse = "; ")
    }

    get_count <- function(x, token) {
      x <- clean_text(x)
      pattern <- paste0(token, "(\\d+)")
      val <- str_match(x, pattern)[, 2]
      val <- suppressWarnings(as.numeric(val))
      val[is.na(val)] <- 0
      val
    }

    remove_isomer_suffix <- function(x) {
      # H5N4F1Am2_a -> H5N4F1Am2
      # Does not alter names without an isomer suffix.
      str_replace(x, "_[A-Za-z0-9]+$", "")
    }

    classify_nglycan_type <- function(H, N) {
      case_when(
        N == 2 & H >= 4 & H <= 10 ~ "Oligomannose / High mannose",
        N == 2 & H >= 1 & H <= 3  ~ "Paucimannose",
        (H - N) >= 2              ~ "Hybrid-like",
        (H - N) <= 1              ~ "Complex-like",
        TRUE                      ~ "Other / unclassified"
      )
    }

    classify_sialylation_type <- function(Am, E, S = 0) {
      case_when(
        (Am + E + S) == 0 ~ "None",
        Am > 0 & E > 0   ~ "Both alpha2,3 and alpha2,6",
        Am > 0 & E == 0  ~ "alpha2,3 / Am",
        Am == 0 & E > 0  ~ "alpha2,6 / E",
        S > 0            ~ "Sialylated unspecified",
        TRUE             ~ "None"
      )
    }

    classify_sialylation_level <- function(total_sialic_acid) {
      case_when(
        total_sialic_acid == 0 ~ "None",
        total_sialic_acid == 1 ~ "Mono-sialylated",
        total_sialic_acid == 2 ~ "Di-sialylated",
        total_sialic_acid >= 3 ~ "Poly-sialylated",
        TRUE                  ~ "None"
      )
    }

    classify_fucosylation_level <- function(F) {
      case_when(
        F == 0 ~ "None",
        F == 1 ~ "Mono-fucosylated",
        F == 2 ~ "Di-fucosylated",
        F >= 3 ~ "Poly-fucosylated",
        TRUE   ~ "None"
      )
    }

    add_nglycan_annotations <- function(df) {
      df %>%
        mutate(
          Row_Order = row_number(),
          Glycan = clean_text(Peptide),
          Glycan_Composition = remove_isomer_suffix(Glycan),
          H = get_count(Glycan, "H"),
          N = get_count(Glycan, "N"),
          F = get_count(Glycan, "F"),
          Am = get_count(Glycan, "Am"),
          E = get_count(Glycan, "E"),
          S = get_count(Glycan, "S"),
          Total_Sialic_Acid = Am + E + S,
          N_Glycan_Class = classify_nglycan_type(H, N),
          Sialylation_Overall = if_else(Total_Sialic_Acid > 0, "Sialylated", "Non-sialylated"),
          Sialylation_Type = classify_sialylation_type(Am, E, S),
          Sialylation_Level = classify_sialylation_level(Total_Sialic_Acid),
          Fucosylation_Overall = if_else(F > 0, "Fucosylated", "Non-fucosylated"),
          Fucosylation_Level = classify_fucosylation_level(F),
          Biosynthetic_Flag = case_when(
            N_Glycan_Class %in% c("Oligomannose / High mannose", "Paucimannose") &
              (F > 1 | Total_Sialic_Acid > 0) ~
              "Check: terminally modified HM/PM-like composition",
            TRUE ~ "OK"
          )
        )
    }

    sample_group <- function(sample) {
      case_when(
        str_detect(sample, regex("matrigel", ignore_case = TRUE)) ~ "Matrigel",
        str_detect(sample, regex("fetuin", ignore_case = TRUE)) ~ "Fetuin",
        str_detect(sample, regex("control", ignore_case = TRUE)) ~ "Control",
        TRUE ~ sample
      )
    }

    sample_replicate <- function(sample) {
      rep <- str_match(sample, regex("_R(\\d+)", ignore_case = TRUE))[, 2]
      if_else(is.na(rep), NA_character_, paste0("R", rep))
    }

    calculate_ratio_long <- function(long_df, value_col = "Normalized_Area") {
      long_df %>%
        group_by(Sample) %>%
        mutate(
          Total_Signal = sum(.data[[value_col]], na.rm = TRUE),
          Ratio = if_else(Total_Signal > 0, .data[[value_col]] / Total_Signal, NA_real_)
        ) %>%
        ungroup()
    }

    wide_from_long <- function(long_df, value_col) {
      long_df %>%
        select(
          Glycan,
          Glycan_Composition,
          H, N, F, Am, E, S,
          Total_Sialic_Acid,
          N_Glycan_Class,
          Sialylation_Overall,
          Sialylation_Type,
          Sialylation_Level,
          Fucosylation_Overall,
          Fucosylation_Level,
          Biosynthetic_Flag,
          Sample,
          all_of(value_col)
        ) %>%
        pivot_wider(names_from = Sample, values_from = all_of(value_col)) %>%
        arrange(N_Glycan_Class, Glycan)
    }

    summarise_class_ratios <- function(ratio_long_df, class_col) {
      ratio_long_df %>%
        mutate(Class = .data[[class_col]]) %>%
        group_by(Class, Sample) %>%
        summarise(Ratio = sum(Ratio, na.rm = TRUE), .groups = "drop") %>%
        pivot_wider(names_from = Sample, values_from = Ratio) %>%
        arrange(Class)
    }

    mean_sd_by_group <- function(ratio_long_df, grouping_col) {
      ratio_long_df %>%
        mutate(Group = sample_group(Sample)) %>%
        group_by(.data[[grouping_col]], Group) %>%
        summarise(
          Mean_Ratio = mean_or_na(Ratio),
          SD_Ratio = sd_or_na(Ratio),
          N_Replicates = sum(!is.na(Ratio)),
          .groups = "drop"
        ) %>%
        rename(Feature = all_of(grouping_col)) %>%
        arrange(Group, desc(Mean_Ratio))
    }

    write_clean_sheet <- function(wb, sheet_name, df) {
      sheet_name <- safe_sheet_name(sheet_name)
      addWorksheet(wb, sheet_name)
      writeData(wb, sheet = sheet_name, x = df, startRow = 1, startCol = 1)
  
      header_style <- createStyle(
        textDecoration = "bold",
        fgFill = "#D9EAF7",
        border = "Bottom",
        halign = "center",
        valign = "center",
        wrapText = TRUE
      )
  
      number_style <- createStyle(numFmt = "0.0000", valign = "center")
      body_style <- createStyle(valign = "center")
  
      addStyle(
        wb,
        sheet = sheet_name,
        style = header_style,
        rows = 1,
        cols = 1:ncol(df),
        gridExpand = TRUE
      )
  
      if (nrow(df) > 0) {
        addStyle(
          wb,
          sheet = sheet_name,
          style = body_style,
          rows = 2:(nrow(df) + 1),
          cols = 1:ncol(df),
          gridExpand = TRUE
        )
    
        numeric_cols <- which(map_lgl(df, is.numeric))
        if (length(numeric_cols) > 0) {
          addStyle(
            wb,
            sheet = sheet_name,
            style = number_style,
            rows = 2:(nrow(df) + 1),
            cols = numeric_cols,
            gridExpand = TRUE
          )
        }
      }
  
      freezePane(wb, sheet = sheet_name, firstActiveRow = 2, firstActiveCol = 2)
      addFilter(wb, sheet = sheet_name, rows = 1, cols = 1:ncol(df))
      setColWidths(wb, sheet = sheet_name, cols = 1:ncol(df), widths = "auto")
  
      wide_cols <- which(names(df) %in% c(
        "Peptide",
        "Glycan",
        "Glycan_Composition",
        "Precursor_Charges",
        "Peptide_Notes"
      ))
  
      if (length(wide_cols) > 0) {
        setColWidths(wb, sheet = sheet_name, cols = wide_cols, widths = 24)
      }
    }

    ############################################################
    # 3. Read Skyline CSV
    ############################################################

    raw <- readr::read_delim(
      input_file,
      delim = ";",
      col_types = cols(.default = col_character()),
      na = c("", "NA", "#N/A", "NaN"),
      show_col_types = FALSE,
      progress = FALSE
    )

    required_cols <- c(
      "Peptide",
      "Peptide Note",
      "Precursor Mz",
      "Precursor Charge",
      "Best Retention Time"
    )

    missing_required <- setdiff(required_cols, names(raw))

    if (length(missing_required) > 0) {
      stop("Missing required columns: ", paste(missing_required, collapse = ", "))
    }

    raw <- raw %>%
      filter(!is.na(Peptide), str_trim(Peptide) != "") %>%
      add_nglycan_annotations() %>%
      mutate(
        Peptide_Note = clean_text(`Peptide Note`),
        Precursor_Mz = parse_number_flexible(`Precursor Mz`),
        Precursor_Charge = parse_number_flexible(`Precursor Charge`),
        Best_Retention_Time_Raw = clean_text(`Best Retention Time`),
        Best_Retention_Time = parse_number_flexible(`Best Retention Time`)
      )

    ############################################################
    # 4. Detect samples and sample types from Skyline column names
    ############################################################

    metric_suffixes <- c(
      "Isotope Dot Product",
      "Average Mass Error PPM",
      "Total Area MS1",
      "Normalized Area"
    )

    sample_names <- names(raw) %>%
      str_subset(paste0(" (", paste(metric_suffixes, collapse = "|"), ")$")) %>%
      str_remove(paste0(" (", paste(metric_suffixes, collapse = "|"), ")$")) %>%
      unique()

    if (length(sample_names) == 0) {
      stop("No sample-specific Skyline metric columns were detected.")
    }

    sample_info <- tibble(
      Sample = sample_names,
      Group = sample_group(sample_names),
      Replicate = sample_replicate(sample_names)
    ) %>%
      arrange(Group, Sample)

    ############################################################
    # 5. Make long table with all precursor-charge rows
    ############################################################

    long_all_precursors <- map_dfr(sample_names, function(sample) {
      tibble(
        Row_Order = raw$Row_Order,
        Glycan = raw$Glycan,
        Glycan_Composition = raw$Glycan_Composition,
        Peptide_Note = raw$Peptide_Note,
        H = raw$H,
        N = raw$N,
        F = raw$F,
        Am = raw$Am,
        E = raw$E,
        S = raw$S,
        Total_Sialic_Acid = raw$Total_Sialic_Acid,
        N_Glycan_Class = raw$N_Glycan_Class,
        Sialylation_Overall = raw$Sialylation_Overall,
        Sialylation_Type = raw$Sialylation_Type,
        Sialylation_Level = raw$Sialylation_Level,
        Fucosylation_Overall = raw$Fucosylation_Overall,
        Fucosylation_Level = raw$Fucosylation_Level,
        Biosynthetic_Flag = raw$Biosynthetic_Flag,
        Precursor_Mz = raw$Precursor_Mz,
        Precursor_Charge = raw$Precursor_Charge,
        Best_Retention_Time_Raw = raw$Best_Retention_Time_Raw,
        Best_Retention_Time = raw$Best_Retention_Time,
        Sample = sample,
        Group = sample_group(sample),
        Replicate = sample_replicate(sample),
        Isotope_Dot_Product = parse_number_flexible(raw[[paste0(sample, " Isotope Dot Product")]]),
        Average_Mass_Error_PPM = parse_number_flexible(raw[[paste0(sample, " Average Mass Error PPM")]]),
        Total_Area_MS1 = parse_number_flexible(raw[[paste0(sample, " Total Area MS1")]]),
        Normalized_Area = parse_number_flexible(raw[[paste0(sample, " Normalized Area")]])
      )
    }) %>%
      arrange(Row_Order, Sample)

    ############################################################
    # 6. Select ONE precursor charge per glycan/sample
    ############################################################

    selected_precursor_long <- long_all_precursors %>%
      group_by(Glycan, Sample) %>%
      arrange(
        desc(replace_na(Normalized_Area, -Inf)),
        desc(replace_na(Isotope_Dot_Product, -Inf)),
        abs(replace_na(Average_Mass_Error_PPM, Inf)),
        Row_Order,
        .by_group = TRUE
      ) %>%
      slice(1) %>%
      ungroup()

    ############################################################
    # 7. Ordered RT / IDOTP workbook split by sample type
    #    Columns grouped by metric, not by sample.
    ############################################################

    ordered_wb <- createWorkbook()

    for (current_group in c("Control", "Fetuin", "Matrigel")) {
  
      current_samples <- sample_info %>%
        filter(Group == current_group) %>%
        pull(Sample)
  
      if (length(current_samples) == 0) next
  
      group_selected <- selected_precursor_long %>%
        filter(Sample %in% current_samples)
  
      base_df <- long_all_precursors %>%
        filter(Group == current_group) %>%
        group_by(
          Glycan,
          Glycan_Composition,
          H, N, F, Am, E, S,
          Total_Sialic_Acid,
          N_Glycan_Class,
          Sialylation_Overall,
          Sialylation_Type,
          Sialylation_Level,
          Fucosylation_Overall,
          Fucosylation_Level,
          Biosynthetic_Flag
        ) %>%
        summarise(
          Skyline_Row_Order = min(Row_Order, na.rm = TRUE),
          Peptide_Notes = collapse_unique(Peptide_Note),
          Precursor_Charges = collapse_unique(as.character(Precursor_Charge)),
          Precursor_Mz_Values = collapse_unique(as.character(Precursor_Mz)),
          .groups = "drop"
        ) %>%
        arrange(Skyline_Row_Order)
  
      rt_wide <- group_selected %>%
        select(Glycan, Sample, Best_Retention_Time) %>%
        pivot_wider(
          names_from = Sample,
          values_from = Best_Retention_Time,
          names_glue = "{Sample}_Best_Retention_Time"
        )
  
      idotp_wide <- group_selected %>%
        select(Glycan, Sample, Isotope_Dot_Product) %>%
        pivot_wider(
          names_from = Sample,
          values_from = Isotope_Dot_Product,
          names_glue = "{Sample}_IDOTP"
        )
  
      mass_error_wide <- group_selected %>%
        select(Glycan, Sample, Average_Mass_Error_PPM) %>%
        pivot_wider(
          names_from = Sample,
          values_from = Average_Mass_Error_PPM,
          names_glue = "{Sample}_Average_Mass_Error_PPM"
        )
  
      total_area_wide <- group_selected %>%
        select(Glycan, Sample, Total_Area_MS1) %>%
        pivot_wider(
          names_from = Sample,
          values_from = Total_Area_MS1,
          names_glue = "{Sample}_Total_Area_MS1"
        )
  
      normalized_area_wide <- group_selected %>%
        select(Glycan, Sample, Normalized_Area) %>%
        pivot_wider(
          names_from = Sample,
          values_from = Normalized_Area,
          names_glue = "{Sample}_Normalized_Area"
        )
  
      selected_charge_wide <- group_selected %>%
        select(Glycan, Sample, Precursor_Charge) %>%
        pivot_wider(
          names_from = Sample,
          values_from = Precursor_Charge,
          names_glue = "{Sample}_Selected_Precursor_Charge"
        )
  
      selected_mz_wide <- group_selected %>%
        select(Glycan, Sample, Precursor_Mz) %>%
        pivot_wider(
          names_from = Sample,
          values_from = Precursor_Mz,
          names_glue = "{Sample}_Selected_Precursor_Mz"
        )
  
      ordered_df <- base_df %>%
        left_join(rt_wide, by = "Glycan") %>%
        left_join(idotp_wide, by = "Glycan") %>%
        left_join(mass_error_wide, by = "Glycan") %>%
        left_join(total_area_wide, by = "Glycan") %>%
        left_join(normalized_area_wide, by = "Glycan") %>%
        left_join(selected_charge_wide, by = "Glycan") %>%
        left_join(selected_mz_wide, by = "Glycan") %>%
        arrange(Skyline_Row_Order) %>%
        select(-Skyline_Row_Order)
  
      write_clean_sheet(ordered_wb, current_group, ordered_df)
    }

    saveWorkbook(ordered_wb, ordered_output_xlsx, overwrite = TRUE)

    ############################################################
    # 8. Remove flagged HM/PM-like terminally modified glycans
    #    from classification and ratio outputs
    ############################################################

    selected_precursor_for_ratios <- selected_precursor_long %>%
      filter(Biosynthetic_Flag == "OK")

    excluded_flagged_glycans <- selected_precursor_long %>%
      filter(Biosynthetic_Flag != "OK") %>%
      distinct(
        Glycan,
        Glycan_Composition,
        H, N, F, Am, E, S,
        Total_Sialic_Acid,
        N_Glycan_Class,
        Sialylation_Type,
        Fucosylation_Level,
        Biosynthetic_Flag
      ) %>%
      arrange(N_Glycan_Class, Glycan)

    ############################################################
    # 9. Ratio calculations from selected precursor only
    #    after removing flagged glycans
    ############################################################

    ratio_long <- calculate_ratio_long(
      selected_precursor_for_ratios,
      value_col = "Normalized_Area"
    )

    ############################################################
    # 10. Wide intensity and ratio sheets
    ############################################################

    intensities_all <- wide_from_long(
      selected_precursor_for_ratios,
      "Normalized_Area"
    )

    ratios_all <- wide_from_long(
      ratio_long,
      "Ratio"
    )

    ############################################################
    # 11. Top 20 most abundant N-glycans using Matrigel as reference
    #     after removing flagged glycans
    ############################################################

    matrigel_top20 <- selected_precursor_for_ratios %>%
      filter(str_detect(Sample, matrigel_pattern)) %>%
      group_by(
        Glycan,
        Glycan_Composition,
        N_Glycan_Class,
        Sialylation_Type,
        Sialylation_Level,
        Fucosylation_Level
      ) %>%
      summarise(
        Mean_Matrigel_Normalized_Area = mean_or_na(Normalized_Area),
        SD_Matrigel_Normalized_Area = sd_or_na(Normalized_Area),
        N_Matrigel_Replicates = sum(!is.na(Normalized_Area)),
        .groups = "drop"
      ) %>%
      arrange(desc(Mean_Matrigel_Normalized_Area)) %>%
      slice_head(n = 20) %>%
      mutate(Matrigel_Rank = row_number()) %>%
      select(Matrigel_Rank, everything())

    ratios_top20_matrigel <- ratios_all %>%
      filter(Glycan %in% matrigel_top20$Glycan) %>%
      mutate(Matrigel_Rank = match(Glycan, matrigel_top20$Glycan)) %>%
      arrange(Matrigel_Rank) %>%
      select(Matrigel_Rank, everything())

    ############################################################
    # 12. Classification ratio sheets
    ############################################################

    nglycan_class_ratios <- summarise_class_ratios(ratio_long, "N_Glycan_Class")
    sialylation_overall_ratios <- summarise_class_ratios(ratio_long, "Sialylation_Overall")
    sialylation_type_ratios <- summarise_class_ratios(ratio_long, "Sialylation_Type")
    sialylation_level_ratios <- summarise_class_ratios(ratio_long, "Sialylation_Level")
    fucosylation_overall_ratios <- summarise_class_ratios(ratio_long, "Fucosylation_Overall")
    fucosylation_level_ratios <- summarise_class_ratios(ratio_long, "Fucosylation_Level")

    glycan_mean_sd_by_group <- ratio_long %>%
      group_by(
        Glycan,
        Glycan_Composition,
        N_Glycan_Class,
        Sialylation_Type,
        Sialylation_Level,
        Fucosylation_Level,
        Group
      ) %>%
      summarise(
        Mean_Ratio = mean_or_na(Ratio),
        SD_Ratio = sd_or_na(Ratio),
        N_Replicates = sum(!is.na(Ratio)),
        .groups = "drop"
      ) %>%
      arrange(Group, desc(Mean_Ratio))

    class_mean_sd_by_group <- bind_rows(
      mean_sd_by_group(ratio_long, "N_Glycan_Class") %>% mutate(Category = "N_Glycan_Class"),
      mean_sd_by_group(ratio_long, "Sialylation_Overall") %>% mutate(Category = "Sialylation_Overall"),
      mean_sd_by_group(ratio_long, "Sialylation_Type") %>% mutate(Category = "Sialylation_Type"),
      mean_sd_by_group(ratio_long, "Sialylation_Level") %>% mutate(Category = "Sialylation_Level"),
      mean_sd_by_group(ratio_long, "Fucosylation_Overall") %>% mutate(Category = "Fucosylation_Overall"),
      mean_sd_by_group(ratio_long, "Fucosylation_Level") %>% mutate(Category = "Fucosylation_Level")
    ) %>%
      select(Category, Feature, Group, Mean_Ratio, SD_Ratio, N_Replicates) %>%
      arrange(Category, Group, desc(Mean_Ratio))

    ############################################################
    # 13. Write classification workbook
    ############################################################

    readme <- tibble(
      Item = c(
        "Input file",
        "Ordered QC workbook",
        "Classification/ratio workbook",
        "Value used for ratios",
        "Precursor-charge handling",
        "Selected precursor rule",
        "Flagged HM/PM-like glycans",
        "Top 20 reference",
        "N-glycan class rules",
        "Sialylation type rules",
        "Sialylation level rules",
        "Fucosylation rules"
      ),
      Description = c(
        input_file,
        basename(ordered_output_xlsx),
        basename(classification_output_xlsx),
        "Skyline Normalized Area only.",
        "For classifications and ratios, only one precursor charge is used per glycan/sample. Precursor charges are not summed.",
        "Selected precursor per glycan/sample is chosen by highest Normalized Area, then highest IDOTP, then lowest absolute mass error, then original Skyline order.",
        "Glycans flagged as terminally modified high-mannose/paucimannose-like compositions are excluded from all classification and ratio calculations, but retained in the ordered QC workbook.",
        "Top 20 glycans are selected by mean Matrigel Normalized Area across Matrigel replicates after flagged glycans are removed.",
        "Oligomannose/high-mannose: N = 2 and H = 4–10; paucimannose: N = 2 and H = 1–3; hybrid-like: H - N >= 2; complex-like: H - N <= 1. Hybrid-like and complex-like are composition-based labels, not definitive structural assignments.",
        "Am is treated as alpha2,3-associated; E is treated as alpha2,6-associated; glycans with both Am and E are classified as Both; no Am/E/S is None.",
        "Total sialic acid count = Am + E + S; levels are None, Mono-, Di-, or Poly-sialylated.",
        "F > 0 is fucosylated; levels are None, Mono-, Di-, or Poly-fucosylated."
      )
    )

    classification_wb <- createWorkbook()
    write_clean_sheet(classification_wb, "README", readme)
    write_clean_sheet(classification_wb, "Excluded_Flagged_Glycans", excluded_flagged_glycans)
    write_clean_sheet(classification_wb, "Intensities_All", intensities_all)
    write_clean_sheet(classification_wb, "Ratios_All", ratios_all)
    write_clean_sheet(classification_wb, "Ratios_Top20_Matrigel", ratios_top20_matrigel)
    write_clean_sheet(classification_wb, "Matrigel_Top20_List", matrigel_top20)
    write_clean_sheet(classification_wb, "N_Glycan_Class_Ratios", nglycan_class_ratios)
    write_clean_sheet(classification_wb, "Sialylation_Overall_Ratios", sialylation_overall_ratios)
    write_clean_sheet(classification_wb, "Sialylation_Type_Ratios", sialylation_type_ratios)
    write_clean_sheet(classification_wb, "Sialylation_Level_Ratios", sialylation_level_ratios)
    write_clean_sheet(classification_wb, "Fucosylation_Overall_Ratios", fucosylation_overall_ratios)
    write_clean_sheet(classification_wb, "Fucosylation_Level_Ratios", fucosylation_level_ratios)
    write_clean_sheet(classification_wb, "Glycan_Mean_SD_By_Group", glycan_mean_sd_by_group)
    write_clean_sheet(classification_wb, "Class_Mean_SD_By_Group", class_mean_sd_by_group)

    saveWorkbook(classification_wb, classification_output_xlsx, overwrite = TRUE)

    ############################################################
    # 14. Finish
    ############################################################

    message("Done.")
    message("Created: ", ordered_output_xlsx)
    message("Created: ", classification_output_xlsx)
    message("Flagged glycans excluded from classification/ratio workbook: ", nrow(excluded_flagged_glycans))
  })
}

# ==============================================================================
# STAGE 2 — Build Skyline small-molecule MS2 transition list
# ==============================================================================

if (run_stage_2_transition_list) {
  if (!file.exists(ms1_ms2_match_file)) {
    stop("STAGE 2 input file not found: ", ms1_ms2_match_file)
  }
  local({
    # ---------------- USER SETTINGS ----------------

    input_file <- ms1_ms2_match_file

    out_transition_list <- ms2_transition_list_output
    out_rt_table        <- ms2_rt_target_output
    out_report          <- ms2_transition_report_output

    molecules1_name <- "molecules1"   # MS2 fragment donor
    molecules2_name <- "molecules2"   # RT/isomer/filter donor

    output_molecule_list_name <- "MS2_fragments_with_Molecules2_RT_isomers"

    # RT extraction window in minutes
    explicit_rt_window <- 0.8

    # Remove repeated fragment rows from molecules1
    remove_old_rt_duplicates <- TRUE

    # Tolerance to identify precursor-like rows where Product m/z ~= Precursor m/z
    precursor_product_tol <- 0.01

    # ------------------------------------------------
    # Extra diagnostic fragment to add to every target
    # ------------------------------------------------

    add_H3N4_2AB_fragment <- TRUE

    extra_fragment_name   <- "H3N4-2AB"

    # IMPORTANT:
    # This value follows the same neutral-mass style as your exported Skyline TL.
    # If your Skyline document expects protonated m/z instead, use 1438.57037.
    extra_fragment_mz     <- 1437.56310

    extra_fragment_charge <- 1

    # ------------------------------------------------


    # ---------------- HELPER FUNCTIONS ----------------

    strip_isomer_suffix <- function(x) {
      # H4N2_a -> H4N2
      # H4N2_b -> H4N2
      str_replace(as.character(x), "_[A-Za-z]+$", "")
    }

    parse_skyline_number <- function(x) {
      # Handles decimal comma and strings like 1031,4038[M+H]
      x <- as.character(x)
      x <- str_replace(x, ",", ".")
      parse_number(x, locale = locale(decimal_mark = "."))
    }

    format_dot_decimal <- function(x, digits = 6) {
      x <- as.numeric(x)
      out <- format(round(x, digits), trim = TRUE, scientific = FALSE)
      out <- str_replace(out, "\\.?0+$", "")
      out
    }

    extract_adduct <- function(x) {
      # Extract [M+H], [M+2H], [M+3H], etc.
      x <- as.character(x)
      adduct <- str_extract(x, "\\[[^\\]]+\\]")
      ifelse(is.na(adduct), x, adduct)
    }

    clean_fragment_name <- function(x) {
      x <- as.character(x)
      x <- str_replace_all(x, "\\s+", "_")
      x
    }

    # ------------------------------------------------


    # ---------------- READ INPUT ----------------

    df <- read_delim(
      input_file,
      delim = ";",
      col_types = cols(.default = col_character()),
      trim_ws = TRUE,
      show_col_types = FALSE
    )

    required_cols <- c(
      "Peptide",
      "Transition",
      "Precursor Charge",
      "Protein Name",
      "Peptide Retention Time",
      "Precursor",
      "Precursor Mz",
      "Product Mz"
    )

    missing_cols <- setdiff(required_cols, names(df))

    if (length(missing_cols) > 0) {
      stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
    }

    # ------------------------------------------------


    # ---------------- SPLIT MOLECULES1 AND MOLECULES2 ----------------

    molecules1 <- df %>%
      filter(tolower(`Protein Name`) == tolower(molecules1_name)) %>%
      mutate(
        BasePeptide = strip_isomer_suffix(Peptide),
        PrecursorMz_numeric = parse_skyline_number(`Precursor Mz`),
        FragmentMz_numeric  = parse_skyline_number(`Product Mz`),
        RT_numeric          = parse_skyline_number(`Peptide Retention Time`),
        PrecursorAdduct     = extract_adduct(Precursor),
        PrecursorCharge_numeric = as.integer(`Precursor Charge`)
      )

    molecules2 <- df %>%
      filter(tolower(`Protein Name`) == tolower(molecules2_name)) %>%
      mutate(
        BasePeptide = strip_isomer_suffix(Peptide),
        RT_numeric = parse_skyline_number(`Peptide Retention Time`)
      )

    if (nrow(molecules1) == 0) {
      stop("No rows found for ", molecules1_name)
    }

    if (nrow(molecules2) == 0) {
      stop("No rows found for ", molecules2_name)
    }

    # ------------------------------------------------


    # ---------------- MAKE MOLECULES2 RT/ISOMER TARGET TABLE ----------------

    rt_targets <- molecules2 %>%
      filter(!is.na(RT_numeric)) %>%
      group_by(Peptide, BasePeptide) %>%
      summarise(
        Explicit_RT = median(RT_numeric, na.rm = TRUE),
        Mean_RT     = mean(RT_numeric, na.rm = TRUE),
        Min_RT      = min(RT_numeric, na.rm = TRUE),
        Max_RT      = max(RT_numeric, na.rm = TRUE),
        N_RT_values = n(),
        .groups = "drop"
      ) %>%
      arrange(BasePeptide, Explicit_RT) %>%
      mutate(TargetOrder = row_number())

    # ------------------------------------------------


    # ---------------- PREPARE MOLECULES1 MS2 FRAGMENT DONOR ----------------
    # Critical part:
    #   remove precursor/MS1 rows.
    #
    # Rows like:
    #   Transition = precursor[M+H]
    #   Product m/z = Precursor m/z
    #
    # are NOT MS2 fragments.

    molecules1_fragments <- molecules1 %>%
      filter(BasePeptide %in% rt_targets$BasePeptide) %>%
      filter(
        !is.na(PrecursorMz_numeric),
        !is.na(FragmentMz_numeric),
        !is.na(PrecursorCharge_numeric)
      ) %>%
      mutate(
        IsPrecursorTransition =
          str_detect(tolower(Transition), "^precursor") |
          abs(FragmentMz_numeric - PrecursorMz_numeric) <= precursor_product_tol
      ) %>%
      filter(!IsPrecursorTransition)

    if (remove_old_rt_duplicates) {
      molecules1_fragments <- molecules1_fragments %>%
        distinct(
          BasePeptide,
          Transition,
          PrecursorCharge_numeric,
          PrecursorAdduct,
          PrecursorMz_numeric,
          FragmentMz_numeric,
          .keep_all = TRUE
        )
    }

    molecules1_fragments <- molecules1_fragments %>%
      mutate(FragmentOrder = row_number())

    if (nrow(molecules1_fragments) == 0) {
      stop("After removing precursor/MS1 rows, no MS2 fragments remained.")
    }

    # ------------------------------------------------


    # ---------------- CLONE MS2 FRAGMENTS INTO MOLECULES2 ISOMERS ----------------

    combined <- rt_targets %>%
      select(
        TargetPeptide = Peptide,
        BasePeptide,
        Explicit_RT,
        TargetOrder
      ) %>%
      left_join(molecules1_fragments, by = "BasePeptide") %>%
      filter(
        !is.na(PrecursorMz_numeric),
        !is.na(FragmentMz_numeric),
        !is.na(Explicit_RT)
      ) %>%
      arrange(TargetOrder, FragmentOrder)

    # ------------------------------------------------


    # ---------------- BUILD SKYLINE SMALL-MOLECULE MS2 TRANSITION LIST ----------------
    # Use Fragment Name / Fragment m/z, not Product Name / Product m/z.
    # This makes Skyline treat them as fragment ion transitions.

    skyline_tl_base <- combined %>%
      transmute(
        `Molecule List Name` = output_molecule_list_name,
    
        # Keeps _a/_b/_c/_d from molecules2
        `Molecule Name` = TargetPeptide,
    
        # This is the precursor selected for MS2
        `Precursor Name` = paste0(TargetPeptide, "_", PrecursorAdduct),
        `Precursor m/z` = format_dot_decimal(PrecursorMz_numeric, digits = 6),
        `Precursor Charge` = PrecursorCharge_numeric,
    
        # Existing MS2 fragment ions from molecules1
        `Fragment Name` = clean_fragment_name(Transition),
        `Fragment m/z` = format_dot_decimal(FragmentMz_numeric, digits = 6),
        `Fragment Charge` = 1,
    
        # RT from molecules2
        `Explicit Retention Time` = format_dot_decimal(Explicit_RT, digits = 4),
        `Explicit Retention Time Window` = format_dot_decimal(explicit_rt_window, digits = 2),
    
        `Note` = paste0("MS2 fragment copied from molecules1 base target ", BasePeptide)
      )

    # ------------------------------------------------
    # Add H3N4-2AB diagnostic fragment to every molecule/isomer
    # ------------------------------------------------

    if (add_H3N4_2AB_fragment) {
  
      extra_H3N4_2AB_rows <- combined %>%
        distinct(
          TargetPeptide,
          BasePeptide,
          Explicit_RT,
          PrecursorAdduct,
          PrecursorMz_numeric,
          PrecursorCharge_numeric
        ) %>%
        transmute(
          `Molecule List Name` = output_molecule_list_name,
      
          # Keeps _a/_b/_c/_d from molecules2
          `Molecule Name` = TargetPeptide,
      
          # Same precursor as the other fragments for that molecule/isomer
          `Precursor Name` = paste0(TargetPeptide, "_", PrecursorAdduct),
          `Precursor m/z` = format_dot_decimal(PrecursorMz_numeric, digits = 6),
          `Precursor Charge` = PrecursorCharge_numeric,
      
          # Added diagnostic fragment
          `Fragment Name` = extra_fragment_name,
          `Fragment m/z` = format_dot_decimal(extra_fragment_mz, digits = 6),
          `Fragment Charge` = extra_fragment_charge,
      
          # Same RT from molecules2
          `Explicit Retention Time` = format_dot_decimal(Explicit_RT, digits = 4),
          `Explicit Retention Time Window` = format_dot_decimal(explicit_rt_window, digits = 2),
      
          `Note` = paste0(
            "Added fixed diagnostic fragment ",
            extra_fragment_name,
            " to base target ",
            BasePeptide
          )
        )
  
      skyline_tl <- bind_rows(
        skyline_tl_base,
        extra_H3N4_2AB_rows
      ) %>%
        distinct()
  
    } else {
  
      skyline_tl <- skyline_tl_base %>%
        distinct()
    }

    # ------------------------------------------------


    # ---------------- SAFETY CHECKS ----------------

    bad_rows <- skyline_tl %>%
      filter(
        is.na(`Precursor m/z`) |
          is.na(`Fragment m/z`) |
          `Precursor m/z` == "" |
          `Fragment m/z` == "" |
          `Precursor m/z` == "NA" |
          `Fragment m/z` == "NA"
      )

    if (nrow(bad_rows) > 0) {
      stop("There are bad m/z rows. Check bad_rows object.")
    }

    # Check if any precursor-like transitions survived
    precursor_like_left <- skyline_tl %>%
      mutate(
        prec_mz = as.numeric(`Precursor m/z`),
        frag_mz = as.numeric(`Fragment m/z`)
      ) %>%
      filter(abs(prec_mz - frag_mz) <= precursor_product_tol)

    if (nrow(precursor_like_left) > 0) {
      warning("Some precursor-like transitions remain. Check precursor_like_left object.")
    }

    # Check that H3N4-2AB was added
    n_added_H3N4_2AB <- skyline_tl %>%
      filter(`Fragment Name` == extra_fragment_name) %>%
      nrow()

    message("Example molecule names in output:")
    print(head(unique(skyline_tl$`Molecule Name`), 40))

    message("Example fragment names in output:")
    print(head(unique(skyline_tl$`Fragment Name`), 40))

    message("Number of added H3N4-2AB transitions:")
    print(n_added_H3N4_2AB)

    # ------------------------------------------------


    # ---------------- EXPORT RT TABLE AND REPORT ----------------

    rt_targets_export <- rt_targets %>%
      mutate(
        Explicit_RT_display = format_dot_decimal(Explicit_RT, digits = 4),
        Mean_RT_display     = format_dot_decimal(Mean_RT, digits = 4),
        Min_RT_display      = format_dot_decimal(Min_RT, digits = 4),
        Max_RT_display      = format_dot_decimal(Max_RT, digits = 4)
      )

    missing_molecules1_bases <- setdiff(
      unique(rt_targets$BasePeptide),
      unique(molecules1$BasePeptide)
    )

    report <- tibble::tibble(
      Metric = c(
        "Input rows total",
        "Molecules1/MS2 raw rows",
        "Molecules1/MS2 fragment rows after removing precursor/MS1 rows",
        "Molecules2/RT raw rows",
        "Molecules2 corrected isomer targets",
        "Molecules2 base compositions",
        "Output Skyline MS2 transition-list rows",
        "Molecules2 base compositions missing from molecules1",
        "Number of molecule names with _a/_b/_c/_d suffix",
        "Number of added H3N4-2AB transitions"
      ),
      Value = c(
        nrow(df),
        nrow(molecules1),
        nrow(molecules1_fragments),
        nrow(molecules2),
        n_distinct(rt_targets$Peptide),
        n_distinct(rt_targets$BasePeptide),
        nrow(skyline_tl),
        length(missing_molecules1_bases),
        sum(str_detect(unique(skyline_tl$`Molecule Name`), "_[A-Za-z]$")),
        n_added_H3N4_2AB
      )
    )

    write_tsv(skyline_tl, out_transition_list, na = "")
    write_tsv(rt_targets_export, out_rt_table, na = "")
    write_tsv(report, out_report, na = "")

    print(report)

    message("Done.")
    message("Import ONLY this file into Skyline:")
    message(out_transition_list)

    if (length(missing_molecules1_bases) > 0) {
      warning(
        "Some molecules2 base compositions were not found in molecules1: ",
        paste(missing_molecules1_bases, collapse = ", ")
      )
    }
  })
}

# ==============================================================================
# STAGE 3 — Diagnostic-fragment-supported MS2 classification check
# ==============================================================================

if (run_stage_3_ms2_classification) {
  if (!file.exists(ms2_input_file)) {
    stop("STAGE 3 input file not found: ", ms2_input_file)
  }
  if (!file.exists(ms1_ordered_output_xlsx)) {
    stop("STAGE 3 requires the ordered MS1 workbook produced in Stage 1: ", ms1_ordered_output_xlsx)
  }

  local({
    ############################################################
    # 1. Settings
    ############################################################

    ms2_file <- ms2_input_file
    ordered_file <- ms1_ordered_output_xlsx
    output_folder <- output_folder_main
    output_file <- ms2_classification_output_xlsx

    dir.create(output_folder, showWarnings = FALSE, recursive = TRUE)

    sheets_to_analyze <- c("Control", "Fetuin", "Matrigel")

    min_positive_replicates <- 1  # kept for compatibility; any non-zero Area is fragment presence

############################################################
# 2. Helper functions
############################################################

clean_text <- function(x) {
  x <- as.character(x)
  x <- str_trim(x)
  x[x == "" | x == "NA" | x == "#N/A" | x == "NaN" | x == "NULL"] <- NA_character_
  x
}

safe_sheet_name <- function(x) {
  x <- str_replace_all(x, "[\\\\/\\?\\*\\[\\]:]", "_")
  x <- str_replace_all(x, "\\s+", "_")
  str_sub(x, 1, 31)
}

parse_number_flexible <- function(x) {
  x <- clean_text(x)
  out <- rep(NA_real_, length(x))
  
  for (i in seq_along(x)) {
    val <- x[i]
    if (is.na(val)) next
    
    val <- str_replace_all(val, "\\s", "")
    
    has_comma <- str_detect(val, ",")
    has_dot <- str_detect(val, "\\.")
    
    if (has_comma && has_dot) {
      last_comma <- max(str_locate_all(val, ",")[[1]][, 1])
      last_dot <- max(str_locate_all(val, "\\.")[[1]][, 1])
      
      if (last_comma > last_dot) {
        val <- str_replace_all(val, "\\.", "")
        val <- str_replace(val, ",", ".")
      } else {
        val <- str_replace_all(val, ",", "")
      }
    } else if (has_comma && !has_dot) {
      val <- str_replace(val, ",", ".")
    }
    
    out[i] <- suppressWarnings(as.numeric(val))
  }
  
  out
}

extract_glycan_match_key <- function(x) {
  # Robust Skyline/ordered-table matching key.
  # Keeps the glycan composition and optional letter isomer suffix,
  # but removes precursor/adduct/RT/mass suffixes such as:
  #   H6N4_[M1.00775+2]      -> H6N4
  #   H6N4Am1_a_[M1.00775+2] -> H6N4Am1_a
  #   H3N2_1031,4038+        -> H3N2
  x <- clean_text(x)
  out <- str_match(
    x,
    "^((?:(?:Am|H|N|F|E|S)\\d+)+(?:_[A-Za-z][A-Za-z0-9]*)?)"
  )[, 2]
  out[is.na(out)] <- x[is.na(out)]
  clean_text(out)
}

remove_precursor_adduct_suffix <- function(x) {
  extract_glycan_match_key(x)
}

remove_isomer_suffix <- function(x) {
  x <- extract_glycan_match_key(x)
  str_replace(clean_text(x), "_[A-Za-z][A-Za-z0-9]*$", "")
}

glycan_match_key <- function(x) {
  extract_glycan_match_key(x)
}

get_count <- function(x, token) {
  x <- clean_text(x)
  pattern <- paste0(token, "(\\d+)")
  val <- str_match(x, pattern)[, 2]
  val <- suppressWarnings(as.numeric(val))
  val[is.na(val)] <- 0
  val
}

format_fragment_list <- function(x) {
  x <- sort(unique(clean_text(x)))
  x <- x[!is.na(x)]
  if (length(x) == 0) return("none")
  paste(x, collapse = "; ")
}

standardize_initial_class <- function(x) {
  x <- clean_text(x)
  x_low <- str_to_lower(x)
  
  case_when(
    is.na(x_low) ~ NA_character_,
    str_detect(x_low, "high|oligomannose|oligomannosidic") ~ "High-mannose",
    str_detect(x_low, "pauci") ~ "High-mannose",
    str_detect(x_low, "complex") ~ "Complex-like",
    str_detect(x_low, "hybrid") ~ "Hybrid-like",
    TRUE ~ x
  )
}

sample_group <- function(x) {
  x <- clean_text(x)
  
  case_when(
    str_detect(x, regex("control", ignore_case = TRUE)) ~ "Control",
    str_detect(x, regex("fetuin", ignore_case = TRUE)) ~ "Fetuin",
    str_detect(x, regex("matrigel", ignore_case = TRUE)) ~ "Matrigel",
    TRUE ~ NA_character_
  )
}

replicate_number <- function(x) {
  x <- clean_text(x)
  
  rep <- str_match(x, regex("R\\s*([0-9]+)", ignore_case = TRUE))[, 2]
  rep_simple <- if_else(str_detect(x, "^[0-9]+$"), x, NA_character_)
  
  rep_final <- case_when(
    !is.na(rep) ~ rep,
    !is.na(rep_simple) ~ rep_simple,
    TRUE ~ NA_character_
  )
  
  if_else(is.na(rep_final), NA_character_, paste0("R", rep_final))
}

has_any <- function(detected, query) {
  detected <- clean_text(detected)
  query <- clean_text(query)
  any(query %in% detected)
}

get_detected <- function(detected, query) {
  detected <- clean_text(detected)
  query <- clean_text(query)
  intersect(query, detected)
}

hybrid_min_hex <- function(N) {
  ifelse(N >= 3, 5 + floor((N - 2) / 2), Inf)
}

can_be_hybrid_by_composition <- function(H, N) {
  N >= 3 && H >= hybrid_min_hex(N)
}

is_alpha_gal_watchlist_composition <- function(H, N) {
  # Watchlist only; this does NOT create an alpha-gal flag by itself.
  # H7N4 is intentionally excluded.
  (H == 6 && N == 4) ||
    (H == 7 && N == 5) ||
    (H == 8 && N == 5)
}

can_be_alpha_gal_by_parent_size <- function(H, N) {
  H >= 5 && N >= 3
}

hybrid_min_text <- function(H, N) {
  paste0(
    "H=", H,
    ", N=", N,
    ", minimum H required for hybrid-like at this N is ",
    hybrid_min_hex(N)
  )
}

is_invalid_sialylated_hm_pm <- function(composition) {
  composition <- clean_text(composition)
  
  H <- get_count(composition, "H")
  N <- get_count(composition, "N")
  Am <- get_count(composition, "Am")
  E <- get_count(composition, "E")
  S <- get_count(composition, "S")
  
  invalid_sialylated_hm_pm <- N == 2 && H >= 1 && H <= 10 && (Am + E + S) > 0
  invalid_h3_high_n <- H == 3 && N > 4
  
  invalid_sialylated_hm_pm || invalid_h3_high_n
}

invalid_reason <- function(composition) {
  composition <- clean_text(composition)
  
  H <- get_count(composition, "H")
  N <- get_count(composition, "N")
  Am <- get_count(composition, "Am")
  E <- get_count(composition, "E")
  S <- get_count(composition, "S")
  
  if (H == 3 && N > 4) {
    return(paste0("Deleted: H=3 and N=", N, " (>4)."))
  }
  
  if (N == 2 && H >= 1 && H <= 10 && (Am + E + S) > 0) {
    return(
      paste0(
        "Deleted: N=2 and H1-10 high-mannose/paucimannose-like composition contains Am/E/S ",
        "(Am=", Am, ", E=", E, ", S=", S, ")."
      )
    )
  }
  
  NA_character_
}

is_potential_alpha_galactosylated <- function(
    composition,
    ms2_class,
    detected_fragments
) {
  composition <- clean_text(composition)
  ms2_class <- clean_text(ms2_class)
  detected_fragments <- clean_text(detected_fragments)
  detected_fragments <- detected_fragments[!is.na(detected_fragments)]
  
  H <- get_count(composition, "H")
  N <- get_count(composition, "N")
  
  has_ab_h4n2 <- has_any(detected_fragments, hybrid_h4n2_diagnostic_fragments)
  has_alpha_gal_indicator <- has_any(detected_fragments, alpha_gal_indicator_fragments)
  parent_size_ok <- can_be_alpha_gal_by_parent_size(H, N)
  
  ms2_class == "Complex-like" &&
    parent_size_ok &&
    !has_ab_h4n2 &&
    has_alpha_gal_indicator
}

alpha_gal_flag_reason <- function(
    composition,
    ms2_class,
    detected_fragments
) {
  composition <- clean_text(composition)
  ms2_class <- clean_text(ms2_class)
  detected_fragments <- clean_text(detected_fragments)
  detected_fragments <- detected_fragments[!is.na(detected_fragments)]
  
  H <- get_count(composition, "H")
  N <- get_count(composition, "N")
  
  has_ab_h4n2 <- has_any(detected_fragments, hybrid_h4n2_diagnostic_fragments)
  detected_alpha_gal_indicators <- get_detected(detected_fragments, alpha_gal_indicator_fragments)
  has_alpha_gal_indicator <- length(detected_alpha_gal_indicators) > 0
  watchlist_composition <- is_alpha_gal_watchlist_composition(H, N)
  parent_size_ok <- can_be_alpha_gal_by_parent_size(H, N)
  
  if (ms2_class == "Complex-like" && parent_size_ok && !has_ab_h4n2 && has_alpha_gal_indicator) {
    return(
      paste0(
        "Alpha-gal flag: no H4N2-2AB; indicator=",
        format_fragment_list(detected_alpha_gal_indicators),
        "; watchlist=", if_else(watchlist_composition, "yes", "no"), "."
      )
    )
  }
  
  if (ms2_class == "Complex-like" && !parent_size_ok && has_alpha_gal_indicator) {
    return(
      paste0(
        "No alpha-gal flag: parent too small (H=", H, ", N=", N,
        "; minimum H5N3), although indicator=",
        format_fragment_list(detected_alpha_gal_indicators), "."
      )
    )
  }
  
  NA_character_
}

############################################################
# 3. Diagnostic fragment groups
#    These MUST match exactly how fragments appear in the input.
############################################################

hm_arm_fragments <- c(
  "H4N2",
  "H5N2",
  "H6N2",
  "H4N2-2AB",
  "H5N2-2AB",
  "H6N2-2AB"
)

hybrid_h4n2_diagnostic_fragments <- c(
  "H4N2-2AB"
)

alpha_gal_indicator_fragments <- c(
  "H2",
  "H3N1"
)

# These fragments can change the base N-glycan type to Complex-like only
# when detected in at least 2 positive replicates and H4N2-2AB is absent.
# If this 2-replicate rule is not met, H3N1/H4N1 do not alter the base type.
complex_2rep_override_fragments <- c(
  "H3N1",
  "H4N1"
)

paucimannose_fragments <- c(
  "N1",
  "N2",
  "N1-2AB",
  "N2-2AB",
  "H1N2",
  "H2N2",
  "H3N2",
  "H1N2-2AB",
  "H2N2-2AB",
  "H3N2-2AB",
  "N1F1",
  "N1F1-2AB",
  "H2N2F1",
  "H3N2F1",
  "H2N2F1-2AB",
  "H3N2F1-2AB"
)

antenna_n3_fragments <- c(
  "H1N3",
  "H2N3",
  "H3N3",
  "H4N3",
  "H1N3-2AB",
  "H2N3-2AB",
  "H3N3-2AB",
  "H4N3-2AB"
)

hybrid_complex_antenna_support_fragments <- c(
  "H2N3-2AB",
  "H3N3-2AB"
)

complex_diagnostic_fragments <- c(
  "H3N4-2AB"
)

core_fucose_fragments <- c(
  "N1F1-2AB"
)

bisecting_fragments <- c(
  "H1N3-2AB"
)

lewis_fragments <- c(
  "H1N1F1",
  "H2N3F1-2AB"
)

sialylated_lewis_specific_fragments <- c(
  "H1N1Am1F1",
  "H1N1E1F1"
)

############################################################
# 4. MS2 classification logic
############################################################

classify_with_ms2_logic <- function(
    glycan,
    composition,
    initial_class,
    detected_fragments,
    complex_override_fragments_2rep = character(0)
) {
  
  glycan <- clean_text(glycan)
  composition <- clean_text(composition)
  
  if (is.na(composition)) {
    composition <- remove_isomer_suffix(glycan)
  }
  
  detected_fragments <- clean_text(detected_fragments)
  detected_fragments <- detected_fragments[!is.na(detected_fragments)]
  detected_fragments <- unique(detected_fragments)
  
  complex_override_fragments_2rep <- clean_text(complex_override_fragments_2rep)
  complex_override_fragments_2rep <- complex_override_fragments_2rep[!is.na(complex_override_fragments_2rep)]
  complex_override_fragments_2rep <- unique(complex_override_fragments_2rep)
  
  H <- get_count(composition, "H")
  N <- get_count(composition, "N")
  F <- get_count(composition, "F")
  Am <- get_count(composition, "Am")
  E <- get_count(composition, "E")
  S <- get_count(composition, "S")
  total_sialic <- Am + E + S
  
  initial_class_std <- standardize_initial_class(initial_class)
  
  has_hm_arm <- has_any(detected_fragments, hm_arm_fragments)
  has_h4n2_hybrid_diagnostic <- has_any(detected_fragments, hybrid_h4n2_diagnostic_fragments)
  has_hybrid_complex_antenna <- has_any(detected_fragments, hybrid_complex_antenna_support_fragments)
  has_complex_diagnostic <- has_any(detected_fragments, complex_diagnostic_fragments)
  has_bisecting <- has_any(detected_fragments, bisecting_fragments)
  
  detected_hm_arm <- get_detected(detected_fragments, hm_arm_fragments)
  detected_h4n2_hybrid_diagnostic <- get_detected(detected_fragments, hybrid_h4n2_diagnostic_fragments)
  detected_n3_antenna <- get_detected(detected_fragments, antenna_n3_fragments)
  detected_paucimannose <- get_detected(detected_fragments, paucimannose_fragments)
  detected_complex_diagnostic <- get_detected(detected_fragments, complex_diagnostic_fragments)
  detected_hybrid_complex_antenna <- get_detected(detected_fragments, hybrid_complex_antenna_support_fragments)
  complex_type_fragments <- c("H3N4-2AB", "H3N3-2AB", "H1N3-2AB")
  detected_complex_type_fragments <- get_detected(detected_fragments, complex_type_fragments)
  has_complex_type_fragment <- length(detected_complex_type_fragments) > 0
  detected_complex_override_fragments_2rep <- get_detected(complex_override_fragments_2rep, complex_2rep_override_fragments)
  has_complex_override_2rep <- length(detected_complex_override_fragments_2rep) > 0
  detected_alpha_gal_indicators <- get_detected(detected_fragments, alpha_gal_indicator_fragments)
  has_alpha_gal_indicator <- length(detected_alpha_gal_indicators) > 0
  alpha_gal_watchlist_composition <- is_alpha_gal_watchlist_composition(H, N)
  
  n_detected_fragments <- length(detected_fragments)
  composition_warning <- NA_character_
  confidence_score <- 40
  
  ##########################################################
  # Classification
  ##########################################################
  # N-glycan type is assigned only here. Motif flags below do not alter the base type.
  # Base type hierarchy:
  #   1) N=2, H1-10 -> High-mannose / oligomannose-like
  #   2) For N>2 with fragments: H4N2-2AB -> Hybrid-like
  #   3) For N>2 with fragments and no H4N2-2AB: H3N4-2AB, H3N3-2AB, or H1N3-2AB -> Complex-like
  #   4) For N>2 with no H4N2-2AB: H3N1 or H4N1 in at least 2 positive replicates -> Complex-like
  #   5) If no decisive type fragment is detected: original residue-count formula
  #      H-N >= 2 -> Hybrid-like; H-N <= 1 -> Complex-like
  
  if (N == 2 && H >= 1 && H <= 3) {
    
    ms2_class <- "High-mannose"
    confidence_score <- 90
    reason <- paste0(
      "H", H, "N", N,
      " has N=2 and H1-3; merged into High-mannose / oligomannose-like. "
    )
    
    if (length(detected_paucimannose) > 0) {
      confidence_score <- 95
      reason <- paste0(reason, "Detected H1-3N2/core fragments support this assignment. ")
    }
    
    if (F > 0) {
      composition_warning <- paste0(
        "Note: parent composition contains F=", F,
        " on an H1-3N2 high-mannose / oligomannose-like composition; manually check. "
      )
    }
    
  } else if (N == 2 && H >= 4 && H <= 10) {
    
    ms2_class <- "High-mannose"
    confidence_score <- 90
    reason <- paste0(
      "H", H, "N", N,
      " has N=2 and H4-10; classified as High-mannose / oligomannose-like by composition. "
    )
    
    if (length(detected_hm_arm) > 0) {
      confidence_score <- 95
      reason <- paste0(reason, "Detected high-mannose-arm fragments support this assignment. ")
    }
    
    if (F > 0) {
      composition_warning <- paste0(
        "Note: parent composition contains F=", F,
        " on a high-mannose-like composition; manually check. "
      )
    }
    
  } else if (N > 2) {
    
    if (n_detected_fragments == 0) {
      
      if ((H - N) >= 2) {
        ms2_class <- "Hybrid-like"
        confidence_score <- 60
        reason <- "No fragments detected; original residue-count formula used: N>2 and H-N>=2 -> Hybrid-like. "
      } else if ((H - N) <= 1) {
        ms2_class <- "Complex-like"
        confidence_score <- 60
        reason <- "No fragments detected; original residue-count formula used: N>2 and H-N<=1 -> Complex-like. "
      } else {
        ms2_class <- "Unclassified by MS2"
        confidence_score <- 40
        reason <- "No fragments detected and original residue-count formula is inconclusive. "
      }
      
    } else if (has_h4n2_hybrid_diagnostic) {
      
      ms2_class <- "Hybrid-like"
      confidence_score <- 98
      reason <- "H4N2-2AB detected; for N>2 this automatically supports Hybrid-like classification. "
      
    } else if (has_complex_type_fragment) {
      
      ms2_class <- "Complex-like"
      confidence_score <- 95
      reason <- paste0(
        "No H4N2-2AB detected. Complex-type fragment(s) detected: ",
        format_fragment_list(detected_complex_type_fragments),
        "; classified as Complex-like. "
      )
      
    } else if (has_complex_override_2rep) {
      
      ms2_class <- "Complex-like"
      confidence_score <- 90
      reason <- paste0(
        "No H4N2-2AB detected. H3N1/H4N1 complex-support fragment(s) detected in at least 2 positive replicates: ",
        format_fragment_list(detected_complex_override_fragments_2rep),
        "; classified as Complex-like. "
      )
      
    } else if (has_hybrid_complex_antenna) {
      
      ms2_class <- "Complex-like"
      confidence_score <- 85
      reason <- paste0(
        "No H4N2-2AB detected. Antenna-support fragment(s) detected: ",
        format_fragment_list(detected_hybrid_complex_antenna),
        "; classified as Complex-like. "
      )
      
    } else {
      
      if ((H - N) >= 2) {
        ms2_class <- "Hybrid-like"
        confidence_score <- 60
        reason <- paste0(
          "Fragments were detected, but none were decisive for hybrid/complex type. ",
          "Original residue-count formula used: N>2 and H-N>=2 -> Hybrid-like. "
        )
      } else if ((H - N) <= 1) {
        ms2_class <- "Complex-like"
        confidence_score <- 60
        reason <- paste0(
          "Fragments were detected, but none were decisive for hybrid/complex type. ",
          "Original residue-count formula used: N>2 and H-N<=1 -> Complex-like. "
        )
      } else {
        ms2_class <- "Unclassified by MS2"
        confidence_score <- 40
        reason <- "Fragments were detected, but no decisive type fragment or residue-count rule matched. "
      }
    }
    
  } else {
    
    if ((H - N) >= 2) {
      ms2_class <- "Hybrid-like"
      confidence_score <- 60
      reason <- "Fallback residue-count rule: H-N>=2 -> Hybrid-like. "
    } else if ((H - N) <= 1) {
      ms2_class <- "Complex-like"
      confidence_score <- 60
      reason <- "Fallback residue-count rule: H-N<=1 -> Complex-like. "
    } else {
      ms2_class <- "Unclassified by MS2"
      confidence_score <- 40
      reason <- "No rule matched this composition. "
    }
  }
  
  # Alpha-gal is only a post-classification flag/review note. It never changes the base N-glycan type.
  if (ms2_class == "Complex-like" && can_be_alpha_gal_by_parent_size(H, N) &&
      !has_h4n2_hybrid_diagnostic && has_alpha_gal_indicator) {
    reason <- paste0(
      reason,
      "Alpha-gal review flag: unlabelled indicator fragment(s) ",
      format_fragment_list(detected_alpha_gal_indicators),
      " detected; parent size passes H>=5 and N>=3. "
    )
  }
  
  if (is.na(composition_warning)) {
    composition_warning <- ""
  }
  
  ##########################################################
  # Confidence adjustments
  ##########################################################
  
  if (n_detected_fragments == 0) {
    confidence_score <- min(confidence_score, 60)
  }
  
  if (!is.na(initial_class_std) && initial_class_std == ms2_class) {
    confidence_score <- min(confidence_score + 5, 100)
  }
  
  if (!is.na(initial_class_std) && initial_class_std != ms2_class && confidence_score < 95) {
    confidence_score <- max(confidence_score - 5, 0)
  }
  
  confidence_score <- round(confidence_score)
  confidence_score <- max(min(confidence_score, 100), 0)
  
  ##########################################################
  # Agreement
  ##########################################################
  
  if (is.na(initial_class_std)) {
    agreement <- "Initial classification missing"
  } else if (initial_class_std == ms2_class) {
    agreement <- "Yes"
  } else {
    agreement <- "No"
  }
  
  ##########################################################
  # Motif calls
  ##########################################################
  
  raw_core_fucose_fragment <- has_any(detected_fragments, core_fucose_fragments)
  core_fucose <- raw_core_fucose_fragment && F > 0
  
  core_fucose_warning <- if (raw_core_fucose_fragment && F == 0) {
    "N1F1-2AB was detected, but parent glycan has F=0, so core fucosylation was not called. "
  } else {
    ""
  }
  
  bisecting <- has_any(detected_fragments, bisecting_fragments)
  
  lewis_fragment_detected <- has_any(detected_fragments, lewis_fragments)
  lewis_h1n1f1_detected <- has_any(detected_fragments, "H1N1F1")
  lewis_h2n3f1_2ab_detected <- has_any(detected_fragments, "H2N3F1-2AB")
  detected_lewis_support_fragments <- get_detected(detected_fragments, lewis_fragments)
  lewis_support_detected <- length(detected_lewis_support_fragments) > 0
  
  # Lewis-like antenna fucosylation is parent-composition based, but with a minimum
  # parent-size gate depending on the final N-glycan type.
  #   Hybrid-like: at least H6N3
  #   Complex-like: at least H4N3
  # It is NOT called when the glycan has only one F and N1F1-2AB/core fucose is detected.
  lewis_size_ok <- case_when(
    ms2_class == "Hybrid-like" ~ H >= 6 && N >= 3,
    ms2_class == "Complex-like" ~ H >= 4 && N >= 3,
    TRUE ~ FALSE
  )
  
  lewis_final <- F > 0 && lewis_size_ok && !(F == 1 && core_fucose)
  
  lewis_evidence_text <- case_when(
    F == 0 ~
      "Lewis-like not called because parent has no F. ",
    !lewis_size_ok ~
      paste0(
        "Lewis-like not called because parent is too small for its N-glycan type (class=", ms2_class,
        "; parent H", H, "N", N,
        "; minimum is H6N3 for Hybrid-like and H4N3 for Complex-like). "
      ),
    F == 1 && core_fucose ~
      paste0(
        "Lewis-like not called because parent has one F and N1F1-2AB/core fucose is detected. Support fragment(s): ",
        format_fragment_list(detected_lewis_support_fragments), ". "
      ),
    lewis_final && lewis_h1n1f1_detected ~
      "Lewis-like called: parent has F>0, passes the size gate, and H1N1F1 is detected. ",
    lewis_final && F == 1 && !core_fucose ~
      paste0(
        "Lewis-like called: parent has one F, passes the size gate, and N1F1-2AB/core fucose is absent. Support fragment(s): ",
        format_fragment_list(detected_lewis_support_fragments), ". "
      ),
    lewis_final && F > 1 ~
      paste0(
        "Lewis-like called: parent has F>1 and passes the size gate, so antenna/Lewis fucose is allowed even if core fucose is also detected. Support fragment(s): ",
        format_fragment_list(detected_lewis_support_fragments), ". "
      ),
    TRUE ~
      "Lewis-like not called. "
  )
  
  # Sialyl-Lewis requires Lewis-like structures plus parent Am/E and/or direct
  # confirmatory sialyl-Lewis fragment(s). H1N1Am1F1/H1N1E1F1 confirm it when present,
  # but structures such as H4N3F1Am1 and H3N3F1E1Am1 are also called sialyl-Lewis
  # when Lewis-like is already called and the parent contains Am and/or E.
  sialylated_lewis_h1n1am1f1_detected <- has_any(detected_fragments, "H1N1Am1F1")
  sialylated_lewis_h1n1e1f1_detected <- has_any(detected_fragments, "H1N1E1F1")
  detected_sialylated_lewis_specific <- get_detected(
    detected_fragments,
    sialylated_lewis_specific_fragments
  )
  parent_has_Am_or_E <- (Am + E) > 0
  
  sialylated_lewis_final <- lewis_final && (parent_has_Am_or_E || length(detected_sialylated_lewis_specific) > 0)
  detected_sial_fragments <- detected_sialylated_lewis_specific
  
  potential_alpha_gal <- is_potential_alpha_galactosylated(
    composition,
    ms2_class,
    detected_fragments
  )
  alpha_gal_reason <- alpha_gal_flag_reason(
    composition,
    ms2_class,
    detected_fragments
  )
  if (is.na(alpha_gal_reason)) {
    alpha_gal_reason <- "No alpha-gal flag."
  }
  
  key_fragments <- c(
    detected_h4n2_hybrid_diagnostic,
    detected_complex_type_fragments,
    detected_complex_override_fragments_2rep,
    detected_alpha_gal_indicators,
    detected_hm_arm,
    detected_hybrid_complex_antenna
  )
  key_fragments <- sort(unique(clean_text(key_fragments)))
  key_fragments <- key_fragments[!is.na(key_fragments)]
  
  evidence <- paste0(
    "Initial=", if_else(is.na(initial_class_std), "missing", initial_class_std),
    "; MS2=", ms2_class,
    "; confidence=", confidence_score, "/100. ",
    "Hybrid H4N2-2AB=", if_else(has_h4n2_hybrid_diagnostic, "yes", "no"),
    "; alpha-gal indicators=", format_fragment_list(detected_alpha_gal_indicators),
    "; alpha-gal watchlist=", if_else(alpha_gal_watchlist_composition, "yes", "no"),
    "; alpha-gal flag=", if_else(potential_alpha_gal, "yes", "no"),
    ". ", alpha_gal_reason,
    " Key fragments=", format_fragment_list(key_fragments), "."
  )
  
  motif_evidence <- paste0(
    "Core fucose fragments: ",
    format_fragment_list(get_detected(detected_fragments, core_fucose_fragments)),
    ". Core fucose rule: N1F1-2AB only counts if parent glycan has F>0. ",
    core_fucose_warning,
    "Lewis-like support fragments (H1N1F1/H2N3F1-2AB): ",
    format_fragment_list(detected_lewis_support_fragments),
    ". H1N1F1 present: ",
    if_else(lewis_h1n1f1_detected, "Yes", "No"),
    "; H2N3F1-2AB present: ",
    if_else(lewis_h2n3f1_2ab_detected, "Yes", "No"),
    ". ",
    lewis_evidence_text,
    "Bisecting fragments: ",
    format_fragment_list(get_detected(detected_fragments, bisecting_fragments)),
    ". Sialylated Lewis/antenna fragments: ",
    format_fragment_list(detected_sial_fragments),
    ". Specific sialylated Lewis-support H1N1Am1F1/H1N1E1F1 fragments: ",
    format_fragment_list(detected_sialylated_lewis_specific),
    ". H1N1Am1F1 present: ",
    if_else(sialylated_lewis_h1n1am1f1_detected, "Yes", "No"),
    "; H1N1E1F1 present: ",
    if_else(sialylated_lewis_h1n1e1f1_detected, "Yes", "No"),
    ". Lewis size gate passed: ",
    if_else(lewis_size_ok, "Yes", "No"),
    ". Parent F count: ",
    F,
    ". Parent Am/E count: ",
    Am + E,
    ". Parent total sialic acid count: ",
    total_sialic,
    "."
  )
  
  tibble(
    MS2_Class_Agrees = agreement,
    MS2_Supported_Classification = ms2_class,
    Potential_Alpha_Galactosylation = if_else(potential_alpha_gal, "Yes", "No"),
    Alpha_Gal_Watchlist_Composition = if_else(alpha_gal_watchlist_composition, "Yes", "No"),
    Alpha_Gal_Indicator_Fragments = format_fragment_list(detected_alpha_gal_indicators),
    Complex_Override_Fragments_2Rep = format_fragment_list(detected_complex_override_fragments_2rep),
    Alpha_Gal_Flag_Reason = alpha_gal_reason,
    All_Detected_Fragments_After_Filter = format_fragment_list(detected_fragments),
    Confidence_Score = confidence_score,
    MS2_Evidence = evidence,
    Core_Fucosylation = if_else(core_fucose, "Yes", "No"),
    Bisecting_GlcNAc = if_else(bisecting, "Yes", "No"),
    Lewis_like_Antenna_Fucosylation = if_else(lewis_final, "Yes", "No"),
    Lewis_H1N1F1 = if_else(lewis_h1n1f1_detected, "Yes", "No"),
    Lewis_H2N3F1_2AB = if_else(lewis_h2n3f1_2ab_detected, "Yes", "No"),
    Lewis_Size_Gate_Passed = if_else(lewis_size_ok, "Yes", "No"),
    Sialylated_Lewis_like_Antenna = if_else(sialylated_lewis_final, "Yes", "No"),
    Sialylated_Lewis_H1N1Am1F1 = if_else(sialylated_lewis_h1n1am1f1_detected, "Yes", "No"),
    Sialylated_Lewis_H1N1E1F1 = if_else(sialylated_lewis_h1n1e1f1_detected, "Yes", "No"),
    Motif_Evidence = motif_evidence
  )
}

############################################################
# 5. Excel writing helper
############################################################

write_clean_sheet <- function(wb, sheet_name, df) {
  sheet_name <- safe_sheet_name(sheet_name)
  
  addWorksheet(wb, sheet_name)
  writeData(wb, sheet = sheet_name, x = df, startRow = 1, startCol = 1)
  
  header_style <- createStyle(
    textDecoration = "bold",
    fgFill = "#D9EAF7",
    border = "Bottom",
    halign = "center",
    valign = "center",
    wrapText = TRUE
  )
  
  body_style <- createStyle(
    valign = "top",
    wrapText = TRUE
  )
  
  addStyle(
    wb,
    sheet = sheet_name,
    style = header_style,
    rows = 1,
    cols = 1:ncol(df),
    gridExpand = TRUE
  )
  
  if (nrow(df) > 0) {
    addStyle(
      wb,
      sheet = sheet_name,
      style = body_style,
      rows = 2:(nrow(df) + 1),
      cols = 1:ncol(df),
      gridExpand = TRUE
    )
  }
  
  freezePane(
    wb,
    sheet = sheet_name,
    firstActiveRow = 2,
    firstActiveCol = 4
  )
  
  addFilter(
    wb,
    sheet = sheet_name,
    rows = 1,
    cols = 1:ncol(df)
  )
  
  setColWidths(
    wb,
    sheet = sheet_name,
    cols = 1:ncol(df),
    widths = "auto"
  )
  
  evidence_cols <- which(names(df) %in% c("MS2_Evidence", "Motif_Evidence"))
  
  if (length(evidence_cols) > 0) {
    setColWidths(
      wb,
      sheet = sheet_name,
      cols = evidence_cols,
      widths = 80
    )
  }
}

############################################################
# 6. Read MS2 report and call fragments present by any non-zero Area
############################################################

ms2_raw <- readr::read_delim(
  ms2_file,
  delim = ";",
  col_types = cols(.default = col_character()),
  na = c("", "NA", "#N/A", "NaN"),
  show_col_types = FALSE,
  progress = FALSE
)

required_ms2_cols <- c(
  "Peptide",
  "Replicate",
  "Fragment Ion",
  "Area"
)

missing_ms2_cols <- setdiff(required_ms2_cols, names(ms2_raw))

if (length(missing_ms2_cols) > 0) {
  stop(
    "Missing required columns in MS2 report: ",
    paste(missing_ms2_cols, collapse = ", ")
  )
}

ms2_prepared <- ms2_raw %>%
  mutate(
    Glycan = clean_text(Peptide),
    Glycan_Match_Key = glycan_match_key(Glycan),
    Glycan_Composition = remove_isomer_suffix(Glycan),
    Fragment_Ion = clean_text(`Fragment Ion`),
    Area_num = parse_number_flexible(Area),
    Replicate = clean_text(Replicate),
    Sample_Group_From_Replicate = sample_group(Replicate),
    Replicate_Number = replicate_number(Replicate)
  ) %>%
  filter(
    !is.na(Glycan),
    !is.na(Glycan_Match_Key),
    !is.na(Fragment_Ion),
    str_to_lower(Fragment_Ion) != "precursor",
    !is.na(Replicate_Number)
  )

has_sample_group_labels <- any(!is.na(ms2_prepared$Sample_Group_From_Replicate))

if (has_sample_group_labels) {
  ms2_prepared <- ms2_prepared %>%
    mutate(Sample_Group = Sample_Group_From_Replicate) %>%
    filter(Sample_Group %in% sheets_to_analyze)
} else {
  ms2_prepared <- ms2_prepared %>%
    crossing(Sample_Group = sheets_to_analyze)
}

ms2_detected <- ms2_prepared %>%
  group_by(
    Sample_Group,
    Glycan_Match_Key,
    Fragment_Ion
  ) %>%
  summarise(
    Example_Raw_Glycan_Names = paste(sort(unique(Glycan)), collapse = "; "),
    Positive_Replicates = paste(
      sort(unique(Replicate_Number[!is.na(Area_num) & is.finite(Area_num) & Area_num != 0])),
      collapse = "; "
    ),
    N_Positive_Replicates = n_distinct(
      Replicate_Number[!is.na(Area_num) & is.finite(Area_num) & Area_num != 0]
    ),
    Max_Area = ifelse(
      all(is.na(Area_num)),
      NA_real_,
      max(Area_num, na.rm = TRUE)
    ),
    .groups = "drop"
  ) %>%
  filter(N_Positive_Replicates >= 1)

ms2_by_full_glycan_group <- ms2_detected %>%
  group_by(Sample_Group, Glycan_Match_Key) %>%
  summarise(
    Detected_Fragments = list(sort(unique(Fragment_Ion))),
    MS2_Raw_Glycan_Names = paste(sort(unique(Example_Raw_Glycan_Names)), collapse = "; "),
    .groups = "drop"
  )

# H3N1/H4N1 can change the base type to Complex-like only if detected
# in at least 2 positive replicates for that exact glycan/isomer and sample group.
ms2_complex_override_detected_2rep <- ms2_detected %>%
  filter(Fragment_Ion %in% complex_2rep_override_fragments) %>%
  filter(N_Positive_Replicates >= 2)

ms2_complex_override_by_full_glycan_group <- ms2_complex_override_detected_2rep %>%
  group_by(Sample_Group, Glycan_Match_Key) %>%
  summarise(
    Complex_Override_Detected_Fragments_2Rep = list(sort(unique(Fragment_Ion))),
    Complex_Override_Replicates_2Rep = paste(
      paste0(Fragment_Ion, "=", Positive_Replicates),
      collapse = "; "
    ),
    .groups = "drop"
  )

# All MS2 fragments are now called present if Area is non-zero in at least one row of MS2 report.
# For alpha-gal, ONLY unlabelled H2 and H3N1 are used.
# 2AB-labelled ions (e.g. H2-2AB, H3N1-2AB) and H2N1 are not alpha-gal indicators here.
# The unlabelled H2/H3N1 ions can still be useful when detected in only one replicate,
# especially for matrigel alpha-gal review.
ms2_alpha_gal_detected_relaxed <- ms2_prepared %>%
  filter(Fragment_Ion %in% alpha_gal_indicator_fragments) %>%
  group_by(
    Sample_Group,
    Glycan_Match_Key,
    Fragment_Ion
  ) %>%
  summarise(
    Example_Raw_Glycan_Names = paste(sort(unique(Glycan)), collapse = "; "),
    Positive_Replicates = paste(
      sort(unique(Replicate_Number[!is.na(Area_num) & is.finite(Area_num) & Area_num != 0])),
      collapse = "; "
    ),
    N_Positive_Replicates = n_distinct(
      Replicate_Number[!is.na(Area_num) & is.finite(Area_num) & Area_num != 0]
    ),
    Max_Area = ifelse(
      all(is.na(Area_num)),
      NA_real_,
      max(Area_num, na.rm = TRUE)
    ),
    .groups = "drop"
  ) %>%
  filter(N_Positive_Replicates >= 1)

ms2_alpha_gal_by_full_glycan_group <- ms2_alpha_gal_detected_relaxed %>%
  group_by(Sample_Group, Glycan_Match_Key) %>%
  summarise(
    Alpha_Gal_Detected_Fragments_Relaxed = list(sort(unique(Fragment_Ion))),
    Alpha_Gal_Raw_Glycan_Names = paste(sort(unique(Example_Raw_Glycan_Names)), collapse = "; "),
    Alpha_Gal_Indicator_Replicates = paste(
      paste0(Fragment_Ion, "=", Positive_Replicates),
      collapse = "; "
    ),
    .groups = "drop"
  )

############################################################
# 7. Read ordered workbook and score each sheet
############################################################

available_sheets <- excel_sheets(ordered_file)

output_wb <- createWorkbook()

all_deleted_rows <- list()

for (sheet_name in sheets_to_analyze) {
  
  if (!sheet_name %in% available_sheets) {
    warning("Sheet not found in ordered workbook: ", sheet_name)
    next
  }
  
  ordered_sheet <- readxl::read_excel(
    path = ordered_file,
    sheet = sheet_name,
    col_types = "text"
  )
  
  if (ncol(ordered_sheet) < 2) {
    warning("Sheet has fewer than 2 columns and was skipped: ", sheet_name)
    next
  }
  
  first_two_cols <- names(ordered_sheet)[1:2]
  
  if ("N_Glycan_Class" %in% names(ordered_sheet)) {
    initial_class_col <- "N_Glycan_Class"
  } else {
    initial_class_col <- NA_character_
  }
  
  ordered_sheet_checked <- ordered_sheet %>%
    mutate(
      Sample_Group = sheet_name,
      Glycan_Key = clean_text(.data[[first_two_cols[1]]]),
      Glycan_Match_Key = glycan_match_key(Glycan_Key),
      Composition_Key = clean_text(.data[[first_two_cols[2]]]),
      Original_Classification = if (!is.na(initial_class_col)) {
        clean_text(.data[[initial_class_col]])
      } else {
        NA_character_
      },
      Delete_From_Output = map_lgl(Composition_Key, is_invalid_sialylated_hm_pm),
      Deletion_Reason = map_chr(Composition_Key, invalid_reason)
    )
  
  deleted_rows_initial <- ordered_sheet_checked %>%
    filter(Delete_From_Output) %>%
    select(
      Sample_Group,
      all_of(first_two_cols),
      Original_Classification,
      Deletion_Reason
    )
  
  all_deleted_rows[[paste0(sheet_name, "_invalid_sialylated_HM_PM")]] <- deleted_rows_initial
  
  ordered_sheet_valid <- ordered_sheet_checked %>%
    filter(!Delete_From_Output)
  
  sheet_for_scoring <- ordered_sheet_valid %>%
    left_join(
      ms2_by_full_glycan_group,
      by = c("Sample_Group", "Glycan_Match_Key")
    ) %>%
    left_join(
      ms2_alpha_gal_by_full_glycan_group,
      by = c("Sample_Group", "Glycan_Match_Key")
    ) %>%
    left_join(
      ms2_complex_override_by_full_glycan_group,
      by = c("Sample_Group", "Glycan_Match_Key")
    ) %>%
    mutate(
      Detected_Fragments_Final = map2(
        Detected_Fragments,
        Alpha_Gal_Detected_Fragments_Relaxed,
        function(full, alpha_relaxed) {
          full <- if (is.null(full) || length(full) == 0 || all(is.na(full))) {
            character(0)
          } else {
            full
          }
          alpha_relaxed <- if (is.null(alpha_relaxed) || length(alpha_relaxed) == 0 || all(is.na(alpha_relaxed))) {
            character(0)
          } else {
            alpha_relaxed
          }
          sort(unique(c(full, alpha_relaxed)))
        }
      ),
      Alpha_Gal_Indicator_Fragments_1Rep = map_chr(
        Alpha_Gal_Detected_Fragments_Relaxed,
        format_fragment_list
      ),
      Complex_Override_Fragments_2Rep_Text = map_chr(
        Complex_Override_Detected_Fragments_2Rep,
        format_fragment_list
      ),
      MS2_Raw_Glycan_Names_Combined = case_when(
        !is.na(MS2_Raw_Glycan_Names) & !is.na(Alpha_Gal_Raw_Glycan_Names) ~
          paste(MS2_Raw_Glycan_Names, Alpha_Gal_Raw_Glycan_Names, sep = "; "),
        !is.na(MS2_Raw_Glycan_Names) ~ MS2_Raw_Glycan_Names,
        !is.na(Alpha_Gal_Raw_Glycan_Names) ~ Alpha_Gal_Raw_Glycan_Names,
        TRUE ~ NA_character_
      )
    )
  
  scored_rows <- pmap_dfr(
    list(
      sheet_for_scoring$Glycan_Key,
      sheet_for_scoring$Composition_Key,
      sheet_for_scoring$Original_Classification,
      sheet_for_scoring$Detected_Fragments_Final,
      sheet_for_scoring$Complex_Override_Detected_Fragments_2Rep
    ),
    function(glycan, composition, initial_class, detected_fragments, complex_override_fragments_2rep) {
      classify_with_ms2_logic(
        glycan = glycan,
        composition = composition,
        initial_class = initial_class,
        detected_fragments = detected_fragments,
        complex_override_fragments_2rep = complex_override_fragments_2rep
      )
    }
  )
  
  output_sheet <- bind_cols(
    ordered_sheet_valid %>%
      select(all_of(first_two_cols)) %>%
      mutate(
        Original_Classification = sheet_for_scoring$Original_Classification,
        MS2_Match_Key = sheet_for_scoring$Glycan_Match_Key,
        MS2_Raw_Glycan_Names = sheet_for_scoring$MS2_Raw_Glycan_Names_Combined,
        Alpha_Gal_Indicator_Fragments_1Rep = sheet_for_scoring$Alpha_Gal_Indicator_Fragments_1Rep,
        Alpha_Gal_Indicator_Replicates_1Rep = sheet_for_scoring$Alpha_Gal_Indicator_Replicates,
        Complex_Override_Fragments_2Rep = sheet_for_scoring$Complex_Override_Fragments_2Rep_Text,
        Complex_Override_Replicates_2Rep = sheet_for_scoring$Complex_Override_Replicates_2Rep,
        .after = all_of(first_two_cols[2])
      ),
    scored_rows
  )
  
  write_clean_sheet(output_wb, sheet_name, output_sheet)
}

############################################################
# 8. Add rule/reference/debug sheets
############################################################

replicate_rule_text <- if (has_sample_group_labels) {
  "MS2 replicate names contain sample labels, so each sheet uses only matching sample-type rows."
} else {
  "MS2 replicate names do not contain Control/Fetuin/Matrigel labels. The same non-zero fragment set is therefore applied to all sheets."
}

rule_reference <- tibble(
  Rule = c(
    "Fragment presence",
    "Fragment matching",
    "Deletion: sialylated N2/H1-10",
    "Deletion: H3 with high HexNAc",
    "Base type: high-mannose / oligomannose",
    "Base type: hybrid",
    "Base type: complex",
    "Base type: complex H3N1/H4N1 2-replicate rule",
    "Base type: no decisive fragments",
    "Alpha-gal flag",
    "Alpha-gal indicators",
    "Alpha-gal watchlist",
    "Core fucosylation",
    "Lewis-like antenna fucosylation",
    "Sialylated Lewis-like antenna",
    "Detected fragments column"
  ),
  Logic = c(
    "A fragment is considered present when its MS2 report Area is non-zero in at least one row; no replicate threshold is applied for general fragment reporting. The only exception is the H3N1/H4N1 complex override, which requires at least 2 positive replicates.",
    "Fragments are matched to the exact glycan/isomer after removing Skyline precursor/adduct/mass suffixes; no composition-level fragment sharing is used.",
    "N=2, H1-10 glycans containing Am/E/S are removed from scored outputs and listed in Deleted_Invalid_Glycans.",
    "H=3 and N>4 glycans are removed from scored outputs and listed in Deleted_Invalid_Glycans.",
    "N=2 and H1-10 is classified as High-mannose / oligomannose-like; H1-3N2 species are merged into this class rather than reported separately as paucimannose.",
    "For N>2, detection of H4N2-2AB automatically supports Hybrid-like classification unless the glycan was already classified as high-mannose / oligomannose-like.",
    "For N>2 with no H4N2-2AB, detection of H3N4-2AB, H3N3-2AB, or H1N3-2AB supports Complex-like classification. H2N3-2AB/H3N3-2AB antenna evidence without H4N2-2AB also supports Complex-like rather than Hybrid-like.",
    "For N>2 with no H4N2-2AB, H3N1 or H4N1 changes the base type to Complex-like only when detected with non-zero Area in at least 2 positive replicates. If this 2-replicate rule is not met, H3N1/H4N1 do not alter the base type and the residue-count fallback can still classify the glycan as Hybrid-like.",
    "If no decisive type fragments are detected, the original residue-count formula is used: H-N>=2 -> Hybrid-like; H-N<=1 -> Complex-like.",
    "Potential alpha-galactosylation is only a post-classification flag and never changes the base N-glycan type. It is flagged for Complex-like glycans with parent at least H5N3, no H4N2-2AB, and unlabelled H2 or H3N1 detected. Hex/HexNAc imbalance alone is not alpha-gal evidence.",
    "Only unlabelled H2 and H3N1 are alpha-gal indicators; H2-2AB, H2N1, H2N1-2AB and H3N1-2AB are not used for alpha-gal calling.",
    "H6N4, H7N5 and H8N5 are watchlist compositions only; H7N4 is not on the watchlist. Watchlist status alone does not create an alpha-gal flag.",
    "Core fucosylation is called only when N1F1-2AB is detected and the parent glycan has F>0.",
    "Lewis-like antenna fucosylation is called for parent glycans with F>0 only if the parent passes a type-specific size gate: at least H6N3 for Hybrid-like and at least H4N3 for Complex-like. It is not called when the glycan has exactly one F and N1F1-2AB/core fucose is detected. H1N1F1 is strong direct support; H2N3F1-2AB is reported as additional support.",
    "Sialylated Lewis-like antenna is called when Lewis-like antenna fucosylation is present and the parent contains Am and/or E, or when H1N1Am1F1 and/or H1N1E1F1 is detected. H1N1Am1F1/H1N1E1F1 are confirmatory but not required when the Lewis-like parent already contains Am/E.",
    "All_Detected_Fragments_After_Filter reports all fragments detected for the exact glycan/isomer using the non-zero Area rule."
  )
)
write_clean_sheet(output_wb, "Rule_Reference", rule_reference)

deleted_invalid_glycans <- bind_rows(all_deleted_rows)

if (nrow(deleted_invalid_glycans) == 0) {
  deleted_invalid_glycans <- tibble(
    Message = "No invalid glycans were deleted."
  )
}

write_clean_sheet(output_wb, "Deleted_Invalid_Glycans", deleted_invalid_glycans)

ms2_fragment_summary <- ms2_detected %>%
  arrange(Sample_Group, Glycan_Match_Key, Fragment_Ion)

write_clean_sheet(output_wb, "MS2_Fragments_Used", ms2_fragment_summary)

ms2_alpha_gal_relaxed_summary <- ms2_alpha_gal_detected_relaxed %>%
  arrange(Sample_Group, Glycan_Match_Key, Fragment_Ion)

write_clean_sheet(output_wb, "AlphaGal_Indicators_1Rep", ms2_alpha_gal_relaxed_summary)

ms2_complex_override_summary <- ms2_complex_override_detected_2rep %>%
  arrange(Sample_Group, Glycan_Match_Key, Fragment_Ion)

write_clean_sheet(output_wb, "Complex_H3N1_H4N1_2Rep", ms2_complex_override_summary)

fragment_name_check <- ms2_prepared %>%
  distinct(Fragment_Ion) %>%
  arrange(Fragment_Ion)

write_clean_sheet(output_wb, "Fragment_Names_As_Used", fragment_name_check)

############################################################
# 9. Save output
############################################################

saveWorkbook(output_wb, output_file, overwrite = TRUE)

message("Done.")
message("Created: ", output_file)
message("Fragment names are used exactly as they appear in the MS2 input.")
message("Fragment presence rule: any non-zero Area in MS2 report.")
message("Fragment matching rule: exact glycan/isomer name after removing Skyline precursor/adduct suffixes; no composition-level fragment sharing.")
message("Invalid N=2 H1-10 glycans with Am/E/S were removed from scored outputs and listed in Deleted_Invalid_Glycans.")
message("Hybrid-like calls: N>2 with AB-H4N2 / H4N2-2AB is automatically Hybrid-like unless already HM/oligomannose/paucimannose-like.")
message("Complex override rule: if H4N2-2AB is absent, H3N1 or H4N1 must be present in at least 2 positive replicates to force Complex-like; otherwise residue-count fallback can still call Hybrid-like.")
message("Complex-like glycans are flagged as Potential alpha-galactosylation only when parent >= H5N3, H4N2-2AB is absent, and unlabelled H2/H3N1 is detected.")
  })
}

# ==============================================================================
# STAGE 4 — Update ratios using MS2-supported sample-specific classifications
# ==============================================================================

if (run_stage_4_final_validation) {
  if (!file.exists(ms2_classification_output_xlsx)) {
    message("STAGE 4 skipped: MS2 classification workbook not found at: ", ms2_classification_output_xlsx)
    message("Stage 4 will run after Stage 3 has generated the MS2 classification workbook.")
  } else if (!file.exists(ms1_classification_output_xlsx)) {
    stop("STAGE 4 requires the MS1 ratio workbook produced in Stage 1: ", ms1_classification_output_xlsx)
  } else {
    local({
      ############################################################
      # Settings
      ############################################################

      ratios_file <- ms1_classification_output_xlsx
      check_file  <- ms2_classification_output_xlsx
      output_file <- validated_output_xlsx

# ---------------------------------------------------------------
# Helper functions
# ---------------------------------------------------------------

clean_chr <- function(x) {
  x <- as.character(x)
  x <- str_trim(x)
  x[x == "" | x == "NA" | x == "NaN" | x == "NULL"] <- NA_character_
  x
}

clean_yes_no <- function(x) {
  x <- clean_chr(x)
  case_when(
    str_to_lower(x) %in% c("yes", "y", "true", "1") ~ "Yes",
    str_to_lower(x) %in% c("no", "n", "false", "0") ~ "No",
    is.na(x) ~ NA_character_,
    TRUE ~ x
  )
}

mode_non_na <- function(x) {
  x <- clean_chr(x)
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA_character_)
  tab <- sort(table(x), decreasing = TRUE)
  names(tab)[1]
}

replicate_columns <- function(df) {
  names(df)[str_detect(names(df), "_R[0-9]+$")]
}

sample_group_from_col <- function(x) {
  str_replace(x, "_R[0-9]+$", "") %>%
    str_to_lower()
}

parse_count <- function(glycan, token) {
  glycan <- as.character(glycan)
  pattern <- paste0(token, "([0-9]+)")
  out <- str_match(glycan, pattern)[, 2]
  out[is.na(out)] <- "0"
  as.integer(out)
}

parse_glycan_features <- function(glycan) {
  tibble(
    Glycan = glycan,
    H  = parse_count(glycan, "H"),
    N  = parse_count(glycan, "N"),
    F  = parse_count(glycan, "F"),
    Am = parse_count(glycan, "Am"),
    E  = parse_count(glycan, "E"),
    S  = parse_count(glycan, "S")
  ) %>%
    mutate(
      Total_Sialic = Am + E + S,
      Sialylation_Overall = if_else(Total_Sialic > 0, "Sialylated", "Non-sialylated"),
      Sialylation_Type = case_when(
        Total_Sialic == 0 ~ "None",
        Am > 0 & E > 0 ~ "Both Am and E",
        Am > 0 & E == 0 ~ "Am / alpha2,3-like",
        E > 0 & Am == 0 ~ "E / alpha2,6-like",
        S > 0 ~ "Sialylated, unspecified",
        TRUE ~ "Other"
      ),
      Sialylation_Level = case_when(
        Total_Sialic == 0 ~ "0",
        Total_Sialic == 1 ~ "1",
        Total_Sialic == 2 ~ "2",
        Total_Sialic >= 3 ~ "3+",
        TRUE ~ NA_character_
      ),
      Fucosylation_Overall = if_else(F > 0, "Fucosylated", "Non-fucosylated"),
      Fucosylation_Level = case_when(
        F == 0 ~ "0",
        F == 1 ~ "1",
        F == 2 ~ "2",
        F >= 3 ~ "3+",
        TRUE ~ NA_character_
      )
    )
}

safe_divide_by_colsum <- function(mat) {
  mat <- as.data.frame(mat)
  for (cc in names(mat)) {
    total <- sum(mat[[cc]], na.rm = TRUE)
    mat[[cc]] <- if (is.na(total) || total == 0) NA_real_ else mat[[cc]] / total
  }
  mat
}

make_ratio_sheet_from_long <- function(long_df, class_col, class_header = "Class") {
  long_df %>%
    filter(!is.na(.data[[class_col]]), .data[[class_col]] != "") %>%
    group_by(.data[[class_col]], Sample) %>%
    summarise(Intensity = sum(Intensity, na.rm = TRUE), .groups = "drop") %>%
    group_by(Sample) %>%
    mutate(
      Sample_Total = sum(Intensity, na.rm = TRUE),
      Ratio = if_else(Sample_Total == 0 | is.na(Sample_Total), NA_real_, Intensity / Sample_Total)
    ) %>%
    ungroup() %>%
    select(Class = all_of(class_col), Sample, Ratio) %>%
    pivot_wider(names_from = Sample, values_from = Ratio, values_fill = 0) %>%
    arrange(Class) %>%
    rename(!!class_header := Class)
}

replace_sheet <- function(wb, sheet_name, data, header_style = NULL) {
  if (sheet_name %in% names(wb)) removeWorksheet(wb, sheet_name)
  addWorksheet(wb, sheet_name)
  writeData(wb, sheet_name, data)
  freezePane(wb, sheet_name, firstActiveRow = 2)
  if (!is.null(header_style) && ncol(data) > 0 && nrow(data) > 0) {
    addStyle(wb, sheet_name, header_style, rows = 1, cols = seq_len(ncol(data)), gridExpand = TRUE)
  }
  setColWidths(wb, sheet_name, cols = seq_len(max(1, ncol(data))), widths = "auto")
}

# ---------------------------------------------------------------
# Read original ratios workbook
# ---------------------------------------------------------------

intensities_raw <- read_excel(ratios_file, sheet = "Intensities_All") %>%
  as.data.frame()

sample_cols <- replicate_columns(intensities_raw)

intensities_raw <- intensities_raw %>%
  mutate(across(all_of(sample_cols), ~ suppressWarnings(as.numeric(.x))))

# preserve original class for QC, but do not use it for recalculated class ratios
if ("N_Glycan_Class" %in% names(intensities_raw)) {
  intensities_raw <- intensities_raw %>%
    rename(N_Glycan_Class_Original = N_Glycan_Class)
} else {
  intensities_raw$N_Glycan_Class_Original <- NA_character_
}

# ---------------------------------------------------------------
# Read MS2 classification check workbook
# ---------------------------------------------------------------

check_sheets <- intersect(c("Control", "Fetuin", "Matrigel"), excel_sheets(check_file))

checked_long <- map_dfr(check_sheets, function(sh) {
  read_excel(check_file, sheet = sh) %>%
    mutate(
      Sample_Group = str_to_lower(sh),
      Glycan = as.character(Glycan),
      MS2_Supported_Classification = clean_chr(MS2_Supported_Classification),
      Core_Fucosylation = clean_yes_no(Core_Fucosylation),
      Bisecting_GlcNAc = clean_yes_no(Bisecting_GlcNAc),
      Lewis_like_Antenna_Fucosylation = clean_yes_no(Lewis_like_Antenna_Fucosylation),
      Sialylated_Lewis_like_Antenna = clean_yes_no(Sialylated_Lewis_like_Antenna),
      Potential_Alpha_Galactosylation = clean_yes_no(Potential_Alpha_Galactosylation)
    )
})

invalid_glycans <- character(0)
if ("Deleted_Invalid_Glycans" %in% excel_sheets(check_file)) {
  invalid_glycans <- read_excel(check_file, sheet = "Deleted_Invalid_Glycans") %>%
    pull(Glycan) %>%
    unique() %>%
    na.omit() %>%
    as.character()
}

checked_long_valid <- checked_long %>%
  filter(!Glycan %in% invalid_glycans)

# one row per Glycan x sample group, directly from each check sheet
classification_by_group <- checked_long_valid %>%
  group_by(Sample_Group, Glycan) %>%
  summarise(
    MS2_Class_By_Group = mode_non_na(MS2_Supported_Classification),
    Core_Fucosylation_By_Group = mode_non_na(Core_Fucosylation),
    Bisecting_GlcNAc_By_Group = mode_non_na(Bisecting_GlcNAc),
    Lewis_like_Antenna_Fucosylation_By_Group = mode_non_na(Lewis_like_Antenna_Fucosylation),
    Sialylated_Lewis_like_Antenna_By_Group = mode_non_na(Sialylated_Lewis_like_Antenna),
    Potential_Alpha_Galactosylation_By_Group = mode_non_na(Potential_Alpha_Galactosylation),
    .groups = "drop"
  )

# consensus is used only for one-class display sheets, not for sample-specific class ratios
classification_consensus <- checked_long_valid %>%
  group_by(Glycan) %>%
  summarise(
    N_Glycan_Class_MS2_Consensus = mode_non_na(MS2_Supported_Classification),
    Core_Fucosylation_Consensus = mode_non_na(Core_Fucosylation),
    Bisecting_GlcNAc_Consensus = mode_non_na(Bisecting_GlcNAc),
    Lewis_like_Antenna_Fucosylation_Consensus = mode_non_na(Lewis_like_Antenna_Fucosylation),
    Sialylated_Lewis_like_Antenna_Consensus = mode_non_na(Sialylated_Lewis_like_Antenna),
    Potential_Alpha_Galactosylation_Consensus = mode_non_na(Potential_Alpha_Galactosylation),
    .groups = "drop"
  )

class_wide <- classification_by_group %>%
  select(Sample_Group, Glycan, MS2_Class_By_Group) %>%
  mutate(Sample_Group = paste0("N_Glycan_Class_", str_to_title(Sample_Group))) %>%
  pivot_wider(names_from = Sample_Group, values_from = MS2_Class_By_Group)

# ---------------------------------------------------------------
# Update intensities sheet with MS2 classes
# ---------------------------------------------------------------

intensities_checked <- intensities_raw %>%
  filter(!Glycan %in% invalid_glycans) %>%
  left_join(classification_consensus, by = "Glycan") %>%
  left_join(class_wide, by = "Glycan") %>%
  mutate(
    # IMPORTANT: this replaces the original class using only MS2 check file calls.
    N_Glycan_Class = if_else(
      is.na(N_Glycan_Class_MS2_Consensus) | N_Glycan_Class_MS2_Consensus == "",
      "Unclassified",
      N_Glycan_Class_MS2_Consensus
    )
  ) %>%
  relocate(N_Glycan_Class, .after = Glycan) %>%
  relocate(N_Glycan_Class_Original, .after = N_Glycan_Class) %>%
  relocate(starts_with("N_Glycan_Class_"), .after = N_Glycan_Class_Original)

ratio_values <- safe_divide_by_colsum(intensities_checked[, sample_cols, drop = FALSE])

ratios_all <- bind_cols(
  intensities_checked %>%
    select(Glycan, N_Glycan_Class, N_Glycan_Class_Original, any_of(c(
      "N_Glycan_Class_Control", "N_Glycan_Class_Fetuin", "N_Glycan_Class_Matrigel"
    ))),
  ratio_values
) %>%
  mutate(Mean = rowMeans(across(all_of(sample_cols)), na.rm = TRUE)) %>%
  arrange(desc(Mean))

fetuin_cols <- sample_cols[str_detect(sample_cols, regex("fetuin", ignore_case = TRUE))]
matrigel_cols <- sample_cols[str_detect(sample_cols, regex("matrigel", ignore_case = TRUE))]

top25_fetuin <- if (length(fetuin_cols) > 0) {
  ratios_all %>%
    mutate(Mean = rowMeans(across(all_of(fetuin_cols)), na.rm = TRUE)) %>%
    arrange(desc(Mean)) %>%
    slice_head(n = 25)
} else {
  ratios_all %>% slice_head(n = 25)
}

top25_matrigel <- if (length(matrigel_cols) > 0) {
  ratios_all %>%
    mutate(Mean = rowMeans(across(all_of(matrigel_cols)), na.rm = TRUE)) %>%
    arrange(desc(Mean)) %>%
    slice_head(n = 25)
} else {
  ratios_all %>% slice_head(n = 25)
}

# ---------------------------------------------------------------
# Build long table and use SAMPLE-SPECIFIC MS2 classes
# ---------------------------------------------------------------

intensities_long <- intensities_checked %>%
  select(Glycan, all_of(sample_cols)) %>%
  pivot_longer(cols = all_of(sample_cols), names_to = "Sample", values_to = "Intensity") %>%
  mutate(Sample_Group = sample_group_from_col(Sample))

long_checked <- intensities_long %>%
  left_join(classification_by_group, by = c("Sample_Group", "Glycan")) %>%
  left_join(classification_consensus, by = "Glycan") %>%
  mutate(
    # This is the key fix: sample-specific MS2 class first, consensus second, never original class.
    N_Glycan_Class_Final = coalesce(MS2_Class_By_Group, N_Glycan_Class_MS2_Consensus, "Unclassified"),
    Core_Fucosylation_Final = coalesce(Core_Fucosylation_By_Group, Core_Fucosylation_Consensus, "No"),
    Bisecting_GlcNAc_Final = coalesce(Bisecting_GlcNAc_By_Group, Bisecting_GlcNAc_Consensus, "No"),
    Lewis_like_Antenna_Fucosylation_Final = coalesce(Lewis_like_Antenna_Fucosylation_By_Group, Lewis_like_Antenna_Fucosylation_Consensus, "No"),
    Sialylated_Lewis_like_Antenna_Final = coalesce(Sialylated_Lewis_like_Antenna_By_Group, Sialylated_Lewis_like_Antenna_Consensus, "No"),
    Potential_Alpha_Galactosylation_Final = coalesce(Potential_Alpha_Galactosylation_By_Group, Potential_Alpha_Galactosylation_Consensus, "No")
  ) %>%
  left_join(parse_glycan_features(unique(intensities_checked$Glycan)), by = "Glycan")

# ---------------------------------------------------------------
# Recalculate ratio sheets
# ---------------------------------------------------------------

nglycan_class_ratios <- long_checked %>%
  make_ratio_sheet_from_long("N_Glycan_Class_Final", class_header = "Class")

sialylation_overall_ratios <- long_checked %>%
  make_ratio_sheet_from_long("Sialylation_Overall", class_header = "Sialylation")

sialylation_type_ratios <- long_checked %>%
  make_ratio_sheet_from_long("Sialylation_Type", class_header = "Sialylation_Type")

sialylation_level_ratios <- long_checked %>%
  make_ratio_sheet_from_long("Sialylation_Level", class_header = "Number_of_Sialic_Acids")

fucosylation_overall_ratios <- long_checked %>%
  make_ratio_sheet_from_long("Fucosylation_Overall", class_header = "Fucosylation")

fucosylation_level_ratios <- long_checked %>%
  make_ratio_sheet_from_long("Fucosylation_Level", class_header = "Number_of_Fucoses")

core_fucosylation_ratios <- long_checked %>%
  make_ratio_sheet_from_long("Core_Fucosylation_Final", class_header = "Core_Fucosylation")

lewis_like_ratios <- long_checked %>%
  make_ratio_sheet_from_long("Lewis_like_Antenna_Fucosylation_Final", class_header = "Lewis_like_Antenna_Fucosylation")

sialylated_lewis_like_ratios <- long_checked %>%
  make_ratio_sheet_from_long("Sialylated_Lewis_like_Antenna_Final", class_header = "Sialylated_Lewis_like_Antenna")

alpha_galactosylation_ratios <- long_checked %>%
  make_ratio_sheet_from_long("Potential_Alpha_Galactosylation_Final", class_header = "Potential_Alpha_Galactosylation")

# ---------------------------------------------------------------
# QC sheets
# ---------------------------------------------------------------

classification_check_merged <- checked_long_valid %>%
  select(any_of(c(
    "Sample_Group", "Glycan", "Glycan_Composition", "Original_Classification",
    "MS2_Class_Agrees", "MS2_Supported_Classification",
    "Potential_Alpha_Galactosylation", "Alpha_Gal_Flag_Reason",
    "Alpha_Gal_Indicator_Fragments", "Alpha_Gal_Indicator_Fragments_1Rep",
    "All_Detected_Fragments_After_Filter", "Confidence_Score",
    "Core_Fucosylation", "Bisecting_GlcNAc",
    "Lewis_like_Antenna_Fucosylation", "Sialylated_Lewis_like_Antenna",
    "MS2_Evidence", "Motif_Evidence"
  )))

unmatched_glycans <- intensities_checked %>%
  select(Glycan, N_Glycan_Class, N_Glycan_Class_Original, all_of(sample_cols)) %>%
  filter(N_Glycan_Class == "Unclassified")

long_class_join_qc <- long_checked %>%
  select(
    Sample, Sample_Group, Glycan, Intensity,
    MS2_Class_By_Group, N_Glycan_Class_MS2_Consensus, N_Glycan_Class_Final,
    Potential_Alpha_Galactosylation_Final
  ) %>%
  arrange(Sample_Group, Glycan, Sample)

class_summary_qc <- long_checked %>%
  group_by(Sample_Group, N_Glycan_Class_Final) %>%
  summarise(
    Number_Glycan_SampleRows = n(),
    Number_Glycans = n_distinct(Glycan),
    Total_Intensity = sum(Intensity, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(Sample_Group, N_Glycan_Class_Final)

# README from Rule_Reference
rule_reference <- if ("Rule_Reference" %in% excel_sheets(check_file)) {
  read_excel(check_file, sheet = "Rule_Reference") %>% as.data.frame()
} else {
  data.frame(Rule = "No Rule_Reference sheet found", Logic = "")
}

if (!all(c("Rule", "Logic") %in% names(rule_reference)) && ncol(rule_reference) >= 2) {
  names(rule_reference)[1:2] <- c("Rule", "Logic")
}

rule_reference <- rule_reference %>%
  filter(!is.na(Rule), !is.na(Logic))

readme <- bind_rows(
  tibble(
    Section = "Script summary",
    Details = c(
      paste0("Output generated on: ", Sys.time()),
      paste0("Input ratios file: ", ratios_file),
      paste0("Input MS2 classification check file: ", check_file),
      "Invalid glycans listed in Deleted_Invalid_Glycans were removed before recalculating ratios.",
      "Intensities_All was rewritten with N_Glycan_Class replaced by MS2-derived consensus classification only.",
      "Group-specific class columns were added: N_Glycan_Class_Control, N_Glycan_Class_Fetuin, N_Glycan_Class_Matrigel.",
      "N_Glycan_Class_Ratios were recalculated using sample-specific MS2 classes: each sample column uses the matching Control/Fetuin/Matrigel check sheet.",
      "The old original class is kept only in N_Glycan_Class_Original for QC; it is not used for recalculated class ratios.",
      "Ratios are raw decimal values from 0 to 1, not percentages."
    )
  ),
  tibble(
    Section = paste0("Rule: ", rule_reference$Rule),
    Details = rule_reference$Logic
  )
)

# ---------------------------------------------------------------
# Write output workbook
# ---------------------------------------------------------------

wb <- loadWorkbook(ratios_file)

# Preserve original intensities once
if (!("Intensities_All_Original" %in% names(wb))) {
  replace_sheet(wb, "Intensities_All_Original", intensities_raw, NULL)
}

for (sh in c("Glycan_Mean_SD_By_Group", "Class_Mean_SD_By_Group")) {
  if (sh %in% names(wb)) removeWorksheet(wb, sh)
}

header_style <- createStyle(
  textDecoration = "bold",
  fontColour = "#FFFFFF",
  fgFill = "#1F4E79",
  halign = "center",
  border = "Bottom"
)

replace_sheet(wb, "README", readme, header_style)
replace_sheet(wb, "Intensities_All", intensities_checked, header_style)
replace_sheet(wb, "Ratios_All", ratios_all, header_style)
replace_sheet(wb, "Top25 Fetuin", top25_fetuin, header_style)
replace_sheet(wb, "Top25 Matrigel", top25_matrigel, header_style)

replace_sheet(wb, "N_Glycan_Class_Ratios", nglycan_class_ratios, header_style)
replace_sheet(wb, "Sialylation_Overall_Ratios", sialylation_overall_ratios, header_style)
replace_sheet(wb, "Sialylation_Type_Ratios", sialylation_type_ratios, header_style)
replace_sheet(wb, "Sialylation_Level_Ratios", sialylation_level_ratios, header_style)
replace_sheet(wb, "Fucosylation_Overall_Ratios", fucosylation_overall_ratios, header_style)
replace_sheet(wb, "Fucosylation_Level_Ratios", fucosylation_level_ratios, header_style)

replace_sheet(wb, "Core_Fucosylation_Ratios", core_fucosylation_ratios, header_style)
replace_sheet(wb, "Lewis_like_Antenna_Fuc_Ratios", lewis_like_ratios, header_style)
replace_sheet(wb, "Sialylated_Lewis_like_Ratios", sialylated_lewis_like_ratios, header_style)
replace_sheet(wb, "Alpha_Galactosylation_Ratios", alpha_galactosylation_ratios, header_style)

replace_sheet(wb, "Classification_By_Group", classification_by_group, header_style)
replace_sheet(wb, "Classification_Consensus", classification_consensus, header_style)
replace_sheet(wb, "Classification_Check_Merged", classification_check_merged, header_style)
replace_sheet(wb, "Long_Class_Join_QC", long_class_join_qc, header_style)
replace_sheet(wb, "Class_Summary_QC", class_summary_qc, header_style)
replace_sheet(wb, "Unmatched_Glycans", unmatched_glycans, header_style)

if ("Deleted_Invalid_Glycans" %in% excel_sheets(check_file)) {
  deleted_invalid_sheet <- read_excel(check_file, sheet = "Deleted_Invalid_Glycans") %>% as.data.frame()
  replace_sheet(wb, "Deleted_Invalid_Glycans", deleted_invalid_sheet, header_style)
}

saveWorkbook(wb, output_file, overwrite = TRUE)

message("Done.")
message("Output written to: ", output_file)
message("Main fix: class ratios now use sample-specific MS2_Supported_Classification from Control/Fetuin/Matrigel sheets.")
message("Ratios are decimals between 0 and 1, not percentages.")

    })
  }
}

message("N-glycan pipeline execution complete.")
