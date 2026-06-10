# ==============================================================================
# Integrated O-GalNAc Glycomics Analysis Pipeline
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. Setup and configuration
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(openxlsx)
  library(writexl)
  library(scales)
  library(viridis)
  library(rlang)
})

# Input Skyline workbooks. Edit these paths when running the pipeline elsewhere.
skyline_input_files <- c(
  Stomach = "Stomach_Skyline.xlsx",
  Jejunum = "Jejunum_Skyline.xlsx",
  Colon   = "Colon_Skyline.xlsx",
  Fetuin  = "Fetuin_Skyline.xlsx"
)

# Output structure.
output_root <- "O_Glycan_Output"
merged_workbook <- file.path(output_root, "Merged_Skyline_OneSheetPerInput.xlsx")
analysis_workbook_dir <- file.path(output_root, "Analysis_Workbooks")
classification_heatmap_dir <- file.path(output_root, "Classification_Heatmaps")
structure_heatmap_dir <- file.path(output_root, "Structure_Heatmaps")
pca_output_dir <- file.path(output_root, "PCA")

dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
dir.create(analysis_workbook_dir, recursive = TRUE, showWarnings = FALSE)

# Current Skyline exports contain one global retention-time column. When TRUE,
# this value is repeated beneath each sample/replicate in the merged workbook.
repeat_global_rt_for_each_sample <- TRUE

# Confirm that all four required raw input files are available before analysis.
if (!all(file.exists(skyline_input_files))) {
  stop(
    "Missing Skyline input files:\n",
    paste0(" - ", skyline_input_files[!file.exists(skyline_input_files)],
           collapse = "\n")
  )
}


# ==============================================================================
# STEP 1. Merge Skyline exports into one structured workbook
# ==============================================================================

local({
  input_files <- skyline_input_files
  output_file <- merged_workbook

############################################################
# Helper functions
############################################################

clean_text <- function(x) {
  x <- as.character(x)
  x <- str_trim(x)
  x[x == "" | x == "NA" | x == "#N/A" | x == "NaN"] <- NA_character_
  x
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

format_value_comma_decimal <- function(x, digits = NULL) {
  x <- clean_text(x)
  out <- rep(NA_character_, length(x))
  
  for (i in seq_along(x)) {
    val <- x[i]
    
    if (is.na(val)) next
    
    num <- parse_number_flexible(val)
    
    if (!is.na(num)) {
      if (!is.null(digits)) {
        val_out <- formatC(num, format = "f", digits = digits)
      } else {
        val_out <- as.character(num)
      }
      
      val_out <- str_replace(val_out, "\\.", ",")
      out[i] <- val_out
    } else {
      out[i] <- val
    }
  }
  
  out
}

first_non_missing <- function(x) {
  x <- clean_text(x)
  idx <- which(!is.na(x))
  
  if (length(idx) == 0) {
    NA_character_
  } else {
    format_value_comma_decimal(x[idx[1]])
  }
}

collapse_unique_semicolon <- function(x) {
  x <- clean_text(x)
  x <- unique(x[!is.na(x)])
  
  if (length(x) == 0) {
    NA_character_
  } else {
    paste(x, collapse = "; ")
  }
}

collapse_charges <- function(x) {
  x <- clean_text(x)
  x <- unique(x[!is.na(x)])
  
  if (length(x) == 0) return(NA_character_)
  
  nums <- parse_number_flexible(x)
  
  if (all(!is.na(nums))) {
    x <- as.character(as.integer(nums))
    x <- unique(x)
  }
  
  paste(x, collapse = "; ")
}

collapse_mz <- function(x) {
  x <- clean_text(x)
  x <- unique(x[!is.na(x)])
  
  if (length(x) == 0) return(NA_character_)
  
  nums <- parse_number_flexible(x)
  
  if (all(!is.na(nums))) {
    vals <- formatC(nums, format = "f", digits = 2)
    vals <- str_replace(vals, "\\.", ",")
    vals <- unique(vals)
    paste(vals, collapse = "; ")
  } else {
    vals <- format_value_comma_decimal(x, digits = 2)
    vals <- unique(vals[!is.na(vals)])
    paste(vals, collapse = "; ")
  }
}

collapse_notes_remove_duplicate_words <- function(x) {
  x <- clean_text(x)
  x <- x[!is.na(x)]
  
  if (length(x) == 0) return(NA_character_)
  
  txt <- paste(x, collapse = " ")
  txt <- str_replace_all(txt, "[;|,]+", " ")
  txt <- str_replace_all(txt, "\\s+", " ")
  txt <- str_trim(txt)
  
  words <- unlist(str_split(txt, "\\s+"))
  
  if (length(words) == 0) return(NA_character_)
  
  key <- str_to_lower(words)
  words_unique <- words[!duplicated(key)]
  
  paste(words_unique, collapse = " ")
}

make_unique_names <- function(x) {
  x <- as.character(x)
  x <- str_trim(x)
  
  missing_names <- is.na(x) | x == ""
  x[missing_names] <- paste0("Unnamed_", which(missing_names))
  
  make.unique(x, sep = "_")
}

make_safe_sheet_name <- function(x) {
  x <- str_replace_all(x, "[\\\\/\\?\\*\\[\\]:]", "_")
  x <- str_replace_all(x, "\\s+", "_")
  x <- str_sub(x, 1, 31)
  x
}

make_safe_colname <- function(x) {
  x <- str_replace_all(x, "[^A-Za-z0-9]+", "_")
  x <- str_replace_all(x, "_+", "_")
  x <- str_replace_all(x, "^_|_$", "")
  x
}

############################################################
# 3. Read one input file
############################################################

read_one_file <- function(file) {
  message("Reading: ", file)
  
  df <- readxl::read_excel(
    path = file,
    sheet = 1,
    skip = 1,
    col_types = "text",
    .name_repair = "minimal"
  )
  
  names(df) <- make_unique_names(names(df))
  
  df <- df %>%
    filter(if_any(everything(), ~ !is.na(.x) & .x != ""))
  
  if (!"Peptide" %in% names(df)) {
    stop("Could not find a 'Peptide' column in file: ", file)
  }
  
  df <- df %>%
    mutate(.row_order = row_number())
  
  df
}

############################################################
# 4. Parse sample/parameter columns
############################################################

known_parameters <- c(
  "Isotope Dot Product",
  "Average Mass Error PPM",
  "Total Area MS1",
  "Normalized Area"
)

parameter_order <- c(
  "Best Retention Time",
  "Isotope Dot Product",
  "Average Mass Error PPM",
  "Total Area MS1",
  "Normalized Area"
)

parse_parameter_columns <- function(df) {
  all_cols <- names(df)
  
  metadata_cols <- c(
    "Peptide",
    "Peptide Note",
    "O-GalNAc",
    "Core",
    "Sialylation",
    "Fucosylation",
    "H",
    "N",
    "F",
    "S",
    "X",
    "Precursor Mz",
    "Precursor Charge",
    "Best Retention Time",
    ".row_order"
  )
  
  candidate_cols <- setdiff(all_cols, metadata_cols)
  
  col_map <- tibble(
    original_col = character(),
    parameter = character(),
    sample = character(),
    output_col = character(),
    original_position = integer()
  )
  
  for (col in candidate_cols) {
    matched_param <- known_parameters[
      str_ends(col, fixed(known_parameters))
    ]
    
    if (length(matched_param) == 0) {
      next
    }
    
    param <- matched_param[1]
    
    sample <- str_replace(col, paste0("\\s*", fixed(param), "$"), "")
    sample <- str_trim(sample)
    
    if (sample == "" || is.na(sample)) {
      sample <- paste0("Sample_", match(col, all_cols))
    }
    
    output_col <- paste0(make_safe_colname(param), "___", make_safe_colname(sample))
    
    col_map <- bind_rows(
      col_map,
      tibble(
        original_col = col,
        parameter = param,
        sample = sample,
        output_col = output_col,
        original_position = match(col, all_cols)
      )
    )
  }
  
  col_map <- col_map %>%
    mutate(parameter = factor(parameter, levels = parameter_order)) %>%
    arrange(parameter, original_position)
  
  col_map
}

############################################################
# 5. Collapse duplicate peptide/glycan rows
############################################################

collapse_one_input <- function(file) {
  df <- read_one_file(file)
  
  col_map <- parse_parameter_columns(df)
  
  metadata_order <- c(
    "Peptide",
    "Peptide Note",
    "O-GalNAc",
    "Core",
    "Sialylation",
    "Fucosylation",
    "H",
    "N",
    "F",
    "S",
    "X",
    "Precursor Mz",
    "Precursor Charge"
  )
  
  metadata_order <- metadata_order[metadata_order %in% names(df)]
  
  param_cols <- col_map$original_col
  param_cols <- param_cols[param_cols %in% names(df)]
  
  # Rename parameter columns internally to safe names.
  # This avoids issues with duplicate sample names or weird characters.
  rename_pairs <- setNames(col_map$output_col, col_map$original_col)
  
  df_renamed <- df
  for (old in names(rename_pairs)) {
    names(df_renamed)[names(df_renamed) == old] <- rename_pairs[[old]]
  }
  
  col_map <- col_map %>%
    mutate(original_col_safe = output_col)
  
  safe_param_cols <- col_map$original_col_safe
  
  # Collapse duplicate peptide/glycan rows.
  collapsed <- df_renamed %>%
    arrange(.row_order) %>%
    group_by(Peptide) %>%
    summarise(
      .first_order = min(.row_order, na.rm = TRUE),
      
      `Peptide Note` = if ("Peptide Note" %in% names(df_renamed)) {
        collapse_notes_remove_duplicate_words(`Peptide Note`)
      } else {
        NA_character_
      },
      
      `O-GalNAc` = if ("O-GalNAc" %in% names(df_renamed)) {
        collapse_unique_semicolon(`O-GalNAc`)
      } else {
        NA_character_
      },
      
      Core = if ("Core" %in% names(df_renamed)) {
        collapse_unique_semicolon(Core)
      } else {
        NA_character_
      },
      
      Sialylation = if ("Sialylation" %in% names(df_renamed)) {
        collapse_unique_semicolon(Sialylation)
      } else {
        NA_character_
      },
      
      Fucosylation = if ("Fucosylation" %in% names(df_renamed)) {
        collapse_unique_semicolon(Fucosylation)
      } else {
        NA_character_
      },
      
      H = if ("H" %in% names(df_renamed)) first_non_missing(H) else NA_character_,
      N = if ("N" %in% names(df_renamed)) first_non_missing(N) else NA_character_,
      F = if ("F" %in% names(df_renamed)) first_non_missing(F) else NA_character_,
      S = if ("S" %in% names(df_renamed)) first_non_missing(S) else NA_character_,
      X = if ("X" %in% names(df_renamed)) first_non_missing(X) else NA_character_,
      
      `Precursor Mz` = if ("Precursor Mz" %in% names(df_renamed)) {
        collapse_mz(`Precursor Mz`)
      } else {
        NA_character_
      },
      
      `Precursor Charge` = if ("Precursor Charge" %in% names(df_renamed)) {
        collapse_charges(`Precursor Charge`)
      } else {
        NA_character_
      },
      
      `Best Retention Time` = if ("Best Retention Time" %in% names(df_renamed)) {
        first_non_missing(`Best Retention Time`)
      } else {
        NA_character_
      },
      
      across(
        all_of(safe_param_cols),
        first_non_missing
      ),
      
      .groups = "drop"
    ) %>%
    arrange(.first_order) %>%
    select(-.first_order)
  
  # Build repeated RT columns, one per sample/replicate.
  sample_order <- col_map %>%
    arrange(original_position) %>%
    pull(sample) %>%
    unique()
  
  rt_map <- tibble()
  
  if (
    repeat_global_rt_for_each_sample &&
    "Best Retention Time" %in% names(collapsed) &&
    length(sample_order) > 0
  ) {
    for (sample_name in sample_order) {
      rt_col <- paste0("Best_Retention_Time___", make_safe_colname(sample_name))
      
      collapsed[[rt_col]] <- collapsed[["Best Retention Time"]]
      
      rt_map <- bind_rows(
        rt_map,
        tibble(
          parameter = "Best Retention Time",
          sample = sample_name,
          output_col = rt_col,
          original_position = -1
        )
      )
    }
    
    collapsed <- collapsed %>%
      select(-`Best Retention Time`)
  }
  
  # Final parameter map, with RT first.
  final_param_map <- bind_rows(
    rt_map,
    col_map %>%
      transmute(
        parameter = as.character(parameter),
        sample = sample,
        output_col = output_col,
        original_position = original_position
      )
  ) %>%
    mutate(parameter = factor(parameter, levels = parameter_order)) %>%
    arrange(parameter, original_position)
  
  grouped_param_cols <- final_param_map$output_col
  grouped_param_cols <- grouped_param_cols[grouped_param_cols %in% names(collapsed)]
  
  metadata_final <- metadata_order
  metadata_final <- metadata_final[metadata_final %in% names(collapsed)]
  
  collapsed <- collapsed %>%
    select(
      all_of(metadata_final),
      all_of(grouped_param_cols)
    )
  
  list(
    data = collapsed,
    metadata_cols = metadata_final,
    parameter_map = final_param_map
  )
}

############################################################
# 6. Write workbook
############################################################

wb <- createWorkbook()

style_metadata <- createStyle(
  textDecoration = "bold",
  fgFill = "#D9EAF7",
  border = "TopBottomLeftRight",
  halign = "center",
  valign = "center",
  wrapText = TRUE
)

style_parameter <- createStyle(
  textDecoration = "bold",
  fgFill = "#B7D7EA",
  border = "TopBottomLeftRight",
  halign = "center",
  valign = "center",
  wrapText = TRUE
)

style_sample <- createStyle(
  textDecoration = "bold",
  fgFill = "#EAF3F8",
  border = "TopBottomLeftRight",
  halign = "center",
  valign = "center",
  wrapText = TRUE
)

style_body <- createStyle(
  valign = "center"
)

for (sheet_label in names(input_files)) {
  result <- collapse_one_input(input_files[[sheet_label]])
  
  sheet_df <- result$data
  metadata_cols <- result$metadata_cols
  parameter_map <- result$parameter_map
  
  sheet_name <- make_safe_sheet_name(sheet_label)
  addWorksheet(wb, sheet_name)
  
  metadata_n <- length(metadata_cols)
  total_n <- ncol(sheet_df)
  
  header_row_1 <- rep("", total_n)
  header_row_2 <- rep("", total_n)
  
  # Metadata columns: merged vertically across row 1 and 2
  header_row_1[seq_len(metadata_n)] <- metadata_cols
  header_row_2[seq_len(metadata_n)] <- ""
  
  # Parameter columns: row 1 = parameter, row 2 = sample/replicate
  if (nrow(parameter_map) > 0) {
    for (i in seq_len(nrow(parameter_map))) {
      output_col <- parameter_map$output_col[i]
      
      if (!output_col %in% names(sheet_df)) next
      
      col_index <- which(names(sheet_df) == output_col)
      
      header_row_1[col_index] <- as.character(parameter_map$parameter[i])
      header_row_2[col_index] <- as.character(parameter_map$sample[i])
    }
  }
  
  # Write headers
  writeData(
    wb,
    sheet = sheet_name,
    x = as.data.frame(t(header_row_1)),
    startRow = 1,
    startCol = 1,
    colNames = FALSE
  )
  
  writeData(
    wb,
    sheet = sheet_name,
    x = as.data.frame(t(header_row_2)),
    startRow = 2,
    startCol = 1,
    colNames = FALSE
  )
  
  # Write data body
  writeData(
    wb,
    sheet = sheet_name,
    x = sheet_df,
    startRow = 3,
    startCol = 1,
    colNames = FALSE
  )
  
  # Merge metadata headers vertically
  if (metadata_n > 0) {
    for (c in seq_len(metadata_n)) {
      mergeCells(
        wb,
        sheet = sheet_name,
        cols = c,
        rows = 1:2
      )
    }
  }
  
  # Merge parameter headers horizontally by parameter group
  if (total_n > metadata_n) {
    param_cols <- (metadata_n + 1):total_n
    
    current_param <- header_row_1[param_cols[1]]
    group_start <- param_cols[1]
    
    for (idx in 2:(length(param_cols) + 1)) {
      this_col <- if (idx <= length(param_cols)) param_cols[idx] else NA_integer_
      this_param <- if (!is.na(this_col)) header_row_1[this_col] else NA_character_
      
      if (is.na(this_param) || this_param != current_param) {
        group_end <- param_cols[idx - 1]
        
        if (group_end > group_start) {
          mergeCells(
            wb,
            sheet = sheet_name,
            cols = group_start:group_end,
            rows = 1
          )
        }
        
        group_start <- this_col
        current_param <- this_param
      }
    }
  }
  
  # Formatting
  if (metadata_n > 0) {
    addStyle(
      wb,
      sheet = sheet_name,
      style = style_metadata,
      rows = 1:2,
      cols = 1:metadata_n,
      gridExpand = TRUE
    )
  }
  
  if (total_n > metadata_n) {
    addStyle(
      wb,
      sheet = sheet_name,
      style = style_parameter,
      rows = 1,
      cols = (metadata_n + 1):total_n,
      gridExpand = TRUE
    )
    
    addStyle(
      wb,
      sheet = sheet_name,
      style = style_sample,
      rows = 2,
      cols = (metadata_n + 1):total_n,
      gridExpand = TRUE
    )
  }
  
  if (nrow(sheet_df) > 0) {
    addStyle(
      wb,
      sheet = sheet_name,
      style = style_body,
      rows = 3:(nrow(sheet_df) + 2),
      cols = 1:total_n,
      gridExpand = TRUE
    )
  }
  
  freezePane(
    wb,
    sheet = sheet_name,
    firstActiveRow = 3,
    firstActiveCol = 2
  )
  
  addFilter(
    wb,
    sheet = sheet_name,
    rows = 2,
    cols = 1:total_n
  )
  
  setRowHeights(
    wb,
    sheet = sheet_name,
    rows = 1:2,
    heights = c(28, 45)
  )
  
  setColWidths(
    wb,
    sheet = sheet_name,
    cols = 1:total_n,
    widths = "auto"
  )
  
  wide_cols <- which(header_row_1 %in% c(
    "Peptide",
    "Peptide Note",
    "Precursor Mz",
    "Precursor Charge"
  ))
  
  if (length(wide_cols) > 0) {
    setColWidths(
      wb,
      sheet = sheet_name,
      cols = wide_cols,
      widths = 28
    )
  }
  
  if (total_n > metadata_n) {
    setColWidths(
      wb,
      sheet = sheet_name,
      cols = (metadata_n + 1):total_n,
      widths = 18
    )
  }
}

############################################################
# Save merged Skyline workbook
############################################################

saveWorkbook(wb, output_file, overwrite = TRUE)

message("Done. Saved merged file as: ", output_file)
})

# ==============================================================================
# STEP 2. Calculate O-GalNAc ratios and classification summaries
# ==============================================================================

local({
  input_file <- merged_workbook
  output_folder <- analysis_workbook_dir
  sheets_to_analyze <- c("Stomach", "Jejunum", "Colon", "Fetuin")

  dir.create(output_folder, showWarnings = FALSE, recursive = TRUE)

############################################################
# Helper functions
############################################################

clean_text <- function(x) {
  x <- as.character(x)
  x <- str_trim(x)
  x[x == "" | x == "NA" | x == "#N/A" | x == "NaN"] <- NA_character_
  x
}

fill_header_right <- function(x) {
  x <- clean_text(x)
  
  out <- x
  current <- NA_character_
  
  for (i in seq_along(out)) {
    if (!is.na(out[i])) {
      current <- out[i]
    } else {
      out[i] <- current
    }
  }
  
  out
}

make_unique_names <- function(x) {
  x <- as.character(x)
  x <- str_trim(x)
  
  missing_names <- is.na(x) | x == ""
  x[missing_names] <- paste0("Unnamed_", which(missing_names))
  
  make.unique(x, sep = "_")
}

safe_sheet_name <- function(x) {
  x <- str_replace_all(x, "[\\\\/\\?\\*\\[\\]:]", "_")
  x <- str_replace_all(x, "\\s+", "_")
  x <- str_sub(x, 1, 31)
  x
}

parse_number_flexible <- function(x) {
  x <- clean_text(x)
  out <- rep(NA_real_, length(x))
  
  for (i in seq_along(x)) {
    val <- x[i]
    
    if (is.na(val)) {
      next
    }
    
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

to_yes_no <- function(x) {
  x <- clean_text(x)
  x_low <- str_to_lower(x)
  
  case_when(
    is.na(x_low) ~ "No",
    x_low %in% c("yes", "y", "true", "1", "o-galnac", "ogalnac") ~ "Yes",
    TRUE ~ "No"
  )
}

classify_core <- function(core, note, peptide) {
  core <- clean_text(core)
  note <- clean_text(note)
  peptide <- clean_text(peptide)
  
  x <- paste(core, note, peptide, sep = " ")
  x <- str_to_lower(x)
  
  case_when(
    str_detect(x, "core\\s*4|core4") ~ "Core 4",
    str_detect(x, "core\\s*3|core3") ~ "Core 3",
    str_detect(x, "core\\s*2|core2") ~ "Core 2",
    str_detect(x, "core\\s*1|core1") ~ "Core 1",
    str_detect(x, "\\btn\\b|\\btn-antigen\\b") ~ "Tn",
    TRUE ~ "Unclassified"
  )
}

############################################################
# 3. Read one sheet and extract Normalized Area block
############################################################

read_normalized_area_sheet <- function(sheet_name) {
  message("Reading sheet: ", sheet_name)
  
  raw <- readxl::read_excel(
    path = input_file,
    sheet = sheet_name,
    col_names = FALSE,
    col_types = "text",
    .name_repair = "minimal"
  )
  
  names(raw) <- paste0("col_", seq_len(ncol(raw)))
  
  raw <- raw %>%
    filter(if_any(everything(), ~ !is.na(.x) & .x != ""))
  
  if (nrow(raw) < 3) {
    stop("Sheet has fewer than 3 rows: ", sheet_name)
  }
  
  header_1 <- fill_header_right(as.character(raw[1, ]))
  header_2 <- clean_text(as.character(raw[2, ]))
  
  body <- raw[-c(1, 2), ]
  names(body) <- paste0("col_", seq_len(ncol(body)))
  
  metadata_names <- c(
    "Peptide",
    "Peptide Note",
    "O-GalNAc",
    "Core",
    "Sialylation",
    "Fucosylation",
    "H",
    "N",
    "F",
    "S",
    "X",
    "Precursor Mz",
    "Precursor Charge"
  )
  
  metadata_idx <- which(header_1 %in% metadata_names)
  normalized_idx <- which(header_1 == "Normalized Area")
  
  if (length(normalized_idx) == 0) {
    stop("Could not find 'Normalized Area' columns in sheet: ", sheet_name)
  }
  
  metadata_df <- body[, metadata_idx, drop = FALSE]
  names(metadata_df) <- header_1[metadata_idx]
  names(metadata_df) <- make_unique_names(names(metadata_df))
  
  norm_df <- body[, normalized_idx, drop = FALSE]
  sample_names <- header_2[normalized_idx]
  sample_names <- make_unique_names(sample_names)
  names(norm_df) <- sample_names
  
  norm_df <- norm_df %>%
    mutate(across(everything(), parse_number_flexible))
  
  out <- bind_cols(metadata_df, norm_df)
  
  out <- out %>%
    filter(!is.na(Peptide) & Peptide != "")
  
  needed_cols <- c(
    "Peptide Note",
    "O-GalNAc",
    "Core",
    "Sialylation",
    "Fucosylation",
    "H",
    "N",
    "F",
    "S",
    "X"
  )
  
  for (col in needed_cols) {
    if (!col %in% names(out)) {
      out[[col]] <- NA
    }
  }
  
  for (residue in c("H", "N", "F", "S", "X")) {
    out[[residue]] <- parse_number_flexible(out[[residue]])
  }
  
  sample_cols <- sample_names[sample_names %in% names(out)]
  
  out <- out %>%
    mutate(
      Organ = sheet_name,
      O_GalNAc_Class = to_yes_no(`O-GalNAc`),
      Core_Class = classify_core(Core, `Peptide Note`, Peptide),
      Has_Sialylation = if_else(!is.na(S) & S > 0, "Yes", "No"),
      Has_Fucosylation = if_else(!is.na(F) & F > 0, "Yes", "No")
    )
  
  # Remove annotation columns you do not want carried into the analysis output
  out <- out %>%
    select(
      -any_of(c(
        "Sialylation",
        "Fucosylation",
        "Sialylation_Class",
        "Fucosylation_Class"
      ))
    )
  
  list(
    data = out,
    sample_cols = sample_cols
  )
}

############################################################
# 4. Ratio calculations
############################################################

calculate_ratios_all <- function(df, sample_cols) {
  ratio_df <- df
  
  for (sample in sample_cols) {
    total <- sum(df[[sample]], na.rm = TRUE)
    
    if (is.na(total) || total == 0) {
      ratio_df[[sample]] <- NA_real_
    } else {
      ratio_df[[sample]] <- df[[sample]] / total
    }
  }
  
  ratio_df
}

calculate_ratios_ogalnac <- function(df, sample_cols) {
  og_df <- df %>%
    filter(O_GalNAc_Class == "Yes")
  
  ratio_df <- og_df
  
  for (sample in sample_cols) {
    total <- sum(og_df[[sample]], na.rm = TRUE)
    
    if (is.na(total) || total == 0) {
      ratio_df[[sample]] <- NA_real_
    } else {
      ratio_df[[sample]] <- og_df[[sample]] / total
    }
  }
  
  ratio_df <- ratio_df %>%
    mutate(
      Mean_Ratio = rowMeans(across(all_of(sample_cols)), na.rm = TRUE)
    ) %>%
    arrange(desc(Mean_Ratio))
  
  ratio_df
}

summarise_class_ratios <- function(og_ratio_df, sample_cols, class_col) {
  og_ratio_df %>%
    select(all_of(class_col), all_of(sample_cols)) %>%
    rename(Class = all_of(class_col)) %>%
    mutate(Class = if_else(is.na(Class) | Class == "", "Unclassified", Class)) %>%
    group_by(Class) %>%
    summarise(
      across(all_of(sample_cols), ~ sum(.x, na.rm = TRUE)),
      .groups = "drop"
    )
}

############################################################
# 5. Sheet writing helper
############################################################

write_clean_sheet <- function(wb, sheet_name, df, sample_cols = NULL) {
  sheet_name <- safe_sheet_name(sheet_name)
  
  addWorksheet(wb, sheet_name)
  
  writeData(
    wb,
    sheet = sheet_name,
    x = df,
    startRow = 1,
    startCol = 1
  )
  
  header_style <- createStyle(
    textDecoration = "bold",
    fgFill = "#D9EAF7",
    border = "Bottom",
    halign = "center",
    valign = "center",
    wrapText = TRUE
  )
  
  number_style <- createStyle(
    numFmt = "0.0000",
    valign = "center"
  )
  
  body_style <- createStyle(
    valign = "center"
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
  
  if (!is.null(sample_cols)) {
    numeric_cols <- which(names(df) %in% sample_cols | names(df) == "Mean_Ratio")
    
    if (length(numeric_cols) > 0 && nrow(df) > 0) {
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
  
  freezePane(
    wb,
    sheet = sheet_name,
    firstActiveRow = 2,
    firstActiveCol = 2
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
  
  wide_cols <- which(names(df) %in% c(
    "Peptide",
    "Peptide Note",
    "Precursor Mz",
    "Precursor Charge"
  ))
  
  if (length(wide_cols) > 0) {
    setColWidths(
      wb,
      sheet = sheet_name,
      cols = wide_cols,
      widths = 28
    )
  }
}

############################################################
# 6. Run per input type and save one Excel file per type
############################################################

for (sheet_name in sheets_to_analyze) {
  parsed <- read_normalized_area_sheet(sheet_name)
  
  norm_df <- parsed$data
  sample_cols <- parsed$sample_cols
  
  ratios_all <- calculate_ratios_all(norm_df, sample_cols)
  ratios_ogalnac <- calculate_ratios_ogalnac(norm_df, sample_cols)
  
  core_summary <- summarise_class_ratios(
    ratios_ogalnac,
    sample_cols,
    "Core_Class"
  )
  
  sialylation_overall <- summarise_class_ratios(
    ratios_ogalnac,
    sample_cols,
    "Has_Sialylation"
  )
  
  fucosylation_overall <- summarise_class_ratios(
    ratios_ogalnac,
    sample_cols,
    "Has_Fucosylation"
  )
  
  wb <- createWorkbook()
  
  write_clean_sheet(
    wb,
    "Normalized_Area",
    norm_df,
    sample_cols = sample_cols
  )
  
  write_clean_sheet(
    wb,
    "Ratios_All",
    ratios_all,
    sample_cols = sample_cols
  )
  
  write_clean_sheet(
    wb,
    "Ratios_O_GalNAc",
    ratios_ogalnac,
    sample_cols = c(sample_cols, "Mean_Ratio")
  )
  
  write_clean_sheet(
    wb,
    "Core_Classification",
    core_summary,
    sample_cols = sample_cols
  )
  
  write_clean_sheet(
    wb,
    "Sialylation_Overall",
    sialylation_overall,
    sample_cols = sample_cols
  )
  
  write_clean_sheet(
    wb,
    "Fucosylation_Overall",
    fucosylation_overall,
    sample_cols = sample_cols
  )
  
  output_path <- file.path(
    output_folder,
    paste0(sheet_name, "_OglycanAnalysis.xlsx")
  )
  
  saveWorkbook(wb, output_path, overwrite = TRUE)
  
  message("Saved: ", output_path)
}

message("Done. All files saved in folder: ", output_folder)
})

# ==============================================================================
# STEP 3. Generate classification heatmaps
# ==============================================================================

local({
  files <- c(
    Stomach = file.path(analysis_workbook_dir, "Stomach_OglycanAnalysis.xlsx"),
    Jejunum = file.path(analysis_workbook_dir, "Jejunum_OglycanAnalysis.xlsx"),
    Colon   = file.path(analysis_workbook_dir, "Colon_OglycanAnalysis.xlsx")
  )

  sheet_name <- "Ratios_O_GalNAc"

  if (!all(file.exists(files))) {
    stop(
      "Missing regional O-glycan analysis workbooks:\n",
      paste0(" - ", files[!file.exists(files)], collapse = "\n")
    )
  }

# -------------------------------------------------
# Condition detection
# -------------------------------------------------

get_condition <- function(sample){
  d <- as.character(sample)
  case_when(
    str_detect(d, regex("NIC", ignore_case = TRUE)) ~ "NIC",
    str_detect(d, regex("EIF", ignore_case = TRUE)) ~ "EIF",
    str_detect(d, regex("NM",  ignore_case = TRUE)) ~ "NM",
    TRUE ~ "OTHER"
  )
}

# -------------------------------------------------
# Desired row orders
# -------------------------------------------------

ord_charge <- c("Charged", "Neutral")

ord_fuc_count <- c(
  "0 fucoses",
  "1 fucose",
  "2 fucoses",
  ">2 fucoses"
)

ord_sial_count <- c(
  "0 sialic acids",
  "1 sialic acid",
  "2 sialic acids",
  ">2 sialic acids"
)

ord_sial_type <- c("a2,3", "a2,6")

ord_lacnac <- c(
  "0 LacNAc",
  "1 LacNAc",
  "2 LacNAc",
  ">2 LacNAc"
)

# -------------------------------------------------
# Numeric parsing
# -------------------------------------------------

parse_num <- function(x){
  x <- as.character(x)
  x <- str_replace_all(x, "\\u00A0", " ")
  x <- str_squish(x)
  
  has_comma <- str_detect(x, ",")
  x[has_comma] <- str_replace_all(x[has_comma], "\\.", "")
  x[has_comma] <- str_replace_all(x[has_comma], ",", ".")
  
  suppressWarnings(as.numeric(x))
}

# -------------------------------------------------
# Structure cleaning and composition parsing
# -------------------------------------------------

clean_structure <- function(x){
  x %>%
    as.character() %>%
    str_replace_all("\\u00A0", " ") %>%
    str_squish() %>%
    str_replace(";+$", "") %>%
    str_squish()
}

get_base_composition_name <- function(struct){
  struct %>%
    as.character() %>%
    str_remove("_[A-Za-z]+$") %>%
    str_remove("_\\d+$")
}

extract_count_tag <- function(x, tag = c("H", "N", "F", "S", "X")){
  tag <- match.arg(tag)
  base <- get_base_composition_name(x)
  m <- stringr::str_match(base, paste0(tag, "(\\d+)"))
  out <- suppressWarnings(as.integer(m[, 2]))
  out[is.na(out)] <- 0L
  out
}

get_isomer_suffix <- function(struct){
  m <- str_match(as.character(struct), "_([A-Za-z]+)$")[, 2]
  ifelse(is.na(m), "", m)
}

# -------------------------------------------------
# Classification rules
# -------------------------------------------------

class_charge <- function(S_cnt, F_cnt){
  if_else(S_cnt > 0 | F_cnt > 0, "Charged", "Neutral")
}

class_fuc_count <- function(F_cnt){
  case_when(
    F_cnt == 0 ~ "0 fucoses",
    F_cnt == 1 ~ "1 fucose",
    F_cnt == 2 ~ "2 fucoses",
    F_cnt >  2 ~ ">2 fucoses",
    TRUE ~ "0 fucoses"
  )
}

class_sial_count <- function(S_cnt){
  case_when(
    S_cnt == 0 ~ "0 sialic acids",
    S_cnt == 1 ~ "1 sialic acid",
    S_cnt == 2 ~ "2 sialic acids",
    S_cnt >  2 ~ ">2 sialic acids",
    TRUE ~ "0 sialic acids"
  )
}

# For alpha linkage:
#   - only sialylated structures contribute
#   - S == 1 and suffix "_b" is treated as a2,6
#   - S == 1 and not "_b" is treated as a2,3
#   - S >= 2 contributes to both a2,3 and a2,6
#
# This means a disialylated glycan contributes its full ratio to both
# a2,3 and a2,6. This matches the earlier "Both" logic but split
# into two separate rows.
class_sial_type_long <- function(df){
  
  one <- df %>%
    filter(S_cnt > 0) %>%
    mutate(
      Group = case_when(
        S_cnt == 1 & tolower(Suffix) == "b" ~ "a2,6",
        S_cnt == 1 ~ "a2,3",
        TRUE ~ NA_character_
      )
    ) %>%
    filter(!is.na(Group))
  
  both <- df %>%
    filter(S_cnt >= 2) %>%
    crossing(Group = c("a2,3", "a2,6"))
  
  bind_rows(one, both)
}

# LacNAc count inferred from HexNAc count.
# Assumption:
#   LacNAc count = max(N - 2, 0)
class_lacnac <- function(N_cnt){
  lac <- pmax(N_cnt - 2L, 0L)
  
  case_when(
    lac == 0 ~ "0 LacNAc",
    lac == 1 ~ "1 LacNAc",
    lac == 2 ~ "2 LacNAc",
    lac >  2 ~ ">2 LacNAc",
    TRUE ~ "0 LacNAc"
  )
}

# -------------------------------------------------
# Read one Ratios_O_GalNAc sheet
# -------------------------------------------------

read_ratios_ogalnac <- function(path, region_label){
  
  df <- readxl::read_excel(path, sheet = sheet_name)
  names(df) <- stringr::str_trim(names(df))
  
  if (!"Peptide" %in% names(df)) {
    stop("No 'Peptide' column found in: ", path)
  }
  
  df <- df %>%
    mutate(Peptide = clean_structure(Peptide)) %>%
    filter(!is.na(Peptide), Peptide != "", Peptide != "NA")
  
  value_cols <- setdiff(names(df), c("Peptide", "Mean_Ratio", "Organ"))
  value_cols <- value_cols[get_condition(value_cols) != "OTHER"]
  
  if (length(value_cols) == 0) {
    stop("No NM/NIC/EIF sample columns found in: ", path)
  }
  
  long <- df %>%
    rename(Structure = Peptide) %>%
    pivot_longer(
      cols = all_of(value_cols),
      names_to = "Sample",
      values_to = "Value"
    ) %>%
    mutate(
      Value = parse_num(Value),
      Region = region_label,
      Condition = get_condition(Sample),
      Base_Composition = get_base_composition_name(Structure),
      Suffix = get_isomer_suffix(Structure),
      H_cnt = extract_count_tag(Structure, "H"),
      N_cnt = extract_count_tag(Structure, "N"),
      F_cnt = extract_count_tag(Structure, "F"),
      S_cnt = extract_count_tag(Structure, "S"),
      X_cnt = extract_count_tag(Structure, "X")
    ) %>%
    filter(Condition != "OTHER")
  
  long
}

# -------------------------------------------------
# Convert structure-level ratios into classification blocks
#
# Output is SAMPLE-LEVEL summed ratios:
#   Region, Condition, Sample, Block, Group, Value
#
# Example:
#   for each sample, all a2,3 glycan ratios are summed.
# -------------------------------------------------

derive_classification_blocks <- function(long){
  
  annotated <- long %>%
    mutate(
      Charge_Group = class_charge(S_cnt, F_cnt),
      Fuc_Count_Group = class_fuc_count(F_cnt),
      Sial_Count_Group = class_sial_count(S_cnt),
      LacNAc_Group = class_lacnac(N_cnt)
    )
  
  charge <- annotated %>%
    group_by(Region, Condition, Sample, Group = Charge_Group) %>%
    summarise(Value = sum(Value, na.rm = TRUE), .groups = "drop") %>%
    mutate(Block = "Charge")
  
  fuc_count <- annotated %>%
    group_by(Region, Condition, Sample, Group = Fuc_Count_Group) %>%
    summarise(Value = sum(Value, na.rm = TRUE), .groups = "drop") %>%
    mutate(Block = "Fucose count")
  
  sial_count <- annotated %>%
    group_by(Region, Condition, Sample, Group = Sial_Count_Group) %>%
    summarise(Value = sum(Value, na.rm = TRUE), .groups = "drop") %>%
    mutate(Block = "Sialic count")
  
  sial_type <- class_sial_type_long(annotated) %>%
    group_by(Region, Condition, Sample, Group) %>%
    summarise(Value = sum(Value, na.rm = TRUE), .groups = "drop") %>%
    mutate(Block = "Sialylation Type")
  
  lacnac <- annotated %>%
    group_by(Region, Condition, Sample, Group = LacNAc_Group) %>%
    summarise(Value = sum(Value, na.rm = TRUE), .groups = "drop") %>%
    mutate(Block = "LacNAc")
  
  bind_rows(
    charge,
    fuc_count,
    sial_count,
    sial_type,
    lacnac
  ) %>%
    select(Region, Condition, Sample, Block, Group, Value)
}

# -------------------------------------------------
# Ensure all desired groups exist
# -------------------------------------------------

complete_groups <- function(df_block, desired_order){
  key <- df_block %>%
    distinct(Region, Condition, Block)
  
  full <- tidyr::crossing(key, Group = desired_order)
  
  full %>%
    left_join(df_block, by = c("Region", "Condition", "Block", "Group")) %>%
    mutate(Value = replace_na(Value, 0))
}

# -------------------------------------------------
# Pick preferred condition if present; else fallback
# -------------------------------------------------

pick_condition <- function(df_region, preferred){
  have <- sort(unique(df_region$Condition))
  have <- have[have %in% c("NM", "NIC", "EIF")]
  
  hit <- preferred[preferred %in% have]
  
  if (length(hit) > 0) return(hit[1])
  if (length(have) > 0) return(have[1])
  
  return(NA_character_)
}

# -------------------------------------------------
# Auto-scale to percent only if values look like fractions
# Used only for plotting, not for Excel raw-ratio export.
# -------------------------------------------------

ensure_percent_scale <- function(x){
  mx <- suppressWarnings(max(x, na.rm = TRUE))
  if (is.finite(mx) && mx <= 1.2) return(x * 100)
  x
}

# -------------------------------------------------
# Unique row IDs + display labels
# -------------------------------------------------

row_id <- function(block, group){
  case_when(
    block == "Charge"            ~ paste0("CHG__", group),
    block == "Fucose count"      ~ paste0("FNUM__", group),
    block == "Sialic count"      ~ paste0("SNUM__", group),
    block == "Sialylation Type"  ~ paste0("STYP__", group),
    block == "LacNAc"            ~ paste0("LAC__", group),
    TRUE                         ~ paste0("X__", group)
  )
}

pretty_label <- function(rowid){
  case_when(
    str_starts(rowid, "CHG__")    ~ str_remove(rowid, "^CHG__"),
    str_starts(rowid, "FNUM__")   ~ str_remove(rowid, "^FNUM__"),
    str_starts(rowid, "SNUM__")   ~ str_remove(rowid, "^SNUM__"),
    str_starts(rowid, "STYP__")   ~ str_remove(rowid, "^STYP__"),
    str_starts(rowid, "LAC__")    ~ str_remove(rowid, "^LAC__"),
    str_starts(rowid, "__BREAK")  ~ "",
    TRUE ~ rowid
  )
}

pretty_col_label <- function(colid){
  case_when(
    str_starts(colid, "__GAPCOL") ~ "",
    TRUE ~ colid
  )
}

safe_col_label_excel <- function(colid){
  case_when(
    colid == "__GAPCOL1__" ~ "Blank_1",
    colid == "__GAPCOL2__" ~ "Blank_2",
    TRUE ~ pretty_col_label(colid)
  )
}

# -------------------------------------------------
# Row order with breaks
# -------------------------------------------------

row_order <- c(
  paste0("CHG__",  ord_charge),
  "__BREAK1__",
  paste0("FNUM__", ord_fuc_count),
  "__BREAK2__",
  paste0("SNUM__", ord_sial_count),
  "__BREAK3__",
  paste0("STYP__", ord_sial_type),
  "__BREAK4__",
  paste0("LAC__",  ord_lacnac)
)

break_levels <- row_order[str_detect(row_order, "^__BREAK")]

# -------------------------------------------------
# Z-score within row across columns
# -------------------------------------------------

zscore_wide_by_row <- function(wide_df, row_col = "RowLabel"){
  
  cols <- setdiff(names(wide_df), row_col)
  
  mat <- as.matrix(wide_df[, cols, drop = FALSE])
  storage.mode(mat) <- "double"
  
  for (i in seq_len(nrow(mat))){
    v <- mat[i, ]
    
    if (all(is.na(v))) next
    
    m <- mean(v, na.rm = TRUE)
    s <- sd(v, na.rm = TRUE)
    
    if (is.na(s) || s == 0){
      mat[i, ] <- 0
    } else {
      mat[i, ] <- (v - m) / s
    }
  }
  
  out <- as.data.frame(mat)
  out[[row_col]] <- wide_df[[row_col]]
  out
}

# -------------------------------------------------
# Wide helper
# -------------------------------------------------

make_wide_numeric <- function(long_df){
  long_df %>%
    group_by(RowLabel, Column) %>%
    summarise(Value = mean(Value, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(
      names_from  = Column,
      values_from = Value,
      values_fn   = mean,
      values_fill = NA_real_
    )
}

# -------------------------------------------------
# Insert empty gap columns between organs for 6-col heatmap
# -------------------------------------------------

add_gap_columns_6col <- function(long_df, cols6){
  
  cols8 <- c(
    cols6[1], cols6[2],
    "__GAPCOL1__",
    cols6[3], cols6[4],
    "__GAPCOL2__",
    cols6[5], cols6[6]
  )
  
  gap_df <- tidyr::crossing(
    RowLabel = unique(long_df$RowLabel),
    Column   = c("__GAPCOL1__", "__GAPCOL2__")
  ) %>%
    mutate(Value = NA_real_)
  
  list(
    df   = bind_rows(long_df, gap_df),
    cols = cols8
  )
}

# -------------------------------------------------
# Plot heatmap
# -------------------------------------------------

plot_heatmap <- function(long_df, row_order, col_order, title, mode = c("percent", "zscore")){
  
  mode <- match.arg(mode)
  
  dfp <- long_df %>%
    mutate(Value = as.numeric(Value))
  
  row_lvls <- unique(row_order)
  col_lvls <- unique(col_order)
  
  y_labels <- setNames(vapply(row_lvls, pretty_label, character(1)), row_lvls)
  x_labels <- setNames(vapply(col_lvls, pretty_col_label, character(1)), col_lvls)
  
  if (mode == "percent"){
    
    fill_scale <- scale_fill_viridis_c(
      option   = "inferno",
      direction = 1,
      na.value = NA,
      name     = "%"
    )
    
    p <- dfp %>%
      mutate(
        RowLabel = factor(RowLabel, levels = row_lvls),
        Column   = factor(Column,   levels = col_lvls)
      ) %>%
      ggplot(aes(x = Column, y = RowLabel, fill = Value)) +
      geom_tile() +
      fill_scale +
      scale_y_discrete(labels = y_labels) +
      scale_x_discrete(labels = x_labels) +
      coord_fixed() +
      theme_minimal(base_size = 8) +
      theme(
        axis.title  = element_blank(),
        axis.text.x = element_text(
          angle = 90,
          hjust = 1,
          vjust = 0.5,
          face = "bold",
          size = 10
        ),
        axis.text.y = element_text(size = 10),
        panel.grid  = element_blank(),
        legend.position = "right",
        plot.title  = element_text(hjust = 0.5, face = "bold", size = 12)
      ) +
      labs(title = title)
    
    return(p)
  }
  
  # Z-score with exact zero in grey
  eps <- 1e-12
  
  df0 <- dfp %>%
    filter(!is.na(Value) & abs(Value) <= eps)
  
  dfNZ <- dfp %>%
    filter(is.na(Value) | abs(Value) > eps)
  
  fill_scale <- scale_fill_viridis_c(
    option   = "inferno",
    direction = 1,
    limits   = c(-2, 2),
    breaks   = c(-2, -1, 0, 1, 2),
    oob      = scales::squish,
    na.value = NA,
    name     = "Z"
  )
  
  dfNZ %>%
    mutate(
      RowLabel = factor(RowLabel, levels = row_lvls),
      Column   = factor(Column,   levels = col_lvls)
    ) %>%
    ggplot(aes(x = Column, y = RowLabel)) +
    geom_tile(
      data = df0 %>%
        mutate(
          RowLabel = factor(RowLabel, levels = row_lvls),
          Column   = factor(Column,   levels = col_lvls)
        ),
      fill = "#E6E6E6"
    ) +
    geom_tile(aes(fill = Value)) +
    fill_scale +
    scale_y_discrete(labels = y_labels) +
    scale_x_discrete(labels = x_labels) +
    coord_fixed() +
    theme_minimal(base_size = 8) +
    theme(
      axis.title  = element_blank(),
      axis.text.x = element_text(
        angle = 90,
        hjust = 1,
        vjust = 0.5,
        face = "bold",
        size = 10
      ),
      axis.text.y = element_text(size = 10),
      panel.grid  = element_blank(),
      legend.position = "right",
      plot.title  = element_text(hjust = 0.5, face = "bold", size = 12)
    ) +
    labs(title = title)
}

# -------------------------------------------------
# Excel helper
# -------------------------------------------------

to_excel_wide <- function(long_df, row_order, col_order, value_name = "Mean_sample_summed_ratio"){
  
  row_labels <- tibble(
    RowLabel = row_order,
    Display_Label = vapply(row_order, pretty_label, character(1)),
    Row_Order = seq_along(row_order)
  )
  
  col_labels <- tibble(
    Column = col_order,
    Display_Column = vapply(col_order, safe_col_label_excel, character(1)),
    Column_Order = seq_along(col_order)
  )
  
  long_df %>%
    mutate(
      RowLabel = as.character(RowLabel),
      Column = as.character(Column)
    ) %>%
    group_by(RowLabel, Column) %>%
    summarise(!!value_name := mean(Value, na.rm = TRUE), .groups = "drop") %>%
    left_join(row_labels, by = "RowLabel") %>%
    left_join(col_labels, by = "Column") %>%
    arrange(Row_Order, Column_Order) %>%
    select(Row_Order, Display_Label, Column_Order, Display_Column, !!value_name) %>%
    pivot_wider(
      names_from = Display_Column,
      values_from = !!value_name
    ) %>%
    arrange(Row_Order) %>%
    select(-Row_Order)
}

# ===============================================================
# READ ALL FILES
# ===============================================================

structure_long <- purrr::imap_dfr(files, function(path, region_label){
  read_ratios_ogalnac(path, region_label)
})

# Sample-level summed ratios by class
all_long <- derive_classification_blocks(structure_long)

# -------------------------------------------------
# Raw grouped mean and plotting values
#
# avg_raw:
#   mean of sample-level summed ratios.
#   This is what is exported to Excel.
#
# avg_plot:
#   percent-scaled version used for heatmaps only, if data are fractions.
# -------------------------------------------------

avg_raw <- all_long %>%
  filter(Condition != "OTHER") %>%
  group_by(Region, Condition, Block, Group) %>%
  summarise(Value = mean(Value, na.rm = TRUE), .groups = "drop")

avg_plot <- avg_raw %>%
  mutate(Value = ensure_percent_scale(Value))

# -------------------------------------------------
# Complete requested groups only
# -------------------------------------------------

avg2_raw <- bind_rows(
  avg_raw %>%
    filter(Block == "Charge") %>%
    complete_groups(ord_charge),
  
  avg_raw %>%
    filter(Block == "Fucose count") %>%
    complete_groups(ord_fuc_count),
  
  avg_raw %>%
    filter(Block == "Sialic count") %>%
    complete_groups(ord_sial_count),
  
  avg_raw %>%
    filter(Block == "Sialylation Type", Group %in% ord_sial_type) %>%
    complete_groups(ord_sial_type),
  
  avg_raw %>%
    filter(Block == "LacNAc") %>%
    complete_groups(ord_lacnac)
) %>%
  mutate(RowLabel = row_id(Block, Group))

avg2 <- bind_rows(
  avg_plot %>%
    filter(Block == "Charge") %>%
    complete_groups(ord_charge),
  
  avg_plot %>%
    filter(Block == "Fucose count") %>%
    complete_groups(ord_fuc_count),
  
  avg_plot %>%
    filter(Block == "Sialic count") %>%
    complete_groups(ord_sial_count),
  
  avg_plot %>%
    filter(Block == "Sialylation Type", Group %in% ord_sial_type) %>%
    complete_groups(ord_sial_type),
  
  avg_plot %>%
    filter(Block == "LacNAc") %>%
    complete_groups(ord_lacnac)
) %>%
  mutate(RowLabel = row_id(Block, Group))

# ===============================================================
# HEATMAP A: 3 columns
# ===============================================================

st_cond3 <- pick_condition(avg2 %>% filter(Region == "Stomach"), c("NIC", "EIF"))
je_cond3 <- pick_condition(avg2 %>% filter(Region == "Jejunum"), c("EIF", "NIC"))
co_cond3 <- pick_condition(avg2 %>% filter(Region == "Colon"),   c("EIF", "NIC"))

cols3 <- c(
  paste0("Stomach ", st_cond3),
  paste0("Jejunum ", je_cond3),
  paste0("Colon ",   co_cond3)
)

hm3 <- avg2 %>%
  filter(
    (Region == "Stomach" & Condition == st_cond3) |
      (Region == "Jejunum" & Condition == je_cond3) |
      (Region == "Colon"   & Condition == co_cond3)
  ) %>%
  mutate(Column = paste0(Region, " ", Condition)) %>%
  select(Column, RowLabel, Value)

hm3_raw <- avg2_raw %>%
  filter(
    (Region == "Stomach" & Condition == st_cond3) |
      (Region == "Jejunum" & Condition == je_cond3) |
      (Region == "Colon"   & Condition == co_cond3)
  ) %>%
  mutate(Column = paste0(Region, " ", Condition)) %>%
  select(Column, RowLabel, Value)

break_rows3 <- tibble(
  RowLabel = rep(break_levels, each = length(cols3)),
  Column   = rep(cols3, times = length(break_levels)),
  Value    = NA_real_
)

hm3_final <- bind_rows(hm3, break_rows3)
hm3_raw_final <- bind_rows(hm3_raw, break_rows3)

p3_pct <- plot_heatmap(
  hm3_final,
  row_order = rev(row_order),
  col_order = cols3,
  title     = paste0(
    "Classifications (Percent) — ",
    cols3[1], " | ", cols3[2], " | ", cols3[3]
  ),
  mode      = "percent"
)

wide3   <- make_wide_numeric(hm3_final)
wide3_z <- zscore_wide_by_row(wide3, row_col = "RowLabel")

hm3_z <- wide3_z %>%
  pivot_longer(
    cols = -RowLabel,
    names_to = "Column",
    values_to = "Value"
  )

p3_z <- plot_heatmap(
  hm3_z,
  row_order = rev(row_order),
  col_order = cols3,
  title     = paste0(
    "Classifications (Z-score) — ",
    cols3[1], " | ", cols3[2], " | ", cols3[3]
  ),
  mode      = "zscore"
)

# ===============================================================
# HEATMAP B: 6 columns + 2 blank gap columns
# ===============================================================

sec_st <- pick_condition(avg2 %>% filter(Region == "Stomach"), c("NIC", "EIF"))
sec_je <- pick_condition(avg2 %>% filter(Region == "Jejunum"), c("EIF", "NIC"))
sec_co <- pick_condition(avg2 %>% filter(Region == "Colon"),   c("EIF", "NIC"))

cols6 <- c(
  "Stomach NM", paste0("Stomach ", sec_st),
  "Jejunum NM", paste0("Jejunum ", sec_je),
  "Colon NM",   paste0("Colon ",   sec_co)
)

hm6 <- avg2 %>%
  filter(
    (Region == "Stomach" & Condition %in% c("NM", sec_st)) |
      (Region == "Jejunum" & Condition %in% c("NM", sec_je)) |
      (Region == "Colon"   & Condition %in% c("NM", sec_co))
  ) %>%
  mutate(Column = paste0(Region, " ", Condition)) %>%
  select(Column, RowLabel, Value)

hm6_raw <- avg2_raw %>%
  filter(
    (Region == "Stomach" & Condition %in% c("NM", sec_st)) |
      (Region == "Jejunum" & Condition %in% c("NM", sec_je)) |
      (Region == "Colon"   & Condition %in% c("NM", sec_co))
  ) %>%
  mutate(Column = paste0(Region, " ", Condition)) %>%
  select(Column, RowLabel, Value)

break_rows6 <- tibble(
  RowLabel = rep(break_levels, each = length(cols6)),
  Column   = rep(cols6, times = length(break_levels)),
  Value    = NA_real_
)

hm6_final <- bind_rows(hm6, break_rows6)
hm6_raw_final <- bind_rows(hm6_raw, break_rows6)

gap_res <- add_gap_columns_6col(hm6_final, cols6)
hm6_gap <- gap_res$df
cols8   <- gap_res$cols

gap_res_raw <- add_gap_columns_6col(hm6_raw_final, cols6)
hm6_raw_gap <- gap_res_raw$df

p6_pct <- plot_heatmap(
  hm6_gap,
  row_order = rev(row_order),
  col_order = cols8,
  title     = "Classifications (Percent) — 6-column layout (with organ column breaks)",
  mode      = "percent"
)

wide6   <- make_wide_numeric(hm6_gap)
wide6_z <- zscore_wide_by_row(wide6, row_col = "RowLabel")

hm6_z <- wide6_z %>%
  pivot_longer(
    cols = -RowLabel,
    names_to = "Column",
    values_to = "Value"
  )

p6_z <- plot_heatmap(
  hm6_z,
  row_order = rev(row_order),
  col_order = cols8,
  title     = "Classifications (Z-score) — 6-column layout (with organ column breaks)",
  mode      = "zscore"
)

# ===============================================================
# EXPORT HEATMAPS
# ===============================================================

base_dir <- classification_heatmap_dir
dir.create(base_dir, showWarnings = FALSE)
dir.create(file.path(base_dir, "Percent"), showWarnings = FALSE)
dir.create(file.path(base_dir, "Zscore"),  showWarnings = FALSE)

save_png <- function(folder, name, plot, w, h){
  ggsave(
    filename = file.path(base_dir, folder, name),
    plot     = plot,
    width    = w,
    height   = h,
    dpi      = 600
  )
}

save_png("Percent", "Classifications_3col_Percent.png", p3_pct, w = 4.8, h = 6.8)
save_png("Zscore",  "Classifications_3col_Zscore.png",  p3_z,   w = 4.8, h = 6.8)

save_png("Percent", "Classifications_6col_Percent.png", p6_pct, w = 9.4, h = 6.8)
save_png("Zscore",  "Classifications_6col_Zscore.png",  p6_z,   w = 9.4, h = 6.8)

# ===============================================================
# EXPORT EXCEL VALUES USED FOR HEATMAPS
#
# Excel exports RAW grouped mean of sample-level summed ratios.
# It does NOT export percent-scaled values and does NOT export z-scores.
# ===============================================================

hm3_raw_wide <- to_excel_wide(
  hm3_raw_final,
  row_order = rev(row_order),
  col_order = cols3,
  value_name = "Mean_sample_summed_ratio"
)

hm6_raw_wide <- to_excel_wide(
  hm6_raw_gap,
  row_order = rev(row_order),
  col_order = cols8,
  value_name = "Mean_sample_summed_ratio"
)

hm3_raw_long <- hm3_raw_final %>%
  mutate(
    Display_Label = vapply(RowLabel, pretty_label, character(1)),
    Display_Column = vapply(Column, safe_col_label_excel, character(1)),
    Heatmap = "3-column raw grouped mean"
  ) %>%
  select(Heatmap, RowLabel, Display_Label, Column, Display_Column, Value)

hm6_raw_long <- hm6_raw_gap %>%
  mutate(
    Display_Label = vapply(RowLabel, pretty_label, character(1)),
    Display_Column = vapply(Column, safe_col_label_excel, character(1)),
    Heatmap = "6-column raw grouped mean"
  ) %>%
  select(Heatmap, RowLabel, Display_Label, Column, Display_Column, Value)

sample_level_summed_ratios <- all_long %>%
  arrange(Region, Condition, Sample, Block, Group) %>%
  select(Region, Condition, Sample, Block, Group, Value)

grouped_mean_raw_all <- avg2_raw %>%
  mutate(
    Display_Label = vapply(RowLabel, pretty_label, character(1))
  ) %>%
  arrange(Region, Condition, Block, Group) %>%
  select(Region, Condition, Block, Group, Display_Label, Value)

plot_values_percent_scaled <- avg2 %>%
  mutate(
    Display_Label = vapply(RowLabel, pretty_label, character(1))
  ) %>%
  arrange(Region, Condition, Block, Group) %>%
  select(Region, Condition, Block, Group, Display_Label, Value)

structure_level_input <- structure_long %>%
  select(
    Region, Condition, Sample, Structure, Base_Composition,
    H_cnt, N_cnt, F_cnt, S_cnt, X_cnt, Suffix, Value
  ) %>%
  arrange(Region, Condition, Sample, Structure)

write_xlsx(
  list(
    HM3_RawMeanSummedRatios_Wide = hm3_raw_wide,
    HM6_RawMeanSummedRatios_Wide = hm6_raw_wide,
    HM3_RawMeanSummedRatios_Long = hm3_raw_long,
    HM6_RawMeanSummedRatios_Long = hm6_raw_long,
    Sample_Level_Summed_Ratios = sample_level_summed_ratios,
    Grouped_Mean_Raw_All = grouped_mean_raw_all,
    Plot_Values_PercentScaled = plot_values_percent_scaled,
    Structure_Level_Input = structure_level_input
  ),
  path = file.path(base_dir, "Classification_heatmap_values.xlsx")
)

message("Done! Saved to: ", normalizePath(base_dir))
message("Excel raw values: ", normalizePath(file.path(base_dir, "Classification_heatmap_values.xlsx")))
message("3-col columns used: ", paste(cols3, collapse = " | "))
message("6-col columns used with blanks: ", paste(cols8, collapse = " | "))
})

# ==============================================================================
# STEP 4. Generate manuscript-used structure-level heatmaps and PCA plots
# ==============================================================================

# -------------------------------------------------
# Input files
# -------------------------------------------------

files <- c(
  Stomach = file.path(analysis_workbook_dir, "Stomach_OglycanAnalysis.xlsx"),
  Jejunum = file.path(analysis_workbook_dir, "Jejunum_OglycanAnalysis.xlsx"),
  Colon   = file.path(analysis_workbook_dir, "Colon_OglycanAnalysis.xlsx")
)

sheet_name <- "Ratios_O_GalNAc"

# -------------------------------------------------
# Output folders
# -------------------------------------------------

base_dir <- structure_heatmap_dir
folders  <- c("Clustered_Log10")

for (f in folders){
  dir.create(file.path(base_dir, f), recursive = TRUE, showWarnings = FALSE)
}

pca_dir <- pca_output_dir
dir.create(pca_dir, showWarnings = FALSE, recursive = TRUE)

# -------------------------------------------------
# Heatmap colour settings
# -------------------------------------------------
# Change these palettes later if you want different colours.
# Examples:
#   heatmap_colours_raw <- c("#F7FBFF", "#6BAED6", "#08306B")
#   heatmap_colours_log <- c("#F7FBFF", "#FDB863", "#B2182B")
#   heatmap_colours_zscore <- c("#08306B", "#D9D9D9", "#99000D")

heatmap_colours_raw        <- viridis::inferno(256)
heatmap_colours_log        <- viridis::inferno(256)
heatmap_colours_zscore     <- viridis::inferno(256)
heatmap_colours_percentage <- viridis::inferno(256)

heatmap_na_colour <- "white"

# Settings for the clustered_percentage heatmaps.
# These heatmaps use the original glycan relative abundance (%) values.
# Change these if you later want a different display range.
percentage_heatmap_limits <- c(0, 0.4)
percentage_heatmap_breaks <- c(0, 0.1, 0.2, 0.3, 0.4)

# The input Ratios are fractions from 0 to 1.
# For the log2/log10 and clustered_percentage heatmaps, values are converted to percentages first:
#   Ratio_percent = Ratio * 100
# Example: 0.004 becomes 0.4%.
#
# Pseudocount used only for log2/log10 heatmaps so that zero values can be plotted.
# Keep this small relative to your percentage values.
log_heatmap_pseudocount <- 1e-6

# FALSE = keep the same clustered order as the original relative-abundance heatmaps.
# TRUE  = calculate clustering separately on the log2/log10-transformed values.
cluster_log_heatmaps_on_log_values <- FALSE

# -------------------------------------------------
# Monosaccharide residue masses
#   Used only to order glycans.
#   2-AB is not added because it is constant and does not affect order.
# -------------------------------------------------

mass_Hex    <- 162.0528234315
mass_HexNAc <- 203.0793725330
mass_Fuc    <- 146.0579088090
mass_NeuAc  <- 291.0954165060
mass_Xyl    <- 132.0422587450

calc_glycan_mass <- function(H, N, F, S, X){
  H * mass_Hex +
    N * mass_HexNAc +
    F * mass_Fuc +
    S * mass_NeuAc +
    X * mass_Xyl
}

# -------------------------------------------------
# Helpers
# -------------------------------------------------

parse_num <- function(x){
  x <- as.character(x)
  x <- str_replace_all(x, "\\u00A0", " ")
  x <- str_squish(x)
  
  has_comma <- str_detect(x, ",")
  x[has_comma] <- str_replace_all(x[has_comma], "\\.", "")
  x[has_comma] <- str_replace_all(x[has_comma], ",", ".")
  
  suppressWarnings(as.numeric(x))
}

first_non_na <- function(x){
  x <- x[!is.na(x) & x != ""]
  if (length(x) == 0) return(NA)
  x[1]
}

clean_structure <- function(x){
  x %>%
    as.character() %>%
    str_replace_all("\\u00A0", " ") %>%
    str_squish() %>%
    str_replace(";+$", "") %>%
    str_squish()
}

# Remove isomer suffix only for composition parsing.
# Examples:
#   H1N1S1_a -> H1N1S1
#   H2N2_b   -> H2N2
#   H1N1F1   -> H1N1F1
get_base_composition_name <- function(struct){
  struct %>%
    as.character() %>%
    str_remove("_[A-Za-z]+$") %>%
    str_remove("_\\d+$")
}

extract_count <- function(struct, symbol){
  base <- get_base_composition_name(struct)
  pattern <- paste0(symbol, "([0-9]+)")
  val <- str_match(base, pattern)[, 2]
  val <- suppressWarnings(as.numeric(val))
  replace_na(val, 0)
}

get_condition <- function(sample){
  case_when(
    str_detect(sample, regex("NIC", ignore_case = TRUE)) ~ "NIC",
    str_detect(sample, regex("EIF", ignore_case = TRUE)) ~ "EIF",
    str_detect(sample, regex("NM",  ignore_case = TRUE)) ~ "NM",
    TRUE ~ "OTHER"
  )
}

get_code <- function(cond){
  case_when(
    cond == "NM" ~ "N",
    cond %in% c("NIC", "EIF") ~ "D",
    TRUE ~ NA_character_
  )
}

get_fs_class <- function(struct){
  base <- get_base_composition_name(struct)
  hasF <- str_detect(base, "F[0-9]+")
  hasS <- str_detect(base, "S[0-9]+")
  
  case_when(
    hasF & hasS  ~ "F+S",
    hasF & !hasS ~ "F_only",
    !hasF & hasS ~ "S_only",
    TRUE         ~ "None"
  )
}

fs_levels <- c("F_only", "S_only", "F+S", "None")

extract_patient_region <- function(region, raw_sample_vec){
  
  raw_sample_vec <- as.character(raw_sample_vec)
  
  if (region == "Jejunum") {
    return(rep("84", length(raw_sample_vec)))
  }
  
  lead <- str_match(raw_sample_vec, "^\\s*([0-9]{2,4})")[,2]
  out  <- rep(NA_character_, length(raw_sample_vec))
  
  if (region == "Stomach") {
    last2 <- ifelse(!is.na(lead), str_sub(lead, -2), NA_character_)
    out <- ifelse(last2 %in% c("71", "72"), last2,
                  ifelse(lead %in% c("71", "72"), lead, NA_character_))
    return(out)
  }
  
  if (region == "Colon") {
    out <- ifelse(lead %in% c("96", "125"), lead, NA_character_)
    return(out)
  }
  
  out
}

# -------------------------------------------------
# Read one region file
# -------------------------------------------------

read_one_region <- function(path, region_label){
  
  df <- read_excel(path, sheet = sheet_name)
  
  if (!"Peptide" %in% names(df)) {
    stop("No 'Peptide' column found in file: ", path)
  }
  
  df <- df %>%
    mutate(
      Peptide = clean_structure(Peptide)
    ) %>%
    filter(!is.na(Peptide), Peptide != "", Peptide != "NA")
  
  # Keep only sample columns with NM, NIC or EIF in the column name.
  # This automatically excludes Mean_Ratio and blank columns.
  value_cols <- names(df)[names(df) != "Peptide"]
  value_cols <- value_cols[get_condition(value_cols) != "OTHER"]
  
  if (length(value_cols) == 0) {
    stop("No NM/NIC/EIF sample columns found in file: ", path)
  }
  
  df_long <- df %>%
    rename(Structure = Peptide) %>%
    pivot_longer(
      cols = all_of(value_cols),
      names_to = "Sample",
      values_to = "Ratio"
    ) %>%
    mutate(
      Ratio = parse_num(Ratio),
      Region = region_label,
      Condition = get_condition(Sample),
      Code = get_code(Condition),
      Patient = extract_patient_region(region_label, Sample),
      H = extract_count(Structure, "H"),
      N = extract_count(Structure, "N"),
      F = extract_count(Structure, "F"),
      S = extract_count(Structure, "S"),
      X = extract_count(Structure, "X"),
      Calc_Mass = calc_glycan_mass(H, N, F, S, X),
      Base_Composition = get_base_composition_name(Structure)
    ) %>%
    filter(!is.na(Condition), Condition != "OTHER")
  
  df_long
}

# -------------------------------------------------
# Read all region files
# -------------------------------------------------

all_long <- imap_dfr(files, function(path, region_label){
  read_one_region(path, region_label)
})

# -------------------------------------------------
# Glycan numbering by calculated mass
# -------------------------------------------------

glycan_key <- all_long %>%
  distinct(
    Structure, Base_Composition,
    H, N, F, S, X, Calc_Mass
  ) %>%
  mutate(
    FS_Class = get_fs_class(Structure),
    Composition = paste0(
      "H", H,
      "N", N,
      ifelse(F > 0, paste0("F", F), ""),
      ifelse(S > 0, paste0("S", S), ""),
      ifelse(X > 0, paste0("X", X), "")
    )
  ) %>%
  arrange(Calc_Mass, H, N, F, S, X, Structure) %>%
  mutate(
    Glycan_Number = row_number(),
    Glycan_Label  = as.character(Glycan_Number)
  ) %>%
  select(
    Glycan_Number, Glycan_Label, Structure, Base_Composition,
    Composition, Calc_Mass, FS_Class, H, N, F, S, X
  )

glycan_number_order <- glycan_key %>%
  arrange(Glycan_Number) %>%
  pull(Glycan_Label)

all_long_numbered <- all_long %>%
  left_join(
    glycan_key %>% select(
      Structure, Glycan_Number, Glycan_Label,
      Base_Composition, Composition, Calc_Mass, FS_Class
    ),
    by = "Structure"
  )

all_avg <- all_long_numbered %>%
  group_by(Region, Condition, Code, Patient, Structure, Glycan_Number, Glycan_Label) %>%
  summarise(Ratio = mean(Ratio, na.rm = TRUE), .groups = "drop") %>%
  filter(!is.na(Structure), Structure != "NA", !is.na(Glycan_Label)) %>%
  mutate(Glycan_Label = factor(Glycan_Label, levels = glycan_number_order))

# -------------------------------------------------
# Cluster structure order
# -------------------------------------------------

get_struct_cluster_order <- function(df, row_label_col = "RowLabel"){
  
  wide <- df %>%
    select(Glycan_Label, !!sym(row_label_col), Ratio) %>%
    mutate(Glycan_Label = as.character(Glycan_Label)) %>%
    pivot_wider(
      names_from   = Glycan_Label,
      values_from  = Ratio,
      names_repair = "unique"
    )
  
  mat <- as.matrix(wide[, setdiff(names(wide), row_label_col), drop = FALSE])
  rownames(mat) <- wide[[row_label_col]]
  mat[is.na(mat)] <- 0
  
  if (ncol(mat) == 0) return(character(0))
  if (ncol(mat) == 1) return(colnames(mat))
  
  hc <- hclust(dist(t(mat)))
  colnames(mat)[hc$order]
}

# -------------------------------------------------
# Z-score per glycan column
# -------------------------------------------------

zscore_by_structure <- function(df, row_label_col = "RowLabel"){
  
  wide <- df %>%
    select(Glycan_Label, !!sym(row_label_col), Ratio) %>%
    mutate(Glycan_Label = as.character(Glycan_Label)) %>%
    pivot_wider(
      names_from   = Glycan_Label,
      values_from  = Ratio,
      names_repair = "unique"
    )
  
  row_vals <- wide[[row_label_col]]
  struct_names <- setdiff(names(wide), row_label_col)
  
  mat <- as.matrix(wide[, struct_names, drop = FALSE])
  
  if (ncol(mat) == 0){
    wide_z <- wide[, 0, drop = FALSE]
  } else {
    for (j in seq_along(struct_names)){
      v <- mat[, j]
      
      if (all(is.na(v))) {
        mat[, j] <- 0
        next
      }
      
      m <- mean(v, na.rm = TRUE)
      s <- sd(v, na.rm = TRUE)
      
      if (is.na(s) || s == 0){
        mat[, j] <- 0
      } else {
        z <- (v - m) / s
        max_abs <- max(abs(z), na.rm = TRUE)
        
        if (is.na(max_abs) || max_abs == 0){
          mat[, j] <- 0
        } else {
          mat[, j] <- z / max_abs
        }
      }
    }
    
    wide_z <- as.data.frame(mat)
  }
  
  wide_z[[row_label_col]] <- row_vals
  
  wide_z %>%
    pivot_longer(
      cols      = -all_of(row_label_col),
      names_to  = "Glycan_Label",
      values_to = "Ratio"
    )
}

# -------------------------------------------------
# Heatmap plotting
# -------------------------------------------------

plot_heatmap <- function(df, row_order, struct_order = NULL,
                         title = NULL, zscore = FALSE,
                         fill_label = NULL,
                         colour_palette = NULL,
                         fill_limits = NULL,
                         fill_breaks = waiver()){
  
  df2 <- df %>%
    filter(!is.na(Glycan_Label), Glycan_Label != "NA") %>%
    mutate(Glycan_Label = as.character(Glycan_Label))
  
  if (!is.null(struct_order)){
    df2 <- df2 %>%
      mutate(Glycan_Label = factor(Glycan_Label, levels = struct_order))
  } else {
    df2 <- df2 %>%
      mutate(Glycan_Label = factor(Glycan_Label, levels = glycan_number_order))
  }
  
  if (is.null(fill_label)) {
    fill_label <- ifelse(zscore, "Z-score", "Relative abundance")
  }
  
  if (is.null(colour_palette)) {
    colour_palette <- if (zscore) heatmap_colours_zscore else heatmap_colours_raw
  }
  
  if (zscore && is.null(fill_limits)) {
    fill_limits <- c(-1.5, 1.5)
  }
  
  if (zscore && identical(fill_breaks, waiver())) {
    fill_breaks <- c(-1, 0, 1)
  }
  
  scale_fill <- scale_fill_gradientn(
    colours  = colour_palette,
    limits   = fill_limits,
    breaks   = fill_breaks,
    oob      = scales::squish,
    na.value = heatmap_na_colour,
    name     = fill_label
  )
  
  df2 %>%
    mutate(RowLabel = factor(RowLabel, levels = row_order)) %>%
    ggplot(aes(x = Glycan_Label, y = RowLabel, fill = Ratio)) +
    geom_tile() +
    scale_fill +
    coord_fixed() +
    theme_minimal(base_size = 8) +
    theme(
      axis.title  = element_blank(),
      axis.text.x = element_text(
        angle = 90, hjust = 1, vjust = 0.5,
        face  = "bold", size = 10
      ),
      axis.text.y = element_text(size = 9),
      panel.grid  = element_blank(),
      legend.position = "right",
      plot.title  = element_text(hjust = 0.5, face = "bold", size = 12)
    ) +
    labs(title = title)
}

convert_ratio_to_percent <- function(df){
  
  # The glycan Ratio values in the input files are fractions from 0 to 1.
  # This converts them to true percentages before plotting or log-transforming.
  # Example: 0.004 becomes 0.4%.
  df %>%
    mutate(
      Ratio = case_when(
        is.na(Ratio) ~ NA_real_,
        Ratio < 0    ~ NA_real_,
        TRUE         ~ Ratio * 100
      )
    )
}

transform_heatmap_log <- function(df, log_base = c("log2", "log10"),
                                  pseudocount = log_heatmap_pseudocount){
  
  log_base <- match.arg(log_base)
  
  df %>%
    convert_ratio_to_percent() %>%
    mutate(
      Ratio = case_when(
        is.na(Ratio) ~ NA_real_,
        Ratio < 0    ~ NA_real_,
        log_base == "log2"  ~ log2(Ratio + pseudocount),
        log_base == "log10" ~ log10(Ratio + pseudocount),
        TRUE ~ Ratio
      )
    )
}

plot_clustered_log_heatmap <- function(df, row_order, raw_cluster_order,
                                       title, log_base = c("log2", "log10")){
  
  log_base <- match.arg(log_base)
  df_log <- transform_heatmap_log(df, log_base = log_base)
  
  struct_order <- if (cluster_log_heatmaps_on_log_values) {
    get_struct_cluster_order(df_log)
  } else {
    raw_cluster_order
  }
  
  plot_heatmap(
    df_log,
    row_order     = row_order,
    struct_order  = struct_order,
    title         = paste0(title, " (clustered, ", log_base, ")"),
    zscore        = FALSE,
    fill_label    = paste0(log_base, " relative abundance (%)"),
    colour_palette = heatmap_colours_log
  )
}

plot_clustered_percentage_heatmap <- function(df, row_order, raw_cluster_order, title){
  
  df_percent <- convert_ratio_to_percent(df)
  
  plot_heatmap(
    df_percent,
    row_order      = row_order,
    struct_order   = raw_cluster_order,
    title          = paste0(title, " (clustered, percentage)"),
    zscore         = FALSE,
    fill_label     = "Relative abundance (%)",
    colour_palette = heatmap_colours_percentage,
    fill_limits    = percentage_heatmap_limits,
    fill_breaks    = percentage_heatmap_breaks
  )
}

make_order_table <- function(order_vec, order_name){
  
  tibble(
    Heatmap_Order = seq_along(order_vec),
    Glycan_Label = as.character(order_vec),
    Glycan_Number = as.integer(order_vec),
    Order_Name = order_name
  ) %>%
    left_join(glycan_key, by = "Glycan_Number") %>%
    select(
      Order_Name, Heatmap_Order, Glycan_Number, Structure,
      Base_Composition, Composition, Calc_Mass,
      FS_Class, H, N, F, S, X
    )
}

# ===============================================================
# HEATMAP 1: Stomach NIC -> Jejunum EIF -> Colon EIF
# ===============================================================

hm1_df <- all_avg %>%
  filter(
    (Region == "Stomach" & Condition == "NIC") |
      (Region == "Jejunum" & Condition == "EIF") |
      (Region == "Colon"   & Condition == "EIF")
  ) %>%
  group_by(Region, Condition, Glycan_Label) %>%
  summarise(Ratio = mean(Ratio, na.rm = TRUE), .groups = "drop") %>%
  mutate(RowLabel = paste0(Region, " ", Condition))

hm1_rows   <- c("Stomach NIC", "Jejunum EIF", "Colon EIF")
hm1_levels <- rev(hm1_rows)

p_hm1 <- plot_heatmap(
  hm1_df, hm1_levels, glycan_number_order,
  "Stomach NIC – Jejunum EIF – Colon EIF"
)

hm1_clust_order <- get_struct_cluster_order(hm1_df)

p_hm1_clust <- plot_heatmap(
  hm1_df, hm1_levels, hm1_clust_order,
  "Stomach NIC – Jejunum EIF – Colon EIF (clustered)"
)

hm1_df_z <- zscore_by_structure(hm1_df)

p_hm1_clust_z <- plot_heatmap(
  hm1_df_z, hm1_levels, hm1_clust_order,
  "Stomach NIC – Jejunum EIF – Colon EIF (clustered, z-score)",
  zscore = TRUE
)

p_hm1_clust_log2 <- plot_clustered_log_heatmap(
  hm1_df, hm1_levels, hm1_clust_order,
  "Stomach NIC – Jejunum EIF – Colon EIF",
  log_base = "log2"
)

p_hm1_clust_log10 <- plot_clustered_log_heatmap(
  hm1_df, hm1_levels, hm1_clust_order,
  "Stomach NIC – Jejunum EIF – Colon EIF",
  log_base = "log10"
)

p_hm1_clust_percentage <- plot_clustered_percentage_heatmap(
  hm1_df, hm1_levels, hm1_clust_order,
  "Stomach NIC – Jejunum EIF – Colon EIF"
)

# ===============================================================
# HEATMAP 2: Stomach NM -> Jejunum NM -> Colon NM
# ===============================================================

hm2_df <- all_avg %>%
  filter(Condition == "NM") %>%
  group_by(Region, Glycan_Label) %>%
  summarise(Ratio = mean(Ratio, na.rm = TRUE), .groups = "drop") %>%
  mutate(RowLabel = paste0(Region, " NM"))

hm2_rows   <- c("Stomach NM", "Jejunum NM", "Colon NM")
hm2_levels <- rev(hm2_rows)

p_hm2 <- plot_heatmap(
  hm2_df, hm2_levels, glycan_number_order,
  "Stomach NM – Jejunum NM – Colon NM"
)

hm2_clust_order <- get_struct_cluster_order(hm2_df)

p_hm2_clust <- plot_heatmap(
  hm2_df, hm2_levels, hm2_clust_order,
  "Stomach NM – Jejunum NM – Colon NM (clustered)"
)

hm2_df_z <- zscore_by_structure(hm2_df)

p_hm2_clust_z <- plot_heatmap(
  hm2_df_z, hm2_levels, hm2_clust_order,
  "Stomach NM – Jejunum NM – Colon NM (clustered, z-score)",
  zscore = TRUE
)

p_hm2_clust_log2 <- plot_clustered_log_heatmap(
  hm2_df, hm2_levels, hm2_clust_order,
  "Stomach NM – Jejunum NM – Colon NM",
  log_base = "log2"
)

p_hm2_clust_log10 <- plot_clustered_log_heatmap(
  hm2_df, hm2_levels, hm2_clust_order,
  "Stomach NM – Jejunum NM – Colon NM",
  log_base = "log10"
)

p_hm2_clust_percentage <- plot_clustered_percentage_heatmap(
  hm2_df, hm2_levels, hm2_clust_order,
  "Stomach NM – Jejunum NM – Colon NM"
)

# ===============================================================
# HEATMAP 3: selected patients with breaks
# ===============================================================

hm3_pat <- all_avg %>%
  filter(
    (Region == "Stomach" & Condition == "NIC" & Patient %in% c("71", "72")) |
      (Region == "Jejunum" & Condition == "EIF" & Patient == "84") |
      (Region == "Colon" & Condition == "EIF" & Patient %in% c("96", "125"))
  ) %>%
  mutate(
    RowLabel = case_when(
      Patient == "71"  ~ "Pat71 NIC",
      Patient == "72"  ~ "Pat72 NIC",
      Patient == "84"  ~ "Pat84 EIF",
      Patient == "96"  ~ "Pat96 EIF",
      Patient == "125" ~ "Pat125 EIF",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(RowLabel))

all_structs3 <- unique(as.character(hm3_pat$Glycan_Label))

break1 <- tibble(RowLabel = " ",  Glycan_Label = all_structs3, Ratio = NA_real_)
break2 <- tibble(RowLabel = "  ", Glycan_Label = all_structs3, Ratio = NA_real_)

hm3_df <- bind_rows(
  hm3_pat %>%
    group_by(RowLabel, Glycan_Label) %>%
    summarise(Ratio = mean(Ratio, na.rm = TRUE), .groups = "drop"),
  break1,
  break2
)

hm3_rows <- c(
  "Pat71 NIC", "Pat72 NIC",
  " ",
  "Pat84 EIF",
  "  ",
  "Pat96 EIF", "Pat125 EIF"
)
hm3_levels <- rev(hm3_rows)

p_hm3 <- plot_heatmap(
  hm3_df, hm3_levels, glycan_number_order,
  "Selected Patients"
)

hm3_clust_order <- get_struct_cluster_order(hm3_df)

p_hm3_clust <- plot_heatmap(
  hm3_df, hm3_levels, hm3_clust_order,
  "Selected Patients (clustered)"
)

hm3_df_z <- zscore_by_structure(hm3_df)

p_hm3_clust_z <- plot_heatmap(
  hm3_df_z, hm3_levels, hm3_clust_order,
  "Selected Patients (clustered, z-score)",
  zscore = TRUE
)

p_hm3_clust_log2 <- plot_clustered_log_heatmap(
  hm3_df, hm3_levels, hm3_clust_order,
  "Selected Patients",
  log_base = "log2"
)

p_hm3_clust_log10 <- plot_clustered_log_heatmap(
  hm3_df, hm3_levels, hm3_clust_order,
  "Selected Patients",
  log_base = "log10"
)

p_hm3_clust_percentage <- plot_clustered_percentage_heatmap(
  hm3_df, hm3_levels, hm3_clust_order,
  "Selected Patients"
)

# ===============================================================
# HEATMAP 4: all patients with breaks
# ===============================================================

hm4_pat <- all_avg %>%
  filter(
    (Patient == "71"  & Region == "Stomach") |
      (Patient == "72"  & Region == "Stomach") |
      (Patient == "84"  & Region == "Jejunum") |
      (Patient == "96"  & Region == "Colon") |
      (Patient == "125" & Region == "Colon")
  ) %>%
  mutate(RowLabel = paste0("Pat", Patient, " ", Condition))

all_structs4 <- unique(as.character(hm4_pat$Glycan_Label))

b1 <- tibble(RowLabel = " |",  Glycan_Label = all_structs4, Ratio = NA_real_)
b2 <- tibble(RowLabel = " ||", Glycan_Label = all_structs4, Ratio = NA_real_)

hm4_df <- bind_rows(
  hm4_pat %>%
    group_by(RowLabel, Glycan_Label) %>%
    summarise(Ratio = mean(Ratio, na.rm = TRUE), .groups = "drop"),
  b1,
  b2
)

hm4_rows <- c(
  "Pat71 NM", "Pat71 NIC",
  "Pat72 NM", "Pat72 NIC",
  " |",
  "Pat84 NM", "Pat84 EIF",
  " ||",
  "Pat96 NM", "Pat96 EIF",
  "Pat125 NM", "Pat125 EIF"
)
hm4_levels <- rev(hm4_rows)

p_hm4 <- plot_heatmap(
  hm4_df, hm4_levels, glycan_number_order,
  "All Patients"
)

hm4_clust_order <- get_struct_cluster_order(hm4_df)

p_hm4_clust <- plot_heatmap(
  hm4_df, hm4_levels, hm4_clust_order,
  "All Patients (clustered)"
)

hm4_df_z <- zscore_by_structure(hm4_df)

p_hm4_clust_z <- plot_heatmap(
  hm4_df_z, hm4_levels, hm4_clust_order,
  "All Patients (clustered, z-score)",
  zscore = TRUE
)

p_hm4_clust_log2 <- plot_clustered_log_heatmap(
  hm4_df, hm4_levels, hm4_clust_order,
  "All Patients",
  log_base = "log2"
)

p_hm4_clust_log10 <- plot_clustered_log_heatmap(
  hm4_df, hm4_levels, hm4_clust_order,
  "All Patients",
  log_base = "log10"
)

p_hm4_clust_percentage <- plot_clustered_percentage_heatmap(
  hm4_df, hm4_levels, hm4_clust_order,
  "All Patients"
)

# ===============================================================
# HEATMAP 5: Stomach NM/NIC, Jejunum NM/EIF, Colon NM/EIF
# ===============================================================

hm5_df_base <- all_avg %>%
  filter(
    (Region == "Stomach" & Condition %in% c("NM", "NIC")) |
      (Region == "Jejunum" & Condition %in% c("NM", "EIF")) |
      (Region == "Colon"   & Condition %in% c("NM", "EIF"))
  ) %>%
  group_by(Region, Condition, Glycan_Label) %>%
  summarise(Ratio = mean(Ratio, na.rm = TRUE), .groups = "drop") %>%
  mutate(RowLabel = paste0(Region, " ", Condition))

all_structs5 <- unique(as.character(hm5_df_base$Glycan_Label))

break5_1 <- tibble(RowLabel = " |",  Glycan_Label = all_structs5, Ratio = NA_real_)
break5_2 <- tibble(RowLabel = " ||", Glycan_Label = all_structs5, Ratio = NA_real_)

hm5_df <- bind_rows(
  hm5_df_base,
  break5_1,
  break5_2
)

hm5_rows <- c(
  "Stomach NM", "Stomach NIC",
  " |",
  "Jejunum NM", "Jejunum EIF",
  " ||",
  "Colon NM", "Colon EIF"
)
hm5_levels <- rev(hm5_rows)

p_hm5 <- plot_heatmap(
  hm5_df, hm5_levels, glycan_number_order,
  "Stomach / Jejunum / Colon – NM & NIC/EIF"
)

hm5_clust_order <- get_struct_cluster_order(hm5_df)

p_hm5_clust <- plot_heatmap(
  hm5_df, hm5_levels, hm5_clust_order,
  "Stomach / Jejunum / Colon – NM & NIC/EIF (clustered)"
)

hm5_df_z <- zscore_by_structure(hm5_df)

p_hm5_clust_z <- plot_heatmap(
  hm5_df_z, hm5_levels, hm5_clust_order,
  "Stomach / Jejunum / Colon – NM & NIC/EIF (clustered, z-score)",
  zscore = TRUE
)

p_hm5_clust_log2 <- plot_clustered_log_heatmap(
  hm5_df, hm5_levels, hm5_clust_order,
  "Stomach / Jejunum / Colon – NM & NIC/EIF",
  log_base = "log2"
)

p_hm5_clust_log10 <- plot_clustered_log_heatmap(
  hm5_df, hm5_levels, hm5_clust_order,
  "Stomach / Jejunum / Colon – NM & NIC/EIF",
  log_base = "log10"
)

p_hm5_clust_percentage <- plot_clustered_percentage_heatmap(
  hm5_df, hm5_levels, hm5_clust_order,
  "Stomach / Jejunum / Colon – NM & NIC/EIF"
)

# ===============================================================
# HEATMAP 6: HM5 rows, columns grouped by F/S class
# ===============================================================

hm6_struct_order_nocluster <- hm5_df %>%
  filter(
    !is.na(Glycan_Label),
    Glycan_Label != "NA",
    !RowLabel %in% c(" |", " ||")
  ) %>%
  mutate(Glycan_Number = as.integer(as.character(Glycan_Label))) %>%
  left_join(
    glycan_key %>% select(Glycan_Number, FS_Class, Structure),
    by = "Glycan_Number"
  ) %>%
  distinct(Glycan_Label, Glycan_Number, FS_Class, Structure) %>%
  mutate(FS_Class = factor(FS_Class, levels = fs_levels)) %>%
  arrange(FS_Class, Glycan_Number) %>%
  pull(Glycan_Label) %>%
  as.character()

p_hm6 <- plot_heatmap(
  hm5_df, hm5_levels, hm6_struct_order_nocluster,
  "NM & NIC/EIF – structures grouped by F/S class"
)

hm6_struct_order_clustered <- character(0)

for (cls in fs_levels){
  
  sub_order <- glycan_key %>%
    filter(FS_Class == cls) %>%
    pull(Glycan_Label)
  
  sub_df <- hm5_df %>%
    filter(
      !is.na(Glycan_Label),
      Glycan_Label != "NA",
      !RowLabel %in% c(" |", " ||"),
      as.character(Glycan_Label) %in% sub_order
    )
  
  if (nrow(sub_df) == 0) next
  
  ord <- get_struct_cluster_order(sub_df)
  hm6_struct_order_clustered <- c(hm6_struct_order_clustered, ord)
}

p_hm6_clust <- plot_heatmap(
  hm5_df, hm5_levels, hm6_struct_order_clustered,
  "NM & NIC/EIF – F/S classes (clustered within class)"
)

hm6_df_z <- hm5_df_z %>%
  filter(!is.na(Glycan_Label), Glycan_Label != "NA")

p_hm6_clust_z <- plot_heatmap(
  hm6_df_z, hm5_levels, hm6_struct_order_clustered,
  "NM & NIC/EIF – F/S classes (clustered, z-score)",
  zscore = TRUE
)

p_hm6_clust_log2 <- plot_clustered_log_heatmap(
  hm5_df, hm5_levels, hm6_struct_order_clustered,
  "NM & NIC/EIF – F/S classes",
  log_base = "log2"
)

p_hm6_clust_log10 <- plot_clustered_log_heatmap(
  hm5_df, hm5_levels, hm6_struct_order_clustered,
  "NM & NIC/EIF – F/S classes",
  log_base = "log10"
)

p_hm6_clust_percentage <- plot_clustered_percentage_heatmap(
  hm5_df, hm5_levels, hm6_struct_order_clustered,
  "NM & NIC/EIF – F/S classes"
)

# ===============================================================
# Export manuscript-used heatmaps only
# ===============================================================

save_png <- function(folder, name, plot, w, h){
  ggsave(
    filename = file.path(base_dir, folder, name),
    plot     = plot,
    width    = w,
    height   = h,
    dpi      = 600
  )
}

# Only Clustered_Log10 heatmaps were used for the manuscript figure/export set.
save_png("Clustered_Log10", "Heatmap1_clustered_log10.png", p_hm1_clust_log10, 12, 3)
save_png("Clustered_Log10", "Heatmap2_clustered_log10.png", p_hm2_clust_log10, 12, 3)
save_png("Clustered_Log10", "Heatmap3_clustered_log10.png", p_hm3_clust_log10, 12, 4)
save_png("Clustered_Log10", "Heatmap4_clustered_log10.png", p_hm4_clust_log10, 12, 6)
save_png("Clustered_Log10", "Heatmap5_clustered_log10.png", p_hm5_clust_log10, 12, 6)
save_png("Clustered_Log10", "Heatmap6_FSclasses_clustered_log10.png", p_hm6_clust_log10, 12, 6)

# ===============================================================
# PCA of O-glycan ratios — all glycans only
# Hotelling’s T² ellipse
# Also generates the manuscript-used glycan contribution/loading plot
# Glycan contribution/loading plots show every glycan within every sample.
# Therefore, each sample/region-condition has one dot per glycan, instead of assigning each glycan to only one dominant sample.
# ===============================================================

PT_SIZE        <- 14.0
PT_STROKE      <- 2.0
PT_ALPHA_FILL  <- 0.65
PT_SHAPE       <- 21

# Loading plot labels: use "Structure" for glycan names, or "Glycan_Number" for compact labels
LOADINGS_LABEL <- "Structure"

OFFSET_FRAC_X  <- 0.035
OFFSET_FRAC_Y  <- 0.035

transform_method <- "clr"
pseudocount      <- 1e-6

cols_pca <- c(
  "Stomach_N" = "#FFB347",
  "Stomach_D" = "#CC5500",
  "Jejunum_N" = "#5DADE2",
  "Jejunum_D" = "#154360",
  "Colon_N"   = "#C39BD3",
  "Colon_D"   = "#4A235A"
)

clr_transform <- function(mat, pc){
  logm <- log(mat + pc)
  sweep(logm, 2, colMeans(logm, na.rm = TRUE), "-")
}

wanted <- c(
  "Stomach_71_N", "Stomach_71_D",
  "Stomach_72_N", "Stomach_72_D",
  "Colon_96_N", "Colon_96_D",
  "Colon_125_N", "Colon_125_D",
  "Jejunum_84_N", "Jejunum_84_D"
)

# ---------------------------------------------------------------
# Build wide PCA input table
# ---------------------------------------------------------------

pca_wide <- all_avg %>%
  filter(!is.na(Patient), !is.na(Code)) %>%
  mutate(Sample = paste0(Region, "_", Patient, "_", Code)) %>%
  group_by(Sample, Glycan_Label) %>%
  summarise(value = mean(Ratio, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = Sample, values_from = value)

missing_wanted <- setdiff(wanted, names(pca_wide))

if (length(missing_wanted) > 0) {
  stop("Missing expected PCA samples: ", paste(missing_wanted, collapse = ", "))
}

# ===============================================================
# Function to run and plot PCA
# Generates:
#   1) PCA without patient labels
#   2) PCA glycan contribution/loading plot, each dot = one glycan within one sample
#   3) PCA loading table and sample-glycan contribution table for Excel export
# ===============================================================

run_pca_plot <- function(mat_input,
                         plot_title,
                         plot_subtitle,
                         output_prefix) {
  
  X <- as.matrix(mat_input[, wanted])
  rownames(X) <- mat_input$Glycan_Label
  
  X_use <- switch(
    transform_method,
    "clr"  = clr_transform(X, pseudocount),
    "log"  = log(X + pseudocount),
    "none" = X
  )
  
  pca_obj <- prcomp(t(X_use), center = TRUE, scale. = TRUE)
  
  scores_obj <- as.data.frame(pca_obj$x[, 1:2]) %>%
    tibble::rownames_to_column("Sample") %>%
    separate(Sample, into = c("Region", "Patient", "Code"), sep = "_", remove = FALSE) %>%
    mutate(RegionCond = paste0(Region, "_", Code)) %>%
    rename(PC1 = PC1, PC2 = PC2)
  
  dx <- diff(range(scores_obj$PC1)) * OFFSET_FRAC_X
  dy <- diff(range(scores_obj$PC2)) * OFFSET_FRAC_Y
  dx <- ifelse(dx == 0, 0.15, dx)
  dy <- ifelse(dy == 0, 0.15, dy)
  
  scores_plot_obj <- scores_obj %>%
    mutate(
      PC1_plot = PC1 + ifelse(Code == "N", -dx, +dx),
      PC2_plot = PC2 + ifelse(Code == "N", -dy, +dy)
    )
  
  var_obj <- (pca_obj$sdev^2) / sum(pca_obj$sdev^2)
  
  # -------------------------------------------------------------
  # Base PCA plot without patient labels
  # -------------------------------------------------------------
  
  p_obj <- ggplot() +
    theme_minimal(base_size = 16) +
    theme(
      plot.title = element_text(size = 30, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 16, hjust = 0.5),
      axis.title = element_text(size = 22, face = "bold"),
      axis.text = element_text(size = 16),
      panel.grid.minor = element_blank()
    ) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 1) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 1) +
    stat_ellipse(
      data = scores_obj,
      aes(x = PC1, y = PC2, group = 1),
      level = 0.99,
      type = "t",
      linetype = "dashed",
      linewidth = 1.2,
      color = "green3"
    ) +
    stat_ellipse(
      data = scores_obj,
      aes(x = PC1, y = PC2, group = 1),
      level = 0.95,
      type = "t",
      linetype = "dashed",
      linewidth = 1.2,
      color = "red"
    ) +
    geom_point(
      data = scores_plot_obj,
      aes(
        x = PC1_plot,
        y = PC2_plot,
        fill = RegionCond,
        color = RegionCond
      ),
      shape = PT_SHAPE,
      size = PT_SIZE,
      stroke = PT_STROKE,
      alpha = PT_ALPHA_FILL
    ) +
    scale_fill_manual(values = cols_pca) +
    scale_color_manual(values = cols_pca) +
    labs(
      title = plot_title,
      subtitle = plot_subtitle,
      x = paste0("PC1 (", round(100 * var_obj[1], 1), "%)"),
      y = paste0("PC2 (", round(100 * var_obj[2], 1), "%)")
    ) +
    guides(fill = "none", color = "none")
  
  ggsave(
    file.path(pca_dir, paste0(output_prefix, ".png")),
    p_obj,
    width = 11,
    height = 9,
    dpi = 300
  )
  
  ggsave(
    file.path(pca_dir, paste0(output_prefix, ".pdf")),
    p_obj,
    width = 11,
    height = 9
  )
  

  # -------------------------------------------------------------
  # PCA glycan contribution/loading plots
  # -------------------------------------------------------------
  # Important:
  #   A classical PCA loading table has one loading per glycan.
  #   However, for visualization here we do NOT assign each glycan
  #   to one dominant sample/group. Instead, each sample contains all
  #   glycans, so each plotted dot is one glycan within one sample.
  #
  #   Coordinates are calculated as:
  #      scaled glycan abundance in that sample × glycan loading
  #   for PC1 and PC2. Summing these contributions across glycans
  #   gives the PCA score of that sample.
  # -------------------------------------------------------------

  raw_long_for_join <- mat_input %>%
    mutate(Glycan_Label = as.character(Glycan_Label)) %>%
    select(Glycan_Label, all_of(wanted)) %>%
    pivot_longer(
      cols = all_of(wanted),
      names_to = "Sample",
      values_to = "Raw_Ratio"
    ) %>%
    mutate(Raw_Ratio = replace_na(as.numeric(Raw_Ratio), 0))

  loadings_obj <- as.data.frame(pca_obj$rotation[, 1:2, drop = FALSE]) %>%
    tibble::rownames_to_column("Glycan_Label") %>%
    mutate(
      Glycan_Number = as.integer(Glycan_Label),
      Loading_Length = sqrt(PC1^2 + PC2^2),
      Contribution_PC1_Percent = 100 * (PC1^2 / sum(PC1^2, na.rm = TRUE)),
      Contribution_PC2_Percent = 100 * (PC2^2 / sum(PC2^2, na.rm = TRUE))
    ) %>%
    left_join(
      glycan_key %>% select(
        Glycan_Number, Structure, Base_Composition,
        Composition, Calc_Mass, H, N, F, S, X
      ),
      by = "Glycan_Number"
    ) %>%
    mutate(
      Label_for_plot = case_when(
        LOADINGS_LABEL == "Glycan_Number" ~ as.character(Glycan_Number),
        LOADINGS_LABEL == "Structure" ~ as.character(Structure),
        TRUE ~ as.character(Structure)
      )
    ) %>%
    arrange(desc(Loading_Length))

  pca_input_scaled <- scale(
    t(X_use),
    center = pca_obj$center,
    scale  = pca_obj$scale
  )

  scaled_long <- as.data.frame(pca_input_scaled) %>%
    tibble::rownames_to_column("Sample") %>%
    pivot_longer(
      cols = -Sample,
      names_to = "Glycan_Label",
      values_to = "Scaled_Value"
    ) %>%
    mutate(Glycan_Label = as.character(Glycan_Label))

  sample_glycan_loadings <- scaled_long %>%
    left_join(
      loadings_obj %>% select(
        Glycan_Label, Glycan_Number, Structure, Base_Composition,
        Composition, Calc_Mass, H, N, F, S, X,
        PC1_Loading = PC1,
        PC2_Loading = PC2,
        Loading_Length,
        Contribution_PC1_Percent,
        Contribution_PC2_Percent,
        Label_for_plot
      ),
      by = "Glycan_Label"
    ) %>%
    left_join(raw_long_for_join, by = c("Sample", "Glycan_Label")) %>%
    separate(Sample, into = c("Region", "Patient", "Code"), sep = "_", remove = FALSE) %>%
    mutate(
      RegionCond = paste0(Region, "_", Code),
      RegionCond = factor(RegionCond, levels = names(cols_pca)),
      PC1 = Scaled_Value * PC1_Loading,
      PC2 = Scaled_Value * PC2_Loading,
      Sample_Glycan_Length = sqrt(PC1^2 + PC2^2)
    ) %>%
    arrange(Sample, desc(Sample_Glycan_Length))

  p_loadings_colored <- ggplot(
    sample_glycan_loadings,
    aes(x = PC1, y = PC2, fill = RegionCond, color = RegionCond)
  ) +
    theme_minimal(base_size = 16) +
    theme(
      plot.title = element_text(size = 26, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 14, hjust = 0.5),
      axis.title = element_text(size = 20, face = "bold"),
      axis.text = element_text(size = 14),
      legend.title = element_text(size = 13, face = "bold"),
      legend.text = element_text(size = 12),
      panel.grid.minor = element_blank()
    ) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.8) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.8) +
    geom_point(
      shape = PT_SHAPE,
      size = 3.2,
      stroke = 0.8,
      alpha = 0.60
    ) +
    scale_fill_manual(values = cols_pca, drop = FALSE) +
    scale_color_manual(values = cols_pca, drop = FALSE) +
    labs(
      title = paste0(plot_title, " — Glycan loading/contribution dots"),
      subtitle = paste0(
        "Each sample contains all glycans; each dot = one glycan within one sample; ",
        "n = ", n_distinct(sample_glycan_loadings$Sample), " samples × ",
        n_distinct(sample_glycan_loadings$Glycan_Label), " glycans"
      ),
      x = paste0("PC1 glycan contribution (", round(100 * var_obj[1], 1), "%)"),
      y = paste0("PC2 glycan contribution (", round(100 * var_obj[2], 1), "%)"),
      fill = "Region /
condition",
      color = "Region /
condition"
    )

  ggsave(
    file.path(pca_dir, paste0(output_prefix, "_loadings_glycanDots_bySample_colored.png")),
    p_loadings_colored,
    width = 11,
    height = 9,
    dpi = 300
  )

  ggsave(
    file.path(pca_dir, paste0(output_prefix, "_loadings_glycanDots_bySample_colored.pdf")),
    p_loadings_colored,
    width = 11,
    height = 9
  )

  return(list(
    pca = pca_obj,
    scores = scores_obj,
    scores_plot = scores_plot_obj,
    plot = p_obj,
    plot_loadings_colored = p_loadings_colored,
    loadings = loadings_obj,
    sample_glycan_loadings = sample_glycan_loadings,
    input = mat_input
  ))
}

# ===============================================================
# PCA 1 — all glycans
# Missing values are replaced by zero
# This includes shared and region-enriched glycans
# ===============================================================

mat_all <- pca_wide %>%
  select(Glycan_Label, all_of(wanted)) %>%
  mutate(across(all_of(wanted), ~ replace_na(as.numeric(.x), 0)))

message("All-glycan PCA: ", nrow(mat_all), " glycans used.")

pca_all_result <- run_pca_plot(
  mat_input = mat_all,
  plot_title = "PCA of O-GalNAc Glycans",
  plot_subtitle = paste0("All detected glycans; n = ", nrow(mat_all), " glycans"),
  output_prefix = "PCA_HotellingT2_allGlycans"
)

pca <- pca_all_result$pca
scores <- pca_all_result$scores
scores_plot <- pca_all_result$scores_plot
p_hotelling <- pca_all_result$plot

# ===============================================================
# PCA loadings, scores, and glycan-dot tables for Excel export
# Manuscript-used all-glycan PCA only
# ===============================================================

make_loadings_export <- function(loadings_df){
  loadings_df %>%
    rename(
      Contribution_PC1 = Contribution_PC1_Percent,
      Contribution_PC2 = Contribution_PC2_Percent
    ) %>%
    select(
      any_of(c(
        "Glycan_Number", "Structure", "Base_Composition", "Composition",
        "PC1", "PC2", "Loading_Length",
        "Contribution_PC1", "Contribution_PC2",
        "Calc_Mass", "H", "N", "F", "S", "X"
      )),
      everything()
    ) %>%
    arrange(desc(Loading_Length))
}

make_scores_export <- function(scores_df){
  scores_df %>%
    select(Sample, Region, Patient, Code, PC1, PC2) %>%
    arrange(Region, Patient, Code)
}

make_sample_glycan_export <- function(sample_glycan_df){
  sample_glycan_df %>%
    select(
      Sample, Region, Patient, Code, RegionCond,
      Glycan_Number, Structure, Base_Composition, Composition,
      Raw_Ratio, Scaled_Value,
      PC1, PC2,
      PC1_Loading, PC2_Loading,
      Sample_Glycan_Length,
      Loading_Length,
      Contribution_PC1_Percent,
      Contribution_PC2_Percent,
      Calc_Mass, H, N, F, S, X,
      everything()
    ) %>%
    arrange(Region, Patient, Code, Glycan_Number)
}

pca_all_loadings <- make_loadings_export(pca_all_result$loadings)
pca_all_scores_export <- make_scores_export(pca_all_result$scores)
pca_all_sample_glycan_loadings <- make_sample_glycan_export(
  pca_all_result$sample_glycan_loadings
)

pca_all_glycans_used <- mat_all %>%
  select(Glycan_Label) %>%
  mutate(Glycan_Number = as.integer(Glycan_Label)) %>%
  left_join(glycan_key, by = "Glycan_Number")

pca_scores_sheets <- list(
  AllGlycans_AllSamples = pca_all_scores_export,
  AllGlycans_Stomach = pca_all_scores_export %>% filter(Region == "Stomach"),
  AllGlycans_Jejunum = pca_all_scores_export %>% filter(Region == "Jejunum"),
  AllGlycans_Colon = pca_all_scores_export %>% filter(Region == "Colon")
)

pca_all_sample_glycan_by_organ_sheets <- list(
  Stomach = pca_all_sample_glycan_loadings %>% filter(Region == "Stomach"),
  Jejunum = pca_all_sample_glycan_loadings %>% filter(Region == "Jejunum"),
  Colon = pca_all_sample_glycan_loadings %>% filter(Region == "Colon")
)

order_sheets <- list(
  Glycan_Number_Key = glycan_key,
  Heatmap1_Clustered_Log10_Order = make_order_table(hm1_clust_order, "Heatmap1_Clustered_Log10"),
  Heatmap2_Clustered_Log10_Order = make_order_table(hm2_clust_order, "Heatmap2_Clustered_Log10"),
  Heatmap3_Clustered_Log10_Order = make_order_table(hm3_clust_order, "Heatmap3_Clustered_Log10"),
  Heatmap4_Clustered_Log10_Order = make_order_table(hm4_clust_order, "Heatmap4_Clustered_Log10"),
  Heatmap5_Clustered_Log10_Order = make_order_table(hm5_clust_order, "Heatmap5_Clustered_Log10"),
  Heatmap6_FS_Clustered_Log10_Order = make_order_table(hm6_struct_order_clustered, "Heatmap6_FS_Clustered_Log10"),
  PCA_AllGlycans_Scores = pca_all_scores_export,
  PCA_AllGlycans_Loadings = pca_all_loadings,
  PCA_AllGlycans_Used = pca_all_glycans_used
)

write_xlsx(
  order_sheets,
  file.path(output_root, "O_glycan_number_key_heatmap_orders_and_PCA_tables.xlsx")
)

write_xlsx(
  pca_scores_sheets,
  file.path(pca_dir, "PCA_scores_tables.xlsx")
)

write_xlsx(
  list(
    AllGlycans_Loadings = pca_all_loadings,
    AllGlycans_Used = pca_all_glycans_used
  ),
  file.path(pca_dir, "PCA_loadings_tables.xlsx")
)

write_xlsx(
  pca_all_sample_glycan_by_organ_sheets,
  file.path(pca_dir, "PCA_AllGlycans_sample_glycan_dots_byOrgan.xlsx")
)

write_csv(pca_all_scores_export, file.path(pca_dir, "PCA_AllGlycans_Scores.csv"))
write_csv(pca_all_loadings, file.path(pca_dir, "PCA_AllGlycans_Loadings.csv"))
write_csv(pca_all_sample_glycan_loadings, file.path(pca_dir, "PCA_AllGlycans_SampleGlycan_Loadings.csv"))

message("✔ Done.")
message("Manuscript heatmaps: ", file.path(base_dir, "Clustered_Log10"))
message("Manuscript PCA: ", pca_dir)
message("Generated manuscript-used PCA files:")
message(" - PCA_HotellingT2_allGlycans.png / .pdf")
message(" - PCA_HotellingT2_allGlycans_loadings_glycanDots_bySample_colored.png / .pdf")
message("Generated Excel tables:")
message(" - ", file.path(output_root, "O_glycan_number_key_heatmap_orders_and_PCA_tables.xlsx"))
message(" - ", file.path(pca_dir, "PCA_scores_tables.xlsx"))
message(" - ", file.path(pca_dir, "PCA_loadings_tables.xlsx"))
message(" - ", file.path(pca_dir, "PCA_AllGlycans_sample_glycan_dots_byOrgan.xlsx"))

