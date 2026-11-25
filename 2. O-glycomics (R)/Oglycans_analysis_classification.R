# O-glycan analysis: Skyline quantification, curated ratios and manuscript CLR panels.
# Run: Rscript Oglycans_analysis.R INPUT_FOLDER OUTPUT_FOLDER
# Input: gastric, jejunal and colonic Skyline CSV/Excel reports with Normalized Area.
# The embedded organ-specific inclusion reference determines accepted features.
# Means average technical replicate ratios; CLR inputs are reclosed to 100%.
# Figures: donor and regional CLR heatmaps; paired donor-condition CLR PCA.
# Ratio workbooks supply glycan/core/terminal-feature abundance panels.
# Structural and linkage assignments remain annotation-based and putative.

# Run in RStudio by sourcing this file beside the input reports, or supply paths below.
# Skyline Normalized Area is deduplicated across identical charge profiles.
# Technical replicate ratios are averaged within each preparation.
# The embedded inclusion table preserves organ-specific glycan and core assignments.
# Colon H2N2 profiles are assigned in report order: first _a/core1, second _b/core2.
# Missing sialic linkage annotations use the a2,3 category as an annotation assumption.

input_dir <- ""   # Blank: use the folder containing this script.
output_dir <- ""  # Blank: use the folder containing this script.
input_files <- c(Stomach="", Colon="", Jejunum="") # Optional explicit file paths.
csv_separator <- NULL # Detect semicolon, comma or tab.
core_ratio_numerator <- "all_cores" # "all_cores" or "within_core"

clean <- function(x) {
  x <- trimws(as.character(x)); x[is.na(x)] <- ""; x
}
num <- function(x) {
  vapply(clean(x), function(z) {
    if (z %in% c("", "NA", "#N/A", "NaN")) return(NA_real_)
    z <- gsub("[[:space:]]", "", z)
    z <- sub("^\\*+", "", z) # Skyline flagged numeric values; preserved in Annotated_Input.
    if (grepl(",", z, fixed=TRUE) && grepl(".", z, fixed=TRUE)) {
      last <- function(c) max(gregexpr(c, z, fixed=TRUE)[[1]])
      if (last(",") > last(".")) z <- gsub(".", "", z, fixed=TRUE)
      else z <- gsub(",", "", z, fixed=TRUE)
    }
    suppressWarnings(as.numeric(sub(",", ".", z, fixed=TRUE)))
  }, numeric(1), USE.NAMES=FALSE)
}
metadata <- c("Peptide", "Peptide Note", "O-GalNAc", "Core", "Sialylation",
              "Fucosylation", "H", "N", "F", "S", "X", "Precursor Mz", "Precursor Charge")

# Frozen inclusion reference from the supplied reference Supplementary data Part1
# workbook, organ sheets only. Notes come from the corresponding reference organ
# analysis files. Colon H2N2_a is corrected to core1 as explicitly instructed.
# Missing from this reference OR Accepted=No -> excluded in that organ.
curated_reference <- read.delim(text="Organ\tPeptide\tAccepted\tNote\tCore\tLinkage\nStomach\tN1_a\tNo\t\t-\t-\nStomach\tN1_b\tYes\tGalNAc\tTn\t-\nStomach\tH2\tNo\t\t-\t-\nStomach\tH1N1_a\tYes\tcore1\t1\t-\nStomach\tH1S1\tNo\t\t-\t-\nStomach\tH1N1F1\tYes\tcore1\t1\t-\nStomach\tH1N2\tYes\tcore2\t2\t-\nStomach\tH1N1S1_a\tYes\tcore1 terminalS\t1\ta2,3\nStomach\tH1N1S1_b\tYes\tcore1 coreS\t1\ta2,6\nStomach\tN2S1\tYes\tcore3 coreS\t3\ta2,6\nStomach\tH2N2_a\tYes\tcore1\t1\t-\nStomach\tH2N2_b\tYes\tcore2\t2\t-\nStomach\tH2N2F1_a\tYes\tcore1\t1\t-\nStomach\tH2N2F1_b\tYes\tcore2\t2\t-\nStomach\tH3N2\tNo\t\t-\t-\nStomach\tH2N2S1\tYes\tcore2 AB-H1N1S1\t2\ta2,3\nStomach\tH3N3_a\tYes\tcore2\t2\t-\nStomach\tH3N3_b\tYes\tcore2\t2\t-\nStomach\tH3N3F1_a\tYes\tcore2\t2\t-\nStomach\tH3N3F1_b\tYes\tcore2 AB-H1N1F1\t2\t-\nStomach\tH5N4\tNo\t\t-\t-\nStomach\tH1N2F1\tNo\t\t-\t-\nStomach\tH2N3F1_a\tYes\tcore2\t2\t-\nStomach\tH2N2F1S1\tYes\tcore2 AB-H1N1F1\t2\ta2,3\nStomach\tH3N3F2_a\tYes\tcore2\t2\t-\nStomach\tH3N4F2\tYes\tcore2 AB-H1N1F1\t2\t-\nStomach\tH4N4F3\tYes\tcore2 AB-H1N1F1\t2\t-\nColon\tN1_a\tNo\t\t-\t-\nColon\tN1_b\tYes\tGalNAc\tTn\t-\nColon\tH2\tNo\t\t-\t-\nColon\tH1N1_a\tYes\tcore1\t1\t-\nColon\tH1S1\tNo\t\t-\t-\nColon\tN1S1\tYes\tcoreS\tSTn\ta2,6\nColon\tH1N1F1\tYes\tcore1\t1\t-\nColon\tH1N2\tYes\tcore2\t2\t-\nColon\tH1N1S1_a\tYes\tcore1 terminalS\t1\ta2,3\nColon\tH1N1S1_b\tYes\tcore1 coreS\t1\ta2,6\nColon\tH2N2_a\tYes\tcore1\t1\t-\nColon\tH2N2_b\tYes\tcore2\t2\t-\nColon\tH3N2\tNo\t\t-\t-\nColon\tH1N1S2\tYes\tcore1\t1\ta2,3;a2,6\nColon\tH3N3_a\tYes\tcore2\t2\t-\nColon\tH3N4_a\tYes\tcore2 AB-N2 AB-H2N2\t2\t-\nColon\tH4N4_a\tYes\tcore2 AB-N2 AB-H2N2\t2\t-\nColon\tH5N4\tNo\t\t-\t-\nJejunum\tH1\tNo\t\t-\t-\nJejunum\tN1_a\tNo\t\t-\t-\nJejunum\tN1_b\tYes\tGalNAc\tTn\t-\nJejunum\tH2\tNo\t\t-\t-\nJejunum\tH1N1_a\tYes\tcore1 GalNAc\t1\t-\nJejunum\tH1N1F1\tYes\tcore1\t1\t-\nJejunum\tH1N2\tYes\tcore2\t2\t-\nJejunum\tH1N1S1_a\tYes\tcore1 TerminalS\t1\ta2,3\nJejunum\tH1N1S1_b\tYes\tcore1 coreS\t1\ta2,6\nJejunum\tH2N2_b\tYes\tcore2\t2\t-\nJejunum\tH3N2\tNo\t\t-\t-\nJejunum\tH1N1S2\tYes\tcore1 terminalS coreS\t1\ta2,3;a2,6\nJejunum\tH2N3F2\tYes\tcore2\t2\t-\nJejunum\tH2N3F2S1\tYes\tcore2 H1N1F1 AB-H1N1S1 N1F1\t2\ta2,3\nJejunum\tH3N4_b\tYes\tcore3 AB-N2 AB-H1N2 ?\t3\t-\nJejunum\tH4N4_a\tYes\tcore2 AB-N2 AB-H2N2 ?\t2\t-\nJejunum\tH5N4\tNo\t\t-\t-",
  sep="\t", header=TRUE, quote="", comment.char="", colClasses="character",
  na.strings=NULL, check.names=FALSE)

note_key <- function(x) {
  x <- tolower(clean(x))
  x <- gsub("[^a-z0-9?]+", " ", x)
  trimws(gsub("[[:space:]]+", " ", x))
}
base_name <- function(x) sub("_[A-Za-z0-9]+$", "", clean(x))
has_suffix <- function(x) grepl("_[A-Za-z0-9]+$", clean(x))

area_profile <- function(d, cols) {
  vapply(seq_len(nrow(d)), function(i)
    paste(vapply(cols,function(k) if(is.na(d[[k]][i])) "NA" else
      sprintf("%.17g",d[[k]][i]),character(1)),collapse="\035"),character(1))
}

correct_colon_h2n2 <- function(d, organ, cols) {
  if(organ != "Colon") return(d)
  ix <- which(base_name(d$Peptide)=="H2N2")
  if(!length(ix)) return(d)
  plain <- ix[!has_suffix(d$Peptide[ix])]
  if(length(plain)) {
    if(any(has_suffix(d$Peptide[ix])))
      stop("Colon H2N2 has mixed suffixed and unsuffixed measurements; resolve identities first.")
    # The same normalized-area profile is repeated across charge states.
    # Identify measurements first, so charges 1 and 2 do NOT become a and b.
    profile <- area_profile(d[plain,,drop=FALSE],cols)
    if(any(vapply(plain,function(i) all(is.na(unlist(d[i,cols],use.names=FALSE))),logical(1))))
      stop("Colon H2N2 has an entirely missing area profile; cannot distinguish its measurements.")
    features <- unique(profile) # preserve original file order
    if(length(features)>2L)
      stop("Colon H2N2 has ",length(features)," distinct area profiles; cannot safely assign only a/b.")
    if(length(features)==2L) {
      a <- plain[profile==features[1]]; b <- plain[profile==features[2]]
      d$Peptide[a] <- "H2N2_a"; d[['Peptide Note']][a] <- "core1"
      d$Peptide[b] <- "H2N2_b"; d[['Peptide Note']][b] <- "core2"
      message("Colon H2N2: first measurement = _a/core1 (",length(a),
              " charge rows); second = _b/core2 (",length(b)," charge rows).")
    }
  }
  a <- which(clean(d$Peptide)=="H2N2_a"); b <- which(clean(d$Peptide)=="H2N2_b")
  if(length(a)) d[['Peptide Note']][a] <- "core1"
  if(length(b)) d[['Peptide Note']][b] <- "core2"
  d
}

match_curated <- function(d, organ) {
  ref <- curated_reference[curated_reference$Organ==organ,,drop=FALSE]
  if(!nrow(ref) || anyDuplicated(ref$Peptide)) stop("Invalid curated reference for ",organ)
  ref_base <- base_name(ref$Peptide); ref_note <- note_key(ref$Note)
  matched <- rep(NA_integer_,nrow(d)); reasons <- character(nrow(d))
  for(i in seq_len(nrow(d))) {
    p <- clean(d$Peptide[i]); b <- base_name(p); n <- note_key(d[['Peptide Note']][i])
    same <- which(ref_base==b)
    if(!length(same)) { reasons[i] <- "Absent from reference organ sheet"; next }
    if(has_suffix(p)) {
      j <- which(ref$Peptide==p)
      if(!length(j)) {
        # An reference unsuffixed identity with this exact peptide note may be an a
        # alias; never map an explicit b/c onto an reference unnamed structure.
        j <- same[!has_suffix(ref$Peptide[same]) &
                  (ref_note[same]==n | !nzchar(ref_note[same]))]
        if(!grepl("_a$",p)) j <- integer()
      }
      rule <- "Explicit suffix"
    } else if(!nzchar(n)) {
      # Empty note -> a, but do not reinterpret an reference annotated b as a.
      j <- which(ref$Peptide==paste0(b,"_a"))
      if(!length(j)) j <- same[!has_suffix(ref$Peptide[same])]
      rule <- "Empty note: a default"
    } else {
      # Match notes before suffix assignment. Case, punctuation and whitespace
      # are ignored; full diagnostic fragment tokens are retained.
      j <- same[ref_note[same]==n & nzchar(ref_note[same])]
      rule <- "Peptide note match"
      if(!length(j)) {
        # A unique reference unsuffixed row may have a less detailed note (e.g.
        # coreS vs GalNAc; coreS). Accept only compatible token annotations.
        cand <- same[!has_suffix(ref$Peptide[same])]
        compatible <- vapply(cand,function(k) {
          reference <- strsplit(ref_note[k]," ",fixed=TRUE)[[1]]
          new <- strsplit(n," ",fixed=TRUE)[[1]]
          length(reference)>0 && all(nzchar(reference)) &&
            (all(reference %in% new) || all(new %in% reference))
        },logical(1))
        j <- cand[compatible]; rule <- "Compatible note on reference unsuffixed entry"
        # An reference No entry remains No even if it now has a new core annotation.
        if(!length(j)) {
          j <- same[ref$Accepted[same]=="No" & ref$Peptide[same]==p]
          rule <- "reference organ entry marked No"
        }
      }
    }
    if(length(j)!=1L) {
      reasons[i] <- if(length(j)>1L) "Ambiguous isomer: peptide note matches multiple reference entries" else
        "No matching reference isomer/peptide note"
      next
    }
    matched[i] <- j; d$Peptide[i] <- ref$Peptide[j]
    reasons[i] <- if(ref$Accepted[j]=="Yes") rule else "reference organ entry marked No"
  }
  list(data=d, ref=ref, matched=matched, reasons=reasons)
}

classify_one <- function(peptide, note) {
  # Composition comes exclusively from Peptide, excluding an isomer suffix.
  p <- sub("_.*$", "", clean(peptide))
  valid <- grepl("^([HNFSX][0-9]*)+$", p)
  counts <- setNames(rep(if (valid) 0L else NA_integer_, 5), c("H","N","F","S","X"))
  if (valid) {
    tokens <- regmatches(p, gregexpr("[HNFSX][0-9]*", p))[[1]]
    for (token in tokens) {
      residue <- substr(token, 1, 1); amount <- substring(token, 2)
      counts[residue] <- counts[residue] + if (amount == "") 1L else as.integer(amount)
    }
  }
  n <- tolower(clean(note))
  n <- gsub("\u03b1", "a", n, fixed=TRUE)
  n <- gsub("\u2013|\u2014|\u2192", "-", n)
  hits <- regmatches(n, gregexpr("\\bcore[[:space:]_-]*[1-4]\\b", n, perl=TRUE))[[1]]
  cores <- sort(unique(gsub("[^1-4]", "", hits)))
  stn <- grepl("\\bs[ -]?tn\\b|\\bsialyl[ -]?tn\\b", n, perl=TRUE)
  tn <- grepl("\\btn\\b", n, perl=TRUE)
  galnac <- grepl("\\bgalnac\\b", n, perl=TRUE)
  og <- length(cores) > 0L || stn || tn || galnac
  # Core notes take priority over GalNAc appearing in a longer structure.
  core <- if (length(cores)) paste(cores, collapse="/") else if (stn) "STn" else if (tn || (galnac && valid && all(counts == c(0,1,0,0,0)))) "Tn" else ""
  a23 <- grepl("(?:a|alpha)?[[:space:]]*2[[:space:]]*[,/-][[:space:]]*3\\b|terminals\\b", n, perl=TRUE)
  a26 <- grepl("(?:a|alpha)?[[:space:]]*2[[:space:]]*[,/-][[:space:]]*6\\b|cores\\b", n, perl=TRUE) || stn
  a28 <- grepl("(?:a|alpha)?[[:space:]]*2[[:space:]]*[,/-][[:space:]]*8\\b", n, perl=TRUE)
  types <- c("a2,3", "a2,6", "a2,8")[c(a23,a26,a28)]
  sial <- if (!valid) "Unknown" else if (counts['S'] == 0) "No" else if (length(types)) paste(types, collapse=" + ") else "a2,3"
  fuc <- if (!valid) "Unknown" else if (counts['F'] > 0) "Yes" else "No"
  issues <- character()
  if (!valid) issues <- c(issues, "Unrecognized peptide composition")
  if (length(cores) > 1) issues <- c(issues, "Multiple core annotations")
  if (og && core == "") issues <- c(issues, "O-GalNAc annotated; core unspecified")
  if (valid && counts['S'] == 0 && (a23 || a26 || a28)) issues <- c(issues, "Sialylation note conflicts with composition")
  if (valid && counts['S'] > 0 && !length(types)) issues <- c(issues, "a2,3 assumed")
  list(og=if (og) "Yes" else "No", core=core, sial=sial, fuc=fuc,
       counts=counts, issue=paste(issues, collapse="; "))
}

annotate <- function(d) {
  if (!"Peptide" %in% names(d)) stop("Missing Peptide column")
  if (!"Peptide Note" %in% names(d)) stop("Missing Peptide Note column")
  a <- lapply(seq_len(nrow(d)), function(i) classify_one(d$Peptide[i], d[['Peptide Note']][i]))
  for (pair in list(c("O-GalNAc","og"),c("Core","core"),c("Sialylation","sial"),c("Fucosylation","fuc")))
    d[[pair[1]]] <- vapply(a, function(x) x[[pair[2]]], character(1))
  for (res in c("H","N","F","S","X")) d[[res]] <- vapply(a, function(x) unname(x$counts[res]), integer(1))
  d <- d[c(intersect(metadata,names(d)), setdiff(names(d),metadata))]
  qc <- data.frame(Input_Row=seq_len(nrow(d)), Peptide=d$Peptide,
                   Note=d[['Peptide Note']], Issue=vapply(a, `[[`, character(1), "issue"), check.names=FALSE)
  list(data=d, qc=qc[nzchar(qc$Issue),,drop=FALSE])
}

read_input <- function(path, sheets=NULL, sep=NULL) {
  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("csv","tsv","txt")) {
    if (is.null(sep)) {
      candidates <- c(";",",","\t")
      sizes <- vapply(candidates, function(s) {
        z <- tryCatch(read.table(path, sep=s, header=FALSE, nrows=1, quote='"', comment.char="", fill=TRUE), error=function(e) NULL)
        if (is.null(z)) 0L else ncol(z)
      }, integer(1))
      sep <- candidates[which.max(sizes)]
    }
    d <- read.table(path, header=TRUE, sep=sep, quote='"', comment.char="", colClasses="character",
                    check.names=FALSE, na.strings=NULL, fileEncoding="UTF-8-BOM", fill=FALSE)
    names(d) <- trimws(names(d))
    if (anyDuplicated(names(d))) stop("Duplicate input column names")
    return(setNames(list(d), tools::file_path_sans_ext(basename(path))))
  }
  if (!ext %in% c("xlsx","xls")) stop("Supported input: CSV, TSV, XLSX, XLS")
  if (!requireNamespace("readxl", quietly=TRUE)) stop('Install readxl: install.packages("readxl")')
  if (is.null(sheets)) sheets <- readxl::excel_sheets(path)
  out <- list()
  for (sheet in sheets) {
    r <- as.data.frame(readxl::read_excel(path, sheet=sheet, col_names=FALSE, col_types="text", .name_repair="minimal"))
    if (!nrow(r)) next
    h <- clean(unlist(r[1,], use.names=FALSE))
    if (!"Peptide" %in% h) { message("Skipping sheet without Peptide header: ",sheet); next }
    # Legacy merged format has a metric block followed by sample names.
    two <- nrow(r)>1 && any(h == "Normalized Area") && clean(r[2,which(h=="Peptide")[1]]) == ""
    if (two) {
      h2 <- clean(unlist(r[2,], use.names=FALSE)); current <- ""
      for (i in seq_along(h)) {
        if (nzchar(h[i])) current <- h[i]
        if (nzchar(h2[i])) h[i] <- paste(h2[i],current)
      }
    }
    missing <- which(!nzchar(h)); h[missing] <- paste0("Unnamed_",missing)
    d <- r[-seq_len(if(two) 2 else 1),,drop=FALSE]; names(d) <- make.unique(h)
    out[[sheet]] <- d
  }
  if (!length(out)) stop("No sheets with a Peptide header")
  out
}


collapse_charges <- function(d, cols) {
  # Include the complete area profile: distinct measurements sharing a name remain separate.
  profile <- vapply(seq_len(nrow(d)),function(i)
    paste(vapply(cols,function(s) if(is.na(d[[s]][i])) "NA" else
      sprintf("%.17g",d[[s]][i]),character(1)),collapse="\035"),character(1))
  key <- paste(d$Peptide,d[['Peptide Note']],profile,sep="\034")
  groups <- split(seq_len(nrow(d)),match(key,unique(key)))
  groups <- groups[order(vapply(groups,min,integer(1)))]
  merged <- lapply(groups,function(ix) {
    row <- d[ix[1],,drop=FALSE]
    for(s in cols) {
      values <- unique(d[[s]][ix])
      # A missing entry is not evidence that charge-state intensities agree.
      if(length(values)>1) stop("Conflicting normalized areas for ",row$Peptide,
        " in ",s,". Resolve repeated peptide/note rows before combining charges.")
    }
    for(field in intersect(c("Precursor Charge","Precursor Mz"),names(d))) {
      values <- clean(d[[field]][ix]); values <- values[nzchar(values)]
      row[[field]] <- paste(unique(values),collapse="; ")
    }
    row
  })
  if(!length(merged)) return(d)
  out <- do.call(rbind,merged); rownames(out) <- NULL; out
}

sample_map <- function(cols) {
  raw <- trimws(sub("[ _]+normalized[ _]+area$", "", cols, ignore.case=TRUE))
  valid <- grepl("^([0-9]+)_(NM|NIC|EIF)([0-9]+)_R([123])$",raw,ignore.case=TRUE)
  if(any(!valid)) stop("Unexpected sample name(s): ",paste(raw[!valid],collapse=", "))
  rx <- "^([0-9]+)_(NM|NIC|EIF)([0-9]+)_R([123])$"
  donor <- as.integer(sub(rx,"\\1",raw,ignore.case=TRUE))
  condition <- toupper(sub(rx,"\\2",raw,ignore.case=TRUE))
  condition <- ifelse(condition=="NM","N","LC")
  sample <- as.integer(sub(rx,"\\3",raw,ignore.case=TRUE))
  replicate <- as.integer(sub(rx,"\\4",raw,ignore.case=TRUE))
  group <- paste0(donor,"_",condition,sample)
  label <- paste0(group,"_R",replicate)
  if(anyDuplicated(label)) stop("Relabeling produces duplicate sample names.")
  out <- data.frame(column=cols,label=label,group=group,donor=donor,
                    condition=condition,sample=sample,replicate=replicate)
  out <- out[order(match(out$condition,c("N","LC")),out$donor,out$sample,out$replicate),]
  for(g in unique(out$group)) if(!identical(sort(out$replicate[out$group==g]),1:3))
    stop("Expected exactly R1, R2, R3 for ",g)
  rownames(out) <- NULL
  out
}

prepare_organ <- function(path,organ) {
  inputs <- read_input(path,sep=csv_separator)
  if(length(inputs)>1) {
    ix <- which(tolower(names(inputs))==tolower(organ))
    if(length(ix)!=1) stop("Excel file has multiple sheets; one must be named ",organ)
    inputs <- inputs[ix]
  }
  d <- inputs[[1]]
  if(!all(c("Peptide","Peptide Note") %in% names(d))) stop("Missing Peptide / Peptide Note columns in ",organ)
  d$Peptide <- clean(d$Peptide); d[["Peptide Note"]] <- clean(d[["Peptide Note"]])
  cols <- grep("normalized[ _]+area$",names(d),ignore.case=TRUE,value=TRUE)
  excluded <- cols[grepl("fetuin",cols,ignore.case=TRUE)]
  if(length(excluded)) message(organ,": excluded ",length(excluded)," fetuin control column(s).")
  cols <- setdiff(cols,excluded)
  if(!length(cols)) stop("No Normalized Area sample columns: ",organ)
  mapping <- sample_map(cols); cols <- mapping$column
  for(s in cols) {
    original <- clean(d[[s]]); d[[s]] <- num(original)
    bad <- is.na(d[[s]]) & !original %in% c("","NA","#N/A","NaN")
    if(any(bad)) stop("Unparseable area in ",s," rows ",paste(which(bad),collapse=", "))
    if(any(d[[s]]<0 | !is.finite(d[[s]]),na.rm=TRUE)) stop("Invalid area in ",s)
    if(any(grepl("^\\*",original))) message(organ,": stripped Skyline flags in ",s)
  }
  original_peptide <- d$Peptide; original_note <- d[['Peptide Note']]
  d <- correct_colon_h2n2(d,organ,cols)
  resolved <- match_curated(d,organ)
  parsed <- annotate(resolved$data); d <- parsed$data
  j <- resolved$matched
  old_yes <- !is.na(j)
  old_yes[old_yes] <- resolved$ref$Accepted[j[old_yes]]=="Yes"
  # The reference whitelist is mandatory, and candidate annotation is also required.
  # New blank-note candidates do not pass simply because a composition matches.
  keep <- old_yes & d[['O-GalNAc']]=="Yes"
  fill_core <- which(keep & !nzchar(d$Core))
  if(length(fill_core)) d$Core[fill_core] <- resolved$ref$Core[j[fill_core]]
  d[['O-GalNAc']] <- ifelse(keep,"Yes","No")
  reason <- resolved$reasons
  reason[old_yes & !keep] <- "No supporting O-GalNAc annotation in new input"
  audit <- data.frame(Input_Row=seq_len(nrow(d)), Original_Peptide=original_peptide,
    Original_Note=original_note, Resolved_Peptide=d$Peptide, Resolved_Note=d[['Peptide Note']],
    Included=keep, Reason=reason, stringsAsFactors=FALSE, check.names=FALSE)
  message(organ,": excluded ",sum(!keep)," input rows using the reference organ-specific inclusion reference and annotations.")
  removed <- unique(original_peptide[!keep & nzchar(original_peptide)])
  if(length(removed)) message(organ,": excluded names (some may also have a separately accepted isomer/measurement): ",paste(removed,collapse=", "))
  d <- d[keep,c(intersect(metadata,names(d)),cols),drop=FALSE]
  if(!nrow(d)) stop("No O-GalNAc-annotated glycans in ",organ)
  if(anyNA(d$S) || anyNA(d$F)) stop("Invalid O-GalNAc composition in ",organ)
  source_rows <- nrow(d)
  d <- collapse_charges(d,cols)
  # Aggregate distinct measurements to one row per peptide/note.
  key <- paste(d$Peptide,d[['Peptide Note']],sep="\034")
  groups <- split(seq_len(nrow(d)),factor(key,levels=unique(key)))
  d <- do.call(rbind,lapply(groups,function(ix) {
    row <- d[ix[1],,drop=FALSE]
    for(s in cols) row[[s]] <- if(all(is.na(d[[s]][ix]))) NA_real_ else sum(d[[s]][ix],na.rm=TRUE)
    row
  }))
  rownames(d) <- NULL
  total <- vapply(cols,function(s) if(all(is.na(d[[s]]))) NA_real_ else sum(d[[s]],na.rm=TRUE),numeric(1))
  if(any(is.na(total) | total<=0)) warning(organ,": zero/missing totals give NA ratios.")
  for(j in seq_along(cols)) d[[cols[j]]] <- if(!is.na(total[j]) && total[j]>0) d[[cols[j]]]/total[j] else NA_real_
  names(d)[match(cols,names(d))] <- mapping$label
  qc <- parsed$qc[parsed$qc$Input_Row %in% which(keep),,drop=FALSE]
  assumed <- unique(qc$Peptide[grepl("a2,3 assumed",qc$Issue,fixed=TRUE)])
  if(length(assumed)) message(organ,": annotation-based a2,3 default for ",paste(assumed,collapse=", "))
  message(organ,": ",source_rows," annotated rows -> ",nrow(d)," glycan/note rows; ",nrow(mapping)," replicates.")
  expected <- resolved$ref$Peptide[resolved$ref$Accepted=="Yes"]
  missing <- setdiff(expected,d$Peptide)
  if(length(missing)) warning(organ,": accepted reference glycans not recovered from this input: ",paste(missing,collapse=", "))
  message(organ,": final retained glycans: ",paste(d$Peptide,collapse=", "))
  list(data=d,map=mapping,organ=organ,audit=audit)
}

# Compute category sums without turning wholly missing measurements into zero.
class_table <- function(obj, labels, masks, denominator=NULL) {
  d <- obj$data; cols <- obj$map$label
  out <- data.frame(Organ=obj$organ,Class=labels,check.names=FALSE)
  for(s in cols) out[[s]] <- vapply(seq_along(labels),function(i) {
    x <- d[[s]]
    if(all(is.na(x))) return(NA_real_)
    pick <- masks[[i]]; pick[is.na(pick)] <- FALSE
    numerator <- if(!any(pick)) 0 else if(all(is.na(x[pick]))) NA_real_ else sum(x[pick],na.rm=TRUE)
    if(is.null(denominator)) return(numerator)
    den_pick <- denominator[[i]]; den_pick[is.na(den_pick)] <- FALSE
    den <- if(!any(den_pick) || all(is.na(x[den_pick]))) NA_real_ else sum(x[den_pick],na.rm=TRUE)
    if(is.na(den) || den<=0) NA_real_ else numerator/den
  },numeric(1))
  out
}

organ_tables <- function(obj,core_levels,s_levels,f_levels) {
  d <- obj$data
  core <- ifelse(d$Core %in% as.character(1:4),paste("Core",d$Core),d$Core)
  core[is.na(core) | core==""] <- "Unclassified"
  a23 <- grepl("a2,3",d$Sialylation,fixed=TRUE)
  a26 <- grepl("a2,6",d$Sialylation,fixed=TRUE)
  other <- grepl("a2,8",d$Sialylation,fixed=TRUE)
  if(any(other)) stop("a2,8 annotated in ",obj$organ,"; extend linkage categories before exporting.")
  glycan_cols <- c("Peptide","Peptide Note","Core","Sialylation","Fucosylation","H","N","F","S",obj$map$label)
  tabs <- list(Glycans=d[glycan_cols])
  tabs$Core_Structures <- class_table(obj,core_levels,lapply(core_levels,function(k) core==k))
  tabs$Sialylation_Overall <- class_table(obj,c("Sialylated","Not sialylated"),list(d$S>0,d$S==0))
  tabs$Sialylation_Linkages <- class_table(obj,c("a2,3 only","a2,6 only","Both a2,3 and a2,6","Not sialylated"),
                                        list(a23 & !a26,a26 & !a23,a23 & a26,d$S==0))
  tabs$Number_of_S <- class_table(obj,paste0("S",s_levels),lapply(s_levels,function(k) d$S==k))
  den <- lapply(c("Core 1","Core 2"),function(k) core==k)
  tabs$a23_by_Core <- class_table(obj,c("a2,3 incl. both / Core 1","a2,3 incl. both / Core 2"),
                                 lapply(den,function(k) if(core_ratio_numerator=="within_core") k & a23 else a23),den)
  tabs$a26_by_Core <- class_table(obj,c("a2,6 incl. both / Core 1","a2,6 incl. both / Core 2"),
                                 lapply(den,function(k) if(core_ratio_numerator=="within_core") k & a26 else a26),den)
  tabs$Fucosylation_Overall <- class_table(obj,c("Fucosylated","Not fucosylated"),list(d$F>0,d$F==0))
  tabs$Number_of_F <- class_table(obj,paste0("F",f_levels),lapply(f_levels,function(k) d$F==k))
  tabs
}

mean_table <- function(tab,mapping) {
  cols <- mapping$label
  out <- tab[setdiff(names(tab),cols)]
  for(g in unique(mapping$group)) {
    reps <- mapping$label[mapping$group==g]
    # Deliberately propagate missing values: the mean is of R1, R2 AND R3.
    out[[g]] <- rowMeans(as.matrix(tab[reps]),na.rm=FALSE)
  }
  out
}

write_ratio_workbook <- function(tables,path,means=FALSE) {
  wb <- openxlsx::createWorkbook()
  openxlsx::modifyBaseFont(wb,fontName="Calibri",fontSize=11)
  header <- openxlsx::createStyle(fgFill="#173B50",fontColour="#FFFFFF",textDecoration="bold",wrapText=TRUE,valign="center")
  palette <- c(Stomach="#E8F1F7",Colon="#EDF4E8",Jejunum="#FFF1DE")
  for(sheet in names(tables)) {
    value <- tables[[sheet]]
    blocks <- if(is.data.frame(value)) list(value) else value
    openxlsx::addWorksheet(wb,sheet,gridLines=FALSE)
    # No merges, archive editing, or global filter spanning different organs.
    row <- 1L
    for(tab in blocks) {
      openxlsx::writeData(wb,sheet,tab,startRow=row,withFilter=FALSE,
                          headerStyle=header,keepNA=TRUE,na.string="NA")
      sample_cols <- grep("^[0-9]+_(N|LC)[0-9]+(_R[123])?$",names(tab))
      metadata_cols <- setdiff(seq_len(ncol(tab)),sample_cols)
      openxlsx::setColWidths(wb,sheet,seq_len(ncol(tab)),18)
      openxlsx::setColWidths(wb,sheet,metadata_cols,22)
      for(field in intersect(c("Peptide Note","Class"),names(tab)))
        openxlsx::setColWidths(wb,sheet,match(field,names(tab)),38)
      openxlsx::setRowHeights(wb,sheet,row,30)
      if(nrow(tab)) {
        rr <- row+seq_len(nrow(tab))
        openxlsx::addStyle(wb,sheet,openxlsx::createStyle(numFmt="0.000000"),
                          rows=rr,cols=sample_cols,gridExpand=TRUE,stack=TRUE)
        openxlsx::addStyle(wb,sheet,openxlsx::createStyle(wrapText=TRUE,valign="center"),
                          rows=rr,cols=metadata_cols,gridExpand=TRUE,stack=TRUE)
        openxlsx::setRowHeights(wb,sheet,rr,30)
        if("Organ" %in% names(tab)) {
          organ <- tab$Organ[1]
          openxlsx::addStyle(wb,sheet,openxlsx::createStyle(fgFill=palette[[organ]]),
                            rows=rr,cols=metadata_cols,gridExpand=TRUE,stack=TRUE)
        }
      }
      row <- row+nrow(tab)+2L # Next organ has its own sample headers.
    }
    # First two identifiers remain visible on summary sheets.
    openxlsx::freezePane(wb,sheet,firstActiveRow=2,
                          firstActiveCol=3)
  }
  temp <- tempfile("Oglycan_",tmpdir=dirname(path),fileext=".xlsx")
  on.exit(unlink(temp),add=TRUE)
  # openxlsx 4.2.5 can insert drawing relationships even in a workbook with
  # no drawings. Remove those unused placeholders BEFORE the normal save.
  # These exports contain only cells; no ZIP or XML files are edited.
  wb$worksheets_rels <- lapply(wb$worksheets_rels,function(rels)
    rels[!grepl('/(drawing|vmlDrawing)"',rels)])
  openxlsx::saveWorkbook(wb,temp,overwrite=TRUE)
  check <- openxlsx::loadWorkbook(temp)
  if(!identical(names(check),names(tables))) stop("Workbook validation failed: sheet names.")
  for(sheet in names(tables)) {
    saved <- openxlsx::read.xlsx(temp,sheet=sheet,colNames=FALSE,
                                skipEmptyRows=FALSE,skipEmptyCols=FALSE)
    value <- tables[[sheet]]
    if(is.data.frame(value)) {
      if(nrow(saved)!=nrow(value)+1L || ncol(saved)!=ncol(value))
        stop("Workbook validation failed: ",sheet," dimensions.")
    } else {
      if(sum(saved[[1]]=="Organ",na.rm=TRUE)!=length(value))
        stop("Workbook validation failed: missing organ block in ",sheet)
      for(organ in c("Stomach","Colon","Jejunum"))
        if(!any(saved[[1]]==organ,na.rm=TRUE))
          stop("Workbook validation failed: missing ",organ," in ",sheet)
    }
  }
  if(!file.copy(temp,path,overwrite=TRUE))
    stop("Cannot save ",path,". Close this workbook in Excel and run again.")
}

run_ratio_analysis <- function(input_dir,output_dir=input_dir,files=NULL) {
  if(!requireNamespace("openxlsx",quietly=TRUE)) stop('Install openxlsx first: install.packages("openxlsx")')
  if(!core_ratio_numerator %in% c("all_cores","within_core")) stop("Invalid core_ratio_numerator setting.")
  organs <- c("Stomach","Colon","Jejunum")
  if(is.null(files)) {
    candidates <- list.files(input_dir,pattern="\\.(csv|tsv|txt|xlsx|xls)$",full.names=TRUE,ignore.case=TRUE)
    files <- setNames(vapply(organs,function(organ) {
      hit <- candidates[grepl(organ,basename(candidates),ignore.case=TRUE) & !grepl("^~\\$",basename(candidates))]
      # Prefer raw CSV/TSV/TXT when reference analysis Excel outputs share an organ name.
      raw <- hit[tolower(tools::file_ext(hit)) %in% c("csv","tsv","txt")]
      if(length(raw)) hit <- raw
      if(length(hit)!=1) stop("Expected one input for ",organ,"; found ",length(hit),
        ". Files: ",paste(basename(hit),collapse=", "),". Set input_files explicitly.")
      hit
    },character(1)),organs)
  }
  if(!all(organs %in% names(files))) stop("Name input_files Stomach, Colon, Jejunum.")
  if(any(!file.exists(files[organs]))) stop("Input file missing.")
  dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
  objects <- setNames(lapply(organs,function(organ) { message("Reading ",organ,": ",basename(files[[organ]])); prepare_organ(files[[organ]],organ) }),organs)
  core_levels <- c("Tn",paste("Core",1:4))
  observed <- unique(unlist(lapply(objects,function(o) {
    x <- o$data$Core; ifelse(x %in% as.character(1:4),paste("Core",x),ifelse(x=="","Unclassified",x))
  })))
  core_levels <- c(core_levels,setdiff(observed,core_levels))
  s_levels <- 0:max(vapply(objects,function(o) max(o$data$S),numeric(1)))
  f_levels <- 0:max(vapply(objects,function(o) max(o$data$F),numeric(1)))
  individual <- lapply(objects,organ_tables,core_levels=core_levels,s_levels=s_levels,f_levels=f_levels)
  averages <- lapply(organs,function(organ) lapply(individual[[organ]],mean_table,mapping=objects[[organ]]$map))
  names(averages) <- organs
  assemble <- function(x) {
    out <- setNames(lapply(organs,function(organ) x[[organ]]$Glycans),organs)
    for(sheet in setdiff(names(x[[1]]),"Glycans")) out[[sheet]] <- lapply(x,`[[`,sheet)
    out
  }
  reps <- assemble(individual); means <- assemble(averages)
  # Cross-check exhaustive partitions before exporting.
  for(o in objects) {
    tabs <- individual[[o$organ]]
    for(sheet in c("Core_Structures","Sialylation_Overall","Sialylation_Linkages","Number_of_S","Fucosylation_Overall","Number_of_F")) {
      sums <- colSums(tabs[[sheet]][o$map$label],na.rm=FALSE)
      if(any(abs(sums-1)>1e-10,na.rm=TRUE)) stop("Ratios do not sum to 1: ",o$organ," / ",sheet)
    }
  }
  paths <- file.path(output_dir,c("O_GalNAc_Ratios_Replicates.xlsx","O_GalNAc_Ratios_Means.xlsx"))
  write_ratio_workbook(reps,paths[1]); write_ratio_workbook(means,paths[2],means=TRUE)
  message("Saved:\n",paste(normalizePath(paths,winslash="/"),collapse="\n"))
  invisible(list(paths=paths,replicates=reps,means=means,objects=objects))
}

# Detect the script location independently of R's current working directory.
# source(): use its ofile frame. Rscript: use --file. RStudio Run/selection:
# use the saved active editor document. Fall back to getwd() only if no saved
# script location is available (e.g. code pasted into the console).
find_script_directory <- function() {
  frames <- sys.frames()
  for(i in rev(seq_along(frames))) {
    candidate <- frames[[i]]$ofile
    if(is.character(candidate) && length(candidate)==1L &&
       !is.na(candidate) && nzchar(candidate) && file.exists(candidate))
      return(dirname(normalizePath(candidate,winslash="/",mustWork=TRUE)))
  }
  file_arg <- grep("^--file=",commandArgs(trailingOnly=FALSE),value=TRUE)
  if(length(file_arg)) {
    candidate <- sub("^--file=","",file_arg[1])
    if(file.exists(candidate))
      return(dirname(normalizePath(candidate,winslash="/",mustWork=TRUE)))
  }
  if(requireNamespace("rstudioapi",quietly=TRUE) && rstudioapi::isAvailable()) {
    candidate <- tryCatch(rstudioapi::getActiveDocumentContext()$path,
                          error=function(e) "")
    if(length(candidate)==1L && !is.na(candidate) && nzchar(candidate) && file.exists(candidate))
      return(dirname(normalizePath(candidate,winslash="/",mustWork=TRUE)))
  }
  message("Saved script location unavailable; using current working directory.")
  normalizePath(getwd(),winslash="/",mustWork=TRUE)
}


run_manuscript_clr <- function(means_file, clr_output) {
# O-GalNAc CLR transformation of technically averaged Skyline abundances
# Input: O_GalNAc_Ratios_Means(1).xlsx (Stomach, Colon, Jejunum sheets)
# Run in RStudio with Source, or:
# Rscript O_GalNAc_CLR.R "path/to/input.xlsx" "path/to/output_folder"
# Install once if needed: install.packages(c("readxl", "writexl", "ggplot2", "viridis"))
# Reference: Bennett et al. (2025), doi:10.1038/s41467-025-56249-3
# This implements CLR and explicit zero handling ONLY. It does not reproduce
# glycowork's scale model, ALR selection, imputation or statistical testing.

# -------------------------- USER SETTINGS --------------------------
INPUT_FILE <- means_file                 # Blank opens a file chooser in RStudio.
OUTPUT_DIR <- clr_output                 # Blank creates a dated folder by the input.
EXPORT_DIAGNOSTICS <- FALSE       # TRUE adds one separate workbook in Diagnostics/.
MAKE_PCA <- TRUE
PCA_SCALE_VARIABLES <- FALSE      # FALSE = CLR/Aitchison PCA; TRUE = unit-variance scaling.
PCA_SIZE_MM <- 75                 # Same square canvas as the all_analyses script.
PCA_LABEL_SIZE <- 2.6             # Slightly smaller bold labels (mm).
PCA_ORGAN_OUTLINES <- TRUE        # Descriptive enclosing ellipses, not confidence regions.
PCA_OUTLINE_COLOURS <- c(Stomach = "#F5BC85", Jejunum = "#9CCFE8", Colon = "#CFB2E0")
PCA_OUTLINE_PADDING <- 1.18
PCA_LABEL_COLOURS <- c(Stomach = "#CC5500", Jejunum = "#154360", Colon = "#6A267D")
DONOR_LABELS <- c("71" = "#1.1", "72" = "#1.2", "84" = "#2",
  "96" = "#3.1", "125" = "#3.2")
donor_label <- function(x) {
  ids <- as.character(x)
  labels <- unname(DONOR_LABELS[ids])
  labels[is.na(labels)] <- paste0("#", ids[is.na(labels)])
  labels
}
PLOT_FONT <- "Raleway"
AUTO_INSTALL_FONT_PACKAGES <- TRUE
DOWNLOAD_RALEWAY <- TRUE          # Downloads if no local/registered font is found.
FONT_REGULAR_FILE <- ""           # Optional full path to Raleway-Regular.ttf.
FONT_BOLD_FILE <- ""              # Optional full path to Raleway-Bold.ttf.
MAKE_HEATMAPS <- TRUE             # PNG files in Heatmaps/Clustered and Unclustered.
HEATMAP_DPI <- 600
HEATMAP_TILE_MM <- 4              # Physical width AND height of every tile in every PNG.
# Figure dimensions are calculated from fixed tile size plus labels and legend.
HEATMAP_ORGAN_GAP <- 4/9          # spacing between sample groups
HEATMAP_PATIENT_GAP <- 4/15       # spacing between sample groups
HEATMAP_CLASS_GAP <- 0            # No gaps between F/S classes; order and labels retained.
HEATMAP_SHOW_TITLE <- FALSE
HEATMAP_LABELS <- "number"        # "number" or "structure".
HEATMAP_SCALE_MODE <- "per_plot"  # "per_plot" (auto contrast) or "global".
HEATMAP_MIN <- -4                 # Set NA_real_ for an automatic minimum.
HEATMAP_MAX <- 4                  # Set NA_real_ for an automatic maximum.
# Optional overrides for individual views, applied to both clustered versions:
HEATMAP_LIMITS <- list()          # e.g. list(Stomach_N_vs_LC = c(-5, 5))
MAKE_ALL_STRUCTURE_OVERVIEWS <- TRUE
# All-structure overviews retain within-organ CLR references and show missing
# organ/structure combinations as white, NOT as zero or imputed abundance.
LOG_BASE <- 2                    # CLR log2; set exp(1) for natural-log CLR.
ZERO_FRACTION <- 0.5              # Delta = fraction * smallest positive proportion.
SENSITIVITY_FRACTIONS <- c(0.1, 0.5, 0.9)
NA_AS_ZERO <- TRUE                # Assumption for this workbook: blanks are nondetections.
# Two blank H1N1F1 cells occur in Colon (125_LC2 and 125_LC4).
# Set FALSE to stop instead. Every converted blank is listed in Missing_values.
# Structural absence is not established by a zero; replacement is an assumption.
SHEETS <- c("Stomach", "Colon", "Jejunum")
# -------------------------------------------------------------------

required <- c("readxl", "writexl")
if (MAKE_HEATMAPS) required <- c(required, "ggplot2", "viridis")
if (MAKE_PCA) required <- unique(c(required, "ggplot2", "ggrepel"))
missing_packages <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop(
  "Install packages first: install.packages(c(",
  paste(sprintf('"%s"', missing_packages), collapse = ", "), "))")
FONT_STATUS <- "Plotting disabled"
if (MAKE_HEATMAPS || MAKE_PCA) {
  font_packages <- c("sysfonts", "showtext", "curl", "jsonlite")
  missing_font_packages <- font_packages[!vapply(font_packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_font_packages) && AUTO_INSTALL_FONT_PACKAGES) {
    message("Installing font support: ", paste(missing_font_packages, collapse = ", "))
    tryCatch(utils::install.packages(missing_font_packages, repos = "https://cloud.r-project.org"),
      error = function(e) message("Font package installation failed: ", conditionMessage(e)))
  }
  font_ready <- FALSE
  font_support <- all(vapply(c("sysfonts", "showtext"), requireNamespace, logical(1), quietly = TRUE))
  if (font_support) {
    # Use an already registered face or explicit local paths first.
    font_ready <- PLOT_FONT %in% sysfonts::font_families()
    if (!font_ready && requireNamespace("systemfonts", quietly = TRUE)) {
      tryCatch({
        ft <- systemfonts::system_fonts()
        ft <- ft[tolower(ft$family) == tolower(PLOT_FONT), , drop = FALSE]
        regular <- which(grepl("^(regular|normal|roman)$", ft$style, ignore.case = TRUE))
        bold <- which(grepl("^bold$", ft$style, ignore.case = TRUE))
        if (!nzchar(FONT_REGULAR_FILE) && length(regular)) FONT_REGULAR_FILE <- ft$path[regular[1]]
        if (!nzchar(FONT_BOLD_FILE) && length(bold)) FONT_BOLD_FILE <- ft$path[bold[1]]
      }, error = function(e) message("Local font lookup skipped: ", conditionMessage(e)))
    }
    if (!font_ready && nzchar(FONT_REGULAR_FILE) && nzchar(FONT_BOLD_FILE) &&
        file.exists(FONT_REGULAR_FILE) && file.exists(FONT_BOLD_FILE)) {
      font_ready <- tryCatch({
        sysfonts::font_add(PLOT_FONT, regular = FONT_REGULAR_FILE, bold = FONT_BOLD_FILE)
        TRUE
      }, error = function(e) {message("Local font loading failed: ", conditionMessage(e)); FALSE})
    }
    if (!font_ready && DOWNLOAD_RALEWAY &&
        all(vapply(c("curl", "jsonlite"), requireNamespace, logical(1), quietly = TRUE))) {
      message("Downloading ", PLOT_FONT, " from Google Fonts...")
      font_ready <- tryCatch({
        sysfonts::font_add_google(name = PLOT_FONT, family = PLOT_FONT,
          regular.wt = 400, bold.wt = 700, repo = "https://fonts.gstatic.com/",
          handle = curl::new_handle(connecttimeout = 15, timeout = 45))
        TRUE
      }, error = function(e) {message("Font download failed: ", conditionMessage(e)); FALSE})
    }
  }
  if (font_ready) {
    showtext::showtext_opts(dpi = HEATMAP_DPI)
    showtext::showtext_auto(enable = TRUE)
    FONT_STATUS <- paste(PLOT_FONT, "loaded using showtext; regular and bold requested")
  } else {
    requested_font <- PLOT_FONT
    PLOT_FONT <- "sans"
    if (requireNamespace("showtext", quietly = TRUE)) showtext::showtext_auto(enable = FALSE)
    FONT_STATUS <- paste(requested_font, "unavailable; plots use sans fallback")
    warning(FONT_STATUS, ". Analysis will continue. To retry Raleway, enable internet access or supply local regular/bold font paths.", call. = FALSE)
  }
  message("Plot font: ", FONT_STATUS)
}
if (!nzchar(INPUT_FILE)) {
  if (!interactive()) stop("Supply the input .xlsx path as the first argument.")
  INPUT_FILE <- file.choose()
}
INPUT_FILE <- normalizePath(INPUT_FILE, mustWork = TRUE)
if (MAKE_HEATMAPS && LOG_BASE != 2) stop("These heatmaps use CLR log2. Set LOG_BASE <- 2 or MAKE_HEATMAPS <- FALSE.")
if (!HEATMAP_LABELS %in% c("number", "structure")) stop("Invalid HEATMAP_LABELS.")
if (!HEATMAP_SCALE_MODE %in% c("per_plot", "global")) stop("Invalid HEATMAP_SCALE_MODE.")
if (length(HEATMAP_TILE_MM) != 1L || !is.finite(HEATMAP_TILE_MM) || HEATMAP_TILE_MM <= 0)
  stop("HEATMAP_TILE_MM must be a positive number.")
if (!is.finite(LOG_BASE) || LOG_BASE <= 0 || LOG_BASE == 1) stop("Invalid LOG_BASE.")
if (any(!is.finite(c(ZERO_FRACTION, SENSITIVITY_FRACTIONS))) ||
    any(c(ZERO_FRACTION, SENSITIVITY_FRACTIONS) <= 0) ||
    any(c(ZERO_FRACTION, SENSITIVITY_FRACTIONS) >= 1)) {
  stop("Zero fractions must be between 0 and 1 (exclusive).")
}
if (!nzchar(OUTPUT_DIR)) OUTPUT_DIR <- file.path(dirname(INPUT_FILE),
  paste0("O_GalNAc_CLR_", format(Sys.time(), "%Y%m%d_%H%M%S")))
if (dir.exists(OUTPUT_DIR) && length(list.files(OUTPUT_DIR, all.files = FALSE)))
  stop("Output directory is not empty. Choose a new directory to preserve previous results.")

sample_pattern <- "^[0-9]+_(N|LC)[0-9]+$"

read_organ <- function(sheet) {
  d <- as.data.frame(readxl::read_excel(INPUT_FILE, sheet = sheet,
    .name_repair = "minimal"), stringsAsFactors = FALSE)
  names(d) <- trimws(names(d))
  if (anyDuplicated(names(d))) stop(sheet, ": duplicated column names.")
  if (!"Peptide" %in% names(d)) stop(sheet, ": missing Peptide column.")
  ids <- trimws(as.character(d$Peptide))
  keep <- !is.na(ids) & nzchar(ids)
  d <- d[keep, , drop = FALSE]; ids <- ids[keep]
  samples <- grep(sample_pattern, names(d), value = TRUE)
  if (length(samples) < 2L) stop(sheet, ": fewer than two sample columns found.")
  # Harmonize only missing isomer suffixes according to the existing convention.
  # Do not merge isomers. Review ID_map before comparing organs.
  canonical <- ifelse(grepl("_[a-z]+$", ids), ids, paste0(ids, "_a"))
  if (anyDuplicated(canonical)) stop(sheet, ": duplicate glycan identifiers after suffix mapping; curate them first.")
  missing_cells <- list()
  values <- lapply(samples, function(s) {
    raw <- d[[s]]
    x <- suppressWarnings(as.numeric(as.character(raw)))
    invalid <- !is.na(raw) & nzchar(trimws(as.character(raw))) & is.na(x)
    if (any(invalid)) stop(sheet, "/", s, ": nonnumeric abundance at glycan ", ids[which(invalid)[1]])
    if (anyNA(x) && !NA_AS_ZERO) stop(sheet, "/", s,
      ": blank/NA sample values. Curate them or explicitly set NA_AS_ZERO = TRUE.")
    if (anyNA(x)) missing_cells[[s]] <<- data.frame(Organ = sheet,
      Glycan_ID = canonical[is.na(x)], Sample = s,
      Action = "Blank assumed nondetection and converted to zero")
    if (NA_AS_ZERO) x[is.na(x)] <- 0
    if (any(!is.finite(x)) || any(x < 0)) stop(sheet, "/", s, ": negative or nonfinite abundance.")
    x
  })
  x <- do.call(cbind, values)
  dimnames(x) <- list(canonical, samples)
  if (any(colSums(x) <= 0)) stop(sheet, ": an entire sample has no positive signal.")
  metadata_columns <- setdiff(names(d), c(samples, "Mean (LC)"))
  idmap <- data.frame(Organ = sheet, Glycan_ID = canonical,
    d[, metadata_columns, drop = FALSE], check.names = FALSE)
  list(x = x, idmap = idmap, missing = missing_cells,
       ignored = setdiff(names(d), c(samples, metadata_columns)))
}

# Input matrices have GLYCANS IN ROWS and SAMPLES IN COLUMNS.
transform_clr <- function(x, fraction) {
  dropped <- rownames(x)[rowSums(x > 0) == 0]
  x <- x[rowSums(x > 0) > 0, , drop = FALSE]
  if (nrow(x) < 2L) stop("CLR requires at least two retained glycans.")
  raw_sum <- colSums(x)
  if (any(raw_sum <= 0)) stop("Empty sample after feature selection.")
  p <- sweep(x, 2, raw_sum, "/")
  min_positive <- min(p[p > 0])
  max_zeros <- max(colSums(p == 0))
  # A single matrix-wide delta makes zero handling consistent across samples.
  # Cap the total replacement mass at 0.5 for numerical safety.
  delta <- fraction * min_positive
  if (max_zeros > 0) delta <- min(delta, 0.5 / max_zeros)
  replaced <- p
  for (j in seq_len(ncol(p))) {
    z <- p[, j] == 0
    if (any(z)) {
      replaced[z, j] <- delta
      replaced[!z, j] <- p[!z, j] * (1 - sum(z) * delta)
    }
  }
  if (any(replaced <= 0) || max(abs(colSums(replaced) - 1)) > 1e-10)
    stop("Zero replacement validation failed.")
  logged <- log(replaced, base = LOG_BASE)
  clr <- sweep(logged, 2, colMeans(logged), "-")
  if (any(!is.finite(clr)) || max(abs(colSums(clr))) > 1e-8)
    stop("CLR validation failed.")
  qc <- data.frame(Sample = colnames(x), Original_sum = raw_sum,
    Glycans = nrow(x), Zeros = colSums(p == 0),
    Zero_fraction = colMeans(p == 0), Replacement_delta = delta,
    Total_replacement_mass = colSums(p == 0) * delta,
    CLR_sum = colSums(clr), stringsAsFactors = FALSE)
  list(clr = clr, proportions = p, replaced = replaced, qc = qc, dropped = dropped)
}

wide <- function(x) data.frame(Glycan_ID = rownames(x), x,
  row.names = NULL, check.names = FALSE)
bind_fill <- function(tables) {
  cols <- unique(unlist(lapply(tables, names)))
  tables <- lapply(tables, function(x) {
    for (nm in setdiff(cols, names(x))) x[[nm]] <- NA
    x[, cols, drop = FALSE]
  })
  do.call(rbind, tables)
}

available <- readxl::excel_sheets(INPUT_FILE)
if (!all(SHEETS %in% available)) stop("Missing sheets: ", paste(setdiff(SHEETS, available), collapse = ", "))
organs <- setNames(lapply(SHEETS, read_organ), SHEETS)
all_samples <- unlist(lapply(organs, function(x) colnames(x$x)))
if (anyDuplicated(all_samples)) stop("Sample identifiers must be unique across organ sheets.")
metadata <- do.call(rbind, lapply(names(organs), function(o) {
  s <- colnames(organs[[o]]$x)
  data.frame(Sample = s, Organ = o, Donor = sub("_.*$", "", s),
    Condition = sub("^[0-9]+_(N|LC)[0-9]+$", "\\1", s),
    Harvest_index = as.integer(sub("^[0-9]+_(N|LC)", "", s)),
    stringsAsFactors = FALSE)
}))
metadata$Pair_ID <- paste(metadata$Donor, metadata$Harvest_index, sep = "_")
metadata$Donor_label <- donor_label(metadata$Donor)
metadata$Matched_N_LC <- vapply(metadata$Pair_ID, function(k)
  all(c("N", "LC") %in% metadata$Condition[metadata$Pair_ID == k]), logical(1))
# Harvest_index is the filename suffix, NOT an inferred passage number.

# Full within-organ CLR profiles: each organ has its own reference composition.
matrices <- lapply(organs, function(o) o$x)
# Across-organ output uses a common feature set. Missing rows in an organ are
# NOT silently converted to biological zeros. This is a shared SUBCOMPOSITION.
common <- Reduce(intersect, lapply(matrices, rownames))
if (length(common) >= 2L) {
  matrices$Shared <- do.call(cbind, lapply(matrices, function(x) x[common, , drop = FALSE]))
} else warning("Too few shared glycans; no across-organ CLR generated.")

out <- list()
qc <- list(); sensitivity <- list(); dropped <- list(); pairs <- list()
for (nm in names(matrices)) {
  fit <- transform_clr(matrices[[nm]], ZERO_FRACTION)
  out[[paste0(nm, "_abundance")]] <- wide(fit$proportions)
  out[[paste0(nm, "_zero_replaced")]] <- wide(fit$replaced)
  out[[paste0(nm, "_CLR")]] <- wide(fit$clr)
  qc[[nm]] <- data.frame(Matrix = nm, fit$qc)
  if (length(fit$dropped)) dropped[[nm]] <- data.frame(Matrix = nm, Glycan_ID = fit$dropped)
  for (f in SENSITIVITY_FRACTIONS) {
    alternative <- transform_clr(matrices[[nm]], f)
    difference <- abs(alternative$clr - fit$clr)
    sensitivity[[paste(nm, f)]] <- data.frame(Matrix = nm, Sample = colnames(difference),
      Zero_fraction_setting = f, Max_abs_CLR_change = apply(difference, 2, max),
      Mean_abs_CLR_change = colMeans(difference))
    tag <- gsub("\\.", "p", format(f, scientific = FALSE, trim = TRUE))
    out[[paste0(nm, "_CLR_z", tag)]] <- wide(alternative$clr)
  }
  md <- metadata[metadata$Sample %in% colnames(fit$clr), , drop = FALSE]
  for (key in unique(md$Pair_ID[md$Matched_N_LC])) {
    n <- md$Sample[md$Pair_ID == key & md$Condition == "N"]
    lc <- md$Sample[md$Pair_ID == key & md$Condition == "LC"]
    if (length(n) == 1L && length(lc) == 1L) {
      pairs[[paste(nm, key)]] <- data.frame(Matrix = nm,
        Organ = md$Organ[match(n, md$Sample)], Pair_ID = key,
        Donor = md$Donor[match(n, md$Sample)], N_sample = n, LC_sample = lc,
        Glycan_ID = rownames(fit$clr), LC_minus_N_CLR = fit$clr[, lc] - fit$clr[, n],
        row.names = NULL)
    }
  }
}
readme <- c(
  "Input already averages technical replicates. No further technical averaging is done.",
  "Only Stomach, Colon, Jejunum individual-glycan sheets and donor_N/LC-index columns are read.",
  "Mean (LC) columns and all derived classification/ratio sheets are excluded.",
  "Fractions, percentages or positive intensities are closed to sum 1 per sample.",
  paste0("CLR = log base ", LOG_BASE, "(p) minus mean(log base ", LOG_BASE, "(p)) per sample."),
  "CLR values are log ratios, not percentages or absolute glycan amounts.",
  "Zeros are assumed to be replaceable nondetections, not established structural absences.",
  "Matrix-wide delta = ZERO_FRACTION times the minimum positive closed proportion, capped at 0.5/max zeros.",
  "Each zero becomes delta; observed parts are multiplied by (1 - number of zeros * delta).",
  "This preserves ratios among originally positive parts. Delta is NOT a measured detection limit.",
  paste0("NA_AS_ZERO = ", NA_AS_ZERO, ": when TRUE, blanks are assumed nondetections; see Missing_values. Set FALSE to stop on blanks."),
  "All-zero glycans are removed separately for each matrix and recorded.",
  "ID_map records suffix harmonization: an unsuffixed glycan receives _a; existing suffixes are preserved.",
  "Review ID_map for structural equivalence across organs; code cannot establish isomer identity.",
  "Organ CLR matrices use different reference feature sets. Do NOT concatenate them for between-organ comparison.",
  "Shared CLR uses only glycans listed on every organ sheet; rows absent from a sheet are not filled with zeros.",
  "Shared CLR describes a shared subcomposition and omits organ-specific glycans.",
  "For Shared PCA: prcomp(t(Shared_CLR_matrix), center=TRUE, scale.=FALSE).",
  "Do not sum CLR values to obtain sialylation, fucosylation or core percentages.",
  "Paired_changes are descriptive LC-minus-N CLR differences at matched donor/harvest indices; no p-values.",
  "Donor remains the independent unit for donor-population claims; harvests are nested within donor.",
  "Harvest indices are filename suffixes and are not inferred passage numbers.",
  "Sensitivity reports and alternative CLR matrices assess zero-replacement dependence; they do not validate imputation.",
  "This is deterministic CLR preprocessing, not the complete Bennett et al. glycowork pipeline or its scale model.",
  "Reference: https://doi.org/10.1038/s41467-025-56249-3"
)
out <- c(list(README = data.frame(Note = readme),
  Settings = data.frame(Setting = c("Input", "MD5", "Log_base", "Zero_fraction", "NA_as_zero"),
    Value = c(INPUT_FILE, unname(tools::md5sum(INPUT_FILE)), LOG_BASE, ZERO_FRACTION, NA_AS_ZERO)),
  Sample_metadata = metadata, ID_map = bind_fill(lapply(organs, function(o) o$idmap)),
  QC = do.call(rbind, qc), Zero_sensitivity = do.call(rbind, sensitivity)), out)
if (length(dropped)) out$Dropped_all_zero <- do.call(rbind, dropped)
if (length(pairs)) out$Paired_changes <- do.call(rbind, pairs)
missing_tables <- unlist(lapply(organs, function(o) o$missing), recursive = FALSE)
if (length(missing_tables)) {
  out$Missing_values <- do.call(rbind, missing_tables)
  warning(nrow(out$Missing_values), " blank cell(s) assumed nondetections. See the Notes tab in the results workbook.")
}
membership <- sort(unique(unlist(lapply(organs, function(o) rownames(o$x)))))
out$Feature_membership <- data.frame(Glycan_ID = membership,
  as.data.frame(setNames(lapply(organs, function(o) membership %in% rownames(o$x)), names(organs))),
  Shared = membership %in% common, check.names = FALSE)
# Compact default: ONE Excel workbook, with four result tabs and one Notes tab.
# All transformations and sensitivity checks above still run before export.
notes <- data.frame(Topic = c("Input", "Input MD5", "Transformation", "Stomach_CLR",
  "Colon_CLR", "Jejunum_CLR", "Shared_CLR", "Important comparison rule",
  "Original percentages", "Zero replacement", "Blank cells", "Glycan identifiers",
  "Sample identifiers", "Statistical testing", "Scope", "Reference", "Extra outputs"),
  Detail = c(INPUT_FILE, unname(tools::md5sum(INPUT_FILE)),
    paste0("CLR log base ", LOG_BASE, ": log(abundance) minus the sample mean of log(abundances). Rows are glycans; columns are samples."),
    "Full stomach profile. Use for comparisons within stomach.",
    "Full colon profile. Use for comparisons within colon.",
    "Full jejunum profile. Use for comparisons within jejunum.",
    paste0(length(common), " glycans shared across all organs. Use this common reference set for across-organ comparisons; organ-specific glycans are omitted."),
    "Do not combine the three organ-specific CLR tabs for across-organ analyses: their reference glycan sets differ.",
    "Use the original input workbook to calculate sialylation, fucosylation and core percentages. Do not sum CLR values.",
    paste0("Multiplicative replacement: delta = ", ZERO_FRACTION, " times the matrix minimum positive proportion; capped at 0.5/max zeros. Positive ratios are preserved. This is an assumption, not a measured detection limit."),
    paste0("NA_AS_ZERO = ", NA_AS_ZERO, ". Converted blank cells are listed below, if present."),
    "Missing isomer suffixes receive _a; existing suffixes are preserved. Structural equivalence across organs requires review.",
    "Example 71_LC2 = donor 71, LC condition, harvest index 2. Harvest index is not a passage number. Technical replicates are already averaged.",
    "No p-values are calculated. Repeated harvests remain nested within donors.",
    "CLR preprocessing only; does not implement the complete paper pipeline or scale model.",
    "Bennett et al. 2025. https://doi.org/10.1038/s41467-025-56249-3",
    "Set EXPORT_DIAGNOSTICS = TRUE only if you need the separate detailed diagnostic workbook."),
  stringsAsFactors = FALSE)
if ("Missing_values" %in% names(out)) {
  m <- out$Missing_values
  notes <- rbind(notes, data.frame(Topic = "Blank converted to zero",
    Detail = paste(m$Organ, m$Glycan_ID, m$Sample, sep = " / ")))
}
for (nm in names(matrices)) {
  q <- out$QC[out$QC$Matrix == nm, , drop = FALSE]
  s <- out$Zero_sensitivity[out$Zero_sensitivity$Matrix == nm, , drop = FALSE]
  notes <- rbind(notes, data.frame(Topic = paste(nm, "checks"), Detail = paste0(
    nrow(q), " samples; ", unique(q$Glycans), " retained glycans; ", sum(q$Zeros),
    " zeros replaced; delta = ", signif(unique(q$Replacement_delta), 5),
    "; maximum absolute CLR change across zero sensitivity settings = ",
    signif(max(s$Max_abs_CLR_change), 5), ". All finite-value, closure and CLR-centering checks passed.")))
}
if (length(dropped)) {
  d <- out$Dropped_all_zero
  notes <- rbind(notes, data.frame(Topic = "All-zero glycan removed",
    Detail = paste(d$Matrix, d$Glycan_ID, sep = " / ")))
}
# Numbering follows the reference script: residue mass, composition, then ID.
glycan_ids <- sort(unique(unlist(lapply(matrices, rownames))))
residues <- function(symbol) vapply(glycan_ids, function(g) {
  hit <- regmatches(g, regexec(paste0(symbol, "([0-9]+)"), g))[[1]]
  if (length(hit) == 2L) as.numeric(hit[2]) else 0
}, numeric(1))
glycan_key <- data.frame(Glycan_ID = glycan_ids, H = residues("H"),
  N = residues("N"), F = residues("F"), S = residues("S"), X = residues("X"))
glycan_key$Mass <- with(glycan_key, H * 162.0528234315 + N * 203.0793725330 +
  F * 146.0579088090 + S * 291.0954165060 + X * 132.0422587450)
glycan_key <- glycan_key[with(glycan_key, order(Mass, H, N, F, S, X, Glycan_ID)), ]
glycan_key$Number <- seq_len(nrow(glycan_key))
glycan_key <- glycan_key[, c("Number", "Glycan_ID", "Mass", "H", "N", "F", "S", "X")]

# Every plot has a companion workbook. Numeric values retain full precision.
# Heatmap annotation columns follow the figure key; numbers are NOT reassigned.
annotated_matrix <- function(x) {
  k <- glycan_key[match(rownames(x), glycan_key$Glycan_ID), , drop = FALSE]
  stopifnot(!anyNA(k$Glycan_ID))
  annotation <- data.frame(
    "Glycan Number" = k$Number, Structure = k$Glycan_ID,
    FS_Class = ifelse(k$F > 0 & k$S > 0, "F+S",
      ifelse(k$F > 0, "F_only", ifelse(k$S > 0, "S_only", "None"))),
    H = k$H, N = k$N, F = k$F, S = k$S, X = k$X,
    check.names = FALSE, stringsAsFactors = FALSE)
  data.frame(annotation, x, row.names = NULL, check.names = FALSE)
}

# ----------------------- CLR HEATMAPS ------------------------------
# CLR is computed on every preparation FIRST. For donor/condition summaries,
# average its CLR values across harvests; organ means then weight donors equally.
# Different full organ matrices are never combined into an across-organ heatmap.
make_clr_heatmaps <- function() {
  library(ggplot2)
  clr_matrices <- lapply(names(matrices), function(nm) {
    d <- out[[paste0(nm, "_CLR")]]
    x <- as.matrix(d[, -1, drop = FALSE]); rownames(x) <- d$Glycan_ID; x
  })
  names(clr_matrices) <- names(matrices)
  donor_ids <- c("71", "72", "84", "96", "125")
  organ_order <- c("Stomach", "Jejunum", "Colon")
  jobs <- list()
  # Return rows = displayed samples/groups; columns = glycans.
  summarize_matrix <- function(x, mode) {
    md <- metadata[match(colnames(x), metadata$Sample), , drop = FALSE]
    key <- paste(md$Organ, md$Donor, md$Condition, sep = "|")
    first_keys <- unique(key)
    donor_means <- t(vapply(first_keys, function(k)
      rowMeans(x[, key == k, drop = FALSE]), numeric(nrow(x))))
    colnames(donor_means) <- rownames(x)
    dd <- md[match(first_keys, key), , drop = FALSE]
    ord <- order(match(dd$Organ, organ_order), match(dd$Donor, donor_ids),
      dd$Donor, match(dd$Condition, c("N", "LC")))
    donor_means <- donor_means[ord, , drop = FALSE]; dd <- dd[ord, , drop = FALSE]
    if (mode == "donor") {
      rownames(donor_means) <- paste(dd$Organ, paste0("#", dd$Donor), dd$Condition)
      return(donor_means)
    }
    groups <- paste(dd$Organ, dd$Condition)
    ordered <- unlist(lapply(organ_order, function(o) paste(o, c("N", "LC"))))
    ordered <- ordered[ordered %in% groups]
    z <- t(vapply(ordered, function(k)
      colMeans(donor_means[groups == k, , drop = FALSE]), numeric(ncol(donor_means))))
    colnames(z) <- colnames(donor_means); rownames(z) <- ordered; z
  }
  add_job <- function(name, x, title, height) {
    if (nrow(x) && ncol(x)) jobs[[name]] <<- list(x = x, title = title, height = height)
  }
  for (o in organ_order) {
    x <- clr_matrices[[o]]
    add_job(paste0(o, "_N_vs_LC"), summarize_matrix(x, "organ"),
      paste(o, "N vs LC"), 3)
    add_job(paste0(o, "Patients_N_vs_LC"), summarize_matrix(x, "donor"),
      paste(o, "by patient"), 4)
    md <- metadata[match(colnames(x), metadata$Sample), , drop = FALSE]
    ord <- order(match(md$Donor, donor_ids), md$Donor,
      match(md$Condition, c("N", "LC")), md$Harvest_index)
    detailed <- t(x[, ord, drop = FALSE])
    add_job(paste0(o, "All_preparations"), detailed,
      paste(o, "individual preparations"), 6)
  }
  if ("Shared" %in% names(clr_matrices)) {
    x <- clr_matrices$Shared
    grouped <- summarize_matrix(x, "organ")
    add_job("Three_organs_N", grouped[grepl(" N$", rownames(grouped)), , drop = FALSE],
      "Three organs - N (shared glycans)", 3)
    add_job("Three_organs_LC", grouped[grepl(" LC$", rownames(grouped)), , drop = FALSE],
      "Three organs - LC (shared glycans)", 3)
    add_job("Three_organs_N_vs_LC", grouped,
      "Three organs - N vs LC (shared glycans)", 6)
    add_job("All_patients_N_vs_LC", summarize_matrix(x, "donor"),
      "All patients - N vs LC (shared glycans)", 6)
  }
  if (MAKE_ALL_STRUCTURE_OVERVIEWS) {
    full_view <- function(mode) {
      blocks <- lapply(organ_order, function(o) {
        v <- summarize_matrix(clr_matrices[[o]], mode)
        z <- matrix(NA_real_, nrow(v), nrow(glycan_key),
          dimnames = list(rownames(v), glycan_key$Glycan_ID))
        z[, colnames(v)] <- v
        z
      })
      do.call(rbind, blocks)
    }
    all_grouped <- full_view("organ")
    add_job("All_structures_Three_organs_N_vs_LC", all_grouped,
      "All structures - organ CLR references; white = not listed", 6)
    add_job("All_structures_All_patients_N_vs_LC", full_view("donor"),
      "All patients - organ CLR references; white = not listed", 6)
  }
  jobs <- jobs[c("All_structures_Three_organs_N_vs_LC", "All_structures_All_patients_N_vs_LC")]
  # Limits use the values actually plotted, including every displayed sample.
  # Do not force symmetry: an asymmetric range uses the inferno palette fully.
  global_range <- range(unlist(lapply(jobs, function(j) as.vector(j$x))), na.rm = TRUE)
  plot_limits <- list(); clipping_notes <- character()
  for (nm in names(jobs)) {
    r <- if (HEATMAP_SCALE_MODE == "global") global_range else range(jobs[[nm]]$x, na.rm = TRUE)
    limits <- c(floor(r[1] * 2)/2, ceiling(r[2] * 2)/2)
    if (!is.na(HEATMAP_MIN)) limits[1] <- HEATMAP_MIN
    if (!is.na(HEATMAP_MAX)) limits[2] <- HEATMAP_MAX
    if (!is.null(HEATMAP_LIMITS[[nm]])) limits <- HEATMAP_LIMITS[[nm]]
    if (length(limits) != 2L || any(!is.finite(limits)) || limits[1] > limits[2])
      stop("Invalid heatmap limits for ", nm)
    if (limits[1] == limits[2]) limits <- limits + c(-0.5, 0.5)
    plot_limits[[nm]] <- limits
    clipped <- sum(jobs[[nm]]$x < limits[1] | jobs[[nm]]$x > limits[2], na.rm = TRUE)
    if (clipped) {
      warning(nm, ": ", clipped, " cells exceed manual limits; colours saturate at the endpoints.")
      clipping_notes <- c(clipping_notes, paste(nm, clipped, "cells colour-saturated by manual limits"))
    }
  }
  palette <- viridis::inferno(256)
  # Fix the physical PANEL dimensions, not just the device aspect ratio.
  # ggplot's coord_fixed alone makes tiles square but does not fix their size
  # between figures with different labels, legends or numbers of samples.
  save_fixed_tiles <- function(p, path) {
    tile_inches <- HEATMAP_TILE_MM / 25.4
    built <- ggplot_build(p)
    panel <- built$layout$panel_params[[1]]
    panel_width <- diff(panel$x.range) * tile_inches
    panel_height <- diff(panel$y.range) * tile_inches
    # Use an off-screen metrics device to measure all non-panel grobs.
    grDevices::pdf(file = NULL, width = 10, height = 10)
    sizing <- tryCatch({
      g <- ggplotGrob(p)
      slot <- which(g$layout$name == "panel")
      if (length(slot) != 1L) stop("Expected one heatmap panel.")
      pc <- seq.int(g$layout$l[slot], g$layout$r[slot])
      pr <- seq.int(g$layout$t[slot], g$layout$b[slot])
      if (length(pc) != 1L || length(pr) != 1L) stop("Unexpected panel layout.")
      g$widths[pc] <- grid::unit(panel_width, "in")
      g$heights[pr] <- grid::unit(panel_height, "in")
      g$respect <- FALSE
      width <- grid::convertWidth(sum(g$widths), "in", valueOnly = TRUE)
      height <- grid::convertHeight(sum(g$heights), "in", valueOnly = TRUE)
      list(grob = g, width = width, height = height)
    }, finally = grDevices::dev.off())
    # Rounding the canvas up to whole pixels does not rescale the fixed panel.
    grDevices::png(path, width = ceiling(sizing$width * HEATMAP_DPI),
      height = ceiling(sizing$height * HEATMAP_DPI), res = HEATMAP_DPI, bg = "white")
    tryCatch({grid::grid.newpage(); grid::grid.draw(sizing$grob)},
      finally = grDevices::dev.off())
  }
  for (variant in "Clustered") {
    dir.create(file.path(OUTPUT_DIR, "Heatmaps", variant), recursive = TRUE, showWarnings = FALSE)
    for (nm in names(jobs)) {
      job <- jobs[[nm]]; x <- job$x
      before_order <- t(x)
      glycan_order <- glycan_key$Glycan_ID[glycan_key$Glycan_ID %in% colnames(x)]
      class_of <- function(ids) {
        k <- glycan_key[match(ids, glycan_key$Glycan_ID), ]
        ifelse(k$F > 0 & k$S > 0, "Both",
          ifelse(k$F > 0, "Fucosylation", ifelse(k$S > 0, "Sialylation", "No capping")))
      }
      # Match the reference F/S grouping in BOTH variants. The clustered
      # variant clusters glycans WITHIN each class, never across classes.
      class_levels <- c("Fucosylation", "Sialylation", "Both", "No capping")
      glycan_order <- unlist(lapply(class_levels, function(cls) {
        ids <- glycan_order[class_of(glycan_order) == cls]
        if (variant != "Clustered" || length(ids) < 2L) return(ids)
        v <- x[, ids, drop = FALSE]
        if (!anyNA(v)) return(ids[stats::hclust(stats::dist(t(v)), method = "complete")$order])
        # Missing overview cells remain missing. Cluster within equal-coverage
        # subsets inside each class rather than inventing measurements.
        coverage <- apply(!is.na(v), 2, paste0, collapse = "")
        unlist(lapply(unique(coverage), function(block) {
          members <- ids[coverage == block]
          rows <- !is.na(v[, members[1]])
          if (length(members) < 2L) return(members)
          members[stats::hclust(stats::dist(t(v[rows, members, drop = FALSE])),
            method = "complete")$order]
        }), use.names = FALSE)
      }), use.names = FALSE)
      x <- x[, glycan_order, drop = FALSE]
      # Columns = samples/groups; rows = glycans, with real blank gutters.
      sample_labels <- rownames(x)
      sample_organ <- vapply(sample_labels, function(label) {
        if (label %in% metadata$Sample) metadata$Organ[match(label, metadata$Sample)]
        else sub(" .*", "", label)
      }, character(1))
      sample_patient <- vapply(sample_labels, function(label) {
        if (label %in% metadata$Sample) metadata$Donor[match(label, metadata$Sample)]
        else if (grepl("#", label)) sub(".*#([0-9]+).*", "\\1", label) else ""
      }, character(1))
      condition <- ifelse(grepl("LC", sample_labels), "LC", "N")
      xpos <- seq_along(sample_labels)
      if (length(xpos) > 1L) for (i in 2:length(xpos)) {
        gap <- if (sample_organ[i] != sample_organ[i-1]) HEATMAP_ORGAN_GAP else
          if (sample_patient[i] != sample_patient[i-1]) HEATMAP_PATIENT_GAP else 0
        xpos[i:length(xpos)] <- xpos[i:length(xpos)] + gap
      }
      classes <- class_of(glycan_order)
      ypos <- seq_along(glycan_order)
      if (length(ypos) > 1L) for (i in 2:length(ypos)) {
        if (classes[i] != classes[i-1]) ypos[i:length(ypos)] <-
          ypos[i:length(ypos)] + HEATMAP_CLASS_GAP
      }
      ypos <- max(ypos) + 1 - ypos
      grid <- expand.grid(Sample = sample_labels, Glycan = glycan_order, stringsAsFactors = FALSE)
      grid$CLR <- as.vector(x)
      grid$X <- xpos[match(grid$Sample, sample_labels)]
      grid$Y <- ypos[match(grid$Glycan, glycan_order)]
      label_colours <- c("Stomach N" = "#FFBD99", "Stomach LC" = "#FF681F",
        "Jejunum N" = "#91D9FF", "Jejunum LC" = "#00A9E0",
        "Colon N" = "#EF91E8", "Colon LC" = "#C51BA8")
      display_samples <- vapply(sample_labels, function(label) {
        if (label %in% metadata$Sample) {
          m <- metadata[match(label, metadata$Sample), ]
          return(paste(m$Organ, donor_label(m$Donor), paste0(m$Condition, m$Harvest_index)))
        }
        for (raw_id in names(DONOR_LABELS))
          label <- gsub(paste0("#", raw_id, "(?= |$)"), DONOR_LABELS[[raw_id]], label, perl = TRUE)
        label
      }, character(1))
      top <- data.frame(X = xpos, Y = max(ypos) + 0.8, Label = display_samples,
        Colour = unname(label_colours[paste(sample_organ, condition)]))
      top$Colour[is.na(top$Colour)] <- "black"
      ann <- do.call(rbind, lapply(class_levels, function(cls) {
        z <- ypos[classes == cls]
        if (!length(z)) return(NULL)
        data.frame(Class = cls, Lower = min(z)-0.45, Upper = max(z)+0.45,
          Mid = mean(range(z)), X = max(xpos)+0.75)
      }))
      glycan_labels <- if (HEATMAP_LABELS == "number")
        as.character(glycan_key$Number[match(glycan_order, glycan_key$Glycan_ID)]) else glycan_order
      p <- ggplot(grid, aes(x = X, y = Y, fill = CLR)) +
        geom_tile(width = 1, height = 1) +
        geom_text(data = top, aes(x = X, y = Y, label = Label, colour = Colour),
          inherit.aes = FALSE, angle = 90, hjust = 0, size = 3, fontface = "bold", family = PLOT_FONT) +
        scale_colour_identity() +
        geom_segment(data = ann, aes(x = X, xend = X, y = Lower, yend = Upper),
          inherit.aes = FALSE, linewidth = 0.4) +
        geom_text(data = ann, aes(x = X+0.35, y = Mid, label = Class),
          inherit.aes = FALSE, angle = 270, size = 2.8, family = PLOT_FONT) +
        scale_x_continuous(breaks = NULL, expand = expansion(add = c(0.5, 1.8))) +
        scale_y_continuous(breaks = ypos, labels = glycan_labels,
          expand = expansion(add = c(0.6, 4.8))) +
        scale_fill_gradientn(colours = palette, limits = plot_limits[[nm]],
          breaks = pretty(plot_limits[[nm]], n = 5), na.value = "white",
          oob = function(v, range, ...) pmin(pmax(v, range[1]), range[2]), name = "CLR log2") +
        coord_fixed(clip = "off") + theme_minimal(base_size = 8, base_family = PLOT_FONT) +
        theme(axis.title = element_blank(), axis.text.x = element_blank(),
          axis.text.y = element_text(size = 7), panel.grid = element_blank(),
          legend.position = "right", plot.margin = margin(8, 12, 8, 8),
          plot.title = element_text(hjust = 0.5, face = "bold", size = 10))
      if (HEATMAP_SHOW_TITLE) p <- p + labs(title = job$title)
      save_fixed_tiles(p, file.path(OUTPUT_DIR, "Heatmaps", variant, paste0(nm, "_CLR2.png")))
      # x is samples x glycans; transpose to match the visible top-to-bottom rows.
      plotted <- t(x)
      colour_values <- pmin(pmax(plotted, plot_limits[[nm]][1]), plot_limits[[nm]][2])
      dimnames(colour_values) <- dimnames(plotted)
      export_notes <- data.frame(Note = c(
        "Before_plot: aggregated CLR values before glycan reordering; glycans in rows.",
        "After_plot: exact tile CLR values, rows TOP TO BOTTOM and columns LEFT TO RIGHT as in the PNG.",
        "Colour_values: CLR values clipped to legend endpoints for colour mapping only; After_plot keeps original values.",
        "No row z-scoring, extra logarithm, or numeric transformation is applied by plotting.",
        "All-structure overview blanks remain NA (not zero); each organ retains its own CLR reference.",
        "Glycan Number retains the global figure key. Structure uses the harmonized ID (see ID_map in diagnostics)."))
      writexl::write_xlsx(list(Notes = export_notes,
        Before_plot = annotated_matrix(before_order),
        After_plot = annotated_matrix(plotted),
        Colour_values = annotated_matrix(colour_values),
        Column_order = data.frame(Position = seq_along(sample_labels),
          Matrix_column = sample_labels, Plot_label = display_samples,
          Organ = sample_organ, Donor = sample_patient, Condition = condition,
          check.names = FALSE),
        Colour_limits = data.frame(Minimum = plot_limits[[nm]][1], Maximum = plot_limits[[nm]][2])),
        file.path(OUTPUT_DIR, "Heatmaps", variant, paste0(nm, "_CLR2_matrices.xlsx")))
    }
  }
  heatmap_notes <- data.frame(Topic = c("Heatmap style", "Heatmap colour scale", "Heatmap clustering",
      "Heatmap aggregation", "Heatmap numbering", "Heatmap files"),
    Detail = c(paste0("Vertical glycan rows and sample columns; inferno palette; each tile is ", HEATMAP_TILE_MM,
      " x ", HEATMAP_TILE_MM, " mm in every image. Figure canvas fits panel, labels and legend. F/S class and organ/patient gaps preserved. DPI = ", HEATMAP_DPI, "."),
      paste0("CLR log2; ", HEATMAP_SCALE_MODE, " automatic ranges unless overridden. All displayed values fit the automatic range. Different ranges mean colours cannot be compared directly between images; compare the legends or select global limits. No z-scoring or extra logarithm."),
      "Both variants group glycan rows by Fucosylation, Sialylation, Both, No capping. Clustered versions use Euclidean distance and complete linkage within each class; unclustered versions use mass order within each class. Sample columns stay fixed, separated by organ and patient gaps. Overviews further partition by coverage without filling missing cells.",
      "CLR transformed per preparation first. Donor-condition panels average harvest CLR values; organ-condition panels then average donors equally. No significance is inferred.",
      "Numbers are assigned by glycan residue mass across this input; see Glycan_key. Verify against existing figure numbering if the input feature list changes.",
      paste0(length(jobs), " manuscript views saved under Heatmaps/Clustered.")))
  heatmap_notes <- rbind(heatmap_notes, data.frame(Topic = "All-structure overview",
    Detail = "Includes the union of organ glycan lists. White means not listed for that organ, not an established absence. Values retain organ-specific CLR references: use these views to inspect within-organ patterns; use Shared_CLR for direct cross-organ comparisons."))
  heatmap_notes <- rbind(heatmap_notes, data.frame(Topic = paste(names(plot_limits), "colour limits"),
    Detail = vapply(plot_limits, function(z) paste(z, collapse = " to "), character(1))))
  if (length(clipping_notes)) heatmap_notes <- rbind(heatmap_notes,
    data.frame(Topic = "Manual colour saturation", Detail = clipping_notes))
  heatmap_notes
}


# ------------------------- CLR PCA ---------------------------------
# Across-organ PCA uses the shared glycan set, not concatenated organ CLRs.
# Do not fill absent organ-specific structures with assumed nondetections.
make_clr_pca <- function() {
  if (!"Shared_CLR" %in% names(out)) stop("PCA needs at least two shared glycans.")
  library(ggplot2)
  shared <- out$Shared_abundance
  abundance <- as.matrix(shared[, -1, drop = FALSE])
  rownames(abundance) <- shared$Glycan_ID
  md <- metadata[match(colnames(abundance), metadata$Sample), , drop = FALSE]
  organ_order <- c("Stomach", "Jejunum", "Colon")
  md <- md[order(match(md$Organ, organ_order), as.integer(md$Donor),
    md$Harvest_index, match(md$Condition, c("N", "LC"))), , drop = FALSE]
  abundance <- abundance[, md$Sample, drop = FALSE]
  keys <- paste(md$Organ, md$Donor, md$Condition, sep = "_")
  unique_keys <- unique(keys)
  donor_abundance <- vapply(unique_keys, function(k)
    rowMeans(abundance[, keys == k, drop = FALSE]), numeric(nrow(abundance)))
  rownames(donor_abundance) <- rownames(abundance)
  colnames(donor_abundance) <- unique_keys
  donor_md <- md[match(unique_keys, keys), , drop = FALSE]
  donor_md$Sample <- unique_keys
  donor_md$Pair_ID <- paste(donor_md$Organ, donor_md$Donor, sep = "_")
  donor_md$Matched_N_LC <- vapply(donor_md$Pair_ID, function(k)
    all(c("N", "LC") %in% donor_md$Condition[donor_md$Pair_ID == k]), logical(1))
  donor_md$Harvest_index <- NA_integer_
  donor_md$N_preparations <- as.integer(table(factor(keys, levels = unique_keys)))
  md$N_preparations <- 1L
  # Means are formed from ORIGINAL shared-subcomposition proportions, then CLR.
  donor_fit <- transform_clr(donor_abundance, ZERO_FRACTION)
  preparation_clr <- as.matrix(out$Shared_CLR[, -1, drop = FALSE])
  rownames(preparation_clr) <- out$Shared_CLR$Glycan_ID
  preparation_clr <- preparation_clr[, md$Sample, drop = FALSE]
  colours <- c(Stomach_N="#FFB347", Stomach_LC="#CC5500",
    Jejunum_N="#5DADE2", Jejunum_LC="#154360", Colon_N="#C39BD3", Colon_LC="#4A235A")
  shapes <- c("71"=21, "72"=22, "84"=23, "96"=24, "125"=25)
  extra <- setdiff(unique(md$Donor), names(shapes))
  if (length(extra)) shapes <- c(shapes, setNames(rep(21:25, length.out = length(extra)), extra))
  fit_pca <- function(clr, info, level) {
    varying <- apply(clr, 1, stats::sd) > sqrt(.Machine$double.eps)
    if (sum(varying) < 2L || ncol(clr) < 3L) stop("Too few variable features/samples for PCA.")
    fit <- stats::prcomp(t(clr[varying, , drop = FALSE]), center = TRUE, scale. = PCA_SCALE_VARIABLES)
    if (length(fit$sdev) < 2L || fit$sdev[2] <= sqrt(.Machine$double.eps))
      stop("Fewer than two usable principal components.")
    scores <- info
    scores$Label_colour <- unname(PCA_LABEL_COLOURS[as.character(scores$Organ)])
    scores$Level <- level
    scores$PC1 <- fit$x[, 1]; scores$PC2 <- fit$x[, 2]
    scores$Group <- factor(paste(scores$Organ, scores$Condition, sep = "_"), levels = names(colours))
    scores$Donor <- factor(scores$Donor, levels = names(shapes))
    scores$Display_Label <- if (level == "Donor_means") paste(donor_label(scores$Donor), scores$Condition) else
      paste(donor_label(scores$Donor), paste0(scores$Condition, scores$Harvest_index))
    if (anyDuplicated(paste(scores$Pair_ID, scores$Condition))) stop("Duplicate PCA pair/condition identifiers.")
    n <- scores[scores$Condition == "N", ]; lc <- scores[scores$Condition == "LC", ]
    pairs <- merge(n[, c("Pair_ID", "PC1", "PC2")], lc[, c("Pair_ID", "PC1", "PC2")],
      by = "Pair_ID", suffixes = c("_N", "_LC"))
    loadings <- data.frame(Level = level, Glycan_ID = rownames(fit$rotation),
      PC1 = fit$rotation[, 1], PC2 = fit$rotation[, 2], row.names = NULL)
    variance <- fit$sdev^2 / sum(fit$sdev^2)
    before <- clr[varying, , drop = FALSE]
    centered <- sweep(t(before), 2, fit$center, "-")
    if (is.numeric(fit$scale)) centered <- sweep(centered, 2, fit$scale, "/")
    # Verify the exported matrix reproduces every score from the fitted PCA.
    stopifnot(isTRUE(all.equal(unname(centered %*% fit$rotation),
      unname(fit$x), tolerance = 1e-8)))
    list(scores = scores, pairs = pairs, loadings = loadings, variance = variance,
      clr = clr, before = before, centered = t(centered), fit = fit,
      feature_filter = data.frame(Glycan_ID = rownames(clr), Included = varying))
  }
  results <- list(Donor_means = fit_pca(donor_fit$clr, donor_md, "Donor_means"))
  organ_envelopes <- function(scores) {
    # Geometric enclosing ellipses, with a minimum minor axis for two-point
    # groups. No probability level, donor-population inference or significance.
    spans <- c(diff(range(scores$PC1)), diff(range(scores$PC2)))
    spans[!is.finite(spans) | spans == 0] <- 1
    envelopes <- list()
    for (o in organ_order) {
      pts <- as.matrix(scores[scores$Organ == o, c("PC1", "PC2"), drop = FALSE])
      if (nrow(pts) < 2L) next
      normalized <- sweep(pts, 2, spans, "/")
      centre <- colMeans(normalized)
      centered <- sweep(normalized, 2, centre, "-")
      eig <- eigen(stats::cov(normalized), symmetric = TRUE)
      # The 0.04 minimum is a visual width in full-axis-span units.
      axes <- sqrt(pmax(eig$values, 0.04^2))
      rotated <- centered %*% eig$vectors
      radius <- max(1, sqrt(rowSums(sweep(rotated, 2, axes, "/")^2))) * PCA_OUTLINE_PADDING
      angles <- seq(0, 2*pi, length.out = 201)
      boundary <- sweep(cbind(cos(angles), sin(angles)), 2, axes * radius, "*") %*% t(eig$vectors)
      boundary <- sweep(sweep(boundary, 2, centre, "+"), 2, spans, "*")
      envelopes[[o]] <- data.frame(PC1 = boundary[, 1], PC2 = boundary[, 2])
    }
    envelopes
  }
  for (level in names(results)) {
    r <- results[[level]]; scores <- r$scores
    envelopes <- if (PCA_ORGAN_OUTLINES) organ_envelopes(scores) else list()
    path <- file.path(OUTPUT_DIR, "PCA", level)
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
    for (paired in TRUE) for (labelled in TRUE) {
      p <- ggplot() + theme_classic(base_size = 7.5, base_family = PLOT_FONT) +
        geom_hline(yintercept = 0, linetype = "dotted", colour = "grey85", linewidth = 0.25) +
        geom_vline(xintercept = 0, linetype = "dotted", colour = "grey85", linewidth = 0.25)
      for (o in names(envelopes)) {
        p <- p + geom_polygon(data = envelopes[[o]], aes(PC1, PC2), inherit.aes = FALSE,
          fill = unname(PCA_OUTLINE_COLOURS[o]), alpha = 0.10, colour = NA) +
          geom_path(data = envelopes[[o]], aes(PC1, PC2), inherit.aes = FALSE,
            colour = unname(PCA_OUTLINE_COLOURS[o]), linewidth = 0.35)
      }
      if (paired && nrow(r$pairs)) p <- p + geom_segment(data = r$pairs,
        aes(x = PC1_N, y = PC2_N, xend = PC1_LC, yend = PC2_LC),
        colour = "grey35", linewidth = 0.35,
        arrow = grid::arrow(length = grid::unit(0.8, "mm"), type = "open"))
      small <- level == "Preparation_means"
      p <- p + geom_point(data = scores[scores$Condition == "N", ],
        aes(PC1, PC2, fill = Group, shape = Donor), size = if (small) 2.6 else 3.4,
        stroke = 0.55, colour = "grey25") +
        geom_point(data = scores[scores$Condition == "LC", ],
          aes(PC1, PC2, fill = Group, shape = Donor), size = if (small) 1.9 else 2.5,
          stroke = 0.45, colour = "grey20") +
        scale_fill_manual(values = colours, limits = names(colours),
          labels = c("Stomach N", "Stomach LC", "Jejunum N", "Jejunum LC", "Colon N", "Colon LC"), drop = FALSE) +
        scale_shape_manual(values = shapes, limits = names(shapes), labels = donor_label(names(shapes)), drop = FALSE) +
        scale_colour_identity(guide = "none") +
        scale_x_continuous(breaks = function(x) pretty(x, n = 3), expand = expansion(mult = 0.15)) +
        scale_y_continuous(breaks = function(x) pretty(x, n = 3), expand = expansion(mult = 0.18)) +
        coord_cartesian(clip = "off") +
        labs(x = sprintf("PC1 (%.1f%%)", 100*r$variance[1]), y = sprintf("PC2 (%.1f%%)", 100*r$variance[2])) +
        guides(fill = guide_legend(title = NULL, order = 1, ncol = 3,
          override.aes = list(shape = 21, size = 1.8)),
          shape = guide_legend(title = "Donor", order = 2, nrow = 1,
            override.aes = list(fill = "grey90", size = 1.8))) +
        theme(aspect.ratio = 1, axis.title = element_text(size = 7.5, face = "bold"),
          axis.text = element_text(size = 6.5, colour = "black"), axis.line = element_line(linewidth = 0.3),
          axis.ticks = element_line(linewidth = 0.3), axis.ticks.length = grid::unit(0.8, "mm"),
          legend.position = "bottom", legend.box = "vertical", legend.box.just = "center",
          legend.text = element_text(size = 6), legend.title = element_text(size = 6),
          legend.key.width = grid::unit(2.5, "mm"), legend.key.height = grid::unit(2.5, "mm"),
          legend.spacing.x = grid::unit(0.5, "mm"), legend.spacing.y = grid::unit(0, "mm"),
          legend.margin = margin(0,0,0,0), legend.box.spacing = grid::unit(1,"mm"),
          plot.margin = margin(3,4,2,3))
      if (labelled) p <- p + ggrepel::geom_label_repel(data = scores,
        aes(PC1, PC2, label = Display_Label, colour = Label_colour),
        seed = 42, size = PCA_LABEL_SIZE, fontface = "bold", family = PLOT_FONT,
        fill = "white", label.size = 0, label.padding = grid::unit(0.08, "lines"),
        box.padding = 0.5, point.padding = 0.6, point.size = 4, min.segment.length = 0,
        segment.colour = "grey50", segment.size = 0.2, force = 5, force_pull = 0.5,
        max.overlaps = Inf, max.iter = 100000, max.time = 10, show.legend = FALSE)
      name <- paste0("PCA_CLR2_Shared", if (labelled) "_patientLabels" else "",
        if (paired) "_paired" else "")
      all_scores <- data.frame(Sample = rownames(r$fit$x), r$fit$x,
        row.names = NULL, check.names = FALSE)
      all_loadings <- annotated_matrix(r$fit$rotation)
      scaling <- data.frame(Glycan_ID = names(r$fit$center), Center = unname(r$fit$center),
        Scale = if (is.numeric(r$fit$scale)) unname(r$fit$scale) else 1)
      input_proportions <- if (level == "Donor_means") donor_fit$proportions else abundance
      zero_replaced <- if (level == "Donor_means") donor_fit$replaced else {
        z <- out$Shared_zero_replaced
        m <- as.matrix(z[, -1, drop = FALSE]); rownames(m) <- z$Glycan_ID
        m[, colnames(r$clr), drop = FALSE]
      }
      tabs <- list(Notes = data.frame(Note = c(
          "Input_proportions: shared-subcomposition proportions, before zero replacement and CLR.",
          "Donor PCA averages preparation proportions before CLR; preparation PCA uses Shared_CLR.",
          "CLR_all: CLR values before removal of constant features.",
          "Before_PCA: retained CLR features, before PCA centering/scaling.",
          "PCA_processed: actual centered (and optionally scaled) PCA input; glycans in rows.",
          "After_PCA_scores: samples in rows, every fitted PC in columns; PC1/PC2 are the plotted coordinates.",
          "Loadings: glycans in rows and every fitted PC in columns. PCA_processed transposed times loadings reproduces scores.",
          "Label and arrow variants reuse the same fitted PCA; plotting does not change scores.",
          paste0("PCA_SCALE_VARIABLES = ", PCA_SCALE_VARIABLES))),
        Input_proportions = annotated_matrix(input_proportions),
        Zero_replaced = annotated_matrix(zero_replaced),
        CLR_all = annotated_matrix(r$clr), Before_PCA = annotated_matrix(r$before),
        PCA_processed = annotated_matrix(r$centered), After_PCA_scores = all_scores,
        Loadings = all_loadings, Center_scale = scaling, Feature_filter = r$feature_filter,
        Plotted_points = scores,
        Variance = data.frame(PC = colnames(r$fit$x), Explained_percent = 100*r$variance))
      if (paired) tabs$Pair_arrows <- r$pairs
      if (length(envelopes)) tabs$Organ_outlines <- bind_fill(lapply(names(envelopes),
        function(o) data.frame(Organ = o, envelopes[[o]])))
      writexl::write_xlsx(tabs, file.path(path, paste0(name, "_matrices.xlsx")))
      for (ext in c("png", "pdf")) ggsave(file.path(path, paste0(name, ".", ext)), plot = p,
        width = PCA_SIZE_MM, height = PCA_SIZE_MM, units = "mm", dpi = 600, bg = "white", limitsize = FALSE)
    }
  }
  variance_table <- do.call(rbind, lapply(names(results), function(level) data.frame(Level = level,
    PC = seq_along(results[[level]]$variance), Explained_percent = 100*results[[level]]$variance)))
  extra_notes <- data.frame(Topic = c("PCA features", "PCA scaling", "PCA donor means", "PCA pairing", "PCA ellipses", "PCA outputs"),
    Detail = c(paste0(nrow(abundance), " shared glycans only. Uses the same zero handling as Shared_CLR; never combines organ-specific CLR matrices or fills absent rows."),
      paste0("prcomp(center=TRUE, scale.=", PCA_SCALE_VARIABLES, "). FALSE preserves CLR/Aitchison geometry; TRUE uses unit-variance standardization."),
      "Arithmetic mean of original shared-subcomposition proportions across available harvests per donor/condition, followed by CLR. Preparation PCA uses Shared_CLR directly. Donor and preparation PCAs are fitted separately; do not compare coordinates between them.",
      "Arrows go from N to LC within donor for donor means, and within donor plus harvest index for preparation means. Unmatched preparations remain visible. Available harvest means need not represent matched harvest subsets.",
      paste0("Organ outlines enabled: ", PCA_ORGAN_OUTLINES, ". Pale geometric enclosing ellipses pool N and LC within each organ. Two-point groups use an arbitrary minimum width. These are visual guides, not confidence regions or significance tests."),
      "Donor-condition PCA with labels and paired N-to-LC arrows; PNG and PDF, 75 mm square. Scores, loadings, variance and donor CLR are exported."))
  extra_notes <- rbind(extra_notes, data.frame(Topic = "Plot typography", Detail = paste0(
    "Font status: ", FONT_STATUS, ". PCA labels are bold, organ-coloured, white-backed, size ", PCA_LABEL_SIZE,
    " mm. When showtext is active, PDF text is exported as outlines for portability.")))
  list(notes = extra_notes, sheets = list(
    PCA_Scores = bind_fill(lapply(results, function(z) z$scores)),
    PCA_Loadings = do.call(rbind, lapply(results, function(z) z$loadings)),
    PCA_Variance = variance_table, PCA_Donor_CLR = wide(donor_fit$clr)))
}

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
if (MAKE_HEATMAPS) notes <- rbind(notes, make_clr_heatmaps())
result_tabs <- paste0(names(matrices), "_CLR")
pca_result <- NULL
if (MAKE_PCA) {
  pca_result <- make_clr_pca()
  notes <- rbind(notes, pca_result$notes)
}
compact <- c(list(Notes = notes), out[result_tabs], list(Glycan_key = glycan_key))
if (!is.null(pca_result)) compact <- c(compact, pca_result$sheets)
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
writexl::write_xlsx(compact, file.path(OUTPUT_DIR, "O_GalNAc_CLR_results.xlsx"))
if (EXPORT_DIAGNOSTICS) {
  diagnostic_dir <- file.path(OUTPUT_DIR, "Diagnostics")
  dir.create(diagnostic_dir, showWarnings = FALSE)
  writexl::write_xlsx(out, file.path(diagnostic_dir, "CLR_diagnostics.xlsx"))
  capture.output(sessionInfo(), file = file.path(diagnostic_dir, "R_sessionInfo.txt"))
}
message("Saved main results workbook (plus companion matrices beside every plot): ", file.path(normalizePath(OUTPUT_DIR), "O_GalNAc_CLR_results.xlsx"))
message("Tabs: ", paste(names(compact), collapse = ", "))

}
.cli <- commandArgs(trailingOnly=TRUE)
.input <- if(length(.cli)>=1L) .cli[1] else if(nzchar(input_dir)) input_dir else find_script_directory()
.output <- if(length(.cli)>=2L) .cli[2] else if(nzchar(output_dir)) output_dir else file.path(.input,"O_Glycan_Output")
.result <- run_ratio_analysis(.input,.output,if(all(nzchar(input_files))) input_files else NULL)
run_manuscript_clr(file.path(.output,"O_GalNAc_Ratios_Means.xlsx"),file.path(.output,"CLR"))
capture.output(sessionInfo(),file=file.path(.output,"Session_Info.txt"))
