# ==============================================================================
# Integrated Gut Organoid Single-Cell and Figure Analysis Pipeline
# ==============================================================================
#
# This single-file pipeline combines the original colon, jejunum, stomach,
# Figure 1 marker, and Figure 1 glycoenzyme R Markdown analyses.
# Edit the path configuration below before running.
# Original exploratory chunks marked eval=FALSE remain disabled with if (FALSE).

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratData)
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(ggrepel)
  library(readxl)
  library(data.table)
  library(patchwork)
  library(SingleR)
  library(SingleCellExperiment)
  library(celldex)
  library(scuttle)
  library(viridis)
  library(corrplot)
})

# ==============================================================================
# Configuration
# ==============================================================================

# Set this to the folder containing the organ data folders and figure input files.
project_root <- "."

colon_dir   <- file.path(project_root, "Colon data")
jejunum_dir <- file.path(project_root, "Jejunum data")
stomach_dir <- file.path(project_root, "Stomach data")
figure_dir  <- project_root

# Stages to run
run_stage_1_colon               <- TRUE
run_stage_2_jejunum             <- TRUE
run_stage_3_stomach             <- TRUE
run_stage_4_figure1_markers     <- TRUE
run_stage_5_figure1_glycoenzymes <- TRUE

run_in_directory <- function(path, code) {
  if (!dir.exists(path)) stop("Analysis directory not found: ", path)
  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(path)
  force(code)
}

# ==============================================================================
# STAGE 1 — COLON ANALYSIS
# ==============================================================================

if (run_stage_1_colon) {
  run_in_directory(colon_dir, local({

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Read data
    # --------------------------------------------------------------------------
    # Working directory is controlled by the pipeline configuration above.
    
    data_epithelial <- readRDS("train.Epi.seur.rds")
    #The dataset is not updated, so we cannot work with it until it is updated
    data_epithelial <- UpdateSeuratObject(data_epithelial)
    
    
    protein_genes <- read_excel("../proteomics.xlsx")
    
    #Filter the groups of proteins out
    protein_genes <- protein_genes %>%
      filter(!grepl(";", ProteinGroups))
    
    #Call subsetted proteomics data
    colon_EIF    <- read.csv("../Proteomics/Subsets_datasets/Colon_EIF.csv")
    colon_NM     <- read.csv("../Proteomics/Subsets_datasets/Colon_NM.csv")
    jejunum_EIF  <- read.csv("../Proteomics/Subsets_datasets/Jejunum_EIF.csv")
    jejunum_NM   <- read.csv("../Proteomics/Subsets_datasets/Jejunum_NM.csv")
    stomach_NIC  <- read.csv("../Proteomics/Subsets_datasets/Stomach_NIC.csv")
    stomach_NM   <- read.csv("../Proteomics/Subsets_datasets/Stomach_NM.csv")

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Check if the data is scaled
    # --------------------------------------------------------------------------
    X <- data_epithelial@assays$RNA@data
    
    n_cells <- ncol(X)
    
    gene_scale_den <- sqrt(rowSums(X^2) / (n_cells - 1))
    summary(gene_scale_den)

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Explore the data
    # --------------------------------------------------------------------------
    # Overview of metadata columns
    head(data_epithelial@meta.data)
    
    #Filter only colon data
    data_epithelial <- subset(data_epithelial, subset = Health %in% c("Healthy"))
    

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Save the UMAPs
    # --------------------------------------------------------------------------
    # Create a folder to save the plots
    out_dir <- "Figures"
    dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
    
    # Define a helper function
    save_dimplot <- function(seurat_obj, reduction, groupby, filename, label = TRUE) {
      p <- DimPlot(seurat_obj, reduction = reduction, group.by = groupby, label = label) +
        ggtitle(paste0("UMAP - ", groupby))  +
        theme(legend.position = "none")
      
      # Save PNG
      ggsave(
        filename = file.path(out_dir, paste0(filename, ".png")),
        plot = p, width = 9, height = 6, dpi = 300
      )
      
      print(p)  # Display in RMarkdown or console
    }

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Ensure UMAP is computed using PCA and create an epithelium UMAp reduction
    # --------------------------------------------------------------------------
    # Make sure you're working on epithelial subset
    DefaultAssay(data_epithelial) <- "RNA"
    
    # Check if PCA exists; if not, compute it
    if (!"pca" %in% Reductions(data_epithelial)) {
      data_epithelial <- RunPCA(data_epithelial, features = VariableFeatures(data_epithelial))
    }
    
    # How many PCs were actually computed?
    npcs <- ncol(Embeddings(data_epithelial, "pca"))
    npcs
    
    # Recreate UMAP using PCA (new reduction name = umap_epi)
    pcs_to_use <- 1:npcs
    data_epithelial <- FindNeighbors(data_epithelial, reduction = "pca", dims = pcs_to_use)
    data_epithelial <- RunUMAP(
      data_epithelial,
      reduction = "pca",
      dims = pcs_to_use,
      reduction.name = "umap_epi",
      reduction.key = "umapEpi_"
    )
    
    # Check new reduction
    Reductions(data_epithelial)

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Visualise UMAP after reduction
    # --------------------------------------------------------------------------
    # Plot the new UMAP reduction with clusters
    p <- DimPlot(
      data_epithelial,
      reduction = "umap_epi",
      group.by = "Cluster",   # Change here if you want "seurat_clusters" instead
      label = FALSE,                # We'll add custom labels below
      repel = FALSE
    ) + ggtitle("UMAP_epi: Cluster")  +
        theme(legend.position = "none")
    
    print(p)
    
    # Create cluster label positions (using median coordinates)
    emb <- Embeddings(data_epithelial, "umap_epi")
    clusters <- data_epithelial$Cluster  # Change to seurat_clusters if needed
    
    # Ensure vector format
    if (inherits(clusters, "Rle")) clusters <- as.vector(clusters)
    
    df_lab <- data.frame(
      UMAP_1 = emb[, 1],
      UMAP_2 = emb[, 2],
      cluster = clusters
    )
    
    centers <- df_lab %>%
      group_by(cluster) %>%
      summarize(
        UMAP_1 = median(UMAP_1),
        UMAP_2 = median(UMAP_2),
        .groups = "drop"
      )
    
    #Add text labels with ggrepel
    p_labeled <- p + geom_text_repel(
      data = centers,
      aes(x = UMAP_1, y = UMAP_2, label = cluster),
      size = 4,
      color = "black",
      max.overlaps = Inf,
      inherit.aes = FALSE
    ) +
        theme(legend.position = "none")
    
    #p_labeled
    
    # Save PNG
    ggsave(
      filename = file.path(out_dir, "UMAP_epi_Cluster_labeled.png"),
      plot = p_labeled,
      width = 6, height = 6, dpi = 300
    )

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Update proteomics scoring to use umap_epi
    # --------------------------------------------------------------------------
    # Helper: set alpha on all point layers of a ggplot
    set_point_alpha <- function(p, alpha = 0.4) {
      for (i in seq_along(p$layers)) {
        if (inherits(p$layers[[i]]$geom, "GeomPoint")) {
          p$layers[[i]]$aes_params$alpha <- alpha
        }
      }
      p
    }
    
    # Updated function with alpha support
    score_and_plot_proteome_multi <- function(obj, df, set_name,
                                              gene_col = "Genes",
                                              species_col = "Organism",
                                              keep_species = "Homo sapiens",
                                              reduction = "umap_epi",
                                              pt.size = 0.4,
                                              pt.alpha = 0.35,      # <— new
                                              choose_cols = NULL) {
      stopifnot(inherits(obj, "Seurat"))
      DefaultAssay(obj) <- "RNA"
      
      # Filter organism
      if (!is.null(species_col) && species_col %in% colnames(df)) {
        df <- df[df[[species_col]] == keep_species, , drop = FALSE]
      }
      
      # Detect numeric columns
      ignore_cols <- c("ProteinGroups","Genes","Gene","Organism","Description")
      num_cols <- names(df)[vapply(df, is.numeric, logical(1))]
      ab_cols <- if (is.null(choose_cols)) setdiff(num_cols, ignore_cols) else intersect(choose_cols, names(df))
      
      genes_raw <- df[[gene_col]]
      genes <- unique(trimws(sub(";.*$", "", genes_raw)))
      genes_in <- intersect(genes, rownames(obj))
      
      expr <- GetAssayData(obj, assay = "RNA", slot = "data")[genes_in, , drop = FALSE]
      
      plots <- list()
      for (abund_col in ab_cols) {
        w <- df[match(genes_in, df[[gene_col]]), abund_col]
        w <- pmax(w, 0); w <- w / sum(w, na.rm = TRUE); names(w) <- genes_in
        score <- colSums(t(t(expr) * w[rownames(expr)]), na.rm = TRUE)
        
        score_name <- paste0("protScore_", set_name, "_", make.names(abund_col))
        obj[[score_name]] <- score
        
        p <- FeaturePlot(
          obj, features = score_name, reduction = reduction,
          order = TRUE, pt.size = pt.size, min.cutoff = "q5", max.cutoff = "q95"
        ) +
          ggtitle(paste0(set_name, " (", abund_col, ")")) +
          scale_color_viridis_c(option = "viridis")
        
        # apply transparency to points
        p <- set_point_alpha(p, pt.alpha)
        
        plots[[paste0(set_name, "_", abund_col)]] <- p
      }
      
      list(object = obj, plots = plots)
    }

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Add labels
    # --------------------------------------------------------------------------
    add_cluster_labels <- function(plot_obj, seurat_obj, reduction = "umap_epi", cluster_col = "Cluster") {
      emb <- Embeddings(seurat_obj, reduction)
      clusters <- seurat_obj[[cluster_col]][, 1]
      
      df_lab <- data.frame(
        UMAP_1 = emb[,1],
        UMAP_2 = emb[,2],
        cluster = clusters
      )
      
      centers <- df_lab %>%
        group_by(cluster) %>%
        summarize(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2))
      
      plot_obj +
        geom_text_repel(
          data = centers,
          aes(x = UMAP_1, y = UMAP_2, label = cluster),
          size = 4, color = "black", inherit.aes = FALSE
        )
    }

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Run to get the plots
    # --------------------------------------------------------------------------
    #Set the numbers as numeric
    colon_NM$Colon_Pat96_NM <- as.numeric(colon_NM$Colon_Pat96_NM)
    colon_NM$Colon_Pat125_NM <- as.numeric(colon_NM$Colon_Pat125_NM)
    colon_EIF$Colon_Pat96_EIF <- as.numeric(colon_EIF$Colon_Pat96_EIF)
    colon_EIF$Colon_Pat125_EIF <- as.numeric(colon_EIF$Colon_Pat125_EIF)
    
    #Average the values of the patients 
    colon_NM <- colon_NM %>% mutate( Colon_NM_avg = rowMeans(across(c(Colon_Pat96_NM, Colon_Pat125_NM)), na.rm = TRUE) ) %>% select(-Colon_Pat96_NM, -Colon_Pat125_NM) 
    colon_EIF <- colon_EIF %>% mutate( Colon_EIF_avg = rowMeans(across(c(Colon_Pat96_EIF, Colon_Pat125_EIF)), na.rm = TRUE) ) %>% select(-Colon_Pat96_EIF, -Colon_Pat125_EIF)
    
    # Create the proteomics plots
    datasets <- list(
      Colon_EIF = colon_EIF,
      Colon_NM  = colon_NM
    )
    
    plots <- list()
    
    for (nm in names(datasets)) {
      res <- score_and_plot_proteome_multi(data_epithelial, datasets[[nm]], nm)
      
      if (!is.null(res)) {
        data_epithelial <- res$object
        
        for (plot_name in names(res$plots)) {
          
          # Add labels
          p_labeled <- add_cluster_labels(
            res$plots[[plot_name]],
            data_epithelial
          )
          
          # Save each plot individually (default size)
          ggsave(
            filename = file.path(out_dir, paste0("proteome_recomputed_", plot_name, ".png")),
            plot = p_labeled,
            dpi = 500
          )
          
          # Store if needed later
          plots[[plot_name]] <- p_labeled
        }
      }
    }
    
    
    
    #Put all the plots together
    grid <- wrap_plots(plots, ncol = 2)
    #grid
    
    #Save the plots
    ggsave(filename = file.path(out_dir, "proteome_recomputed_UMAP.png"), grid, width = 12, height = 7, dpi = 500)

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Read glycogenes
    # --------------------------------------------------------------------------
    # Dotplot of glycogenes ----
    glyco_df <- read_excel("../glycogenes.xlsx")
    
    # Expect columns: Glycogenes, Group
    glyco_df <- glyco_df %>%
      filter(Glycogenes %in% rownames(data_epithelial)) %>%
      mutate(
        Group = factor(
          Type,
          levels = c("O-glycan", "Sialylation", "Fucosylation", "N-glycan", "Other")
        )
      )
    
    head(glyco_df)

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Create the dotplot
    # --------------------------------------------------------------------------
    #Save the plots
    dotplot_dir <- file.path(out_dir, "Dotplots")
    dir.create(dotplot_dir, showWarnings = FALSE, recursive = TRUE)
    
    #Create functions for the dotplots
    DefaultAssay(data_epithelial) <- "RNA"
    
    make_glyco_dotplot <- function(obj, genes, title) {
      DotPlot(obj, features = genes, group.by = "Cluster") +
        scale_color_viridis_c(option = "viridis") +
        RotatedAxis() +
        ggtitle(title) +
        theme_bw() +
        theme(
          axis.text.x = element_text(
            angle = 45,
            hjust = 1,
            vjust = 1,
            size = 6
          ),
          axis.title  = element_blank(),
          plot.title  = element_text(hjust = 0.5, face = "bold")
        )
    }
    
    glyco_plots <- glyco_df %>%
      split(.$Group) %>% 
      lapply(function(df) {   # df = one group only (e.g., only Sialylation genes)
        
        this_group  <- unique(df$Group)     # "Sialylation", "Fucosylation", etc
        these_genes <- df$Glycogenes        # ONLY the genes from this group
        
        p <- make_glyco_dotplot(
          obj   = data_epithelial,
          genes = these_genes,
          title = this_group
        )
        
        # save each group plot
        ggsave(
          filename = file.path(dotplot_dir, paste0("dotplot_", this_group, ".png")),
          plot = p,
          width = 20,
          height = 6,
          dpi = 300
        )
        
        return(p)
      })
    
    glyco_plots

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Group cell populations
    # --------------------------------------------------------------------------
    #Subset the data with the cell pupulations we want
    keep_clusters <- c(
      "Stem",
      "TA 1", "TA 2", "Cycling TA", "Secretory TA", "Enterocyte Progenitors","Immature Enterocytes", "Immature Enterocytes 1", "Immature Enterocytes 2",
      "Enterocytes", "Enterocytes 1", "Enterocytes 2", "Best4+ Enterocytes", "Goblet", "Immature Goblet"
    )
    
    data_epi_grouped <- subset(data_epithelial, subset = Cluster %in% keep_clusters)
    
    
    # Make sure Cluster is character (avoid factor headaches)
    data_epi_grouped$Cluster <- as.character(data_epi_grouped$Cluster)
    
    # Define your aggregation map
    group_map <- c(
      # Stem
      "Stem" = "Stem",
    
      # Transit-amplifying (TA)
      "TA 1" = "Transit-amplifying (TA)",
      "TA 2" = "Transit-amplifying (TA)",
      "Cycling TA" = "Transit-amplifying (TA)",
      "Secretory TA" = "Transit-amplifying (TA)",
    
      # Immature Colonocytes
      "Enterocyte Progenitors"  = "Immature Colonocytes",
        "Immature Enterocytes"  = "Immature Colonocytes",
      "Immature Enterocytes 1" = "Immature Colonocytes",
      "Immature Enterocytes 2" = "Immature Colonocytes",
    
      # Mature Colonocytes
      "Enterocytes"   = "Colonocytes (mature)",
      "Enterocytes 1" = "Colonocytes (mature)",
      "Enterocytes 2" = "Colonocytes (mature)",  
      "Best4+ Enterocytes" = "Colonocytes (mature)",
    
      # Goblet
      "Goblet" = "Goblet",
      "Immature Goblet" = "Goblet"
    )
    
    # Create new grouped column (unmapped values become NA; you can keep them if you prefer)
    data_epi_grouped$CellTypeGroup <- unname(group_map[data_epi_grouped$Cluster])
    
    # Optional: keep any clusters you didn't map (instead of NA)
    data_epi_grouped$CellTypeGroup[is.na(data_epi_grouped$CellTypeGroup)] <- data_epi_grouped$Cluster[is.na(data_epi_grouped$CellTypeGroup)]
    
    # Set order on x-axis
    data_epi_grouped$CellTypeGroup <- factor(
      data_epi_grouped$CellTypeGroup,
      levels = c("Stem", "Transit-amplifying (TA)", "Immature Colonocytes", "Colonocytes (mature)", "Goblet")
    )
    
    saveRDS(data_epi_grouped, file = "data_epithelial_colon.rds")
    

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Read glycogenes
    # --------------------------------------------------------------------------
    # Dotplot of glycogenes ----
    glyco_df_selected <- read_excel("../Selected_glycosylation_enzymes.xlsx")
    
    # Expect columns: Glycogenes, Group
    glyco_df_selected <- glyco_df_selected %>%
      filter(Glycogenes %in% rownames(data_epi_grouped)) %>%
      mutate(
        Group = factor(
          Type,
          levels = c("O-glycan", "Fucosylation / Sialylation", "N-glycan")
        )
      )
    
    head(glyco_df_selected)

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Make the dotplot for each one of the classes and then save
    # --------------------------------------------------------------------------
    make_glyco_dotplot_grouped <- function(obj, genes, title) {
      DotPlot(obj, features = genes, group.by = "CellTypeGroup") +
        scale_color_viridis_c(option = "viridis") +
        RotatedAxis() +
        ggtitle(title) +
        theme_bw() +
        theme(
          axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 10),
          axis.title  = element_blank(),
          plot.title  = element_text(hjust = 0.5, face = "bold")
        )
    }
    
    # Save into your existing Figures folder (out_dir)
    save_dir <- "../Colon data/Figures/Dotplots/"  
    
    # split safely + drop empty groups
    glyco_df_selected <- droplevels(glyco_df_selected)
    glyco_split <- split(glyco_df_selected, glyco_df_selected$Group, drop = TRUE)
    
    glyco_plots_grouped <- lapply(names(glyco_split), function(grp) {
    
      df <- glyco_split[[grp]]
      genes <- unique(df$Glycogenes)
      genes <- intersect(genes, rownames(data_epi_grouped))
      if (length(genes) == 0) return(NULL)
    
      p <- make_glyco_dotplot_grouped(data_epi_grouped, genes, grp)
    
      # sanitize filename (removes spaces/slashes/etc.)
      safe_grp <- make.names(grp)
      ggsave(
        filename = file.path(save_dir, paste0("dotplot_grouped_", safe_grp, ".png")),
        plot = p, width = 12, height = 5, dpi = 300
      )
    
      p
    })
    
    names(glyco_plots_grouped) <- names(glyco_split)
    glyco_plots_grouped <- Filter(Negate(is.null), glyco_plots_grouped)

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Combine colon proteomics datasets
    # --------------------------------------------------------------------------
    # Combine EIF + NM into one table
    colon_all <- colon_EIF
    
    data_epithelial_stem <- data_epithelial %>%
      subset(Cluster == "Stem")
    

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Match with RNA (unchanged logic)
    # --------------------------------------------------------------------------
    genes_common <- intersect(colon_all_avg$Genes, rownames(data_epithelial_stem))
    
    rna_avg <- data.frame(
      Genes = genes_common,
      RNA = Matrix::rowMeans(
        GetAssayData(data_epithelial_stem, slot = "data")[genes_common, ]
      )
    )
    
    corr_df <- colon_all_avg %>%
      dplyr::filter(.data$Genes %in% genes_common) %>%
      dplyr::inner_join(rna_avg, by = "Genes")
    
    corr_df <- corr_df %>%
      dplyr::filter(
        !is.na(RNA),
        !is.nan(RNA),
        !is.na(Proteomics),
        !is.nan(Proteomics),
        RNA > 0,
        Proteomics > 0
      )

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: unnamed
    # --------------------------------------------------------------------------
    cor_test <- cor.test(corr_df$RNA, corr_df$Proteomics, method = "pearson")
    
    cor_test
    
    p_corr <- ggplot(corr_df, aes(RNA, Proteomics)) +
      geom_point(color = "black", size = 2) +
      geom_smooth(method = "lm", se = TRUE, color = "red", fill = "red", alpha = 0.3) +
      annotate(
        "text",
        x = min(corr_df$RNA),
        y = max(corr_df$Proteomics),
        label = paste0(
          "R = ", round(cor_test$estimate, 2),
          ", p = ", signif(cor_test$p.value, 3)
        ),
        hjust = 0, vjust = 1
      ) +
      labs(
        title = "Colon epithelium: RNA vs Proteomics (EIF)",
        x = "RNA expression (average)",
        y = "Proteomics abundance (average)"
      ) +
      theme_classic(base_size = 14)
    
    p_corr
    

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: unnamed
    # --------------------------------------------------------------------------
    celltypes <- levels(data_epi_grouped$CellTypeGroup)
    
    cor_list <- lapply(celltypes, function(ct) {
    
      obj_ct <- subset(data_epi_grouped, CellTypeGroup == ct)
    
      genes_common <- intersect(colon_all_avg$Genes, rownames(obj_ct))
    
      if (length(genes_common) < 50) return(NULL)
    
      rna_avg <- Matrix::rowMeans(
        GetAssayData(obj_ct, slot = "data")[genes_common, ]
      )
    
      df <- colon_all_avg %>%
        dplyr::filter(Genes %in% genes_common) %>%
        dplyr::mutate(RNA = rna_avg[Genes]) %>%
        dplyr::filter(
          !is.na(RNA),
          !is.na(Proteomics),
          RNA > 0,
          Proteomics > 0
        )
    
      cor.test(df$RNA, df$Proteomics, method = "pearson")$estimate
    })
    
    names(cor_list) <- celltypes
    
    cor_vec <- unlist(cor_list)
    
    cor_mat <- matrix(
      cor_vec,
      nrow = length(cor_vec),
      ncol = length(cor_vec),
      dimnames = list(names(cor_vec), names(cor_vec))
    )
    
    diag(cor_mat) <- 1
    
    library(corrplot)
    
    corrplot(
      cor_mat,
      method = "circle",
      col = colorRampPalette(c("blue", "white", "red"))(200),
      tl.col = "black",
      tl.srt = 45,
      cl.lim = c(-1, 1)
    )
  }))
}

# ==============================================================================
# STAGE 2 — JEJUNUM ANALYSIS
# ==============================================================================

if (run_stage_2_jejunum) {
  run_in_directory(jejunum_dir, local({

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Read data
    # --------------------------------------------------------------------------
    # Working directory is controlled by the pipeline configuration above.
    
    data <- readRDS("clustered_jejunum_object.rds")
    
    data_epithelial <- subset(data, subset = CellTypeInitial %in% c("Epithelial"))
    #saveRDS(data_epithelial, file = "data_epithelial.rds")
    
    
    protein_genes <- read_excel("../proteomics.xlsx")
    
    #Filter the groups of proteins out
    protein_genes <- protein_genes %>%
      filter(!grepl(";", ProteinGroups))
    
    #Call subsetted proteomics data
    colon_EIF    <- read.csv("../Proteomics/Subsets_datasets/Colon_EIF.csv")
    colon_NM     <- read.csv("../Proteomics/Subsets_datasets/Colon_NM.csv")
    jejunum_EIF  <- read.csv("../Proteomics/Subsets_datasets/Jejunum_EIF.csv")
    jejunum_NM   <- read.csv("../Proteomics/Subsets_datasets/Jejunum_NM.csv")
    stomach_NIC  <- read.csv("../Proteomics/Subsets_datasets/Stomach_NIC.csv")
    stomach_NM   <- read.csv("../Proteomics/Subsets_datasets/Stomach_NM.csv")

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Explore the data
    # --------------------------------------------------------------------------
    # Overview of metadata columns
    head(data@meta.data)
    
    # Check cell counts per cluster or cell type
    table(data$CellType)
    table(data$SimplifiedSampleName)
    table(data$CellTypeInitial)
    
    #Check epithelial metadata
    head(data_epithelial@meta.data)

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Visualise clusters
    # --------------------------------------------------------------------------
    #Plot whole dataset
    DimPlot(data, reduction = "umap", group.by = "CellType", label = TRUE)
    
    #Plot whole dataset
    DimPlot(data_epithelial, reduction = "umap", group.by = "CellType", label = TRUE)

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Save the UMAPs
    # --------------------------------------------------------------------------
    # Create a folder to save the plots
    out_dir <- "Figures"
    dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
    
    # Define a helper function
    save_dimplot <- function(seurat_obj, reduction, groupby, filename, label = TRUE) {
      p <- DimPlot(seurat_obj, reduction = reduction, group.by = groupby, label = label) +
        ggtitle(paste0("UMAP - ", groupby))+
        theme(legend.position = "none")
      
      # Save PNG
      ggsave(
        filename = file.path(out_dir, paste0(filename, ".png")),
        plot = p, width = 9, height = 6, dpi = 300
      )
      
      print(p)  # Display in RMarkdown or console
    } 
    
    # ---- Save the four plots ----
    save_dimplot(data, reduction = "umap", groupby = "CellType", filename = "WholeData_UMAP_CellType")
    save_dimplot(data_epithelial, reduction = "umap", groupby = "CellType", filename = "Epithelial_UMAP_CellType")

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Ensure UMAP is computed using PCA and create an epithelium UMAp reduction
    # --------------------------------------------------------------------------
    # Make sure you're working on epithelial subset
    DefaultAssay(data_epithelial) <- "RNA"
    
    # Check if PCA exists; if not, compute it
    if (!"pca" %in% Reductions(data_epithelial)) {
      data_epithelial <- RunPCA(data_epithelial, features = VariableFeatures(data_epithelial))
    }
    
    # Recreate UMAP using PCA (new reduction name = umap_epi)
    pcs_to_use <- 1:40
    data_epithelial <- FindNeighbors(data_epithelial, reduction = "pca", dims = pcs_to_use)
    data_epithelial <- RunUMAP(
      data_epithelial,
      reduction = "pca",
      dims = pcs_to_use,
      reduction.name = "umap_epi",
      reduction.key = "umapEpi_"
    )
    
    # Check new reduction
    Reductions(data_epithelial)

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Visualise UMAP after reduction
    # --------------------------------------------------------------------------
    # Plot the new UMAP reduction with clusters
    p <- DimPlot(
      data_epithelial,
      reduction = "umap_epi",
      group.by = "CellType",   # Change here if you want "seurat_clusters" instead
      label = FALSE,                # We'll add custom labels below
      repel = FALSE
    ) + ggtitle("UMAP_epi: CellType")
    
    print(p)
    
    # Create cluster label positions (using median coordinates)
    emb <- Embeddings(data_epithelial, "umap_epi")
    clusters <- data_epithelial$CellType  # Change to seurat_clusters if needed
    
    # Ensure vector format
    if (inherits(clusters, "Rle")) clusters <- as.vector(clusters)
    
    df_lab <- data.frame(
      UMAP_1 = emb[, 1],
      UMAP_2 = emb[, 2],
      cluster = clusters
    )
    
    centers <- df_lab %>%
      group_by(cluster) %>%
      summarize(
        UMAP_1 = median(UMAP_1),
        UMAP_2 = median(UMAP_2),
        .groups = "drop"
      )
    
    #Add text labels with ggrepel
    p_labeled <- p + geom_text_repel(
      data = centers,
      aes(x = UMAP_1, y = UMAP_2, label = cluster),
      size = 4,
      color = "black",
      max.overlaps = Inf,
      inherit.aes = FALSE
    )
    
    # Save PNG
    ggsave(
      filename = file.path(out_dir, "UMAP_epi_CellType_labeled.png"),
      plot = p_labeled,
      width = 9, height = 6, dpi = 300
    )

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Update proteomics scoring to use umap_epi
    # --------------------------------------------------------------------------
    score_and_plot_proteome_multi <- function(obj, df, set_name,
                                              gene_col = "Genes",
                                              species_col = "Organism",
                                              keep_species = "Homo sapiens",
                                              reduction = "umap_epi",  
                                              pt.size = 0.4,
                                              choose_cols = NULL) {
      stopifnot(inherits(obj, "Seurat"))
      DefaultAssay(obj) <- "RNA"
      
      # Filter organism
      if (!is.null(species_col) && species_col %in% colnames(df)) {
        df <- df[df[[species_col]] == keep_species, , drop = FALSE]
      }
      
      # Detect numeric columns
      ignore_cols <- c("ProteinGroups","Genes","Gene","Organism","Description")
      num_cols <- names(df)[vapply(df, is.numeric, logical(1))]
      ab_cols <- if (is.null(choose_cols)) setdiff(num_cols, ignore_cols) else intersect(choose_cols, names(df))
      
      genes_raw <- df[[gene_col]]
      genes <- unique(trimws(sub(";.*$", "", genes_raw)))
      genes_in <- intersect(genes, rownames(obj))
      
      expr <- GetAssayData(obj, assay = "RNA", slot = "data")[genes_in, , drop = FALSE]
      
      plots <- list()
      for (abund_col in ab_cols) {
        w <- df[match(genes_in, df[[gene_col]]), abund_col]
        w <- pmax(w, 0); w <- w / sum(w, na.rm = TRUE); names(w) <- genes_in
        score <- colSums(t(t(expr) * w[rownames(expr)]), na.rm = TRUE)
        
        score_name <- paste0("protScore_", set_name, "_", make.names(abund_col))
        obj[[score_name]] <- score
        
        p <- FeaturePlot(
          obj, features = score_name, reduction = reduction,
          order = TRUE, pt.size = pt.size, min.cutoff = "q5", max.cutoff = "q95"
        ) + ggtitle(paste0(set_name, " (", abund_col, ")")) +
      scale_color_viridis_c(option = "viridis")
        
        plots[[paste0(set_name, "_", abund_col)]] <- p
        
        
      }
      
      list(object = obj, plots = plots)
    }

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Add labels
    # --------------------------------------------------------------------------
    add_cluster_labels <- function(plot_obj, seurat_obj, reduction = "umap_epi", cluster_col = "CellType") {
      emb <- Embeddings(seurat_obj, reduction)
      clusters <- seurat_obj[[cluster_col]][, 1]
      
      df_lab <- data.frame(
        UMAP_1 = emb[,1],
        UMAP_2 = emb[,2],
        cluster = clusters
      )
      
      centers <- df_lab %>%
        group_by(cluster) %>%
        summarize(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2))
      
      plot_obj +
        geom_text_repel(
          data = centers,
          aes(x = UMAP_1, y = UMAP_2, label = cluster),
          size = 4, color = "black", inherit.aes = FALSE
        )
    }

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Run to get the plots
    # --------------------------------------------------------------------------
    datasets <- list(
      Jejunum_EIF = jejunum_EIF,
      Jejunum_NM  = jejunum_NM
    )
    
    plots <- list()
    
    for (nm in names(datasets)) {
      res <- score_and_plot_proteome_multi(data_epithelial, datasets[[nm]], nm)
      if (!is.null(res)) {
        data_epithelial <- res$object
        labeled_plots <- lapply(res$plots, function(p) add_cluster_labels(p, data_epithelial))
        plots <- c(plots, labeled_plots)
      }
    }
    
    #Put all the plots together
    grid <- wrap_plots(plots, ncol = 2)
    grid
    
    #Save the plots
    ggsave(filename = file.path(out_dir, "proteome_recomputed_UMAP.png"), grid, width = 12, height = 7, dpi = 500)
    

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Plot the original UMAPS with the proteomics data
    # --------------------------------------------------------------------------
    # Run scoring on ALL datasets using the existing "umap" reduction (no recompute)
    plots <- list()
    
    datasets <- list(
      Jejunum_EIF = jejunum_EIF,
      Jejunum_NM  = jejunum_NM
    )
    
    for (nm in names(datasets)) {
      res <- score_and_plot_proteome_multi(
        obj        = data_epithelial,
        df         = datasets[[nm]],
        set_name   = nm,
        reduction  = "umap",
        pt.size    = 0.4,
        choose_cols = NULL
      )
      
      if (!is.null(res)) {
        data_epithelial <- res$object
        
        for (plot_name in names(res$plots)) {
          
          # add cluster labels
          p_labeled <- add_cluster_labels(
            res$plots[[plot_name]],
            data_epithelial,
            reduction = "umap",
            cluster_col = "CellType"
          )
          
          # save immediately (default size)
          ggsave(
            filename = file.path(out_dir, paste0("proteome_original_", plot_name, ".png")),
            plot = p_labeled,
            dpi = 500
          )
          
          # store in list for inspection
          plots[[plot_name]] <- p_labeled
        }
      }
    }
    
    # Apply labels to every plot and display
    plots_labeled <- lapply(plots, function(p) {
      add_cluster_labels(p, data_epithelial, reduction = "umap", cluster_col = "CellType")
    })
    
    grid_2 <-wrap_plots(plots_labeled, ncol = 2)
    grid_2
    
    #Save the plots
    ggsave(filename = file.path(out_dir, "proteome_original_UMAP.png"), grid_2, width = 12, height = 7, dpi = 500)

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Read glycogenes
    # --------------------------------------------------------------------------
    # Dotplot of glycogenes ----
    glyco_df <- read_excel("../glycogenes.xlsx")
    
    # Expect columns: Glycogenes, Group
    glyco_df <- glyco_df %>%
      filter(Glycogenes %in% rownames(data_epithelial)) %>%
      mutate(
        Group = factor(
          Type,
          levels = c("O-glycan", "Sialylation", "Fucosylation", "N-glycan", "Other")
        )
      )
    
    head(glyco_df)

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Create the dotplot
    # --------------------------------------------------------------------------
    #Save the plots
    dotplot_dir <- file.path(out_dir, "Dotplots")
    dir.create(dotplot_dir, showWarnings = FALSE, recursive = TRUE)
    
    #Create functions for the dotplots
    DefaultAssay(data_epithelial) <- "RNA"
    
    make_glyco_dotplot <- function(obj, genes, title) {
      DotPlot(obj, features = genes, group.by = "CellType") +
        scale_color_viridis_c(option = "viridis") +
        RotatedAxis() +
        ggtitle(title) +
        theme_bw() +
        theme(
          axis.text.x = element_text(
            angle = 45,
            hjust = 1,
            vjust = 1,
            size = 6
          ),
          axis.title  = element_blank(),
          plot.title  = element_text(hjust = 0.5, face = "bold")
        )
    }
    
    glyco_plots <- glyco_df %>%
      split(.$Group) %>% 
      lapply(function(df) {   # df = one group only (e.g., only Sialylation genes)
        
        this_group  <- unique(df$Group)     # "Sialylation", "Fucosylation", etc
        these_genes <- df$Glycogenes        # ONLY the genes from this group
        
        p <- make_glyco_dotplot(
          obj   = data_epithelial,
          genes = these_genes,
          title = this_group
        )
        
        # save each group plot
        ggsave(
          filename = file.path(dotplot_dir, paste0("dotplot_", this_group, ".png")),
          plot = p,
          width = 20,
          height = 6,
          dpi = 300
        )
        
        return(p)
      })
    
    glyco_plots

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Group cell populations
    # --------------------------------------------------------------------------
    #Subset the data with the cell populations we want
    keep_clusters <- c(
      "Stem",
      "TA1", "TA2", "CyclingTA1", "CyclingTA2",
      "Immature Enterocytes", "Immature Enterocytes 1", "Immature Enterocytes 2",
      "Enterocytes", "Enterocytes 1", "Enterocytes 2",
      "Goblet", "Immature Goblet", "Best4+ Enterocytes"
    )
    
    data_epi_grouped <- subset(data_epithelial, subset = CellType %in% keep_clusters)
    
    
    # Make sure CellType is character (avoid factor headaches)
    data_epi_grouped$CellType <- as.character(data_epi_grouped$CellType)
    
    # Define your aggregation map
    group_map <- c(
      # Stem
      "Stem" = "Stem",
    
      # Transit-amplifying (TA)
      "TA 1" = "Transit-amplifying (TA)",
      "TA 2" = "Transit-amplifying (TA)",
      "CyclingTA 1" = "Transit-amplifying (TA)",  
      "CyclingTA 2" = "Transit-amplifying (TA)",
    
    
      # Immature Enterocytes
      "Immature Enterocytes"  = "Immature Enterocytes",
      "Immature Enterocytes 1" = "Immature Enterocytes",
      "Immature Enterocytes 2" = "Immature Enterocytes",
    
      # Mature Enterocytes
      "Enterocytes"   = "Enterocytes (mature)",
      "Enterocytes 1" = "Enterocytes (mature)",
      "Enterocytes 2" = "Enterocytes (mature)",
      "Best4+ Enterocytes" = "Enterocytes (mature)",
    
      # Goblet
      "Goblet" = "Goblet",
      "Immature Goblet" = "Goblet"
    )
    
    # Create new grouped column (unmapped values become NA; you can keep them if you prefer)
    data_epi_grouped$CellTypeGroup <- unname(group_map[data_epi_grouped$CellType])
    
    # Optional: keep any clusters you didn't map (instead of NA)
    data_epi_grouped$CellTypeGroup[is.na(data_epi_grouped$CellTypeGroup)] <- data_epi_grouped$CellType[is.na(data_epi_grouped$CellTypeGroup)]
    
    # Set order on x-axis
    data_epi_grouped$CellTypeGroup <- factor(
      data_epi_grouped$CellTypeGroup,
      levels = c("Stem", "Transit-amplifying (TA)", "Immature Enterocytes", "Enterocytes (mature)", "Goblet")
    )
    
    saveRDS(data_epi_grouped, file = "data_epithelial_jejunum.rds")
    

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Read glycogenes
    # --------------------------------------------------------------------------
    # Dotplot of glycogenes ----
    glyco_df_selected <- read_excel("../Selected_glycosylation_enzymes.xlsx")
    
    # Expect columns: Glycogenes, Group
    glyco_df_selected <- glyco_df_selected %>%
      filter(Glycogenes %in% rownames(data_epi_grouped)) %>%
      mutate(
        Group = factor(
          Type,
          levels = c("O-glycan", "Fucosylation / Sialylation", "N-glycan")
        )
      )
    
    head(glyco_df_selected)

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Make the dotplot for each one of the classes and then save
    # --------------------------------------------------------------------------
    make_glyco_dotplot_grouped <- function(obj, genes, title) {
      DotPlot(obj, features = genes, group.by = "CellTypeGroup") +
        scale_color_viridis_c(option = "viridis") +
        RotatedAxis() +
        ggtitle(title) +
        theme_bw() +
        theme(
          axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 8),
          axis.title  = element_blank(),
          plot.title  = element_text(hjust = 0.5, face = "bold")
        )
    }
    
    # Save into your existing Figures folder (out_dir)
    save_dir <- "../Jejunum data/Figures/Dotplots/"  
    
    # split safely + drop empty groups
    glyco_df_selected <- droplevels(glyco_df_selected)
    glyco_split <- split(glyco_df_selected, glyco_df_selected$Group, drop = TRUE)
    
    glyco_plots_grouped <- lapply(names(glyco_split), function(grp) {
    
      df <- glyco_split[[grp]]
      genes <- unique(df$Glycogenes)
      genes <- intersect(genes, rownames(data_epi_grouped))
      if (length(genes) == 0) return(NULL)
    
      p <- make_glyco_dotplot_grouped(data_epi_grouped, genes, grp)
    
      # sanitize filename (removes spaces/slashes/etc.)
      safe_grp <- make.names(grp)
      ggsave(
        filename = file.path(save_dir, paste0("dotplot_grouped_", safe_grp, ".png")),
        plot = p, width = 12, height = 5, dpi = 300
      )
    
      p
    })
    
    names(glyco_plots_grouped) <- names(glyco_split)
    glyco_plots_grouped <- Filter(Negate(is.null), glyco_plots_grouped)
  }))
}

# ==============================================================================
# STAGE 3 — STOMACH ANALYSIS
# ==============================================================================

if (run_stage_3_stomach) {
  run_in_directory(stomach_dir, local({

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Read data
    # --------------------------------------------------------------------------
    # Working directory is controlled by the pipeline configuration above.
    
    data <- readRDS("stomach/data_9_9_annotated_seurat_all_ut.rds")
    
    protein_genes <- read_excel("../proteomics.xlsx")
    
    #Filter the groups of proteins out
    protein_genes <- protein_genes %>%
      filter(!grepl(";", ProteinGroups))
    
    #Call subsetted proteomics data
    colon_EIF    <- read.csv("../Proteomics/Subsets_datasets/Colon_EIF.csv")
    colon_NM     <- read.csv("../Proteomics/Subsets_datasets/Colon_NM.csv")
    jejunum_EIF  <- read.csv("../Proteomics/Subsets_datasets/Jejunum_EIF.csv")
    jejunum_NM   <- read.csv("../Proteomics/Subsets_datasets/Jejunum_NM.csv")
    stomach_NIC  <- read.csv("../Proteomics/Subsets_datasets/Stomach_NIC.csv")
    stomach_NM   <- read.csv("../Proteomics/Subsets_datasets/Stomach_NM.csv")
    
    
    # Make sure values are numeric
    stomach_NM$Stomach_Pat71_NM  <- as.numeric(stomach_NM$Stomach_Pat71_NM)
    stomach_NM$Stomach_Pat72_NM <- as.numeric(stomach_NM$Stomach_Pat72_NM)
    
    stomach_NIC$Stomach_Pat71_NIC  <- as.numeric(stomach_NIC$Stomach_Pat71_NIC)
    stomach_NIC$Stomach_Pat72_NIC <- as.numeric(stomach_NIC$Stomach_Pat72_NIC)
    
    #Average the values of the patients
    stomach_NM <- stomach_NM %>%
      mutate(
        stomach_NM_avg = rowMeans(across(c(Stomach_Pat71_NM, Stomach_Pat72_NM)), na.rm = TRUE)
      ) %>%
      select(-Stomach_Pat71_NM, -Stomach_Pat72_NM)
    
    stomach_NIC <- stomach_NIC %>%
      mutate(
        stomach_NIC_avg = rowMeans(across(c(Stomach_Pat71_NIC, Stomach_Pat72_NIC)), na.rm = TRUE)
      ) %>%
      select(-Stomach_Pat71_NIC, -Stomach_Pat72_NIC)

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Check if the data is scaled
    # --------------------------------------------------------------------------
    X <- data@assays$RNA@data
    
    n_cells <- ncol(X)
    
    gene_scale_den <- sqrt(rowSums(X^2) / (n_cells - 1))
    summary(gene_scale_den)

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Explore the data
    # --------------------------------------------------------------------------
    if (FALSE) {
      # Overview of metadata columns
      head(data@meta.data)
      
      # Check cell counts per cluster or cell type
      table(data$subcluster.v2)
      table(data$celltype_singleR)
      table(data$major_clusters)
    }

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Filter and consider only mild IM status patients
    # --------------------------------------------------------------------------
    mild_patients <- c(4, 5, 6, 7, 8, 12, 15, 17, 18)
    data <- subset(data, subset = patient %in% mild_patients)

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Visualise clusters
    # --------------------------------------------------------------------------
    DimPlot(data, reduction = "umap", group.by = "subcluster.v2", label = TRUE, repel = TRUE) + NoLegend()
    DimPlot(data, reduction = "umap", group.by = "major_clusters", label = TRUE, repel = TRUE)

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Save the UMAPs
    # --------------------------------------------------------------------------
    # Create a folder to save the plots
    out_dir <- "Figures"
    dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
    
    # Define a helper function
    save_dimplot <- function(seurat_obj, reduction, groupby, filename, label = TRUE) {
      p <- DimPlot(seurat_obj, reduction = reduction, group.by = groupby, label = label) +
        ggtitle(paste0("UMAP - ", groupby))  +
        theme(legend.position = "none")
      
      # Save PNG
      ggsave(
        filename = file.path(out_dir, paste0(filename, ".png")),
        plot = p, width = 8, height = 6, dpi = 300
      )
      
      print(p)  # Display in RMarkdown or console
    }
    
    # ---- Save the four plots ----
    save_dimplot(data, reduction = "umap", groupby = "subcluster.v2", filename = "WholeData_UMAP_subcluster.v2")
    save_dimplot(data, reduction = "umap", groupby = "major_clusters",  filename = "WholeData_UMAP_major_clusters")

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: UMAP with the expression of the proteins from the proteome
    # --------------------------------------------------------------------------
    # ---- ONE-SINGLE-UMAP ----
    # 1) clean + validate gene list against your object
    raw_features <- protein_genes$Genes
    features <- unique(trimws(sub(";.*$", "", raw_features)))
    features_in <- intersect(features, rownames(data))
    
    # 2) compute one score (module score) for the whole set
    DefaultAssay(data) <- "RNA"
    data <- AddModuleScore(object = data,
                           features = list(features_in),
                           name = "protein_module")
    
    # 3) plot a SINGLE UMAP colored by that score
    FeaturePlot(data, features = "protein_module1",
                reduction = "umap",
                order = TRUE,        # draw high-expressing cells on top
                pt.size = 0.4,
                min.cutoff = "q5",   # trim low outliers for contrast
                max.cutoff = "q95") +
      ggtitle("UMAP with proteome for STOMACH data SIMPLE")

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: UMAP with clusters and gene expression for proteome
    # --------------------------------------------------------------------------
    # pick the reduction you actually used
    reduc <- if ("umap" %in% Reductions(data)) "umap" else Reductions(data)[1]
    
    # 1) pull coords + clean cluster names (avoid Rle issues)
    emb <- Embeddings(data, reduc)
    cl  <- data$subcluster.v2
    if (inherits(cl, "Rle")) cl <- as.vector(cl)
    
    df <- data.frame(
      UMAP_1  = as.numeric(emb[,1]),
      UMAP_2  = as.numeric(emb[,2]),
      cluster = as.character(cl),
      check.names = FALSE
    )
    df <- df[!is.na(df$cluster), , drop = FALSE]
    
    # 2) compute label positions (medians per cluster)
    cent <- aggregate(cbind(UMAP_1, UMAP_2) ~ cluster, df, median)
    
    # 3) rebuild your plot and add labels
    p <- FeaturePlot(
      data, features = "protein_module1",
      reduction = reduc,
      order = TRUE, pt.size = 0.4,
      min.cutoff = "q5", max.cutoff = "q95"
    ) + ggtitle("UMAP with proteome for STOMACH data (labeled)")
    
    p + ggrepel::geom_text_repel(
          data = cent,
          mapping = aes(x = UMAP_1, y = UMAP_2, label = cluster),
          size = 4, color = "black", max.overlaps = 100,
          inherit.aes = FALSE
        )

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Filter and work with only epithelial cells
    # --------------------------------------------------------------------------
    #Create a subset of cells where the cells are only epithelial cells
    data_epithelial <- subset(data, subset = celltype_singleR == "Epithelial_cells")
    data_epithelial <- subset(data_epithelial, subset = major_clusters == "epi")
    
    saveRDS(data_epithelial, file = "data_epithelial.rds")
    
    
    # Visulise first UMAPS
    DimPlot(data_epithelial, reduction = "umap", group.by = "subcluster.v2", label = TRUE, repel = TRUE)
    
    #Save the plot
    save_dimplot(data_epithelial, reduction = "umap", groupby = "subcluster.v2",  filename = "EpithelialData_UMAP_subcluster.v2")

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Plot prteomics subsetted data in the epithelial cells subset and recalculate UMAP
    # --------------------------------------------------------------------------
    .set_point_alpha <- function(p, alpha = 0.3) {
      for (i in seq_along(p$layers)) {
        if (inherits(p$layers[[i]]$geom, "GeomPoint")) {
          p$layers[[i]]$aes_params$alpha <- alpha
        }
      }
      p
    }
    
    # main function
    score_and_plot_proteome_multi <- function(obj, df, set_name,
                                              gene_col = "Genes",
                                              species_col = "Organism",
                                              keep_species = "Homo sapiens",
                                              reduction = "umap",
                                              pt.size = 0.4,
                                              pt.alpha = 0.35,     # <<< NEW transparency argument
                                              choose_cols = NULL) {
      stopifnot(inherits(obj, "Seurat"))
      DefaultAssay(obj) <- "RNA"
    
      if (!is.null(species_col) && species_col %in% colnames(df)) {
        df <- df[df[[species_col]] == keep_species, , drop = FALSE]
      }
    
      ignore_cols <- c("ProteinGroups","Genes","Gene","Organism","Description")
      num_cols <- names(df)[vapply(df, is.numeric, logical(1))]
      ab_cols <- if (is.null(choose_cols)) setdiff(num_cols, ignore_cols) else intersect(choose_cols, names(df))
      if (length(ab_cols) == 0) stop(sprintf("[%s] No numeric abundance columns found.", set_name))
    
      genes_raw <- df[[gene_col]]
      genes <- unique(trimws(sub(";.*$", "", genes_raw)))
      genes_in <- intersect(genes, rownames(obj))
      if (length(genes_in) < 5) {
        warning(sprintf("[%s] <5 genes found in Seurat object; skipping.", set_name))
        return(invisible(NULL))
      }
    
      expr <- GetAssayData(obj, assay = "RNA", slot = "data")[genes_in, , drop = FALSE]
    
      plots <- list(); added_features <- character(0)
      for (abund_col in ab_cols) {
        w <- df[match(genes_in, df[[gene_col]]), abund_col]
        w[!is.finite(w)] <- NA
        w <- pmax(w, 0)
        if (sum(w, na.rm = TRUE) == 0) {
          warning(sprintf("[%s/%s] All-zero weights; skipping.", set_name, abund_col)); next
        }
        w <- w / sum(w, na.rm = TRUE); names(w) <- genes_in
    
        score <- colSums(t(t(expr) * w[rownames(expr)]), na.rm = TRUE)
    
        score_name <- paste0("protScore_", set_name, "_", make.names(abund_col))
        obj[[score_name]] <- score
    
        p <- FeaturePlot(
          obj, features = score_name, reduction = reduction,
          order = TRUE, pt.size = pt.size, min.cutoff = "q5", max.cutoff = "q95"
        ) +
          ggtitle(paste0(set_name, " (", abund_col, ")")) +
          scale_color_viridis_c(option = "viridis")
    
        # --- apply transparency ---
        p <- .set_point_alpha(p, pt.alpha)
    
        plots[[paste0(set_name, "_", abund_col)]] <- p
        added_features <- c(added_features, score_name)
      }
    
      list(object = obj, plots = plots, features = added_features, n_genes = length(genes_in))
    }
    
    plots <- list()
    
    res <- score_and_plot_proteome_multi(
      data_epithelial, stomach_NIC, "Stomach_NIC",
      pt.alpha = 0.4   # anywhere from 0.15–0.4 works great
    )
    if (!is.null(res)) { data_epithelial <- res$object; plots <- c(plots, res$plots) }
    
    res <- score_and_plot_proteome_multi(
      data_epithelial, stomach_NM, "Stomach_NM",
      pt.alpha = 0.4   # anywhere from 0.15–0.4 works great
    )
    res <- score_and_plot_proteome_multi(data_epithelial, stomach_NM,  "Stomach_NM")
    if (!is.null(res)) { data_epithelial <- res$object; plots <- c(plots, res$plots) }
    
    # Filter only valid ggplot objects (prevents wrap_plots error)
    plots <- Filter(function(x) inherits(x, "ggplot"), plots)
    
    # Plot all the plots so you can compare them
    grid <- wrap_plots(plots, ncol = 2)
    grid

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Add cell type labels to the plots
    # --------------------------------------------------------------------------
    add_cluster_labels <- function(plot_obj, seurat_obj, reduction = "umap", cluster_col = "subcluster.v2") {
      # Extract embeddings
      emb <- Embeddings(seurat_obj, reduction)
      clusters <- seurat_obj[[cluster_col]][,1]
      if (inherits(clusters, "Rle")) clusters <- as.vector(clusters)
      
      df_lab <- data.frame(
        UMAP_1 = emb[,1],
        UMAP_2 = emb[,2],
        cluster = clusters
      )
      df_lab <- df_lab[!is.na(df_lab$cluster), , drop = FALSE]
      
      # Get cluster medians for labels
      centers <- df_lab %>%
        group_by(cluster) %>%
        summarize(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2))
      
      # Add labels to existing plot
      plot_obj + 
        geom_text_repel(
          data = centers,
          aes(x = UMAP_1, y = UMAP_2, label = cluster),
          size = 4, color = "black",
          max.overlaps = Inf,
          inherit.aes = FALSE
        )
    }
    
    #Apply the function to all the plots
    plots_labeled <- lapply(plots, function(p) {
      add_cluster_labels(p, data_epithelial, reduction = "umap", cluster_col = "subcluster.v2")
    })

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Extremely similar plots explanation
    # --------------------------------------------------------------------------
    # Looks like there is an overlap of more than 90% of the genes between subsets, and the values are also high correlated. When you compute a weighted module score, the dominant signal comes from “housekeeping / essential epithelial proteins” expressed in almost all epithelial cells — so the score highlights the same regions of the UMAP every time.This is why the colors overlap — the proteome signatures are not distinct enough at a bulk level to separate epithelial subclusters.
    
    # Check overlap of gene sets
    sets <- list(
      Colon_EIF = unique(colon_EIF$Genes),
      Colon_NM = unique(colon_NM$Genes),
      Jejunum_EIF = unique(jejunum_EIF$Genes),
      Jejunum_NM = unique(jejunum_NM$Genes),
      Stomach_NIC = unique(stomach_NIC$Genes),
      Stomach_NM = unique(stomach_NM$Genes)
    )
    
    overlap_matrix <- matrix(0, nrow = length(sets), ncol = length(sets),
                             dimnames = list(names(sets), names(sets)))
    for (i in names(sets)) {
      for (j in names(sets)) {
        overlap_matrix[i, j] <- length(intersect(sets[[i]], sets[[j]])) / 
                                min(length(sets[[i]]), length(sets[[j]]))
      }
    }
    
    round(overlap_matrix, 2)

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Try to do a new arrangement for UMAP
    # --------------------------------------------------------------------------
    # check you have PCA
    Reductions(data_epithelial)          # should include "pca"
    ncol(Embeddings(data_epithelial, "pca"))
    
    set.seed(1234)
    pcs_to_use <- 1:40  # or 1:40 since you have 40 PCs
    
    # Rebuild neighbors for the epithelial-only graph
    data_epithelial_neighbours <- FindNeighbors(data_epithelial, reduction = "pca", dims = pcs_to_use)
    
    # Make a fresh UMAP (keep old one intact by giving it a new name)
    data_epithelial_UMAP <- RunUMAP(
      data_epithelial_neighbours,
      reduction = "pca",
      dims = pcs_to_use,
      reduction.name = "umap_epi",
      reduction.key  = "umapEpi_"
    )
    
    DimPlot(data_epithelial_UMAP, reduction = "umap_epi", group.by = "seurat_clusters", label = TRUE)
    DimPlot(data_epithelial_UMAP, reduction = "umap_epi", group.by = "subcluster.v2", label = TRUE)
    
    #Save the plots
    save_dimplot(data_epithelial_UMAP, reduction = "umap_epi", groupby = "subcluster.v2", filename = "EpithelialData_recomputed_UMAP_subcluster.v2")
    save_dimplot(data_epithelial_UMAP, reduction = "umap_epi", groupby = "seurat_clusters",  filename = "EpithelialData_recomputed_UMAP_seurat_clusters")

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Plot protein abundances per each one of the subsets
    # --------------------------------------------------------------------------
    # ---------- scorer (now includes alpha = 0.4) ----------
    score_and_plot_proteome_multi <- function(obj, df, set_name,
                                              gene_col = "Genes",
                                              species_col = "Organism",
                                              keep_species = "Homo sapiens",
                                              reduction = "umap_epi",
                                              pt.size = 0.4,
                                              choose_cols = NULL) {
      stopifnot(inherits(obj, "Seurat"))
      DefaultAssay(obj) <- "RNA"
    
      # ---- helper inside function to add transparency ----
      set_alpha <- function(p, alpha = 0.4) {
        for (i in seq_along(p$layers)) {
          if (inherits(p$layers[[i]]$geom, "GeomPoint")) {
            p$layers[[i]]$aes_params$alpha <- alpha
          }
        }
        p
      }
      # ---------------------------------------------------
    
      if (!is.null(species_col) && species_col %in% colnames(df)) {
        df <- df[df[[species_col]] == keep_species, , drop = FALSE]
      }
    
      ignore_cols <- c("ProteinGroups","Genes","Gene","Organism","Description")
      num_cols <- names(df)[vapply(df, is.numeric, logical(1))]
      ab_cols <- if (is.null(choose_cols)) setdiff(num_cols, ignore_cols) else intersect(choose_cols, names(df))
      if (length(ab_cols) == 0) stop(sprintf("[%s] No numeric abundance columns found.", set_name))
    
      genes_raw <- df[[gene_col]]
      genes <- unique(trimws(sub(";.*$", "", genes_raw)))
      genes_in <- intersect(genes, rownames(obj))
      if (length(genes_in) < 5) {
        warning(sprintf("[%s] <5 genes found in Seurat object; skipping.", set_name))
        return(invisible(NULL))
      }
    
      expr <- GetAssayData(obj, assay = "RNA", slot = "data")[genes_in, , drop = FALSE]
    
      plots <- list(); added_features <- character(0)
      for (abund_col in ab_cols) {
        w <- df[match(genes_in, df[[gene_col]]), abund_col]
        w[!is.finite(w)] <- NA
        w <- pmax(w, 0)
        if (sum(w, na.rm = TRUE) == 0) {
          warning(sprintf("[%s/%s] All-zero weights; skipping.", set_name, abund_col)); next
        }
        w <- w / sum(w, na.rm = TRUE); names(w) <- genes_in
    
        score <- colSums(t(t(expr) * w[rownames(expr)]), na.rm = TRUE)
    
        score_name <- paste0("protScore_", set_name, "_", make.names(abund_col))
        obj[[score_name]] <- score
        
        p <- FeaturePlot(
          obj, features = score_name, reduction = reduction,
          order = TRUE, pt.size = pt.size, min.cutoff = "q5", max.cutoff = "q95"
        ) +
          ggtitle(paste0(set_name, " (", abund_col, ")")) +
          scale_color_viridis_c(option = "viridis")
    
        # ---- APPLY TRANSPARENCY HERE ----
        p <- set_alpha(p, alpha = 0.4)
    
        plots[[paste0(set_name, "_", abund_col)]] <- p
        added_features <- c(added_features, score_name)
      }
    
      list(object = obj, plots = plots, features = added_features, n_genes = length(genes_in))
    }
    
    # ---------- build the PCA-based UMAP just once ----------
    # (keep it on the same object to retain metadata)
    pcs_to_use <- 1:40
    data_epithelial <- FindNeighbors(data_epithelial, reduction = "pca", dims = pcs_to_use)
    data_epithelial <- RunUMAP(data_epithelial, reduction = "pca", dims = pcs_to_use,
                               reduction.name = "umap_epi", reduction.key = "umapEpi_")
    
    # ---------- helper to add cluster labels from subcluster.v2 ----------
    library(ggrepel); library(dplyr)
    
    add_cluster_labels <- function(plot_obj, seurat_obj, reduction = "umap_epi", cluster_col = "subcluster.v2") {
      emb <- Embeddings(seurat_obj, reduction)
      clusters <- seurat_obj[[cluster_col]][,1]
      if (inherits(clusters, "Rle")) clusters <- as.vector(clusters)
    
      df_lab <- data.frame(UMAP_1 = emb[,1], UMAP_2 = emb[,2], cluster = clusters)
      df_lab <- df_lab[!is.na(df_lab$cluster), , drop = FALSE]
    
      centers <- df_lab %>% group_by(cluster) %>%
        summarize(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2), .groups = "drop")
    
      plot_obj +
        geom_text_repel(data = centers,
                        aes(x = UMAP_1, y = UMAP_2, label = cluster),
                        size = 4, color = "black", max.overlaps = Inf,
                        inherit.aes = FALSE)
    }
    
    # Run scoring on ALL datasets and plot on the NEW UMAP
    plots <- list()
    
    
    datasets <- list(
      Stomach_NIC = stomach_NIC,
      Stomach_NM  = stomach_NM
    )
    
    for (nm in names(datasets)) {
      res <- score_and_plot_proteome_multi(data_epithelial, datasets[[nm]], nm,
                                           reduction = "umap_epi")
    
      if (!is.null(res)) {
        data_epithelial <- res$object
        
        for (plot_name in names(res$plots)) {
          # Add cluster labels
          p_labeled <- add_cluster_labels(
            res$plots[[plot_name]], 
            data_epithelial,
            reduction = "umap_epi",
            cluster_col = "subcluster.v2"
          )
          
          # Save immediately
          ggsave(
            filename = file.path(out_dir, paste0("proteome_recomputed_", plot_name, ".png")),
            plot = p_labeled,
            width = 8,
            height = 6,
            dpi = 500,
            units = "in",
            limitsize = FALSE
          )
          
          # Store in list for viewing in R
          plots[[plot_name]] <- p_labeled
        }
      }
    }
    
    #Save the plots
    #ggsave(filename = file.path(out_dir, "proteome_recomputed_UMAP.png"), grid_recomputed, width = 12, height = 7, dpi = 500)

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Read glycogenes
    # --------------------------------------------------------------------------
    # Dotplot of glycogenes ----
    glyco_df <- read_excel("../glycogenes.xlsx")
    
    # Expect columns: Glycogenes, Group
    glyco_df <- glyco_df %>%
      filter(Glycogenes %in% rownames(data_epithelial)) %>%
      mutate(
        Group = factor(
          Type,
          levels = c("O-glycan", "Sialylation", "Fucosylation", "N-glycan", "Other")
        )
      )
    
    head(glyco_df)

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Create the dotplot
    # --------------------------------------------------------------------------
    #Save the plots
    dotplot_dir <- file.path(out_dir, "Dotplots")
    dir.create(dotplot_dir, showWarnings = FALSE, recursive = TRUE)
    
    #Create functions for the dotplots
    DefaultAssay(data_epithelial) <- "RNA"
    
    make_glyco_dotplot <- function(obj, genes, title) {
      DotPlot(obj, features = genes, group.by = "subcluster.v2") +
        scale_color_viridis_c(option = "viridis") +
        RotatedAxis() +
        ggtitle(title) +
        theme_bw() +
        theme(
          axis.text.x = element_text(
            angle = 45,
            hjust = 1,
            vjust = 1,
            size = 6
          ),
          axis.title  = element_blank(),
          plot.title  = element_text(hjust = 0.5, face = "bold")
        )
    }
    
    glyco_plots <- glyco_df %>%
      split(.$Group) %>% 
      lapply(function(df) {   # df = one group only (e.g., only Sialylation genes)
        
        this_group  <- unique(df$Group)     # "Sialylation", "Fucosylation", etc
        these_genes <- df$Glycogenes        # ONLY the genes from this group
        
        p <- make_glyco_dotplot(
          obj   = data_epithelial,
          genes = these_genes,
          title = this_group
        )
        
        # save each group plot
        ggsave(
          filename = file.path(dotplot_dir, paste0("dotplot_", this_group, ".png")),
          plot = p,
          width = 20,
          height = 6,
          dpi = 300
        )
        
        return(p)
      })
    
    glyco_plots

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Group cell populations
    # --------------------------------------------------------------------------
    #Subset the data with the cell pupulations we want
    keep_clusters <- c(
      "Chief", "PC", "PG/Neck1", "PG/Neck2", "GKN+F", "ADH1+GKN1-F", "Pr_epi", "NE1", "NE2", "Ent", "Gob")
    
    data_epi_grouped <- subset(data_epithelial, subset = subcluster.v2 %in% keep_clusters)
    
    
    # Make sure CellType is character (avoid factor headaches)
    data_epi_grouped$subcluster.v2 <- as.character(data_epi_grouped$subcluster.v2)
    
    # Define your aggregation map
    group_map <- c(
      # Chief
      "Chief" = "Chief",
      
      #Parietal
      "PC" = "Parietal",
      
      #Neck/PG
      "PG/Neck1" = "Neck/PG",
      "PG/Neck2" = "Neck/PG",
      
      #Pit/surface mucous
      "GKN+F" = "Pit/surface mucous",
      "ADH1+GKN1-F" = "Pit/surface mucous"
    )
    
    # Create new grouped column (unmapped values become NA; you can keep them if you prefer)
    data_epi_grouped$CellTypeGroup <- unname(group_map[data_epi_grouped$subcluster.v2])
    
    # Optional: keep any clusters you didn't map (instead of NA)
    data_epi_grouped$CellTypeGroup[is.na(data_epi_grouped$CellTypeGroup)] <- data_epi_grouped$subcluster.v2[is.na(data_epi_grouped$CellTypeGroup)]
    
    # Set order on x-axis
    data_epi_grouped$CellTypeGroup <- factor(
      data_epi_grouped$CellTypeGroup,
      levels = c("Chief", "Parietal", "Neck/PG", "Pit/surface mucous")
    )
    
    saveRDS(data_epi_grouped, file = "data_epithelial_stomach.rds")
    

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Read glycogenes
    # --------------------------------------------------------------------------
    # Dotplot of glycogenes ----
    glyco_df_selected <- read_excel("../Selected_glycosylation_enzymes.xlsx")
    
    # Expect columns: Glycogenes, Group
    glyco_df_selected <- glyco_df_selected %>%
      filter(Glycogenes %in% rownames(data_epi_grouped)) %>%
      mutate(
        Group = factor(
          Type,
          levels = c("O-glycan", "Fucosylation / Sialylation", "N-glycan", "Other")
        )
      )
    
    head(glyco_df_selected)

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Make the dotplot for each one of the classes and then save
    # --------------------------------------------------------------------------
    make_glyco_dotplot_grouped <- function(obj, genes, title) {
      DotPlot(obj, features = genes, group.by = "CellTypeGroup") +
        scale_color_viridis_c(option = "viridis") +
        RotatedAxis() +
        ggtitle(title) +
        theme_bw() +
        theme(
          axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 8),
          axis.title  = element_blank(),
          plot.title  = element_text(hjust = 0.5, face = "bold")
        )
    }
    
    # Save into your existing Figures folder (out_dir)
    save_dir <- "../Stomach data/Figures/Dotplots/"  
    
    # split safely + drop empty groups
    glyco_df_selected <- droplevels(glyco_df_selected)
    glyco_split <- split(glyco_df_selected, glyco_df_selected$Group, drop = TRUE)
    
    glyco_plots_grouped <- lapply(names(glyco_split), function(grp) {
    
      df <- glyco_split[[grp]]
      genes <- unique(df$Glycogenes)
      genes <- intersect(genes, rownames(data_epi_grouped))
      if (length(genes) == 0) return(NULL)
    
      p <- make_glyco_dotplot_grouped(data_epi_grouped, genes, grp)
    
      # sanitize filename (removes spaces/slashes/etc.)
      safe_grp <- make.names(grp)
      ggsave(
        filename = file.path(save_dir, paste0("dotplot_grouped_", safe_grp, ".png")),
        plot = p, width = 12, height = 5, dpi = 300
      )
    
      p
    })
    
    names(glyco_plots_grouped) <- names(glyco_split)
    glyco_plots_grouped <- Filter(Negate(is.null), glyco_plots_grouped)

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Combine stomach proteomics datasets
    # --------------------------------------------------------------------------
    # Combine EIF + NM into one table
    stomach_all <- stomach_NIC
    
    #data_epithelial_stem <- data_epithelial %>%
    #  subset(Cluster == "Stem")
    
    glycogenes <-c("GALNT1", "GALNT2", "GALNT3", "GALNT4", "GALNT5", "GALNT6", "GALNT7", "GALNT10", "GALNT12", "B3GNT3", "B4GALT1", "B4GALT4", "C1GALT1C1", "GCNT1", "GCNT3", "A4GNT", "OGT", "OGA", "MGAT1", "MGAT2", "MGAT3", "MGAT5", "FUT2", "FUT3", "FUT8", "ST3GAL1", "ST3GAL4", "ST3GAL6", "ST6GAL1", "ST6GALNAC1", "GAL3ST2"
    )
    
    stomach_all <- stomach_all %>%
      subset(Genes == glycogenes)
    

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Match with RNA (unchanged logic)
    # --------------------------------------------------------------------------
    genes_common <- intersect(stomach_all$Genes, rownames(data_epithelial))
    
    rna_avg <- data.frame(
      Genes = genes_common,
      RNA = Matrix::rowMeans(
        GetAssayData(data_epithelial, slot = "data")[genes_common, ]
      )
    )
    
    corr_df <- stomach_all %>%
      dplyr::filter(.data$Genes %in% genes_common) %>%
      dplyr::inner_join(rna_avg, by = "Genes")
    
    corr_df <- corr_df %>%
      dplyr::filter(
        !is.na(RNA),
        !is.nan(RNA),
        !is.na(stomach_NIC_avg),
        !is.nan(stomach_NIC_avg),
        RNA > 0,
        stomach_NIC_avg > 0
      )

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: unnamed
    # --------------------------------------------------------------------------
    cor_test <- cor.test(corr_df$RNA, corr_df$stomach_NIC_avg, method = "pearson")
    
    cor_test
    
    p_corr <- ggplot(corr_df, aes(RNA, stomach_NIC_avg)) +
      geom_point(color = "black", size = 2) +
      geom_smooth(method = "lm", se = TRUE, color = "red", fill = "red", alpha = 0.3) +
      annotate(
        "text",
        x = min(corr_df$RNA),
        y = max(corr_df$stomach_NIC_avg),
        label = paste0(
          "R = ", round(cor_test$estimate, 2),
          ", p = ", signif(cor_test$p.value, 3)
        ),
        hjust = 0, vjust = 1
      ) +
      labs(
        title = "stomach epithelium: RNA vs Proteomics (EIF)",
        x = "RNA expression (average)",
        y = "Proteomics abundance (average)"
      ) +
      theme_classic(base_size = 14)
    
    p_corr
    
  }))
}

# ==============================================================================
# STAGE 4 — FIGURE 1 MARKERS
# ==============================================================================

if (run_stage_4_figure1_markers) {
  run_in_directory(figure_dir, local({

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Call for the data
    # --------------------------------------------------------------------------
    # Working directory is controlled by the pipeline configuration above.
    
    #Call the datasets already filtered and annotated
    data_jejunum <- readRDS("Jejunum data/data_epithelial_jejunum.rds")
    data_colon <- readRDS("Colon data/data_epithelial_colon.rds")
    data_stomach <- readRDS("Stomach data/data_epithelial_stomach.rds")
    
    #Call for the glycogenes dataset
    #glycogenes <- read_excel("/Users/zdc476/Desktop/PhD/Jose scRNA/Selected_glycosylation_enzymes.xlsx")
    glycogenes <- read_excel("Figure 1_markers.xlsx")

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Modify the datasets
    # --------------------------------------------------------------------------
    #Add a column with the organ name
    data_jejunum$Organ  <- "Jejunum"
    data_colon$Organ    <- "Colon"
    data_stomach$Organ  <- "Stomach"

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Merge all datasets
    # --------------------------------------------------------------------------
    data_all <- merge(
      x = data_jejunum,
      y = list(data_colon, data_stomach),
      add.cell.ids = c("Jejunum", "Colon", "Stomach"),
      project = "Gut"
    )

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Prepare data for plotting
    # --------------------------------------------------------------------------
    #Populations merged (one line per organ)
    data_all$Organ_only <- factor(
      data_all$Organ,
      levels = c("Jejunum", "Colon", "Stomach")
    )

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Plotting function
    # --------------------------------------------------------------------------
    dotplot_theme <- function() {
      theme_bw() +
        theme(
          panel.grid = element_blank(),
          axis.title = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
          plot.title = element_text(hjust = 0.5, face = "bold")
        )
    }

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Gene lists
    # --------------------------------------------------------------------------
    genes_use <- unique(glycogenes$Genes)
    genes_use <- intersect(genes_use, rownames(data_all))

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: PLOT with populations separated
    # --------------------------------------------------------------------------
    # Populations separated
    data_all$Organ_CellType <- paste(
      data_all$Organ,
      data_all$CellTypeGroup,
      sep = " | "
    )
    
    data_all$Organ_CellType <- as.character(data_all$Organ_CellType)
    
    data_all <- subset(data_all, !is.na(Organ_CellType))
    
    # IMPORTANT: explicitly define levels from the DATA, not unique()
    data_all$Organ_CellType <- factor(
      data_all$Organ_CellType,
      levels = sort(unique(data_all$Organ_CellType))
    )
    
    
    #Create the plot
    DefaultAssay(data_all) <- "RNA"
    
    p_pop_sep <- DotPlot(
      data_all,
      features = genes_use,
      group.by = "Organ_CellType",
      dot.scale = 6
    ) +
      scale_size(range = c(3, 8)) +
      scale_color_viridis_c(option = "viridis") +  
      RotatedAxis() +
      ggtitle("Markers") +
      dotplot_theme()
    
    #Print the plot
    p_pop_sep
    
    #Save the plot
    ggsave(
      filename = "Figures/DotPlot_markers_populations_viridis_Figure1.png",
      plot = p_pop_sep,
      width = 11,
      height = 6,
      dpi = 600
    )

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Plot per organ
    # --------------------------------------------------------------------------
    # One line per organ (merged populations)
    data_all$Organ_only <- as.character(data_all$Organ)
    
    # Optional: enforce order
    data_all$Organ_only <- factor(
      data_all$Organ_only,
      levels = c("Colon", "Jejunum", "Stomach")
    )
    
    DefaultAssay(data_all) <- "RNA"
    
    p_pop_merged <- DotPlot(
      data_all,
      features = genes_use,
      group.by = "Organ_only",
      dot.scale = 6
    ) +
      scale_size(range = c(2, 6)) +
      scale_color_viridis_c(option = "viridis") +
      RotatedAxis() +
      ggtitle("Markers") +
      dotplot_theme()
    
    #Print the plot
    p_pop_merged
    
    #Save the plot
    ggsave(
      "Figures/DotPlot_markers_organs_viridis_Figure1.png",
      plot = p_pop_merged,
      width = 8,
      height = 1.85,
      dpi = 600
    )
  }))
}

# ==============================================================================
# STAGE 5 — FIGURE 1 GLYCOENZYMES
# ==============================================================================

if (run_stage_5_figure1_glycoenzymes) {
  run_in_directory(figure_dir, local({

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Call for the data
    # --------------------------------------------------------------------------
    # Working directory is controlled by the pipeline configuration above.
    
    #Call the datasets already filtered and annotated
    data_jejunum <- readRDS("Jejunum data/data_epithelial_jejunum.rds")
    data_colon <- readRDS("Colon data/data_epithelial_colon.rds")
    data_stomach <- readRDS("Stomach data/data_epithelial_stomach.rds")
    
    #Call for the glycogenes dataset
    glycogenes <- read_excel("Glycoenzymes.xlsx")

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Modify the datasets
    # --------------------------------------------------------------------------
    #Add a column with the organ name
    data_jejunum$Organ  <- "Jejunum"
    data_colon$Organ    <- "Colon"
    data_stomach$Organ  <- "Stomach"

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Merge all datasets
    # --------------------------------------------------------------------------
    data_all <- merge(
      x = data_jejunum,
      y = list(data_colon, data_stomach),
      add.cell.ids = c("Jejunum", "Colon", "Stomach"),
      project = "Gut"
    )

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Prepare data for plotting
    # --------------------------------------------------------------------------
    #Populations merged (one line per organ)
    data_all$Organ_only <- factor(
      data_all$Organ,
      levels = c("Jejunum", "Colon", "Stomach")
    )

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Plotting function
    # --------------------------------------------------------------------------
    dotplot_theme <- function() {
      theme_bw() +
        theme(
          panel.grid = element_blank(),
          axis.title = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
          plot.title = element_text(hjust = 0.5, face = "bold")
        )
    }

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Gene lists
    # --------------------------------------------------------------------------
    genes_use <- unique(glycogenes$Glycogenes)
    genes_use <- intersect(genes_use, rownames(data_all))

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: PLOT with populations separated
    # --------------------------------------------------------------------------
    # Populations separated
    data_all$Organ_CellType <- paste(
      data_all$Organ,
      data_all$CellTypeGroup,
      sep = " | "
    )
    
    data_all$Organ_CellType <- as.character(data_all$Organ_CellType)
    
    data_all <- subset(data_all, !is.na(Organ_CellType))
    
    # IMPORTANT: explicitly define levels from the DATA, not unique()
    data_all$Organ_CellType <- factor(
      data_all$Organ_CellType,
      levels = sort(unique(data_all$Organ_CellType))
    )
    
    
    #Create the plot
    DefaultAssay(data_all) <- "RNA"
    
    p_pop_sep <- DotPlot(
      data_all,
      features = genes_use,
      group.by = "Organ_CellType",
      dot.scale = 6
    ) +
      scale_size(range = c(3, 8)) +
      scale_color_viridis_c(option = "viridis") +  
      RotatedAxis() +
      ggtitle("Glycoenzymes") +
      dotplot_theme()
    
    #Print the plot
    p_pop_sep
    
    #Save the plot
    ggsave(
      filename = "Figures/DotPlot_glycoenzymes_populations_viridis_Figure1.png",
      plot = p_pop_sep,
      width = 12,
      height = 7,
      dpi = 600
    )

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Plot per organ
    # --------------------------------------------------------------------------
    # One line per organ (merged populations)
    data_all$Organ_only <- as.character(data_all$Organ)
    
    # Optional: enforce order
    data_all$Organ_only <- factor(
      data_all$Organ_only,
      levels = c("Colon", "Jejunum", "Stomach")
    )
    
    DefaultAssay(data_all) <- "RNA"
    
    p_pop_merged <- DotPlot(
      data_all,
      features = genes_use,
      group.by = "Organ_only",
      dot.scale = 6
    ) +
      scale_size(range = c(2, 6)) +
      scale_color_viridis_c(option = "viridis") +
      RotatedAxis() +
      ggtitle("Glycoenzymes") +
      dotplot_theme()
    
    #Print the plot
    p_pop_merged
    
    #Save the plot
    ggsave(
      "Figures/DotPlot_glycoenzymes_organs_viridis_Figure1.png",
      plot = p_pop_merged,
      width = 10,
      height = 2,
      dpi = 600
    )

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Averafe both values for the different patients for the proteomics data
    # --------------------------------------------------------------------------
    if (FALSE) {
      # Make sure numeric
      colon_EIF$Colon_Pat96_EIF  <- as.numeric(colon_EIF$Colon_Pat96_EIF)
      colon_EIF$Colon_Pat125_EIF <- as.numeric(colon_EIF$Colon_Pat125_EIF)
      
      # Average EIF samples
      colon_EIF_avg <- colon_EIF %>%
        mutate(
          Proteomics = rowMeans(
            across(c(Colon_Pat96_EIF, Colon_Pat125_EIF)),
            na.rm = TRUE
          )
        ) %>%
        select(Genes, Proteomics)
      
    }

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Subset the proteomics data for the genes_use
    # --------------------------------------------------------------------------
    if (FALSE) {
      genes_common <- intersect(
        intersect(colon_EIF_avg$Genes, rownames(data_colon)),
        genes_use
      )
    }

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Subset the single cell data for the genes_use
    # --------------------------------------------------------------------------
    if (FALSE) {
      DefaultAssay(data_colon) <- "RNA"
      
      rna_avg <- Matrix::rowMeans(
        GetAssayData(data_colon, slot = "data")[genes_common, ]
      )
      
      rna_df <- data.frame(
        Genes = genes_common,
        RNA = rna_avg
      )
    }

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Merge RNA and proteomics data
    # --------------------------------------------------------------------------
    if (FALSE) {
      corr_df <- colon_EIF_avg %>%
        filter(Genes %in% genes_common) %>%
        inner_join(rna_df, by = "Genes") %>%
        filter(
          !is.na(RNA),
          !is.na(Proteomics),
          RNA > 0,
          Proteomics > 0
        )
      
      corr_df$Proteomics_log <- log1p(corr_df$Proteomics)
      
      cor.test(corr_df$RNA, corr_df$Proteomics_log)
      
    }

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Compute correlation
    # --------------------------------------------------------------------------
    if (FALSE) {
      cor_test <- cor.test(
        corr_df$RNA,
        corr_df$Proteomics_log,
        method = "pearson"
      )
      
      cor_test
      
    }

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Plot the data
    # --------------------------------------------------------------------------
    if (FALSE) {
      p_corr <- ggplot(corr_df, aes(RNA, Proteomics)) +
        geom_point(size = 2, alpha = 0.8, color = "#1F77B4") +
        geom_smooth(method = "lm", se = TRUE,
                    color = "red", fill = "red", alpha = 0.2) +
        annotate(
          "text",
          x = min(corr_df$RNA),
          y = max(corr_df$Proteomics),
          label = paste0(
            "r = ", round(cor_test$estimate, 2),
            "\np = ", signif(cor_test$p.value, 3)
          ),
          hjust = 0,
          vjust = 1,
          size = 5
        ) +
        labs(
          title = "Colon EIF: RNA vs Proteomics (selected genes)",
          x = "RNA expression (log-normalized)",
          y = "Proteomics abundance"
        ) +
        theme_classic(base_size = 14)
      
      p_corr
    }

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Averafe both values for the different patients for the proteomics data
    # --------------------------------------------------------------------------
    if (FALSE) {
      # Make sure numeric
      jejunum_EIF$Jejunum_Pat84_EIF  <- as.numeric(jejunum_EIF$Jejunum_Pat84_EIF)
    }

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Subset the proteomics data for the genes_use
    # --------------------------------------------------------------------------
    if (FALSE) {
      genes_common <- intersect(
        intersect(jejunum_EIF$Genes, rownames(data_jejunum)),
        genes_use
      )
    }

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Subset the single cell data for the genes_use
    # --------------------------------------------------------------------------
    if (FALSE) {
      DefaultAssay(data_jejunum) <- "RNA"
      
      rna_avg <- Matrix::rowMeans(
        GetAssayData(data_jejunum, slot = "data")[genes_common, ]
      )
      
      rna_df <- data.frame(
        Genes = genes_common,
        RNA = rna_avg
      )
    }

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Merge RNA and proteomics data
    # --------------------------------------------------------------------------
    if (FALSE) {
      corr_df <- jejunum_EIF %>%
        filter(Genes %in% genes_common) %>%
        inner_join(rna_df, by = "Genes") %>%
        filter(
          !is.na(RNA),
          !is.na(Proteomics),
          RNA > 0,
          Proteomics > 0
        )
      
      corr_df$Proteomics_log <- log1p(corr_df$Proteomics)
      
      cor.test(corr_df$RNA, corr_df$Proteomics_log)
      
    }

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Compute correlation
    # --------------------------------------------------------------------------
    if (FALSE) {
      cor_test <- cor.test(
        corr_df$RNA,
        corr_df$Proteomics_log,
        method = "pearson"
      )
      
      cor_test
      
    }

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Plot the data
    # --------------------------------------------------------------------------
    if (FALSE) {
      p_corr <- ggplot(corr_df, aes(RNA, Proteomics)) +
        geom_point(size = 2, alpha = 0.8, color = "#1F77B4") +
        geom_smooth(method = "lm", se = TRUE,
                    color = "red", fill = "red", alpha = 0.2) +
        annotate(
          "text",
          x = min(corr_df$RNA),
          y = max(corr_df$Proteomics),
          label = paste0(
            "r = ", round(cor_test$estimate, 2),
            "\np = ", signif(cor_test$p.value, 3)
          ),
          hjust = 0,
          vjust = 1,
          size = 5
        ) +
        labs(
          title = "Jejunum EIF: RNA vs Proteomics (selected genes)",
          x = "RNA expression (log-normalized)",
          y = "Proteomics abundance"
        ) +
        theme_classic(base_size = 14)
      
      p_corr
    }

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Averafe both values for the different patients for the proteomics data
    # --------------------------------------------------------------------------
    if (FALSE) {
      # Make sure numeric
      stomach_NIC$Colon_Pat96_EIF  <- as.numeric(stomach_NIC$Colon_Pat96_EIF)
      stomach_NIC$Colon_Pat125_EIF <- as.numeric(stomach_NIC$Colon_Pat125_EIF)
      
      # Average EIF samples
      stomach_NIC_avg <- stomach_NIC %>%
        mutate(
          Proteomics = rowMeans(
            across(c(Colon_Pat96_EIF, Colon_Pat125_EIF)),
            na.rm = TRUE
          )
        ) %>%
        select(Genes, Proteomics)
      
    }

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Subset the proteomics data for the genes_use
    # --------------------------------------------------------------------------
    if (FALSE) {
      genes_common <- intersect(
        intersect(stomach_EIF$Genes, rownames(data_stomach)),
        genes_use
      )
    }

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Subset the single cell data for the genes_use
    # --------------------------------------------------------------------------
    if (FALSE) {
      DefaultAssay(data_stomach) <- "RNA"
      
      rna_avg <- Matrix::rowMeans(
        GetAssayData(data_stomach, slot = "data")[genes_common, ]
      )
      
      rna_df <- data.frame(
        Genes = genes_common,
        RNA = rna_avg
      )
    }

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Merge RNA and proteomics data
    # --------------------------------------------------------------------------
    if (FALSE) {
      corr_df <- stomach_EIF %>%
        filter(Genes %in% genes_common) %>%
        inner_join(rna_df, by = "Genes") %>%
        filter(
          !is.na(RNA),
          !is.na(Proteomics),
          RNA > 0,
          Proteomics > 0
        )
      
      corr_df$Proteomics_log <- log1p(corr_df$Proteomics)
      
      cor.test(corr_df$RNA, corr_df$Proteomics_log)
      
    }

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Compute correlation
    # --------------------------------------------------------------------------
    if (FALSE) {
      cor_test <- cor.test(
        corr_df$RNA,
        corr_df$Proteomics_log,
        method = "pearson"
      )
      
      cor_test
      
    }

    # --------------------------------------------------------------------------
    # Original R Markdown chunk: Plot the data
    # --------------------------------------------------------------------------
    if (FALSE) {
      p_corr <- ggplot(corr_df, aes(RNA, Proteomics)) +
        geom_point(size = 2, alpha = 0.8, color = "#1F77B4") +
        geom_smooth(method = "lm", se = TRUE,
                    color = "red", fill = "red", alpha = 0.2) +
        annotate(
          "text",
          x = min(corr_df$RNA),
          y = max(corr_df$Proteomics),
          label = paste0(
            "r = ", round(cor_test$estimate, 2),
            "\np = ", signif(cor_test$p.value, 3)
          ),
          hjust = 0,
          vjust = 1,
          size = 5
        ) +
        labs(
          title = "stomach EIF: RNA vs Proteomics (selected genes)",
          x = "RNA expression (log-normalized)",
          y = "Proteomics abundance"
        ) +
        theme_classic(base_size = 14)
      
      p_corr
    }
  }))
}

# ==============================================================================
# End of pipeline
# ==============================================================================
message("Integrated gut organoid analysis pipeline finished.")
