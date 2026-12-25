############################################################
# T2_03_sPLSDA_sex_axis_ANIMAL_031_TOKEN_projection.R
#
# Sex baseline paper - Trial 2
#
# Purpose:
#   Build an exploratory supervised sex-associated transcriptomic
#   axis using sPLS-DA in wild known-sex crocodiles.
#
#   ANIMAL_031_TOKEN is NOT used for training, tuning, feature selection,
#   or performance estimation. It is projected post hoc.
#
# Main interpretation:
#   sPLS-DA is used to identify a supervised sex-associated
#   multigene axis, not to claim definitive molecular sexing.
############################################################


# ==========================================================
# A. SETUP
# ==========================================================

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(tidyverse)
  library(mixOmics)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(matrixStats)
  library(tibble)
  library(pROC)
})

set.seed(123)

start_time_script <- Sys.time()


# ==========================================================
# B. PATHS AND INPUT MANIFEST
# ==========================================================

outdir <- "{{WORKSPACE_ROOT}}/SexBaseline_Paper1_DESeq2_T2"

script_outdir <- file.path(outdir, "04_sPLSDA_sex_axis")

dir.create(script_outdir, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(script_outdir, "01_input_QC"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(script_outdir, "02_tuning"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(script_outdir, "03_final_model"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(script_outdir, "04_selected_genes"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(script_outdir, "05_figures_scores"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(script_outdir, "06_figures_heatmaps"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(script_outdir, "07_ANIMAL_031_TOKEN_projection"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(script_outdir, "08_DESeq2_integration"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "09_logs_sessionInfo"), showWarnings = FALSE, recursive = TRUE)

x_file <- file.path(
  outdir,
  "02_global_QC_PCA_PERMANOVA/04_final_matrices/RLOG_final_wild_known48_no_ANIMAL_031_TOKEN_samples_x_genes_for_sPLSDA.csv"
)

metadata_file <- file.path(
  outdir,
  "02_global_QC_PCA_PERMANOVA/04_final_matrices/metadata_wild_known48_no_ANIMAL_031_TOKEN_for_sPLSDA.csv"
)

nb32_file <- file.path(
  outdir,
  "02_global_QC_PCA_PERMANOVA/04_final_matrices/RLOG_final_ANIMAL_031_TOKEN_genes_x_sample_for_projection.csv"
)

deseq2_file <- file.path(
  outdir,
  "03_DESeq2_sex/03_contrast_tables/DESeq2_main_Male_vs_Female_design_Site_Sex_all_genes.csv"
)

if (!file.exists(x_file)) {
  stop("Missing X matrix file. Run T2_01 first: ", x_file)
}

if (!file.exists(metadata_file)) {
  stop("Missing metadata file. Run T2_01 first: ", metadata_file)
}

if (!file.exists(nb32_file)) {
  warning("ANIMAL_031_TOKEN file missing. ANIMAL_031_TOKEN projection will be skipped: ", nb32_file)
}

if (!file.exists(deseq2_file)) {
  warning("DESeq2 table missing. DESeq2 integration will be skipped: ", deseq2_file)
}


# ==========================================================
# C. PARAMETERS
# ==========================================================

ncomp_use <- 2

folds_cv <- 5
nrepeat_tune <- 50
nrepeat_perf <- 50

restricted_grids <- list(
  restricted_max50 = c(5, 10, 15, 20, 25, 30, 40, 50),
  restricted_max100 = c(5, 10, 15, 20, 25, 30, 40, 50, 75, 100)
)

distances_use <- c("max.dist", "centroids.dist", "mahalanobis.dist")
main_distance <- "max.dist"

# Final model selection:
# Use best BER, but if max50 and max100 are similar, prefer compact max50.
ber_tolerance_for_compact_model <- 0.02

# Heatmaps
heatmap_top_n <- c(25, 45)

# Classification zones for later ML/ANIMAL_031_TOKEN language
female_like_threshold <- 0.30
male_like_threshold <- 0.70

# For variables with >6 levels, if ever used as shape.
manual_shape_values <- c(
  16, 17, 15, 3, 7, 8, 0, 1, 2, 5, 6, 9, 10, 11, 12, 13, 14
)


# ==========================================================
# D. HELPER FUNCTIONS
# ==========================================================

assign_probability_class <- function(p_male) {
  dplyr::case_when(
    is.na(p_male) ~ NA_character_,
    p_male >= male_like_threshold ~ "Male-like",
    p_male <= female_like_threshold ~ "Female-like",
    TRUE ~ "Intermediate"
  )
}


safe_auc <- function(y, score) {
  
  df <- data.frame(y = y, score = score) %>%
    dplyr::filter(!is.na(y), !is.na(score), y %in% c("Female", "Male"))
  
  if (nrow(df) < 4 || length(unique(df$y)) < 2) {
    return(NA_real_)
  }
  
  roc_obj <- tryCatch(
    pROC::roc(
      response = factor(df$y, levels = c("Female", "Male")),
      predictor = df$score,
      levels = c("Female", "Male"),
      quiet = TRUE,
      direction = "auto"
    ),
    error = function(e) NULL
  )
  
  if (is.null(roc_obj)) return(NA_real_)
  
  as.numeric(pROC::auc(roc_obj))
}


extract_tune_ber <- function(tune_res, distance = "max.dist", ncomp = 2) {
  
  err <- tune_res$error.rate
  
  if (is.null(err)) {
    return(NA_real_)
  }
  
  keep_choice <- suppressWarnings(as.numeric(tune_res$choice.keepX[ncomp]))
  keep_label <- as.character(keep_choice)
  comp_label <- paste0("comp", ncomp)
  
  # Case A:
  # tune_res$error.rate is directly a matrix:
  # rows = keepX, columns = comp1/comp2
  if (is.matrix(err) || is.data.frame(err)) {
    
    err_mat <- as.matrix(err)
    
    rn <- rownames(err_mat)
    cn <- colnames(err_mat)
    
    if (!is.null(rn) && !is.null(cn)) {
      
      row_hit <- which(rn == keep_label)
      col_hit <- which(cn == comp_label)
      
      if (length(row_hit) > 0 && length(col_hit) > 0) {
        return(suppressWarnings(as.numeric(err_mat[row_hit[1], col_hit[1]])))
      }
    }
    
    # fallback: selected component column, last row
    if (ncol(err_mat) >= ncomp) {
      return(suppressWarnings(as.numeric(err_mat[nrow(err_mat), ncomp])))
    }
    
    return(suppressWarnings(as.numeric(err_mat[nrow(err_mat), ncol(err_mat)])))
  }
  
  # Case B:
  # tune_res$error.rate$BER$max.dist style
  if (is.list(err) && "BER" %in% names(err)) {
    err <- err$BER
  }
  
  if (is.list(err) && distance %in% names(err)) {
    
    err_dist <- err[[distance]]
    
    if (is.matrix(err_dist) || is.data.frame(err_dist)) {
      
      err_mat <- as.matrix(err_dist)
      
      rn <- rownames(err_mat)
      cn <- colnames(err_mat)
      
      if (!is.null(rn) && !is.null(cn)) {
        
        row_hit <- which(rn == keep_label)
        col_hit <- which(cn == comp_label)
        
        if (length(row_hit) > 0 && length(col_hit) > 0) {
          return(suppressWarnings(as.numeric(err_mat[row_hit[1], col_hit[1]])))
        }
      }
      
      if (ncol(err_mat) >= ncomp) {
        return(suppressWarnings(as.numeric(err_mat[nrow(err_mat), ncomp])))
      }
      
      return(suppressWarnings(as.numeric(err_mat[nrow(err_mat), ncol(err_mat)])))
    }
    
    if (is.numeric(err_dist)) {
      return(suppressWarnings(as.numeric(tail(err_dist, 1))))
    }
  }
  
  NA_real_
}


extract_perf_error <- function(perf_obj, error_type = "BER", distance = "max.dist", ncomp = 2) {
  
  err <- perf_obj$error.rate
  
  if (is.null(err)) {
    return(NA_real_)
  }
  
  if (!is.list(err) || !error_type %in% names(err)) {
    return(NA_real_)
  }
  
  err_mat <- err[[error_type]]
  
  if (!(is.matrix(err_mat) || is.data.frame(err_mat))) {
    return(NA_real_)
  }
  
  err_mat <- as.matrix(err_mat)
  
  row_label <- paste0("comp", ncomp)
  col_label <- distance
  
  rn <- rownames(err_mat)
  cn <- colnames(err_mat)
  
  if (!is.null(rn) && !is.null(cn)) {
    
    row_hit <- which(rn == row_label)
    col_hit <- which(cn == col_label)
    
    if (length(row_hit) > 0 && length(col_hit) > 0) {
      return(suppressWarnings(as.numeric(err_mat[row_hit[1], col_hit[1]])))
    }
  }
  
  # fallback: rows = components, columns = distances
  if (nrow(err_mat) >= ncomp && distance %in% colnames(err_mat)) {
    return(suppressWarnings(as.numeric(err_mat[ncomp, distance])))
  }
  
  NA_real_
}


extract_selected_genes <- function(model, comp_vec = seq_len(ncomp_use)) {
  
  out <- purrr::map_dfr(
    comp_vec,
    function(comp_i) {
      
      selected_i <- mixOmics::selectVar(model, comp = comp_i)
      
      if (is.null(selected_i)) {
        return(data.frame())
      }
      
      tbl <- selected_i$value
      
      if (is.null(tbl) || nrow(tbl) == 0) {
        return(data.frame())
      }
      
      gene_ids <- rownames(tbl)
      
      possible_loading_cols <- c(
        "value.var",
        "value",
        "loading",
        "Loading",
        paste0("comp", comp_i)
      )
      
      hit <- intersect(possible_loading_cols, colnames(tbl))
      
      if (length(hit) > 0) {
        loading_col <- hit[1]
        loading_values <- as.numeric(tbl[[loading_col]])
      } else {
        
        numeric_cols <- colnames(tbl)[vapply(tbl, is.numeric, logical(1))]
        
        if (length(numeric_cols) > 0) {
          loading_col <- numeric_cols[1]
          loading_values <- as.numeric(tbl[[loading_col]])
        } else {
          loading_col <- NA_character_
          loading_values <- rep(NA_real_, nrow(tbl))
        }
      }
      
      data.frame(
        GeneID = gene_ids,
        Component = comp_i,
        Loading = loading_values,
        AbsLoading = abs(loading_values),
        LoadingColumnUsed = loading_col,
        stringsAsFactors = FALSE
      )
    }
  )
  
  out %>%
    dplyr::filter(!is.na(GeneID), GeneID != "") %>%
    dplyr::arrange(Component, dplyr::desc(AbsLoading))
}


extract_nb32_class_predictions <- function(pred_obj, distances_use) {
  
  pred_classes <- list()
  
  for (dist_i in distances_use) {
    
    class_obj <- pred_obj$class[[dist_i]]
    
    if (is.null(class_obj)) {
      next
    }
    
    class_df <- as.data.frame(class_obj, stringsAsFactors = FALSE)
    
    # Typical case:
    # rows = samples, columns = comp1/comp2
    if ("ANIMAL_031_TOKEN" %in% rownames(class_df)) {
      
      tmp <- class_df %>%
        tibble::rownames_to_column("Sample") %>%
        tidyr::pivot_longer(
          cols = -Sample,
          names_to = "Component",
          values_to = "PredictedSex"
        ) %>%
        dplyr::mutate(Distance = dist_i)
      
    } else if ("ANIMAL_031_TOKEN" %in% colnames(class_df)) {
      
      # Alternative case:
      # rows = components, columns = samples
      tmp <- class_df %>%
        tibble::rownames_to_column("Component") %>%
        dplyr::transmute(
          Sample = "ANIMAL_031_TOKEN",
          Component = Component,
          PredictedSex = .data[["ANIMAL_031_TOKEN"]],
          Distance = dist_i
        )
      
    } else {
      
      # Fallback for one-sample prediction where sample name is lost
      tmp <- class_df %>%
        tibble::rownames_to_column("Component") %>%
        tidyr::pivot_longer(
          cols = -Component,
          names_to = "Sample",
          values_to = "PredictedSex"
        ) %>%
        dplyr::mutate(Distance = dist_i)
    }
    
    tmp <- tmp %>%
      dplyr::mutate(
        Sample = ifelse(Sample %in% c("comp1", "comp2", "1", "2"), "ANIMAL_031_TOKEN", Sample),
        Component = dplyr::case_when(
          Component %in% c("1", "dim1", "Dim1") ~ "comp1",
          Component %in% c("2", "dim2", "Dim2") ~ "comp2",
          TRUE ~ as.character(Component)
        )
      ) %>%
      dplyr::select(Distance, Sample, Component, PredictedSex)
    
    pred_classes[[dist_i]] <- tmp
  }
  
  dplyr::bind_rows(pred_classes) %>%
    dplyr::arrange(Distance, Component)
}


make_score_plot <- function(scores_df, xvar, yvar, color_var, shape_var, title_text, outfile_prefix) {
  
  shape_levels <- unique(as.character(stats::na.omit(scores_df[[shape_var]])))
  
  p <- ggplot2::ggplot(
    scores_df,
    ggplot2::aes(
      x = .data[[xvar]],
      y = .data[[yvar]],
      color = .data[[color_var]],
      shape = .data[[shape_var]]
    )
  ) +
    ggplot2::geom_point(size = 3, alpha = 0.9) +
    ggrepel::geom_text_repel(
      ggplot2::aes(label = Sample),
      size = 2.5,
      max.overlaps = 50,
      show.legend = FALSE
    ) +
    ggplot2::theme_bw() +
    ggplot2::labs(
      title = title_text,
      x = xvar,
      y = yvar,
      color = color_var,
      shape = shape_var
    )
  
  if (length(shape_levels) > 6) {
    shape_values_named <- stats::setNames(
      manual_shape_values[seq_along(shape_levels)],
      shape_levels
    )
    p <- p + ggplot2::scale_shape_manual(values = shape_values_named)
  }
  
  pdf(paste0(outfile_prefix, ".pdf"), width = 7.5, height = 6)
  print(p)
  dev.off()
  
  png(paste0(outfile_prefix, ".png"), width = 2000, height = 1600, res = 250)
  print(p)
  dev.off()
  
  invisible(p)
}


# ==========================================================
# E. LOAD DATA
# ==========================================================

X <- read.csv(
  x_file,
  row.names = 1,
  check.names = FALSE
)

metadata <- read.csv(
  metadata_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

metadata <- metadata %>%
  dplyr::mutate(
    Sample = as.character(Sample),
    Site = factor(Site),
    Sex = factor(Sex, levels = c("Female", "Male")),
    Maturity = factor(Maturity),
    TL = suppressWarnings(as.numeric(TL)),
    Weight = suppressWarnings(as.numeric(Weight))
  ) %>%
  dplyr::filter(Sex %in% c("Female", "Male"))

X <- X[metadata$Sample, , drop = FALSE]

stopifnot(all(rownames(X) == metadata$Sample))

gene_sd <- apply(X, 2, sd, na.rm = TRUE)
keep_genes <- is.finite(gene_sd) & gene_sd > 0
X <- X[, keep_genes, drop = FALSE]

Y <- metadata$Sex

write.csv(
  data.frame(
    n_samples = nrow(X),
    n_genes = ncol(X),
    n_Female = sum(Y == "Female"),
    n_Male = sum(Y == "Male")
  ),
  file.path(script_outdir, "01_input_QC/input_dimensions.csv"),
  row.names = FALSE
)

write.csv(
  metadata,
  file.path(script_outdir, "01_input_QC/metadata_used_for_sPLSDA.csv"),
  row.names = FALSE
)

write.csv(
  as.data.frame(table(metadata$Site, metadata$Sex)),
  file.path(script_outdir, "01_input_QC/table_site_by_sex.csv"),
  row.names = FALSE
)

write.csv(
  as.data.frame(table(metadata$Maturity, metadata$Sex)),
  file.path(script_outdir, "01_input_QC/table_maturity_by_sex.csv"),
  row.names = FALSE
)


# ==========================================================
# F. TUNING RESTRICTED GRIDS
# ==========================================================

tuning_results <- list()
tuning_summary <- list()

for (grid_name in names(restricted_grids)) {
  
  message("Running sPLS-DA tuning: ", grid_name)
  
  grid_values <- restricted_grids[[grid_name]]
  
  set.seed(123)
  
  tune_res <- mixOmics::tune.splsda(
    X = X,
    Y = Y,
    ncomp = ncomp_use,
    validation = "Mfold",
    folds = folds_cv,
    nrepeat = nrepeat_tune,
    dist = distances_use,
    test.keepX = grid_values,
    progressBar = TRUE,
    measure = "BER"
  )
  
  tuning_results[[grid_name]] <- tune_res
  
  saveRDS(
    tune_res,
    file.path(script_outdir, "02_tuning", paste0("tune_", grid_name, ".rds"))
  )
  
  capture.output(
    str(tune_res$error.rate),
    file = file.path(script_outdir, "02_tuning", paste0("structure_error_rate_", grid_name, ".txt"))
  )
  
  choice_keepX <- as.numeric(tune_res$choice.keepX[seq_len(ncomp_use)])
  names(choice_keepX) <- paste0("comp", seq_len(ncomp_use))
  
  ber_val <- extract_tune_ber(
    tune_res = tune_res,
    distance = main_distance,
    ncomp = ncomp_use
  )
  
  tuning_summary[[grid_name]] <- data.frame(
    Grid = grid_name,
    MaxKeepX = max(grid_values),
    keepX_comp1 = choice_keepX[1],
    keepX_comp2 = choice_keepX[2],
    BER_main_distance = ber_val,
    Distance = main_distance,
    stringsAsFactors = FALSE
  )
}

tuning_summary_df <- dplyr::bind_rows(tuning_summary)

write.csv(
  tuning_summary_df,
  file.path(script_outdir, "02_tuning/tuning_summary.csv"),
  row.names = FALSE
)


# ==========================================================
# G. CHOOSE FINAL MODEL
# ==========================================================

if (all(is.na(tuning_summary_df$BER_main_distance))) {
  
  warning(
    "All BER_main_distance values are NA. Falling back to restricted_max50 for compact interpretability."
  )
  
  final_grid_name <- "restricted_max50"
  
} else {
  
  best_ber <- min(tuning_summary_df$BER_main_distance, na.rm = TRUE)
  
  compact_candidate <- tuning_summary_df %>%
    dplyr::filter(Grid == "restricted_max50")
  
  if (
    nrow(compact_candidate) == 1 &&
    is.finite(compact_candidate$BER_main_distance) &&
    compact_candidate$BER_main_distance <= best_ber + ber_tolerance_for_compact_model
  ) {
    
    final_grid_name <- "restricted_max50"
    
  } else {
    
    final_grid_name <- tuning_summary_df %>%
      dplyr::arrange(BER_main_distance, MaxKeepX) %>%
      dplyr::slice_head(n = 1) %>%
      dplyr::pull(Grid)
  }
}

final_keepX <- as.numeric(tuning_results[[final_grid_name]]$choice.keepX[seq_len(ncomp_use)])
names(final_keepX) <- paste0("comp", seq_len(ncomp_use))

final_model_choice <- tuning_summary_df %>%
  dplyr::filter(Grid == final_grid_name) %>%
  dplyr::mutate(
    ChosenAsFinal = TRUE,
    SelectionRule = paste0(
      "Best BER, preferring restricted_max50 if within ",
      ber_tolerance_for_compact_model,
      " BER of best model; fallback to restricted_max50 if BER extraction unavailable."
    )
  )

write.csv(
  final_model_choice,
  file.path(script_outdir, "03_final_model/final_model_choice.csv"),
  row.names = FALSE
)

message("Final sPLS-DA grid: ", final_grid_name)
message("Final keepX: ", paste(final_keepX, collapse = ", "))


# ==========================================================
# H. FIT FINAL sPLS-DA MODEL
# ==========================================================

set.seed(123)

final_splsda <- mixOmics::splsda(
  X = X,
  Y = Y,
  ncomp = ncomp_use,
  keepX = final_keepX
)

saveRDS(
  final_splsda,
  file.path(script_outdir, "03_final_model/final_splsDA_model.rds")
)

set.seed(123)

perf_final <- mixOmics::perf(
  final_splsda,
  validation = "Mfold",
  folds = folds_cv,
  nrepeat = nrepeat_perf,
  dist = distances_use,
  progressBar = TRUE
)

saveRDS(
  perf_final,
  file.path(script_outdir, "03_final_model/final_splsDA_perf.rds")
)

capture.output(
  perf_final,
  file = file.path(script_outdir, "03_final_model/final_splsDA_perf_printout.txt")
)

capture.output(
  str(perf_final$error.rate),
  file = file.path(script_outdir, "03_final_model/structure_perf_error_rate.txt")
)

scores <- as.data.frame(final_splsda$variates$X) %>%
  tibble::rownames_to_column("Sample") %>%
  dplyr::rename(
    comp1 = comp1,
    comp2 = comp2
  ) %>%
  dplyr::left_join(metadata, by = "Sample")

write.csv(
  scores,
  file.path(script_outdir, "03_final_model/final_splsDA_scores.csv"),
  row.names = FALSE
)

auc_comp1 <- safe_auc(scores$Sex, scores$comp1)
auc_comp2 <- safe_auc(scores$Sex, scores$comp2)

ber_perf_comp1 <- extract_perf_error(
  perf_obj = perf_final,
  error_type = "BER",
  distance = main_distance,
  ncomp = 1
)

ber_perf_comp2 <- extract_perf_error(
  perf_obj = perf_final,
  error_type = "BER",
  distance = main_distance,
  ncomp = 2
)

overall_perf_comp1 <- extract_perf_error(
  perf_obj = perf_final,
  error_type = "overall",
  distance = main_distance,
  ncomp = 1
)

overall_perf_comp2 <- extract_perf_error(
  perf_obj = perf_final,
  error_type = "overall",
  distance = main_distance,
  ncomp = 2
)

auc_summary <- data.frame(
  Model = final_grid_name,
  keepX_comp1 = final_keepX[1],
  keepX_comp2 = final_keepX[2],
  AUC_comp1 = auc_comp1,
  AUC_comp2 = auc_comp2,
  BER_perf_comp1 = ber_perf_comp1,
  BER_perf_comp2 = ber_perf_comp2,
  Overall_error_perf_comp1 = overall_perf_comp1,
  Overall_error_perf_comp2 = overall_perf_comp2,
  stringsAsFactors = FALSE
)

write.csv(
  auc_summary,
  file.path(script_outdir, "03_final_model/final_splsDA_AUC_summary.csv"),
  row.names = FALSE
)


# ==========================================================
# I. SELECTED GENES
# ==========================================================

selected_genes_long <- extract_selected_genes(
  final_splsda,
  comp_vec = seq_len(ncomp_use)
)

selected_genes_union <- selected_genes_long %>%
  dplyr::group_by(GeneID) %>%
  dplyr::summarise(
    Components = paste(sort(unique(Component)), collapse = ";"),
    max_abs_loading = max(AbsLoading, na.rm = TRUE),
    loading_comp1 = ifelse(any(Component == 1), Loading[Component == 1][1], NA_real_),
    loading_comp2 = ifelse(any(Component == 2), Loading[Component == 2][1], NA_real_),
    .groups = "drop"
  ) %>%
  dplyr::arrange(dplyr::desc(max_abs_loading))

write.csv(
  selected_genes_long,
  file.path(script_outdir, "04_selected_genes/final_splsDA_selected_genes_long.csv"),
  row.names = FALSE
)

write.csv(
  selected_genes_union,
  file.path(script_outdir, "04_selected_genes/final_splsDA_selected_genes_union.csv"),
  row.names = FALSE
)

write.csv(
  selected_genes_union %>% dplyr::slice_head(n = 25),
  file.path(script_outdir, "04_selected_genes/final_splsDA_selected_genes_top25_by_loading.csv"),
  row.names = FALSE
)

write.csv(
  selected_genes_union %>% dplyr::slice_head(n = 10),
  file.path(script_outdir, "04_selected_genes/final_splsDA_selected_genes_top10_by_loading.csv"),
  row.names = FALSE
)


# ==========================================================
# J. SCORE PLOTS
# ==========================================================

make_score_plot(
  scores_df = scores,
  xvar = "comp1",
  yvar = "comp2",
  color_var = "Site",
  shape_var = "Sex",
  title_text = "Final sPLS-DA scores: color = Site, shape = Sex",
  outfile_prefix = file.path(script_outdir, "05_figures_scores/final_splsDA_scores_colorSite_shapeSex")
)

make_score_plot(
  scores_df = scores,
  xvar = "comp1",
  yvar = "comp2",
  color_var = "Sex",
  shape_var = "Maturity",
  title_text = "Final sPLS-DA scores: color = Sex, shape = Maturity",
  outfile_prefix = file.path(script_outdir, "05_figures_scores/final_splsDA_scores_colorSex_shapeMaturity")
)


# ==========================================================
# K. HEATMAPS OF SELECTED GENES
# ==========================================================

metadata_heatmap <- metadata %>%
  dplyr::select(Sample, Site, Sex, Maturity, TL, Weight) %>%
  dplyr::arrange(match(Sample, rownames(X)))

rownames(metadata_heatmap) <- metadata_heatmap$Sample

annotation_col <- metadata_heatmap %>%
  dplyr::select(Site, Sex, Maturity)

for (n_top in heatmap_top_n) {
  
  n_take_heatmap <- min(n_top, nrow(selected_genes_union))
  
  heat_genes <- selected_genes_union %>%
    dplyr::slice_head(n = n_take_heatmap) %>%
    dplyr::pull(GeneID)
  
  heat_genes <- heat_genes[heat_genes %in% colnames(X)]
  
  heat_mat <- t(X[, heat_genes, drop = FALSE])
  
  heat_mat_z <- t(scale(t(heat_mat)))
  heat_mat_z[!is.finite(heat_mat_z)] <- 0
  
  pdf(
    file.path(
      script_outdir,
      "06_figures_heatmaps",
      paste0("Heatmap_top", n_top, "_sPLSDA_selected_genes.pdf")
    ),
    width = 9,
    height = 8
  )
  
  pheatmap::pheatmap(
    heat_mat_z,
    annotation_col = annotation_col,
    show_colnames = TRUE,
    show_rownames = TRUE,
    fontsize_row = ifelse(n_top > 50, 5, 7),
    fontsize_col = 6,
    main = paste0("Top ", n_top, " sPLS-DA selected genes")
  )
  
  dev.off()
  
  png(
    file.path(
      script_outdir,
      "06_figures_heatmaps",
      paste0("Heatmap_top", n_top, "_sPLSDA_selected_genes.png")
    ),
    width = 2200,
    height = 2000,
    res = 250
  )
  
  pheatmap::pheatmap(
    heat_mat_z,
    annotation_col = annotation_col,
    show_colnames = TRUE,
    show_rownames = TRUE,
    fontsize_row = ifelse(n_top > 50, 5, 7),
    fontsize_col = 6,
    main = paste0("Top ", n_top, " sPLS-DA selected genes")
  )
  
  dev.off()
}


# ==========================================================
# L. ANIMAL_031_TOKEN POST HOC PROJECTION
# ==========================================================

nb32_projection_df <- data.frame()
nb32_class_predictions <- data.frame()

if (file.exists(nb32_file)) {
  
  ANIMAL_031_TOKEN_genes_x_sample <- read.csv(
    nb32_file,
    row.names = 1,
    check.names = FALSE
  )
  
  common_genes_nb32 <- intersect(colnames(X), rownames(ANIMAL_031_TOKEN_genes_x_sample))
  
  if (length(common_genes_nb32) < 100) {
    warning(
      "Very few common genes between training matrix and ANIMAL_031_TOKEN matrix: ",
      length(common_genes_nb32)
    )
  }
  
  X_train_common <- X[, common_genes_nb32, drop = FALSE]
  
  ANIMAL_031_TOKEN_x <- as.data.frame(t(ANIMAL_031_TOKEN_genes_x_sample[common_genes_nb32, , drop = FALSE]))
  rownames(ANIMAL_031_TOKEN_x) <- "ANIMAL_031_TOKEN"
  
  set.seed(123)
  
  final_splsda_common <- mixOmics::splsda(
    X = X_train_common,
    Y = Y,
    ncomp = ncomp_use,
    keepX = final_keepX
  )
  
  pred_nb32 <- predict(
    final_splsda_common,
    newdata = ANIMAL_031_TOKEN_x,
    dist = distances_use
  )
  
  saveRDS(
    pred_nb32,
    file.path(script_outdir, "07_ANIMAL_031_TOKEN_projection/ANIMAL_031_TOKEN_prediction_object.rds")
  )
  
  capture.output(
    pred_nb32,
    file = file.path(script_outdir, "07_ANIMAL_031_TOKEN_projection/ANIMAL_031_TOKEN_prediction_printout.txt")
  )
  
  capture.output(
    str(pred_nb32$class),
    file = file.path(script_outdir, "07_ANIMAL_031_TOKEN_projection/structure_ANIMAL_031_TOKEN_prediction_class.txt")
  )
  
  capture.output(
    str(pred_nb32$variates),
    file = file.path(script_outdir, "07_ANIMAL_031_TOKEN_projection/structure_ANIMAL_031_TOKEN_prediction_variates.txt")
  )
  
  nb32_class_predictions <- extract_nb32_class_predictions(
    pred_obj = pred_nb32,
    distances_use = distances_use
  )
  
  write.csv(
    nb32_class_predictions,
    file.path(script_outdir, "07_ANIMAL_031_TOKEN_projection/ANIMAL_031_TOKEN_class_predictions_by_distance_component.csv"),
    row.names = FALSE
  )
  
  nb32_variates_raw <- pred_nb32$variates
  
  if (is.list(nb32_variates_raw)) {
    nb32_variates_raw <- nb32_variates_raw$X
  }
  
  nb32_variates <- as.data.frame(nb32_variates_raw)
  
  rownames(nb32_variates) <- "ANIMAL_031_TOKEN"
  
  nb32_variates <- nb32_variates %>%
    tibble::rownames_to_column("Sample")
  
  comp_cols <- setdiff(colnames(nb32_variates), "Sample")
  
  if (length(comp_cols) >= 1) {
    colnames(nb32_variates)[colnames(nb32_variates) == comp_cols[1]] <- "comp1"
  }
  
  if (length(comp_cols) >= 2) {
    colnames(nb32_variates)[colnames(nb32_variates) == comp_cols[2]] <- "comp2"
  }
  
  if (!"comp2" %in% colnames(nb32_variates)) {
    nb32_variates$comp2 <- NA_real_
  }
  
  nb32_projection_df <- nb32_variates %>%
    dplyr::mutate(
      Sex = "Undetermined",
      Site = "NB",
      Maturity = "Juvenile",
      TL = 54.5,
      Weight = 0.34
    )
  
  write.csv(
    nb32_projection_df,
    file.path(script_outdir, "07_ANIMAL_031_TOKEN_projection/ANIMAL_031_TOKEN_projected_variates.csv"),
    row.names = FALSE
  )
  
  scores_with_nb32 <- scores %>%
    dplyr::mutate(SampleType = "Known-sex training") %>%
    dplyr::bind_rows(
      nb32_projection_df %>%
        dplyr::select(
          Sample,
          comp1,
          comp2,
          Sex,
          Site,
          Maturity,
          TL,
          Weight
        ) %>%
        dplyr::mutate(SampleType = "ANIMAL_031_TOKEN post hoc projection")
    )
  
  p_nb32 <- ggplot2::ggplot(
    scores_with_nb32,
    ggplot2::aes(
      x = comp1,
      y = comp2,
      color = Sex,
      shape = SampleType
    )
  ) +
    ggplot2::geom_point(size = 3, alpha = 0.9) +
    ggrepel::geom_text_repel(
      ggplot2::aes(label = Sample),
      size = 2.5,
      max.overlaps = 60,
      show.legend = FALSE
    ) +
    ggplot2::theme_bw() +
    ggplot2::labs(
      title = "ANIMAL_031_TOKEN post hoc projection on sPLS-DA sex-associated axis",
      subtitle = "ANIMAL_031_TOKEN was excluded from training, tuning, and feature selection",
      x = "sPLS-DA component 1",
      y = "sPLS-DA component 2",
      color = "Sex",
      shape = "Sample type"
    )
  
  pdf(
    file.path(script_outdir, "07_ANIMAL_031_TOKEN_projection/ANIMAL_031_TOKEN_projection_on_sPLSDA_scores.pdf"),
    width = 7.5,
    height = 6
  )
  print(p_nb32)
  dev.off()
  
  png(
    file.path(script_outdir, "07_ANIMAL_031_TOKEN_projection/ANIMAL_031_TOKEN_projection_on_sPLSDA_scores.png"),
    width = 2000,
    height = 1600,
    res = 250
  )
  print(p_nb32)
  dev.off()
}


# ==========================================================
# M. DESEQ2 INTEGRATION
# ==========================================================

if (file.exists(deseq2_file)) {
  
  deseq2_tbl <- read.csv(
    deseq2_file,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  
  integration_tbl <- selected_genes_union %>%
    dplyr::left_join(
      deseq2_tbl %>%
        dplyr::select(
          GeneID,
          baseMean,
          log2FoldChange,
          lfcSE,
          stat,
          pvalue,
          padj,
          Direction,
          Significant_FDR05_LFC1,
          Significant_FDR05,
          Nominal_p05_LFC1
        ),
      by = "GeneID"
    ) %>%
    dplyr::mutate(
      DESeq2_support = dplyr::case_when(
        Significant_FDR05_LFC1 ~ "FDR05_LFC1",
        Significant_FDR05 ~ "FDR05_anyLFC",
        Nominal_p05_LFC1 ~ "Nominal_p05_LFC1",
        TRUE ~ "sPLSDA_only"
      )
    ) %>%
    dplyr::arrange(dplyr::desc(max_abs_loading))
  
  write.csv(
    integration_tbl,
    file.path(script_outdir, "08_DESeq2_integration/sPLSDA_selected_genes_with_DESeq2_support.csv"),
    row.names = FALSE
  )
  
  integration_summary <- integration_tbl %>%
    dplyr::count(DESeq2_support, name = "n_genes")
  
  write.csv(
    integration_summary,
    file.path(script_outdir, "08_DESeq2_integration/sPLSDA_DESeq2_support_summary.csv"),
    row.names = FALSE
  )
}


# ==========================================================
# N. FINAL SUMMARY
# ==========================================================

final_summary <- data.frame(
  final_grid_name = final_grid_name,
  keepX_comp1 = final_keepX[1],
  keepX_comp2 = final_keepX[2],
  n_selected_genes_union = nrow(selected_genes_union),
  AUC_comp1 = auc_comp1,
  AUC_comp2 = auc_comp2,
  BER_perf_comp1 = ber_perf_comp1,
  BER_perf_comp2 = ber_perf_comp2,
  Overall_error_perf_comp1 = overall_perf_comp1,
  Overall_error_perf_comp2 = overall_perf_comp2,
  stringsAsFactors = FALSE
)

write.csv(
  final_summary,
  file.path(script_outdir, "03_final_model/final_splsDA_summary.csv"),
  row.names = FALSE
)


# ==========================================================
# O. README AND SESSION INFO
# ==========================================================

end_time_script <- Sys.time()
elapsed_script <- difftime(end_time_script, start_time_script, units = "mins")

sink(file.path(outdir, "09_logs_sessionInfo/README_T2_03_sPLSDA_sex_axis_ANIMAL_031_TOKEN_projection.txt"))

cat("T2_03_sPLSDA_sex_axis_ANIMAL_031_TOKEN_projection\n")
cat("======================================\n\n")

cat("Purpose:\n")
cat("Build supervised exploratory sex-associated sPLS-DA axis and project ANIMAL_031_TOKEN post hoc.\n\n")

cat("Inputs:\n")
cat("X matrix:", x_file, "\n")
cat("Metadata:", metadata_file, "\n")
cat("ANIMAL_031_TOKEN:", nb32_file, "\n")
cat("DESeq2:", deseq2_file, "\n\n")

cat("Model settings:\n")
cat("ncomp:", ncomp_use, "\n")
cat("folds_cv:", folds_cv, "\n")
cat("nrepeat_tune:", nrepeat_tune, "\n")
cat("nrepeat_perf:", nrepeat_perf, "\n")
cat("main_distance:", main_distance, "\n\n")

cat("Input dimensions:\n")
cat("Samples:", nrow(X), "\n")
cat("Genes:", ncol(X), "\n")
cat("Sex table:\n")
print(table(Y))
cat("\nSite x Sex:\n")
print(table(metadata$Site, metadata$Sex))
cat("\nMaturity x Sex:\n")
print(table(metadata$Maturity, metadata$Sex))
cat("\n\n")

cat("Tuning summary:\n")
print(tuning_summary_df)
cat("\n\n")

cat("Final model choice:\n")
print(final_model_choice)
cat("\n\n")

cat("AUC/performance summary:\n")
print(auc_summary)
cat("\n\n")

cat("Final summary:\n")
print(final_summary)
cat("\n\n")

cat("ANIMAL_031_TOKEN class predictions:\n")
print(nb32_class_predictions)
cat("\n\n")

cat("Interpretation note:\n")
cat("sPLS-DA is used as an exploratory supervised sex-associated axis.\n")
cat("ANIMAL_031_TOKEN is projected post hoc and should not be interpreted as definitive sex assignment.\n\n")

cat("Key outputs:\n")
cat("- 04_sPLSDA_sex_axis/02_tuning/tuning_summary.csv\n")
cat("- 04_sPLSDA_sex_axis/03_final_model/final_splsDA_summary.csv\n")
cat("- 04_sPLSDA_sex_axis/04_selected_genes/final_splsDA_selected_genes_union.csv\n")
cat("- 04_sPLSDA_sex_axis/05_figures_scores/final_splsDA_scores_colorSite_shapeSex.pdf\n")
cat("- 04_sPLSDA_sex_axis/07_ANIMAL_031_TOKEN_projection/ANIMAL_031_TOKEN_class_predictions_by_distance_component.csv\n")
cat("- 04_sPLSDA_sex_axis/07_ANIMAL_031_TOKEN_projection/ANIMAL_031_TOKEN_projection_on_sPLSDA_scores.pdf\n")
cat("- 04_sPLSDA_sex_axis/08_DESeq2_integration/sPLSDA_selected_genes_with_DESeq2_support.csv\n")

sink()

sink(file.path(outdir, "09_logs_sessionInfo/sessionInfo_T2_03.txt"))
sessionInfo()
sink()

message("T2_03 completed.")
message("Elapsed time: ", round(as.numeric(elapsed_script), 2), " minutes")

############################################################
# END T2_03
############################################################