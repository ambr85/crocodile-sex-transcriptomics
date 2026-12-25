# ==============================================================================
# T3_05_nested_ML_sex_panel_without_ZP1.R
# SexBaseline Paper 1 — Trial 3
#
# PURPOSE
# -------
# Build and audit an exploratory sex-associated transcriptomic gene panel
# after excluding ZP1 before sPLS-DA feature selection.
#
# WORKFLOW
# --------
# 1. Candidate genes from:
#      - Trial 3 ZP1-excluded sPLS-DA panel.
#      - Genes in Trial 3 represented WGCNA modules.
# 2. Explicit exclusion of ZP1 from every stage.
# 3. Nested LOOCV with gene ranking and selection repeated inside every
#    training fold.
# 4. Five models:
#      A. NestedClean_genesOnly
#      B. NestedClean_genesPlusMaturity
#      C. NestedClean_genesPlusTLWeight
#      D. AdultOnly_nestedGenesOnly
#      E. NoJuvenile_nestedGenesOnly
# 5. Final full-data exploratory panels.
# 6. Post hoc ANIMAL_031_TOKEN projection.
# 7. Comparison with canonical Trial 2 glmnet results.
#
# IMPORTANT
# ---------
# - Training population: 48 wild known-sex individuals.
# - ANIMAL_031_TOKEN is excluded from all feature selection, fitting and validation.
# - ANIMAL_031_TOKEN is projected only after final full-data models are constructed.
# - ZP1 is explicitly excluded from candidate universe, fold ranking,
#   preselection, glmnet fitting and final panels.
# - The model is exploratory and is not a validated diagnostic sex assay.
# ==============================================================================


# ==============================================================================
# A. CLEAN SESSION
# ==============================================================================

rm(list = ls())
gc()

options(
  stringsAsFactors = FALSE,
  scipen = 999
)

set.seed(20260727)

script_start_time <- Sys.time()

while (grDevices::dev.cur() > 1) {
  grDevices::dev.off()
}


# ==============================================================================
# B. PACKAGES
# ==============================================================================

required_packages <- c(
  "glmnet",
  "pROC",
  "pheatmap",
  "dplyr",
  "tidyr",
  "tibble",
  "ggplot2",
  "purrr",
  "stringr",
  "grid"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_packages) > 0) {
  stop(
    "Missing required packages: ",
    paste(
      missing_packages,
      collapse = ", "
    )
  )
}


# ==============================================================================
# C. PATHS
# ==============================================================================

base_input_dir <- "{{WORKSPACE_ROOT}}"

trial2_dir <- file.path(
  base_input_dir,
  "SexBaseline_Paper1_DESeq2_T2"
)

trial3_dir <- file.path(
  base_input_dir,
  "SexBaseline_Paper1_Trial3"
)

t2_wgcna_object_file <- file.path(
  trial2_dir,
  "05_WGCNA_sex_axis_ALLGENES",
  "08_objects",
  "T2_04_WGCNA_ALLGENES_SINGLEBLOCK_complete_object.rds"
)

t3_splsda_object_file <- file.path(
  trial3_dir,
  "02_sPLSDA_without_ZP1",
  "03_objects",
  "T3_02_sPLSDA_without_ZP1_complete_object.rds"
)

t3_wgcna_object_file <- file.path(
  trial3_dir,
  "03_WGCNA_mapping_without_ZP1",
  "03_objects",
  "T3_03_WGCNA_mapping_without_ZP1_complete_object.rds"
)

t3_ssgsea_object_file <- file.path(
  trial3_dir,
  "04_ssGSEA_without_ZP1",
  "07_objects",
  "T3_04_ssGSEA_category_context_without_ZP1_complete_object.rds"
)

nb32_file <- file.path(
  trial2_dir,
  "02_global_QC_PCA_PERMANOVA",
  "04_final_matrices",
  "RLOG_final_ANIMAL_031_TOKEN_genes_x_sample_for_projection.csv"
)

t2_ml_object_file <- file.path(
  trial2_dir,
  "07_T2_06_nested_ML_sex_panel",
  "09_objects",
  "T2_06_nested_ML_sex_panel_complete_object.rds"
)

ml_dir <- file.path(
  trial3_dir,
  "05_glmnet_without_ZP1"
)

input_dir <- file.path(
  ml_dir,
  "01_inputs"
)

candidate_dir <- file.path(
  ml_dir,
  "02_candidate_universe"
)

nested_dir <- file.path(
  ml_dir,
  "03_nested_LOOCV"
)

performance_dir <- file.path(
  ml_dir,
  "04_performance"
)

final_model_dir <- file.path(
  ml_dir,
  "05_final_models"
)

feature_stability_dir <- file.path(
  ml_dir,
  "06_feature_stability"
)

nb32_dir <- file.path(
  ml_dir,
  "07_ANIMAL_031_TOKEN_projection"
)

figure_dir <- file.path(
  ml_dir,
  "08_figures"
)

heatmap_dir <- file.path(
  figure_dir,
  "01_final_panel_heatmaps"
)

roc_dir <- file.path(
  figure_dir,
  "02_ROC"
)

prediction_figure_dir <- file.path(
  figure_dir,
  "03_predictions"
)

feature_figure_dir <- file.path(
  figure_dir,
  "04_feature_frequency_coefficients"
)

audit_figure_dir <- file.path(
  figure_dir,
  "05_maturity_discordance"
)

comparison_figure_dir <- file.path(
  figure_dir,
  "06_T2_vs_T3"
)

table_dir <- file.path(
  ml_dir,
  "09_tables"
)

audit_dir <- file.path(
  table_dir,
  "01_discordant_maturity_audit"
)

summary_dir <- file.path(
  table_dir,
  "02_final_summary"
)

comparison_table_dir <- file.path(
  table_dir,
  "03_T2_vs_T3"
)

object_dir <- file.path(
  ml_dir,
  "10_objects"
)

readme_dir <- file.path(
  ml_dir,
  "11_readme"
)

global_comparison_dir <- file.path(
  trial3_dir,
  "08_comparison_T2_vs_T3",
  "glmnet_without_ZP1"
)

global_comparison_table_dir <- file.path(
  global_comparison_dir,
  "01_tables"
)

global_comparison_figure_dir <- file.path(
  global_comparison_dir,
  "02_figures"
)

log_dir <- file.path(
  trial3_dir,
  "11_logs_and_session_info"
)

directories_to_create <- c(
  ml_dir,
  input_dir,
  candidate_dir,
  nested_dir,
  performance_dir,
  final_model_dir,
  feature_stability_dir,
  nb32_dir,
  figure_dir,
  heatmap_dir,
  roc_dir,
  prediction_figure_dir,
  feature_figure_dir,
  audit_figure_dir,
  comparison_figure_dir,
  table_dir,
  audit_dir,
  summary_dir,
  comparison_table_dir,
  object_dir,
  readme_dir,
  global_comparison_dir,
  global_comparison_table_dir,
  global_comparison_figure_dir,
  log_dir
)

invisible(
  lapply(
    directories_to_create,
    dir.create,
    recursive = TRUE,
    showWarnings = FALSE
  )
)

required_input_files <- c(
  t2_wgcna_object_file,
  t3_splsda_object_file,
  t3_wgcna_object_file
)

missing_input_files <- required_input_files[
  !file.exists(required_input_files)
]

if (length(missing_input_files) > 0) {
  stop(
    paste0(
      "Required input files are missing:\n",
      paste(
        missing_input_files,
        collapse = "\n"
      )
    )
  )
}


# ==============================================================================
# D. PARAMETERS
# ==============================================================================

female_like_threshold <- 0.30
male_like_threshold <- 0.70
binary_threshold <- 0.50

alpha_elastic_net <- 0.50
inner_folds <- 5
lambda_choice <- "lambda.min"

preselect_n_genes <- 30

remove_LOC_genes <- TRUE

exclude_unwanted_core_genes <- TRUE
exclude_strong_site_genes <- TRUE

site_p_exclusion_threshold <- 0.001

minimum_candidate_genes <- 10

top_features_to_plot <- 25

main_model_name <- "NestedClean_genesOnly"

forbidden_gene_ids <- c(
  "ZP1"
)

model_definitions <- list(
  
  NestedClean_genesOnly = list(
    covariates = character(0),
    training_subset = "all"
  ),
  
  NestedClean_genesPlusMaturity = list(
    covariates = c("Maturity"),
    training_subset = "all"
  ),
  
  NestedClean_genesPlusTLWeight = list(
    covariates = c(
      "TL",
      "Weight"
    ),
    training_subset = "all"
  ),
  
  AdultOnly_nestedGenesOnly = list(
    covariates = character(0),
    training_subset = "adult"
  ),
  
  NoJuvenile_nestedGenesOnly = list(
    covariates = character(0),
    training_subset = "no_juvenile"
  )
)

unwanted_core_keywords <- c(
  "xenobiotic",
  "detox",
  "detoxification",
  "drug metabolism",
  "chemical",
  "toxic",
  "toxicity",
  "toxin",
  "pollut",
  "pollution",
  "contaminant",
  "ahr",
  "aryl hydrocarbon",
  "cytochrome",
  "cyp",
  "oxidative stress",
  "reactive oxygen",
  "glutathione",
  "response to alcohol",
  "response to cadmium",
  "response to metal",
  "response to pesticide",
  "endocrine disrupt",
  "endocrine disruption"
)


# ==============================================================================
# E. HELPER FUNCTIONS
# ==============================================================================

safe_numeric <- function(x) {
  
  suppressWarnings(
    as.numeric(
      as.character(x)
    )
  )
}


clean_gene_id <- function(x) {
  
  x <- as.character(x)
  x <- trimws(x)
  x <- gsub("\\s+", "", x)
  x <- gsub("\\..*$", "", x)
  
  x
}


clean_character <- function(x) {
  
  x <- as.character(x)
  x <- trimws(x)
  x[x == ""] <- NA_character_
  
  x
}


assert_no_forbidden_genes <- function(
    genes,
    stage_name
) {
  
  genes <- unique(
    clean_gene_id(genes)
  )
  
  forbidden_clean <- clean_gene_id(
    forbidden_gene_ids
  )
  
  detected_forbidden <- intersect(
    genes,
    forbidden_clean
  )
  
  if (length(detected_forbidden) > 0) {
    stop(
      paste0(
        "Forbidden genes detected at stage '",
        stage_name,
        "': ",
        paste(
          detected_forbidden,
          collapse = ", "
        )
      )
    )
  }
  
  invisible(TRUE)
}


assign_probability_class <- function(p_male) {
  
  dplyr::case_when(
    
    is.na(p_male) ~
      NA_character_,
    
    p_male >= male_like_threshold ~
      "Male-like",
    
    p_male <= female_like_threshold ~
      "Female-like",
    
    TRUE ~
      "Intermediate"
  )
}


make_binary_prediction <- function(p_male) {
  
  dplyr::case_when(
    
    is.na(p_male) ~
      NA_character_,
    
    p_male >= binary_threshold ~
      "Male",
    
    TRUE ~
      "Female"
  )
}


safe_auc <- function(
    truth,
    probability
) {
  
  temporary_data <- data.frame(
    Truth = as.character(truth),
    Probability = safe_numeric(probability),
    stringsAsFactors = FALSE
  ) |>
    dplyr::filter(
      Truth %in% c(
        "Female",
        "Male"
      ),
      is.finite(
        Probability
      )
    )
  
  if (
    nrow(temporary_data) < 4 ||
    length(unique(temporary_data$Truth)) < 2
  ) {
    return(NA_real_)
  }
  
  roc_object <- tryCatch(
    pROC::roc(
      response = factor(
        temporary_data$Truth,
        levels = c(
          "Female",
          "Male"
        )
      ),
      predictor = temporary_data$Probability,
      levels = c(
        "Female",
        "Male"
      ),
      direction = "auto",
      quiet = TRUE
    ),
    error = function(error_object) {
      NULL
    }
  )
  
  if (is.null(roc_object)) {
    return(NA_real_)
  }
  
  as.numeric(
    pROC::auc(
      roc_object
    )
  )
}


calculate_performance <- function(
    data,
    probability_column,
    truth_column = "Sex",
    model_name
) {
  
  temporary_data <- data |>
    dplyr::filter(
      .data[[truth_column]] %in% c(
        "Female",
        "Male"
      ),
      is.finite(
        .data[[probability_column]]
      )
    ) |>
    dplyr::mutate(
      PredictedSexTemporary =
        make_binary_prediction(
          .data[[probability_column]]
        ),
      CorrectTemporary =
        PredictedSexTemporary ==
        .data[[truth_column]],
      PredictedClassTemporary =
        assign_probability_class(
          .data[[probability_column]]
        )
    )
  
  true_positive <- sum(
    temporary_data[[truth_column]] == "Male" &
      temporary_data$PredictedSexTemporary == "Male"
  )
  
  true_negative <- sum(
    temporary_data[[truth_column]] == "Female" &
      temporary_data$PredictedSexTemporary == "Female"
  )
  
  false_positive <- sum(
    temporary_data[[truth_column]] == "Female" &
      temporary_data$PredictedSexTemporary == "Male"
  )
  
  false_negative <- sum(
    temporary_data[[truth_column]] == "Male" &
      temporary_data$PredictedSexTemporary == "Female"
  )
  
  sensitivity <- ifelse(
    true_positive + false_negative > 0,
    true_positive /
      (
        true_positive +
          false_negative
      ),
    NA_real_
  )
  
  specificity <- ifelse(
    true_negative + false_positive > 0,
    true_negative /
      (
        true_negative +
          false_positive
      ),
    NA_real_
  )
  
  balanced_accuracy <- mean(
    c(
      sensitivity,
      specificity
    ),
    na.rm = TRUE
  )
  
  data.frame(
    Model = model_name,
    N = nrow(temporary_data),
    AUC = safe_auc(
      temporary_data[[truth_column]],
      temporary_data[[probability_column]]
    ),
    Accuracy = mean(
      temporary_data$CorrectTemporary,
      na.rm = TRUE
    ),
    BalancedAccuracy = balanced_accuracy,
    Sensitivity = sensitivity,
    Specificity = specificity,
    TP = true_positive,
    TN = true_negative,
    FP = false_positive,
    FN = false_negative,
    FemaleLike = sum(
      temporary_data$PredictedClassTemporary ==
        "Female-like",
      na.rm = TRUE
    ),
    Intermediate = sum(
      temporary_data$PredictedClassTemporary ==
        "Intermediate",
      na.rm = TRUE
    ),
    MaleLike = sum(
      temporary_data$PredictedClassTemporary ==
        "Male-like",
      na.rm = TRUE
    ),
    stringsAsFactors = FALSE
  )
}


safe_gene_auc <- function(
    truth,
    expression
) {
  
  tryCatch(
    {
      
      roc_object <- pROC::roc(
        response = factor(
          truth,
          levels = c(
            "Female",
            "Male"
          )
        ),
        predictor = expression,
        levels = c(
          "Female",
          "Male"
        ),
        direction = "auto",
        quiet = TRUE
      )
      
      as.numeric(
        pROC::auc(
          roc_object
        )
      )
    },
    error = function(error_object) {
      NA_real_
    }
  )
}


safe_anova_term_p <- function(
    formula,
    data,
    term
) {
  
  fitted_model <- tryCatch(
    stats::lm(
      formula,
      data = data
    ),
    error = function(error_object) {
      NULL
    }
  )
  
  if (is.null(fitted_model)) {
    return(NA_real_)
  }
  
  anova_table <- tryCatch(
    as.data.frame(
      stats::anova(
        fitted_model
      )
    ),
    error = function(error_object) {
      NULL
    }
  )
  
  if (is.null(anova_table)) {
    return(NA_real_)
  }
  
  anova_table$Term <- rownames(
    anova_table
  )
  
  if (!term %in% anova_table$Term) {
    return(NA_real_)
  }
  
  as.numeric(
    anova_table[
      anova_table$Term == term,
      "Pr(>F)"
    ][1]
  )
}


make_stratified_fold_id <- function(
    outcome,
    number_of_folds,
    seed
) {
  
  outcome <- as.character(outcome)
  
  class_counts <- table(
    outcome
  )
  
  effective_folds <- min(
    number_of_folds,
    min(class_counts)
  )
  
  if (effective_folds < 2) {
    stop(
      "Not enough samples in both classes for internal CV."
    )
  }
  
  set.seed(seed)
  
  fold_id <- integer(
    length(outcome)
  )
  
  for (class_name in names(class_counts)) {
    
    class_indices <- which(
      outcome == class_name
    )
    
    class_indices <- sample(
      class_indices,
      length(class_indices),
      replace = FALSE
    )
    
    fold_id[class_indices] <- rep(
      seq_len(effective_folds),
      length.out = length(class_indices)
    )
  }
  
  fold_id
}


prepare_covariate_matrix <- function(
    metadata,
    covariates,
    training_levels = NULL
) {
  
  if (length(covariates) == 0) {
    
    output <- matrix(
      numeric(0),
      nrow = nrow(metadata),
      ncol = 0
    )
    
    rownames(output) <- metadata$Sample
    
    return(output)
  }
  
  covariate_data <- metadata |>
    dplyr::select(
      Sample,
      dplyr::all_of(
        covariates
      )
    )
  
  rownames(covariate_data) <- covariate_data$Sample
  
  covariate_data <- covariate_data |>
    dplyr::select(
      -Sample
    )
  
  for (column_name in colnames(covariate_data)) {
    
    if (
      is.character(
        covariate_data[[column_name]]
      ) ||
      is.factor(
        covariate_data[[column_name]]
      )
    ) {
      
      if (
        !is.null(training_levels) &&
        column_name %in% names(training_levels)
      ) {
        
        covariate_data[[column_name]] <- factor(
          covariate_data[[column_name]],
          levels = training_levels[[column_name]]
        )
        
      } else {
        
        covariate_data[[column_name]] <- factor(
          covariate_data[[column_name]]
        )
      }
    }
  }
  
  model_matrix <- stats::model.matrix(
    ~ .,
    data = covariate_data
  )
  
  model_matrix <- model_matrix[
    ,
    colnames(model_matrix) != "(Intercept)",
    drop = FALSE
  ]
  
  model_matrix
}


prepare_model_matrix <- function(
    expression,
    metadata,
    genes,
    covariates = character(0),
    training_levels = NULL
) {
  
  genes <- genes[
    genes %in%
      colnames(expression)
  ]
  
  genes <- genes[
    !clean_gene_id(genes) %in%
      clean_gene_id(forbidden_gene_ids)
  ]
  
  assert_no_forbidden_genes(
    genes,
    "prepare_model_matrix"
  )
  
  if (length(genes) < 1) {
    stop(
      "No requested genes were found in the expression matrix."
    )
  }
  
  gene_matrix <- as.matrix(
    expression[
      metadata$Sample,
      genes,
      drop = FALSE
    ]
  )
  
  storage.mode(gene_matrix) <- "numeric"
  
  covariate_matrix <- prepare_covariate_matrix(
    metadata = metadata,
    covariates = covariates,
    training_levels = training_levels
  )
  
  if (ncol(covariate_matrix) > 0) {
    
    common_samples <- intersect(
      rownames(gene_matrix),
      rownames(covariate_matrix)
    )
    
    gene_matrix <- gene_matrix[
      common_samples,
      ,
      drop = FALSE
    ]
    
    covariate_matrix <- covariate_matrix[
      common_samples,
      ,
      drop = FALSE
    ]
    
    model_matrix <- cbind(
      gene_matrix,
      covariate_matrix
    )
    
  } else {
    
    model_matrix <- gene_matrix
  }
  
  for (column_index in seq_len(ncol(model_matrix))) {
    
    current_values <- model_matrix[
      ,
      column_index
    ]
    
    if (any(!is.finite(current_values))) {
      
      replacement_value <- stats::median(
        current_values[
          is.finite(current_values)
        ],
        na.rm = TRUE
      )
      
      if (!is.finite(replacement_value)) {
        replacement_value <- 0
      }
      
      current_values[
        !is.finite(current_values)
      ] <- replacement_value
      
      model_matrix[
        ,
        column_index
      ] <- current_values
    }
  }
  
  model_matrix
}


fit_glmnet_model <- function(
    training_matrix,
    training_sex,
    seed
) {
  
  training_matrix <- as.matrix(
    training_matrix
  )
  
  storage.mode(training_matrix) <- "numeric"
  
  forbidden_in_matrix <- intersect(
    clean_gene_id(
      colnames(training_matrix)
    ),
    clean_gene_id(
      forbidden_gene_ids
    )
  )
  
  if (length(forbidden_in_matrix) > 0) {
    stop(
      "Forbidden gene detected in glmnet training matrix: ",
      paste(
        forbidden_in_matrix,
        collapse = ", "
      )
    )
  }
  
  valid_features <- apply(
    training_matrix,
    2,
    function(x) {
      all(is.finite(x)) &&
        stats::sd(
          x,
          na.rm = TRUE
        ) > 0
    }
  )
  
  training_matrix <- training_matrix[
    ,
    valid_features,
    drop = FALSE
  ]
  
  if (ncol(training_matrix) < 1) {
    return(NULL)
  }
  
  scaled_training <- scale(
    training_matrix
  )
  
  training_center <- attr(
    scaled_training,
    "scaled:center"
  )
  
  training_scale <- attr(
    scaled_training,
    "scaled:scale"
  )
  
  training_scale[
    !is.finite(training_scale) |
      training_scale == 0
  ] <- 1
  
  outcome_numeric <- ifelse(
    training_sex == "Male",
    1,
    0
  )
  
  internal_fold_id <- make_stratified_fold_id(
    outcome = training_sex,
    number_of_folds = inner_folds,
    seed = seed
  )
  
  cv_fit <- tryCatch(
    glmnet::cv.glmnet(
      x = scaled_training,
      y = outcome_numeric,
      family = "binomial",
      alpha = alpha_elastic_net,
      foldid = internal_fold_id,
      type.measure = "deviance",
      standardize = FALSE
    ),
    error = function(error_object) {
      NULL
    }
  )
  
  if (is.null(cv_fit)) {
    return(NULL)
  }
  
  lambda_value <- if (
    lambda_choice == "lambda.1se"
  ) {
    cv_fit$lambda.1se
  } else {
    cv_fit$lambda.min
  }
  
  coefficient_matrix <- as.matrix(
    stats::coef(
      cv_fit,
      s = lambda_value
    )
  )
  
  nonzero_features <- rownames(
    coefficient_matrix
  )[
    coefficient_matrix[, 1] != 0
  ]
  
  nonzero_features <- setdiff(
    nonzero_features,
    "(Intercept)"
  )
  
  assert_no_forbidden_genes(
    nonzero_features,
    "glmnet nonzero features"
  )
  
  list(
    fit = cv_fit,
    lambda = lambda_value,
    features = colnames(scaled_training),
    center = training_center,
    scale = training_scale,
    nonzero_features = nonzero_features
  )
}


predict_glmnet_model <- function(
    fitted_model,
    new_matrix
) {
  
  missing_features <- setdiff(
    fitted_model$features,
    colnames(new_matrix)
  )
  
  if (length(missing_features) > 0) {
    stop(
      "Prediction matrix is missing features: ",
      paste(
        missing_features,
        collapse = ", "
      )
    )
  }
  
  new_matrix <- new_matrix[
    ,
    fitted_model$features,
    drop = FALSE
  ]
  
  scaled_new_matrix <- sweep(
    new_matrix,
    2,
    fitted_model$center,
    "-"
  )
  
  scaled_new_matrix <- sweep(
    scaled_new_matrix,
    2,
    fitted_model$scale,
    "/"
  )
  
  as.numeric(
    stats::predict(
      fitted_model$fit,
      newx = scaled_new_matrix,
      s = fitted_model$lambda,
      type = "response"
    )
  )
}


# ==============================================================================
# F. LOAD INPUT OBJECTS
# ==============================================================================

t2_wgcna_object <- readRDS(
  t2_wgcna_object_file
)

t3_splsda_object <- readRDS(
  t3_splsda_object_file
)

t3_wgcna_object <- readRDS(
  t3_wgcna_object_file
)

required_t2_wgcna_fields <- c(
  "expression_matrix",
  "metadata_scores",
  "module_assignments"
)

missing_t2_wgcna_fields <- setdiff(
  required_t2_wgcna_fields,
  names(t2_wgcna_object)
)

if (length(missing_t2_wgcna_fields) > 0) {
  stop(
    "Official WGCNA object is missing: ",
    paste(
      missing_t2_wgcna_fields,
      collapse = ", "
    )
  )
}

required_t3_splsda_fields <- c(
  "selected_gene_union",
  "score_table"
)

missing_t3_splsda_fields <- setdiff(
  required_t3_splsda_fields,
  names(t3_splsda_object)
)

if (length(missing_t3_splsda_fields) > 0) {
  stop(
    "T3 sPLS-DA object is missing: ",
    paste(
      missing_t3_splsda_fields,
      collapse = ", "
    )
  )
}

required_t3_wgcna_fields <- c(
  "represented_modules",
  "represented_module_genes"
)

missing_t3_wgcna_fields <- setdiff(
  required_t3_wgcna_fields,
  names(t3_wgcna_object)
)

if (length(missing_t3_wgcna_fields) > 0) {
  stop(
    "T3 WGCNA object is missing: ",
    paste(
      missing_t3_wgcna_fields,
      collapse = ", "
    )
  )
}


# ==============================================================================
# G. PREPARE EXPRESSION AND METADATA
# ==============================================================================

expression_known <- as.matrix(
  t2_wgcna_object$expression_matrix
)

storage.mode(expression_known) <- "numeric"

metadata_known <- as.data.frame(
  t2_wgcna_object$metadata_scores,
  check.names = FALSE
)

module_assignments <- as.data.frame(
  t2_wgcna_object$module_assignments,
  check.names = FALSE
)

t3_score_table <- as.data.frame(
  t3_splsda_object$score_table,
  check.names = FALSE
)

required_score_columns <- c(
  "Sample",
  "Component1",
  "Component2"
)

missing_score_columns <- setdiff(
  required_score_columns,
  colnames(t3_score_table)
)

if (length(missing_score_columns) > 0) {
  stop(
    "T3 score table is missing: ",
    paste(
      missing_score_columns,
      collapse = ", "
    )
  )
}

t3_score_table <- t3_score_table |>
  dplyr::transmute(
    Sample = as.character(Sample),
    comp1 = safe_numeric(Component1),
    comp2 = safe_numeric(Component2)
  )

metadata_known <- metadata_known |>
  dplyr::mutate(
    Sample = as.character(Sample),
    Sex = as.character(Sex),
    Site = as.character(Site),
    Maturity = as.character(Maturity),
    TL = safe_numeric(TL),
    Weight = safe_numeric(Weight)
  ) |>
  dplyr::left_join(
    t3_score_table,
    by = "Sample"
  ) |>
  dplyr::filter(
    Sex %in% c(
      "Female",
      "Male"
    ),
    Sample %in% rownames(expression_known),
    is.finite(comp1),
    is.finite(comp2)
  ) |>
  dplyr::arrange(
    match(
      Sample,
      rownames(expression_known)
    )
  )

expression_known <- expression_known[
  metadata_known$Sample,
  ,
  drop = FALSE
]

if (nrow(metadata_known) != 48) {
  stop(
    "Expected 48 known-sex wild individuals, but found ",
    nrow(metadata_known),
    "."
  )
}

if ("ANIMAL_031_TOKEN" %in% metadata_known$Sample) {
  stop(
    "ANIMAL_031_TOKEN is present in the training metadata."
  )
}

if (
  !identical(
    metadata_known$Sample,
    rownames(expression_known)
  )
) {
  stop(
    "Metadata and expression sample order do not match."
  )
}


# ==============================================================================
# H. LOAD ANIMAL_031_TOKEN
# ==============================================================================

has_ANIMAL_031_TOKEN <- FALSE
expression_ANIMAL_031_TOKEN <- NULL

if (file.exists(nb32_file)) {
  
  nb32_genes_x_sample <- utils::read.csv(
    nb32_file,
    row.names = 1,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  
  expression_ANIMAL_031_TOKEN <- t(
    as.matrix(
      nb32_genes_x_sample
    )
  )
  
  storage.mode(expression_ANIMAL_031_TOKEN) <- "numeric"
  
  rownames(expression_ANIMAL_031_TOKEN) <- "ANIMAL_031_TOKEN"
  
  has_ANIMAL_031_TOKEN <- TRUE
}

metadata_ANIMAL_031_TOKEN <- data.frame(
  Sample = "ANIMAL_031_TOKEN",
  Sex = "Undetermined",
  Site = "NB",
  Maturity = "Juvenile",
  TL = 54.5,
  Weight = 0.34,
  comp1 = NA_real_,
  comp2 = NA_real_,
  stringsAsFactors = FALSE
)


# ==============================================================================
# I. EXTRACT T3 sPLS-DA GENES
# ==============================================================================

splsda_genes <- unique(
  as.character(
    t3_splsda_object$selected_gene_union
  )
)

splsda_genes <- splsda_genes[
  !is.na(splsda_genes) &
    splsda_genes != ""
]

splsda_genes <- splsda_genes[
  !clean_gene_id(splsda_genes) %in%
    clean_gene_id(forbidden_gene_ids)
]

assert_no_forbidden_genes(
  splsda_genes,
  "T3 sPLS-DA genes"
)

if (length(splsda_genes) == 0) {
  stop(
    "No T3 sPLS-DA genes were recovered."
  )
}


# ==============================================================================
# J. EXTRACT GENES FROM T3 REPRESENTED WGCNA MODULES
# ==============================================================================

represented_modules <- as.data.frame(
  t3_wgcna_object$represented_modules,
  check.names = FALSE
)

represented_module_genes <- as.data.frame(
  t3_wgcna_object$represented_module_genes,
  check.names = FALSE
)

if (!"Gene" %in% colnames(represented_module_genes)) {
  stop(
    "T3 represented_module_genes does not contain Gene."
  )
}

wgcna_candidate_genes <- unique(
  as.character(
    represented_module_genes$Gene
  )
)

wgcna_candidate_genes <- wgcna_candidate_genes[
  !is.na(wgcna_candidate_genes) &
    wgcna_candidate_genes != ""
]

wgcna_candidate_genes <- wgcna_candidate_genes[
  !clean_gene_id(wgcna_candidate_genes) %in%
    clean_gene_id(forbidden_gene_ids)
]

assert_no_forbidden_genes(
  wgcna_candidate_genes,
  "T3 WGCNA represented-module genes"
)


# ==============================================================================
# K. EXTRACT UNWANTED PATHWAY GENES
# ==============================================================================

unwanted_core_genes <- character(0)

if (file.exists(t3_ssgsea_object_file)) {
  
  t3_ssgsea_object <- readRDS(
    t3_ssgsea_object_file
  )
  
  gene_sets_object <- NULL
  gene_set_metadata_object <- NULL
  
  if ("gene_sets" %in% names(t3_ssgsea_object)) {
    gene_sets_object <- t3_ssgsea_object$gene_sets
  }
  
  if ("gene_set_metadata" %in% names(t3_ssgsea_object)) {
    gene_set_metadata_object <- t3_ssgsea_object$gene_set_metadata
  }
  
  if (
    !is.null(gene_sets_object) &&
    !is.null(gene_set_metadata_object)
  ) {
    
    gene_set_metadata_object <- as.data.frame(
      gene_set_metadata_object,
      check.names = FALSE
    )
    
    if (
      all(
        c(
          "GeneSetName",
          "gs_name"
        ) %in%
        colnames(gene_set_metadata_object)
      )
    ) {
      
      if (!"gs_description" %in% colnames(gene_set_metadata_object)) {
        gene_set_metadata_object$gs_description <- ""
      }
      
      keyword_pattern <- paste(
        unwanted_core_keywords,
        collapse = "|"
      )
      
      unwanted_set_names <- gene_set_metadata_object |>
        dplyr::mutate(
          Searchable = tolower(
            paste(
              GeneSetName,
              gs_name,
              gs_description
            )
          )
        ) |>
        dplyr::filter(
          stringr::str_detect(
            Searchable,
            keyword_pattern
          )
        ) |>
        dplyr::pull(
          GeneSetName
        ) |>
        unique()
      
      unwanted_set_names <- intersect(
        unwanted_set_names,
        names(gene_sets_object)
      )
      
      unwanted_core_genes <- unique(
        unlist(
          gene_sets_object[
            unwanted_set_names
          ]
        )
      )
    }
  }
}


# ==============================================================================
# L. BUILD T3 CANDIDATE GENE UNIVERSE
# ==============================================================================

expression_gene_names <- colnames(
  expression_known
)

expression_gene_key <- data.frame(
  Gene = expression_gene_names,
  CleanGene = clean_gene_id(
    expression_gene_names
  ),
  stringsAsFactors = FALSE
) |>
  dplyr::distinct(
    CleanGene,
    .keep_all = TRUE
  )

splsda_clean <- clean_gene_id(
  splsda_genes
)

wgcna_clean <- clean_gene_id(
  wgcna_candidate_genes
)

unwanted_clean <- clean_gene_id(
  unwanted_core_genes
)

forbidden_clean <- clean_gene_id(
  forbidden_gene_ids
)

candidate_clean <- unique(
  c(
    splsda_clean,
    wgcna_clean
  )
)

candidate_clean <- setdiff(
  candidate_clean,
  forbidden_clean
)

candidate_gene_map <- expression_gene_key |>
  dplyr::filter(
    CleanGene %in%
      candidate_clean,
    !CleanGene %in%
      forbidden_clean
  )

if (remove_LOC_genes) {
  
  candidate_gene_map <- candidate_gene_map |>
    dplyr::filter(
      !grepl(
        "^LOC",
        Gene
      )
    )
}

candidate_universe <- unique(
  candidate_gene_map$Gene
)

candidate_universe <- candidate_universe[
  !clean_gene_id(candidate_universe) %in%
    forbidden_clean
]

assert_no_forbidden_genes(
  candidate_universe,
  "candidate universe"
)

if (length(candidate_universe) < minimum_candidate_genes) {
  stop(
    "Candidate universe contains only ",
    length(candidate_universe),
    " genes."
  )
}

splsda_top10_clean <- head(
  splsda_clean,
  10
)

splsda_top25_clean <- head(
  splsda_clean,
  25
)

candidate_source_table <- candidate_gene_map |>
  dplyr::mutate(
    In_sPLSDA_all =
      CleanGene %in%
      splsda_clean,
    In_sPLSDA_top25 =
      CleanGene %in%
      splsda_top25_clean,
    In_sPLSDA_top10 =
      CleanGene %in%
      splsda_top10_clean,
    In_WGCNA_represented_modules =
      CleanGene %in%
      wgcna_clean,
    In_unwanted_core_pathways =
      CleanGene %in%
      unwanted_clean,
    Is_ZP1 =
      CleanGene %in%
      clean_gene_id("ZP1")
  ) |>
  dplyr::left_join(
    module_assignments |>
      dplyr::transmute(
        Gene = as.character(Gene),
        Module = as.character(Module),
        ModuleColor = as.character(ModuleColor)
      ) |>
      dplyr::distinct(
        Gene,
        .keep_all = TRUE
      ),
    by = "Gene"
  )

if (any(candidate_source_table$Is_ZP1)) {
  stop(
    "ZP1 was detected in candidate_source_table."
  )
}

candidate_diagnostics <- data.frame(
  Metric = c(
    "Known-sex samples",
    "Expression genes",
    "T3 sPLSDA genes without ZP1",
    "T3 sPLSDA overlap",
    "T3 represented WGCNA module genes",
    "T3 WGCNA overlap",
    "Candidate universe without ZP1",
    "Unwanted genes available",
    "ZP1 present in candidate universe"
  ),
  Value = c(
    nrow(metadata_known),
    ncol(expression_known),
    length(splsda_genes),
    sum(
      candidate_source_table$In_sPLSDA_all
    ),
    length(wgcna_candidate_genes),
    sum(
      candidate_source_table$In_WGCNA_represented_modules
    ),
    length(candidate_universe),
    length(unwanted_core_genes),
    "No"
  ),
  stringsAsFactors = FALSE
)

utils::write.csv(
  candidate_source_table,
  file.path(
    candidate_dir,
    "T3_candidate_gene_source_table_without_ZP1.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  candidate_diagnostics,
  file.path(
    candidate_dir,
    "T3_candidate_universe_diagnostics_without_ZP1.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  data.frame(
    Gene = candidate_universe,
    stringsAsFactors = FALSE
  ),
  file.path(
    candidate_dir,
    "T3_candidate_universe_without_ZP1.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  metadata_known,
  file.path(
    input_dir,
    "T3_metadata_known48_for_nested_ML_without_ZP1.csv"
  ),
  row.names = FALSE
)


# ==============================================================================
# M. TRAINING-FOLD GENE METRICS
# ==============================================================================

compute_training_fold_gene_metrics <- function(
    genes,
    training_expression,
    training_metadata
) {
  
  genes <- genes[
    genes %in%
      colnames(training_expression)
  ]
  
  genes <- genes[
    !clean_gene_id(genes) %in%
      clean_gene_id(forbidden_gene_ids)
  ]
  
  assert_no_forbidden_genes(
    genes,
    "fold metric input"
  )
  
  result_list <- vector(
    "list",
    length(genes)
  )
  
  for (gene_index in seq_along(genes)) {
    
    gene_name <- genes[gene_index]
    
    expression_values <- safe_numeric(
      training_expression[
        training_metadata$Sample,
        gene_name
      ]
    )
    
    if (
      all(!is.finite(expression_values)) ||
      stats::sd(
        expression_values,
        na.rm = TRUE
      ) == 0
    ) {
      next
    }
    
    temporary_data <- training_metadata |>
      dplyr::mutate(
        Expression = expression_values,
        Sex = factor(
          Sex,
          levels = c(
            "Female",
            "Male"
          )
        ),
        Site = factor(Site)
      )
    
    auc_value <- safe_gene_auc(
      truth = temporary_data$Sex,
      expression = temporary_data$Expression
    )
    
    wilcox_p <- tryCatch(
      stats::wilcox.test(
        Expression ~ Sex,
        data = temporary_data
      )$p.value,
      error = function(error_object) {
        NA_real_
      }
    )
    
    site_p <- safe_anova_term_p(
      formula = Expression ~ Site,
      data = temporary_data,
      term = "Site"
    )
    
    sex_after_site_p <- safe_anova_term_p(
      formula = Expression ~ Site + Sex,
      data = temporary_data,
      term = "Sex"
    )
    
    comp1_correlation <- if (
      sum(
        is.finite(
          temporary_data$comp1
        )
      ) >= 5
    ) {
      
      suppressWarnings(
        stats::cor(
          temporary_data$Expression,
          temporary_data$comp1,
          method = "spearman",
          use = "pairwise.complete.obs"
        )
      )
      
    } else {
      
      NA_real_
    }
    
    result_list[[gene_index]] <- data.frame(
      Gene = gene_name,
      MeanFemale = mean(
        temporary_data$Expression[
          temporary_data$Sex == "Female"
        ],
        na.rm = TRUE
      ),
      MeanMale = mean(
        temporary_data$Expression[
          temporary_data$Sex == "Male"
        ],
        na.rm = TRUE
      ),
      AUC = auc_value,
      AbsAUCMinusHalf = abs(
        auc_value -
          0.5
      ),
      WilcoxP = wilcox_p,
      SiteP = site_p,
      SexAfterSiteP = sex_after_site_p,
      Comp1Spearman = comp1_correlation,
      AbsComp1Spearman = abs(
        comp1_correlation
      ),
      stringsAsFactors = FALSE
    )
  }
  
  fold_metrics <- dplyr::bind_rows(
    result_list
  ) |>
    dplyr::left_join(
      candidate_source_table,
      by = "Gene"
    ) |>
    dplyr::mutate(
      StrongSiteAssociation =
        !is.na(SiteP) &
        SiteP <
        site_p_exclusion_threshold,
      CleanCore =
        !(
          exclude_unwanted_core_genes &
            In_unwanted_core_pathways
        ) &
        !(
          exclude_strong_site_genes &
            StrongSiteAssociation
        ) &
        !Is_ZP1,
      RankScore =
        (
          AbsAUCMinusHalf *
            4
        ) +
        (
          AbsComp1Spearman *
            2
        ) +
        (
          -log10(
            pmax(
              SexAfterSiteP,
              1e-300
            )
          ) *
            0.25
        ) +
        ifelse(
          In_sPLSDA_top10,
          1,
          0
        ) +
        ifelse(
          In_sPLSDA_top25,
          0.6,
          0
        ) +
        ifelse(
          In_sPLSDA_all,
          0.4,
          0
        ) -
        ifelse(
          StrongSiteAssociation,
          1.5,
          0
        )
    ) |>
    dplyr::filter(
      CleanCore,
      is.finite(RankScore),
      !clean_gene_id(Gene) %in%
        clean_gene_id(forbidden_gene_ids)
    ) |>
    dplyr::arrange(
      dplyr::desc(
        RankScore
      )
    )
  
  assert_no_forbidden_genes(
    fold_metrics$Gene,
    "fold metrics output"
  )
  
  fold_metrics
}


# ==============================================================================
# N. NESTED LOOCV
# ==============================================================================

run_nested_loocv <- function(
    model_name,
    covariates,
    training_subset
) {
  
  message(
    "Running nested LOOCV: ",
    model_name
  )
  
  model_output_dir <- file.path(
    nested_dir,
    model_name
  )
  
  dir.create(
    model_output_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  subset_metadata <- metadata_known
  
  if (training_subset == "adult") {
    
    subset_metadata <- subset_metadata |>
      dplyr::filter(
        tolower(Maturity) == "adult"
      )
  }
  
  if (training_subset == "no_juvenile") {
    
    subset_metadata <- subset_metadata |>
      dplyr::filter(
        tolower(Maturity) != "juvenile"
      )
  }
  
  if (
    nrow(subset_metadata) < 8 ||
    length(
      unique(
        subset_metadata$Sex
      )
    ) < 2
  ) {
    
    warning(
      "Skipping ",
      model_name,
      ": insufficient samples or only one sex."
    )
    
    return(NULL)
  }
  
  samples <- subset_metadata$Sample
  
  prediction_list <- vector(
    "list",
    length(samples)
  )
  
  selected_feature_list <- vector(
    "list",
    length(samples)
  )
  
  fold_metric_list <- vector(
    "list",
    length(samples)
  )
  
  progress_bar <- utils::txtProgressBar(
    min = 0,
    max = length(samples),
    style = 3
  )
  
  for (sample_index in seq_along(samples)) {
    
    test_sample <- samples[sample_index]
    
    training_samples <- setdiff(
      samples,
      test_sample
    )
    
    training_metadata <- subset_metadata |>
      dplyr::filter(
        Sample %in%
          training_samples
      )
    
    testing_metadata <- subset_metadata |>
      dplyr::filter(
        Sample ==
          test_sample
      )
    
    if (
      length(
        unique(
          training_metadata$Sex
        )
      ) < 2
    ) {
      
      prediction_list[[sample_index]] <- data.frame(
        Model = model_name,
        Sample = test_sample,
        Sex = testing_metadata$Sex,
        Site = testing_metadata$Site,
        Maturity = testing_metadata$Maturity,
        TL = testing_metadata$TL,
        Weight = testing_metadata$Weight,
        comp1 = testing_metadata$comp1,
        comp2 = testing_metadata$comp2,
        P_Male_NestedLOOCV = NA_real_,
        PredictedSex_0.5 = NA_character_,
        PredictedClass_3level = NA_character_,
        Correct_0.5 = NA,
        NTraining = nrow(training_metadata),
        NPreselectedGenes = NA_integer_,
        NNonzeroFeatures = NA_integer_,
        Note = "Training set contains one sex",
        stringsAsFactors = FALSE
      )
      
      utils::setTxtProgressBar(
        progress_bar,
        sample_index
      )
      
      next
    }
    
    if (length(covariates) > 0) {
      
      training_complete <- stats::complete.cases(
        training_metadata[
          ,
          covariates,
          drop = FALSE
        ]
      )
      
      testing_complete <- stats::complete.cases(
        testing_metadata[
          ,
          covariates,
          drop = FALSE
        ]
      )
      
      training_metadata <- training_metadata[
        training_complete,
        ,
        drop = FALSE
      ]
      
      if (!all(testing_complete)) {
        
        prediction_list[[sample_index]] <- data.frame(
          Model = model_name,
          Sample = test_sample,
          Sex = testing_metadata$Sex,
          Site = testing_metadata$Site,
          Maturity = testing_metadata$Maturity,
          TL = testing_metadata$TL,
          Weight = testing_metadata$Weight,
          comp1 = testing_metadata$comp1,
          comp2 = testing_metadata$comp2,
          P_Male_NestedLOOCV = NA_real_,
          PredictedSex_0.5 = NA_character_,
          PredictedClass_3level = NA_character_,
          Correct_0.5 = NA,
          NTraining = nrow(training_metadata),
          NPreselectedGenes = NA_integer_,
          NNonzeroFeatures = NA_integer_,
          Note = "Missing test covariate",
          stringsAsFactors = FALSE
        )
        
        utils::setTxtProgressBar(
          progress_bar,
          sample_index
        )
        
        next
      }
    }
    
    training_expression <- expression_known[
      training_metadata$Sample,
      ,
      drop = FALSE
    ]
    
    fold_gene_metrics <- compute_training_fold_gene_metrics(
      genes = candidate_universe,
      training_expression = training_expression,
      training_metadata = training_metadata
    )
    
    fold_metric_list[[sample_index]] <- fold_gene_metrics |>
      dplyr::mutate(
        Model = model_name,
        SampleLeftOut = test_sample
      )
    
    if (nrow(fold_gene_metrics) < 2) {
      
      prediction_list[[sample_index]] <- data.frame(
        Model = model_name,
        Sample = test_sample,
        Sex = testing_metadata$Sex,
        Site = testing_metadata$Site,
        Maturity = testing_metadata$Maturity,
        TL = testing_metadata$TL,
        Weight = testing_metadata$Weight,
        comp1 = testing_metadata$comp1,
        comp2 = testing_metadata$comp2,
        P_Male_NestedLOOCV = NA_real_,
        PredictedSex_0.5 = NA_character_,
        PredictedClass_3level = NA_character_,
        Correct_0.5 = NA,
        NTraining = nrow(training_metadata),
        NPreselectedGenes = nrow(fold_gene_metrics),
        NNonzeroFeatures = NA_integer_,
        Note = "Too few clean genes",
        stringsAsFactors = FALSE
      )
      
      utils::setTxtProgressBar(
        progress_bar,
        sample_index
      )
      
      next
    }
    
    selected_genes <- fold_gene_metrics |>
      dplyr::slice_head(
        n = min(
          preselect_n_genes,
          nrow(fold_gene_metrics)
        )
      ) |>
      dplyr::pull(
        Gene
      )
    
    selected_genes <- selected_genes[
      !clean_gene_id(selected_genes) %in%
        clean_gene_id(forbidden_gene_ids)
    ]
    
    assert_no_forbidden_genes(
      selected_genes,
      paste0(
        model_name,
        " fold ",
        sample_index,
        " preselected genes"
      )
    )
    
    training_levels <- list()
    
    for (covariate_name in covariates) {
      
      if (
        is.character(
          training_metadata[[covariate_name]]
        ) ||
        is.factor(
          training_metadata[[covariate_name]]
        )
      ) {
        
        training_levels[[covariate_name]] <- unique(
          as.character(
            training_metadata[[covariate_name]]
          )
        )
      }
    }
    
    training_matrix <- prepare_model_matrix(
      expression = expression_known,
      metadata = training_metadata,
      genes = selected_genes,
      covariates = covariates,
      training_levels = training_levels
    )
    
    testing_matrix <- prepare_model_matrix(
      expression = expression_known,
      metadata = testing_metadata,
      genes = selected_genes,
      covariates = covariates,
      training_levels = training_levels
    )
    
    common_features <- intersect(
      colnames(training_matrix),
      colnames(testing_matrix)
    )
    
    training_matrix <- training_matrix[
      ,
      common_features,
      drop = FALSE
    ]
    
    testing_matrix <- testing_matrix[
      ,
      common_features,
      drop = FALSE
    ]
    
    fitted_model <- fit_glmnet_model(
      training_matrix = training_matrix,
      training_sex = training_metadata$Sex,
      seed = 20260727 +
        sample_index +
        match(
          model_name,
          names(model_definitions)
        ) *
        1000
    )
    
    if (is.null(fitted_model)) {
      
      probability_male <- NA_real_
      nonzero_features <- character(0)
      model_note <- "glmnet failed"
      
    } else {
      
      probability_male <- predict_glmnet_model(
        fitted_model = fitted_model,
        new_matrix = testing_matrix
      )
      
      nonzero_features <- fitted_model$nonzero_features
      model_note <- "OK"
    }
    
    assert_no_forbidden_genes(
      nonzero_features,
      paste0(
        model_name,
        " fold ",
        sample_index,
        " nonzero features"
      )
    )
    
    predicted_sex <- make_binary_prediction(
      probability_male
    )
    
    prediction_list[[sample_index]] <- data.frame(
      Model = model_name,
      Sample = test_sample,
      Sex = testing_metadata$Sex,
      Site = testing_metadata$Site,
      Maturity = testing_metadata$Maturity,
      TL = testing_metadata$TL,
      Weight = testing_metadata$Weight,
      comp1 = testing_metadata$comp1,
      comp2 = testing_metadata$comp2,
      P_Male_NestedLOOCV = probability_male,
      PredictedSex_0.5 = predicted_sex,
      PredictedClass_3level =
        assign_probability_class(
          probability_male
        ),
      Correct_0.5 =
        predicted_sex ==
        testing_metadata$Sex,
      NTraining = nrow(training_metadata),
      NPreselectedGenes = length(selected_genes),
      NNonzeroFeatures = length(nonzero_features),
      Note = model_note,
      stringsAsFactors = FALSE
    )
    
    if (length(nonzero_features) > 0) {
      
      selected_feature_list[[sample_index]] <- data.frame(
        Model = model_name,
        SampleLeftOut = test_sample,
        Feature = nonzero_features,
        stringsAsFactors = FALSE
      )
      
    } else {
      
      selected_feature_list[[sample_index]] <- data.frame(
        Model = character(0),
        SampleLeftOut = character(0),
        Feature = character(0),
        stringsAsFactors = FALSE
      )
    }
    
    utils::setTxtProgressBar(
      progress_bar,
      sample_index
    )
  }
  
  close(progress_bar)
  
  predictions <- dplyr::bind_rows(
    prediction_list
  )
  
  selected_features <- dplyr::bind_rows(
    selected_feature_list
  )
  
  all_fold_gene_metrics <- dplyr::bind_rows(
    fold_metric_list
  )
  
  if (nrow(selected_features) > 0) {
    assert_no_forbidden_genes(
      selected_features$Feature,
      paste0(
        model_name,
        " selected features"
      )
    )
  }
  
  if (nrow(all_fold_gene_metrics) > 0) {
    assert_no_forbidden_genes(
      all_fold_gene_metrics$Gene,
      paste0(
        model_name,
        " fold metrics"
      )
    )
  }
  
  feature_frequency <- selected_features |>
    dplyr::count(
      Model,
      Feature,
      name = "NestedLOOCV_nonzero_frequency"
    ) |>
    dplyr::arrange(
      dplyr::desc(
        NestedLOOCV_nonzero_frequency
      )
    )
  
  performance_overall <- calculate_performance(
    data = predictions,
    probability_column = "P_Male_NestedLOOCV",
    truth_column = "Sex",
    model_name = model_name
  )
  
  performance_by_maturity <- predictions |>
    dplyr::group_by(
      Maturity
    ) |>
    dplyr::group_modify(
      ~ calculate_performance(
        data = .x,
        probability_column = "P_Male_NestedLOOCV",
        truth_column = "Sex",
        model_name = paste0(
          model_name,
          "_",
          .y$Maturity
        )
      )
    ) |>
    dplyr::ungroup()
  
  performance_by_site <- predictions |>
    dplyr::group_by(
      Site
    ) |>
    dplyr::group_modify(
      ~ calculate_performance(
        data = .x,
        probability_column = "P_Male_NestedLOOCV",
        truth_column = "Sex",
        model_name = paste0(
          model_name,
          "_",
          .y$Site
        )
      )
    ) |>
    dplyr::ungroup()
  
  utils::write.csv(
    predictions,
    file.path(
      model_output_dir,
      paste0(
        model_name,
        "_nested_LOOCV_predictions.csv"
      )
    ),
    row.names = FALSE
  )
  
  utils::write.csv(
    feature_frequency,
    file.path(
      model_output_dir,
      paste0(
        model_name,
        "_nested_feature_frequency.csv"
      )
    ),
    row.names = FALSE
  )
  
  utils::write.csv(
    all_fold_gene_metrics,
    file.path(
      model_output_dir,
      paste0(
        model_name,
        "_all_training_fold_gene_metrics.csv"
      )
    ),
    row.names = FALSE
  )
  
  utils::write.csv(
    performance_overall,
    file.path(
      model_output_dir,
      paste0(
        model_name,
        "_performance_overall.csv"
      )
    ),
    row.names = FALSE
  )
  
  utils::write.csv(
    performance_by_maturity,
    file.path(
      model_output_dir,
      paste0(
        model_name,
        "_performance_by_maturity.csv"
      )
    ),
    row.names = FALSE
  )
  
  utils::write.csv(
    performance_by_site,
    file.path(
      model_output_dir,
      paste0(
        model_name,
        "_performance_by_site.csv"
      )
    ),
    row.names = FALSE
  )
  
  list(
    model_name = model_name,
    covariates = covariates,
    training_subset = training_subset,
    predictions = predictions,
    feature_frequency = feature_frequency,
    all_fold_gene_metrics = all_fold_gene_metrics,
    performance_overall = performance_overall,
    performance_by_maturity = performance_by_maturity,
    performance_by_site = performance_by_site
  )
}


# ==============================================================================
# O. RUN NESTED MODELS
# ==============================================================================

nested_results <- list()

for (model_name in names(model_definitions)) {
  
  current_definition <- model_definitions[[model_name]]
  
  nested_results[[model_name]] <- run_nested_loocv(
    model_name = model_name,
    covariates = current_definition$covariates,
    training_subset = current_definition$training_subset
  )
}

nested_results <- nested_results[
  !vapply(
    nested_results,
    is.null,
    logical(1)
  )
]


# ==============================================================================
# P. FIT FINAL FULL-DATA MODELS
# ==============================================================================

fit_final_model <- function(
    model_name,
    covariates,
    training_subset
) {
  
  message(
    "Fitting final exploratory model: ",
    model_name
  )
  
  model_output_dir <- file.path(
    final_model_dir,
    model_name
  )
  
  dir.create(
    model_output_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  final_metadata <- metadata_known
  
  if (training_subset == "adult") {
    
    final_metadata <- final_metadata |>
      dplyr::filter(
        tolower(Maturity) == "adult"
      )
  }
  
  if (training_subset == "no_juvenile") {
    
    final_metadata <- final_metadata |>
      dplyr::filter(
        tolower(Maturity) != "juvenile"
      )
  }
  
  if (length(covariates) > 0) {
    
    complete_rows <- stats::complete.cases(
      final_metadata[
        ,
        covariates,
        drop = FALSE
      ]
    )
    
    final_metadata <- final_metadata[
      complete_rows,
      ,
      drop = FALSE
    ]
  }
  
  final_gene_metrics <- compute_training_fold_gene_metrics(
    genes = candidate_universe,
    training_expression = expression_known[
      final_metadata$Sample,
      ,
      drop = FALSE
    ],
    training_metadata = final_metadata
  )
  
  final_selected_genes <- final_gene_metrics |>
    dplyr::slice_head(
      n = min(
        preselect_n_genes,
        nrow(final_gene_metrics)
      )
    ) |>
    dplyr::pull(
      Gene
    )
  
  final_selected_genes <- final_selected_genes[
    !clean_gene_id(final_selected_genes) %in%
      clean_gene_id(forbidden_gene_ids)
  ]
  
  assert_no_forbidden_genes(
    final_selected_genes,
    paste0(
      model_name,
      " final preselected genes"
    )
  )
  
  training_levels <- list()
  
  for (covariate_name in covariates) {
    
    if (
      is.character(
        final_metadata[[covariate_name]]
      ) ||
      is.factor(
        final_metadata[[covariate_name]]
      )
    ) {
      
      training_levels[[covariate_name]] <- unique(
        as.character(
          final_metadata[[covariate_name]]
        )
      )
    }
  }
  
  final_matrix <- prepare_model_matrix(
    expression = expression_known,
    metadata = final_metadata,
    genes = final_selected_genes,
    covariates = covariates,
    training_levels = training_levels
  )
  
  fitted_model <- fit_glmnet_model(
    training_matrix = final_matrix,
    training_sex = final_metadata$Sex,
    seed = 20260727 +
      90000 +
      match(
        model_name,
        names(model_definitions)
      )
  )
  
  if (is.null(fitted_model)) {
    stop(
      "Final model failed: ",
      model_name
    )
  }
  
  final_probabilities <- predict_glmnet_model(
    fitted_model = fitted_model,
    new_matrix = final_matrix
  )
  
  final_known_predictions <- final_metadata |>
    dplyr::mutate(
      Model = model_name,
      P_Male_final_model = final_probabilities,
      PredictedSex_0.5 =
        make_binary_prediction(
          P_Male_final_model
        ),
      PredictedClass_3level =
        assign_probability_class(
          P_Male_final_model
        ),
      Correct_0.5 =
        PredictedSex_0.5 ==
        Sex
    )
  
  coefficient_matrix <- as.matrix(
    stats::coef(
      fitted_model$fit,
      s = fitted_model$lambda
    )
  )
  
  coefficient_table <- data.frame(
    Feature = rownames(
      coefficient_matrix
    ),
    Coefficient = as.numeric(
      coefficient_matrix[, 1]
    ),
    stringsAsFactors = FALSE
  ) |>
    dplyr::filter(
      Feature != "(Intercept)",
      Coefficient != 0
    ) |>
    dplyr::mutate(
      Direction = dplyr::case_when(
        Coefficient > 0 ~
          "Male-associated",
        Coefficient < 0 ~
          "Female-associated",
        TRUE ~
          "Zero"
      ),
      AbsCoefficient = abs(
        Coefficient
      )
    ) |>
    dplyr::arrange(
      dplyr::desc(
        AbsCoefficient
      )
    )
  
  assert_no_forbidden_genes(
    coefficient_table$Feature,
    paste0(
      model_name,
      " final coefficients"
    )
  )
  
  panel_genes <- coefficient_table |>
    dplyr::filter(
      Feature %in%
        colnames(expression_known)
    ) |>
    dplyr::pull(
      Feature
    )
  
  assert_no_forbidden_genes(
    panel_genes,
    paste0(
      model_name,
      " final panel"
    )
  )
  
  utils::write.csv(
    final_gene_metrics,
    file.path(
      model_output_dir,
      paste0(
        model_name,
        "_final_training_gene_metrics.csv"
      )
    ),
    row.names = FALSE
  )
  
  utils::write.csv(
    data.frame(
      Gene = final_selected_genes,
      stringsAsFactors = FALSE
    ),
    file.path(
      model_output_dir,
      paste0(
        model_name,
        "_final_preselected_genes.csv"
      )
    ),
    row.names = FALSE
  )
  
  utils::write.csv(
    coefficient_table,
    file.path(
      model_output_dir,
      paste0(
        model_name,
        "_final_model_coefficients.csv"
      )
    ),
    row.names = FALSE
  )
  
  utils::write.csv(
    final_known_predictions,
    file.path(
      model_output_dir,
      paste0(
        model_name,
        "_final_known_predictions.csv"
      )
    ),
    row.names = FALSE
  )
  
  saveRDS(
    fitted_model,
    file.path(
      model_output_dir,
      paste0(
        model_name,
        "_final_model.rds"
      )
    )
  )
  
  nb32_projection <- data.frame()
  
  if (has_ANIMAL_031_TOKEN) {
    
    can_project <- all(
      final_selected_genes %in%
        colnames(expression_ANIMAL_031_TOKEN)
    )
    
    if (length(covariates) > 0) {
      
      for (covariate_name in covariates) {
        
        if (
          covariate_name %in%
          names(training_levels)
        ) {
          
          can_project <- can_project &&
            as.character(
              metadata_ANIMAL_031_TOKEN[[covariate_name]]
            ) %in%
            training_levels[[covariate_name]]
        }
      }
    }
    
    if (can_project) {
      
      nb32_matrix <- prepare_model_matrix(
        expression = expression_ANIMAL_031_TOKEN,
        metadata = metadata_ANIMAL_031_TOKEN,
        genes = final_selected_genes,
        covariates = covariates,
        training_levels = training_levels
      )
      
      if (
        all(
          fitted_model$features %in%
          colnames(nb32_matrix)
        )
      ) {
        
        nb32_probability <- predict_glmnet_model(
          fitted_model = fitted_model,
          new_matrix = nb32_matrix
        )
        
        nb32_projection <- metadata_ANIMAL_031_TOKEN |>
          dplyr::mutate(
            Model = model_name,
            P_Male_final_model =
              nb32_probability,
            PredictedSex_0.5 =
              make_binary_prediction(
                P_Male_final_model
              ),
            PredictedClass_3level =
              assign_probability_class(
                P_Male_final_model
              ),
            ProjectionNote =
              paste0(
                "Post hoc projection only; ",
                "not a validated diagnostic classification"
              )
          )
        
      } else {
        
        nb32_projection <- metadata_ANIMAL_031_TOKEN |>
          dplyr::mutate(
            Model = model_name,
            P_Male_final_model =
              NA_real_,
            PredictedSex_0.5 =
              NA_character_,
            PredictedClass_3level =
              NA_character_,
            ProjectionNote =
              "Required model features unavailable"
          )
      }
      
    } else {
      
      nb32_projection <- metadata_ANIMAL_031_TOKEN |>
        dplyr::mutate(
          Model = model_name,
          P_Male_final_model =
            NA_real_,
          PredictedSex_0.5 =
            NA_character_,
          PredictedClass_3level =
            NA_character_,
          ProjectionNote =
            paste0(
              "Projection not possible because genes or ",
              "covariate levels are unavailable"
            )
        )
    }
    
    utils::write.csv(
      nb32_projection,
      file.path(
        nb32_dir,
        paste0(
          model_name,
          "_ANIMAL_031_TOKEN_projection_without_ZP1.csv"
        )
      ),
      row.names = FALSE
    )
  }
  
  list(
    model_name = model_name,
    covariates = covariates,
    training_subset = training_subset,
    final_metadata = final_metadata,
    final_gene_metrics = final_gene_metrics,
    final_selected_genes = final_selected_genes,
    final_model = fitted_model,
    coefficients = coefficient_table,
    panel_genes = panel_genes,
    known_predictions = final_known_predictions,
    ANIMAL_031_TOKEN_projection = nb32_projection
  )
}


final_models <- list()

for (model_name in names(model_definitions)) {
  
  if (!model_name %in% names(nested_results)) {
    next
  }
  
  current_definition <- model_definitions[[model_name]]
  
  final_models[[model_name]] <- fit_final_model(
    model_name = model_name,
    covariates = current_definition$covariates,
    training_subset = current_definition$training_subset
  )
}


# ==============================================================================
# Q. COMBINE T3 SUMMARIES
# ==============================================================================

nested_performance_overall <- purrr::map_dfr(
  nested_results,
  "performance_overall"
)

nested_performance_by_maturity <- purrr::map_dfr(
  nested_results,
  "performance_by_maturity"
)

nested_performance_by_site <- purrr::map_dfr(
  nested_results,
  "performance_by_site"
)

nested_predictions_all <- purrr::map_dfr(
  nested_results,
  "predictions"
)

nested_feature_frequency_all <- purrr::map_dfr(
  nested_results,
  "feature_frequency"
)

final_coefficients_all <- purrr::map_dfr(
  final_models,
  function(current_model) {
    
    current_model$coefficients |>
      dplyr::mutate(
        Model =
          current_model$model_name
      )
  }
)

final_known_predictions_all <- purrr::map_dfr(
  final_models,
  "known_predictions"
)

ANIMAL_031_TOKEN_projection_all <- purrr::map_dfr(
  final_models,
  "ANIMAL_031_TOKEN_projection"
)

assert_no_forbidden_genes(
  nested_feature_frequency_all$Feature,
  "combined nested feature frequencies"
)

assert_no_forbidden_genes(
  final_coefficients_all$Feature,
  "combined final coefficients"
)

utils::write.csv(
  nested_performance_overall,
  file.path(
    performance_dir,
    "T3_nested_model_performance_overall_without_ZP1.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  nested_performance_by_maturity,
  file.path(
    performance_dir,
    "T3_nested_model_performance_by_maturity_without_ZP1.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  nested_performance_by_site,
  file.path(
    performance_dir,
    "T3_nested_model_performance_by_site_without_ZP1.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  nested_predictions_all,
  file.path(
    summary_dir,
    "T3_nested_LOOCV_predictions_all_models_without_ZP1.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  nested_feature_frequency_all,
  file.path(
    feature_stability_dir,
    "T3_nested_LOOCV_feature_frequency_all_models_without_ZP1.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  final_coefficients_all,
  file.path(
    summary_dir,
    "T3_final_model_coefficients_all_models_without_ZP1.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  final_known_predictions_all,
  file.path(
    summary_dir,
    "T3_final_known_predictions_all_models_without_ZP1.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  ANIMAL_031_TOKEN_projection_all,
  file.path(
    nb32_dir,
    "T3_ANIMAL_031_TOKEN_projection_all_final_models_without_ZP1.csv"
  ),
  row.names = FALSE
)


# ==============================================================================
# R. FEATURE STABILITY SUMMARY
# ==============================================================================

feature_stability_summary <- nested_feature_frequency_all |>
  dplyr::group_by(
    Feature
  ) |>
  dplyr::summarise(
    ModelsSelected = dplyr::n_distinct(Model),
    TotalNonzeroFrequency = sum(
      NestedLOOCV_nonzero_frequency,
      na.rm = TRUE
    ),
    MeanNonzeroFrequency = mean(
      NestedLOOCV_nonzero_frequency,
      na.rm = TRUE
    ),
    MaximumNonzeroFrequency = max(
      NestedLOOCV_nonzero_frequency,
      na.rm = TRUE
    ),
    Models = paste(
      sort(
        unique(Model)
      ),
      collapse = ";"
    ),
    .groups = "drop"
  ) |>
  dplyr::arrange(
    dplyr::desc(ModelsSelected),
    dplyr::desc(TotalNonzeroFrequency)
  )

final_panel_recurrence <- final_coefficients_all |>
  dplyr::filter(
    Feature %in%
      colnames(expression_known)
  ) |>
  dplyr::group_by(
    Feature
  ) |>
  dplyr::summarise(
    FinalModelsSelected = dplyr::n_distinct(Model),
    Models = paste(
      sort(
        unique(Model)
      ),
      collapse = ";"
    ),
    MedianCoefficient = stats::median(
      Coefficient,
      na.rm = TRUE
    ),
    MinimumCoefficient = min(
      Coefficient,
      na.rm = TRUE
    ),
    MaximumCoefficient = max(
      Coefficient,
      na.rm = TRUE
    ),
    DirectionConsistency = dplyr::n_distinct(
      sign(Coefficient)
    ) == 1,
    .groups = "drop"
  ) |>
  dplyr::arrange(
    dplyr::desc(FinalModelsSelected),
    dplyr::desc(abs(MedianCoefficient))
  )

utils::write.csv(
  feature_stability_summary,
  file.path(
    feature_stability_dir,
    "T3_feature_stability_summary_without_ZP1.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  final_panel_recurrence,
  file.path(
    feature_stability_dir,
    "T3_final_panel_gene_recurrence_without_ZP1.csv"
  ),
  row.names = FALSE
)


# ==============================================================================
# S. DISCORDANT-SAMPLE AUDIT
# ==============================================================================

discordant_audit <- nested_predictions_all |>
  dplyr::mutate(
    ErrorType = dplyr::case_when(
      is.na(P_Male_NestedLOOCV) ~
        "No prediction",
      Correct_0.5 ~
        "Correct",
      Sex == "Male" &
        PredictedSex_0.5 == "Female" ~
        "Male predicted Female",
      Sex == "Female" &
        PredictedSex_0.5 == "Male" ~
        "Female predicted Male",
      TRUE ~
        "Other"
    ),
    ConfidenceDistance =
      abs(
        P_Male_NestedLOOCV -
          0.5
      )
  )

discordant_samples <- discordant_audit |>
  dplyr::filter(
    !is.na(Correct_0.5),
    !Correct_0.5
  ) |>
  dplyr::arrange(
    Model,
    Maturity,
    Sex,
    Site,
    P_Male_NestedLOOCV
  )

discordance_summary <- discordant_audit |>
  dplyr::group_by(
    Model,
    Maturity,
    Sex,
    ErrorType
  ) |>
  dplyr::summarise(
    N = dplyr::n(),
    MeanProbabilityMale = mean(
      P_Male_NestedLOOCV,
      na.rm = TRUE
    ),
    MedianProbabilityMale = stats::median(
      P_Male_NestedLOOCV,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

utils::write.csv(
  discordant_audit,
  file.path(
    audit_dir,
    "T3_nested_predictions_discordance_audit_without_ZP1.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  discordant_samples,
  file.path(
    audit_dir,
    "T3_discordant_samples_all_models_without_ZP1.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  discordance_summary,
  file.path(
    audit_dir,
    "T3_discordance_summary_by_model_maturity_sex_without_ZP1.csv"
  ),
  row.names = FALSE
)


# ==============================================================================
# T. T2 VS T3 COMPARISON
# ==============================================================================

comparison_completed <- FALSE

t2_object <- NULL

t2_performance <- data.frame()
t2_predictions <- data.frame()
t2_feature_frequency <- data.frame()
t2_coefficients <- data.frame()
t2_nb32 <- data.frame()

if (file.exists(t2_ml_object_file)) {
  
  t2_object <- readRDS(
    t2_ml_object_file
  )
  
  if (
    "nested_performance_overall" %in%
    names(t2_object)
  ) {
    t2_performance <- as.data.frame(
      t2_object$nested_performance_overall,
      check.names = FALSE
    )
  }
  
  if (
    "nested_predictions_all" %in%
    names(t2_object)
  ) {
    t2_predictions <- as.data.frame(
      t2_object$nested_predictions_all,
      check.names = FALSE
    )
  }
  
  if (
    "nested_feature_frequency_all" %in%
    names(t2_object)
  ) {
    t2_feature_frequency <- as.data.frame(
      t2_object$nested_feature_frequency_all,
      check.names = FALSE
    )
  }
  
  if (
    "final_coefficients_all" %in%
    names(t2_object)
  ) {
    t2_coefficients <- as.data.frame(
      t2_object$final_coefficients_all,
      check.names = FALSE
    )
  }
  
  if (
    "ANIMAL_031_TOKEN_projection_all" %in%
    names(t2_object)
  ) {
    t2_nb32 <- as.data.frame(
      t2_object$ANIMAL_031_TOKEN_projection_all,
      check.names = FALSE
    )
  }
  
  if (
    nrow(t2_performance) > 0 &&
    nrow(nested_performance_overall) > 0
  ) {
    
    performance_comparison <- t2_performance |>
      dplyr::transmute(
        Model = as.character(Model),
        N_T2 = N,
        AUC_T2 = AUC,
        Accuracy_T2 = Accuracy,
        BalancedAccuracy_T2 = BalancedAccuracy,
        Sensitivity_T2 = Sensitivity,
        Specificity_T2 = Specificity
      ) |>
      dplyr::full_join(
        nested_performance_overall |>
          dplyr::transmute(
            Model = as.character(Model),
            N_T3 = N,
            AUC_T3 = AUC,
            Accuracy_T3 = Accuracy,
            BalancedAccuracy_T3 = BalancedAccuracy,
            Sensitivity_T3 = Sensitivity,
            Specificity_T3 = Specificity
          ),
        by = "Model"
      ) |>
      dplyr::mutate(
        DeltaAUC = AUC_T3 - AUC_T2,
        DeltaAccuracy = Accuracy_T3 - Accuracy_T2,
        DeltaBalancedAccuracy =
          BalancedAccuracy_T3 -
          BalancedAccuracy_T2,
        DeltaSensitivity =
          Sensitivity_T3 -
          Sensitivity_T2,
        DeltaSpecificity =
          Specificity_T3 -
          Specificity_T2
      )
    
    utils::write.csv(
      performance_comparison,
      file.path(
        global_comparison_table_dir,
        "T2_vs_T3_glmnet_performance_comparison.csv"
      ),
      row.names = FALSE
    )
    
    performance_comparison_long <- performance_comparison |>
      dplyr::select(
        Model,
        AUC_T2,
        AUC_T3,
        BalancedAccuracy_T2,
        BalancedAccuracy_T3
      ) |>
      tidyr::pivot_longer(
        cols = -Model,
        names_to = "MetricTrial",
        values_to = "Value"
      ) |>
      dplyr::mutate(
        Trial = dplyr::case_when(
          stringr::str_detect(
            MetricTrial,
            "_T2$"
          ) ~ "Trial 2",
          TRUE ~ "Trial 3 without ZP1"
        ),
        Metric = stringr::str_remove(
          MetricTrial,
          "_T[23]$"
        )
      )
    
    performance_comparison_plot <- ggplot2::ggplot(
      performance_comparison_long,
      ggplot2::aes(
        x = Model,
        y = Value,
        fill = Trial
      )
    ) +
      ggplot2::geom_col(
        position = "dodge"
      ) +
      ggplot2::coord_flip() +
      ggplot2::facet_wrap(
        ~ Metric
      ) +
      ggplot2::coord_cartesian(
        ylim = c(
          0,
          1
        )
      ) +
      ggplot2::theme_bw(
        base_size = 10
      ) +
      ggplot2::labs(
        title = "Nested LOOCV performance: Trial 2 versus Trial 3",
        subtitle = "Trial 3 excludes ZP1 before feature selection",
        x = NULL,
        y = "Performance"
      )
    
    ggplot2::ggsave(
      filename = file.path(
        global_comparison_figure_dir,
        "T2_vs_T3_glmnet_performance_comparison.pdf"
      ),
      plot = performance_comparison_plot,
      width = 11,
      height = 7
    )
    
    ggplot2::ggsave(
      filename = file.path(
        global_comparison_figure_dir,
        "T2_vs_T3_glmnet_performance_comparison.png"
      ),
      plot = performance_comparison_plot,
      width = 11,
      height = 7,
      dpi = 300
    )
  }
  
  if (
    nrow(t2_feature_frequency) > 0 &&
    nrow(nested_feature_frequency_all) > 0
  ) {
    
    feature_frequency_comparison <- t2_feature_frequency |>
      dplyr::transmute(
        Model = as.character(Model),
        Feature = as.character(Feature),
        Frequency_T2 =
          NestedLOOCV_nonzero_frequency
      ) |>
      dplyr::full_join(
        nested_feature_frequency_all |>
          dplyr::transmute(
            Model = as.character(Model),
            Feature = as.character(Feature),
            Frequency_T3 =
              NestedLOOCV_nonzero_frequency
          ),
        by = c(
          "Model",
          "Feature"
        )
      ) |>
      dplyr::mutate(
        Frequency_T2 = dplyr::coalesce(
          Frequency_T2,
          0L
        ),
        Frequency_T3 = dplyr::coalesce(
          Frequency_T3,
          0L
        ),
        PresentT2 = Frequency_T2 > 0,
        PresentT3 = Frequency_T3 > 0,
        Status = dplyr::case_when(
          PresentT2 & PresentT3 ~
            "Shared",
          PresentT2 ~
            "Trial2_only",
          PresentT3 ~
            "Trial3_only",
          TRUE ~
            "Neither"
        )
      )
    
    utils::write.csv(
      feature_frequency_comparison,
      file.path(
        global_comparison_table_dir,
        "T2_vs_T3_nested_feature_frequency_comparison.csv"
      ),
      row.names = FALSE
    )
  }
  
  if (
    nrow(t2_coefficients) > 0 &&
    nrow(final_coefficients_all) > 0
  ) {
    
    coefficient_comparison <- t2_coefficients |>
      dplyr::filter(
        Feature %in%
          colnames(expression_known)
      ) |>
      dplyr::transmute(
        Model = as.character(Model),
        Feature = as.character(Feature),
        Coefficient_T2 = safe_numeric(Coefficient),
        Direction_T2 = as.character(Direction)
      ) |>
      dplyr::full_join(
        final_coefficients_all |>
          dplyr::filter(
            Feature %in%
              colnames(expression_known)
          ) |>
          dplyr::transmute(
            Model = as.character(Model),
            Feature = as.character(Feature),
            Coefficient_T3 = safe_numeric(Coefficient),
            Direction_T3 = as.character(Direction)
          ),
        by = c(
          "Model",
          "Feature"
        )
      ) |>
      dplyr::mutate(
        PresentT2 = is.finite(
          Coefficient_T2
        ),
        PresentT3 = is.finite(
          Coefficient_T3
        ),
        Status = dplyr::case_when(
          PresentT2 & PresentT3 ~
            "Shared",
          PresentT2 ~
            "Trial2_only",
          PresentT3 ~
            "Trial3_only",
          TRUE ~
            "Neither"
        ),
        DirectionAgreement = dplyr::case_when(
          PresentT2 &
            PresentT3 ~
            sign(Coefficient_T2) ==
            sign(Coefficient_T3),
          TRUE ~
            NA
        ),
        DeltaCoefficient =
          Coefficient_T3 -
          Coefficient_T2
      )
    
    utils::write.csv(
      coefficient_comparison,
      file.path(
        global_comparison_table_dir,
        "T2_vs_T3_final_coefficient_comparison.csv"
      ),
      row.names = FALSE
    )
    
    panel_overlap_summary <- coefficient_comparison |>
      dplyr::filter(
        Feature != "ZP1"
      ) |>
      dplyr::group_by(
        Model
      ) |>
      dplyr::summarise(
        Trial2Genes = sum(PresentT2),
        Trial3Genes = sum(PresentT3),
        SharedGenes = sum(
          PresentT2 &
            PresentT3
        ),
        UnionGenes = sum(
          PresentT2 |
            PresentT3
        ),
        Jaccard = if (
          UnionGenes == 0
        ) {
          NA_real_
        } else {
          SharedGenes / UnionGenes
        },
        DirectionAgreementShared = mean(
          DirectionAgreement[
            PresentT2 &
              PresentT3
          ],
          na.rm = TRUE
        ),
        .groups = "drop"
      )
    
    utils::write.csv(
      panel_overlap_summary,
      file.path(
        global_comparison_table_dir,
        "T2_vs_T3_final_panel_overlap_summary.csv"
      ),
      row.names = FALSE
    )
  }
  
  if (
    nrow(t2_nb32) > 0 &&
    nrow(ANIMAL_031_TOKEN_projection_all) > 0
  ) {
    
    nb32_comparison <- t2_nb32 |>
      dplyr::transmute(
        Model = as.character(Model),
        P_Male_T2 =
          safe_numeric(
            P_Male_final_model
          ),
        Class_T2 =
          as.character(
            PredictedClass_3level
          )
      ) |>
      dplyr::full_join(
        ANIMAL_031_TOKEN_projection_all |>
          dplyr::transmute(
            Model = as.character(Model),
            P_Male_T3 =
              safe_numeric(
                P_Male_final_model
              ),
            Class_T3 =
              as.character(
                PredictedClass_3level
              )
          ),
        by = "Model"
      ) |>
      dplyr::mutate(
        DeltaP_Male =
          P_Male_T3 -
          P_Male_T2,
        AbsoluteDeltaP_Male =
          abs(
            DeltaP_Male
          )
      )
    
    utils::write.csv(
      nb32_comparison,
      file.path(
        global_comparison_table_dir,
        "T2_vs_T3_ANIMAL_031_TOKEN_projection_comparison.csv"
      ),
      row.names = FALSE
    )
  }
  
  comparison_completed <- TRUE
}


# ==============================================================================
# U. FIGURE 1 — T3 PERFORMANCE COMPARISON
# ==============================================================================

performance_long <- nested_performance_overall |>
  dplyr::select(
    Model,
    AUC,
    Accuracy,
    BalancedAccuracy,
    Sensitivity,
    Specificity
  ) |>
  tidyr::pivot_longer(
    cols = c(
      AUC,
      Accuracy,
      BalancedAccuracy,
      Sensitivity,
      Specificity
    ),
    names_to = "Metric",
    values_to = "Value"
  )

performance_plot <- ggplot2::ggplot(
  performance_long,
  ggplot2::aes(
    x = Model,
    y = Value,
    fill = Metric
  )
) +
  ggplot2::geom_col(
    position =
      ggplot2::position_dodge(
        width = 0.8
      )
  ) +
  ggplot2::geom_hline(
    yintercept = 0.5,
    linetype = "dashed"
  ) +
  ggplot2::coord_flip() +
  ggplot2::coord_cartesian(
    ylim = c(
      0,
      1
    )
  ) +
  ggplot2::theme_bw(
    base_size = 10
  ) +
  ggplot2::labs(
    title = "Trial 3 nested LOOCV performance without ZP1",
    subtitle = "Gene ranking and preselection repeated inside each training fold",
    x = "Model",
    y = "Performance"
  )

ggplot2::ggsave(
  filename = file.path(
    prediction_figure_dir,
    "T3_nested_model_performance_comparison_without_ZP1.pdf"
  ),
  plot = performance_plot,
  width = 11,
  height = 6
)

ggplot2::ggsave(
  filename = file.path(
    prediction_figure_dir,
    "T3_nested_model_performance_comparison_without_ZP1.png"
  ),
  plot = performance_plot,
  width = 11,
  height = 6,
  dpi = 300
)


# ==============================================================================
# V. FIGURE 2 — NESTED PROBABILITIES BY SEX AND MATURITY
# ==============================================================================

nested_probability_plot <- ggplot2::ggplot(
  nested_predictions_all,
  ggplot2::aes(
    x = Sex,
    y = P_Male_NestedLOOCV,
    fill = Sex
  )
) +
  ggplot2::annotate(
    "rect",
    xmin = -Inf,
    xmax = Inf,
    ymin = female_like_threshold,
    ymax = male_like_threshold,
    fill = "grey80",
    alpha = 0.25
  ) +
  ggplot2::geom_boxplot(
    outlier.shape = NA,
    alpha = 0.70
  ) +
  ggplot2::geom_jitter(
    ggplot2::aes(
      color = Site,
      shape = Correct_0.5
    ),
    width = 0.15,
    size = 1.9,
    alpha = 0.85
  ) +
  ggplot2::geom_hline(
    yintercept = binary_threshold,
    linetype = "dashed"
  ) +
  ggplot2::geom_hline(
    yintercept = female_like_threshold,
    linetype = "dotted"
  ) +
  ggplot2::geom_hline(
    yintercept = male_like_threshold,
    linetype = "dotted"
  ) +
  ggplot2::facet_grid(
    Maturity ~ Model
  ) +
  ggplot2::theme_bw(
    base_size = 9
  ) +
  ggplot2::labs(
    title = "Trial 3 nested LOOCV P(Male) by Sex and maturity",
    subtitle = "ZP1 excluded; grey band = Intermediate",
    x = "Field-confirmed Sex",
    y = "Nested LOOCV P(Male)",
    color = "Site",
    shape = "Correct"
  ) +
  ggplot2::theme(
    strip.text.x =
      ggplot2::element_text(
        size = 7
      ),
    axis.text.x =
      ggplot2::element_text(
        angle = 35,
        hjust = 1
      )
  )

ggplot2::ggsave(
  filename = file.path(
    prediction_figure_dir,
    "T3_nested_LOOCV_PMale_by_Sex_Maturity_without_ZP1.pdf"
  ),
  plot = nested_probability_plot,
  width = 14,
  height = 8
)

ggplot2::ggsave(
  filename = file.path(
    prediction_figure_dir,
    "T3_nested_LOOCV_PMale_by_Sex_Maturity_without_ZP1.png"
  ),
  plot = nested_probability_plot,
  width = 14,
  height = 8,
  dpi = 300
)


# ==============================================================================
# W. FIGURE 3 — ROC CURVES
# ==============================================================================

roc_curve_list <- list()
roc_label_list <- list()

for (model_name in unique(nested_predictions_all$Model)) {
  
  current_data <- nested_predictions_all |>
    dplyr::filter(
      Model == model_name,
      Sex %in% c(
        "Female",
        "Male"
      ),
      is.finite(
        P_Male_NestedLOOCV
      )
    )
  
  if (
    nrow(current_data) < 4 ||
    length(unique(current_data$Sex)) < 2
  ) {
    next
  }
  
  roc_object <- pROC::roc(
    response = factor(
      current_data$Sex,
      levels = c(
        "Female",
        "Male"
      )
    ),
    predictor =
      current_data$P_Male_NestedLOOCV,
    levels = c(
      "Female",
      "Male"
    ),
    direction = "auto",
    quiet = TRUE
  )
  
  current_auc <- as.numeric(
    pROC::auc(
      roc_object
    )
  )
  
  roc_label <- paste0(
    model_name,
    " (AUC=",
    formatC(
      current_auc,
      digits = 3,
      format = "f"
    ),
    ")"
  )
  
  roc_curve_list[[length(roc_curve_list) + 1]] <- data.frame(
    Model = model_name,
    ROCLabel = roc_label,
    FalsePositiveRate =
      1 -
      roc_object$specificities,
    Sensitivity =
      roc_object$sensitivities,
    stringsAsFactors = FALSE
  )
  
  roc_label_list[[length(roc_label_list) + 1]] <- data.frame(
    Model = model_name,
    AUC = current_auc,
    stringsAsFactors = FALSE
  )
}

roc_curve_data <- dplyr::bind_rows(
  roc_curve_list
)

roc_auc_table <- dplyr::bind_rows(
  roc_label_list
)

utils::write.csv(
  roc_auc_table,
  file.path(
    performance_dir,
    "T3_nested_LOOCV_ROC_AUC_without_ZP1.csv"
  ),
  row.names = FALSE
)

if (nrow(roc_curve_data) > 0) {
  
  roc_plot <- ggplot2::ggplot(
    roc_curve_data,
    ggplot2::aes(
      x = FalsePositiveRate,
      y = Sensitivity,
      linetype = ROCLabel
    )
  ) +
    ggplot2::geom_line(
      linewidth = 0.9
    ) +
    ggplot2::geom_abline(
      intercept = 0,
      slope = 1,
      linetype = "dashed"
    ) +
    ggplot2::coord_equal() +
    ggplot2::theme_bw(
      base_size = 10
    ) +
    ggplot2::labs(
      title = "Trial 3 nested LOOCV ROC curves without ZP1",
      x = "False-positive rate",
      y = "Sensitivity",
      linetype = "Model"
    )
  
  ggplot2::ggsave(
    filename = file.path(
      roc_dir,
      "T3_nested_LOOCV_ROC_curves_without_ZP1.pdf"
    ),
    plot = roc_plot,
    width = 9,
    height = 7
  )
  
  ggplot2::ggsave(
    filename = file.path(
      roc_dir,
      "T3_nested_LOOCV_ROC_curves_without_ZP1.png"
    ),
    plot = roc_plot,
    width = 9,
    height = 7,
    dpi = 300
  )
}


# ==============================================================================
# X. FIGURE 4 — FEATURE FREQUENCY
# ==============================================================================

top_feature_frequency <- nested_feature_frequency_all |>
  dplyr::group_by(
    Model
  ) |>
  dplyr::slice_max(
    order_by =
      NestedLOOCV_nonzero_frequency,
    n = top_features_to_plot,
    with_ties = FALSE
  ) |>
  dplyr::ungroup()

if (nrow(top_feature_frequency) > 0) {
  
  feature_frequency_plot <- ggplot2::ggplot(
    top_feature_frequency,
    ggplot2::aes(
      x = stats::reorder(
        Feature,
        NestedLOOCV_nonzero_frequency
      ),
      y = NestedLOOCV_nonzero_frequency
    )
  ) +
    ggplot2::geom_col() +
    ggplot2::coord_flip() +
    ggplot2::facet_wrap(
      ~ Model,
      scales = "free_y"
    ) +
    ggplot2::theme_bw(
      base_size = 9
    ) +
    ggplot2::labs(
      title = "Trial 3 most frequently selected features",
      subtitle = "ZP1 excluded",
      x = "Feature",
      y = "Number of LOOCV folds with non-zero coefficient"
    )
  
  ggplot2::ggsave(
    filename = file.path(
      feature_figure_dir,
      "T3_nested_LOOCV_top_feature_frequencies_without_ZP1.pdf"
    ),
    plot = feature_frequency_plot,
    width = 12,
    height = 9
  )
  
  ggplot2::ggsave(
    filename = file.path(
      feature_figure_dir,
      "T3_nested_LOOCV_top_feature_frequencies_without_ZP1.png"
    ),
    plot = feature_frequency_plot,
    width = 12,
    height = 9,
    dpi = 300
  )
}

# ==============================================================================
# Y. FIGURE 5 — TL AND WEIGHT AUDIT
#
# Point aesthetics:
#   - color = Sex
#   - shape = Maturity
#
# Regression lines:
#   - one line per Sex
#   - do not inherit shape
# ==============================================================================

tl_plot_data <- nested_predictions_all |>
  dplyr::filter(
    is.finite(TL),
    is.finite(P_Male_NestedLOOCV),
    !is.na(Sex),
    !is.na(Maturity),
    !is.na(Model)
  ) |>
  dplyr::mutate(
    Sex = factor(
      Sex,
      levels = c(
        "Female",
        "Male"
      )
    ),
    Maturity = factor(Maturity),
    Model = factor(Model)
  )

weight_plot_data <- nested_predictions_all |>
  dplyr::filter(
    is.finite(Weight),
    is.finite(P_Male_NestedLOOCV),
    !is.na(Sex),
    !is.na(Maturity),
    !is.na(Model)
  ) |>
  dplyr::mutate(
    Sex = factor(
      Sex,
      levels = c(
        "Female",
        "Male"
      )
    ),
    Maturity = factor(Maturity),
    Model = factor(Model)
  )


# ------------------------------------------------------------------------------
# Y.1. P(Male) versus total length
# ------------------------------------------------------------------------------

tl_plot <- ggplot2::ggplot(
  tl_plot_data,
  ggplot2::aes(
    x = TL,
    y = P_Male_NestedLOOCV
  )
) +
  ggplot2::geom_point(
    ggplot2::aes(
      color = Sex,
      shape = Maturity
    ),
    size = 2.2,
    alpha = 0.85
  ) +
  ggplot2::geom_smooth(
    ggplot2::aes(
      color = Sex,
      group = Sex
    ),
    method = "lm",
    formula = y ~ x,
    se = TRUE,
    linewidth = 0.5
  ) +
  ggplot2::geom_hline(
    yintercept = binary_threshold,
    linetype = "dashed"
  ) +
  ggplot2::facet_wrap(
    ~ Model
  ) +
  ggplot2::coord_cartesian(
    ylim = c(
      0,
      1
    )
  ) +
  ggplot2::theme_bw(
    base_size = 9
  ) +
  ggplot2::labs(
    title = "Trial 3 nested LOOCV P(Male) versus total length",
    subtitle = paste0(
      "ZP1 excluded; regression lines fitted separately by Sex ",
      "within each model"
    ),
    x = "Total length",
    y = "Nested LOOCV P(Male)",
    color = "Sex",
    shape = "Maturity"
  ) +
  ggplot2::theme(
    legend.position = "bottom",
    plot.title = ggplot2::element_text(
      face = "bold"
    )
  )

ggplot2::ggsave(
  filename = file.path(
    audit_figure_dir,
    "T3_nested_LOOCV_PMale_vs_TL_without_ZP1.pdf"
  ),
  plot = tl_plot,
  width = 12,
  height = 7
)

ggplot2::ggsave(
  filename = file.path(
    audit_figure_dir,
    "T3_nested_LOOCV_PMale_vs_TL_without_ZP1.png"
  ),
  plot = tl_plot,
  width = 12,
  height = 7,
  dpi = 300
)


# ------------------------------------------------------------------------------
# Y.2. P(Male) versus Weight
# ------------------------------------------------------------------------------

weight_plot <- ggplot2::ggplot(
  weight_plot_data,
  ggplot2::aes(
    x = Weight,
    y = P_Male_NestedLOOCV
  )
) +
  ggplot2::geom_point(
    ggplot2::aes(
      color = Sex,
      shape = Maturity
    ),
    size = 2.2,
    alpha = 0.85
  ) +
  ggplot2::geom_smooth(
    ggplot2::aes(
      color = Sex,
      group = Sex
    ),
    method = "lm",
    formula = y ~ x,
    se = TRUE,
    linewidth = 0.5
  ) +
  ggplot2::geom_hline(
    yintercept = binary_threshold,
    linetype = "dashed"
  ) +
  ggplot2::facet_wrap(
    ~ Model
  ) +
  ggplot2::coord_cartesian(
    ylim = c(
      0,
      1
    )
  ) +
  ggplot2::theme_bw(
    base_size = 9
  ) +
  ggplot2::labs(
    title = "Trial 3 nested LOOCV P(Male) versus Weight",
    subtitle = paste0(
      "ZP1 excluded; regression lines fitted separately by Sex ",
      "within each model"
    ),
    x = "Weight",
    y = "Nested LOOCV P(Male)",
    color = "Sex",
    shape = "Maturity"
  ) +
  ggplot2::theme(
    legend.position = "bottom",
    plot.title = ggplot2::element_text(
      face = "bold"
    )
  )

ggplot2::ggsave(
  filename = file.path(
    audit_figure_dir,
    "T3_nested_LOOCV_PMale_vs_Weight_without_ZP1.pdf"
  ),
  plot = weight_plot,
  width = 12,
  height = 7
)

ggplot2::ggsave(
  filename = file.path(
    audit_figure_dir,
    "T3_nested_LOOCV_PMale_vs_Weight_without_ZP1.png"
  ),
  plot = weight_plot,
  width = 12,
  height = 7,
  dpi = 300
)

# ==============================================================================
# Z. FIGURE 6 — MAIN MODEL DISCORDANT-SAMPLE LOLLIPOP
# ==============================================================================

main_model_predictions <- nested_predictions_all |>
  dplyr::filter(
    Model == main_model_name
  ) |>
  dplyr::arrange(
    P_Male_NestedLOOCV
  ) |>
  dplyr::mutate(
    Sample = factor(
      Sample,
      levels = Sample
    )
  )

discordant_lollipop <- ggplot2::ggplot(
  main_model_predictions,
  ggplot2::aes(
    x = Sample,
    y = P_Male_NestedLOOCV,
    color = Sex,
    shape = Correct_0.5
  )
) +
  ggplot2::geom_point(
    size = 2.8
  ) +
  ggplot2::geom_hline(
    yintercept = binary_threshold,
    linetype = "dashed"
  ) +
  ggplot2::geom_hline(
    yintercept = female_like_threshold,
    linetype = "dotted"
  ) +
  ggplot2::geom_hline(
    yintercept = male_like_threshold,
    linetype = "dotted"
  ) +
  ggplot2::facet_grid(
    Maturity ~ .,
    scales = "free_x",
    space = "free_x"
  ) +
  ggplot2::theme_bw(
    base_size = 9
  ) +
  ggplot2::theme(
    axis.text.x =
      ggplot2::element_text(
        angle = 90,
        hjust = 1,
        size = 6
      )
  ) +
  ggplot2::labs(
    title = paste0(
      main_model_name,
      ": Trial 3 nested LOOCV predictions"
    ),
    subtitle = "ZP1 excluded",
    x = "Sample",
    y = "Nested LOOCV P(Male)",
    shape = "Correct"
  )

ggplot2::ggsave(
  filename = file.path(
    audit_figure_dir,
    "T3_main_model_discordant_sample_lollipop_without_ZP1.pdf"
  ),
  plot = discordant_lollipop,
  width = 12,
  height = 8
)


# ==============================================================================
# AA. FIGURE 7 — FINAL MODEL COEFFICIENTS
# ==============================================================================

for (model_name in names(final_models)) {
  
  coefficient_table <- final_models[[model_name]]$coefficients
  
  if (nrow(coefficient_table) == 0) {
    next
  }
  
  coefficient_plot <- ggplot2::ggplot(
    coefficient_table,
    ggplot2::aes(
      x = stats::reorder(
        Feature,
        Coefficient
      ),
      y = Coefficient,
      fill = Direction
    )
  ) +
    ggplot2::geom_col() +
    ggplot2::coord_flip() +
    ggplot2::theme_bw(
      base_size = 9
    ) +
    ggplot2::labs(
      title = paste0(
        model_name,
        ": Trial 3 final non-zero coefficients"
      ),
      subtitle = "ZP1 excluded",
      x = "Feature",
      y = "Elastic-net coefficient"
    )
  
  ggplot2::ggsave(
    filename = file.path(
      feature_figure_dir,
      paste0(
        "T3_",
        model_name,
        "_final_model_coefficients_without_ZP1.pdf"
      )
    ),
    plot = coefficient_plot,
    width = 9,
    height = max(
      5,
      0.25 *
        nrow(coefficient_table) +
        2
    )
  )
  
  ggplot2::ggsave(
    filename = file.path(
      feature_figure_dir,
      paste0(
        "T3_",
        model_name,
        "_final_model_coefficients_without_ZP1.png"
      )
    ),
    plot = coefficient_plot,
    width = 9,
    height = max(
      5,
      0.25 *
        nrow(coefficient_table) +
        2
    ),
    dpi = 300
  )
}


# ==============================================================================
# AB. FINAL GENE-PANEL HEATMAPS
# ==============================================================================

for (model_name in names(final_models)) {
  
  current_model <- final_models[[model_name]]
  
  panel_genes <- current_model$panel_genes
  
  if (length(panel_genes) < 2) {
    
    writeLines(
      "Heatmap skipped because fewer than two non-zero gene predictors remained.",
      con = file.path(
        heatmap_dir,
        paste0(
          "T3_",
          model_name,
          "_final_gene_panel_heatmap_SKIPPED.txt"
        )
      )
    )
    
    next
  }
  
  known_predictions <- current_model$known_predictions |>
    dplyr::arrange(
      P_Male_final_model
    )
  
  heatmap_expression <- expression_known[
    known_predictions$Sample,
    panel_genes,
    drop = FALSE
  ]
  
  heatmap_metadata <- known_predictions |>
    dplyr::transmute(
      Sample = as.character(Sample),
      Sex = as.character(Sex),
      Site = as.character(Site),
      Maturity = as.character(Maturity),
      PredictedClass =
        as.character(
          PredictedClass_3level
        ),
      P_Male =
        safe_numeric(
          P_Male_final_model
        )
    )
  
  current_nb32 <- current_model$ANIMAL_031_TOKEN_projection
  
  if (
    has_ANIMAL_031_TOKEN &&
    nrow(current_nb32) > 0 &&
    is.finite(
      current_nb32$P_Male_final_model[1]
    ) &&
    all(
      panel_genes %in%
      colnames(expression_ANIMAL_031_TOKEN)
    )
  ) {
    
    heatmap_expression <- rbind(
      heatmap_expression,
      expression_ANIMAL_031_TOKEN[
        "ANIMAL_031_TOKEN",
        panel_genes,
        drop = FALSE
      ]
    )
    
    heatmap_metadata <- dplyr::bind_rows(
      heatmap_metadata,
      data.frame(
        Sample = "ANIMAL_031_TOKEN",
        Sex = "Undetermined",
        Site = "NB",
        Maturity = "Juvenile",
        PredictedClass =
          current_nb32$PredictedClass_3level[1],
        P_Male =
          current_nb32$P_Male_final_model[1],
        stringsAsFactors = FALSE
      )
    )
  }
  
  heatmap_metadata <- heatmap_metadata |>
    dplyr::arrange(
      P_Male
    )
  
  heatmap_expression <- heatmap_expression[
    heatmap_metadata$Sample,
    ,
    drop = FALSE
  ]
  
  heatmap_matrix <- t(
    heatmap_expression
  )
  
  heatmap_matrix_scaled <- t(
    scale(
      t(
        heatmap_matrix
      )
    )
  )
  
  heatmap_matrix_scaled[
    !is.finite(
      heatmap_matrix_scaled
    )
  ] <- 0
  
  annotation_column <- heatmap_metadata |>
    dplyr::select(
      Sample,
      Sex,
      Site,
      Maturity,
      PredictedClass,
      P_Male
    ) |>
    tibble::column_to_rownames(
      "Sample"
    )
  
  annotation_column <- annotation_column[
    colnames(
      heatmap_matrix_scaled
    ),
    ,
    drop = FALSE
  ]
  
  heatmap_colors <- grDevices::colorRampPalette(
    c(
      "blue",
      "white",
      "gold"
    )
  )(100)
  
  maximum_absolute_value <- max(
    abs(
      heatmap_matrix_scaled
    ),
    na.rm = TRUE
  )
  
  if (
    !is.finite(maximum_absolute_value) ||
    maximum_absolute_value == 0
  ) {
    maximum_absolute_value <- 1
  }
  
  heatmap_breaks <- seq(
    -maximum_absolute_value,
    maximum_absolute_value,
    length.out = 101
  )
  
  heatmap_object <- pheatmap::pheatmap(
    heatmap_matrix_scaled,
    color = heatmap_colors,
    breaks = heatmap_breaks,
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    annotation_col = annotation_column,
    show_colnames = TRUE,
    show_rownames = TRUE,
    fontsize_row = 8,
    fontsize_col = 6,
    angle_col = 90,
    border_color = NA,
    main = paste0(
      model_name,
      " Trial 3 panel without ZP1"
    ),
    silent = TRUE
  )
  
  heatmap_pdf <- file.path(
    heatmap_dir,
    paste0(
      "T3_",
      model_name,
      "_final_gene_panel_heatmap_without_ZP1.pdf"
    )
  )
  
  heatmap_png <- file.path(
    heatmap_dir,
    paste0(
      "T3_",
      model_name,
      "_final_gene_panel_heatmap_without_ZP1.png"
    )
  )
  
  grDevices::pdf(
    heatmap_pdf,
    width = 13,
    height = max(
      7,
      0.32 *
        nrow(
          heatmap_matrix_scaled
        ) +
        4
    )
  )
  
  grid::grid.newpage()
  
  grid::grid.draw(
    heatmap_object$gtable
  )
  
  grDevices::dev.off()
  
  grDevices::png(
    heatmap_png,
    width = 3400,
    height = max(
      2000,
      120 *
        nrow(
          heatmap_matrix_scaled
        )
    ),
    res = 250
  )
  
  grid::grid.newpage()
  
  grid::grid.draw(
    heatmap_object$gtable
  )
  
  grDevices::dev.off()
}


# ==============================================================================
# AC. ANIMAL_031_TOKEN COMPARISON FIGURE
# ==============================================================================

if (
  nrow(ANIMAL_031_TOKEN_projection_all) > 0 &&
  any(
    is.finite(
      ANIMAL_031_TOKEN_projection_all$P_Male_final_model
    )
  )
) {
  
  nb32_plot_data <- ANIMAL_031_TOKEN_projection_all |>
    dplyr::filter(
      is.finite(
        P_Male_final_model
      )
    )
  
  nb32_plot <- ggplot2::ggplot(
    nb32_plot_data,
    ggplot2::aes(
      x = stats::reorder(
        Model,
        P_Male_final_model
      ),
      y = P_Male_final_model
    )
  ) +
    ggplot2::annotate(
      "rect",
      xmin = -Inf,
      xmax = Inf,
      ymin = female_like_threshold,
      ymax = male_like_threshold,
      fill = "grey80",
      alpha = 0.35
    ) +
    ggplot2::geom_col() +
    ggplot2::geom_hline(
      yintercept = binary_threshold,
      linetype = "dashed"
    ) +
    ggplot2::geom_hline(
      yintercept = female_like_threshold,
      linetype = "dotted"
    ) +
    ggplot2::geom_hline(
      yintercept = male_like_threshold,
      linetype = "dotted"
    ) +
    ggplot2::coord_flip() +
    ggplot2::coord_cartesian(
      ylim = c(
        0,
        1
      )
    ) +
    ggplot2::theme_bw(
      base_size = 10
    ) +
    ggplot2::labs(
      title = "Trial 3 ANIMAL_031_TOKEN projection without ZP1",
      subtitle = "ANIMAL_031_TOKEN excluded from training and validation",
      x = "Model",
      y = "Post hoc P(Male)"
    )
  
  ggplot2::ggsave(
    filename = file.path(
      prediction_figure_dir,
      "T3_ANIMAL_031_TOKEN_projection_across_models_without_ZP1.pdf"
    ),
    plot = nb32_plot,
    width = 9,
    height = 6
  )
  
  ggplot2::ggsave(
    filename = file.path(
      prediction_figure_dir,
      "T3_ANIMAL_031_TOKEN_projection_across_models_without_ZP1.png"
    ),
    plot = nb32_plot,
    width = 9,
    height = 6,
    dpi = 300
  )
}


# ==============================================================================
# AD. FINAL ZP1 AUDIT
# ==============================================================================

final_zp1_audit <- data.frame(
  Stage = c(
    "sPLSDA genes",
    "WGCNA candidate genes",
    "Candidate universe",
    "Nested feature frequencies",
    "Final coefficients",
    "Final panel recurrence"
  ),
  ZP1Present = c(
    any(
      clean_gene_id(splsda_genes) ==
        clean_gene_id("ZP1")
    ),
    any(
      clean_gene_id(wgcna_candidate_genes) ==
        clean_gene_id("ZP1")
    ),
    any(
      clean_gene_id(candidate_universe) ==
        clean_gene_id("ZP1")
    ),
    any(
      clean_gene_id(
        nested_feature_frequency_all$Feature
      ) ==
        clean_gene_id("ZP1")
    ),
    any(
      clean_gene_id(
        final_coefficients_all$Feature
      ) ==
        clean_gene_id("ZP1")
    ),
    any(
      clean_gene_id(
        final_panel_recurrence$Feature
      ) ==
        clean_gene_id("ZP1")
    )
  ),
  stringsAsFactors = FALSE
)

utils::write.csv(
  final_zp1_audit,
  file.path(
    candidate_dir,
    "T3_final_ZP1_exclusion_audit.csv"
  ),
  row.names = FALSE
)

if (any(final_zp1_audit$ZP1Present)) {
  stop(
    "Final ZP1 audit failed."
  )
}


# ==============================================================================
# AE. SAVE COMPLETE OBJECT
# ==============================================================================

t3_05_object <- list(
  
  analysis_name =
    "T3_05_nested_ML_sex_panel_without_ZP1",
  
  metadata_known =
    metadata_known,
  
  expression_known =
    expression_known,
  
  metadata_ANIMAL_031_TOKEN =
    metadata_ANIMAL_031_TOKEN,
  
  expression_ANIMAL_031_TOKEN =
    expression_ANIMAL_031_TOKEN,
  
  splsda_genes =
    splsda_genes,
  
  wgcna_candidate_genes =
    wgcna_candidate_genes,
  
  candidate_source_table =
    candidate_source_table,
  
  candidate_universe =
    candidate_universe,
  
  candidate_diagnostics =
    candidate_diagnostics,
  
  nested_results =
    nested_results,
  
  final_models =
    final_models,
  
  nested_performance_overall =
    nested_performance_overall,
  
  nested_performance_by_maturity =
    nested_performance_by_maturity,
  
  nested_performance_by_site =
    nested_performance_by_site,
  
  nested_predictions_all =
    nested_predictions_all,
  
  nested_feature_frequency_all =
    nested_feature_frequency_all,
  
  feature_stability_summary =
    feature_stability_summary,
  
  final_panel_recurrence =
    final_panel_recurrence,
  
  final_coefficients_all =
    final_coefficients_all,
  
  final_known_predictions_all =
    final_known_predictions_all,
  
  ANIMAL_031_TOKEN_projection_all =
    ANIMAL_031_TOKEN_projection_all,
  
  discordant_audit =
    discordant_audit,
  
  discordant_samples =
    discordant_samples,
  
  comparison_completed =
    comparison_completed,
  
  final_zp1_audit =
    final_zp1_audit,
  
  parameters = list(
    
    female_like_threshold =
      female_like_threshold,
    
    male_like_threshold =
      male_like_threshold,
    
    binary_threshold =
      binary_threshold,
    
    alpha_elastic_net =
      alpha_elastic_net,
    
    inner_folds =
      inner_folds,
    
    lambda_choice =
      lambda_choice,
    
    preselect_n_genes =
      preselect_n_genes,
    
    remove_LOC_genes =
      remove_LOC_genes,
    
    exclude_unwanted_core_genes =
      exclude_unwanted_core_genes,
    
    exclude_strong_site_genes =
      exclude_strong_site_genes,
    
    site_p_exclusion_threshold =
      site_p_exclusion_threshold,
    
    forbidden_gene_ids =
      forbidden_gene_ids,
    
    ANIMAL_031_TOKEN_used_for_training =
      FALSE,
    
    ZP1_excluded =
      TRUE
  )
)

canonical_object_file <- file.path(
  object_dir,
  "T3_05_nested_ML_sex_panel_without_ZP1_complete_object.rds"
)

saveRDS(
  t3_05_object,
  canonical_object_file
)


# ==============================================================================
# AF. FIGURE CHECK
# ==============================================================================

expected_figures <- c(
  
  file.path(
    prediction_figure_dir,
    "T3_nested_model_performance_comparison_without_ZP1.pdf"
  ),
  
  file.path(
    prediction_figure_dir,
    "T3_nested_LOOCV_PMale_by_Sex_Maturity_without_ZP1.pdf"
  ),
  
  file.path(
    roc_dir,
    "T3_nested_LOOCV_ROC_curves_without_ZP1.pdf"
  ),
  
  file.path(
    feature_figure_dir,
    "T3_nested_LOOCV_top_feature_frequencies_without_ZP1.pdf"
  ),
  
  file.path(
    audit_figure_dir,
    "T3_nested_LOOCV_PMale_vs_TL_without_ZP1.pdf"
  ),
  
  file.path(
    audit_figure_dir,
    "T3_nested_LOOCV_PMale_vs_Weight_without_ZP1.pdf"
  ),
  
  file.path(
    audit_figure_dir,
    "T3_main_model_discordant_sample_lollipop_without_ZP1.pdf"
  )
)

for (model_name in names(final_models)) {
  
  expected_figures <- c(
    expected_figures,
    file.path(
      feature_figure_dir,
      paste0(
        "T3_",
        model_name,
        "_final_model_coefficients_without_ZP1.pdf"
      )
    ),
    file.path(
      heatmap_dir,
      paste0(
        "T3_",
        model_name,
        "_final_gene_panel_heatmap_without_ZP1.pdf"
      )
    )
  )
}

if (
  nrow(ANIMAL_031_TOKEN_projection_all) > 0 &&
  any(
    is.finite(
      ANIMAL_031_TOKEN_projection_all$P_Male_final_model
    )
  )
) {
  
  expected_figures <- c(
    expected_figures,
    file.path(
      prediction_figure_dir,
      "T3_ANIMAL_031_TOKEN_projection_across_models_without_ZP1.pdf"
    )
  )
}

figure_check <- data.frame(
  Path = expected_figures,
  Exists = file.exists(
    expected_figures
  ),
  SizeBytes = ifelse(
    file.exists(
      expected_figures
    ),
    as.numeric(
      file.info(
        expected_figures
      )$size
    ),
    NA_real_
  ),
  stringsAsFactors = FALSE
)

utils::write.csv(
  figure_check,
  file.path(
    figure_dir,
    "T3_05_figure_file_check.csv"
  ),
  row.names = FALSE
)

print(
  figure_check
)


# ==============================================================================
# AG. README AND SESSION INFO
# ==============================================================================

script_end_time <- Sys.time()

elapsed_minutes <- as.numeric(
  difftime(
    script_end_time,
    script_start_time,
    units = "mins"
  )
)

readme_lines <- c(
  
  "T3_05 NESTED ML SEX-ASSOCIATED PANEL WITHOUT ZP1",
  "================================================",
  
  "",
  
  paste0(
    "Completed: ",
    script_end_time
  ),
  
  paste0(
    "Elapsed minutes: ",
    round(
      elapsed_minutes,
      2
    )
  ),
  
  "",
  
  "ANALYSIS POPULATION",
  
  "- 48 wild known-sex individuals.",
  
  "- ANIMAL_031_TOKEN excluded from all feature selection, fitting and validation.",
  
  "",
  
  "CANDIDATE UNIVERSE",
  
  "- Trial 3 ZP1-excluded sPLS-DA selected genes.",
  
  "- Genes in Trial 3 represented WGCNA modules.",
  
  "- ZP1 explicitly removed and audited at every stage.",
  
  "- LOC genes removed.",
  
  "- Strongly Site-associated genes excluded inside each training fold.",
  
  "- Obvious xenobiotic/chemical/stress genes excluded when T3_04 gene-set membership was available.",
  
  "",
  
  "MODELS",
  
  "- NestedClean_genesOnly.",
  
  "- NestedClean_genesPlusMaturity.",
  
  "- NestedClean_genesPlusTLWeight.",
  
  "- AdultOnly_nestedGenesOnly.",
  
  "- NoJuvenile_nestedGenesOnly.",
  
  "",
  
  "VALIDATION",
  
  "- Nested LOOCV.",
  
  "- Gene ranking and preselection repeated inside each training fold.",
  
  "- glmnet internal cross-validation used for lambda selection.",
  
  "",
  
  "TRIAL 2 COMPARISON",
  
  paste0(
    "- Comparison completed: ",
    comparison_completed
  ),
  
  paste0(
    "- Comparison directory: ",
    global_comparison_dir
  ),
  
  "",
  
  "INTERPRETATION",
  
  "- Exploratory maturity-aware sex-associated transcriptomic panel.",
  
  "- Sensitivity analysis after removal of ZP1.",
  
  "- Not a definitive or externally validated molecular sexing assay.",
  
  "",
  
  "ZP1 AUDIT",
  
  paste0(
    "- All stages passed: ",
    !any(
      final_zp1_audit$ZP1Present
    )
  ),
  
  "",
  
  "CANONICAL OBJECT",
  
  canonical_object_file
)

writeLines(
  readme_lines,
  con = file.path(
    readme_dir,
    "README_T3_05_nested_ML_sex_panel_without_ZP1.txt"
  )
)

capture.output(
  sessionInfo(),
  file = file.path(
    log_dir,
    "sessionInfo_T3_05_nested_ML_sex_panel_without_ZP1.txt"
  )
)


# ==============================================================================
# AH. COMPLETION MESSAGE
# ==============================================================================

message("")
message(
  "T3_05 nested ML sex-associated panel without ZP1 completed successfully."
)

message(
  "Known-sex samples: ",
  nrow(metadata_known)
)

message(
  "Candidate genes without ZP1: ",
  length(candidate_universe)
)

message(
  "Nested models completed: ",
  length(nested_results)
)

message(
  "Final models completed: ",
  length(final_models)
)

message(
  "Discordant predictions: ",
  nrow(discordant_samples)
)

message(
  "ANIMAL_031_TOKEN projections available: ",
  sum(
    is.finite(
      ANIMAL_031_TOKEN_projection_all$P_Male_final_model
    )
  )
)

message(
  "T2 versus T3 comparison completed: ",
  comparison_completed
)

message(
  "ZP1 audit passed: ",
  !any(
    final_zp1_audit$ZP1Present
  )
)

message(
  "Canonical object: ",
  canonical_object_file
)

message(
  "Figures: ",
  figure_dir
)

message(
  "Comparison outputs: ",
  global_comparison_dir
)