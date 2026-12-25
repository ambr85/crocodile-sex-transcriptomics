###############################################################################
# SexBaseline Paper 1
# TRIAL 3
#
# Script:
# T3_02_sPLSDA_without_ZP1.R
#
# Main question:
# Does the multivariate sex-associated transcriptomic signature persist
# after removing ZP1 before model fitting and feature selection?
#
# Design:
#   - Training: 48 wild individuals with known sex.
#   - ZP1 excluded before tuning and model fitting.
#   - Site displayed and audited, but not used as the response.
#   - ANIMAL_031_TOKEN excluded from tuning, training and performance evaluation.
#   - ANIMAL_031_TOKEN projected only after the final model is frozen.
#
# Interpretation:
#   This is a sensitivity analysis of the Trial 2 sex-associated axis.
###############################################################################

rm(list = ls())
gc()

options(stringsAsFactors = FALSE)
options(scipen = 999)

set.seed(260724)

###############################################################################
# 1. REQUIRED PACKAGES
###############################################################################

required_packages <- c(
  "mixOmics",
  "ggplot2",
  "dplyr",
  "tidyr",
  "readr",
  "stringr",
  "pheatmap"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    quietly = TRUE,
    FUN.VALUE = logical(1)
  )
]

if (length(missing_packages) > 0) {
  stop(
    paste0(
      "Missing required packages: ",
      paste(missing_packages, collapse = ", ")
    )
  )
}

###############################################################################
# 2. PATHS
###############################################################################

base_input_dir <- "{{WORKSPACE_ROOT}}"

trial2_dir <- file.path(
  base_input_dir,
  "SexBaseline_Paper1_DESeq2_T2"
)

trial3_dir <- file.path(
  base_input_dir,
  "SexBaseline_Paper1_Trial3"
)

output_dir <- file.path(
  trial3_dir,
  "02_sPLSDA_without_ZP1"
)

tables_dir <- file.path(
  output_dir,
  "01_tables"
)

figures_dir <- file.path(
  output_dir,
  "02_figures"
)

objects_dir <- file.path(
  output_dir,
  "03_objects"
)

logs_dir <- file.path(
  trial3_dir,
  "11_logs_and_session_info"
)

comparison_dir <- file.path(
  trial3_dir,
  "08_comparison_T2_vs_T3"
)

for (directory_path in c(
  output_dir,
  tables_dir,
  figures_dir,
  objects_dir,
  logs_dir,
  comparison_dir
)) {
  dir.create(
    directory_path,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

###############################################################################
# 3. ANALYSIS PARAMETERS
###############################################################################

n_components <- 2

cv_folds <- 5

tuning_repeats <- 50

performance_repeats <- 100

distance_metric <- "max.dist"

performance_measure <- "BER"

keepX_grid <- seq(
  from = 5,
  to = 50,
  by = 5
)

###############################################################################
# 4. HELPER FUNCTIONS
###############################################################################

first_existing_file <- function(candidate_paths) {
  
  candidate_paths <- unique(candidate_paths)
  candidate_paths <- candidate_paths[!is.na(candidate_paths)]
  candidate_paths <- candidate_paths[nzchar(candidate_paths)]
  
  existing_paths <- candidate_paths[file.exists(candidate_paths)]
  
  if (length(existing_paths) == 0) {
    return(NA_character_)
  }
  
  existing_paths[1]
}

recursive_find <- function(
    root_directory,
    filename_pattern,
    ignore_case = TRUE
) {
  
  if (!dir.exists(root_directory)) {
    return(character(0))
  }
  
  list.files(
    path = root_directory,
    pattern = filename_pattern,
    recursive = TRUE,
    full.names = TRUE,
    ignore.case = ignore_case
  )
}

find_first_column <- function(data_object, candidate_names) {
  
  matched_names <- candidate_names[
    candidate_names %in% colnames(data_object)
  ]
  
  if (length(matched_names) == 0) {
    return(NA_character_)
  }
  
  matched_names[1]
}

clean_character <- function(x) {
  
  x <- as.character(x)
  x <- stringr::str_trim(x)
  x[x == ""] <- NA_character_
  
  x
}

safe_numeric <- function(x) {
  
  suppressWarnings(
    as.numeric(
      as.character(x)
    )
  )
}

extract_gene_vector_from_csv <- function(file_path) {
  
  if (
    is.na(file_path) ||
    !file.exists(file_path)
  ) {
    return(character(0))
  }
  
  data_object <- tryCatch(
    readr::read_csv(
      file_path,
      show_col_types = FALSE
    ),
    error = function(e) {
      NULL
    }
  )
  
  if (is.null(data_object)) {
    return(character(0))
  }
  
  data_object <- as.data.frame(
    data_object,
    check.names = FALSE
  )
  
  candidate_gene_columns <- c(
    "Gene",
    "GeneID",
    "gene",
    "gene_id",
    "Feature",
    "feature"
  )
  
  matched_gene_column <- candidate_gene_columns[
    candidate_gene_columns %in% colnames(data_object)
  ]
  
  if (length(matched_gene_column) > 0) {
    
    gene_vector <- clean_character(
      data_object[[matched_gene_column[1]]]
    )
    
  } else {
    
    gene_vector <- clean_character(
      data_object[[1]]
    )
  }
  
  unique(
    gene_vector[
      !is.na(gene_vector)
    ]
  )
}

extract_keepX_choice <- function(tuning_object, ncomp_expected = 2) {
  
  keepX_choice <- tuning_object$choice.keepX
  
  if (is.null(keepX_choice)) {
    stop("tune.splsda did not return choice.keepX.")
  }
  
  keepX_choice <- as.numeric(keepX_choice)
  
  if (length(keepX_choice) < ncomp_expected) {
    
    keepX_choice <- c(
      keepX_choice,
      rep(
        keepX_choice[length(keepX_choice)],
        ncomp_expected - length(keepX_choice)
      )
    )
  }
  
  keepX_choice[seq_len(ncomp_expected)]
}

extract_selected_genes <- function(
    splsda_model,
    component_number
) {
  
  selected_object <- mixOmics::selectVar(
    splsda_model,
    comp = component_number
  )
  
  selected_table <- as.data.frame(
    selected_object$value,
    check.names = FALSE
  )
  
  selected_table$Gene <- rownames(selected_table)
  rownames(selected_table) <- NULL
  
  loading_column <- find_first_column(
    selected_table,
    c(
      "value.var",
      "value",
      "loading",
      "Loading"
    )
  )
  
  if (is.na(loading_column)) {
    
    numeric_columns <- names(selected_table)[
      vapply(
        selected_table,
        is.numeric,
        logical(1)
      )
    ]
    
    if (length(numeric_columns) == 0) {
      stop(
        paste0(
          "No numeric loading column found for component ",
          component_number,
          "."
        )
      )
    }
    
    loading_column <- numeric_columns[1]
  }
  
  selected_table |>
    dplyr::transmute(
      Gene = Gene,
      Component = component_number,
      Loading = safe_numeric(.data[[loading_column]]),
      AbsoluteLoading = abs(Loading),
      Direction = dplyr::case_when(
        Loading > 0 ~ "Positive",
        Loading < 0 ~ "Negative",
        TRUE ~ "Zero"
      )
    ) |>
    dplyr::arrange(
      dplyr::desc(AbsoluteLoading)
    )
}

extract_nb32_vector <- function(
    projection_file,
    target_sample = "ANIMAL_031_TOKEN"
) {
  
  if (
    is.na(projection_file) ||
    !file.exists(projection_file)
  ) {
    return(NULL)
  }
  
  projection_data <- tryCatch(
    readr::read_csv(
      projection_file,
      show_col_types = FALSE
    ),
    error = function(e) {
      NULL
    }
  )
  
  if (is.null(projection_data)) {
    return(NULL)
  }
  
  projection_data <- as.data.frame(
    projection_data,
    check.names = FALSE
  )
  
  first_column_name <- colnames(projection_data)[1]
  
  if (target_sample %in% colnames(projection_data)) {
    
    gene_names <- clean_character(
      projection_data[[first_column_name]]
    )
    
    expression_values <- safe_numeric(
      projection_data[[target_sample]]
    )
    
    names(expression_values) <- gene_names
    
    expression_values <- expression_values[
      !is.na(names(expression_values)) &
        nzchar(names(expression_values))
    ]
    
    return(expression_values)
  }
  
  if (target_sample %in% projection_data[[first_column_name]]) {
    
    target_row <- which(
      projection_data[[first_column_name]] == target_sample
    )[1]
    
    expression_values <- safe_numeric(
      projection_data[target_row, -1, drop = TRUE]
    )
    
    names(expression_values) <- colnames(projection_data)[-1]
    
    return(expression_values)
  }
  
  NULL
}

standardize_with_training <- function(
    training_matrix,
    new_matrix
) {
  
  training_means <- colMeans(
    training_matrix,
    na.rm = TRUE
  )
  
  training_sds <- apply(
    training_matrix,
    2,
    stats::sd,
    na.rm = TRUE
  )
  
  invalid_sd <- (
    !is.finite(training_sds) |
      training_sds == 0
  )
  
  training_sds[invalid_sd] <- 1
  
  scaled_training <- sweep(
    training_matrix,
    2,
    training_means,
    FUN = "-"
  )
  
  scaled_training <- sweep(
    scaled_training,
    2,
    training_sds,
    FUN = "/"
  )
  
  scaled_new <- sweep(
    new_matrix,
    2,
    training_means,
    FUN = "-"
  )
  
  scaled_new <- sweep(
    scaled_new,
    2,
    training_sds,
    FUN = "/"
  )
  
  list(
    scaled_training = scaled_training,
    scaled_new = scaled_new,
    means = training_means,
    sds = training_sds
  )
}

###############################################################################
# 5. LOCATE OFFICIAL TRIAL 2 WGCNA OBJECT
###############################################################################

wgcna_candidate_files <- c(
  file.path(
    trial2_dir,
    "05_WGCNA_sex_axis_ALLGENES",
    "08_objects",
    "T2_04_WGCNA_ALLGENES_SINGLEBLOCK_complete_object.rds"
  ),
  recursive_find(
    root_directory = trial2_dir,
    filename_pattern = "T2_04.*WGCNA.*complete.*object.*\\.rds$"
  )
)

wgcna_object_file <- first_existing_file(
  wgcna_candidate_files
)

if (is.na(wgcna_object_file)) {
  stop(
    paste0(
      "Official Trial 2 WGCNA object not found inside:\n",
      trial2_dir
    )
  )
}

wgcna_object <- readRDS(
  wgcna_object_file
)

required_object_fields <- c(
  "expression_matrix",
  "metadata_scores"
)

missing_object_fields <- required_object_fields[
  !required_object_fields %in% names(wgcna_object)
]

if (length(missing_object_fields) > 0) {
  stop(
    paste0(
      "Missing WGCNA object fields: ",
      paste(missing_object_fields, collapse = ", ")
    )
  )
}

###############################################################################
# 6. LOAD AND ALIGN EXPRESSION MATRIX AND METADATA
###############################################################################

expression_matrix <- as.matrix(
  wgcna_object$expression_matrix
)

metadata_scores <- as.data.frame(
  wgcna_object$metadata_scores,
  check.names = FALSE
)

sample_column <- find_first_column(
  metadata_scores,
  c(
    "Sample",
    "sample",
    "SampleID",
    "Sample_ID",
    "ID"
  )
)

if (is.na(sample_column)) {
  
  if (
    !is.null(rownames(metadata_scores)) &&
    all(nzchar(rownames(metadata_scores)))
  ) {
    
    metadata_scores$Sample <- rownames(metadata_scores)
    sample_column <- "Sample"
    
  } else {
    
    stop(
      "No sample identifier found in metadata_scores."
    )
  }
}

metadata_scores$Sample <- clean_character(
  metadata_scores[[sample_column]]
)

row_overlap <- sum(
  rownames(expression_matrix) %in% metadata_scores$Sample
)

column_overlap <- sum(
  colnames(expression_matrix) %in% metadata_scores$Sample
)

if (column_overlap > row_overlap) {
  expression_matrix <- t(expression_matrix)
}

sample_overlap <- base::intersect(
  rownames(expression_matrix),
  metadata_scores$Sample
)

if (length(sample_overlap) == 0) {
  stop(
    "No sample overlap between expression_matrix and metadata_scores."
  )
}

expression_matrix <- expression_matrix[
  sample_overlap,
  ,
  drop = FALSE
]

metadata_scores <- metadata_scores |>
  dplyr::filter(
    Sample %in% sample_overlap
  ) |>
  dplyr::mutate(
    SampleOrder = match(
      Sample,
      sample_overlap
    )
  ) |>
  dplyr::arrange(
    SampleOrder
  ) |>
  dplyr::select(
    -SampleOrder
  )

if (!identical(
  rownames(expression_matrix),
  metadata_scores$Sample
)) {
  stop(
    "Expression matrix and metadata alignment failed."
  )
}

###############################################################################
# 7. STANDARDIZE METADATA
###############################################################################

sex_column <- find_first_column(
  metadata_scores,
  c(
    "Sex",
    "sex"
  )
)

site_column <- find_first_column(
  metadata_scores,
  c(
    "Site",
    "site",
    "Origin"
  )
)

maturity_column <- find_first_column(
  metadata_scores,
  c(
    "Maturity",
    "maturity",
    "MaturityStage"
  )
)

tl_column <- find_first_column(
  metadata_scores,
  c(
    "TL",
    "TotalLength",
    "Total_Length",
    "Total.length"
  )
)

weight_column <- find_first_column(
  metadata_scores,
  c(
    "Weight",
    "weight",
    "BodyWeight",
    "Body_Weight"
  )
)

if (is.na(sex_column)) {
  stop("Sex column not found.")
}

if (is.na(site_column)) {
  stop("Site column not found.")
}

metadata_clean <- metadata_scores |>
  dplyr::transmute(
    Sample = Sample,
    Sex = clean_character(.data[[sex_column]]),
    Site = clean_character(.data[[site_column]]),
    Maturity = if (
      is.na(maturity_column)
    ) {
      NA_character_
    } else {
      clean_character(.data[[maturity_column]])
    },
    TL = if (
      is.na(tl_column)
    ) {
      NA_real_
    } else {
      safe_numeric(.data[[tl_column]])
    },
    Weight = if (
      is.na(weight_column)
    ) {
      NA_real_
    } else {
      safe_numeric(.data[[weight_column]])
    }
  )

metadata_clean$Sex <- dplyr::case_when(
  stringr::str_to_lower(metadata_clean$Sex) %in% c(
    "female",
    "f"
  ) ~ "Female",
  stringr::str_to_lower(metadata_clean$Sex) %in% c(
    "male",
    "m"
  ) ~ "Male",
  TRUE ~ metadata_clean$Sex
)

metadata_clean$Maturity <- dplyr::case_when(
  stringr::str_to_lower(metadata_clean$Maturity) == "juvenile" ~ "Juvenile",
  stringr::str_to_lower(metadata_clean$Maturity) %in% c(
    "sub-adult",
    "subadult",
    "sub adult"
  ) ~ "Sub-adult",
  stringr::str_to_lower(metadata_clean$Maturity) == "adult" ~ "Adult",
  TRUE ~ metadata_clean$Maturity
)

metadata_clean$Sex <- factor(
  metadata_clean$Sex,
  levels = c(
    "Female",
    "Male"
  )
)

metadata_clean$Site <- factor(
  metadata_clean$Site
)

metadata_clean$Maturity <- factor(
  metadata_clean$Maturity,
  levels = c(
    "Juvenile",
    "Sub-adult",
    "Adult"
  )
)

###############################################################################
# 8. DEFINE TRAINING SET
###############################################################################

known_sex_rows <- (
  !is.na(metadata_clean$Sex) &
    metadata_clean$Sex %in% c(
      "Female",
      "Male"
    )
)

training_metadata <- metadata_clean[
  known_sex_rows,
  ,
  drop = FALSE
]

training_expression <- expression_matrix[
  known_sex_rows,
  ,
  drop = FALSE
]

if (nrow(training_metadata) != 48) {
  warning(
    paste0(
      "Expected 48 known-sex wild samples, but found ",
      nrow(training_metadata),
      "."
    )
  )
}

if (!identical(
  rownames(training_expression),
  training_metadata$Sample
)) {
  stop(
    "Training expression and metadata are not aligned."
  )
}

###############################################################################
# 9. REMOVE ZP1 BEFORE ANY sPLS-DA ANALYSIS
###############################################################################

gene_names <- colnames(training_expression)

zp1_columns <- which(
  toupper(gene_names) == "ZP1"
)

if (length(zp1_columns) == 0) {
  
  zp1_columns <- which(
    stringr::str_detect(
      toupper(gene_names),
      "(^|[^A-Z0-9])ZP1([^A-Z0-9]|$)"
    )
  )
}

if (length(zp1_columns) == 0) {
  stop(
    "ZP1 was not found in the expression matrix."
  )
}

if (length(zp1_columns) > 1) {
  stop(
    paste0(
      "More than one possible ZP1 column was found: ",
      paste(
        gene_names[zp1_columns],
        collapse = ", "
      )
    )
  )
}

zp1_removed_name <- gene_names[zp1_columns]

training_expression_no_zp1 <- training_expression[
  ,
  -zp1_columns,
  drop = FALSE
]

if (
  any(
    toupper(
      colnames(training_expression_no_zp1)
    ) == "ZP1"
  )
) {
  stop(
    "ZP1 remains in the matrix after exclusion."
  )
}

###############################################################################
# 10. REMOVE INVALID OR ZERO-VARIANCE GENES
###############################################################################

gene_variances <- apply(
  training_expression_no_zp1,
  2,
  stats::var,
  na.rm = TRUE
)

eligible_gene_mask <- (
  is.finite(gene_variances) &
    gene_variances > 0
)

training_expression_filtered <- training_expression_no_zp1[
  ,
  eligible_gene_mask,
  drop = FALSE
]

if (ncol(training_expression_filtered) < 50) {
  stop(
    "Fewer than 50 eligible genes remained after filtering."
  )
}

###############################################################################
# 11. SCALE EXPRESSION MATRIX
###############################################################################

X_raw <- as.matrix(
  training_expression_filtered
)

X <- scale(
  X_raw,
  center = TRUE,
  scale = TRUE
)

X <- as.matrix(X)

if (any(!is.finite(X))) {
  stop(
    "Scaled expression matrix contains non-finite values."
  )
}

Y <- droplevels(
  training_metadata$Sex
)

names(Y) <- training_metadata$Sample

###############################################################################
# 12. SAVE TRAINING INPUT SUMMARY
###############################################################################

training_summary <- data.frame(
  Parameter = c(
    "Training samples",
    "Female samples",
    "Male samples",
    "Genes before ZP1 exclusion",
    "ZP1 column removed",
    "Genes after ZP1 exclusion",
    "Eligible non-zero-variance genes",
    "Number of components",
    "CV folds",
    "Tuning repeats",
    "Performance repeats",
    "Distance",
    "Measure"
  ),
  Value = c(
    nrow(training_metadata),
    sum(Y == "Female"),
    sum(Y == "Male"),
    ncol(training_expression),
    zp1_removed_name,
    ncol(training_expression_no_zp1),
    ncol(X),
    n_components,
    cv_folds,
    tuning_repeats,
    performance_repeats,
    distance_metric,
    performance_measure
  ),
  stringsAsFactors = FALSE
)

readr::write_csv(
  training_summary,
  file.path(
    tables_dir,
    "T3_02_training_input_summary.csv"
  )
)

###############################################################################
# 13. TUNE sPLS-DA WITHOUT ZP1
###############################################################################

set.seed(260724)

tuning_result <- mixOmics::tune.splsda(
  X = X,
  Y = Y,
  ncomp = n_components,
  test.keepX = keepX_grid,
  validation = "Mfold",
  folds = cv_folds,
  nrepeat = tuning_repeats,
  dist = distance_metric,
  measure = performance_measure,
  progressBar = TRUE
)

chosen_keepX <- extract_keepX_choice(
  tuning_object = tuning_result,
  ncomp_expected = n_components
)

chosen_keepX_table <- data.frame(
  Component = seq_len(n_components),
  SelectedKeepX = chosen_keepX,
  stringsAsFactors = FALSE
)

readr::write_csv(
  chosen_keepX_table,
  file.path(
    tables_dir,
    "T3_02_tuned_keepX_without_ZP1.csv"
  )
)

###############################################################################
# 14. FIT FINAL sPLS-DA MODEL WITHOUT ZP1
###############################################################################

final_splsda_model <- mixOmics::splsda(
  X = X,
  Y = Y,
  ncomp = n_components,
  keepX = chosen_keepX
)

###############################################################################
# 15. EXTRACT SAMPLE SCORES
###############################################################################

variates_X <- as.matrix(
  final_splsda_model$variates$X
)

score_table <- data.frame(
  Sample = rownames(variates_X),
  Component1 = variates_X[, 1],
  Component2 = variates_X[, 2],
  stringsAsFactors = FALSE
)

score_table <- score_table |>
  dplyr::left_join(
    training_metadata,
    by = "Sample"
  )

readr::write_csv(
  score_table |>
    dplyr::mutate(
      Sex = as.character(Sex),
      Site = as.character(Site),
      Maturity = as.character(Maturity)
    ),
  file.path(
    tables_dir,
    "T3_02_sPLSDA_scores_without_ZP1.csv"
  )
)

###############################################################################
# 16. EXTRACT SELECTED GENES AND LOADINGS
###############################################################################

component_1_genes <- extract_selected_genes(
  splsda_model = final_splsda_model,
  component_number = 1
)

component_2_genes <- extract_selected_genes(
  splsda_model = final_splsda_model,
  component_number = 2
)

selected_gene_loadings <- dplyr::bind_rows(
  component_1_genes,
  component_2_genes
)

selected_gene_union <- unique(
  selected_gene_loadings$Gene
)

selected_gene_union_table <- data.frame(
  Gene = selected_gene_union,
  SelectedComponent1 = selected_gene_union %in% component_1_genes$Gene,
  SelectedComponent2 = selected_gene_union %in% component_2_genes$Gene,
  stringsAsFactors = FALSE
)

readr::write_csv(
  component_1_genes,
  file.path(
    tables_dir,
    "T3_02_component1_selected_genes_without_ZP1.csv"
  )
)

readr::write_csv(
  component_2_genes,
  file.path(
    tables_dir,
    "T3_02_component2_selected_genes_without_ZP1.csv"
  )
)

readr::write_csv(
  selected_gene_loadings,
  file.path(
    tables_dir,
    "T3_02_all_selected_gene_loadings_without_ZP1.csv"
  )
)

readr::write_csv(
  selected_gene_union_table,
  file.path(
    tables_dir,
    "T3_02_selected_genes_union_without_ZP1.csv"
  )
)

###############################################################################
# 17. REPEATED INTERNAL PERFORMANCE ASSESSMENT
###############################################################################

set.seed(260724)

performance_result <- mixOmics::perf(
  final_splsda_model,
  validation = "Mfold",
  folds = cv_folds,
  nrepeat = performance_repeats,
  dist = distance_metric,
  progressBar = TRUE
)

saveRDS(
  performance_result,
  file.path(
    objects_dir,
    "T3_02_sPLSDA_performance_without_ZP1.rds"
  )
)

capture.output(
  performance_result,
  file = file.path(
    tables_dir,
    "T3_02_sPLSDA_performance_summary_without_ZP1.txt"
  )
)

###############################################################################
# 18. COMPARE WITH TRIAL 2 ORIGINAL sPLS-DA PANEL
###############################################################################

trial2_splsda_candidate_files <- c(
  file.path(
    trial2_dir,
    "04_sPLSDA_sex_axis",
    "07_final_outputs",
    "final_sPLSDA_selected_genes_union.csv"
  ),
  file.path(
    trial2_dir,
    "04_sPLSDA_sex_axis",
    "07_final_outputs",
    "tuned_restricted_max50_selected_genes_union.csv"
  ),
  recursive_find(
    root_directory = trial2_dir,
    filename_pattern = "selected_genes_union.*\\.csv$"
  )
)

trial2_splsda_gene_file <- first_existing_file(
  trial2_splsda_candidate_files
)

trial2_selected_genes <- extract_gene_vector_from_csv(
  trial2_splsda_gene_file
)

trial2_trial3_comparison <- data.frame(
  Gene = sort(
    unique(
      c(
        trial2_selected_genes,
        selected_gene_union
      )
    )
  ),
  stringsAsFactors = FALSE
)

trial2_trial3_comparison$SelectedTrial2 <- (
  trial2_trial3_comparison$Gene %in%
    trial2_selected_genes
)

trial2_trial3_comparison$SelectedTrial3_without_ZP1 <- (
  trial2_trial3_comparison$Gene %in%
    selected_gene_union
)

trial2_trial3_comparison$SelectionStatus <- dplyr::case_when(
  trial2_trial3_comparison$SelectedTrial2 &
    trial2_trial3_comparison$SelectedTrial3_without_ZP1 ~ "Shared",
  trial2_trial3_comparison$SelectedTrial2 ~ "Trial2_only",
  trial2_trial3_comparison$SelectedTrial3_without_ZP1 ~ "Trial3_only",
  TRUE ~ "Neither"
)

comparison_summary <- data.frame(
  Metric = c(
    "Trial 2 selected genes",
    "Trial 3 selected genes without ZP1",
    "Shared genes",
    "Trial 2 only",
    "Trial 3 only",
    "Jaccard similarity"
  ),
  Value = c(
    length(trial2_selected_genes),
    length(selected_gene_union),
    length(
      base::intersect(
        trial2_selected_genes,
        selected_gene_union
      )
    ),
    length(
      base::setdiff(
        trial2_selected_genes,
        selected_gene_union
      )
    ),
    length(
      base::setdiff(
        selected_gene_union,
        trial2_selected_genes
      )
    ),
    if (
      length(
        base::union(
          trial2_selected_genes,
          selected_gene_union
        )
      ) == 0
    ) {
      NA_real_
    } else {
      length(
        base::intersect(
          trial2_selected_genes,
          selected_gene_union
        )
      ) /
        length(
          base::union(
            trial2_selected_genes,
            selected_gene_union
          )
        )
    }
  ),
  stringsAsFactors = FALSE
)

readr::write_csv(
  trial2_trial3_comparison,
  file.path(
    comparison_dir,
    "T3_02_Trial2_vs_Trial3_sPLSDA_gene_comparison.csv"
  )
)

readr::write_csv(
  comparison_summary,
  file.path(
    comparison_dir,
    "T3_02_Trial2_vs_Trial3_sPLSDA_summary.csv"
  )
)

###############################################################################
# 19. FIGURE 1 — sPLS-DA SCORES WITHOUT ZP1
#
# Site uses color because there are more than six sites.
# Sex uses shape.
###############################################################################

plot_scores <- ggplot2::ggplot(
  score_table,
  ggplot2::aes(
    x = Component1,
    y = Component2,
    color = Site,
    shape = Sex
  )
) +
  ggplot2::geom_hline(
    yintercept = 0,
    linetype = "dotted"
  ) +
  ggplot2::geom_vline(
    xintercept = 0,
    linetype = "dotted"
  ) +
  ggplot2::stat_ellipse(
    ggplot2::aes(
      group = Sex,
      linetype = Sex
    ),
    color = "black",
    type = "norm",
    level = 0.80,
    linewidth = 0.7,
    show.legend = FALSE
  ) +
  ggplot2::geom_point(
    size = 3,
    alpha = 0.90
  ) +
  ggplot2::labs(
    title = "sPLS-DA sex-associated scores after excluding ZP1",
    subtitle = paste0(
      "Final keepX: component 1 = ",
      chosen_keepX[1],
      "; component 2 = ",
      chosen_keepX[2]
    ),
    x = "sPLS-DA component 1",
    y = "sPLS-DA component 2",
    color = "Site",
    shape = "Sex",
    linetype = "Sex"
  ) +
  ggplot2::theme_bw(base_size = 12) +
  ggplot2::theme(
    legend.position = "right",
    plot.title = ggplot2::element_text(
      face = "bold"
    )
  )

ggplot2::ggsave(
  filename = file.path(
    figures_dir,
    "T3_02_Figure01_sPLSDA_scores_without_ZP1.pdf"
  ),
  plot = plot_scores,
  width = 8.5,
  height = 6.5
)

ggplot2::ggsave(
  filename = file.path(
    figures_dir,
    "T3_02_Figure01_sPLSDA_scores_without_ZP1.png"
  ),
  plot = plot_scores,
  width = 8.5,
  height = 6.5,
  dpi = 300
)

###############################################################################
# 20. FIGURE 2 — COMPONENT 1 LOADINGS
###############################################################################

component_1_plot_data <- component_1_genes |>
  dplyr::mutate(
    Gene = factor(
      Gene,
      levels = Gene[
        order(Loading)
      ]
    )
  )

plot_component_1_loadings <- ggplot2::ggplot(
  component_1_plot_data,
  ggplot2::aes(
    x = Gene,
    y = Loading,
    fill = Direction
  )
) +
  ggplot2::geom_col() +
  ggplot2::coord_flip() +
  ggplot2::labs(
    title = "Component 1 selected genes after excluding ZP1",
    x = NULL,
    y = "sPLS-DA loading",
    fill = "Direction"
  ) +
  ggplot2::theme_bw(base_size = 11) +
  ggplot2::theme(
    legend.position = "bottom",
    plot.title = ggplot2::element_text(
      face = "bold"
    )
  )

ggplot2::ggsave(
  filename = file.path(
    figures_dir,
    "T3_02_Figure02_component1_loadings_without_ZP1.pdf"
  ),
  plot = plot_component_1_loadings,
  width = 8,
  height = max(
    5,
    0.25 * nrow(component_1_plot_data)
  )
)

ggplot2::ggsave(
  filename = file.path(
    figures_dir,
    "T3_02_Figure02_component1_loadings_without_ZP1.png"
  ),
  plot = plot_component_1_loadings,
  width = 8,
  height = max(
    5,
    0.25 * nrow(component_1_plot_data)
  ),
  dpi = 300
)

###############################################################################
# 21. FIGURE 3 — COMPONENT 2 LOADINGS
###############################################################################

component_2_plot_data <- component_2_genes |>
  dplyr::mutate(
    Gene = factor(
      Gene,
      levels = Gene[
        order(Loading)
      ]
    )
  )

plot_component_2_loadings <- ggplot2::ggplot(
  component_2_plot_data,
  ggplot2::aes(
    x = Gene,
    y = Loading,
    fill = Direction
  )
) +
  ggplot2::geom_col() +
  ggplot2::coord_flip() +
  ggplot2::labs(
    title = "Component 2 selected genes after excluding ZP1",
    x = NULL,
    y = "sPLS-DA loading",
    fill = "Direction"
  ) +
  ggplot2::theme_bw(base_size = 11) +
  ggplot2::theme(
    legend.position = "bottom",
    plot.title = ggplot2::element_text(
      face = "bold"
    )
  )

ggplot2::ggsave(
  filename = file.path(
    figures_dir,
    "T3_02_Figure03_component2_loadings_without_ZP1.pdf"
  ),
  plot = plot_component_2_loadings,
  width = 8,
  height = max(
    5,
    0.25 * nrow(component_2_plot_data)
  )
)

ggplot2::ggsave(
  filename = file.path(
    figures_dir,
    "T3_02_Figure03_component2_loadings_without_ZP1.png"
  ),
  plot = plot_component_2_loadings,
  width = 8,
  height = max(
    5,
    0.25 * nrow(component_2_plot_data)
  ),
  dpi = 300
)

###############################################################################
# 22. FIGURE 4 — SELECTED GENE HEATMAP
###############################################################################

heatmap_gene_order <- unique(
  selected_gene_loadings |>
    dplyr::arrange(
      Component,
      dplyr::desc(AbsoluteLoading)
    ) |>
    dplyr::pull(
      Gene
    )
)

heatmap_matrix <- X[
  ,
  heatmap_gene_order,
  drop = FALSE
]

heatmap_matrix <- t(
  heatmap_matrix
)

heatmap_annotation <- training_metadata |>
  dplyr::select(
    Sample,
    Sex,
    Site,
    Maturity
  ) |>
  dplyr::mutate(
    Sex = as.character(Sex),
    Site = as.character(Site),
    Maturity = as.character(Maturity)
  ) |>
  as.data.frame()

rownames(heatmap_annotation) <- heatmap_annotation$Sample

heatmap_annotation$Sample <- NULL

heatmap_annotation <- heatmap_annotation[
  colnames(heatmap_matrix),
  ,
  drop = FALSE
]

pdf(
  file = file.path(
    figures_dir,
    "T3_02_Figure04_selected_gene_heatmap_without_ZP1.pdf"
  ),
  width = 12,
  height = max(
    7,
    0.22 * nrow(heatmap_matrix)
  )
)

pheatmap::pheatmap(
  mat = heatmap_matrix,
  annotation_col = heatmap_annotation,
  scale = "none",
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize_row = 8,
  fontsize_col = 7,
  border_color = NA,
  main = "Selected sPLS-DA genes after excluding ZP1"
)

grDevices::dev.off()

png(
  filename = file.path(
    figures_dir,
    "T3_02_Figure04_selected_gene_heatmap_without_ZP1.png"
  ),
  width = 3600,
  height = max(
    2400,
    85 * nrow(heatmap_matrix)
  ),
  res = 300
)

pheatmap::pheatmap(
  mat = heatmap_matrix,
  annotation_col = heatmap_annotation,
  scale = "none",
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize_row = 8,
  fontsize_col = 7,
  border_color = NA,
  main = "Selected sPLS-DA genes after excluding ZP1"
)

grDevices::dev.off()

###############################################################################
# 23. OPTIONAL ANIMAL_031_TOKEN POST HOC PROJECTION
###############################################################################

nb32_candidate_files <- c(
  recursive_find(
    root_directory = trial2_dir,
    filename_pattern = "RLOG.*ANIMAL_031_TOKEN.*projection.*\\.csv$"
  ),
  recursive_find(
    root_directory = trial2_dir,
    filename_pattern = "ANIMAL_031_TOKEN.*projection.*\\.csv$"
  )
)

nb32_projection_file <- first_existing_file(
  nb32_candidate_files
)

nb32_projection_table <- data.frame()

nb32_expression_vector <- extract_nb32_vector(
  projection_file = nb32_projection_file,
  target_sample = "ANIMAL_031_TOKEN"
)

if (!is.null(nb32_expression_vector)) {
  
  required_projection_genes <- colnames(
    training_expression_filtered
  )
  
  available_projection_genes <- base::intersect(
    required_projection_genes,
    names(nb32_expression_vector)
  )
  
  missing_projection_genes <- base::setdiff(
    required_projection_genes,
    names(nb32_expression_vector)
  )
  
  if (length(missing_projection_genes) == 0) {
    
    nb32_matrix_raw <- matrix(
      nb32_expression_vector[
        required_projection_genes
      ],
      nrow = 1
    )
    
    colnames(nb32_matrix_raw) <- required_projection_genes
    rownames(nb32_matrix_raw) <- "ANIMAL_031_TOKEN"
    
    standardized_objects <- standardize_with_training(
      training_matrix = X_raw,
      new_matrix = nb32_matrix_raw
    )
    
    X_projection_training <- standardized_objects$scaled_training
    X_projection_nb32 <- standardized_objects$scaled_new
    
    projection_model <- mixOmics::splsda(
      X = X_projection_training,
      Y = Y,
      ncomp = n_components,
      keepX = chosen_keepX
    )
    
    nb32_prediction <- predict(
      projection_model,
      newdata = X_projection_nb32,
      dist = distance_metric
    )
    
    nb32_variates <- as.matrix(
      nb32_prediction$variates
    )
    
    predicted_class_matrix <- nb32_prediction$class[[distance_metric]]
    
    nb32_projection_table <- data.frame(
      Sample = "ANIMAL_031_TOKEN",
      Component1 = nb32_variates[1, 1],
      Component2 = nb32_variates[1, 2],
      PredictedClass_Component1 = as.character(
        predicted_class_matrix[1, 1]
      ),
      PredictedClass_Component2 = as.character(
        predicted_class_matrix[1, 2]
      ),
      ZP1Excluded = TRUE,
      stringsAsFactors = FALSE
    )
    
    readr::write_csv(
      nb32_projection_table,
      file.path(
        tables_dir,
        "T3_02_ANIMAL_031_TOKEN_projection_without_ZP1.csv"
      )
    )
    
    score_table_with_nb32 <- score_table |>
      dplyr::select(
        Sample,
        Component1,
        Component2,
        Sex,
        Site,
        Maturity
      ) |>
      dplyr::mutate(
        DatasetRole = "Known-sex training"
      )
    
    nb32_plot_row <- data.frame(
      Sample = "ANIMAL_031_TOKEN",
      Component1 = nb32_projection_table$Component1,
      Component2 = nb32_projection_table$Component2,
      Sex = factor(
        NA_character_,
        levels = levels(training_metadata$Sex)
      ),
      Site = factor(
        "NB",
        levels = union(
          levels(training_metadata$Site),
          "NB"
        )
      ),
      Maturity = factor(
        "Juvenile",
        levels = levels(training_metadata$Maturity)
      ),
      DatasetRole = "ANIMAL_031_TOKEN post hoc",
      stringsAsFactors = FALSE
    )
    
    score_table_with_nb32$Site <- factor(
      score_table_with_nb32$Site,
      levels = levels(nb32_plot_row$Site)
    )
    
    score_table_with_nb32 <- dplyr::bind_rows(
      score_table_with_nb32,
      nb32_plot_row
    )
    
    plot_scores_nb32 <- ggplot2::ggplot() +
      ggplot2::geom_hline(
        yintercept = 0,
        linetype = "dotted"
      ) +
      ggplot2::geom_vline(
        xintercept = 0,
        linetype = "dotted"
      ) +
      ggplot2::geom_point(
        data = score_table_with_nb32 |>
          dplyr::filter(
            DatasetRole == "Known-sex training"
          ),
        ggplot2::aes(
          x = Component1,
          y = Component2,
          color = Site,
          shape = Sex
        ),
        size = 3,
        alpha = 0.85
      ) +
      ggplot2::geom_point(
        data = score_table_with_nb32 |>
          dplyr::filter(
            DatasetRole == "ANIMAL_031_TOKEN post hoc"
          ),
        ggplot2::aes(
          x = Component1,
          y = Component2
        ),
        shape = 8,
        size = 5,
        stroke = 1.2
      ) +
      ggplot2::geom_text(
        data = score_table_with_nb32 |>
          dplyr::filter(
            DatasetRole == "ANIMAL_031_TOKEN post hoc"
          ),
        ggplot2::aes(
          x = Component1,
          y = Component2,
          label = Sample
        ),
        nudge_y = 0.15,
        fontface = "bold"
      ) +
      ggplot2::labs(
        title = "ANIMAL_031_TOKEN post hoc projection into the ZP1-excluded sPLS-DA space",
        subtitle = paste0(
          "Predicted class on component 2: ",
          nb32_projection_table$PredictedClass_Component2
        ),
        x = "sPLS-DA component 1",
        y = "sPLS-DA component 2",
        color = "Site",
        shape = "Sex"
      ) +
      ggplot2::theme_bw(base_size = 12) +
      ggplot2::theme(
        legend.position = "right",
        plot.title = ggplot2::element_text(
          face = "bold"
        )
      )
    
    ggplot2::ggsave(
      filename = file.path(
        figures_dir,
        "T3_02_Figure05_ANIMAL_031_TOKEN_projection_without_ZP1.pdf"
      ),
      plot = plot_scores_nb32,
      width = 8.5,
      height = 6.5
    )
    
    ggplot2::ggsave(
      filename = file.path(
        figures_dir,
        "T3_02_Figure05_ANIMAL_031_TOKEN_projection_without_ZP1.png"
      ),
      plot = plot_scores_nb32,
      width = 8.5,
      height = 6.5,
      dpi = 300
    )
    
  } else {
    
    missing_projection_table <- data.frame(
      Gene = missing_projection_genes,
      stringsAsFactors = FALSE
    )
    
    readr::write_csv(
      missing_projection_table,
      file.path(
        tables_dir,
        "T3_02_ANIMAL_031_TOKEN_missing_projection_genes.csv"
      )
    )
    
    warning(
      paste0(
        "ANIMAL_031_TOKEN projection skipped because ",
        length(missing_projection_genes),
        " required genes were absent."
      )
    )
  }
}

###############################################################################
# 24. SAVE COMPLETE OBJECT
###############################################################################

t3_02_complete_object <- list(
  script = "T3_02_sPLSDA_without_ZP1.R",
  trial2_wgcna_object_file = wgcna_object_file,
  trial2_splsda_gene_file = trial2_splsda_gene_file,
  nb32_projection_file = nb32_projection_file,
  zp1_removed_name = zp1_removed_name,
  parameters = list(
    n_components = n_components,
    cv_folds = cv_folds,
    tuning_repeats = tuning_repeats,
    performance_repeats = performance_repeats,
    distance_metric = distance_metric,
    performance_measure = performance_measure,
    keepX_grid = keepX_grid
  ),
  training_metadata = training_metadata,
  training_expression_raw = X_raw,
  training_expression_scaled = X,
  outcome = Y,
  tuning_result = tuning_result,
  chosen_keepX = chosen_keepX,
  final_splsda_model = final_splsda_model,
  score_table = score_table,
  component_1_genes = component_1_genes,
  component_2_genes = component_2_genes,
  selected_gene_loadings = selected_gene_loadings,
  selected_gene_union = selected_gene_union,
  performance_result = performance_result,
  trial2_selected_genes = trial2_selected_genes,
  trial2_trial3_comparison = trial2_trial3_comparison,
  comparison_summary = comparison_summary,
  nb32_projection = nb32_projection_table
)

saveRDS(
  t3_02_complete_object,
  file.path(
    objects_dir,
    "T3_02_sPLSDA_without_ZP1_complete_object.rds"
  )
)

###############################################################################
# 25. WRITE INTERPRETATION README
###############################################################################

shared_gene_count <- length(
  base::intersect(
    trial2_selected_genes,
    selected_gene_union
  )
)

trial3_only_count <- length(
  base::setdiff(
    selected_gene_union,
    trial2_selected_genes
  )
)

readme_lines <- c(
  "T3_02 sPLS-DA WITHOUT ZP1",
  "",
  paste0(
    "Training samples: ",
    nrow(training_metadata)
  ),
  paste0(
    "Genes used after removing ZP1 and filtering: ",
    ncol(X)
  ),
  paste0(
    "Final keepX: ",
    paste(chosen_keepX, collapse = ", ")
  ),
  paste0(
    "Selected gene union without ZP1: ",
    length(selected_gene_union)
  ),
  paste0(
    "Shared genes with Trial 2: ",
    shared_gene_count
  ),
  paste0(
    "Trial 3-only genes: ",
    trial3_only_count
  ),
  "",
  "Interpretation rules:",
  "- Persistence of separation suggests that the sex-associated axis is not",
  "  exclusively dependent on ZP1.",
  "- Reduced separation suggests that ZP1 contributes substantially but is",
  "  not necessarily the only informative feature.",
  "- Collapse of separation would indicate that ZP1 or its correlated program",
  "  dominates the original multivariate signature.",
  "- ANIMAL_031_TOKEN remains post hoc and is not part of model validation.",
  "- This repeated M-fold assessment is internal exploratory evaluation.",
  "",
  paste0(
    "Created: ",
    format(
      Sys.time(),
      "%Y-%m-%d %H:%M:%S"
    )
  )
)

writeLines(
  readme_lines,
  file.path(
    output_dir,
    "README_T3_02_sPLSDA_without_ZP1.txt"
  )
)

###############################################################################
# 26. UPDATE TRIAL 3 ANALYTICAL PLAN
###############################################################################

analytical_plan_file <- file.path(
  trial3_dir,
  "00_inputs_and_design",
  "T3_analytical_plan.csv"
)

if (file.exists(analytical_plan_file)) {
  
  analytical_plan <- readr::read_csv(
    analytical_plan_file,
    show_col_types = FALSE
  )
  
  analytical_plan <- analytical_plan |>
    dplyr::mutate(
      Status = dplyr::case_when(
        Step == "T3_02" ~ "Completed",
        TRUE ~ Status
      )
    )
  
  readr::write_csv(
    analytical_plan,
    analytical_plan_file
  )
}

###############################################################################
# 27. SESSION INFORMATION
###############################################################################

capture.output(
  sessionInfo(),
  file = file.path(
    logs_dir,
    "T3_02_sessionInfo.txt"
  )
)

###############################################################################
# 28. FINAL CONSOLE SUMMARY
###############################################################################

cat("\n")
cat("============================================================\n")
cat("T3_02 sPLS-DA WITHOUT ZP1 COMPLETED\n")
cat("============================================================\n")

cat("Training samples:\n")
cat(nrow(training_metadata), "\n\n")

cat("ZP1 column removed:\n")
cat(zp1_removed_name, "\n\n")

cat("Eligible genes after removing ZP1:\n")
cat(ncol(X), "\n\n")

cat("Chosen keepX:\n")
cat(
  paste(chosen_keepX, collapse = ", "),
  "\n\n"
)

cat("Selected gene union without ZP1:\n")
cat(length(selected_gene_union), "\n\n")

cat("Shared genes with Trial 2:\n")
cat(shared_gene_count, "\n\n")

cat("Trial 3-only selected genes:\n")
cat(trial3_only_count, "\n\n")

cat("ANIMAL_031_TOKEN projection status:\n")

if (nrow(nb32_projection_table) > 0) {
  
  cat(
    "Completed. Predicted component-2 class: ",
    nb32_projection_table$PredictedClass_Component2,
    "\n\n"
  )
  
} else {
  
  cat(
    "Not completed or projection input unavailable.\n\n"
  )
}

cat("Main output directory:\n")
cat(output_dir, "\n\n")

cat("Complete object:\n")
cat(
  file.path(
    objects_dir,
    "T3_02_sPLSDA_without_ZP1_complete_object.rds"
  ),
  "\n\n"
)

cat("Next analytical step:\n")
cat("Compare Trial 2 and Trial 3 separation before proceeding to glmnet.\n")
cat("============================================================\n")