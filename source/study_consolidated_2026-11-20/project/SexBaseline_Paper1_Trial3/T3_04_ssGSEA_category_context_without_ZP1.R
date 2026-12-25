# ==============================================================================
# T3_04_ssGSEA_category_context_without_ZP1.R
# SexBaseline Paper 1 — Trial 3
#
# OBJECTIVE
# ---------
# Recalculate and interpret category-level and pathway-level ssGSEA context
# using the ZP1-excluded sPLS-DA axes from Trial 3.
#
# PRIMARY QUESTIONS
# -----------------
# 1. Do category-level ssGSEA scores differ by Sex after controlling for Site?
#
#      CategoryScore ~ Site + Sex
#
# 2. Which categories are associated with the ZP1-excluded sPLS-DA axes?
#
#      CategoryScore ~ Site + T3_sPLSDA_comp1
#      CategoryScore ~ Site + T3_sPLSDA_comp2
#
# 3. Which categories are associated with WGCNA modules represented by the
#    ZP1-excluded signature?
#
#      CategoryScore ~ Site + ModuleEigengene
#
# 4. Which individual pathways are associated with the ZP1-excluded axes?
#
#      PathwayScore ~ Site + T3_sPLSDA_comp1
#      PathwayScore ~ Site + T3_sPLSDA_comp2
#
# 5. How stable are category- and pathway-level results between Trial 2 and
#    Trial 3?
#
# IMPORTANT
# ---------
# - Only the 48 wild known-sex individuals are used for inference.
# - ANIMAL_031_TOKEN is excluded from all statistical models.
# - Site is treated as a confounder.
# - Maturity, TL and Weight are not included.
# - The exact Trial 2 MSigDB gene sets are reused.
# - The expression matrix is the official WGCNA expression matrix.
# - Trial 3 uses sPLS-DA components calculated after excluding ZP1.
# ==============================================================================


# ------------------------------------------------------------------------------
# A. CLEAN SESSION
# ------------------------------------------------------------------------------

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


# ------------------------------------------------------------------------------
# B. REQUIRED PACKAGES
# ------------------------------------------------------------------------------

required_packages <- c(
  "GSVA",
  "dplyr",
  "tidyr",
  "tibble",
  "purrr",
  "stringr",
  "ggplot2",
  "pheatmap",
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


# ------------------------------------------------------------------------------
# C. INPUT AND OUTPUT PATHS
# ------------------------------------------------------------------------------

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

t2_ssgsea_dir <- file.path(
  trial2_dir,
  "06_ssGSEA_category_context"
)

t2_gene_set_dir <- file.path(
  t2_ssgsea_dir,
  "02_gene_sets"
)

t2_gene_set_rds_file <- file.path(
  t2_gene_set_dir,
  "MSigDB_gene_sets_used_for_ssGSEA.rds"
)

t2_gene_set_metadata_file <- file.path(
  t2_gene_set_dir,
  "MSigDB_gene_sets_used_for_ssGSEA.csv"
)

t2_gene_set_membership_file <- file.path(
  t2_gene_set_dir,
  "MSigDB_gene_membership_used_for_ssGSEA.csv"
)

t2_complete_ssgsea_object_file <- file.path(
  t2_ssgsea_dir,
  "07_objects",
  "T2_05_ssGSEA_category_context_complete_object.rds"
)

ssgsea_dir <- file.path(
  trial3_dir,
  "04_ssGSEA_without_ZP1"
)

input_dir <- file.path(
  ssgsea_dir,
  "01_inputs"
)

gene_set_dir <- file.path(
  ssgsea_dir,
  "02_gene_sets"
)

score_dir <- file.path(
  ssgsea_dir,
  "03_ssGSEA_scores"
)

statistics_dir <- file.path(
  ssgsea_dir,
  "04_statistics"
)

figure_dir <- file.path(
  ssgsea_dir,
  "05_figures"
)

sex_figure_dir <- file.path(
  figure_dir,
  "01_Sex_boxplots"
)

axis_figure_dir <- file.path(
  figure_dir,
  "02_axis_category"
)

module_figure_dir <- file.path(
  figure_dir,
  "03_module_category"
)

pathway_figure_dir <- file.path(
  figure_dir,
  "04_pathway_level"
)

pathway_heatmap_dir <- file.path(
  pathway_figure_dir,
  "01_heatmap"
)

pathway_axis_group_dir <- file.path(
  pathway_figure_dir,
  "02_ModelAxisGroup"
)

pathway_scatter_dir <- file.path(
  pathway_figure_dir,
  "03_axis_scatterplots"
)

final_table_dir <- file.path(
  ssgsea_dir,
  "06_final_tables"
)

object_dir <- file.path(
  ssgsea_dir,
  "07_objects"
)

comparison_dir <- file.path(
  trial3_dir,
  "08_comparison_T2_vs_T3",
  "ssGSEA_pathway_context"
)

comparison_figure_dir <- file.path(
  comparison_dir,
  "01_figures"
)

comparison_table_dir <- file.path(
  comparison_dir,
  "02_tables"
)

log_dir <- file.path(
  trial3_dir,
  "11_logs_and_session_info"
)

directories_to_create <- c(
  ssgsea_dir,
  input_dir,
  gene_set_dir,
  score_dir,
  statistics_dir,
  figure_dir,
  sex_figure_dir,
  axis_figure_dir,
  module_figure_dir,
  pathway_figure_dir,
  pathway_heatmap_dir,
  pathway_axis_group_dir,
  pathway_scatter_dir,
  final_table_dir,
  object_dir,
  comparison_dir,
  comparison_figure_dir,
  comparison_table_dir,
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
  t3_wgcna_object_file,
  t2_gene_set_rds_file,
  t2_gene_set_metadata_file,
  t2_gene_set_membership_file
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


# ------------------------------------------------------------------------------
# D. PARAMETERS
# ------------------------------------------------------------------------------

min_gene_set_size <- 5
max_gene_set_size <- 200

nominal_p_threshold <- 0.05
candidate_fdr_threshold <- 0.10

ssgsea_alpha <- 0.25
ssgsea_normalize <- TRUE

maximum_pathways_heatmap <- 40
maximum_pathways_boxplot <- 12
maximum_pathways_scatterplot <- 12

pathway_nominal_p_threshold <- 0.05
pathway_fdr_threshold <- 0.10

model_axis_buffer_fraction <- 0.20

category_order <- c(
  "Sex_Reproduction_Hormone",
  "ECM_Collagen_Adhesion",
  "Epidermis_Keratin_Barrier",
  "Vasculature_Angiogenesis",
  "Lipid_Metabolic_Adipocytokine",
  "Immune_Inflammatory",
  "Oxidative_Stress",
  "Xenobiotic_Detox",
  "CellState_Apoptosis_Proliferation",
  "RNA_Chromatin_Translation"
)

category_plot_labels <- c(
  Sex_Reproduction_Hormone = "Sex / Reproduction / Hormone",
  ECM_Collagen_Adhesion = "ECM / Collagen / Adhesion",
  Epidermis_Keratin_Barrier = "Epidermis / Keratin / Barrier",
  Vasculature_Angiogenesis = "Vasculature / Angiogenesis",
  Lipid_Metabolic_Adipocytokine = "Lipid / Metabolic / Adipocytokine",
  Immune_Inflammatory = "Immune / Inflammatory",
  Oxidative_Stress = "Oxidative Stress",
  Xenobiotic_Detox = "Xenobiotic / Detox",
  CellState_Apoptosis_Proliferation =
    "Cell State / Apoptosis / Proliferation",
  RNA_Chromatin_Translation = "RNA / Chromatin / Translation"
)


# ------------------------------------------------------------------------------
# E. HELPER FUNCTIONS
# ------------------------------------------------------------------------------

safe_numeric <- function(x) {
  
  suppressWarnings(
    as.numeric(
      as.character(x)
    )
  )
}


clean_character <- function(x) {
  
  x <- as.character(x)
  x <- stringr::str_trim(x)
  x[x == ""] <- NA_character_
  
  x
}


first_existing_column <- function(
    data_frame,
    candidate_names
) {
  
  available_columns <- candidate_names[
    candidate_names %in%
      colnames(data_frame)
  ]
  
  if (length(available_columns) == 0) {
    return(NA_character_)
  }
  
  available_columns[1]
}


significance_stars <- function(pvalue) {
  
  dplyr::case_when(
    is.na(pvalue) ~ "",
    pvalue < 0.001 ~ "***",
    pvalue < 0.01 ~ "**",
    pvalue < 0.05 ~ "*",
    TRUE ~ ""
  )
}


run_ssgsea <- function(
    expression_matrix,
    gene_sets
) {
  
  if (
    "ssgseaParam" %in%
    getNamespaceExports("GSVA")
  ) {
    
    message(
      "Running ssGSEA with the current GSVA API."
    )
    
    parameter_object <- GSVA::ssgseaParam(
      exprData = expression_matrix,
      geneSets = gene_sets,
      minSize = min_gene_set_size,
      maxSize = max_gene_set_size,
      alpha = ssgsea_alpha,
      normalize = ssgsea_normalize
    )
    
    result <- GSVA::gsva(
      parameter_object,
      verbose = TRUE
    )
    
  } else {
    
    message(
      "Running ssGSEA with the classic GSVA API."
    )
    
    result <- GSVA::gsva(
      expression_matrix,
      gene_sets,
      method = "ssgsea",
      kcdf = "Gaussian",
      abs.ranking = FALSE,
      ssgsea.norm = ssgsea_normalize,
      min.sz = min_gene_set_size,
      max.sz = max_gene_set_size,
      verbose = TRUE
    )
  }
  
  as.matrix(result)
}


fit_sex_adjusted_for_site <- function(
    category_name,
    model_data
) {
  
  temporary_data <- model_data |>
    dplyr::filter(
      Category == category_name,
      is.finite(CategoryScore),
      Sex %in% c(
        "Female",
        "Male"
      ),
      !is.na(Site)
    ) |>
    dplyr::mutate(
      Sex = factor(
        Sex,
        levels = c(
          "Female",
          "Male"
        )
      ),
      Site = factor(Site),
      CategoryScoreZ = as.numeric(
        scale(CategoryScore)
      )
    )
  
  if (nrow(temporary_data) < 20) {
    return(NULL)
  }
  
  fitted_model <- tryCatch(
    stats::lm(
      CategoryScoreZ ~ Site + Sex,
      data = temporary_data
    ),
    error = function(error_object) {
      NULL
    }
  )
  
  if (is.null(fitted_model)) {
    return(NULL)
  }
  
  coefficient_table <- summary(
    fitted_model
  )$coefficients
  
  if (
    !"SexMale" %in%
    rownames(coefficient_table)
  ) {
    return(NULL)
  }
  
  data.frame(
    Category = category_name,
    TestedTerm = "SexMale",
    Formula = "scale(CategoryScore) ~ Site + Sex",
    Estimate = coefficient_table[
      "SexMale",
      "Estimate"
    ],
    StandardError = coefficient_table[
      "SexMale",
      "Std. Error"
    ],
    Tvalue = coefficient_table[
      "SexMale",
      "t value"
    ],
    Pvalue = coefficient_table[
      "SexMale",
      "Pr(>|t|)"
    ],
    ModelR2 = summary(fitted_model)$r.squared,
    AdjustedR2 = summary(fitted_model)$adj.r.squared,
    N = stats::nobs(fitted_model),
    stringsAsFactors = FALSE
  )
}


fit_continuous_predictor_adjusted_for_site <- function(
    category_name,
    predictor_name,
    model_data,
    analysis_type
) {
  
  temporary_data <- model_data |>
    dplyr::filter(
      Category == category_name,
      is.finite(CategoryScore),
      !is.na(Site)
    ) |>
    dplyr::transmute(
      CategoryScore = safe_numeric(CategoryScore),
      Predictor = safe_numeric(
        .data[[predictor_name]]
      ),
      Site = factor(Site)
    ) |>
    dplyr::filter(
      is.finite(CategoryScore),
      is.finite(Predictor),
      !is.na(Site)
    ) |>
    dplyr::mutate(
      CategoryScoreZ = as.numeric(
        scale(CategoryScore)
      ),
      PredictorZ = as.numeric(
        scale(Predictor)
      )
    )
  
  if (nrow(temporary_data) < 20) {
    return(NULL)
  }
  
  if (
    stats::sd(
      temporary_data$Predictor,
      na.rm = TRUE
    ) == 0
  ) {
    return(NULL)
  }
  
  fitted_model <- tryCatch(
    stats::lm(
      CategoryScoreZ ~ Site + PredictorZ,
      data = temporary_data
    ),
    error = function(error_object) {
      NULL
    }
  )
  
  if (is.null(fitted_model)) {
    return(NULL)
  }
  
  coefficient_table <- summary(
    fitted_model
  )$coefficients
  
  if (
    !"PredictorZ" %in%
    rownames(coefficient_table)
  ) {
    return(NULL)
  }
  
  data.frame(
    Category = category_name,
    Predictor = predictor_name,
    AnalysisType = analysis_type,
    Formula = "scale(CategoryScore) ~ Site + scale(Predictor)",
    StandardizedBeta = coefficient_table[
      "PredictorZ",
      "Estimate"
    ],
    StandardError = coefficient_table[
      "PredictorZ",
      "Std. Error"
    ],
    Tvalue = coefficient_table[
      "PredictorZ",
      "t value"
    ],
    Pvalue = coefficient_table[
      "PredictorZ",
      "Pr(>|t|)"
    ],
    ModelR2 = summary(fitted_model)$r.squared,
    AdjustedR2 = summary(fitted_model)$adj.r.squared,
    N = stats::nobs(fitted_model),
    stringsAsFactors = FALSE
  )
}


fit_pathway_axis_adjusted_for_site <- function(
    pathway_name,
    axis_name,
    score_matrix,
    sample_metadata
) {
  
  temporary_data <- data.frame(
    Sample = sample_metadata$Sample,
    Site = sample_metadata$Site,
    AxisScore = sample_metadata[[axis_name]],
    PathwayScore = score_matrix[
      sample_metadata$Sample,
      pathway_name
    ],
    stringsAsFactors = FALSE
  ) |>
    dplyr::mutate(
      Site = factor(Site),
      AxisScore = safe_numeric(AxisScore),
      PathwayScore = safe_numeric(PathwayScore)
    ) |>
    dplyr::filter(
      !is.na(Site),
      is.finite(AxisScore),
      is.finite(PathwayScore)
    )
  
  if (nrow(temporary_data) < 20) {
    return(NULL)
  }
  
  if (
    stats::sd(
      temporary_data$AxisScore,
      na.rm = TRUE
    ) == 0
  ) {
    return(NULL)
  }
  
  if (
    stats::sd(
      temporary_data$PathwayScore,
      na.rm = TRUE
    ) == 0
  ) {
    return(NULL)
  }
  
  temporary_data <- temporary_data |>
    dplyr::mutate(
      AxisScoreZ = as.numeric(
        scale(AxisScore)
      ),
      PathwayScoreZ = as.numeric(
        scale(PathwayScore)
      )
    )
  
  fitted_model <- tryCatch(
    stats::lm(
      PathwayScoreZ ~ Site + AxisScoreZ,
      data = temporary_data
    ),
    error = function(error_object) {
      NULL
    }
  )
  
  if (is.null(fitted_model)) {
    return(NULL)
  }
  
  coefficient_table <- summary(
    fitted_model
  )$coefficients
  
  if (
    !"AxisScoreZ" %in%
    rownames(coefficient_table)
  ) {
    return(NULL)
  }
  
  data.frame(
    GeneSetName = pathway_name,
    Axis = axis_name,
    Formula = "scale(PathwayScore) ~ Site + scale(AxisScore)",
    StandardizedBeta = coefficient_table[
      "AxisScoreZ",
      "Estimate"
    ],
    StandardError = coefficient_table[
      "AxisScoreZ",
      "Std. Error"
    ],
    Tvalue = coefficient_table[
      "AxisScoreZ",
      "t value"
    ],
    Pvalue = coefficient_table[
      "AxisScoreZ",
      "Pr(>|t|)"
    ],
    ModelR2 = summary(fitted_model)$r.squared,
    AdjustedR2 = summary(fitted_model)$adj.r.squared,
    N = stats::nobs(fitted_model),
    stringsAsFactors = FALSE
  )
}


make_pathway_axis_scatterplot <- function(
    axis_name,
    selected_pathways,
    output_basename,
    pathway_metadata,
    pathway_score_matrix,
    pathway_gene_set_metadata,
    pathway_scatter_dir
) {
  
  if (length(selected_pathways) == 0) {
    return(NULL)
  }
  
  scatter_data <- data.frame(
    Sample = pathway_metadata$Sample,
    Sex = pathway_metadata$Sex,
    Site = pathway_metadata$Site,
    AxisScore = pathway_metadata[[axis_name]],
    pathway_score_matrix[
      pathway_metadata$Sample,
      selected_pathways,
      drop = FALSE
    ],
    check.names = FALSE
  ) |>
    tidyr::pivot_longer(
      cols = dplyr::all_of(
        selected_pathways
      ),
      names_to = "GeneSetName",
      values_to = "ssGSEA_score"
    ) |>
    dplyr::left_join(
      pathway_gene_set_metadata |>
        dplyr::select(
          GeneSetName,
          CategoryLabel,
          PlotLabel
        ),
      by = "GeneSetName"
    ) |>
    dplyr::filter(
      is.finite(AxisScore),
      is.finite(ssGSEA_score),
      !is.na(Sex),
      !is.na(Site)
    )
  
  scatter_figure <- ggplot2::ggplot(
    scatter_data,
    ggplot2::aes(
      x = AxisScore,
      y = ssGSEA_score
    )
  ) +
    ggplot2::geom_point(
      ggplot2::aes(
        color = Site,
        shape = Sex
      ),
      size = 2.4,
      alpha = 0.85
    ) +
    ggplot2::geom_smooth(
      ggplot2::aes(
        group = 1
      ),
      method = "lm",
      se = TRUE,
      color = "black",
      linewidth = 0.5
    ) +
    ggplot2::facet_wrap(
      ~ PlotLabel,
      scales = "free_y",
      ncol = 3
    ) +
    ggplot2::theme_bw(
      base_size = 10
    ) +
    ggplot2::labs(
      title = paste0(
        "Top ssGSEA pathways associated with ",
        axis_name
      ),
      subtitle = paste0(
        "Pathways selected from Site-adjusted models; ",
        "Site shown by color and Sex by shape"
      ),
      x = axis_name,
      y = "ssGSEA score",
      color = "Site",
      shape = "Sex"
    ) +
    ggplot2::theme(
      strip.text = ggplot2::element_text(
        size = 7
      )
    )
  
  ggplot2::ggsave(
    filename = file.path(
      pathway_scatter_dir,
      paste0(
        output_basename,
        ".pdf"
      )
    ),
    plot = scatter_figure,
    width = 12,
    height = 9
  )
  
  ggplot2::ggsave(
    filename = file.path(
      pathway_scatter_dir,
      paste0(
        output_basename,
        ".png"
      )
    ),
    plot = scatter_figure,
    width = 12,
    height = 9,
    dpi = 300
  )
  
  scatter_figure
}


# ------------------------------------------------------------------------------
# F. LOAD OFFICIAL INPUT OBJECTS
# ------------------------------------------------------------------------------

t2_wgcna_object <- readRDS(
  t2_wgcna_object_file
)

t3_splsda_object <- readRDS(
  t3_splsda_object_file
)

t3_wgcna_object <- readRDS(
  t3_wgcna_object_file
)

required_t2_wgcna_objects <- c(
  "expression_matrix",
  "metadata_scores",
  "module_eigengenes",
  "module_assignments"
)

missing_t2_wgcna_objects <- setdiff(
  required_t2_wgcna_objects,
  names(t2_wgcna_object)
)

if (length(missing_t2_wgcna_objects) > 0) {
  stop(
    "The official WGCNA object is missing: ",
    paste(
      missing_t2_wgcna_objects,
      collapse = ", "
    )
  )
}

required_t3_splsda_objects <- c(
  "score_table",
  "selected_gene_union"
)

missing_t3_splsda_objects <- setdiff(
  required_t3_splsda_objects,
  names(t3_splsda_object)
)

if (length(missing_t3_splsda_objects) > 0) {
  stop(
    "The T3 sPLS-DA object is missing: ",
    paste(
      missing_t3_splsda_objects,
      collapse = ", "
    )
  )
}

required_t3_wgcna_objects <- c(
  "represented_modules",
  "represented_module_columns",
  "module_representation"
)

missing_t3_wgcna_objects <- setdiff(
  required_t3_wgcna_objects,
  names(t3_wgcna_object)
)

if (length(missing_t3_wgcna_objects) > 0) {
  stop(
    "The T3 WGCNA object is missing: ",
    paste(
      missing_t3_wgcna_objects,
      collapse = ", "
    )
  )
}


# ------------------------------------------------------------------------------
# G. LOAD EXPRESSION, METADATA, SCORES AND MODULE EIGENGENES
# ------------------------------------------------------------------------------

expression_samples_x_genes <- as.matrix(
  t2_wgcna_object$expression_matrix
)

storage.mode(
  expression_samples_x_genes
) <- "numeric"

metadata_original <- as.data.frame(
  t2_wgcna_object$metadata_scores,
  check.names = FALSE
)

module_eigengenes <- as.data.frame(
  t2_wgcna_object$module_eigengenes,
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

if (
  !"Sample" %in%
  colnames(t3_score_table)
) {
  stop(
    "T3 score_table does not contain a Sample column."
  )
}

required_t3_score_columns <- c(
  "Sample",
  "Component1",
  "Component2"
)

missing_t3_score_columns <- setdiff(
  required_t3_score_columns,
  colnames(t3_score_table)
)

if (length(missing_t3_score_columns) > 0) {
  stop(
    "T3 score_table is missing: ",
    paste(
      missing_t3_score_columns,
      collapse = ", "
    )
  )
}

t3_score_table <- t3_score_table |>
  dplyr::transmute(
    Sample = clean_character(Sample),
    T3_sPLSDA_comp1 = safe_numeric(Component1),
    T3_sPLSDA_comp2 = safe_numeric(Component2)
  )


# ------------------------------------------------------------------------------
# H. PREPARE THE 48 KNOWN-SEX WILD SAMPLES
# ------------------------------------------------------------------------------

metadata <- metadata_original |>
  dplyr::mutate(
    Sample = clean_character(Sample),
    Sex = clean_character(Sex),
    Site = clean_character(Site)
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
    Sample %in%
      rownames(expression_samples_x_genes),
    is.finite(T3_sPLSDA_comp1),
    is.finite(T3_sPLSDA_comp2)
  ) |>
  dplyr::arrange(
    match(
      Sample,
      rownames(expression_samples_x_genes)
    )
  )

expression_samples_x_genes <-
  expression_samples_x_genes[
    metadata$Sample,
    ,
    drop = FALSE
  ]

if (nrow(metadata) != 48) {
  stop(
    "Expected 48 wild known-sex samples, but found ",
    nrow(metadata),
    "."
  )
}

if ("ANIMAL_031_TOKEN" %in% metadata$Sample) {
  stop(
    "ANIMAL_031_TOKEN must not be included in T3_04 statistical inference."
  )
}

if (
  !identical(
    metadata$Sample,
    rownames(expression_samples_x_genes)
  )
) {
  stop(
    "Metadata and expression matrix sample order do not match."
  )
}

metadata <- metadata |>
  dplyr::mutate(
    Sex = factor(
      Sex,
      levels = c(
        "Female",
        "Male"
      )
    ),
    Site = factor(Site)
  )

if (
  is.null(rownames(module_eigengenes)) ||
  !all(nzchar(rownames(module_eigengenes)))
) {
  stop(
    "Module eigengenes do not have sample row names."
  )
}

module_eigengenes <- module_eigengenes[
  metadata$Sample,
  ,
  drop = FALSE
]

if (
  !identical(
    rownames(module_eigengenes),
    metadata$Sample
  )
) {
  stop(
    "Module eigengenes and metadata sample order do not match."
  )
}


# ------------------------------------------------------------------------------
# I. DEFINE T3 REPRESENTED MODULE EIGENGENES
# ------------------------------------------------------------------------------

represented_modules <- as.data.frame(
  t3_wgcna_object$represented_modules,
  check.names = FALSE
)

required_represented_module_columns <- c(
  "Module",
  "ModuleLabel",
  "ModuleColor"
)

missing_represented_module_columns <- setdiff(
  required_represented_module_columns,
  colnames(represented_modules)
)

if (length(missing_represented_module_columns) > 0) {
  stop(
    "T3 represented_modules is missing: ",
    paste(
      missing_represented_module_columns,
      collapse = ", "
    )
  )
}

represented_module_names <- represented_modules |>
  dplyr::filter(
    ModuleColor != "grey",
    Module != "MEgrey"
  ) |>
  dplyr::pull(Module) |>
  unique()

represented_module_names <- intersect(
  represented_module_names,
  colnames(module_eigengenes)
)

if (length(represented_module_names) == 0) {
  stop(
    "No represented Trial 3 module eigengenes were available."
  )
}

represented_module_eigengenes <- module_eigengenes[
  metadata$Sample,
  represented_module_names,
  drop = FALSE
]

utils::write.csv(
  metadata,
  file.path(
    input_dir,
    "T3_metadata_known48_for_ssGSEA.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  data.frame(
    Sample = rownames(expression_samples_x_genes),
    expression_samples_x_genes,
    check.names = FALSE
  ),
  file.path(
    input_dir,
    "T3_expression_known48_samples_x_genes.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  data.frame(
    Sample = rownames(represented_module_eigengenes),
    represented_module_eigengenes,
    check.names = FALSE
  ),
  file.path(
    input_dir,
    "T3_represented_module_eigengenes.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# J. LOAD THE EXACT TRIAL 2 GENE SETS
# ------------------------------------------------------------------------------

functional_gene_sets <- readRDS(
  t2_gene_set_rds_file
)

gene_set_metadata <- utils::read.csv(
  t2_gene_set_metadata_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

selected_gene_membership <- utils::read.csv(
  t2_gene_set_membership_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

if (!is.list(functional_gene_sets)) {
  stop(
    "The Trial 2 gene-set RDS is not a list."
  )
}

if (is.null(names(functional_gene_sets))) {
  stop(
    "The Trial 2 gene-set list does not contain gene-set names."
  )
}

expression_gene_ids <- colnames(
  expression_samples_x_genes
)

if (is.null(expression_gene_ids)) {
  stop(
    "Expression matrix has no gene identifiers."
  )
}

functional_gene_sets <- lapply(
  functional_gene_sets,
  function(gene_vector) {
    intersect(
      unique(
        clean_character(gene_vector)
      ),
      expression_gene_ids
    )
  }
)

functional_gene_sets <- functional_gene_sets[
  lengths(functional_gene_sets) >=
    min_gene_set_size &
    lengths(functional_gene_sets) <=
    max_gene_set_size
]

if (length(functional_gene_sets) == 0) {
  stop(
    "No Trial 2 gene sets remained after intersection with T3 expression."
  )
}

gene_set_metadata <- gene_set_metadata |>
  dplyr::filter(
    GeneSetName %in%
      names(functional_gene_sets)
  ) |>
  dplyr::mutate(
    n_genes_used_T3 = lengths(
      functional_gene_sets[
        GeneSetName
      ]
    ),
    CategoryLabel = unname(
      category_plot_labels[
        Category
      ]
    )
  ) |>
  dplyr::arrange(
    factor(
      Category,
      levels = category_order
    )
  )

selected_gene_membership <- selected_gene_membership |>
  dplyr::filter(
    GeneSetName %in%
      names(functional_gene_sets),
    gene_symbol %in%
      expression_gene_ids
  )

saveRDS(
  functional_gene_sets,
  file.path(
    gene_set_dir,
    "T3_reused_T2_MSigDB_gene_sets_for_ssGSEA.rds"
  )
)

utils::write.csv(
  gene_set_metadata,
  file.path(
    gene_set_dir,
    "T3_reused_T2_MSigDB_gene_sets_for_ssGSEA.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  selected_gene_membership,
  file.path(
    gene_set_dir,
    "T3_reused_T2_MSigDB_gene_membership.csv"
  ),
  row.names = FALSE
)

category_gene_set_counts <- gene_set_metadata |>
  dplyr::count(
    Category,
    CategoryLabel,
    name = "GeneSetsUsed"
  ) |>
  dplyr::arrange(
    factor(
      Category,
      levels = category_order
    )
  )

utils::write.csv(
  category_gene_set_counts,
  file.path(
    gene_set_dir,
    "T3_number_of_gene_sets_used_per_category.csv"
  ),
  row.names = FALSE
)

message(
  "Trial 2 gene sets reused in Trial 3: ",
  length(functional_gene_sets)
)

print(
  category_gene_set_counts
)


# ------------------------------------------------------------------------------
# K. RUN ssGSEA
# ------------------------------------------------------------------------------

expression_genes_x_samples <- t(
  expression_samples_x_genes
)

storage.mode(
  expression_genes_x_samples
) <- "numeric"

ssgsea_scores_gene_sets_x_samples <- run_ssgsea(
  expression_matrix =
    expression_genes_x_samples,
  gene_sets =
    functional_gene_sets
)

ssgsea_scores_gene_sets_x_samples <-
  ssgsea_scores_gene_sets_x_samples[
    ,
    metadata$Sample,
    drop = FALSE
  ]

ssgsea_scores_samples_x_gene_sets <- t(
  ssgsea_scores_gene_sets_x_samples
)

storage.mode(
  ssgsea_scores_samples_x_gene_sets
) <- "numeric"

if (
  !identical(
    rownames(ssgsea_scores_samples_x_gene_sets),
    metadata$Sample
  )
) {
  stop(
    "ssGSEA scores and metadata sample order do not match."
  )
}

utils::write.csv(
  data.frame(
    GeneSetName = rownames(
      ssgsea_scores_gene_sets_x_samples
    ),
    ssgsea_scores_gene_sets_x_samples,
    check.names = FALSE
  ),
  file.path(
    score_dir,
    "T3_ssGSEA_scores_geneSets_x_samples.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  data.frame(
    Sample = rownames(
      ssgsea_scores_samples_x_gene_sets
    ),
    ssgsea_scores_samples_x_gene_sets,
    check.names = FALSE
  ),
  file.path(
    score_dir,
    "T3_ssGSEA_scores_samples_x_geneSets.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# L. CALCULATE CATEGORY-LEVEL SCORES
# ------------------------------------------------------------------------------

ssgsea_scores_long <- data.frame(
  Sample = rownames(
    ssgsea_scores_samples_x_gene_sets
  ),
  ssgsea_scores_samples_x_gene_sets,
  check.names = FALSE
) |>
  tidyr::pivot_longer(
    cols = -Sample,
    names_to = "GeneSetName",
    values_to = "ssGSEA_score"
  ) |>
  dplyr::left_join(
    gene_set_metadata |>
      dplyr::select(
        GeneSetName,
        Category,
        CategoryLabel,
        gs_name,
        gs_description,
        n_genes_used_T3
      ),
    by = "GeneSetName"
  )

category_scores <- ssgsea_scores_long |>
  dplyr::group_by(
    Sample,
    Category,
    CategoryLabel
  ) |>
  dplyr::summarise(
    CategoryScore = mean(
      ssGSEA_score,
      na.rm = TRUE
    ),
    NumberOfGeneSets = dplyr::n_distinct(
      GeneSetName
    ),
    .groups = "drop"
  ) |>
  dplyr::left_join(
    metadata |>
      dplyr::select(
        Sample,
        Sex,
        Site,
        T3_sPLSDA_comp1,
        T3_sPLSDA_comp2
      ),
    by = "Sample"
  ) |>
  dplyr::mutate(
    Category = factor(
      Category,
      levels = category_order
    ),
    CategoryLabel = factor(
      CategoryLabel,
      levels = unname(
        category_plot_labels[
          category_order
        ]
      )
    )
  )

category_scores_wide <- category_scores |>
  dplyr::select(
    Sample,
    Category,
    CategoryScore
  ) |>
  tidyr::pivot_wider(
    names_from = Category,
    values_from = CategoryScore
  ) |>
  dplyr::arrange(
    match(
      Sample,
      metadata$Sample
    )
  )

utils::write.csv(
  ssgsea_scores_long,
  file.path(
    score_dir,
    "T3_ssGSEA_individual_gene_set_scores_long.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  category_scores,
  file.path(
    score_dir,
    "T3_ssGSEA_category_scores_long.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  category_scores_wide,
  file.path(
    score_dir,
    "T3_ssGSEA_category_scores_samples_x_categories.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# M. SEX EFFECT ADJUSTED FOR SITE
# ------------------------------------------------------------------------------

sex_results_list <- list()

for (
  category_name in
  levels(category_scores$Category)
) {
  
  current_result <- fit_sex_adjusted_for_site(
    category_name = category_name,
    model_data = category_scores
  )
  
  if (!is.null(current_result)) {
    sex_results_list[[length(sex_results_list) + 1]] <- current_result
  }
}

if (length(sex_results_list) == 0) {
  stop(
    "No valid Site-adjusted Sex models were produced."
  )
}

sex_adjusted_results <- dplyr::bind_rows(
  sex_results_list
) |>
  dplyr::mutate(
    FDR = stats::p.adjust(
      Pvalue,
      method = "BH"
    ),
    Significance = significance_stars(
      Pvalue
    ),
    CategoryLabel = unname(
      category_plot_labels[
        Category
      ]
    )
  ) |>
  dplyr::arrange(
    FDR,
    Pvalue
  )

utils::write.csv(
  sex_adjusted_results,
  file.path(
    statistics_dir,
    "T3_ssGSEA_category_Sex_effect_adjusted_for_Site.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# N. T3 sPLS-DA AXIS EFFECTS ADJUSTED FOR SITE
# ------------------------------------------------------------------------------

axis_results_list <- list()

for (
  axis_name in
  c(
    "T3_sPLSDA_comp1",
    "T3_sPLSDA_comp2"
  )
) {
  
  for (
    category_name in
    levels(category_scores$Category)
  ) {
    
    current_result <-
      fit_continuous_predictor_adjusted_for_site(
        category_name = category_name,
        predictor_name = axis_name,
        model_data = category_scores,
        analysis_type = "T3_sPLSDA_axis_without_ZP1"
      )
    
    if (!is.null(current_result)) {
      axis_results_list[[length(axis_results_list) + 1]] <- current_result
    }
  }
}

if (length(axis_results_list) == 0) {
  stop(
    "No valid Site-adjusted T3 axis models were produced."
  )
}

axis_adjusted_results <- dplyr::bind_rows(
  axis_results_list
) |>
  dplyr::group_by(Predictor) |>
  dplyr::mutate(
    FDRWithinAxis = stats::p.adjust(
      Pvalue,
      method = "BH"
    )
  ) |>
  dplyr::ungroup() |>
  dplyr::mutate(
    FDRGlobal = stats::p.adjust(
      Pvalue,
      method = "BH"
    ),
    Significance = significance_stars(
      Pvalue
    ),
    CategoryLabel = unname(
      category_plot_labels[
        Category
      ]
    )
  ) |>
  dplyr::arrange(
    Predictor,
    FDRWithinAxis,
    Pvalue
  )

utils::write.csv(
  axis_adjusted_results,
  file.path(
    statistics_dir,
    "T3_ssGSEA_category_sPLSDA_axis_effects_adjusted_for_Site.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# O. T3 REPRESENTED MODULE EFFECTS ADJUSTED FOR SITE
# ------------------------------------------------------------------------------

module_model_data <- category_scores |>
  dplyr::left_join(
    as.data.frame(
      represented_module_eigengenes
    ) |>
      tibble::rownames_to_column(
        "Sample"
      ),
    by = "Sample"
  )

module_results_list <- list()

for (
  module_name in
  represented_module_names
) {
  
  for (
    category_name in
    levels(category_scores$Category)
  ) {
    
    current_result <-
      fit_continuous_predictor_adjusted_for_site(
        category_name = category_name,
        predictor_name = module_name,
        model_data = module_model_data,
        analysis_type = "T3_WGCNA_represented_module"
      )
    
    if (!is.null(current_result)) {
      module_results_list[[length(module_results_list) + 1]] <- current_result
    }
  }
}

if (length(module_results_list) == 0) {
  stop(
    "No valid Site-adjusted module-category models were produced."
  )
}

module_adjusted_results <- dplyr::bind_rows(
  module_results_list
) |>
  dplyr::group_by(Predictor) |>
  dplyr::mutate(
    FDRWithinModule = stats::p.adjust(
      Pvalue,
      method = "BH"
    )
  ) |>
  dplyr::ungroup() |>
  dplyr::mutate(
    FDRGlobal = stats::p.adjust(
      Pvalue,
      method = "BH"
    ),
    Significance = significance_stars(
      Pvalue
    ),
    CategoryLabel = unname(
      category_plot_labels[
        Category
      ]
    )
  ) |>
  dplyr::rename(
    Module = Predictor
  ) |>
  dplyr::left_join(
    represented_modules |>
      dplyr::select(
        Module,
        ModuleLabel,
        ModuleColor
      ) |>
      dplyr::distinct(),
    by = "Module"
  ) |>
  dplyr::arrange(
    ModuleLabel,
    FDRWithinModule,
    Pvalue
  )

utils::write.csv(
  module_adjusted_results,
  file.path(
    statistics_dir,
    "T3_ssGSEA_category_WGCNA_module_effects_adjusted_for_Site.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# P. BOXPLOTS BY SEX
# ------------------------------------------------------------------------------

sex_plot_annotation <- sex_adjusted_results |>
  dplyr::mutate(
    PlotAnnotation = paste0(
      "Site-adjusted Sex: p=",
      formatC(
        Pvalue,
        digits = 2,
        format = "g"
      ),
      "; FDR=",
      formatC(
        FDR,
        digits = 2,
        format = "g"
      )
    )
  ) |>
  dplyr::select(
    Category,
    PlotAnnotation
  )

category_scores_for_plot <- category_scores |>
  dplyr::left_join(
    sex_plot_annotation,
    by = "Category"
  ) |>
  dplyr::group_by(Category) |>
  dplyr::mutate(
    CategoryRange = diff(
      range(
        CategoryScore,
        na.rm = TRUE
      )
    ),
    CategoryRange = dplyr::if_else(
      is.finite(CategoryRange) &
        CategoryRange > 0,
      CategoryRange,
      1
    ),
    AnnotationY = max(
      CategoryScore,
      na.rm = TRUE
    ) +
      0.08 *
      CategoryRange
  ) |>
  dplyr::ungroup()

sex_boxplot <- ggplot2::ggplot(
  category_scores_for_plot,
  ggplot2::aes(
    x = Sex,
    y = CategoryScore,
    fill = Sex
  )
) +
  ggplot2::geom_boxplot(
    outlier.shape = NA,
    alpha = 0.72,
    width = 0.62
  ) +
  ggplot2::geom_jitter(
    ggplot2::aes(
      color = Site
    ),
    width = 0.15,
    height = 0,
    size = 2.0,
    alpha = 0.82
  ) +
  ggplot2::geom_text(
    data = category_scores_for_plot |>
      dplyr::distinct(
        CategoryLabel,
        AnnotationY,
        PlotAnnotation
      ),
    ggplot2::aes(
      x = 1.5,
      y = AnnotationY,
      label = PlotAnnotation
    ),
    inherit.aes = FALSE,
    size = 3
  ) +
  ggplot2::facet_wrap(
    ~ CategoryLabel,
    scales = "free_y",
    ncol = 3
  ) +
  ggplot2::guides(
    fill = "none"
  ) +
  ggplot2::theme_bw(
    base_size = 10
  ) +
  ggplot2::labs(
    title = "Trial 3 category-level ssGSEA scores by Sex",
    subtitle = paste0(
      "Sex effect tested with CategoryScore ~ Site + Sex; ",
      "Site shown by point color"
    ),
    x = "Sex",
    y = "Mean ssGSEA category score",
    color = "Site"
  ) +
  ggplot2::theme(
    strip.text = ggplot2::element_text(
      size = 8
    ),
    plot.title = ggplot2::element_text(
      face = "bold"
    )
  )

ggplot2::ggsave(
  filename = file.path(
    sex_figure_dir,
    "T3_ssGSEA_category_scores_by_Sex_adjusted_for_Site.pdf"
  ),
  plot = sex_boxplot,
  width = 13,
  height = 11
)

ggplot2::ggsave(
  filename = file.path(
    sex_figure_dir,
    "T3_ssGSEA_category_scores_by_Sex_adjusted_for_Site.png"
  ),
  plot = sex_boxplot,
  width = 13,
  height = 11,
  dpi = 300
)


# ------------------------------------------------------------------------------
# Q. SITE-ADJUSTED CATEGORY–T3 sPLS-DA HEATMAP
# ------------------------------------------------------------------------------

axis_beta_matrix <- axis_adjusted_results |>
  dplyr::select(
    CategoryLabel,
    Predictor,
    StandardizedBeta
  ) |>
  tidyr::pivot_wider(
    names_from = Predictor,
    values_from = StandardizedBeta
  ) |>
  tibble::column_to_rownames(
    "CategoryLabel"
  ) |>
  as.matrix()

axis_pvalue_matrix <- axis_adjusted_results |>
  dplyr::select(
    CategoryLabel,
    Predictor,
    Pvalue
  ) |>
  tidyr::pivot_wider(
    names_from = Predictor,
    values_from = Pvalue
  ) |>
  tibble::column_to_rownames(
    "CategoryLabel"
  ) |>
  as.matrix()

axis_fdr_matrix <- axis_adjusted_results |>
  dplyr::select(
    CategoryLabel,
    Predictor,
    FDRWithinAxis
  ) |>
  tidyr::pivot_wider(
    names_from = Predictor,
    values_from = FDRWithinAxis
  ) |>
  tibble::column_to_rownames(
    "CategoryLabel"
  ) |>
  as.matrix()

axis_label_matrix <- matrix(
  paste0(
    "beta=",
    formatC(
      axis_beta_matrix,
      digits = 2,
      format = "f"
    ),
    "\nP=",
    formatC(
      axis_pvalue_matrix,
      digits = 2,
      format = "g"
    )
  ),
  nrow = nrow(axis_beta_matrix),
  ncol = ncol(axis_beta_matrix),
  dimnames = dimnames(axis_beta_matrix)
)

axis_heatmap_object <- pheatmap::pheatmap(
  axis_beta_matrix,
  display_numbers = axis_label_matrix,
  number_color = "black",
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  border_color = NA,
  fontsize = 9,
  fontsize_number = 8,
  main = paste0(
    "Site-adjusted ssGSEA category associations with ",
    "ZP1-excluded sPLS-DA axes"
  ),
  silent = TRUE
)

axis_heatmap_pdf <- file.path(
  axis_figure_dir,
  "T3_ssGSEA_categories_vs_sPLSDA_axes_adjusted_for_Site.pdf"
)

grDevices::pdf(
  axis_heatmap_pdf,
  width = 8,
  height = 8
)

grid::grid.newpage()
grid::grid.draw(
  axis_heatmap_object$gtable
)

grDevices::dev.off()

axis_heatmap_png <- file.path(
  axis_figure_dir,
  "T3_ssGSEA_categories_vs_sPLSDA_axes_adjusted_for_Site.png"
)

grDevices::png(
  axis_heatmap_png,
  width = 2400,
  height = 2400,
  res = 300
)

grid::grid.newpage()
grid::grid.draw(
  axis_heatmap_object$gtable
)

grDevices::dev.off()


# ------------------------------------------------------------------------------
# R. SITE-ADJUSTED MODULE–CATEGORY HEATMAP
# ------------------------------------------------------------------------------

module_beta_matrix <- module_adjusted_results |>
  dplyr::select(
    Module,
    CategoryLabel,
    StandardizedBeta
  ) |>
  tidyr::pivot_wider(
    names_from = CategoryLabel,
    values_from = StandardizedBeta
  ) |>
  tibble::column_to_rownames(
    "Module"
  ) |>
  as.matrix()

module_pvalue_matrix <- module_adjusted_results |>
  dplyr::select(
    Module,
    CategoryLabel,
    Pvalue
  ) |>
  tidyr::pivot_wider(
    names_from = CategoryLabel,
    values_from = Pvalue
  ) |>
  tibble::column_to_rownames(
    "Module"
  ) |>
  as.matrix()

module_fdr_matrix <- module_adjusted_results |>
  dplyr::select(
    Module,
    CategoryLabel,
    FDRWithinModule
  ) |>
  tidyr::pivot_wider(
    names_from = CategoryLabel,
    values_from = FDRWithinModule
  ) |>
  tibble::column_to_rownames(
    "Module"
  ) |>
  as.matrix()

module_significance_matrix <- matrix(
  significance_stars(
    as.vector(
      module_pvalue_matrix
    )
  ),
  nrow = nrow(module_pvalue_matrix),
  ncol = ncol(module_pvalue_matrix),
  dimnames = dimnames(module_pvalue_matrix)
)

module_heatmap_object <- pheatmap::pheatmap(
  module_beta_matrix,
  display_numbers =
    module_significance_matrix,
  number_color = "black",
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  border_color = NA,
  fontsize = 8,
  fontsize_number = 12,
  main = paste0(
    "Site-adjusted represented WGCNA module–",
    "ssGSEA category associations"
  ),
  silent = TRUE
)

module_heatmap_pdf <- file.path(
  module_figure_dir,
  "T3_WGCNA_modules_vs_ssGSEA_categories_adjusted_for_Site.pdf"
)

grDevices::pdf(
  module_heatmap_pdf,
  width = 13,
  height = 10
)

grid::grid.newpage()
grid::grid.draw(
  module_heatmap_object$gtable
)

grDevices::dev.off()

module_heatmap_png <- file.path(
  module_figure_dir,
  "T3_WGCNA_modules_vs_ssGSEA_categories_adjusted_for_Site.png"
)

grDevices::png(
  module_heatmap_png,
  width = 3600,
  height = 2800,
  res = 300
)

grid::grid.newpage()
grid::grid.draw(
  module_heatmap_object$gtable
)

grDevices::dev.off()


# ------------------------------------------------------------------------------
# S. CANDIDATE CATEGORY-LEVEL RESULTS
# ------------------------------------------------------------------------------

candidate_sex_categories <- sex_adjusted_results |>
  dplyr::filter(
    Pvalue < nominal_p_threshold |
      FDR < candidate_fdr_threshold
  )

candidate_axis_categories <- axis_adjusted_results |>
  dplyr::filter(
    Pvalue < nominal_p_threshold |
      FDRWithinAxis <
      candidate_fdr_threshold
  )

candidate_module_categories <-
  module_adjusted_results |>
  dplyr::filter(
    Pvalue < nominal_p_threshold |
      FDRWithinModule <
      candidate_fdr_threshold
  )

utils::write.csv(
  candidate_sex_categories,
  file.path(
    final_table_dir,
    "T3_candidate_ssGSEA_categories_by_Sex_adjusted_for_Site.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  candidate_axis_categories,
  file.path(
    final_table_dir,
    "T3_candidate_ssGSEA_categories_by_sPLSDA_axis_adjusted_for_Site.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  candidate_module_categories,
  file.path(
    final_table_dir,
    paste0(
      "T3_candidate_WGCNA_module_ssGSEA_category_",
      "associations_adjusted_for_Site.csv"
    )
  ),
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# T. SAVE CATEGORY-LEVEL HEATMAP MATRICES
# ------------------------------------------------------------------------------

utils::write.csv(
  data.frame(
    Category = rownames(axis_beta_matrix),
    axis_beta_matrix,
    check.names = FALSE
  ),
  file.path(
    final_table_dir,
    "T3_axis_category_standardized_beta_matrix.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  data.frame(
    Category = rownames(axis_pvalue_matrix),
    axis_pvalue_matrix,
    check.names = FALSE
  ),
  file.path(
    final_table_dir,
    "T3_axis_category_pvalue_matrix.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  data.frame(
    Category = rownames(axis_fdr_matrix),
    axis_fdr_matrix,
    check.names = FALSE
  ),
  file.path(
    final_table_dir,
    "T3_axis_category_FDR_matrix.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  data.frame(
    Module = rownames(module_beta_matrix),
    module_beta_matrix,
    check.names = FALSE
  ),
  file.path(
    final_table_dir,
    "T3_module_category_standardized_beta_matrix.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  data.frame(
    Module = rownames(module_pvalue_matrix),
    module_pvalue_matrix,
    check.names = FALSE
  ),
  file.path(
    final_table_dir,
    "T3_module_category_pvalue_matrix.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  data.frame(
    Module = rownames(module_fdr_matrix),
    module_fdr_matrix,
    check.names = FALSE
  ),
  file.path(
    final_table_dir,
    "T3_module_category_FDR_matrix.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# U. PREPARE PATHWAY-LEVEL METADATA
# ------------------------------------------------------------------------------

pathway_score_matrix <- as.matrix(
  ssgsea_scores_samples_x_gene_sets
)

storage.mode(
  pathway_score_matrix
) <- "numeric"

pathway_score_matrix <- pathway_score_matrix[
  metadata$Sample,
  ,
  drop = FALSE
]

pathway_metadata <- metadata |>
  dplyr::transmute(
    Sample = as.character(Sample),
    Sex = as.character(Sex),
    Site = as.character(Site),
    T3_sPLSDA_comp1 = safe_numeric(
      T3_sPLSDA_comp1
    ),
    T3_sPLSDA_comp2 = safe_numeric(
      T3_sPLSDA_comp2
    )
  ) |>
  dplyr::filter(
    Sex %in% c(
      "Female",
      "Male"
    ),
    Sample %in%
      rownames(pathway_score_matrix),
    is.finite(T3_sPLSDA_comp1),
    is.finite(T3_sPLSDA_comp2),
    !is.na(Site)
  ) |>
  dplyr::arrange(
    match(
      Sample,
      rownames(pathway_score_matrix)
    )
  )

pathway_score_matrix <- pathway_score_matrix[
  pathway_metadata$Sample,
  ,
  drop = FALSE
]

if (nrow(pathway_metadata) != 48) {
  stop(
    "Expected 48 samples for pathway-level inference, but found ",
    nrow(pathway_metadata),
    "."
  )
}


# ------------------------------------------------------------------------------
# V. RECONSTRUCT T3 ModelAxisGroup
# ------------------------------------------------------------------------------

male_comp1_centroid <- mean(
  pathway_metadata$T3_sPLSDA_comp1[
    pathway_metadata$Sex == "Male"
  ],
  na.rm = TRUE
)

female_comp1_centroid <- mean(
  pathway_metadata$T3_sPLSDA_comp1[
    pathway_metadata$Sex == "Female"
  ],
  na.rm = TRUE
)

comp1_midpoint <- mean(
  c(
    male_comp1_centroid,
    female_comp1_centroid
  )
)

comp1_centroid_distance <- abs(
  male_comp1_centroid -
    female_comp1_centroid
)

comp1_buffer <- model_axis_buffer_fraction *
  comp1_centroid_distance

if (
  !is.finite(comp1_buffer) ||
  comp1_buffer == 0
) {
  stop(
    "Could not reconstruct Trial 3 ModelAxisGroup."
  )
}

if (
  male_comp1_centroid <
  female_comp1_centroid
) {
  
  pathway_metadata <- pathway_metadata |>
    dplyr::mutate(
      ModelAxisGroup = dplyr::case_when(
        T3_sPLSDA_comp1 <
          comp1_midpoint - comp1_buffer ~
          "Male-like",
        T3_sPLSDA_comp1 >
          comp1_midpoint + comp1_buffer ~
          "Female-like",
        TRUE ~
          "Intermediate"
      )
    )
  
} else {
  
  pathway_metadata <- pathway_metadata |>
    dplyr::mutate(
      ModelAxisGroup = dplyr::case_when(
        T3_sPLSDA_comp1 >
          comp1_midpoint + comp1_buffer ~
          "Male-like",
        T3_sPLSDA_comp1 <
          comp1_midpoint - comp1_buffer ~
          "Female-like",
        TRUE ~
          "Intermediate"
      )
    )
}

pathway_metadata <- pathway_metadata |>
  dplyr::mutate(
    Sex = factor(
      Sex,
      levels = c(
        "Female",
        "Male"
      )
    ),
    Site = factor(Site),
    ModelAxisGroup = factor(
      ModelAxisGroup,
      levels = c(
        "Female-like",
        "Intermediate",
        "Male-like"
      )
    )
  )

model_axis_group_summary <- pathway_metadata |>
  dplyr::count(
    ModelAxisGroup,
    Sex,
    name = "N"
  ) |>
  dplyr::arrange(
    ModelAxisGroup,
    Sex
  )

model_axis_parameters <- data.frame(
  Parameter = c(
    "Male_comp1_centroid",
    "Female_comp1_centroid",
    "Comp1_midpoint",
    "Centroid_distance",
    "Buffer_fraction",
    "Buffer_width"
  ),
  Value = c(
    male_comp1_centroid,
    female_comp1_centroid,
    comp1_midpoint,
    comp1_centroid_distance,
    model_axis_buffer_fraction,
    comp1_buffer
  ),
  stringsAsFactors = FALSE
)

utils::write.csv(
  pathway_metadata,
  file.path(
    statistics_dir,
    "T3_metadata_with_reconstructed_ModelAxisGroup.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  model_axis_group_summary,
  file.path(
    statistics_dir,
    "T3_ModelAxisGroup_by_Sex_sample_counts.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  model_axis_parameters,
  file.path(
    statistics_dir,
    "T3_ModelAxisGroup_reconstruction_parameters.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# W. PREPARE PATHWAY METADATA
# ------------------------------------------------------------------------------

pathway_names <- colnames(
  pathway_score_matrix
)

required_gene_set_metadata_columns <- c(
  "GeneSetName",
  "Category",
  "CategoryLabel",
  "gs_name",
  "gs_description",
  "n_genes_used_T3"
)

missing_gene_set_metadata_columns <- setdiff(
  required_gene_set_metadata_columns,
  colnames(gene_set_metadata)
)

if (length(missing_gene_set_metadata_columns) > 0) {
  stop(
    "gene_set_metadata is missing: ",
    paste(
      missing_gene_set_metadata_columns,
      collapse = ", "
    )
  )
}

pathway_gene_set_metadata <- gene_set_metadata |>
  dplyr::filter(
    GeneSetName %in%
      pathway_names
  ) |>
  dplyr::transmute(
    GeneSetName = as.character(GeneSetName),
    Category = as.character(Category),
    CategoryLabel = as.character(CategoryLabel),
    gs_name = as.character(gs_name),
    gs_description = as.character(gs_description),
    n_genes_used = safe_numeric(
      n_genes_used_T3
    ),
    PlotLabel = dplyr::case_when(
      !is.na(gs_name) &
        gs_name != "" ~
        gs_name,
      TRUE ~
        GeneSetName
    ),
    PlotLabel = gsub(
      "^GOBP_",
      "",
      PlotLabel
    ),
    PlotLabel = gsub(
      "^GOMF_",
      "",
      PlotLabel
    ),
    PlotLabel = gsub(
      "^GOCC_",
      "",
      PlotLabel
    ),
    PlotLabel = gsub(
      "^GO_",
      "",
      PlotLabel
    ),
    PlotLabel = gsub(
      "^HALLMARK_",
      "",
      PlotLabel
    ),
    PlotLabel = gsub(
      "^KEGG_",
      "",
      PlotLabel
    ),
    PlotLabel = gsub(
      "^REACTOME_",
      "",
      PlotLabel
    ),
    PlotLabel = gsub(
      "_",
      " ",
      PlotLabel
    ),
    PlotLabel = stringr::str_trunc(
      PlotLabel,
      width = 75
    )
  ) |>
  dplyr::distinct(
    GeneSetName,
    .keep_all = TRUE
  )


# ------------------------------------------------------------------------------
# X. RUN PATHWAY–AXIS MODELS
# ------------------------------------------------------------------------------

pathway_axis_results_list <- list()

pathway_axes_to_test <- c(
  "T3_sPLSDA_comp1",
  "T3_sPLSDA_comp2"
)

total_pathway_models <- length(pathway_names) *
  length(pathway_axes_to_test)

message(
  "Running ",
  total_pathway_models,
  " Site-adjusted Trial 3 pathway-axis models."
)

pathway_progress_bar <- utils::txtProgressBar(
  min = 0,
  max = total_pathway_models,
  style = 3
)

pathway_model_counter <- 0

for (
  axis_name in pathway_axes_to_test
) {
  
  for (
    pathway_name in pathway_names
  ) {
    
    pathway_model_counter <- pathway_model_counter + 1
    
    current_result <- fit_pathway_axis_adjusted_for_site(
      pathway_name = pathway_name,
      axis_name = axis_name,
      score_matrix = pathway_score_matrix,
      sample_metadata = pathway_metadata
    )
    
    if (!is.null(current_result)) {
      pathway_axis_results_list[[length(pathway_axis_results_list) + 1]] <- current_result
    }
    
    utils::setTxtProgressBar(
      pathway_progress_bar,
      pathway_model_counter
    )
  }
}

close(pathway_progress_bar)

if (length(pathway_axis_results_list) == 0) {
  stop(
    "No valid pathway-level axis models were produced."
  )
}

pathway_axis_results <- dplyr::bind_rows(
  pathway_axis_results_list
) |>
  dplyr::group_by(Axis) |>
  dplyr::mutate(
    FDRWithinAxis = stats::p.adjust(
      Pvalue,
      method = "BH"
    )
  ) |>
  dplyr::ungroup() |>
  dplyr::mutate(
    FDRGlobal = stats::p.adjust(
      Pvalue,
      method = "BH"
    ),
    Significance = significance_stars(
      Pvalue
    )
  ) |>
  dplyr::left_join(
    pathway_gene_set_metadata,
    by = "GeneSetName"
  ) |>
  dplyr::arrange(
    Axis,
    FDRWithinAxis,
    Pvalue,
    dplyr::desc(
      abs(StandardizedBeta)
    )
  )

candidate_pathway_axis_results <- pathway_axis_results |>
  dplyr::filter(
    Pvalue < pathway_nominal_p_threshold |
      FDRWithinAxis <
      pathway_fdr_threshold
  ) |>
  dplyr::arrange(
    Axis,
    FDRWithinAxis,
    Pvalue
  )

utils::write.csv(
  pathway_axis_results,
  file.path(
    statistics_dir,
    "T3_individual_pathway_sPLSDA_axis_effects_adjusted_for_Site.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  candidate_pathway_axis_results,
  file.path(
    statistics_dir,
    paste0(
      "T3_candidate_individual_pathways_by_sPLSDA_axis_",
      "adjusted_for_Site.csv"
    )
  ),
  row.names = FALSE
)

pathway_axis_results_wide <- pathway_axis_results |>
  dplyr::select(
    GeneSetName,
    Category,
    CategoryLabel,
    gs_name,
    gs_description,
    n_genes_used,
    Axis,
    StandardizedBeta,
    Pvalue,
    FDRWithinAxis,
    FDRGlobal,
    AdjustedR2
  ) |>
  tidyr::pivot_wider(
    names_from = Axis,
    values_from = c(
      StandardizedBeta,
      Pvalue,
      FDRWithinAxis,
      FDRGlobal,
      AdjustedR2
    )
  )

utils::write.csv(
  pathway_axis_results_wide,
  file.path(
    statistics_dir,
    "T3_individual_pathway_sPLSDA_axis_effects_wide.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# Y. SELECT PATHWAYS FOR FIGURES
# ------------------------------------------------------------------------------

top_pathways_by_axis <- pathway_axis_results |>
  dplyr::group_by(Axis) |>
  dplyr::arrange(
    FDRWithinAxis,
    Pvalue,
    dplyr::desc(
      abs(StandardizedBeta)
    ),
    .by_group = TRUE
  ) |>
  dplyr::slice_head(
    n = maximum_pathways_heatmap
  ) |>
  dplyr::ungroup()

top_heatmap_pathways <- top_pathways_by_axis |>
  dplyr::group_by(GeneSetName) |>
  dplyr::summarise(
    BestFDR = min(
      FDRWithinAxis,
      na.rm = TRUE
    ),
    BestPvalue = min(
      Pvalue,
      na.rm = TRUE
    ),
    MaximumAbsBeta = max(
      abs(StandardizedBeta),
      na.rm = TRUE
    ),
    .groups = "drop"
  ) |>
  dplyr::arrange(
    BestFDR,
    BestPvalue,
    dplyr::desc(
      MaximumAbsBeta
    )
  ) |>
  dplyr::slice_head(
    n = maximum_pathways_heatmap
  ) |>
  dplyr::pull(GeneSetName)

top_heatmap_pathways <- intersect(
  top_heatmap_pathways,
  pathway_names
)

top_comp1_pathways <- pathway_axis_results |>
  dplyr::filter(
    Axis == "T3_sPLSDA_comp1"
  ) |>
  dplyr::arrange(
    FDRWithinAxis,
    Pvalue,
    dplyr::desc(
      abs(StandardizedBeta)
    )
  ) |>
  dplyr::slice_head(
    n = maximum_pathways_boxplot
  ) |>
  dplyr::pull(GeneSetName)

top_comp1_pathways <- intersect(
  top_comp1_pathways,
  pathway_names
)

top_comp2_pathways <- pathway_axis_results |>
  dplyr::filter(
    Axis == "T3_sPLSDA_comp2"
  ) |>
  dplyr::arrange(
    FDRWithinAxis,
    Pvalue,
    dplyr::desc(
      abs(StandardizedBeta)
    )
  ) |>
  dplyr::slice_head(
    n = maximum_pathways_scatterplot
  ) |>
  dplyr::pull(GeneSetName)

top_comp2_pathways <- intersect(
  top_comp2_pathways,
  pathway_names
)

figure_pathway_manifest <- dplyr::bind_rows(
  data.frame(
    FigureSet = "Heatmap",
    GeneSetName = top_heatmap_pathways,
    stringsAsFactors = FALSE
  ),
  data.frame(
    FigureSet = "ModelAxisGroup_and_comp1",
    GeneSetName = top_comp1_pathways,
    stringsAsFactors = FALSE
  ),
  data.frame(
    FigureSet = "comp2",
    GeneSetName = top_comp2_pathways,
    stringsAsFactors = FALSE
  )
) |>
  dplyr::left_join(
    pathway_gene_set_metadata,
    by = "GeneSetName"
  )

utils::write.csv(
  figure_pathway_manifest,
  file.path(
    statistics_dir,
    "T3_pathways_selected_for_pathway_level_figures.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# Z. HEATMAP ORDERED BY T3 sPLS-DA COMPONENT 1
# ------------------------------------------------------------------------------

if (length(top_heatmap_pathways) >= 2) {
  
  heatmap_sample_order <- pathway_metadata |>
    dplyr::arrange(
      T3_sPLSDA_comp1
    ) |>
    dplyr::pull(Sample)
  
  pathway_heatmap_matrix <- pathway_score_matrix[
    heatmap_sample_order,
    top_heatmap_pathways,
    drop = FALSE
  ]
  
  pathway_heatmap_matrix <- t(
    pathway_heatmap_matrix
  )
  
  keep_heatmap_pathways <- apply(
    pathway_heatmap_matrix,
    1,
    function(x) {
      sum(is.finite(x)) >= 3 &&
        stats::sd(
          x,
          na.rm = TRUE
        ) > 0
    }
  )
  
  pathway_heatmap_matrix <- pathway_heatmap_matrix[
    keep_heatmap_pathways,
    ,
    drop = FALSE
  ]
  
  pathway_heatmap_scaled <- t(
    scale(
      t(pathway_heatmap_matrix)
    )
  )
  
  pathway_heatmap_scaled[
    !is.finite(pathway_heatmap_scaled)
  ] <- 0
  
  pathway_heatmap_labels <- pathway_gene_set_metadata$PlotLabel[
    match(
      rownames(pathway_heatmap_scaled),
      pathway_gene_set_metadata$GeneSetName
    )
  ]
  
  pathway_heatmap_labels[
    is.na(pathway_heatmap_labels)
  ] <- rownames(pathway_heatmap_scaled)[
    is.na(pathway_heatmap_labels)
  ]
  
  rownames(pathway_heatmap_scaled) <- make.unique(
    pathway_heatmap_labels
  )
  
  heatmap_annotation <- pathway_metadata |>
    dplyr::filter(
      Sample %in%
        heatmap_sample_order
    ) |>
    dplyr::arrange(
      match(
        Sample,
        heatmap_sample_order
      )
    ) |>
    dplyr::select(
      Sample,
      Sex,
      Site,
      ModelAxisGroup
    ) |>
    tibble::column_to_rownames(
      "Sample"
    )
  
  heatmap_annotation <- heatmap_annotation[
    colnames(pathway_heatmap_scaled),
    ,
    drop = FALSE
  ]
  
  sex_levels <- levels(
    pathway_metadata$Sex
  )
  
  sex_colors <- grDevices::rainbow(
    length(sex_levels)
  )
  
  names(sex_colors) <- sex_levels
  
  if ("Female" %in% sex_levels) {
    sex_colors["Female"] <- "gold"
  }
  
  if ("Male" %in% sex_levels) {
    sex_colors["Male"] <- "blue"
  }
  
  site_levels <- levels(
    pathway_metadata$Site
  )
  
  site_colors <- grDevices::rainbow(
    length(site_levels)
  )
  
  names(site_colors) <- site_levels
  
  model_axis_colors <- c(
    "Female-like" = "#FDC93D",
    "Intermediate" = "grey70",
    "Male-like" = "#2C7BB6"
  )
  
  heatmap_annotation_colors <- list(
    Sex = sex_colors,
    Site = site_colors,
    ModelAxisGroup = model_axis_colors
  )
  
  blue_white_yellow <- grDevices::colorRampPalette(
    c(
      "blue",
      "white",
      "gold"
    )
  )(100)
  
  maximum_absolute_heatmap_value <- max(
    abs(pathway_heatmap_scaled),
    na.rm = TRUE
  )
  
  if (
    !is.finite(maximum_absolute_heatmap_value) ||
    maximum_absolute_heatmap_value == 0
  ) {
    maximum_absolute_heatmap_value <- 1
  }
  
  heatmap_breaks <- seq(
    -maximum_absolute_heatmap_value,
    maximum_absolute_heatmap_value,
    length.out = 101
  )
  
  pathway_heatmap_object <- pheatmap::pheatmap(
    pathway_heatmap_scaled,
    color = blue_white_yellow,
    breaks = heatmap_breaks,
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    annotation_col = heatmap_annotation,
    annotation_colors = heatmap_annotation_colors,
    show_colnames = TRUE,
    show_rownames = TRUE,
    fontsize_row = 6,
    fontsize_col = 5,
    angle_col = 90,
    border_color = NA,
    main = paste0(
      "ssGSEA pathway activity ordered by ",
      "ZP1-excluded sPLS-DA component 1"
    ),
    silent = TRUE
  )
  
  pathway_heatmap_pdf <- file.path(
    pathway_heatmap_dir,
    "T3_ssGSEA_top_pathways_ordered_by_sPLSDA_comp1.pdf"
  )
  
  grDevices::pdf(
    pathway_heatmap_pdf,
    width = 14,
    height = max(
      8,
      0.24 *
        nrow(pathway_heatmap_scaled) +
        4
    )
  )
  
  grid::grid.newpage()
  grid::grid.draw(
    pathway_heatmap_object$gtable
  )
  
  grDevices::dev.off()
  
  pathway_heatmap_png <- file.path(
    pathway_heatmap_dir,
    "T3_ssGSEA_top_pathways_ordered_by_sPLSDA_comp1.png"
  )
  
  grDevices::png(
    pathway_heatmap_png,
    width = 3400,
    height = max(
      2200,
      95 *
        nrow(pathway_heatmap_scaled)
    ),
    res = 250
  )
  
  grid::grid.newpage()
  grid::grid.draw(
    pathway_heatmap_object$gtable
  )
  
  grDevices::dev.off()
  
  utils::write.csv(
    data.frame(
      PathwayLabel = rownames(
        pathway_heatmap_scaled
      ),
      pathway_heatmap_scaled,
      check.names = FALSE
    ),
    file.path(
      pathway_heatmap_dir,
      "T3_ssGSEA_heatmap_scaled_matrix.csv"
    ),
    row.names = FALSE
  )
  
  utils::write.csv(
    heatmap_annotation |>
      tibble::rownames_to_column(
        "Sample"
      ),
    file.path(
      pathway_heatmap_dir,
      "T3_ssGSEA_heatmap_sample_annotation.csv"
    ),
    row.names = FALSE
  )
  
} else {
  
  writeLines(
    "Heatmap skipped because fewer than two usable pathways were selected.",
    con = file.path(
      pathway_heatmap_dir,
      "T3_ssGSEA_top_pathways_ordered_by_comp1_SKIPPED.txt"
    )
  )
}


# ------------------------------------------------------------------------------
# AA. PATHWAY BOXPLOTS BY T3 ModelAxisGroup
# ------------------------------------------------------------------------------

if (length(top_comp1_pathways) > 0) {
  
  pathway_axis_group_data <- data.frame(
    Sample = pathway_metadata$Sample,
    Sex = pathway_metadata$Sex,
    Site = pathway_metadata$Site,
    ModelAxisGroup = pathway_metadata$ModelAxisGroup,
    T3_sPLSDA_comp1 = pathway_metadata$T3_sPLSDA_comp1,
    pathway_score_matrix[
      pathway_metadata$Sample,
      top_comp1_pathways,
      drop = FALSE
    ],
    check.names = FALSE
  ) |>
    tidyr::pivot_longer(
      cols = dplyr::all_of(
        top_comp1_pathways
      ),
      names_to = "GeneSetName",
      values_to = "ssGSEA_score"
    ) |>
    dplyr::left_join(
      pathway_gene_set_metadata |>
        dplyr::select(
          GeneSetName,
          CategoryLabel,
          PlotLabel
        ),
      by = "GeneSetName"
    )
  
  pathway_axis_group_figure <- ggplot2::ggplot(
    pathway_axis_group_data,
    ggplot2::aes(
      x = ModelAxisGroup,
      y = ssGSEA_score,
      fill = ModelAxisGroup
    )
  ) +
    ggplot2::geom_boxplot(
      outlier.shape = NA,
      alpha = 0.75
    ) +
    ggplot2::geom_jitter(
      ggplot2::aes(
        shape = Sex
      ),
      width = 0.15,
      height = 0,
      size = 2,
      alpha = 0.82
    ) +
    ggplot2::facet_wrap(
      ~ PlotLabel,
      scales = "free_y",
      ncol = 3
    ) +
    ggplot2::guides(
      fill = "none"
    ) +
    ggplot2::theme_bw(
      base_size = 10
    ) +
    ggplot2::labs(
      title = paste0(
        "Top ssGSEA pathways by ZP1-excluded ",
        "sPLS-DA model-axis group"
      ),
      subtitle = paste0(
        "ModelAxisGroup represents the comp1 gradient; ",
        "point shape represents biological Sex"
      ),
      x = "Model-axis group",
      y = "ssGSEA score",
      shape = "Sex"
    ) +
    ggplot2::theme(
      strip.text = ggplot2::element_text(
        size = 7
      ),
      axis.text.x = ggplot2::element_text(
        angle = 40,
        hjust = 1
      )
    )
  
  ggplot2::ggsave(
    filename = file.path(
      pathway_axis_group_dir,
      "T3_top_ssGSEA_pathways_by_ModelAxisGroup.pdf"
    ),
    plot = pathway_axis_group_figure,
    width = 12,
    height = 9
  )
  
  ggplot2::ggsave(
    filename = file.path(
      pathway_axis_group_dir,
      "T3_top_ssGSEA_pathways_by_ModelAxisGroup.png"
    ),
    plot = pathway_axis_group_figure,
    width = 12,
    height = 9,
    dpi = 300
  )
}


# ------------------------------------------------------------------------------
# AB. CREATE T3 comp1 AND comp2 SCATTERPLOTS
# ------------------------------------------------------------------------------

comp1_scatterplot <- make_pathway_axis_scatterplot(
  axis_name = "T3_sPLSDA_comp1",
  selected_pathways = top_comp1_pathways,
  output_basename = "T3_top_ssGSEA_pathways_vs_sPLSDA_comp1",
  pathway_metadata = pathway_metadata,
  pathway_score_matrix = pathway_score_matrix,
  pathway_gene_set_metadata = pathway_gene_set_metadata,
  pathway_scatter_dir = pathway_scatter_dir
)

comp2_scatterplot <- make_pathway_axis_scatterplot(
  axis_name = "T3_sPLSDA_comp2",
  selected_pathways = top_comp2_pathways,
  output_basename = "T3_top_ssGSEA_pathways_vs_sPLSDA_comp2",
  pathway_metadata = pathway_metadata,
  pathway_score_matrix = pathway_score_matrix,
  pathway_gene_set_metadata = pathway_gene_set_metadata,
  pathway_scatter_dir = pathway_scatter_dir
)


# ------------------------------------------------------------------------------
# AC. TRIAL 2 VS TRIAL 3 COMPARISON
# ------------------------------------------------------------------------------

comparison_completed <- FALSE

t2_category_scores <- data.frame()
t2_sex_results <- data.frame()
t2_axis_results <- data.frame()
t2_pathway_axis_results <- data.frame()

if (file.exists(t2_complete_ssgsea_object_file)) {
  
  t2_ssgsea_object <- readRDS(
    t2_complete_ssgsea_object_file
  )
  
  if (
    "category_scores" %in%
    names(t2_ssgsea_object)
  ) {
    t2_category_scores <- as.data.frame(
      t2_ssgsea_object$category_scores,
      check.names = FALSE
    )
  }
  
  if (
    "sex_adjusted_results" %in%
    names(t2_ssgsea_object)
  ) {
    t2_sex_results <- as.data.frame(
      t2_ssgsea_object$sex_adjusted_results,
      check.names = FALSE
    )
  }
  
  if (
    "axis_adjusted_results" %in%
    names(t2_ssgsea_object)
  ) {
    t2_axis_results <- as.data.frame(
      t2_ssgsea_object$axis_adjusted_results,
      check.names = FALSE
    )
  }
  
  if (
    "pathway_level_context" %in%
    names(t2_ssgsea_object)
  ) {
    
    if (
      "pathway_axis_results" %in%
      names(
        t2_ssgsea_object$pathway_level_context
      )
    ) {
      t2_pathway_axis_results <- as.data.frame(
        t2_ssgsea_object$pathway_level_context$pathway_axis_results,
        check.names = FALSE
      )
    }
  }
  
  if (
    nrow(t2_sex_results) > 0 &&
    nrow(t2_axis_results) > 0
  ) {
    
    category_sex_comparison <- t2_sex_results |>
      dplyr::transmute(
        Category = as.character(Category),
        CategoryLabel = as.character(CategoryLabel),
        Estimate_T2 = safe_numeric(Estimate),
        Pvalue_T2 = safe_numeric(Pvalue),
        FDR_T2 = safe_numeric(FDR)
      ) |>
      dplyr::full_join(
        sex_adjusted_results |>
          dplyr::transmute(
            Category = as.character(Category),
            CategoryLabel_T3 = as.character(CategoryLabel),
            Estimate_T3 = safe_numeric(Estimate),
            Pvalue_T3 = safe_numeric(Pvalue),
            FDR_T3 = safe_numeric(FDR)
          ),
        by = "Category"
      ) |>
      dplyr::mutate(
        CategoryLabel = dplyr::coalesce(
          CategoryLabel,
          CategoryLabel_T3
        ),
        DirectionAgreement = dplyr::case_when(
          is.na(Estimate_T2) |
            is.na(Estimate_T3) ~ NA,
          sign(Estimate_T2) ==
            sign(Estimate_T3) ~ TRUE,
          TRUE ~ FALSE
        )
      ) |>
      dplyr::select(
        -CategoryLabel_T3
      )
    
    utils::write.csv(
      category_sex_comparison,
      file.path(
        comparison_table_dir,
        "T2_vs_T3_ssGSEA_category_Sex_effect_comparison.csv"
      ),
      row.names = FALSE
    )
    
    t2_axis_results_standardized <- t2_axis_results |>
      dplyr::mutate(
        AxisNumber = dplyr::case_when(
          Predictor == "sPLSDA_comp1" ~ "comp1",
          Predictor == "sPLSDA_comp2" ~ "comp2",
          TRUE ~ as.character(Predictor)
        )
      ) |>
      dplyr::transmute(
        Category = as.character(Category),
        AxisNumber = AxisNumber,
        StandardizedBeta_T2 = safe_numeric(
          StandardizedBeta
        ),
        Pvalue_T2 = safe_numeric(Pvalue),
        FDR_T2 = safe_numeric(FDRWithinAxis)
      )
    
    t3_axis_results_standardized <- axis_adjusted_results |>
      dplyr::mutate(
        AxisNumber = dplyr::case_when(
          Predictor == "T3_sPLSDA_comp1" ~ "comp1",
          Predictor == "T3_sPLSDA_comp2" ~ "comp2",
          TRUE ~ as.character(Predictor)
        )
      ) |>
      dplyr::transmute(
        Category = as.character(Category),
        AxisNumber = AxisNumber,
        StandardizedBeta_T3 = safe_numeric(
          StandardizedBeta
        ),
        Pvalue_T3 = safe_numeric(Pvalue),
        FDR_T3 = safe_numeric(FDRWithinAxis)
      )
    
    category_axis_comparison <- dplyr::full_join(
      t2_axis_results_standardized,
      t3_axis_results_standardized,
      by = c(
        "Category",
        "AxisNumber"
      )
    ) |>
      dplyr::mutate(
        DirectionAgreement = dplyr::case_when(
          is.na(StandardizedBeta_T2) |
            is.na(StandardizedBeta_T3) ~ NA,
          sign(StandardizedBeta_T2) ==
            sign(StandardizedBeta_T3) ~ TRUE,
          TRUE ~ FALSE
        )
      )
    
    utils::write.csv(
      category_axis_comparison,
      file.path(
        comparison_table_dir,
        "T2_vs_T3_ssGSEA_category_axis_comparison.csv"
      ),
      row.names = FALSE
    )
    
    category_axis_scatterplot <- ggplot2::ggplot(
      category_axis_comparison,
      ggplot2::aes(
        x = StandardizedBeta_T2,
        y = StandardizedBeta_T3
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
      ggplot2::geom_abline(
        slope = 1,
        intercept = 0,
        linetype = "dashed"
      ) +
      ggplot2::geom_point(
        ggplot2::aes(
          shape = DirectionAgreement
        ),
        size = 3
      ) +
      ggplot2::geom_text(
        ggplot2::aes(
          label = Category
        ),
        size = 2.8,
        nudge_y = 0.02,
        check_overlap = TRUE
      ) +
      ggplot2::facet_wrap(
        ~ AxisNumber
      ) +
      ggplot2::theme_bw(
        base_size = 11
      ) +
      ggplot2::labs(
        title = "Trial 2 versus Trial 3 category-axis associations",
        subtitle = "Standardized Site-adjusted coefficients",
        x = "Trial 2 standardized beta",
        y = "Trial 3 standardized beta",
        shape = "Direction agreement"
      )
    
    ggplot2::ggsave(
      filename = file.path(
        comparison_figure_dir,
        "T2_vs_T3_ssGSEA_category_axis_beta_comparison.pdf"
      ),
      plot = category_axis_scatterplot,
      width = 9,
      height = 5.5
    )
    
    ggplot2::ggsave(
      filename = file.path(
        comparison_figure_dir,
        "T2_vs_T3_ssGSEA_category_axis_beta_comparison.png"
      ),
      plot = category_axis_scatterplot,
      width = 9,
      height = 5.5,
      dpi = 300
    )
    
    comparison_completed <- TRUE
  }
  
  if (
    nrow(t2_pathway_axis_results) > 0 &&
    nrow(pathway_axis_results) > 0
  ) {
    
    t2_pathway_comparison <- t2_pathway_axis_results |>
      dplyr::mutate(
        AxisNumber = dplyr::case_when(
          Axis == "sPLSDA_comp1" ~ "comp1",
          Axis == "sPLSDA_comp2" ~ "comp2",
          TRUE ~ as.character(Axis)
        )
      ) |>
      dplyr::transmute(
        GeneSetName = as.character(GeneSetName),
        AxisNumber = AxisNumber,
        StandardizedBeta_T2 = safe_numeric(
          StandardizedBeta
        ),
        Pvalue_T2 = safe_numeric(Pvalue),
        FDR_T2 = safe_numeric(FDRWithinAxis)
      )
    
    t3_pathway_comparison <- pathway_axis_results |>
      dplyr::mutate(
        AxisNumber = dplyr::case_when(
          Axis == "T3_sPLSDA_comp1" ~ "comp1",
          Axis == "T3_sPLSDA_comp2" ~ "comp2",
          TRUE ~ as.character(Axis)
        )
      ) |>
      dplyr::transmute(
        GeneSetName = as.character(GeneSetName),
        AxisNumber = AxisNumber,
        StandardizedBeta_T3 = safe_numeric(
          StandardizedBeta
        ),
        Pvalue_T3 = safe_numeric(Pvalue),
        FDR_T3 = safe_numeric(FDRWithinAxis)
      )
    
    pathway_axis_comparison <- dplyr::full_join(
      t2_pathway_comparison,
      t3_pathway_comparison,
      by = c(
        "GeneSetName",
        "AxisNumber"
      )
    ) |>
      dplyr::mutate(
        PresentT2 = !is.na(StandardizedBeta_T2),
        PresentT3 = !is.na(StandardizedBeta_T3),
        SignificantT2 = !is.na(FDR_T2) &
          FDR_T2 < pathway_fdr_threshold,
        SignificantT3 = !is.na(FDR_T3) &
          FDR_T3 < pathway_fdr_threshold,
        DirectionAgreement = dplyr::case_when(
          is.na(StandardizedBeta_T2) |
            is.na(StandardizedBeta_T3) ~ NA,
          sign(StandardizedBeta_T2) ==
            sign(StandardizedBeta_T3) ~ TRUE,
          TRUE ~ FALSE
        ),
        ComparisonStatus = dplyr::case_when(
          SignificantT2 &
            SignificantT3 ~ "Significant_both",
          SignificantT2 ~ "Significant_T2_only",
          SignificantT3 ~ "Significant_T3_only",
          TRUE ~ "Not_FDR_significant"
        )
      ) |>
      dplyr::left_join(
        pathway_gene_set_metadata |>
          dplyr::select(
            GeneSetName,
            Category,
            CategoryLabel,
            PlotLabel
          ),
        by = "GeneSetName"
      )
    
    utils::write.csv(
      pathway_axis_comparison,
      file.path(
        comparison_table_dir,
        "T2_vs_T3_individual_pathway_axis_comparison.csv"
      ),
      row.names = FALSE
    )
    
    pathway_overlap_counts <- pathway_axis_comparison |>
      dplyr::count(
        AxisNumber,
        ComparisonStatus,
        name = "NumberOfPathways"
      )
    
    utils::write.csv(
      pathway_overlap_counts,
      file.path(
        comparison_table_dir,
        "T2_vs_T3_pathway_significance_overlap_counts.csv"
      ),
      row.names = FALSE
    )
    
    pathway_beta_correlations <- pathway_axis_comparison |>
      dplyr::filter(
        is.finite(StandardizedBeta_T2),
        is.finite(StandardizedBeta_T3)
      ) |>
      dplyr::group_by(
        AxisNumber
      ) |>
      dplyr::summarise(
        PearsonCorrelation = stats::cor(
          StandardizedBeta_T2,
          StandardizedBeta_T3,
          method = "pearson"
        ),
        SpearmanCorrelation = stats::cor(
          StandardizedBeta_T2,
          StandardizedBeta_T3,
          method = "spearman"
        ),
        N = dplyr::n(),
        .groups = "drop"
      )
    
    utils::write.csv(
      pathway_beta_correlations,
      file.path(
        comparison_table_dir,
        "T2_vs_T3_pathway_beta_correlations.csv"
      ),
      row.names = FALSE
    )
  }
  
} else {
  
  warning(
    paste0(
      "Trial 2 canonical ssGSEA object was not found. ",
      "Trial 3 analysis completed, but T2 versus T3 comparison was skipped."
    )
  )
}


# ------------------------------------------------------------------------------
# AD. SAVE COMPLETE T3 OBJECT
# ------------------------------------------------------------------------------

t3_04_object <- list(
  
  analysis_name =
    "T3_04_ssGSEA_category_context_without_ZP1",
  
  scientific_focus = paste0(
    "Category- and pathway-level ssGSEA context using the ",
    "ZP1-excluded Trial 3 sPLS-DA axes and represented WGCNA modules, ",
    "with Site treated as a confounder."
  ),
  
  upstream_wgcna_object_file =
    t2_wgcna_object_file,
  
  upstream_t3_splsda_object_file =
    t3_splsda_object_file,
  
  upstream_t3_wgcna_object_file =
    t3_wgcna_object_file,
  
  reused_trial2_gene_set_file =
    t2_gene_set_rds_file,
  
  metadata =
    metadata,
  
  expression_samples_x_genes =
    expression_samples_x_genes,
  
  represented_modules =
    represented_modules,
  
  represented_module_eigengenes =
    represented_module_eigengenes,
  
  gene_sets =
    functional_gene_sets,
  
  gene_set_metadata =
    gene_set_metadata,
  
  ssgsea_scores_gene_sets_x_samples =
    ssgsea_scores_gene_sets_x_samples,
  
  ssgsea_scores_samples_x_gene_sets =
    ssgsea_scores_samples_x_gene_sets,
  
  ssgsea_scores_long =
    ssgsea_scores_long,
  
  category_scores =
    category_scores,
  
  category_scores_wide =
    category_scores_wide,
  
  sex_adjusted_results =
    sex_adjusted_results,
  
  axis_adjusted_results =
    axis_adjusted_results,
  
  module_adjusted_results =
    module_adjusted_results,
  
  candidate_sex_categories =
    candidate_sex_categories,
  
  candidate_axis_categories =
    candidate_axis_categories,
  
  candidate_module_categories =
    candidate_module_categories,
  
  axis_beta_matrix =
    axis_beta_matrix,
  
  axis_pvalue_matrix =
    axis_pvalue_matrix,
  
  axis_fdr_matrix =
    axis_fdr_matrix,
  
  module_beta_matrix =
    module_beta_matrix,
  
  module_pvalue_matrix =
    module_pvalue_matrix,
  
  module_fdr_matrix =
    module_fdr_matrix,
  
  pathway_level_context = list(
    
    metadata =
      pathway_metadata,
    
    ModelAxisGroup_parameters =
      model_axis_parameters,
    
    pathway_score_matrix =
      pathway_score_matrix,
    
    pathway_gene_set_metadata =
      pathway_gene_set_metadata,
    
    pathway_axis_results =
      pathway_axis_results,
    
    candidate_pathway_axis_results =
      candidate_pathway_axis_results,
    
    pathway_axis_results_wide =
      pathway_axis_results_wide,
    
    top_heatmap_pathways =
      top_heatmap_pathways,
    
    top_comp1_pathways =
      top_comp1_pathways,
    
    top_comp2_pathways =
      top_comp2_pathways,
    
    figure_pathway_manifest =
      figure_pathway_manifest
  ),
  
  comparison_completed =
    comparison_completed,
  
  parameters = list(
    
    known_sex_samples =
      nrow(metadata),
    
    categories =
      dplyr::n_distinct(
        gene_set_metadata$Category
      ),
    
    gene_sets_used =
      length(
        functional_gene_sets
      ),
    
    represented_modules =
      length(
        represented_module_names
      ),
    
    min_gene_set_size =
      min_gene_set_size,
    
    max_gene_set_size =
      max_gene_set_size,
    
    nominal_p_threshold =
      nominal_p_threshold,
    
    candidate_fdr_threshold =
      candidate_fdr_threshold,
    
    ssgsea_alpha =
      ssgsea_alpha,
    
    ssgsea_normalize =
      ssgsea_normalize,
    
    model_axis_buffer_fraction =
      model_axis_buffer_fraction,
    
    site_used_as_confounder =
      TRUE,
    
    maturity_TL_weight_used =
      FALSE,
    
    ANIMAL_031_TOKEN_used =
      FALSE,
    
    ZP1_excluded_before_sPLSDA =
      TRUE,
    
    Trial2_gene_sets_reused =
      TRUE
  )
)

canonical_object_file <- file.path(
  object_dir,
  "T3_04_ssGSEA_category_context_without_ZP1_complete_object.rds"
)

saveRDS(
  t3_04_object,
  canonical_object_file
)


# ------------------------------------------------------------------------------
# AE. FINAL SUMMARY
# ------------------------------------------------------------------------------

summary_table <- data.frame(
  Metric = c(
    "Known-sex wild samples",
    "Functional categories",
    "Trial 2 MSigDB gene sets reused",
    "Trial 3 represented WGCNA modules",
    "Sex models adjusted for Site",
    "Axis models adjusted for Site",
    "Module-category models adjusted for Site",
    "Individual pathways tested",
    "Pathway-axis models",
    "Candidate Sex categories",
    "Candidate axis-category associations",
    "Candidate module-category associations",
    "Candidate pathway-axis associations",
    "T2 versus T3 comparison completed",
    "ANIMAL_031_TOKEN included",
    "Maturity included",
    "TL included",
    "Weight included"
  ),
  Value = c(
    nrow(metadata),
    dplyr::n_distinct(
      gene_set_metadata$Category
    ),
    length(
      functional_gene_sets
    ),
    length(
      represented_module_names
    ),
    nrow(
      sex_adjusted_results
    ),
    nrow(
      axis_adjusted_results
    ),
    nrow(
      module_adjusted_results
    ),
    length(
      pathway_names
    ),
    nrow(
      pathway_axis_results
    ),
    nrow(
      candidate_sex_categories
    ),
    nrow(
      candidate_axis_categories
    ),
    nrow(
      candidate_module_categories
    ),
    nrow(
      candidate_pathway_axis_results
    ),
    comparison_completed,
    "No",
    "No",
    "No",
    "No"
  ),
  stringsAsFactors = FALSE
)

utils::write.csv(
  summary_table,
  file.path(
    ssgsea_dir,
    "T3_04_ssGSEA_category_context_without_ZP1_summary.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# AF. CHECK FIGURE FILES
# ------------------------------------------------------------------------------

figure_check <- data.frame(
  Figure = c(
    "T3_ssGSEA_category_scores_by_Sex_adjusted_for_Site.pdf",
    "T3_ssGSEA_categories_vs_sPLSDA_axes_adjusted_for_Site.pdf",
    "T3_WGCNA_modules_vs_ssGSEA_categories_adjusted_for_Site.pdf",
    "T3_ssGSEA_top_pathways_ordered_by_sPLSDA_comp1.pdf",
    "T3_top_ssGSEA_pathways_by_ModelAxisGroup.pdf",
    "T3_top_ssGSEA_pathways_vs_sPLSDA_comp1.pdf",
    "T3_top_ssGSEA_pathways_vs_sPLSDA_comp2.pdf"
  ),
  Path = c(
    file.path(
      sex_figure_dir,
      "T3_ssGSEA_category_scores_by_Sex_adjusted_for_Site.pdf"
    ),
    axis_heatmap_pdf,
    module_heatmap_pdf,
    file.path(
      pathway_heatmap_dir,
      "T3_ssGSEA_top_pathways_ordered_by_sPLSDA_comp1.pdf"
    ),
    file.path(
      pathway_axis_group_dir,
      "T3_top_ssGSEA_pathways_by_ModelAxisGroup.pdf"
    ),
    file.path(
      pathway_scatter_dir,
      "T3_top_ssGSEA_pathways_vs_sPLSDA_comp1.pdf"
    ),
    file.path(
      pathway_scatter_dir,
      "T3_top_ssGSEA_pathways_vs_sPLSDA_comp2.pdf"
    )
  ),
  stringsAsFactors = FALSE
) |>
  dplyr::mutate(
    Exists = file.exists(Path),
    SizeBytes = dplyr::if_else(
      Exists,
      as.numeric(
        file.info(Path)$size
      ),
      NA_real_
    )
  )

utils::write.csv(
  figure_check,
  file.path(
    figure_dir,
    "T3_figure_file_check.csv"
  ),
  row.names = FALSE
)

print(
  figure_check
)


# ------------------------------------------------------------------------------
# AG. README AND SESSION INFORMATION
# ------------------------------------------------------------------------------

script_end_time <- Sys.time()

elapsed_minutes <- as.numeric(
  difftime(
    script_end_time,
    script_start_time,
    units = "mins"
  )
)

readme_lines <- c(
  
  "T3_04 ssGSEA CATEGORY AND PATHWAY CONTEXT WITHOUT ZP1",
  "=====================================================",
  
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
  
  "- 48 wild individuals with known sex.",
  
  "- ANIMAL_031_TOKEN excluded from inference.",
  
  "",
  
  "PRIMARY MODELS",
  
  "- scale(CategoryScore) ~ Site + Sex",
  
  "- scale(CategoryScore) ~ Site + scale(T3_sPLSDA_comp1)",
  
  "- scale(CategoryScore) ~ Site + scale(T3_sPLSDA_comp2)",
  
  paste0(
    "- scale(CategoryScore) ~ Site + ",
    "scale(T3 represented WGCNA module eigengene)"
  ),
  
  paste0(
    "- scale(PathwayScore) ~ Site + ",
    "scale(T3_sPLSDA_comp1)"
  ),
  
  paste0(
    "- scale(PathwayScore) ~ Site + ",
    "scale(T3_sPLSDA_comp2)"
  ),
  
  "",
  
  "TRIAL 2 COMPARABILITY",
  
  "- Exact Trial 2 MSigDB gene sets were reused.",
  
  "- The same official WGCNA expression matrix was used.",
  
  "- The key changed variables are the ZP1-excluded sPLS-DA axes",
  
  "  and the WGCNA modules represented by the ZP1-excluded signature.",
  
  "",
  
  "VARIABLES NOT INCLUDED",
  
  "- Maturity",
  
  "- TL",
  
  "- Weight",
  
  "",
  
  "CANONICAL OBJECT",
  
  paste0(
    "- ",
    canonical_object_file
  ),
  
  "",
  
  "COMPARISON OUTPUT",
  
  paste0(
    "- ",
    comparison_dir
  )
)

writeLines(
  readme_lines,
  con = file.path(
    ssgsea_dir,
    "README_T3_04_ssGSEA_category_context_without_ZP1.txt"
  )
)

capture.output(
  sessionInfo(),
  file = file.path(
    log_dir,
    "sessionInfo_T3_04_ssGSEA_category_context_without_ZP1.txt"
  )
)


# ------------------------------------------------------------------------------
# AH. COMPLETION MESSAGE
# ------------------------------------------------------------------------------

message("")
message(
  "T3_04 ssGSEA category and pathway context completed successfully."
)

message(
  "Known-sex samples: ",
  nrow(metadata)
)

message(
  "Functional categories: ",
  dplyr::n_distinct(
    gene_set_metadata$Category
  )
)

message(
  "Trial 2 gene sets reused: ",
  length(functional_gene_sets)
)

message(
  "Trial 3 represented WGCNA modules: ",
  length(represented_module_names)
)

message(
  "Sex categories with nominal p < 0.05 or FDR < 0.10: ",
  nrow(candidate_sex_categories)
)

message(
  "Axis-category candidates: ",
  nrow(candidate_axis_categories)
)

message(
  "Module-category candidates: ",
  nrow(candidate_module_categories)
)

message(
  "Individual pathways tested: ",
  length(pathway_names)
)

message(
  "Candidate pathway-axis associations: ",
  nrow(candidate_pathway_axis_results)
)

message(
  "Male comp1 centroid: ",
  round(
    male_comp1_centroid,
    4
  )
)

message(
  "Female comp1 centroid: ",
  round(
    female_comp1_centroid,
    4
  )
)

message(
  "Trial 2 versus Trial 3 comparison completed: ",
  comparison_completed
)

message(
  "Canonical object: ",
  canonical_object_file
)

message(
  "Figures directory: ",
  figure_dir
)

message(
  "Comparison directory: ",
  comparison_dir
)

# ------------------------------------------------------------------------------
# AI. CROSS-COMPONENT COMPARISON BETWEEN TRIAL 2 AND TRIAL 3
#
# PURPOSE
# -------
# Evaluate whether the biological information represented by the Trial 2
# sPLS-DA components remained in the same Trial 3 components, changed sign,
# or migrated between components after excluding ZP1.
#
# FOUR PAIRS TESTED
# -----------------
# T2 comp1 versus T3 comp1
# T2 comp1 versus T3 comp2
# T2 comp2 versus T3 comp1
# T2 comp2 versus T3 comp2
#
# OUTPUTS
# -------
# - Category-level cross-component comparisons
# - Pathway-level cross-component comparisons
# - Pearson and Spearman correlation matrices
# - Direct versus swapped component-matching scores
# - Scatterplots and correlation heatmaps
# - Separate RDS object
# - Appended records in the existing README
# ------------------------------------------------------------------------------

cross_component_comparison_completed <- FALSE

cross_component_category_rows <- data.frame()
cross_component_category_summary <- data.frame()
cross_component_pathway_rows <- data.frame()
cross_component_pathway_summary <- data.frame()

category_cross_correlation_matrix <- matrix(
  NA_real_,
  nrow = 2,
  ncol = 2,
  dimnames = list(
    c(
      "T2_comp1",
      "T2_comp2"
    ),
    c(
      "T3_comp1",
      "T3_comp2"
    )
  )
)

pathway_cross_correlation_matrix <- matrix(
  NA_real_,
  nrow = 2,
  ncol = 2,
  dimnames = list(
    c(
      "T2_comp1",
      "T2_comp2"
    ),
    c(
      "T3_comp1",
      "T3_comp2"
    )
  )
)

cross_component_safe_correlation <- function(
    x,
    y,
    method = "spearman"
) {
  
  valid_rows <- (
    is.finite(x) &
      is.finite(y)
  )
  
  x_valid <- x[valid_rows]
  y_valid <- y[valid_rows]
  
  if (
    length(x_valid) < 4 ||
    stats::sd(x_valid) == 0 ||
    stats::sd(y_valid) == 0
  ) {
    return(
      c(
        Correlation = NA_real_,
        Pvalue = NA_real_,
        N = length(x_valid)
      )
    )
  }
  
  test_result <- suppressWarnings(
    stats::cor.test(
      x_valid,
      y_valid,
      method = method,
      exact = FALSE
    )
  )
  
  c(
    Correlation = unname(test_result$estimate),
    Pvalue = test_result$p.value,
    N = length(x_valid)
  )
}


# ------------------------------------------------------------------------------
# AI.1. STANDARDIZE TRIAL 2 AND TRIAL 3 CATEGORY-AXIS RESULTS
# ------------------------------------------------------------------------------

if (
  exists("t2_axis_results") &&
  exists("axis_adjusted_results") &&
  nrow(t2_axis_results) > 0 &&
  nrow(axis_adjusted_results) > 0
) {
  
  t2_category_axis_cross <- t2_axis_results |>
    dplyr::mutate(
      T2Axis = dplyr::case_when(
        Predictor == "sPLSDA_comp1" ~ "T2_comp1",
        Predictor == "sPLSDA_comp2" ~ "T2_comp2",
        TRUE ~ NA_character_
      )
    ) |>
    dplyr::filter(
      !is.na(T2Axis)
    ) |>
    dplyr::transmute(
      Category = as.character(Category),
      CategoryLabelT2 = as.character(CategoryLabel),
      T2Axis = T2Axis,
      BetaT2 = safe_numeric(StandardizedBeta),
      PvalueT2 = safe_numeric(Pvalue),
      FDRT2 = safe_numeric(FDRWithinAxis)
    )
  
  t3_category_axis_cross <- axis_adjusted_results |>
    dplyr::mutate(
      T3Axis = dplyr::case_when(
        Predictor == "T3_sPLSDA_comp1" ~ "T3_comp1",
        Predictor == "T3_sPLSDA_comp2" ~ "T3_comp2",
        TRUE ~ NA_character_
      )
    ) |>
    dplyr::filter(
      !is.na(T3Axis)
    ) |>
    dplyr::transmute(
      Category = as.character(Category),
      CategoryLabelT3 = as.character(CategoryLabel),
      T3Axis = T3Axis,
      BetaT3 = safe_numeric(StandardizedBeta),
      PvalueT3 = safe_numeric(Pvalue),
      FDRT3 = safe_numeric(FDRWithinAxis)
    )
  
  category_axis_pairs <- tidyr::crossing(
    T2Axis = c(
      "T2_comp1",
      "T2_comp2"
    ),
    T3Axis = c(
      "T3_comp1",
      "T3_comp2"
    )
  )
  
  category_pair_rows_list <- vector(
    mode = "list",
    length = nrow(category_axis_pairs)
  )
  
  category_pair_summary_list <- vector(
    mode = "list",
    length = nrow(category_axis_pairs)
  )
  
  for (
    pair_index in
    seq_len(nrow(category_axis_pairs))
  ) {
    
    current_t2_axis <- category_axis_pairs$T2Axis[pair_index]
    current_t3_axis <- category_axis_pairs$T3Axis[pair_index]
    
    current_pair_data <- t2_category_axis_cross |>
      dplyr::filter(
        T2Axis == current_t2_axis
      ) |>
      dplyr::inner_join(
        t3_category_axis_cross |>
          dplyr::filter(
            T3Axis == current_t3_axis
          ),
        by = "Category"
      ) |>
      dplyr::mutate(
        CategoryLabel = dplyr::coalesce(
          CategoryLabelT2,
          CategoryLabelT3
        ),
        AxisPair = paste0(
          current_t2_axis,
          "_vs_",
          current_t3_axis
        ),
        DirectionAgreement = dplyr::case_when(
          !is.finite(BetaT2) |
            !is.finite(BetaT3) ~ NA,
          sign(BetaT2) ==
            sign(BetaT3) ~ TRUE,
          TRUE ~ FALSE
        ),
        SignificantT2 = (
          is.finite(FDRT2) &
            FDRT2 <
            candidate_fdr_threshold
        ),
        SignificantT3 = (
          is.finite(FDRT3) &
            FDRT3 <
            candidate_fdr_threshold
        )
      )
    
    pearson_result <- cross_component_safe_correlation(
      x = current_pair_data$BetaT2,
      y = current_pair_data$BetaT3,
      method = "pearson"
    )
    
    spearman_result <- cross_component_safe_correlation(
      x = current_pair_data$BetaT2,
      y = current_pair_data$BetaT3,
      method = "spearman"
    )
    
    category_pair_rows_list[[pair_index]] <- current_pair_data
    
    category_pair_summary_list[[pair_index]] <- data.frame(
      T2Axis = current_t2_axis,
      T3Axis = current_t3_axis,
      AxisPair = paste0(
        current_t2_axis,
        "_vs_",
        current_t3_axis
      ),
      PearsonCorrelation = pearson_result["Correlation"],
      PearsonPvalue = pearson_result["Pvalue"],
      SpearmanCorrelation = spearman_result["Correlation"],
      SpearmanPvalue = spearman_result["Pvalue"],
      NCategories = spearman_result["N"],
      DirectionAgreementN = sum(
        current_pair_data$DirectionAgreement,
        na.rm = TRUE
      ),
      DirectionAgreementFraction = mean(
        current_pair_data$DirectionAgreement,
        na.rm = TRUE
      ),
      SignificantBothN = sum(
        current_pair_data$SignificantT2 &
          current_pair_data$SignificantT3,
        na.rm = TRUE
      ),
      SignOrientation = dplyr::case_when(
        is.na(
          spearman_result["Correlation"]
        ) ~ "Undetermined",
        spearman_result["Correlation"] >= 0 ~
          "Same_orientation",
        TRUE ~
          "Opposite_orientation"
      ),
      stringsAsFactors = FALSE
    )
  }
  
  cross_component_category_rows <- dplyr::bind_rows(
    category_pair_rows_list
  )
  
  cross_component_category_summary <- dplyr::bind_rows(
    category_pair_summary_list
  ) |>
    dplyr::mutate(
      AbsoluteSpearmanCorrelation = abs(
        SpearmanCorrelation
      ),
      AbsolutePearsonCorrelation = abs(
        PearsonCorrelation
      )
    ) |>
    dplyr::arrange(
      dplyr::desc(
        AbsoluteSpearmanCorrelation
      ),
      dplyr::desc(
        AbsolutePearsonCorrelation
      )
    )
  
  for (
    summary_index in
    seq_len(nrow(cross_component_category_summary))
  ) {
    
    current_t2_axis <- cross_component_category_summary$T2Axis[
      summary_index
    ]
    
    current_t3_axis <- cross_component_category_summary$T3Axis[
      summary_index
    ]
    
    category_cross_correlation_matrix[
      current_t2_axis,
      current_t3_axis
    ] <- cross_component_category_summary$SpearmanCorrelation[
      summary_index
    ]
  }
  
  utils::write.csv(
    cross_component_category_rows,
    file.path(
      comparison_table_dir,
      "T2_vs_T3_ssGSEA_category_cross_component_comparison.csv"
    ),
    row.names = FALSE
  )
  
  utils::write.csv(
    cross_component_category_summary,
    file.path(
      comparison_table_dir,
      "T2_vs_T3_ssGSEA_category_cross_component_correlation_summary.csv"
    ),
    row.names = FALSE
  )
  
  utils::write.csv(
    data.frame(
      T2Axis = rownames(
        category_cross_correlation_matrix
      ),
      category_cross_correlation_matrix,
      check.names = FALSE
    ),
    file.path(
      comparison_table_dir,
      "T2_vs_T3_ssGSEA_category_cross_component_Spearman_matrix.csv"
    ),
    row.names = FALSE
  )
}


# ------------------------------------------------------------------------------
# AI.2. STANDARDIZE TRIAL 2 AND TRIAL 3 PATHWAY-AXIS RESULTS
# ------------------------------------------------------------------------------

if (
  exists("t2_pathway_axis_results") &&
  exists("pathway_axis_results") &&
  nrow(t2_pathway_axis_results) > 0 &&
  nrow(pathway_axis_results) > 0
) {
  
  t2_pathway_axis_cross <- t2_pathway_axis_results |>
    dplyr::mutate(
      T2Axis = dplyr::case_when(
        Axis == "sPLSDA_comp1" ~ "T2_comp1",
        Axis == "sPLSDA_comp2" ~ "T2_comp2",
        TRUE ~ NA_character_
      )
    ) |>
    dplyr::filter(
      !is.na(T2Axis)
    ) |>
    dplyr::transmute(
      GeneSetName = as.character(GeneSetName),
      T2Axis = T2Axis,
      BetaT2 = safe_numeric(StandardizedBeta),
      PvalueT2 = safe_numeric(Pvalue),
      FDRT2 = safe_numeric(FDRWithinAxis)
    )
  
  t3_pathway_axis_cross <- pathway_axis_results |>
    dplyr::mutate(
      T3Axis = dplyr::case_when(
        Axis == "T3_sPLSDA_comp1" ~ "T3_comp1",
        Axis == "T3_sPLSDA_comp2" ~ "T3_comp2",
        TRUE ~ NA_character_
      )
    ) |>
    dplyr::filter(
      !is.na(T3Axis)
    ) |>
    dplyr::transmute(
      GeneSetName = as.character(GeneSetName),
      T3Axis = T3Axis,
      BetaT3 = safe_numeric(StandardizedBeta),
      PvalueT3 = safe_numeric(Pvalue),
      FDRT3 = safe_numeric(FDRWithinAxis)
    )
  
  pathway_axis_pairs <- tidyr::crossing(
    T2Axis = c(
      "T2_comp1",
      "T2_comp2"
    ),
    T3Axis = c(
      "T3_comp1",
      "T3_comp2"
    )
  )
  
  pathway_pair_rows_list <- vector(
    mode = "list",
    length = nrow(pathway_axis_pairs)
  )
  
  pathway_pair_summary_list <- vector(
    mode = "list",
    length = nrow(pathway_axis_pairs)
  )
  
  for (
    pair_index in
    seq_len(nrow(pathway_axis_pairs))
  ) {
    
    current_t2_axis <- pathway_axis_pairs$T2Axis[pair_index]
    current_t3_axis <- pathway_axis_pairs$T3Axis[pair_index]
    
    current_pair_data <- t2_pathway_axis_cross |>
      dplyr::filter(
        T2Axis == current_t2_axis
      ) |>
      dplyr::inner_join(
        t3_pathway_axis_cross |>
          dplyr::filter(
            T3Axis == current_t3_axis
          ),
        by = "GeneSetName"
      ) |>
      dplyr::left_join(
        pathway_gene_set_metadata |>
          dplyr::select(
            GeneSetName,
            Category,
            CategoryLabel,
            PlotLabel
          ),
        by = "GeneSetName"
      ) |>
      dplyr::mutate(
        AxisPair = paste0(
          current_t2_axis,
          "_vs_",
          current_t3_axis
        ),
        DirectionAgreement = dplyr::case_when(
          !is.finite(BetaT2) |
            !is.finite(BetaT3) ~ NA,
          sign(BetaT2) ==
            sign(BetaT3) ~ TRUE,
          TRUE ~ FALSE
        ),
        SignificantT2 = (
          is.finite(FDRT2) &
            FDRT2 <
            pathway_fdr_threshold
        ),
        SignificantT3 = (
          is.finite(FDRT3) &
            FDRT3 <
            pathway_fdr_threshold
        ),
        SignificanceStatus = dplyr::case_when(
          SignificantT2 &
            SignificantT3 ~
            "Significant_both",
          SignificantT2 ~
            "Significant_T2_only",
          SignificantT3 ~
            "Significant_T3_only",
          TRUE ~
            "Not_FDR_significant"
        )
      )
    
    pearson_result <- cross_component_safe_correlation(
      x = current_pair_data$BetaT2,
      y = current_pair_data$BetaT3,
      method = "pearson"
    )
    
    spearman_result <- cross_component_safe_correlation(
      x = current_pair_data$BetaT2,
      y = current_pair_data$BetaT3,
      method = "spearman"
    )
    
    pathway_pair_rows_list[[pair_index]] <- current_pair_data
    
    pathway_pair_summary_list[[pair_index]] <- data.frame(
      T2Axis = current_t2_axis,
      T3Axis = current_t3_axis,
      AxisPair = paste0(
        current_t2_axis,
        "_vs_",
        current_t3_axis
      ),
      PearsonCorrelation = pearson_result["Correlation"],
      PearsonPvalue = pearson_result["Pvalue"],
      SpearmanCorrelation = spearman_result["Correlation"],
      SpearmanPvalue = spearman_result["Pvalue"],
      NPathways = spearman_result["N"],
      DirectionAgreementN = sum(
        current_pair_data$DirectionAgreement,
        na.rm = TRUE
      ),
      DirectionAgreementFraction = mean(
        current_pair_data$DirectionAgreement,
        na.rm = TRUE
      ),
      SignificantBothN = sum(
        current_pair_data$SignificantT2 &
          current_pair_data$SignificantT3,
        na.rm = TRUE
      ),
      SignificantT2OnlyN = sum(
        current_pair_data$SignificantT2 &
          !current_pair_data$SignificantT3,
        na.rm = TRUE
      ),
      SignificantT3OnlyN = sum(
        !current_pair_data$SignificantT2 &
          current_pair_data$SignificantT3,
        na.rm = TRUE
      ),
      SignOrientation = dplyr::case_when(
        is.na(
          spearman_result["Correlation"]
        ) ~ "Undetermined",
        spearman_result["Correlation"] >= 0 ~
          "Same_orientation",
        TRUE ~
          "Opposite_orientation"
      ),
      stringsAsFactors = FALSE
    )
  }
  
  cross_component_pathway_rows <- dplyr::bind_rows(
    pathway_pair_rows_list
  )
  
  cross_component_pathway_summary <- dplyr::bind_rows(
    pathway_pair_summary_list
  ) |>
    dplyr::mutate(
      AbsoluteSpearmanCorrelation = abs(
        SpearmanCorrelation
      ),
      AbsolutePearsonCorrelation = abs(
        PearsonCorrelation
      )
    ) |>
    dplyr::arrange(
      dplyr::desc(
        AbsoluteSpearmanCorrelation
      ),
      dplyr::desc(
        AbsolutePearsonCorrelation
      )
    )
  
  for (
    summary_index in
    seq_len(nrow(cross_component_pathway_summary))
  ) {
    
    current_t2_axis <- cross_component_pathway_summary$T2Axis[
      summary_index
    ]
    
    current_t3_axis <- cross_component_pathway_summary$T3Axis[
      summary_index
    ]
    
    pathway_cross_correlation_matrix[
      current_t2_axis,
      current_t3_axis
    ] <- cross_component_pathway_summary$SpearmanCorrelation[
      summary_index
    ]
  }
  
  utils::write.csv(
    cross_component_pathway_rows,
    file.path(
      comparison_table_dir,
      "T2_vs_T3_ssGSEA_pathway_cross_component_comparison.csv"
    ),
    row.names = FALSE
  )
  
  utils::write.csv(
    cross_component_pathway_summary,
    file.path(
      comparison_table_dir,
      "T2_vs_T3_ssGSEA_pathway_cross_component_correlation_summary.csv"
    ),
    row.names = FALSE
  )
  
  utils::write.csv(
    data.frame(
      T2Axis = rownames(
        pathway_cross_correlation_matrix
      ),
      pathway_cross_correlation_matrix,
      check.names = FALSE
    ),
    file.path(
      comparison_table_dir,
      "T2_vs_T3_ssGSEA_pathway_cross_component_Spearman_matrix.csv"
    ),
    row.names = FALSE
  )
}


# ------------------------------------------------------------------------------
# AI.3. DIRECT VERSUS SWAPPED COMPONENT-MATCHING TEST
# ------------------------------------------------------------------------------

component_matching_summary <- data.frame()

if (
  nrow(cross_component_category_summary) == 4 &&
  nrow(cross_component_pathway_summary) == 4
) {
  
  get_pair_correlation <- function(
    summary_table,
    t2_axis,
    t3_axis
  ) {
    
    matched_value <- summary_table |>
      dplyr::filter(
        T2Axis == t2_axis,
        T3Axis == t3_axis
      ) |>
      dplyr::pull(
        SpearmanCorrelation
      )
    
    if (length(matched_value) == 0) {
      return(NA_real_)
    }
    
    matched_value[1]
  }
  
  category_direct_score <- sum(
    abs(
      c(
        get_pair_correlation(
          cross_component_category_summary,
          "T2_comp1",
          "T3_comp1"
        ),
        get_pair_correlation(
          cross_component_category_summary,
          "T2_comp2",
          "T3_comp2"
        )
      )
    ),
    na.rm = TRUE
  )
  
  category_swapped_score <- sum(
    abs(
      c(
        get_pair_correlation(
          cross_component_category_summary,
          "T2_comp1",
          "T3_comp2"
        ),
        get_pair_correlation(
          cross_component_category_summary,
          "T2_comp2",
          "T3_comp1"
        )
      )
    ),
    na.rm = TRUE
  )
  
  pathway_direct_score <- sum(
    abs(
      c(
        get_pair_correlation(
          cross_component_pathway_summary,
          "T2_comp1",
          "T3_comp1"
        ),
        get_pair_correlation(
          cross_component_pathway_summary,
          "T2_comp2",
          "T3_comp2"
        )
      )
    ),
    na.rm = TRUE
  )
  
  pathway_swapped_score <- sum(
    abs(
      c(
        get_pair_correlation(
          cross_component_pathway_summary,
          "T2_comp1",
          "T3_comp2"
        ),
        get_pair_correlation(
          cross_component_pathway_summary,
          "T2_comp2",
          "T3_comp1"
        )
      )
    ),
    na.rm = TRUE
  )
  
  component_matching_summary <- data.frame(
    AnalysisLevel = c(
      "Category",
      "Category",
      "Pathway",
      "Pathway"
    ),
    MatchingScheme = c(
      "Direct",
      "Swapped",
      "Direct",
      "Swapped"
    ),
    AbsoluteSpearmanSum = c(
      category_direct_score,
      category_swapped_score,
      pathway_direct_score,
      pathway_swapped_score
    ),
    stringsAsFactors = FALSE
  ) |>
    dplyr::group_by(
      AnalysisLevel
    ) |>
    dplyr::mutate(
      PreferredMatching = (
        AbsoluteSpearmanSum ==
          max(
            AbsoluteSpearmanSum,
            na.rm = TRUE
          )
      )
    ) |>
    dplyr::ungroup()
  
  utils::write.csv(
    component_matching_summary,
    file.path(
      comparison_table_dir,
      "T2_vs_T3_ssGSEA_direct_vs_swapped_component_matching.csv"
    ),
    row.names = FALSE
  )
}


# ------------------------------------------------------------------------------
# AI.4. CROSS-COMPONENT SCATTERPLOTS
# ------------------------------------------------------------------------------

if (nrow(cross_component_pathway_rows) > 0) {
  
  pathway_cross_scatterplot <- ggplot2::ggplot(
    cross_component_pathway_rows,
    ggplot2::aes(
      x = BetaT2,
      y = BetaT3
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
    ggplot2::geom_smooth(
      ggplot2::aes(
        group = 1
      ),
      method = "lm",
      formula = y ~ x,
      se = FALSE,
      color = "black",
      linewidth = 0.55
    ) +
    ggplot2::geom_point(
      ggplot2::aes(
        shape = SignificanceStatus
      ),
      size = 2.1,
      alpha = 0.75
    ) +
    ggplot2::facet_grid(
      T2Axis ~ T3Axis
    ) +
    ggplot2::theme_bw(
      base_size = 10
    ) +
    ggplot2::labs(
      title = paste0(
        "Cross-component comparison of individual ",
        "ssGSEA pathway associations"
      ),
      subtitle = paste0(
        "All Trial 2 and Trial 3 component combinations; ",
        "Site-adjusted standardized coefficients"
      ),
      x = "Trial 2 standardized beta",
      y = "Trial 3 standardized beta",
      shape = "FDR significance"
    ) +
    ggplot2::theme(
      legend.position = "bottom",
      plot.title = ggplot2::element_text(
        face = "bold"
      )
    )
  
  ggplot2::ggsave(
    filename = file.path(
      comparison_figure_dir,
      "T2_vs_T3_ssGSEA_pathway_cross_component_scatterplots.pdf"
    ),
    plot = pathway_cross_scatterplot,
    width = 10,
    height = 8
  )
  
  ggplot2::ggsave(
    filename = file.path(
      comparison_figure_dir,
      "T2_vs_T3_ssGSEA_pathway_cross_component_scatterplots.png"
    ),
    plot = pathway_cross_scatterplot,
    width = 10,
    height = 8,
    dpi = 300
  )
}

# ------------------------------------------------------------------------------
# AI.5. SPEARMAN CORRELATION HEATMAPS
# ------------------------------------------------------------------------------

if (
  any(
    is.finite(
      category_cross_correlation_matrix
    )
  )
) {
  
  category_cross_heatmap <- pheatmap::pheatmap(
    category_cross_correlation_matrix,
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    display_numbers = TRUE,
    number_format = "%.2f",
    border_color = NA,
    main = paste0(
      "Category-level cross-component ",
      "Spearman correlations"
    ),
    silent = TRUE
  )
  
  category_cross_heatmap_pdf <- file.path(
    comparison_figure_dir,
    "T2_vs_T3_ssGSEA_category_cross_component_Spearman_heatmap.pdf"
  )
  
  grDevices::pdf(
    category_cross_heatmap_pdf,
    width = 6,
    height = 5
  )
  
  grid::grid.newpage()
  grid::grid.draw(
    category_cross_heatmap$gtable
  )
  
  grDevices::dev.off()
  
  category_cross_heatmap_png <- file.path(
    comparison_figure_dir,
    "T2_vs_T3_ssGSEA_category_cross_component_Spearman_heatmap.png"
  )
  
  grDevices::png(
    category_cross_heatmap_png,
    width = 1800,
    height = 1500,
    res = 300
  )
  
  grid::grid.newpage()
  grid::grid.draw(
    category_cross_heatmap$gtable
  )
  
  grDevices::dev.off()
}

if (
  any(
    is.finite(
      pathway_cross_correlation_matrix
    )
  )
) {
  
  pathway_cross_heatmap <- pheatmap::pheatmap(
    pathway_cross_correlation_matrix,
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    display_numbers = TRUE,
    number_format = "%.2f",
    border_color = NA,
    main = paste0(
      "Pathway-level cross-component ",
      "Spearman correlations"
    ),
    silent = TRUE
  )
  
  pathway_cross_heatmap_pdf <- file.path(
    comparison_figure_dir,
    "T2_vs_T3_ssGSEA_pathway_cross_component_Spearman_heatmap.pdf"
  )
  
  grDevices::pdf(
    pathway_cross_heatmap_pdf,
    width = 6,
    height = 5
  )
  
  grid::grid.newpage()
  grid::grid.draw(
    pathway_cross_heatmap$gtable
  )
  
  grDevices::dev.off()
  
  pathway_cross_heatmap_png <- file.path(
    comparison_figure_dir,
    "T2_vs_T3_ssGSEA_pathway_cross_component_Spearman_heatmap.png"
  )
  
  grDevices::png(
    pathway_cross_heatmap_png,
    width = 1800,
    height = 1500,
    res = 300
  )
  
  grid::grid.newpage()
  grid::grid.draw(
    pathway_cross_heatmap$gtable
  )
  
  grDevices::dev.off()
}


# ------------------------------------------------------------------------------
# AI.6. SAVE CROSS-COMPONENT COMPARISON OBJECT
# ------------------------------------------------------------------------------

if (
  nrow(cross_component_category_summary) > 0 ||
  nrow(cross_component_pathway_summary) > 0
) {
  
  cross_component_comparison_completed <- TRUE
}

cross_component_object <- list(
  
  analysis_name =
    "T2_vs_T3_ssGSEA_cross_component_comparison",
  
  category_comparison_rows =
    cross_component_category_rows,
  
  category_correlation_summary =
    cross_component_category_summary,
  
  category_Spearman_matrix =
    category_cross_correlation_matrix,
  
  pathway_comparison_rows =
    cross_component_pathway_rows,
  
  pathway_correlation_summary =
    cross_component_pathway_summary,
  
  pathway_Spearman_matrix =
    pathway_cross_correlation_matrix,
  
  component_matching_summary =
    component_matching_summary,
  
  comparison_completed =
    cross_component_comparison_completed,
  
  interpretation = paste0(
    "Absolute correlations evaluate biological-axis similarity ",
    "independently of arbitrary component sign orientation. ",
    "Direct and swapped matching scores evaluate whether the ",
    "ZP1-excluded Trial 3 components retained or exchanged the ",
    "functional structure of Trial 2 components."
  )
)

cross_component_object_file <- file.path(
  object_dir,
  "T2_vs_T3_ssGSEA_cross_component_comparison_object.rds"
)

saveRDS(
  cross_component_object,
  cross_component_object_file
)


# ------------------------------------------------------------------------------
# AI.7. APPEND CROSS-COMPONENT RESULTS TO README
# ------------------------------------------------------------------------------

readme_file <- file.path(
  ssgsea_dir,
  "README_T3_04_ssGSEA_category_context_without_ZP1.txt"
)

best_category_pair <- if (
  nrow(cross_component_category_summary) > 0
) {
  
  cross_component_category_summary |>
    dplyr::slice_head(
      n = 1
    )
  
} else {
  
  data.frame()
}

best_pathway_pair <- if (
  nrow(cross_component_pathway_summary) > 0
) {
  
  cross_component_pathway_summary |>
    dplyr::slice_head(
      n = 1
    )
  
} else {
  
  data.frame()
}

preferred_category_matching <- if (
  nrow(component_matching_summary) > 0
) {
  
  component_matching_summary |>
    dplyr::filter(
      AnalysisLevel == "Category",
      PreferredMatching
    ) |>
    dplyr::pull(
      MatchingScheme
    )
  
} else {
  
  character(0)
}

preferred_pathway_matching <- if (
  nrow(component_matching_summary) > 0
) {
  
  component_matching_summary |>
    dplyr::filter(
      AnalysisLevel == "Pathway",
      PreferredMatching
    ) |>
    dplyr::pull(
      MatchingScheme
    )
  
} else {
  
  character(0)
}

cross_component_readme_lines <- c(
  "",
  "",
  "CROSS-COMPONENT COMPARISON",
  "==========================",
  "",
  paste0(
    "Completed: ",
    Sys.time()
  ),
  "",
  paste0(
    "Cross-component comparison completed: ",
    cross_component_comparison_completed
  ),
  "",
  "PAIRS TESTED",
  "- T2 comp1 versus T3 comp1",
  "- T2 comp1 versus T3 comp2",
  "- T2 comp2 versus T3 comp1",
  "- T2 comp2 versus T3 comp2",
  "",
  "CATEGORY-LEVEL RESULT",
  if (nrow(best_category_pair) > 0) {
    paste0(
      "- Strongest absolute Spearman pair: ",
      best_category_pair$T2Axis,
      " versus ",
      best_category_pair$T3Axis,
      "; rho=",
      round(
        best_category_pair$SpearmanCorrelation,
        4
      ),
      "; absolute rho=",
      round(
        best_category_pair$AbsoluteSpearmanCorrelation,
        4
      ),
      "; N=",
      best_category_pair$NCategories,
      "."
    )
  } else {
    "- Category-level cross-component comparison unavailable."
  },
  if (length(preferred_category_matching) > 0) {
    paste0(
      "- Preferred category matching scheme: ",
      paste(
        preferred_category_matching,
        collapse = "; "
      ),
      "."
    )
  } else {
    "- Preferred category matching scheme unavailable."
  },
  "",
  "PATHWAY-LEVEL RESULT",
  if (nrow(best_pathway_pair) > 0) {
    paste0(
      "- Strongest absolute Spearman pair: ",
      best_pathway_pair$T2Axis,
      " versus ",
      best_pathway_pair$T3Axis,
      "; rho=",
      round(
        best_pathway_pair$SpearmanCorrelation,
        4
      ),
      "; absolute rho=",
      round(
        best_pathway_pair$AbsoluteSpearmanCorrelation,
        4
      ),
      "; N=",
      best_pathway_pair$NPathways,
      "."
    )
  } else {
    "- Pathway-level cross-component comparison unavailable."
  },
  if (length(preferred_pathway_matching) > 0) {
    paste0(
      "- Preferred pathway matching scheme: ",
      paste(
        preferred_pathway_matching,
        collapse = "; "
      ),
      "."
    )
  } else {
    "- Preferred pathway matching scheme unavailable."
  },
  "",
  "INTERPRETATION RULES",
  paste0(
    "- Positive correlations indicate similar component orientation; ",
    "negative correlations indicate opposite orientation."
  ),
  paste0(
    "- Because component signs are mathematically arbitrary, biological ",
    "similarity should be evaluated primarily from absolute correlations."
  ),
  paste0(
    "- A preferred swapped scheme suggests that functional information ",
    "migrated between components after excluding ZP1."
  ),
  paste0(
    "- A preferred direct scheme suggests that component identity was ",
    "largely preserved after excluding ZP1."
  ),
  "",
  "OUTPUT OBJECT",
  paste0(
    "- ",
    cross_component_object_file
  ),
  "",
  "OUTPUT TABLES",
  paste0(
    "- ",
    file.path(
      comparison_table_dir,
      "T2_vs_T3_ssGSEA_category_cross_component_correlation_summary.csv"
    )
  ),
  paste0(
    "- ",
    file.path(
      comparison_table_dir,
      "T2_vs_T3_ssGSEA_pathway_cross_component_correlation_summary.csv"
    )
  ),
  paste0(
    "- ",
    file.path(
      comparison_table_dir,
      "T2_vs_T3_ssGSEA_direct_vs_swapped_component_matching.csv"
    )
  ),
  "",
  "OUTPUT FIGURES",
  paste0(
    "- ",
    file.path(
      comparison_figure_dir,
      "T2_vs_T3_ssGSEA_category_cross_component_Spearman_heatmap.pdf"
    )
  ),
  paste0(
    "- ",
    file.path(
      comparison_figure_dir,
      "T2_vs_T3_ssGSEA_pathway_cross_component_Spearman_heatmap.pdf"
    )
  ),
  paste0(
    "- ",
    file.path(
      comparison_figure_dir,
      "T2_vs_T3_ssGSEA_category_cross_component_scatterplots.pdf"
    )
  ),
  paste0(
    "- ",
    file.path(
      comparison_figure_dir,
      "T2_vs_T3_ssGSEA_pathway_cross_component_scatterplots.pdf"
    )
  )
)

write(
  cross_component_readme_lines,
  file = readme_file,
  append = TRUE
)


# ------------------------------------------------------------------------------
# AI.8. CROSS-COMPONENT COMPLETION MESSAGE
# ------------------------------------------------------------------------------

message("")
message(
  "Cross-component T2 versus T3 ssGSEA comparison completed: ",
  cross_component_comparison_completed
)

if (nrow(best_category_pair) > 0) {
  
  message(
    "Strongest category-level pair: ",
    best_category_pair$T2Axis,
    " versus ",
    best_category_pair$T3Axis,
    "; Spearman rho = ",
    round(
      best_category_pair$SpearmanCorrelation,
      4
    )
  )
}

if (nrow(best_pathway_pair) > 0) {
  
  message(
    "Strongest pathway-level pair: ",
    best_pathway_pair$T2Axis,
    " versus ",
    best_pathway_pair$T3Axis,
    "; Spearman rho = ",
    round(
      best_pathway_pair$SpearmanCorrelation,
      4
    )
  )
}

if (length(preferred_category_matching) > 0) {
  
  message(
    "Preferred category matching: ",
    paste(
      preferred_category_matching,
      collapse = "; "
    )
  )
}

if (length(preferred_pathway_matching) > 0) {
  
  message(
    "Preferred pathway matching: ",
    paste(
      preferred_pathway_matching,
      collapse = "; "
    )
  )
}

message(
  "Cross-component object: ",
  cross_component_object_file
)

message(
  "README updated: ",
  readme_file
)