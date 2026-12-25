# ==============================================================================
# T2_05_ssGSEA_category_context.R
# SexBaseline Paper 1 — Trial 2
#
# OBJECTIVE
# ---------
# Calculate category-level ssGSEA scores and evaluate:
#
#   1. Differences by Sex while controlling for Site:
#        CategoryScore ~ Site + Sex
#
#   2. Relationships with the continuous sPLS-DA axes while controlling for Site:
#        CategoryScore ~ Site + sPLSDA_comp1
#        CategoryScore ~ Site + sPLSDA_comp2
#
#   3. Relationships with candidate WGCNA module eigengenes while controlling
#      for Site:
#        CategoryScore ~ Site + ModuleEigengene
#
# FIGURES
# -------
#   - Category-level ssGSEA boxplots by Sex, with Site shown by point color.
#   - Site-adjusted category–sPLS-DA heatmap.
#   - Site-adjusted WGCNA module–category heatmap.
#
# IMPORTANT
# ---------
#   - Only 48 wild individuals with known sex are used.
#   - ANIMAL_031_TOKEN is excluded from statistical inference.
#   - Site is treated as a confounder in all inferential models.
#   - Maturity, TL and Weight are not included in this T2_05 analysis.
#   - A maximum of 20 MSigDB gene sets per functional category is retained.
#   - Individual pathway scores are calculated first and then averaged within
#     each predefined functional category.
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

set.seed(20260721)

script_start_time <- Sys.time()

while (grDevices::dev.cur() > 1) {
  grDevices::dev.off()
}


# ------------------------------------------------------------------------------
# B. REQUIRED PACKAGES
# ------------------------------------------------------------------------------

required_packages <- c(
  "GSVA",
  "msigdbr",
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
    paste(missing_packages, collapse = ", ")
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

wgcna_object_file <- file.path(
  trial2_dir,
  "05_WGCNA_sex_axis_ALLGENES",
  "08_objects",
  "T2_04_WGCNA_ALLGENES_SINGLEBLOCK_complete_object.rds"
)

ssgsea_dir <- file.path(
  trial2_dir,
  "06_ssGSEA_category_context"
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

final_table_dir <- file.path(
  ssgsea_dir,
  "06_final_tables"
)

object_dir <- file.path(
  ssgsea_dir,
  "07_objects"
)

log_dir <- file.path(
  trial2_dir,
  "09_logs_sessionInfo"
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
  final_table_dir,
  object_dir,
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

if (!file.exists(wgcna_object_file)) {
  stop(
    "Official T2_04 WGCNA object not found:\n",
    wgcna_object_file
  )
}


# ------------------------------------------------------------------------------
# D. PARAMETERS
# ------------------------------------------------------------------------------

min_gene_set_size <- 5
max_gene_set_size <- 200

max_gene_sets_per_category <- 20

nominal_p_threshold <- 0.05
candidate_fdr_threshold <- 0.10

ssgsea_alpha <- 0.25
ssgsea_normalize <- TRUE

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

category_patterns <- list(
  
  Sex_Reproduction_Hormone = paste(
    c(
      "sex",
      "sexual",
      "reproduct",
      "gonad",
      "ovary",
      "ovarian",
      "oocyte",
      "testis",
      "spermat",
      "sperm",
      "steroid",
      "steroidogenesis",
      "estrogen",
      "estradiol",
      "androgen",
      "testosterone",
      "progesterone",
      "hormone",
      "endocrine",
      "retinoic",
      "tgf beta",
      "wnt signaling"
    ),
    collapse = "|"
  ),
  
  ECM_Collagen_Adhesion = paste(
    c(
      "extracellular matrix",
      "ecm",
      "collagen",
      "fibril",
      "cell adhesion",
      "integrin",
      "focal adhesion",
      "cytoskeleton",
      "actin filament"
    ),
    collapse = "|"
  ),
  
  Epidermis_Keratin_Barrier = paste(
    c(
      "epiderm",
      "skin development",
      "keratin",
      "keratinocyte",
      "cornified",
      "cornification",
      "skin barrier",
      "epithelial differentiation"
    ),
    collapse = "|"
  ),
  
  Vasculature_Angiogenesis = paste(
    c(
      "angiogenesis",
      "vascular",
      "vasculature",
      "blood vessel",
      "endothelial",
      "blood circulation"
    ),
    collapse = "|"
  ),
  
  Lipid_Metabolic_Adipocytokine = paste(
    c(
      "lipid",
      "fatty acid",
      "cholesterol",
      "sterol",
      "adipocyte",
      "adipocytokine",
      "adipogenesis",
      "lipid storage",
      "lipid localization",
      "nutrient",
      "starvation",
      "metabolic homeostasis"
    ),
    collapse = "|"
  ),
  
  Immune_Inflammatory = paste(
    c(
      "immune",
      "inflammatory",
      "inflammation",
      "interleukin",
      "cytokine",
      "leukocyte",
      "lymphocyte",
      "complement",
      "phagocyt",
      "antigen receptor",
      "innate immune",
      "adaptive immune"
    ),
    collapse = "|"
  ),
  
  Oxidative_Stress = paste(
    c(
      "oxidative stress",
      "reactive oxygen",
      "response to oxygen",
      "antioxidant",
      "glutathione",
      "redox",
      "peroxide",
      "superoxide",
      "oxidant detoxification"
    ),
    collapse = "|"
  ),
  
  Xenobiotic_Detox = paste(
    c(
      "xenobiotic",
      "detoxification",
      "drug metabolism",
      "cytochrome p450",
      "chemical carcinogenesis",
      "response to toxic substance",
      "response to xenobiotic",
      "metabolism of xenobiotics"
    ),
    collapse = "|"
  ),
  
  CellState_Apoptosis_Proliferation = paste(
    c(
      "apoptosis",
      "apoptotic",
      "programmed cell death",
      "cell death",
      "proliferation",
      "cell cycle",
      "cellular senescence",
      "differentiation",
      "growth"
    ),
    collapse = "|"
  ),
  
  RNA_Chromatin_Translation = paste(
    c(
      "rna processing",
      "mrna processing",
      "splicing",
      "spliceosome",
      "ribosome",
      "translation",
      "chromatin",
      "polycomb",
      "transcription",
      "rrna processing"
    ),
    collapse = "|"
  )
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


first_existing_column <- function(data_frame, candidate_names) {
  
  available <- candidate_names[
    candidate_names %in%
      colnames(data_frame)
  ]
  
  if (length(available) == 0) {
    return(NA_character_)
  }
  
  available[1]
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
      Sex %in% c("Female", "Male"),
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


# ------------------------------------------------------------------------------
# F. LOAD OFFICIAL T2_04 OBJECT
# ------------------------------------------------------------------------------

wgcna_object <- readRDS(
  wgcna_object_file
)

required_objects <- c(
  "expression_matrix",
  "metadata_scores",
  "module_eigengenes",
  "module_assignments",
  "candidate_modules"
)

missing_objects <- setdiff(
  required_objects,
  names(wgcna_object)
)

if (length(missing_objects) > 0) {
  stop(
    "The T2_04 object is missing: ",
    paste(
      missing_objects,
      collapse = ", "
    )
  )
}

expression_samples_x_genes <- as.matrix(
  wgcna_object$expression_matrix
)

storage.mode(
  expression_samples_x_genes
) <- "numeric"

metadata <- as.data.frame(
  wgcna_object$metadata_scores
)

module_eigengenes <- as.data.frame(
  wgcna_object$module_eigengenes
)

module_assignments <- as.data.frame(
  wgcna_object$module_assignments
)

candidate_modules <- as.data.frame(
  wgcna_object$candidate_modules
)


# ------------------------------------------------------------------------------
# G. PREPARE THE 48 KNOWN-SEX WILD SAMPLES
# ------------------------------------------------------------------------------

metadata <- metadata |>
  dplyr::mutate(
    Sample = as.character(Sample),
    Sex = as.character(Sex),
    Site = as.character(Site),
    sPLSDA_comp1 = safe_numeric(
      sPLSDA_comp1
    ),
    sPLSDA_comp2 = safe_numeric(
      sPLSDA_comp2
    )
  ) |>
  dplyr::filter(
    Sex %in% c(
      "Female",
      "Male"
    ),
    Sample %in%
      rownames(expression_samples_x_genes)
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
    "ANIMAL_031_TOKEN must not be included in T2_05 statistical inference."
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

candidate_module_names <- candidate_modules |>
  dplyr::filter(
    ModuleLabel != 0,
    ModuleColor != "grey"
  ) |>
  dplyr::pull(Module) |>
  unique()

candidate_module_names <- intersect(
  candidate_module_names,
  colnames(module_eigengenes)
)

if (length(candidate_module_names) == 0) {
  stop(
    "No candidate WGCNA modules were available."
  )
}

candidate_module_eigengenes <- module_eigengenes[
  metadata$Sample,
  candidate_module_names,
  drop = FALSE
]

utils::write.csv(
  metadata,
  file.path(
    input_dir,
    "metadata_known48_for_ssGSEA.csv"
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
    "expression_known48_samples_x_genes.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  data.frame(
    Sample = rownames(candidate_module_eigengenes),
    candidate_module_eigengenes,
    check.names = FALSE
  ),
  file.path(
    input_dir,
    "candidate_module_eigengenes.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# H. USE EXPRESSION GENE IDENTIFIERS DIRECTLY
# ------------------------------------------------------------------------------

# The official T2_04 module-assignment table contains:
#   Gene, ModuleLabel, ModuleColor and Module
#
# It does not contain a separate crocodile-to-human-symbol annotation.
# As in Trial 1, expression feature names are therefore used directly
# for intersection with the MSigDB gene_symbol field.

if (is.null(colnames(expression_samples_x_genes))) {
  stop(
    "The expression matrix does not contain gene identifiers as column names."
  )
}

if (anyNA(colnames(expression_samples_x_genes))) {
  stop(
    "The expression matrix contains missing gene identifiers."
  )
}

if (anyDuplicated(colnames(expression_samples_x_genes)) > 0) {
  stop(
    "The expression matrix contains duplicated gene identifiers."
  )
}

expression_gene_ids <- colnames(
  expression_samples_x_genes
)

module_gene_ids <- module_assignments |>
  dplyr::transmute(
    Gene = as.character(Gene)
  ) |>
  dplyr::filter(
    !is.na(Gene),
    Gene != ""
  ) |>
  dplyr::pull(Gene) |>
  unique()

genes_in_expression_and_wgcna <- intersect(
  expression_gene_ids,
  module_gene_ids
)

if (length(genes_in_expression_and_wgcna) == 0) {
  stop(
    paste0(
      "None of the expression-matrix gene identifiers matched ",
      "the Gene column in module_assignments."
    )
  )
}

message(
  "Expression genes: ",
  length(expression_gene_ids)
)

message(
  "Genes represented in WGCNA module assignments: ",
  length(module_gene_ids)
)

message(
  "Expression genes matching WGCNA assignments: ",
  length(genes_in_expression_and_wgcna)
)

# Keep the official expression matrix unchanged.
# This object name is retained so all downstream sections work unchanged.
expression_human_samples_x_genes <- expression_samples_x_genes

storage.mode(
  expression_human_samples_x_genes
) <- "numeric"

# Identity table retained only as an explicit record of the identifiers used.
# No orthology or human-symbol conversion is being claimed.
expression_to_symbol_mapping <- data.frame(
  ExpressionFeature = expression_gene_ids,
  GeneIdentifierUsedForMSigDB = expression_gene_ids,
  stringsAsFactors = FALSE
)

utils::write.csv(
  expression_to_symbol_mapping,
  file.path(
    input_dir,
    "expression_gene_identifiers_used_for_MSigDB.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  data.frame(
    Sample = rownames(expression_human_samples_x_genes),
    expression_human_samples_x_genes,
    check.names = FALSE
  ),
  file.path(
    input_dir,
    "expression_gene_identifiers_samples_x_genes.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# I. LOAD AND CATEGORIZE MSIGDB GENE SETS
# ------------------------------------------------------------------------------

message(
  "Loading human MSigDB gene sets."
)

msig_all <- msigdbr::msigdbr(
  species = "Homo sapiens"
)

if (
  !"gene_symbol" %in%
  colnames(msig_all)
) {
  
  if (
    "human_gene_symbol" %in%
    colnames(msig_all)
  ) {
    
    msig_all <- msig_all |>
      dplyr::rename(
        gene_symbol =
          human_gene_symbol
      )
    
  } else {
    
    stop(
      "Could not identify a gene-symbol column in msigdbr output."
    )
  }
}

if (
  !"gs_description" %in%
  colnames(msig_all)
) {
  msig_all$gs_description <-
    msig_all$gs_name
}

msig_all <- msig_all |>
  dplyr::mutate(
    gs_name = as.character(gs_name),
    gs_description = as.character(
      gs_description
    ),
    gene_symbol = as.character(
      gene_symbol
    ),
    searchable_text = tolower(
      paste(
        gs_name,
        gs_description
      )
    )
  ) |>
  dplyr::filter(
    !is.na(gs_name),
    gs_name != "",
    !is.na(gene_symbol),
    gene_symbol != ""
  )

selected_msig <- purrr::imap_dfr(
  category_patterns,
  function(pattern, category_name) {
    
    msig_all |>
      dplyr::filter(
        stringr::str_detect(
          searchable_text,
          pattern
        )
      ) |>
      dplyr::mutate(
        Category = category_name
      )
  }
) |>
  dplyr::distinct(
    Category,
    gs_name,
    gene_symbol,
    .keep_all = TRUE
  ) |>
  dplyr::mutate(
    GeneSetName = paste(
      Category,
      gs_name,
      sep = "__"
    )
  )

if (nrow(selected_msig) == 0) {
  stop(
    "No MSigDB gene sets matched the predefined categories."
  )
}


# ------------------------------------------------------------------------------
# J. FILTER TO A MAXIMUM OF 20 GENE SETS PER CATEGORY
# ------------------------------------------------------------------------------

expression_symbols <- colnames(
  expression_human_samples_x_genes
)

gene_set_filtering_table <- selected_msig |>
  dplyr::group_by(
    Category,
    GeneSetName,
    gs_name,
    gs_description
  ) |>
  dplyr::summarise(
    n_genes_original = dplyr::n_distinct(
      gene_symbol
    ),
    n_genes_in_expression = dplyr::n_distinct(
      gene_symbol[
        gene_symbol %in%
          expression_symbols
      ]
    ),
    .groups = "drop"
  ) |>
  dplyr::mutate(
    EligibleBySize = (
      n_genes_in_expression >=
        min_gene_set_size &
        n_genes_in_expression <=
        max_gene_set_size
    ),
    SizeDistanceFrom40 = abs(
      n_genes_in_expression - 40
    )
  )

gene_sets_selected_for_ssgsea <-
  gene_set_filtering_table |>
  dplyr::filter(
    EligibleBySize
  ) |>
  dplyr::group_by(Category) |>
  dplyr::arrange(
    SizeDistanceFrom40,
    n_genes_in_expression,
    GeneSetName,
    .by_group = TRUE
  ) |>
  dplyr::slice_head(
    n = max_gene_sets_per_category
  ) |>
  dplyr::ungroup() |>
  dplyr::arrange(
    factor(
      Category,
      levels = category_order
    ),
    SizeDistanceFrom40
  )

selected_gene_set_names <-
  gene_sets_selected_for_ssgsea |>
  dplyr::pull(GeneSetName) |>
  unique()

if (length(selected_gene_set_names) == 0) {
  stop(
    "No gene sets passed the filtering criteria."
  )
}

selected_gene_membership <- selected_msig |>
  dplyr::filter(
    GeneSetName %in%
      selected_gene_set_names,
    gene_symbol %in%
      expression_symbols
  ) |>
  dplyr::distinct(
    Category,
    GeneSetName,
    gs_name,
    gs_description,
    gene_symbol
  )

functional_gene_sets <- split(
  selected_gene_membership$gene_symbol,
  selected_gene_membership$GeneSetName
)

functional_gene_sets <- lapply(
  functional_gene_sets,
  unique
)

functional_gene_sets <- functional_gene_sets[
  lengths(functional_gene_sets) >=
    min_gene_set_size &
    lengths(functional_gene_sets) <=
    max_gene_set_size
]

gene_set_metadata <- gene_sets_selected_for_ssgsea |>
  dplyr::filter(
    GeneSetName %in%
      names(functional_gene_sets)
  ) |>
  dplyr::mutate(
    n_genes_used = lengths(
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
    ),
    SizeDistanceFrom40
  )

utils::write.csv(
  gene_set_filtering_table,
  file.path(
    gene_set_dir,
    "MSigDB_gene_set_filtering_all_candidates.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  gene_set_metadata,
  file.path(
    gene_set_dir,
    "MSigDB_gene_sets_used_for_ssGSEA.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  selected_gene_membership,
  file.path(
    gene_set_dir,
    "MSigDB_gene_membership_used_for_ssGSEA.csv"
  ),
  row.names = FALSE
)

saveRDS(
  functional_gene_sets,
  file.path(
    gene_set_dir,
    "MSigDB_gene_sets_used_for_ssGSEA.rds"
  )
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
    "number_of_gene_sets_used_per_category.csv"
  ),
  row.names = FALSE
)

message(
  "Gene sets retained for ssGSEA: ",
  length(functional_gene_sets)
)

print(
  category_gene_set_counts
)


# ------------------------------------------------------------------------------
# K. RUN ssGSEA
# ------------------------------------------------------------------------------

expression_human_genes_x_samples <- t(
  expression_human_samples_x_genes
)

storage.mode(
  expression_human_genes_x_samples
) <- "numeric"

ssgsea_scores_gene_sets_x_samples <- run_ssgsea(
  expression_matrix =
    expression_human_genes_x_samples,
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
    "ssGSEA_scores_geneSets_x_samples.csv"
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
    "ssGSEA_scores_samples_x_geneSets.csv"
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
        n_genes_used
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
        sPLSDA_comp1,
        sPLSDA_comp2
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
    "ssGSEA_individual_gene_set_scores_long.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  category_scores,
  file.path(
    score_dir,
    "ssGSEA_category_scores_long.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  category_scores_wide,
  file.path(
    score_dir,
    "ssGSEA_category_scores_samples_x_categories.csv"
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
    "ssGSEA_category_Sex_effect_adjusted_for_Site.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# N. sPLS-DA AXIS EFFECTS ADJUSTED FOR SITE
# ------------------------------------------------------------------------------

axis_results_list <- list()

for (
  axis_name in
  c(
    "sPLSDA_comp1",
    "sPLSDA_comp2"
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
        analysis_type = "sPLSDA_axis"
      )
    
    if (!is.null(current_result)) {
      axis_results_list[[length(axis_results_list) + 1]] <- current_result
    }
  }
}

if (length(axis_results_list) == 0) {
  stop(
    "No valid Site-adjusted sPLS-DA axis models were produced."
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
    "ssGSEA_category_sPLSDA_axis_effects_adjusted_for_Site.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# O. MODULE EFFECTS ADJUSTED FOR SITE
# ------------------------------------------------------------------------------

module_model_data <- category_scores |>
  dplyr::left_join(
    as.data.frame(
      candidate_module_eigengenes
    ) |>
      tibble::rownames_to_column(
        "Sample"
      ),
    by = "Sample"
  )

module_results_list <- list()

for (
  module_name in
  candidate_module_names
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
        analysis_type = "WGCNA_module"
      )
    
    if (!is.null(current_result)) {
      module_results_list[[length(module_results_list) + 1]] <- current_result
    }
  }
}

if (length(module_results_list) == 0) {
  stop(
    "No valid Site-adjusted module–category models were produced."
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
    candidate_modules |>
      dplyr::select(
        Module,
        ModuleLabel,
        ModuleColor,
        ModuleSize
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
    "ssGSEA_category_WGCNA_module_effects_adjusted_for_Site.csv"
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
    AnnotationY = max(
      CategoryScore,
      na.rm = TRUE
    ) +
      0.08 *
      diff(
        range(
          CategoryScore,
          na.rm = TRUE
        )
      )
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
    title = "Category-level ssGSEA scores by Sex",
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
    "ssGSEA_category_scores_by_Sex_adjusted_for_Site.pdf"
  ),
  plot = sex_boxplot,
  width = 13,
  height = 11
)

ggplot2::ggsave(
  filename = file.path(
    sex_figure_dir,
    "ssGSEA_category_scores_by_Sex_adjusted_for_Site.png"
  ),
  plot = sex_boxplot,
  width = 13,
  height = 11,
  dpi = 300
)


# ------------------------------------------------------------------------------
# Q. SITE-ADJUSTED CATEGORY–sPLS-DA HEATMAP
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
    "β=",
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
  main = "Site-adjusted ssGSEA category associations with sPLS-DA axes",
  silent = TRUE
)

axis_heatmap_pdf <- file.path(
  axis_figure_dir,
  "ssGSEA_categories_vs_sPLSDA_axes_adjusted_for_Site.pdf"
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
  "ssGSEA_categories_vs_sPLSDA_axes_adjusted_for_Site.png"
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
  main = "Site-adjusted WGCNA module–ssGSEA category associations",
  silent = TRUE
)

module_heatmap_pdf <- file.path(
  module_figure_dir,
  "WGCNA_modules_vs_ssGSEA_categories_adjusted_for_Site.pdf"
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
  "WGCNA_modules_vs_ssGSEA_categories_adjusted_for_Site.png"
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
# S. CANDIDATE RESULTS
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
    "candidate_ssGSEA_categories_by_Sex_adjusted_for_Site.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  candidate_axis_categories,
  file.path(
    final_table_dir,
    "candidate_ssGSEA_categories_by_sPLSDA_axis_adjusted_for_Site.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  candidate_module_categories,
  file.path(
    final_table_dir,
    "candidate_WGCNA_module_ssGSEA_category_associations_adjusted_for_Site.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# T. SAVE MATRICES USED IN HEATMAPS
# ------------------------------------------------------------------------------

utils::write.csv(
  data.frame(
    Category = rownames(axis_beta_matrix),
    axis_beta_matrix,
    check.names = FALSE
  ),
  file.path(
    final_table_dir,
    "axis_category_standardized_beta_matrix.csv"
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
    "axis_category_pvalue_matrix.csv"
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
    "axis_category_FDR_matrix.csv"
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
    "module_category_standardized_beta_matrix.csv"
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
    "module_category_pvalue_matrix.csv"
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
    "module_category_FDR_matrix.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# U. SAVE CANONICAL T2_05 OBJECT
# ------------------------------------------------------------------------------

t2_05_object <- list(
  
  analysis_name =
    "T2_05_ssGSEA_category_context",
  
  scientific_focus = paste0(
    "Category-level ssGSEA scores by Sex and their relationships ",
    "with sPLS-DA axes and candidate WGCNA module eigengenes, ",
    "with Site treated as a confounder."
  ),
  
  upstream_wgcna_object_file =
    wgcna_object_file,
  
  metadata =
    metadata,
  
  expression_samples_x_genes =
    expression_samples_x_genes,
  
  expression_human_samples_x_genes =
    expression_human_samples_x_genes,
  
  expression_to_symbol_mapping =
    expression_to_symbol_mapping,
  
  candidate_modules =
    candidate_modules,
  
  candidate_module_eigengenes =
    candidate_module_eigengenes,
  
  category_patterns =
    category_patterns,
  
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
  
  parameters = list(
    
    known_sex_samples =
      nrow(metadata),
    
    mapped_human_symbols =
      ncol(
        expression_human_samples_x_genes
      ),
    
    categories =
      length(
        unique(
          gene_set_metadata$Category
        )
      ),
    
    gene_sets_used =
      length(
        functional_gene_sets
      ),
    
    max_gene_sets_per_category =
      max_gene_sets_per_category,
    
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
    
    site_used_as_confounder =
      TRUE,
    
    maturity_TL_weight_used =
      FALSE,
    
    ANIMAL_031_TOKEN_used =
      FALSE
  )
)

canonical_object_file <- file.path(
  object_dir,
  "T2_05_ssGSEA_category_context_complete_object.rds"
)

saveRDS(
  t2_05_object,
  canonical_object_file
)


# ------------------------------------------------------------------------------
# V. FINAL SUMMARY
# ------------------------------------------------------------------------------

summary_table <- data.frame(
  Metric = c(
    "Known-sex wild samples",
    "Mapped human gene symbols",
    "Functional categories",
    "MSigDB gene sets used",
    "Candidate WGCNA modules",
    "Sex models adjusted for Site",
    "Axis models adjusted for Site",
    "Module-category models adjusted for Site",
    "Candidate Sex categories",
    "Candidate axis-category associations",
    "Candidate module-category associations",
    "ANIMAL_031_TOKEN included",
    "Maturity included",
    "TL included",
    "Weight included"
  ),
  Value = c(
    nrow(metadata),
    ncol(
      expression_human_samples_x_genes
    ),
    dplyr::n_distinct(
      gene_set_metadata$Category
    ),
    length(
      functional_gene_sets
    ),
    length(
      candidate_module_names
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
    nrow(
      candidate_sex_categories
    ),
    nrow(
      candidate_axis_categories
    ),
    nrow(
      candidate_module_categories
    ),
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
    "T2_05_ssGSEA_category_context_summary.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# W. CHECK FIGURE FILES
# ------------------------------------------------------------------------------

figure_check <- data.frame(
  Figure = c(
    "ssGSEA_category_scores_by_Sex_adjusted_for_Site.pdf",
    "ssGSEA_category_scores_by_Sex_adjusted_for_Site.png",
    "ssGSEA_categories_vs_sPLSDA_axes_adjusted_for_Site.pdf",
    "ssGSEA_categories_vs_sPLSDA_axes_adjusted_for_Site.png",
    "WGCNA_modules_vs_ssGSEA_categories_adjusted_for_Site.pdf",
    "WGCNA_modules_vs_ssGSEA_categories_adjusted_for_Site.png"
  ),
  Path = c(
    file.path(
      sex_figure_dir,
      "ssGSEA_category_scores_by_Sex_adjusted_for_Site.pdf"
    ),
    file.path(
      sex_figure_dir,
      "ssGSEA_category_scores_by_Sex_adjusted_for_Site.png"
    ),
    axis_heatmap_pdf,
    axis_heatmap_png,
    module_heatmap_pdf,
    module_heatmap_png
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
    "figure_file_check.csv"
  ),
  row.names = FALSE
)

print(
  figure_check
)


# ------------------------------------------------------------------------------
# X. README AND SESSION INFORMATION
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
  
  "T2_05 ssGSEA CATEGORY CONTEXT",
  "=============================",
  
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
  
  "- ANIMAL_031_TOKEN excluded.",
  
  "",
  
  "PRIMARY MODELS",
  
  "- scale(CategoryScore) ~ Site + Sex",
  
  "- scale(CategoryScore) ~ Site + scale(sPLSDA_comp1)",
  
  "- scale(CategoryScore) ~ Site + scale(sPLSDA_comp2)",
  
  paste0(
    "- scale(CategoryScore) ~ Site + ",
    "scale(candidate WGCNA module eigengene)"
  ),
  
  "",
  
  "VARIABLES NOT INCLUDED",
  
  "- Maturity",
  
  "- TL",
  
  "- Weight",
  
  "",
  
  "FUNCTIONAL SUMMARY",
  
  paste0(
    "- Maximum ",
    max_gene_sets_per_category,
    " gene sets per category."
  ),
  
  paste0(
    "- Gene-set size range: ",
    min_gene_set_size,
    "–",
    max_gene_set_size,
    " genes."
  ),
  
  "",
  
  "KEY FIGURES",
  
  paste0(
    "- ",
    file.path(
      sex_figure_dir,
      "ssGSEA_category_scores_by_Sex_adjusted_for_Site.pdf"
    )
  ),
  
  paste0(
    "- ",
    axis_heatmap_pdf
  ),
  
  paste0(
    "- ",
    module_heatmap_pdf
  ),
  
  "",
  
  "CANONICAL OBJECT",
  
  paste0(
    "- ",
    canonical_object_file
  )
)

writeLines(
  readme_lines,
  con = file.path(
    ssgsea_dir,
    "README_T2_05_ssGSEA_category_context.txt"
  )
)

capture.output(
  sessionInfo(),
  file = file.path(
    log_dir,
    "sessionInfo_T2_05_ssGSEA_category_context.txt"
  )
)


# ------------------------------------------------------------------------------
# Y. COMPLETION MESSAGE
# ------------------------------------------------------------------------------

message("")
message(
  "T2_05 ssGSEA category-context analysis completed successfully."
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
  "Gene sets used: ",
  length(functional_gene_sets)
)

message(
  "Candidate WGCNA modules: ",
  length(candidate_module_names)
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
  "Canonical object: ",
  canonical_object_file
)

message(
  "Figures directory: ",
  figure_dir
)

# ==============================================================================
# Z. PATHWAY-LEVEL CONTEXT ALONG THE sPLS-DA AXES
# ==============================================================================
#
# Purpose:
#   Complement the category-level analysis with individual pathway-level
#   associations along the continuous sPLS-DA axes.
#
# Statistical models:
#   ssGSEA pathway score ~ Site + sPLSDA_comp1
#   ssGSEA pathway score ~ Site + sPLSDA_comp2
#
# Figures:
#   1. Heatmap of top pathways ordered by sPLSDA_comp1.
#   2. Top pathways by ModelAxisGroup.
#   3. Top pathways vs sPLSDA_comp1.
#   4. Top pathways vs sPLSDA_comp2.
#
# Important:
#   - Sex is shown only as a point shape or heatmap annotation.
#   - Site is treated as a confounder in pathway-level inference.
#   - ModelAxisGroup is a visualization of the continuous comp1 gradient.
#   - ModelAxisGroup is not equivalent to biological Sex.
#   - No ssGSEA calculation is repeated here.
# ==============================================================================


# ------------------------------------------------------------------------------
# Z1. OUTPUT DIRECTORIES AND PARAMETERS
# ------------------------------------------------------------------------------

pathway_statistics_dir <- file.path(
  ssgsea_dir,
  "04_statistics",
  "01_pathway_level"
)

pathway_figure_dir <- file.path(
  ssgsea_dir,
  "05_figures",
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

pathway_object_dir <- file.path(
  ssgsea_dir,
  "07_objects"
)

pathway_output_directories <- c(
  pathway_statistics_dir,
  pathway_figure_dir,
  pathway_heatmap_dir,
  pathway_axis_group_dir,
  pathway_scatter_dir,
  pathway_object_dir
)

invisible(
  lapply(
    pathway_output_directories,
    dir.create,
    recursive = TRUE,
    showWarnings = FALSE
  )
)

maximum_pathways_heatmap <- 40
maximum_pathways_boxplot <- 12
maximum_pathways_scatterplot <- 12

pathway_nominal_p_threshold <- 0.05
pathway_fdr_threshold <- 0.10

model_axis_buffer_fraction <- 0.20


# ------------------------------------------------------------------------------
# Z2. VERIFY REQUIRED OBJECTS
# ------------------------------------------------------------------------------

required_pathway_objects <- c(
  "metadata",
  "gene_set_metadata",
  "ssgsea_scores_samples_x_gene_sets",
  "ssgsea_dir",
  "object_dir"
)

missing_pathway_objects <- required_pathway_objects[
  !vapply(
    required_pathway_objects,
    exists,
    logical(1),
    inherits = TRUE
  )
]

if (length(missing_pathway_objects) > 0) {
  stop(
    "Missing objects required for pathway-level analysis: ",
    paste(
      missing_pathway_objects,
      collapse = ", "
    )
  )
}

pathway_score_matrix <- as.matrix(
  ssgsea_scores_samples_x_gene_sets
)

storage.mode(pathway_score_matrix) <- "numeric"

if (is.null(rownames(pathway_score_matrix))) {
  stop(
    "The pathway-score matrix does not have sample names as row names."
  )
}

if (is.null(colnames(pathway_score_matrix))) {
  stop(
    "The pathway-score matrix does not have gene-set names as column names."
  )
}

if (
  !all(metadata$Sample %in% rownames(pathway_score_matrix))
) {
  stop(
    "Not all metadata samples are present in the pathway-score matrix."
  )
}

pathway_score_matrix <- pathway_score_matrix[
  metadata$Sample,
  ,
  drop = FALSE
]

if (
  !identical(
    rownames(pathway_score_matrix),
    metadata$Sample
  )
) {
  stop(
    "Metadata and pathway-score sample order do not match."
  )
}

pathway_names <- colnames(pathway_score_matrix)

if (length(pathway_names) == 0) {
  stop(
    "No individual pathway scores are available."
  )
}


# ------------------------------------------------------------------------------
# Z3. PREPARE METADATA AND RECONSTRUCT ModelAxisGroup
# ------------------------------------------------------------------------------

pathway_metadata <- metadata |>
  dplyr::transmute(
    Sample = as.character(Sample),
    Sex = as.character(Sex),
    Site = as.character(Site),
    sPLSDA_comp1 = safe_numeric(sPLSDA_comp1),
    sPLSDA_comp2 = safe_numeric(sPLSDA_comp2)
  ) |>
  dplyr::filter(
    Sex %in% c("Female", "Male"),
    Sample %in% rownames(pathway_score_matrix),
    is.finite(sPLSDA_comp1),
    is.finite(sPLSDA_comp2),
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
    "Expected 48 wild known-sex samples for pathway-level inference, but found ",
    nrow(pathway_metadata),
    "."
  )
}

male_comp1_centroid <- mean(
  pathway_metadata$sPLSDA_comp1[
    pathway_metadata$Sex == "Male"
  ],
  na.rm = TRUE
)

female_comp1_centroid <- mean(
  pathway_metadata$sPLSDA_comp1[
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
    "Could not reconstruct ModelAxisGroup because the comp1 centroids are invalid."
  )
}

if (
  male_comp1_centroid <
  female_comp1_centroid
) {
  
  pathway_metadata <- pathway_metadata |>
    dplyr::mutate(
      ModelAxisGroup = dplyr::case_when(
        sPLSDA_comp1 <
          comp1_midpoint - comp1_buffer ~
          "Male-like",
        
        sPLSDA_comp1 >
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
        sPLSDA_comp1 >
          comp1_midpoint + comp1_buffer ~
          "Male-like",
        
        sPLSDA_comp1 <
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

utils::write.csv(
  pathway_metadata,
  file.path(
    pathway_statistics_dir,
    "metadata_with_reconstructed_ModelAxisGroup.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  model_axis_group_summary,
  file.path(
    pathway_statistics_dir,
    "ModelAxisGroup_by_Sex_sample_counts.csv"
  ),
  row.names = FALSE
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
  model_axis_parameters,
  file.path(
    pathway_statistics_dir,
    "ModelAxisGroup_reconstruction_parameters.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# Z4. PREPARE PATHWAY METADATA
# ------------------------------------------------------------------------------

required_gene_set_metadata_columns <- c(
  "GeneSetName",
  "Category",
  "CategoryLabel",
  "gs_name",
  "gs_description",
  "n_genes_used"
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
    GeneSetName %in% pathway_names
  ) |>
  dplyr::transmute(
    GeneSetName = as.character(GeneSetName),
    Category = as.character(Category),
    CategoryLabel = as.character(CategoryLabel),
    gs_name = as.character(gs_name),
    gs_description = as.character(gs_description),
    n_genes_used = safe_numeric(n_genes_used),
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

missing_pathway_metadata <- setdiff(
  pathway_names,
  pathway_gene_set_metadata$GeneSetName
)

if (length(missing_pathway_metadata) > 0) {
  warning(
    length(missing_pathway_metadata),
    " pathway-score columns were not represented in gene_set_metadata."
  )
}


# ------------------------------------------------------------------------------
# Z5. SITE-ADJUSTED PATHWAY–AXIS MODEL FUNCTION
# ------------------------------------------------------------------------------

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


# ------------------------------------------------------------------------------
# Z6. RUN PATHWAY–AXIS MODELS
# ------------------------------------------------------------------------------

pathway_axis_results_list <- list()

pathway_axes_to_test <- c(
  "sPLSDA_comp1",
  "sPLSDA_comp2"
)

total_pathway_models <- length(pathway_names) *
  length(pathway_axes_to_test)

message(
  "Running ",
  total_pathway_models,
  " Site-adjusted pathway–axis models."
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
      FDRWithinAxis < pathway_fdr_threshold
  ) |>
  dplyr::arrange(
    Axis,
    FDRWithinAxis,
    Pvalue
  )

utils::write.csv(
  pathway_axis_results,
  file.path(
    pathway_statistics_dir,
    "individual_pathway_sPLSDA_axis_effects_adjusted_for_Site.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  candidate_pathway_axis_results,
  file.path(
    pathway_statistics_dir,
    "candidate_individual_pathways_by_sPLSDA_axis_adjusted_for_Site.csv"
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
    pathway_statistics_dir,
    "individual_pathway_sPLSDA_axis_effects_wide.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# Z7. SELECT PATHWAYS FOR FIGURES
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
    Axis == "sPLSDA_comp1"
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
    Axis == "sPLSDA_comp2"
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
    pathway_statistics_dir,
    "pathways_selected_for_pathway_level_figures.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# Z8. HEATMAP ORDERED BY sPLSDA COMPONENT 1
# ------------------------------------------------------------------------------

if (length(top_heatmap_pathways) >= 2) {
  
  heatmap_sample_order <- pathway_metadata |>
    dplyr::arrange(
      sPLSDA_comp1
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
    main = "ssGSEA pathway activity ordered by sPLS-DA component 1",
    silent = TRUE
  )
  
  pathway_heatmap_pdf <- file.path(
    pathway_heatmap_dir,
    "ssGSEA_top_pathways_ordered_by_sPLSDA_comp1.pdf"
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
    "ssGSEA_top_pathways_ordered_by_sPLSDA_comp1.png"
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
      "ssGSEA_heatmap_scaled_matrix.csv"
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
      "ssGSEA_heatmap_sample_annotation.csv"
    ),
    row.names = FALSE
  )
  
} else {
  
  writeLines(
    "Heatmap skipped because fewer than two usable pathways were selected.",
    con = file.path(
      pathway_heatmap_dir,
      "ssGSEA_top_pathways_ordered_by_sPLSDA_comp1_SKIPPED.txt"
    )
  )
}


# ------------------------------------------------------------------------------
# Z9. PATHWAY BOXPLOTS BY ModelAxisGroup
# ------------------------------------------------------------------------------

if (length(top_comp1_pathways) > 0) {
  
  pathway_axis_group_data <- data.frame(
    Sample = pathway_metadata$Sample,
    Sex = pathway_metadata$Sex,
    Site = pathway_metadata$Site,
    ModelAxisGroup = pathway_metadata$ModelAxisGroup,
    sPLSDA_comp1 = pathway_metadata$sPLSDA_comp1,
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
      title = "Top ssGSEA pathways by sPLS-DA model-axis group",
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
      "top_ssGSEA_pathways_by_ModelAxisGroup.pdf"
    ),
    plot = pathway_axis_group_figure,
    width = 12,
    height = 9
  )
  
  ggplot2::ggsave(
    filename = file.path(
      pathway_axis_group_dir,
      "top_ssGSEA_pathways_by_ModelAxisGroup.png"
    ),
    plot = pathway_axis_group_figure,
    width = 12,
    height = 9,
    dpi = 300
  )
}


# ------------------------------------------------------------------------------
# Z10. PATHWAY SCATTERPLOT FUNCTION
# ------------------------------------------------------------------------------

make_pathway_axis_scatterplot <- function(
    axis_name,
    selected_pathways,
    output_basename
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
      y = ssGSEA_score,
      color = Site,
      shape = Sex
    )
  ) +
    ggplot2::geom_point(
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
# Z11. CREATE comp1 AND comp2 SCATTERPLOTS
# ------------------------------------------------------------------------------

comp1_scatterplot <- make_pathway_axis_scatterplot(
  axis_name = "sPLSDA_comp1",
  selected_pathways = top_comp1_pathways,
  output_basename = "top_ssGSEA_pathways_vs_sPLSDA_comp1"
)

comp2_scatterplot <- make_pathway_axis_scatterplot(
  axis_name = "sPLSDA_comp2",
  selected_pathways = top_comp2_pathways,
  output_basename = "top_ssGSEA_pathways_vs_sPLSDA_comp2"
)


# ------------------------------------------------------------------------------
# Z12. PATHWAY-LEVEL SUMMARY
# ------------------------------------------------------------------------------

pathway_level_summary <- data.frame(
  Metric = c(
    "Known-sex wild samples",
    "Individual pathways tested",
    "Pathway-axis models",
    "Candidate pathway-axis associations",
    "Top heatmap pathways",
    "Top comp1 pathways",
    "Top comp2 pathways",
    "Site included as confounder",
    "Sex used as inferential predictor",
    "ModelAxisGroup used for inference"
  ),
  Value = c(
    nrow(pathway_metadata),
    length(pathway_names),
    nrow(pathway_axis_results),
    nrow(candidate_pathway_axis_results),
    length(top_heatmap_pathways),
    length(top_comp1_pathways),
    length(top_comp2_pathways),
    "Yes",
    "No",
    "No"
  ),
  stringsAsFactors = FALSE
)

utils::write.csv(
  pathway_level_summary,
  file.path(
    pathway_statistics_dir,
    "T2_05_pathway_level_context_summary.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# Z13. SAVE PATHWAY-LEVEL OBJECT
# ------------------------------------------------------------------------------

t2_05_pathway_level_object <- list(
  
  analysis_name =
    "T2_05_pathway_level_axis_context",
  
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
    figure_pathway_manifest,
  
  parameters = list(
    
    maximum_pathways_heatmap =
      maximum_pathways_heatmap,
    
    maximum_pathways_boxplot =
      maximum_pathways_boxplot,
    
    maximum_pathways_scatterplot =
      maximum_pathways_scatterplot,
    
    pathway_nominal_p_threshold =
      pathway_nominal_p_threshold,
    
    pathway_fdr_threshold =
      pathway_fdr_threshold,
    
    model_axis_buffer_fraction =
      model_axis_buffer_fraction,
    
    Site_adjustment =
      TRUE,
    
    Sex_inference =
      FALSE,
    
    ModelAxisGroup_inference =
      FALSE
  )
)

pathway_level_object_file <- file.path(
  pathway_object_dir,
  "T2_05_pathway_level_axis_context_object.rds"
)

saveRDS(
  t2_05_pathway_level_object,
  pathway_level_object_file
)


# ------------------------------------------------------------------------------
# Z14. ADD PATHWAY-LEVEL RESULTS TO THE CANONICAL T2_05 OBJECT
# ------------------------------------------------------------------------------

canonical_t2_05_object_file <- file.path(
  object_dir,
  "T2_05_ssGSEA_category_context_complete_object.rds"
)

if (file.exists(canonical_t2_05_object_file)) {
  
  canonical_t2_05_object <- readRDS(
    canonical_t2_05_object_file
  )
  
  canonical_t2_05_object$pathway_level_context <-
    t2_05_pathway_level_object
  
  saveRDS(
    canonical_t2_05_object,
    canonical_t2_05_object_file
  )
  
  message(
    "Canonical T2_05 object updated with pathway-level results."
  )
  
} else {
  
  warning(
    paste0(
      "The canonical category-level T2_05 object was not found. ",
      "The separate pathway-level object was saved successfully."
    )
  )
}


# ------------------------------------------------------------------------------
# Z15. CHECK PATHWAY-LEVEL FIGURES
# ------------------------------------------------------------------------------

pathway_figure_check <- data.frame(
  Figure = c(
    "ssGSEA_top_pathways_ordered_by_sPLSDA_comp1.pdf",
    "ssGSEA_top_pathways_ordered_by_sPLSDA_comp1.png",
    "top_ssGSEA_pathways_by_ModelAxisGroup.pdf",
    "top_ssGSEA_pathways_by_ModelAxisGroup.png",
    "top_ssGSEA_pathways_vs_sPLSDA_comp1.pdf",
    "top_ssGSEA_pathways_vs_sPLSDA_comp1.png",
    "top_ssGSEA_pathways_vs_sPLSDA_comp2.pdf",
    "top_ssGSEA_pathways_vs_sPLSDA_comp2.png"
  ),
  Path = c(
    file.path(
      pathway_heatmap_dir,
      "ssGSEA_top_pathways_ordered_by_sPLSDA_comp1.pdf"
    ),
    file.path(
      pathway_heatmap_dir,
      "ssGSEA_top_pathways_ordered_by_sPLSDA_comp1.png"
    ),
    file.path(
      pathway_axis_group_dir,
      "top_ssGSEA_pathways_by_ModelAxisGroup.pdf"
    ),
    file.path(
      pathway_axis_group_dir,
      "top_ssGSEA_pathways_by_ModelAxisGroup.png"
    ),
    file.path(
      pathway_scatter_dir,
      "top_ssGSEA_pathways_vs_sPLSDA_comp1.pdf"
    ),
    file.path(
      pathway_scatter_dir,
      "top_ssGSEA_pathways_vs_sPLSDA_comp1.png"
    ),
    file.path(
      pathway_scatter_dir,
      "top_ssGSEA_pathways_vs_sPLSDA_comp2.pdf"
    ),
    file.path(
      pathway_scatter_dir,
      "top_ssGSEA_pathways_vs_sPLSDA_comp2.png"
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
  pathway_figure_check,
  file.path(
    pathway_figure_dir,
    "pathway_level_figure_file_check.csv"
  ),
  row.names = FALSE
)

print(
  pathway_figure_check
)


# ------------------------------------------------------------------------------
# Z16. COMPLETION MESSAGE
# ------------------------------------------------------------------------------

message("")
message(
  "T2_05 pathway-level axis context completed successfully."
)

message(
  "Individual pathways tested: ",
  length(pathway_names)
)

message(
  "Pathway-axis models: ",
  nrow(pathway_axis_results)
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
  "Pathway-level object: ",
  pathway_level_object_file
)

message(
  "Pathway-level figures: ",
  pathway_figure_dir
)