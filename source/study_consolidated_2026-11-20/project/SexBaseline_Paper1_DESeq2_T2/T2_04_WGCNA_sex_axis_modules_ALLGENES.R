# ==============================================================================
# T2_04_WGCNA_sex_axis_modules_ALLGENES.R
# SexBaseline Paper 1 — Trial 2
#
# Objective:
#   Construct the official WGCNA network using all eligible expressed genes
#   from the 48 wild known-sex individuals.
#
#   Integrate the resulting co-expression modules with:
#     - known Sex;
#     - Site, Maturity, TL and Weight;
#     - continuous sPLS-DA sex-associated axes;
#     - the complete 45-gene sPLS-DA panel;
#     - module membership and gene significance;
#     - Site-adjusted module associations;
#     - GO Biological Process and KEGG functional interpretation.
#
# Scientific framing:
#   WGCNA is used to place the complete sPLS-DA-selected gene panel within
#   broader co-expression programs. Associations with sPLS-DA components are
#   descriptive/integrative because both analyses use the same transcriptomic
#   dataset. They are not independent validation.
#
# Important:
#   - Only the 48 wild known-sex individuals are used.
#   - ANIMAL_031_TOKEN is excluded from network construction and all statistical testing.
#   - All genes with finite MAD > 0 are considered.
#   - Genes must additionally pass WGCNA::goodSamplesGenes().
#   - One single-block network is constructed with all eligible genes.
#   - ME0 / grey is retained in network exports but excluded from biological
#     candidate-module interpretation.
#   - Site is mapped to color, never to shape.
#   - Sex is mapped to shape where relevant.
# ==============================================================================


# ------------------------------------------------------------------------------
# A. CLEAN SESSION AND PACKAGE CHECK
# ------------------------------------------------------------------------------

rm(list = ls())
gc()

options(
  stringsAsFactors = FALSE,
  scipen = 999
)

required_packages <- c(
  "WGCNA",
  "mixOmics",
  "dplyr",
  "tidyr",
  "tibble",
  "ggplot2",
  "pheatmap",
  "ggrepel",
  "purrr",
  "clusterProfiler",
  "org.Hs.eg.db",
  "AnnotationDbi",
  "enrichplot"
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
    ),
    "\nInstall them before running this script."
  )
}

WGCNA::enableWGCNAThreads()

set.seed(20260716)


# ------------------------------------------------------------------------------
# B. PATHS
# ------------------------------------------------------------------------------

base_input_dir <- "{{WORKSPACE_ROOT}}"

outdir <- file.path(
  base_input_dir,
  "SexBaseline_Paper1_DESeq2_T2"
)

x_file <- file.path(
  outdir,
  "02_global_QC_PCA_PERMANOVA",
  "04_final_matrices",
  "RLOG_final_wild_known48_no_ANIMAL_031_TOKEN_samples_x_genes_for_sPLSDA.csv"
)

metadata_file <- file.path(
  outdir,
  "02_global_QC_PCA_PERMANOVA",
  "04_final_matrices",
  "metadata_wild_known48_no_ANIMAL_031_TOKEN_for_sPLSDA.csv"
)

wgcna_dir <- file.path(
  outdir,
  "05_WGCNA_sex_axis_ALLGENES"
)

qc_dir <- file.path(
  wgcna_dir,
  "01_QC_soft_threshold"
)

modules_dir <- file.path(
  wgcna_dir,
  "02_modules"
)

traits_dir <- file.path(
  wgcna_dir,
  "03_module_trait"
)

candidates_dir <- file.path(
  wgcna_dir,
  "04_candidate_modules"
)

mapping_dir <- file.path(
  wgcna_dir,
  "05_interpretative_mapping"
)

eigengene_plot_dir <- file.path(
  mapping_dir,
  "01_module_eigengene_plots"
)

mm_gs_plot_dir <- file.path(
  mapping_dir,
  "02_module_membership_gene_significance"
)

mapping_table_dir <- file.path(
  mapping_dir,
  "03_interpretative_tables"
)

functional_dir <- file.path(
  wgcna_dir,
  "06_functional_mapping"
)

functional_gene_mapping_dir <- file.path(
  functional_dir,
  "01_gene_mapping"
)

functional_go_dir <- file.path(
  functional_dir,
  "02_GO_BP"
)

functional_kegg_dir <- file.path(
  functional_dir,
  "03_KEGG"
)

functional_plot_dir <- file.path(
  functional_dir,
  "04_dotplots"
)

functional_summary_dir <- file.path(
  functional_dir,
  "05_integrated_summary"
)

final_outputs_dir <- file.path(
  wgcna_dir,
  "07_final_official_outputs"
)

cleaned_tables_dir <- file.path(
  final_outputs_dir,
  "01_cleaned_tables"
)

site_adjusted_dir <- file.path(
  final_outputs_dir,
  "02_site_adjusted_module_associations"
)

objects_dir <- file.path(
  wgcna_dir,
  "08_objects"
)

log_dir <- file.path(
  outdir,
  "09_logs_sessionInfo"
)

output_directories <- c(
  wgcna_dir,
  qc_dir,
  modules_dir,
  traits_dir,
  candidates_dir,
  mapping_dir,
  eigengene_plot_dir,
  mm_gs_plot_dir,
  mapping_table_dir,
  functional_dir,
  functional_gene_mapping_dir,
  functional_go_dir,
  functional_kegg_dir,
  functional_plot_dir,
  functional_summary_dir,
  final_outputs_dir,
  cleaned_tables_dir,
  site_adjusted_dir,
  objects_dir,
  log_dir
)

invisible(
  lapply(
    output_directories,
    dir.create,
    recursive = TRUE,
    showWarnings = FALSE
  )
)


# ------------------------------------------------------------------------------
# C. ANALYSIS PARAMETERS
# ------------------------------------------------------------------------------

candidate_p_threshold <- 0.05
candidate_abs_r_threshold <- 0.30

soft_power_candidates <- c(
  1:10,
  seq(
    12,
    30,
    by = 2
  )
)

soft_power_r2_target <- 0.80
minimum_mean_connectivity <- 1

network_type <- "signed"
tom_type <- "signed"
cor_type <- "bicor"
max_p_outliers <- 0.10

min_module_size <- 30
merge_cut_height <- 0.25
deep_split <- 2

splsda_ncomp <- 2

splsda_keepX <- c(
  5,
  40
)

remove_cluster_outliers <- FALSE

manual_cluster_outliers <- c(
  "ANIMAL_040_TOKEN",
  "ANIMAL_007_TOKEN",
  "ANIMAL_044_TOKEN"
)

max_candidate_modules_to_plot <- 12
max_genes_to_label_per_plot <- 12
top_hub_genes_per_module_axis <- 25

functional_min_module_genes <- 5
functional_pvalue_cutoff <- 0.10
functional_qvalue_cutoff <- 0.25
functional_show_categories <- 15


# ------------------------------------------------------------------------------
# D. HELPER FUNCTIONS
# ------------------------------------------------------------------------------

check_file <- function(path) {
  
  if (!file.exists(path)) {
    stop(
      "Required input file not found:\n",
      path
    )
  }
}


check_required_columns <- function(
    data,
    required_columns,
    object_name
) {
  
  missing_columns <- setdiff(
    required_columns,
    colnames(data)
  )
  
  if (length(missing_columns) > 0) {
    stop(
      object_name,
      " is missing required columns: ",
      paste(
        missing_columns,
        collapse = ", "
      )
    )
  }
}


safe_numeric <- function(x) {
  
  suppressWarnings(
    as.numeric(
      as.character(x)
    )
  )
}


orient_axis_male_positive <- function(
    score,
    sex
) {
  
  male_median <- stats::median(
    score[
      sex == "Male"
    ],
    na.rm = TRUE
  )
  
  female_median <- stats::median(
    score[
      sex == "Female"
    ],
    na.rm = TRUE
  )
  
  if (
    !is.finite(male_median) ||
    !is.finite(female_median)
  ) {
    stop(
      "Could not orient the sPLS-DA axis because ",
      "sex-specific medians were not finite."
    )
  }
  
  if (male_median < female_median) {
    return(
      -score
    )
  }
  
  score
}


choose_soft_power <- function(
    fit_indices,
    r2_target = 0.80,
    min_mean_connectivity = 1
) {
  
  fit_table <- fit_indices |>
    dplyr::mutate(
      signed_R2 = -sign(slope) * SFT.R.sq
    )
  
  target_candidates <- fit_table |>
    dplyr::filter(
      is.finite(signed_R2),
      is.finite(mean.k.),
      signed_R2 >= r2_target,
      mean.k. >= min_mean_connectivity
    ) |>
    dplyr::arrange(
      Power
    )
  
  if (nrow(target_candidates) > 0) {
    return(
      as.numeric(
        target_candidates$Power[1]
      )
    )
  }
  
  connectivity_candidates <- fit_table |>
    dplyr::filter(
      is.finite(signed_R2),
      is.finite(mean.k.),
      mean.k. >= min_mean_connectivity
    ) |>
    dplyr::arrange(
      dplyr::desc(signed_R2),
      Power
    )
  
  if (nrow(connectivity_candidates) > 0) {
    return(
      as.numeric(
        connectivity_candidates$Power[1]
      )
    )
  }
  
  fallback_candidates <- fit_table |>
    dplyr::filter(
      is.finite(signed_R2)
    ) |>
    dplyr::arrange(
      dplyr::desc(signed_R2),
      Power
    )
  
  if (nrow(fallback_candidates) == 0) {
    stop(
      "No valid soft-threshold power could be selected."
    )
  }
  
  as.numeric(
    fallback_candidates$Power[1]
  )
}


get_bicor_p_matrix <- function(result_object) {
  
  if ("p" %in% names(result_object)) {
    return(
      result_object$p
    )
  }
  
  if ("pvalue" %in% names(result_object)) {
    return(
      result_object$pvalue
    )
  }
  
  if ("p.value" %in% names(result_object)) {
    return(
      result_object$p.value
    )
  }
  
  stop(
    "Could not find the p-value matrix in bicorAndPvalue output. ",
    "Available names: ",
    paste(
      names(result_object),
      collapse = ", "
    )
  )
}


make_heatmap_labels <- function(
    correlation_matrix,
    pvalue_matrix
) {
  
  matrix(
    paste0(
      "r=",
      formatC(
        correlation_matrix,
        digits = 2,
        format = "f"
      ),
      "\nP=",
      formatC(
        pvalue_matrix,
        digits = 2,
        format = "g"
      )
    ),
    nrow = nrow(
      correlation_matrix
    ),
    ncol = ncol(
      correlation_matrix
    ),
    dimnames = dimnames(
      correlation_matrix
    )
  )
}


clean_gene_symbol <- function(x) {
  
  cleaned <- trimws(
    as.character(x)
  )
  
  cleaned <- sub(
    "\\.[0-9]+$",
    "",
    cleaned
  )
  
  cleaned
}


safe_module_filename <- function(x) {
  
  gsub(
    "[^A-Za-z0-9_-]",
    "_",
    x
  )
}


extract_splsda_selected_genes <- function(
    splsda_object,
    component_number
) {
  
  selected_object <- mixOmics::selectVar(
    splsda_object,
    comp = component_number
  )
  
  selected_values <- as.data.frame(
    selected_object$value
  ) |>
    tibble::rownames_to_column(
      "Gene"
    )
  
  loading_column <- setdiff(
    colnames(selected_values),
    "Gene"
  )[1]
  
  selected_values |>
    dplyr::transmute(
      Gene = as.character(Gene),
      Component = component_number,
      Loading = safe_numeric(
        .data[[loading_column]]
      ),
      AbsLoading = abs(Loading)
    ) |>
    dplyr::filter(
      is.finite(Loading)
    ) |>
    dplyr::arrange(
      dplyr::desc(AbsLoading)
    ) |>
    dplyr::mutate(
      RankWithinComponent = dplyr::row_number()
    )
}


safe_enrich_go <- function(
    module_entrez,
    universe_entrez
) {
  
  if (
    length(module_entrez) <
    functional_min_module_genes
  ) {
    return(NULL)
  }
  
  tryCatch(
    clusterProfiler::enrichGO(
      gene = module_entrez,
      universe = universe_entrez,
      OrgDb = org.Hs.eg.db::org.Hs.eg.db,
      keyType = "ENTREZID",
      ont = "BP",
      pAdjustMethod = "BH",
      pvalueCutoff = functional_pvalue_cutoff,
      qvalueCutoff = functional_qvalue_cutoff,
      readable = TRUE
    ),
    error = function(error_object) {
      
      warning(
        "GO BP enrichment failed: ",
        conditionMessage(error_object)
      )
      
      NULL
    }
  )
}


safe_enrich_kegg <- function(
    module_entrez,
    universe_entrez
) {
  
  if (
    length(module_entrez) <
    functional_min_module_genes
  ) {
    return(NULL)
  }
  
  tryCatch(
    clusterProfiler::enrichKEGG(
      gene = module_entrez,
      universe = universe_entrez,
      organism = "hsa",
      keyType = "kegg",
      pAdjustMethod = "BH",
      pvalueCutoff = functional_pvalue_cutoff,
      qvalueCutoff = functional_qvalue_cutoff
    ),
    error = function(error_object) {
      
      warning(
        "KEGG enrichment failed: ",
        conditionMessage(error_object)
      )
      
      NULL
    }
  )
}


fit_site_adjusted_continuous_model <- function(
    module_name,
    predictor_name,
    model_data
) {
  
  model_formula <- stats::as.formula(
    paste0(
      "`",
      module_name,
      "` ~ ",
      predictor_name,
      " + Site"
    )
  )
  
  fitted_model <- stats::lm(
    formula = model_formula,
    data = model_data
  )
  
  coefficient_table <- summary(
    fitted_model
  )$coefficients
  
  if (
    !predictor_name %in%
    rownames(coefficient_table)
  ) {
    return(
      data.frame(
        Module = module_name,
        Predictor = predictor_name,
        Estimate = NA_real_,
        StandardError = NA_real_,
        Tvalue = NA_real_,
        Pvalue = NA_real_,
        ModelR2 = summary(fitted_model)$r.squared,
        AdjustedR2 = summary(fitted_model)$adj.r.squared,
        N = stats::nobs(fitted_model),
        stringsAsFactors = FALSE
      )
    )
  }
  
  data.frame(
    Module = module_name,
    Predictor = predictor_name,
    Estimate = coefficient_table[
      predictor_name,
      "Estimate"
    ],
    StandardError = coefficient_table[
      predictor_name,
      "Std. Error"
    ],
    Tvalue = coefficient_table[
      predictor_name,
      "t value"
    ],
    Pvalue = coefficient_table[
      predictor_name,
      "Pr(>|t|)"
    ],
    ModelR2 = summary(fitted_model)$r.squared,
    AdjustedR2 = summary(fitted_model)$adj.r.squared,
    N = stats::nobs(fitted_model),
    stringsAsFactors = FALSE
  )
}


# ------------------------------------------------------------------------------
# E. INPUT MANIFEST AND DATA IMPORT
# ------------------------------------------------------------------------------

check_file(
  x_file
)

check_file(
  metadata_file
)

input_manifest <- data.frame(
  Input = c(
    "RLOG wild known-sex expression matrix",
    "Wild known-sex metadata"
  ),
  Path = c(
    x_file,
    metadata_file
  ),
  Exists = c(
    file.exists(x_file),
    file.exists(metadata_file)
  ),
  stringsAsFactors = FALSE
)

utils::write.csv(
  input_manifest,
  file.path(
    wgcna_dir,
    "input_manifest.csv"
  ),
  row.names = FALSE
)

x_raw <- utils::read.csv(
  x_file,
  row.names = 1,
  check.names = FALSE
)

metadata <- utils::read.csv(
  metadata_file,
  check.names = FALSE
)

check_required_columns(
  metadata,
  c(
    "Sample",
    "Site",
    "Sex",
    "Maturity",
    "TL",
    "Weight"
  ),
  "metadata"
)

metadata <- metadata |>
  dplyr::mutate(
    Sample = as.character(Sample),
    Site = factor(Site),
    Sex = factor(
      Sex,
      levels = c(
        "Female",
        "Male"
      )
    ),
    Maturity = factor(Maturity),
    TL = safe_numeric(TL),
    Weight = safe_numeric(Weight)
  )

if (anyNA(metadata$Sex)) {
  stop(
    "Metadata contains Sex values other than Female or Male."
  )
}

if (
  "ANIMAL_031_TOKEN" %in% metadata$Sample ||
  "ANIMAL_031_TOKEN" %in% rownames(x_raw)
) {
  stop(
    "ANIMAL_031_TOKEN is present. T2_04 must use only the 48 wild known-sex samples."
  )
}

if (anyDuplicated(metadata$Sample) > 0) {
  stop(
    "Duplicated sample IDs were found in metadata."
  )
}

if (anyDuplicated(rownames(x_raw)) > 0) {
  stop(
    "Duplicated sample IDs were found in the expression matrix."
  )
}

common_samples <- intersect(
  metadata$Sample,
  rownames(x_raw)
)

if (length(common_samples) != 48) {
  stop(
    "Expected 48 shared wild known-sex samples, but found ",
    length(common_samples),
    "."
  )
}

metadata <- metadata |>
  dplyr::filter(
    Sample %in% common_samples
  ) |>
  dplyr::arrange(
    match(
      Sample,
      common_samples
    )
  )

x_raw <- x_raw[
  metadata$Sample,
  ,
  drop = FALSE
]

if (
  !identical(
    rownames(x_raw),
    metadata$Sample
  )
) {
  stop(
    "Sample order mismatch after expression/metadata alignment."
  )
}

x_matrix <- as.matrix(
  x_raw
)

storage.mode(
  x_matrix
) <- "numeric"

if (anyNA(x_matrix)) {
  stop(
    "Expression matrix contains NA values."
  )
}

if (any(!is.finite(x_matrix))) {
  stop(
    "Expression matrix contains non-finite values."
  )
}


# ------------------------------------------------------------------------------
# F. DEFINE THE OFFICIAL ALL-ELIGIBLE-GENE UNIVERSE
# ------------------------------------------------------------------------------

gene_mad <- apply(
  x_matrix,
  2,
  stats::mad,
  na.rm = TRUE,
  constant = 1
)

gene_variability <- tibble::tibble(
  Gene = names(gene_mad),
  MAD = as.numeric(gene_mad)
) |>
  dplyr::mutate(
    FiniteMAD = is.finite(MAD),
    NonZeroMAD = is.finite(MAD) & MAD > 0
  ) |>
  dplyr::arrange(
    dplyr::desc(MAD),
    Gene
  )

eligible_genes <- gene_variability |>
  dplyr::filter(
    FiniteMAD,
    NonZeroMAD
  )

if (nrow(eligible_genes) == 0) {
  stop(
    "No genes had finite MAD > 0."
  )
}

datExpr <- x_matrix[
  metadata$Sample,
  eligible_genes$Gene,
  drop = FALSE
]

storage.mode(
  datExpr
) <- "numeric"

utils::write.csv(
  gene_variability,
  file.path(
    qc_dir,
    "gene_variability_MAD_all_expression_genes.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  eligible_genes,
  file.path(
    qc_dir,
    "all_eligible_genes_MAD_greater_than_zero.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# G. WGCNA INPUT QC
# ------------------------------------------------------------------------------

gsg <- WGCNA::goodSamplesGenes(
  datExpr,
  verbose = 3
)

bad_genes <- colnames(datExpr)[
  !gsg$goodGenes
]

bad_samples <- rownames(datExpr)[
  !gsg$goodSamples
]

utils::write.csv(
  data.frame(
    Gene = bad_genes,
    stringsAsFactors = FALSE
  ),
  file.path(
    qc_dir,
    "removed_bad_genes.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  data.frame(
    Sample = bad_samples,
    stringsAsFactors = FALSE
  ),
  file.path(
    qc_dir,
    "removed_bad_samples.csv"
  ),
  row.names = FALSE
)

if (!gsg$allOK) {
  
  datExpr <- datExpr[
    gsg$goodSamples,
    gsg$goodGenes,
    drop = FALSE
  ]
  
  metadata <- metadata |>
    dplyr::filter(
      Sample %in% rownames(datExpr)
    ) |>
    dplyr::arrange(
      match(
        Sample,
        rownames(datExpr)
      )
    )
}

if (
  !identical(
    metadata$Sample,
    rownames(datExpr)
  )
) {
  stop(
    "Metadata and datExpr sample order mismatch after goodSamplesGenes QC."
  )
}

if (nrow(datExpr) < 40) {
  stop(
    "Fewer than 40 samples remained after WGCNA QC."
  )
}

if (ncol(datExpr) < 1000) {
  stop(
    "Fewer than 1,000 genes remained after WGCNA QC."
  )
}


# ------------------------------------------------------------------------------
# H. SAMPLE CLUSTERING AND FLAGGED BRANCH
# ------------------------------------------------------------------------------

sample_tree <- stats::hclust(
  stats::dist(datExpr),
  method = "average"
)

grDevices::pdf(
  file.path(
    qc_dir,
    "sample_clustering_WGCNA_input.pdf"
  ),
  width = 12,
  height = 7
)

graphics::plot(
  sample_tree,
  main = "Sample clustering — all eligible genes",
  xlab = "",
  sub = "",
  cex = 0.8
)

grDevices::dev.off()

cluster_outlier_samples_present <- intersect(
  manual_cluster_outliers,
  rownames(datExpr)
)

sample_cluster_report <- tibble::tibble(
  Sample = rownames(datExpr),
  Flag_cluster_outlier_branch = (
    Sample %in%
      cluster_outlier_samples_present
  ),
  Removed_from_primary_WGCNA = (
    remove_cluster_outliers &
      Sample %in%
      cluster_outlier_samples_present
  )
) |>
  dplyr::left_join(
    metadata |>
      dplyr::select(
        Sample,
        Site,
        Sex,
        Maturity,
        TL,
        Weight
      ),
    by = "Sample"
  )

utils::write.csv(
  sample_cluster_report,
  file.path(
    qc_dir,
    "sample_cluster_outlier_report.csv"
  ),
  row.names = FALSE
)

if (remove_cluster_outliers) {
  
  datExpr <- datExpr[
    !rownames(datExpr) %in%
      cluster_outlier_samples_present,
    ,
    drop = FALSE
  ]
  
  metadata <- metadata |>
    dplyr::filter(
      Sample %in% rownames(datExpr)
    ) |>
    dplyr::arrange(
      match(
        Sample,
        rownames(datExpr)
      )
    )
  
  if (
    !identical(
      metadata$Sample,
      rownames(datExpr)
    )
  ) {
    stop(
      "Metadata and datExpr mismatch after optional outlier removal."
    )
  }
  
  sample_tree_after_optional_removal <- stats::hclust(
    stats::dist(datExpr),
    method = "average"
  )
  
  grDevices::pdf(
    file.path(
      qc_dir,
      "sample_clustering_after_optional_outlier_removal.pdf"
    ),
    width = 12,
    height = 7
  )
  
  graphics::plot(
    sample_tree_after_optional_removal,
    main = "Sample clustering after optional outlier removal",
    xlab = "",
    sub = "",
    cex = 0.8
  )
  
  grDevices::dev.off()
}

if (nrow(datExpr) < 40) {
  stop(
    "Fewer than 40 samples remained after optional outlier removal."
  )
}

utils::write.csv(
  data.frame(
    remove_cluster_outliers = remove_cluster_outliers,
    flagged_samples = paste(
      cluster_outlier_samples_present,
      collapse = ";"
    ),
    samples_entering_WGCNA = nrow(datExpr),
    genes_entering_WGCNA = ncol(datExpr),
    stringsAsFactors = FALSE
  ),
  file.path(
    qc_dir,
    "WGCNA_input_QC_summary.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# I. FIX THE OFFICIAL NETWORK AS ONE SINGLE BLOCK
# ------------------------------------------------------------------------------

max_block_size <- ncol(
  datExpr
)

if (max_block_size < 1) {
  stop(
    "No genes are available for WGCNA network construction."
  )
}

message(
  "The official WGCNA network will contain all ",
  max_block_size,
  " eligible genes in one single block."
)


# ------------------------------------------------------------------------------
# J. RECREATE THE FINAL T2_03 sPLS-DA AXES
# ------------------------------------------------------------------------------

final_splsda <- mixOmics::splsda(
  X = x_matrix[
    metadata$Sample,
    ,
    drop = FALSE
  ],
  Y = metadata$Sex,
  ncomp = splsda_ncomp,
  keepX = splsda_keepX
)

splsda_scores_raw <- as.data.frame(
  final_splsda$variates$X
)

if (ncol(splsda_scores_raw) < 2) {
  stop(
    "The recreated sPLS-DA model did not return two components."
  )
}

splsda_scores <- splsda_scores_raw |>
  dplyr::transmute(
    Sample = rownames(splsda_scores_raw),
    sPLSDA_comp1 = orient_axis_male_positive(
      comp1,
      metadata$Sex
    ),
    sPLSDA_comp2 = orient_axis_male_positive(
      comp2,
      metadata$Sex
    )
  )

comp1_quantiles <- stats::quantile(
  splsda_scores$sPLSDA_comp1,
  probs = c(
    1 / 3,
    2 / 3
  ),
  na.rm = TRUE,
  names = FALSE
)

splsda_scores <- splsda_scores |>
  dplyr::mutate(
    ModelAxisGroup = dplyr::case_when(
      sPLSDA_comp1 <= comp1_quantiles[1] ~ "Female-like",
      sPLSDA_comp1 >= comp1_quantiles[2] ~ "Male-like",
      TRUE ~ "Intermediate"
    ),
    ModelAxisGroup = factor(
      ModelAxisGroup,
      levels = c(
        "Female-like",
        "Intermediate",
        "Male-like"
      )
    )
  )

metadata_scores <- metadata |>
  dplyr::left_join(
    splsda_scores,
    by = "Sample"
  ) |>
  dplyr::arrange(
    match(
      Sample,
      rownames(datExpr)
    )
  )

if (
  anyNA(metadata_scores$sPLSDA_comp1) ||
  anyNA(metadata_scores$sPLSDA_comp2)
) {
  stop(
    "Missing sPLS-DA scores after joining to metadata."
  )
}

if (
  !identical(
    metadata_scores$Sample,
    rownames(datExpr)
  )
) {
  stop(
    "metadata_scores and datExpr sample order mismatch."
  )
}

utils::write.csv(
  metadata_scores,
  file.path(
    traits_dir,
    "sample_metadata_with_sPLSDA_axes.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# K. SOFT-THRESHOLD SELECTION
# ------------------------------------------------------------------------------

soft_threshold <- WGCNA::pickSoftThreshold(
  datExpr,
  powerVector = soft_power_candidates,
  networkType = network_type,
  corFnc = "bicor",
  corOptions = list(
    use = "pairwise.complete.obs",
    maxPOutliers = max_p_outliers
  ),
  verbose = 5
)

fit_indices <- as.data.frame(
  soft_threshold$fitIndices
) |>
  dplyr::mutate(
    signed_R2 = -sign(slope) * SFT.R.sq
  )

soft_power <- choose_soft_power(
  fit_indices = fit_indices,
  r2_target = soft_power_r2_target,
  min_mean_connectivity = minimum_mean_connectivity
)

selected_power_row <- fit_indices |>
  dplyr::filter(
    Power == soft_power
  ) |>
  dplyr::slice_head(
    n = 1
  )

if (nrow(selected_power_row) != 1) {
  stop(
    "The selected soft-threshold power could not be matched to fit indices."
  )
}

utils::write.csv(
  fit_indices,
  file.path(
    qc_dir,
    "soft_threshold_fit_indices.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  data.frame(
    SelectedPower = soft_power,
    R2Target = soft_power_r2_target,
    MinimumMeanConnectivity = minimum_mean_connectivity,
    SignedR2AtSelectedPower = selected_power_row$signed_R2,
    MeanConnectivityAtSelectedPower = selected_power_row$mean.k.,
    NetworkType = network_type,
    Correlation = cor_type,
    GenesUsed = ncol(datExpr),
    SingleBlockSize = max_block_size,
    stringsAsFactors = FALSE
  ),
  file.path(
    qc_dir,
    "selected_soft_threshold_power.csv"
  ),
  row.names = FALSE
)

soft_threshold_plot_data <- fit_indices |>
  dplyr::transmute(
    Power,
    SignedR2 = signed_R2,
    MeanConnectivity = mean.k.
  )

p_soft_r2 <- ggplot2::ggplot(
  soft_threshold_plot_data,
  ggplot2::aes(
    x = Power,
    y = SignedR2
  )
) +
  ggplot2::geom_hline(
    yintercept = soft_power_r2_target,
    linetype = 2
  ) +
  ggplot2::geom_vline(
    xintercept = soft_power,
    linetype = 3
  ) +
  ggplot2::geom_line() +
  ggplot2::geom_point() +
  ggplot2::theme_classic(
    base_size = 12
  ) +
  ggplot2::labs(
    title = "Soft-threshold selection — all eligible genes",
    subtitle = paste0(
      "Selected power = ",
      soft_power
    ),
    x = "Soft-threshold power",
    y = "Signed scale-free topology fit (R²)"
  )

ggplot2::ggsave(
  filename = file.path(
    qc_dir,
    "soft_threshold_scale_free_fit.pdf"
  ),
  plot = p_soft_r2,
  width = 7,
  height = 5
)

p_soft_connectivity <- ggplot2::ggplot(
  soft_threshold_plot_data,
  ggplot2::aes(
    x = Power,
    y = MeanConnectivity
  )
) +
  ggplot2::geom_vline(
    xintercept = soft_power,
    linetype = 3
  ) +
  ggplot2::geom_line() +
  ggplot2::geom_point() +
  ggplot2::theme_classic(
    base_size = 12
  ) +
  ggplot2::labs(
    title = "Mean connectivity — all eligible genes",
    subtitle = paste0(
      "Selected power = ",
      soft_power
    ),
    x = "Soft-threshold power",
    y = "Mean connectivity"
  )

ggplot2::ggsave(
  filename = file.path(
    qc_dir,
    "soft_threshold_mean_connectivity.pdf"
  ),
  plot = p_soft_connectivity,
  width = 7,
  height = 5
)


# ------------------------------------------------------------------------------
# L. CONSTRUCT THE OFFICIAL SINGLE-BLOCK ALL-GENE NETWORK
# ------------------------------------------------------------------------------

net <- WGCNA::blockwiseModules(
  datExpr,
  power = soft_power,
  maxBlockSize = max_block_size,
  TOMType = tom_type,
  minModuleSize = min_module_size,
  mergeCutHeight = merge_cut_height,
  numericLabels = TRUE,
  pamRespectsDendro = FALSE,
  deepSplit = deep_split,
  networkType = network_type,
  corType = cor_type,
  maxPOutliers = max_p_outliers,
  saveTOMs = FALSE,
  verbose = 5
)

if (length(net$dendrograms) != 1) {
  stop(
    "The official all-gene WGCNA unexpectedly generated ",
    length(net$dendrograms),
    " blocks. A single block was required."
  )
}

if (length(net$blockGenes) != 1) {
  stop(
    "net$blockGenes unexpectedly contains more than one block."
  )
}

if (
  length(net$blockGenes[[1]]) !=
  ncol(datExpr)
) {
  stop(
    "The WGCNA block does not contain every eligible gene."
  )
}

module_colors <- WGCNA::labels2colors(
  net$colors
)

names(module_colors) <- colnames(
  datExpr
)

module_eigengenes <- WGCNA::orderMEs(
  net$MEs
)

module_eigengenes <- module_eigengenes[
  metadata_scores$Sample,
  ,
  drop = FALSE
]

if (
  !identical(
    rownames(module_eigengenes),
    metadata_scores$Sample
  )
) {
  stop(
    "Module eigengene and metadata sample order mismatch."
  )
}

module_assignments <- tibble::tibble(
  Gene = colnames(datExpr),
  ModuleLabel = as.integer(net$colors),
  ModuleColor = as.character(module_colors)
) |>
  dplyr::mutate(
    Module = paste0(
      "ME",
      ModuleLabel
    )
  ) |>
  dplyr::arrange(
    ModuleLabel,
    Gene
  )

module_size_summary <- module_assignments |>
  dplyr::group_by(
    Module,
    ModuleLabel,
    ModuleColor
  ) |>
  dplyr::summarise(
    ModuleSize = dplyr::n_distinct(Gene),
    .groups = "drop"
  ) |>
  dplyr::arrange(
    ModuleLabel
  )

utils::write.csv(
  module_assignments,
  file.path(
    modules_dir,
    "module_gene_assignments.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  module_size_summary,
  file.path(
    modules_dir,
    "module_size_summary.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  data.frame(
    Sample = rownames(module_eigengenes),
    module_eigengenes,
    check.names = FALSE
  ),
  file.path(
    modules_dir,
    "module_eigengenes_samples_x_modules.csv"
  ),
  row.names = FALSE
)

saveRDS(
  net,
  file.path(
    modules_dir,
    "WGCNA_network_object.rds"
  )
)

saveRDS(
  module_eigengenes,
  file.path(
    modules_dir,
    "WGCNA_module_eigengenes.rds"
  )
)

single_block_genes <- net$blockGenes[[1]]

single_block_colors <- module_colors[
  single_block_genes
]

grDevices::pdf(
  file.path(
    modules_dir,
    "gene_dendrogram_module_colors_ALLGENES_single_block.pdf"
  ),
  width = 14,
  height = 8
)

WGCNA::plotDendroAndColors(
  net$dendrograms[[1]],
  single_block_colors,
  groupLabels = "Module colors",
  dendroLabels = FALSE,
  hang = 0.03,
  addGuide = TRUE,
  guideHang = 0.05,
  main = "WGCNA gene dendrogram — all eligible genes in one block"
)

grDevices::dev.off()


# ------------------------------------------------------------------------------
# M. TRAIT MATRIX
# ------------------------------------------------------------------------------

sex_numeric <- ifelse(
  metadata_scores$Sex == "Male",
  1,
  0
)

site_design <- stats::model.matrix(
  ~ 0 + Site,
  data = metadata_scores
)

maturity_design <- stats::model.matrix(
  ~ 0 + Maturity,
  data = metadata_scores
)

axis_group_design <- stats::model.matrix(
  ~ 0 + ModelAxisGroup,
  data = metadata_scores
)

colnames(site_design) <- sub(
  "^Site",
  "Site_",
  colnames(site_design)
)

colnames(maturity_design) <- sub(
  "^Maturity",
  "Maturity_",
  colnames(maturity_design)
)

colnames(axis_group_design) <- sub(
  "^ModelAxisGroup",
  "AxisGroup_",
  colnames(axis_group_design)
)

trait_matrix <- cbind(
  Sex_Male = sex_numeric,
  TL = metadata_scores$TL,
  Weight = metadata_scores$Weight,
  sPLSDA_comp1 = metadata_scores$sPLSDA_comp1,
  sPLSDA_comp2 = metadata_scores$sPLSDA_comp2,
  maturity_design,
  site_design,
  axis_group_design
)

trait_matrix <- as.data.frame(
  trait_matrix
)

rownames(trait_matrix) <- metadata_scores$Sample

zero_variance_traits <- names(
  which(
    vapply(
      trait_matrix,
      function(trait_values) {
        
        trait_sd <- stats::sd(
          trait_values,
          na.rm = TRUE
        )
        
        !is.finite(trait_sd) ||
          trait_sd == 0
      },
      logical(1)
    )
  )
)

if (length(zero_variance_traits) > 0) {
  trait_matrix <- trait_matrix |>
    dplyr::select(
      -dplyr::all_of(
        zero_variance_traits
      )
    )
}

utils::write.csv(
  data.frame(
    Sample = rownames(trait_matrix),
    trait_matrix,
    check.names = FALSE
  ),
  file.path(
    traits_dir,
    "WGCNA_trait_matrix.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# N. MODULE–TRAIT ASSOCIATIONS
# ------------------------------------------------------------------------------

module_trait_test <- WGCNA::bicorAndPvalue(
  x = as.matrix(module_eigengenes),
  y = as.matrix(trait_matrix),
  use = "pairwise.complete.obs",
  maxPOutliers = max_p_outliers,
  robustY = FALSE
)

module_trait_cor <- module_trait_test$bicor

module_trait_p <- get_bicor_p_matrix(
  module_trait_test
)

module_trait_long <- expand.grid(
  Module = rownames(module_trait_cor),
  Trait = colnames(module_trait_cor),
  stringsAsFactors = FALSE
) |>
  dplyr::mutate(
    Correlation = as.vector(module_trait_cor),
    Pvalue = as.vector(module_trait_p)
  ) |>
  dplyr::group_by(
    Trait
  ) |>
  dplyr::mutate(
    FDR_within_trait = stats::p.adjust(
      Pvalue,
      method = "BH"
    )
  ) |>
  dplyr::ungroup() |>
  dplyr::mutate(
    FDR_global = stats::p.adjust(
      Pvalue,
      method = "BH"
    ),
    ModuleLabel = suppressWarnings(
      as.integer(
        sub(
          "^ME",
          "",
          Module
        )
      )
    )
  ) |>
  dplyr::left_join(
    module_size_summary,
    by = c(
      "Module",
      "ModuleLabel"
    )
  ) |>
  dplyr::arrange(
    Trait,
    Pvalue
  )

utils::write.csv(
  module_trait_long,
  file.path(
    traits_dir,
    "module_trait_correlations_long.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  data.frame(
    Module = rownames(module_trait_cor),
    module_trait_cor,
    check.names = FALSE
  ),
  file.path(
    traits_dir,
    "module_trait_correlation_matrix.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  data.frame(
    Module = rownames(module_trait_p),
    module_trait_p,
    check.names = FALSE
  ),
  file.path(
    traits_dir,
    "module_trait_pvalue_matrix.csv"
  ),
  row.names = FALSE
)

heatmap_text <- make_heatmap_labels(
  module_trait_cor,
  module_trait_p
)

heatmap_height <- max(
  8,
  0.38 * nrow(module_trait_cor) + 2
)

heatmap_width <- max(
  11,
  0.45 * ncol(module_trait_cor) + 4
)

grDevices::pdf(
  file.path(
    traits_dir,
    "module_trait_correlation_heatmap.pdf"
  ),
  width = heatmap_width,
  height = heatmap_height
)

pheatmap::pheatmap(
  module_trait_cor,
  display_numbers = heatmap_text,
  number_color = "black",
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  border_color = NA,
  main = "WGCNA module–trait associations",
  fontsize = 9,
  fontsize_number = 7
)

grDevices::dev.off()

main_traits <- intersect(
  c(
    "Sex_Male",
    "sPLSDA_comp1",
    "sPLSDA_comp2",
    "TL",
    "Weight"
  ),
  colnames(module_trait_cor)
)

focused_cor <- module_trait_cor[
  ,
  main_traits,
  drop = FALSE
]

focused_p <- module_trait_p[
  ,
  main_traits,
  drop = FALSE
]

focused_text <- make_heatmap_labels(
  focused_cor,
  focused_p
)

grDevices::pdf(
  file.path(
    traits_dir,
    "module_trait_correlation_heatmap_focused.pdf"
  ),
  width = 8,
  height = heatmap_height
)

pheatmap::pheatmap(
  focused_cor,
  display_numbers = focused_text,
  number_color = "black",
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  border_color = NA,
  main = "WGCNA modules and sex-associated axes",
  fontsize = 10,
  fontsize_number = 8
)

grDevices::dev.off()


# ------------------------------------------------------------------------------
# O. CANDIDATE SEX-AXIS MODULES
# ------------------------------------------------------------------------------

candidate_axis_associations <- module_trait_long |>
  dplyr::filter(
    Trait %in% c(
      "sPLSDA_comp1",
      "sPLSDA_comp2"
    ),
    abs(Correlation) >= candidate_abs_r_threshold,
    Pvalue < candidate_p_threshold,
    ModuleLabel != 0,
    ModuleColor != "grey"
  ) |>
  dplyr::arrange(
    Pvalue
  )

candidate_modules <- candidate_axis_associations |>
  dplyr::distinct(
    Module,
    ModuleLabel,
    ModuleColor,
    ModuleSize
  ) |>
  dplyr::arrange(
    ModuleLabel
  )

binary_sex_associations <- module_trait_long |>
  dplyr::filter(
    Trait == "Sex_Male"
  ) |>
  dplyr::arrange(
    Pvalue
  )

candidate_gene_assignments <- module_assignments |>
  dplyr::filter(
    Module %in%
      candidate_modules$Module
  ) |>
  dplyr::arrange(
    ModuleLabel,
    Gene
  )

utils::write.csv(
  candidate_axis_associations,
  file.path(
    candidates_dir,
    "candidate_sex_axis_module_associations.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  candidate_modules,
  file.path(
    candidates_dir,
    "candidate_sex_axis_modules.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  binary_sex_associations,
  file.path(
    candidates_dir,
    "binary_sex_module_associations.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  candidate_gene_assignments,
  file.path(
    candidates_dir,
    "genes_in_candidate_sex_axis_modules.csv"
  ),
  row.names = FALSE
)

if (nrow(candidate_modules) == 0) {
  stop(
    "No non-grey candidate modules met the predefined axis thresholds."
  )
}


# ------------------------------------------------------------------------------
# P. GENE-LEVEL MODULE MEMBERSHIP AND AXIS ASSOCIATIONS
# ------------------------------------------------------------------------------

gene_module_membership <- WGCNA::bicorAndPvalue(
  x = datExpr,
  y = as.matrix(module_eigengenes),
  use = "pairwise.complete.obs",
  maxPOutliers = max_p_outliers,
  robustY = FALSE
)

gene_axis_test <- WGCNA::bicorAndPvalue(
  x = datExpr,
  y = as.matrix(
    metadata_scores |>
      dplyr::select(
        sPLSDA_comp1,
        sPLSDA_comp2
      )
  ),
  use = "pairwise.complete.obs",
  maxPOutliers = max_p_outliers,
  robustY = FALSE
)

gene_module_membership_p <- get_bicor_p_matrix(
  gene_module_membership
)

gene_axis_test_p <- get_bicor_p_matrix(
  gene_axis_test
)

gene_statistics <- tibble::tibble(
  Gene = colnames(datExpr),
  ModuleLabel = as.integer(net$colors),
  ModuleColor = as.character(
    module_colors[
      colnames(datExpr)
    ]
  )
) |>
  dplyr::mutate(
    Module = paste0(
      "ME",
      ModuleLabel
    )
  )

for (
  module_name in
  colnames(gene_module_membership$bicor)
) {
  
  gene_statistics[[paste0("MM_", module_name)]] <-
    gene_module_membership$bicor[
      ,
      module_name
    ]
  
  gene_statistics[[paste0("MM_P_", module_name)]] <-
    gene_module_membership_p[
      ,
      module_name
    ]
}

for (
  axis_name in
  colnames(gene_axis_test$bicor)
) {
  
  gene_statistics[[paste0("GS_", axis_name)]] <-
    gene_axis_test$bicor[
      ,
      axis_name
    ]
  
  gene_statistics[[paste0("GS_P_", axis_name)]] <-
    gene_axis_test_p[
      ,
      axis_name
    ]
}

candidate_gene_statistics <- gene_statistics |>
  dplyr::filter(
    Module %in%
      candidate_modules$Module
  )

utils::write.csv(
  gene_statistics,
  file.path(
    candidates_dir,
    "gene_module_membership_and_axis_statistics.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  candidate_gene_statistics,
  file.path(
    candidates_dir,
    "candidate_module_gene_statistics.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# Q. MODULE EIGENGES WITH METADATA
# ------------------------------------------------------------------------------

module_eigengene_table <- as.data.frame(
  module_eigengenes
) |>
  tibble::rownames_to_column(
    "Sample"
  ) |>
  dplyr::left_join(
    metadata_scores |>
      dplyr::select(
        Sample,
        Site,
        Sex,
        Maturity,
        TL,
        Weight,
        sPLSDA_comp1,
        sPLSDA_comp2,
        ModelAxisGroup
      ),
    by = "Sample"
  ) |>
  dplyr::mutate(
    Site = factor(Site),
    Sex = factor(
      Sex,
      levels = c(
        "Female",
        "Male"
      )
    ),
    Maturity = factor(Maturity),
    ModelAxisGroup = factor(
      ModelAxisGroup,
      levels = c(
        "Female-like",
        "Intermediate",
        "Male-like"
      )
    )
  )

if (
  !identical(
    module_eigengene_table$Sample,
    rownames(module_eigengenes)
  )
) {
  stop(
    "Sample order mismatch in module eigengene table."
  )
}

utils::write.csv(
  module_eigengene_table,
  file.path(
    mapping_table_dir,
    "module_eigengenes_with_metadata.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# R. RANK AND SELECT CANDIDATE MODULES FOR FIGURES
# ------------------------------------------------------------------------------

candidate_module_plot_ranking <- candidate_axis_associations |>
  dplyr::group_by(
    Module,
    ModuleLabel,
    ModuleColor,
    ModuleSize
  ) |>
  dplyr::summarise(
    BestAxisPvalue = min(
      Pvalue,
      na.rm = TRUE
    ),
    MaximumAbsAxisCorrelation = max(
      abs(Correlation),
      na.rm = TRUE
    ),
    AssociatedAxes = paste(
      sort(
        unique(Trait)
      ),
      collapse = ";"
    ),
    .groups = "drop"
  ) |>
  dplyr::arrange(
    BestAxisPvalue,
    dplyr::desc(
      MaximumAbsAxisCorrelation
    )
  )

candidate_modules_to_plot <- candidate_module_plot_ranking |>
  dplyr::slice_head(
    n = min(
      max_candidate_modules_to_plot,
      nrow(candidate_module_plot_ranking)
    )
  ) |>
  dplyr::pull(
    Module
  )

utils::write.csv(
  candidate_module_plot_ranking,
  file.path(
    mapping_table_dir,
    "candidate_module_plot_ranking.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  data.frame(
    Module = candidate_modules_to_plot,
    PlotOrder = seq_along(
      candidate_modules_to_plot
    ),
    stringsAsFactors = FALSE
  ),
  file.path(
    mapping_table_dir,
    "candidate_modules_selected_for_interpretative_plots.csv"
  ),
  row.names = FALSE
)

module_eigengene_long <- module_eigengene_table |>
  dplyr::select(
    Sample,
    Site,
    Sex,
    Maturity,
    TL,
    Weight,
    sPLSDA_comp1,
    sPLSDA_comp2,
    ModelAxisGroup,
    dplyr::all_of(
      candidate_modules_to_plot
    )
  ) |>
  tidyr::pivot_longer(
    cols = dplyr::all_of(
      candidate_modules_to_plot
    ),
    names_to = "Module",
    values_to = "Eigengene"
  ) |>
  dplyr::mutate(
    Module = factor(
      Module,
      levels = candidate_modules_to_plot
    )
  )

utils::write.csv(
  module_eigengene_long,
  file.path(
    mapping_table_dir,
    "candidate_module_eigengenes_long.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# S. EIGENGENE FIGURES
# ------------------------------------------------------------------------------

figure_height <- max(
  6,
  ceiling(
    length(candidate_modules_to_plot) / 4
  ) * 3.5
)

p_eigengene_axis_group <- ggplot2::ggplot(
  module_eigengene_long,
  ggplot2::aes(
    x = ModelAxisGroup,
    y = Eigengene,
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
    size = 2.3,
    alpha = 0.85
  ) +
  ggplot2::facet_wrap(
    ~ Module,
    scales = "free_y"
  ) +
  ggplot2::guides(
    fill = "none"
  ) +
  ggplot2::theme_bw(
    base_size = 11
  ) +
  ggplot2::labs(
    title = "Candidate module eigengenes by transcriptomic sex-axis group",
    subtitle = paste0(
      "ModelAxisGroup is derived descriptively from ",
      "sPLS-DA component 1 tertiles"
    ),
    x = "Model-axis group",
    y = "Module eigengene",
    shape = "Sex"
  ) +
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(
      angle = 35,
      hjust = 1
    )
  )

ggplot2::ggsave(
  filename = file.path(
    eigengene_plot_dir,
    "candidate_module_eigengenes_by_ModelAxisGroup.pdf"
  ),
  plot = p_eigengene_axis_group,
  width = 11,
  height = figure_height
)

p_eigengene_comp1 <- ggplot2::ggplot(
  module_eigengene_long,
  ggplot2::aes(
    x = sPLSDA_comp1,
    y = Eigengene,
    color = Site,
    shape = Sex
  )
) +
  ggplot2::geom_point(
    size = 2.5,
    alpha = 0.85
  ) +
  ggplot2::geom_smooth(
    ggplot2::aes(
      group = 1
    ),
    method = "lm",
    se = TRUE,
    color = "black",
    linewidth = 0.55
  ) +
  ggplot2::facet_wrap(
    ~ Module,
    scales = "free_y"
  ) +
  ggplot2::theme_bw(
    base_size = 11
  ) +
  ggplot2::labs(
    title = "Candidate module eigengenes along sPLS-DA component 1",
    subtitle = "Higher values represent the male-like direction",
    x = "sPLS-DA component 1",
    y = "Module eigengene",
    color = "Site",
    shape = "Sex"
  )

ggplot2::ggsave(
  filename = file.path(
    eigengene_plot_dir,
    "candidate_module_eigengenes_vs_sPLSDA_comp1.pdf"
  ),
  plot = p_eigengene_comp1,
  width = 12,
  height = figure_height
)

p_eigengene_comp2 <- ggplot2::ggplot(
  module_eigengene_long,
  ggplot2::aes(
    x = sPLSDA_comp2,
    y = Eigengene,
    color = Site,
    shape = Sex
  )
) +
  ggplot2::geom_point(
    size = 2.5,
    alpha = 0.85
  ) +
  ggplot2::geom_smooth(
    ggplot2::aes(
      group = 1
    ),
    method = "lm",
    se = TRUE,
    color = "black",
    linewidth = 0.55
  ) +
  ggplot2::facet_wrap(
    ~ Module,
    scales = "free_y"
  ) +
  ggplot2::theme_bw(
    base_size = 11
  ) +
  ggplot2::labs(
    title = "Candidate module eigengenes along sPLS-DA component 2",
    x = "sPLS-DA component 2",
    y = "Module eigengene",
    color = "Site",
    shape = "Sex"
  )

ggplot2::ggsave(
  filename = file.path(
    eigengene_plot_dir,
    "candidate_module_eigengenes_vs_sPLSDA_comp2.pdf"
  ),
  plot = p_eigengene_comp2,
  width = 12,
  height = figure_height
)

p_eigengene_sex <- ggplot2::ggplot(
  module_eigengene_long,
  ggplot2::aes(
    x = Sex,
    y = Eigengene,
    fill = Sex
  )
) +
  ggplot2::geom_boxplot(
    outlier.shape = NA,
    alpha = 0.75
  ) +
  ggplot2::geom_jitter(
    ggplot2::aes(
      color = Site
    ),
    width = 0.15,
    height = 0,
    size = 2.2,
    alpha = 0.85
  ) +
  ggplot2::facet_wrap(
    ~ Module,
    scales = "free_y"
  ) +
  ggplot2::guides(
    fill = "none"
  ) +
  ggplot2::theme_bw(
    base_size = 11
  ) +
  ggplot2::labs(
    title = "Candidate module eigengenes by known sex",
    subtitle = "Site is shown as environmental context",
    x = "Sex",
    y = "Module eigengene",
    color = "Site"
  )

ggplot2::ggsave(
  filename = file.path(
    eigengene_plot_dir,
    "candidate_module_eigengenes_by_known_Sex.pdf"
  ),
  plot = p_eigengene_sex,
  width = 11,
  height = figure_height
)


# ------------------------------------------------------------------------------
# T. MODULE MEMBERSHIP VS GENE SIGNIFICANCE
# ------------------------------------------------------------------------------

gene_statistics_mapping <- gene_statistics |>
  dplyr::mutate(
    AbsGS_sPLSDA_comp1 = abs(
      GS_sPLSDA_comp1
    ),
    AbsGS_sPLSDA_comp2 = abs(
      GS_sPLSDA_comp2
    )
  )

hub_gene_summary_list <- list()
mm_gs_manifest_list <- list()

for (
  module_name in
  candidate_modules_to_plot
) {
  
  module_label <- suppressWarnings(
    as.integer(
      sub(
        "^ME",
        "",
        module_name
      )
    )
  )
  
  if (!is.finite(module_label)) {
    
    warning(
      "Skipping ",
      module_name,
      ": module label could not be parsed."
    )
    
    next
  }
  
  mm_column <- paste0(
    "MM_",
    module_name
  )
  
  mm_p_column <- paste0(
    "MM_P_",
    module_name
  )
  
  if (
    !mm_column %in%
    colnames(gene_statistics_mapping)
  ) {
    
    warning(
      "Skipping ",
      module_name,
      ": column ",
      mm_column,
      " was not found."
    )
    
    next
  }
  
  module_gene_data <- gene_statistics_mapping |>
    dplyr::filter(
      ModuleLabel == module_label
    ) |>
    dplyr::mutate(
      ModuleMembership = .data[[mm_column]],
      AbsModuleMembership = abs(
        ModuleMembership
      ),
      HubAxisScoreComp1 = (
        AbsModuleMembership *
          AbsGS_sPLSDA_comp1
      ),
      HubAxisScoreComp2 = (
        AbsModuleMembership *
          AbsGS_sPLSDA_comp2
      )
    )
  
  if (
    mm_p_column %in%
    colnames(module_gene_data)
  ) {
    
    module_gene_data <- module_gene_data |>
      dplyr::mutate(
        ModuleMembershipPvalue =
          .data[[mm_p_column]]
      )
    
  } else {
    
    module_gene_data <- module_gene_data |>
      dplyr::mutate(
        ModuleMembershipPvalue = NA_real_
      )
  }
  
  module_gene_data <- module_gene_data |>
    dplyr::filter(
      is.finite(ModuleMembership),
      is.finite(GS_sPLSDA_comp1),
      is.finite(GS_sPLSDA_comp2)
    )
  
  if (nrow(module_gene_data) == 0) {
    
    warning(
      "No finite MM/GS values were available for ",
      module_name,
      "."
    )
    
    next
  }
  
  module_color <- unique(
    module_gene_data$ModuleColor
  )
  
  if (length(module_color) != 1) {
    
    stop(
      module_name,
      " matched more than one module color: ",
      paste(
        module_color,
        collapse = ", "
      )
    )
  }
  
  message(
    module_name,
    " matched ModuleLabel ",
    module_label,
    " / color ",
    module_color,
    " / genes ",
    nrow(module_gene_data)
  )
  
  # --------------------------------------------------------------------------
  # T1. Select genes to label for component 1
  # --------------------------------------------------------------------------
  
  labels_comp1 <- module_gene_data |>
    dplyr::arrange(
      dplyr::desc(
        HubAxisScoreComp1
      )
    ) |>
    dplyr::slice_head(
      n = min(
        max_genes_to_label_per_plot,
        nrow(module_gene_data)
      )
    )
  
  if (
    "ZP1" %in% module_gene_data$Gene &&
    !"ZP1" %in% labels_comp1$Gene
  ) {
    
    labels_comp1 <- dplyr::bind_rows(
      labels_comp1,
      module_gene_data |>
        dplyr::filter(
          Gene == "ZP1"
        )
    ) |>
      dplyr::distinct(
        Gene,
        .keep_all = TRUE
      )
  }
  
  # --------------------------------------------------------------------------
  # T2. Select genes to label for component 2
  # --------------------------------------------------------------------------
  
  labels_comp2 <- module_gene_data |>
    dplyr::arrange(
      dplyr::desc(
        HubAxisScoreComp2
      )
    ) |>
    dplyr::slice_head(
      n = min(
        max_genes_to_label_per_plot,
        nrow(module_gene_data)
      )
    )
  
  if (
    "ZP1" %in% module_gene_data$Gene &&
    !"ZP1" %in% labels_comp2$Gene
  ) {
    
    labels_comp2 <- dplyr::bind_rows(
      labels_comp2,
      module_gene_data |>
        dplyr::filter(
          Gene == "ZP1"
        )
    ) |>
      dplyr::distinct(
        Gene,
        .keep_all = TRUE
      )
  }
  
  # --------------------------------------------------------------------------
  # T3. Module membership vs component-1 gene significance
  # --------------------------------------------------------------------------
  
  p_mm_gs_comp1 <- ggplot2::ggplot(
    module_gene_data,
    ggplot2::aes(
      x = AbsModuleMembership,
      y = AbsGS_sPLSDA_comp1
    )
  ) +
    ggplot2::geom_point(
      alpha = 0.65,
      size = 2
    ) +
    ggplot2::geom_smooth(
      method = "lm",
      se = TRUE,
      color = "black",
      linewidth = 0.55
    ) +
    ggrepel::geom_text_repel(
      data = labels_comp1,
      ggplot2::aes(
        label = Gene
      ),
      max.overlaps = Inf,
      show.legend = FALSE,
      box.padding = 0.35,
      point.padding = 0.20,
      min.segment.length = 0,
      size = 3
    ) +
    ggplot2::theme_bw(
      base_size = 11
    ) +
    ggplot2::labs(
      title = paste0(
        module_name,
        " (",
        module_color,
        "): MM vs comp1 GS"
      ),
      subtitle = "Labels ranked by |MM| × |GS|",
      x = "|Module membership|",
      y = "|Gene significance for sPLS-DA component 1|"
    )
  
  comp1_plot_file <- paste0(
    "MM_vs_GS_sPLSDA_comp1_",
    module_name,
    "_",
    module_color,
    ".pdf"
  )
  
  ggplot2::ggsave(
    filename = file.path(
      mm_gs_plot_dir,
      comp1_plot_file
    ),
    plot = p_mm_gs_comp1,
    width = 7,
    height = 6
  )
  
  # --------------------------------------------------------------------------
  # T4. Module membership vs component-2 gene significance
  # --------------------------------------------------------------------------
  
  p_mm_gs_comp2 <- ggplot2::ggplot(
    module_gene_data,
    ggplot2::aes(
      x = AbsModuleMembership,
      y = AbsGS_sPLSDA_comp2
    )
  ) +
    ggplot2::geom_point(
      alpha = 0.65,
      size = 2
    ) +
    ggplot2::geom_smooth(
      method = "lm",
      se = TRUE,
      color = "black",
      linewidth = 0.55
    ) +
    ggrepel::geom_text_repel(
      data = labels_comp2,
      ggplot2::aes(
        label = Gene
      ),
      max.overlaps = Inf,
      show.legend = FALSE,
      box.padding = 0.35,
      point.padding = 0.20,
      min.segment.length = 0,
      size = 3
    ) +
    ggplot2::theme_bw(
      base_size = 11
    ) +
    ggplot2::labs(
      title = paste0(
        module_name,
        " (",
        module_color,
        "): MM vs comp2 GS"
      ),
      subtitle = "Labels ranked by |MM| × |GS|",
      x = "|Module membership|",
      y = "|Gene significance for sPLS-DA component 2|"
    )
  
  comp2_plot_file <- paste0(
    "MM_vs_GS_sPLSDA_comp2_",
    module_name,
    "_",
    module_color,
    ".pdf"
  )
  
  ggplot2::ggsave(
    filename = file.path(
      mm_gs_plot_dir,
      comp2_plot_file
    ),
    plot = p_mm_gs_comp2,
    width = 7,
    height = 6
  )
  
  # --------------------------------------------------------------------------
  # T5. Rank hub-axis genes for component 1
  # --------------------------------------------------------------------------
  
  hub_comp1 <- module_gene_data |>
    dplyr::arrange(
      dplyr::desc(
        HubAxisScoreComp1
      )
    ) |>
    dplyr::slice_head(
      n = min(
        top_hub_genes_per_module_axis,
        nrow(module_gene_data)
      )
    ) |>
    dplyr::transmute(
      Module = module_name,
      ModuleLabel = module_label,
      ModuleColor = module_color,
      Axis = "sPLSDA_comp1",
      Rank = dplyr::row_number(),
      Gene,
      ModuleMembership,
      ModuleMembershipPvalue,
      AbsModuleMembership,
      GeneSignificance = GS_sPLSDA_comp1,
      GeneSignificancePvalue =
        GS_P_sPLSDA_comp1,
      AbsGeneSignificance =
        AbsGS_sPLSDA_comp1,
      HubAxisScore = HubAxisScoreComp1
    )
  
  # --------------------------------------------------------------------------
  # T6. Rank hub-axis genes for component 2
  # --------------------------------------------------------------------------
  
  hub_comp2 <- module_gene_data |>
    dplyr::arrange(
      dplyr::desc(
        HubAxisScoreComp2
      )
    ) |>
    dplyr::slice_head(
      n = min(
        top_hub_genes_per_module_axis,
        nrow(module_gene_data)
      )
    ) |>
    dplyr::transmute(
      Module = module_name,
      ModuleLabel = module_label,
      ModuleColor = module_color,
      Axis = "sPLSDA_comp2",
      Rank = dplyr::row_number(),
      Gene,
      ModuleMembership,
      ModuleMembershipPvalue,
      AbsModuleMembership,
      GeneSignificance = GS_sPLSDA_comp2,
      GeneSignificancePvalue =
        GS_P_sPLSDA_comp2,
      AbsGeneSignificance =
        AbsGS_sPLSDA_comp2,
      HubAxisScore = HubAxisScoreComp2
    )
  
  # The double brackets must remain together in R.
  
  hub_gene_summary_list[[length(hub_gene_summary_list) + 1]] <-
    dplyr::bind_rows(
      hub_comp1,
      hub_comp2
    )
  
  mm_gs_manifest_list[[length(mm_gs_manifest_list) + 1]] <-
    data.frame(
      Module = module_name,
      ModuleLabel = module_label,
      ModuleColor = module_color,
      nGenes = nrow(module_gene_data),
      Comp1Plot = comp1_plot_file,
      Comp2Plot = comp2_plot_file,
      stringsAsFactors = FALSE
    )
}


# ------------------------------------------------------------------------------
# T7. Combine and export MM-vs-GS results
# ------------------------------------------------------------------------------

if (length(hub_gene_summary_list) > 0) {
  
  hub_gene_summary <- dplyr::bind_rows(
    hub_gene_summary_list
  )
  
  utils::write.csv(
    hub_gene_summary,
    file.path(
      mapping_table_dir,
      "top_module_hub_axis_genes_by_candidate_module.csv"
    ),
    row.names = FALSE
  )
  
} else {
  
  hub_gene_summary <- tibble::tibble()
  
  writeLines(
    "No module hub-axis gene summaries were generated.",
    con = file.path(
      mapping_table_dir,
      "top_module_hub_axis_genes_SKIPPED.txt"
    )
  )
}

if (length(mm_gs_manifest_list) > 0) {
  
  mm_gs_plot_manifest <- dplyr::bind_rows(
    mm_gs_manifest_list
  )
  
  utils::write.csv(
    mm_gs_plot_manifest,
    file.path(
      mapping_table_dir,
      "MM_vs_GS_plot_manifest.csv"
    ),
    row.names = FALSE
  )
  
} else {
  
  mm_gs_plot_manifest <- tibble::tibble()
  
  writeLines(
    "No MM-vs-GS plots were generated.",
    con = file.path(
      mapping_table_dir,
      "MM_vs_GS_plot_manifest_SKIPPED.txt"
    )
  )
}


# ------------------------------------------------------------------------------
# U. MODULE-LEVEL INTERPRETATIVE SUMMARY
# ------------------------------------------------------------------------------

candidate_axis_summary_wide <- module_trait_long |>
  dplyr::filter(
    Trait %in% c(
      "sPLSDA_comp1",
      "sPLSDA_comp2",
      "Sex_Male"
    )
  ) |>
  dplyr::select(
    Module,
    Trait,
    Correlation,
    Pvalue,
    FDR_within_trait,
    FDR_global
  ) |>
  tidyr::pivot_wider(
    names_from = Trait,
    values_from = c(
      Correlation,
      Pvalue,
      FDR_within_trait,
      FDR_global
    )
  )

if (nrow(hub_gene_summary) > 0) {
  
  top_hub_gene_names <- hub_gene_summary |>
    dplyr::filter(
      Rank <= 10
    ) |>
    dplyr::group_by(
      Module,
      Axis
    ) |>
    dplyr::summarise(
      TopHubAxisGenes = paste(
        Gene,
        collapse = ";"
      ),
      .groups = "drop"
    ) |>
    tidyr::pivot_wider(
      names_from = Axis,
      values_from = TopHubAxisGenes,
      names_prefix = "TopGenes_"
    )
  
} else {
  
  top_hub_gene_names <- tibble::tibble(
    Module = character(0)
  )
}

module_interpretative_summary <- candidate_modules |>
  dplyr::left_join(
    candidate_axis_summary_wide,
    by = "Module"
  ) |>
  dplyr::left_join(
    top_hub_gene_names,
    by = "Module"
  ) |>
  dplyr::arrange(
    Pvalue_sPLSDA_comp1,
    Pvalue_sPLSDA_comp2
  )

utils::write.csv(
  module_interpretative_summary,
  file.path(
    mapping_table_dir,
    "candidate_module_interpretative_summary.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# V. MAP THE COMPLETE sPLS-DA PANEL TO WGCNA MODULES
# ------------------------------------------------------------------------------

splsda_selected_comp1 <- extract_splsda_selected_genes(
  final_splsda,
  component_number = 1
)

splsda_selected_comp2 <- extract_splsda_selected_genes(
  final_splsda,
  component_number = 2
)

splsda_selected_long <- dplyr::bind_rows(
  splsda_selected_comp1,
  splsda_selected_comp2
)

splsda_selected_union <- splsda_selected_long |>
  dplyr::group_by(
    Gene
  ) |>
  dplyr::summarise(
    Components = paste(
      sort(
        unique(Component)
      ),
      collapse = ";"
    ),
    LoadingComp1 = {
      index_comp1 <- which(
        Component == 1
      )
      
      if (length(index_comp1) > 0) {
        Loading[index_comp1[1]]
      } else {
        NA_real_
      }
    },
    LoadingComp2 = {
      index_comp2 <- which(
        Component == 2
      )
      
      if (length(index_comp2) > 0) {
        Loading[index_comp2[1]]
      } else {
        NA_real_
      }
    },
    MaximumAbsLoading = max(
      AbsLoading,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) |>
  dplyr::arrange(
    dplyr::desc(
      MaximumAbsLoading
    )
  ) |>
  dplyr::mutate(
    OverallLoadingRank = dplyr::row_number()
  )

splsda_wgcna_mapping <- splsda_selected_union |>
  dplyr::left_join(
    module_assignments |>
      dplyr::select(
        Gene,
        Module,
        ModuleLabel,
        ModuleColor
      ),
    by = "Gene"
  ) |>
  dplyr::left_join(
    module_size_summary,
    by = c(
      "Module",
      "ModuleLabel",
      "ModuleColor"
    )
  ) |>
  dplyr::mutate(
    WGCNAStatus = dplyr::case_when(
      is.na(ModuleLabel) ~
        "Not_in_all_eligible_WGCNA",
      
      ModuleLabel == 0 |
        ModuleColor == "grey" ~
        "In_WGCNA_grey_unassigned",
      
      TRUE ~
        "Assigned_to_non_grey_module"
    )
  ) |>
  dplyr::arrange(
    OverallLoadingRank
  )

splsda_module_overlap_summary <- splsda_wgcna_mapping |>
  dplyr::count(
    WGCNAStatus,
    Module,
    ModuleLabel,
    ModuleColor,
    name = "SelectedGenes"
  ) |>
  dplyr::arrange(
    WGCNAStatus,
    ModuleLabel
  )

utils::write.csv(
  splsda_selected_long,
  file.path(
    cleaned_tables_dir,
    "final_sPLSDA_selected_genes_long.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  splsda_selected_union,
  file.path(
    cleaned_tables_dir,
    "final_sPLSDA_selected_genes_union.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  splsda_wgcna_mapping,
  file.path(
    cleaned_tables_dir,
    "final_sPLSDA_selected_genes_mapped_to_WGCNA.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  splsda_module_overlap_summary,
  file.path(
    cleaned_tables_dir,
    "sPLSDA_selected_genes_WGCNA_overlap_summary.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# W. SITE-ADJUSTED MODULE ASSOCIATIONS
# ------------------------------------------------------------------------------

module_model_data <- as.data.frame(
  module_eigengenes
) |>
  tibble::rownames_to_column(
    "Sample"
  ) |>
  dplyr::left_join(
    metadata_scores |>
      dplyr::select(
        Sample,
        Site,
        Sex,
        Maturity,
        TL,
        Weight,
        sPLSDA_comp1,
        sPLSDA_comp2,
        ModelAxisGroup
      ),
    by = "Sample"
  )

if (anyNA(module_model_data$Site)) {
  stop(
    "Missing Site values in module model data."
  )
}

module_names <- colnames(
  module_eigengenes
)

site_adjusted_comp1 <- purrr::map_dfr(
  module_names,
  fit_site_adjusted_continuous_model,
  predictor_name = "sPLSDA_comp1",
  model_data = module_model_data
)

site_adjusted_comp2 <- purrr::map_dfr(
  module_names,
  fit_site_adjusted_continuous_model,
  predictor_name = "sPLSDA_comp2",
  model_data = module_model_data
)

site_adjusted_sex <- purrr::map_dfr(
  module_names,
  function(module_name) {
    
    model_formula <- stats::as.formula(
      paste0(
        "`",
        module_name,
        "` ~ Sex + Site"
      )
    )
    
    fitted_model <- stats::lm(
      formula = model_formula,
      data = module_model_data
    )
    
    coefficient_table <- summary(
      fitted_model
    )$coefficients
    
    sex_coefficient <- grep(
      "^Sex",
      rownames(coefficient_table),
      value = TRUE
    )[1]
    
    if (is.na(sex_coefficient)) {
      return(
        data.frame(
          Module = module_name,
          Predictor = "Sex_Male",
          Estimate = NA_real_,
          StandardError = NA_real_,
          Tvalue = NA_real_,
          Pvalue = NA_real_,
          ModelR2 = summary(fitted_model)$r.squared,
          AdjustedR2 = summary(fitted_model)$adj.r.squared,
          N = stats::nobs(fitted_model),
          stringsAsFactors = FALSE
        )
      )
    }
    
    data.frame(
      Module = module_name,
      Predictor = "Sex_Male",
      Estimate = coefficient_table[
        sex_coefficient,
        "Estimate"
      ],
      StandardError = coefficient_table[
        sex_coefficient,
        "Std. Error"
      ],
      Tvalue = coefficient_table[
        sex_coefficient,
        "t value"
      ],
      Pvalue = coefficient_table[
        sex_coefficient,
        "Pr(>|t|)"
      ],
      ModelR2 = summary(fitted_model)$r.squared,
      AdjustedR2 = summary(fitted_model)$adj.r.squared,
      N = stats::nobs(fitted_model),
      stringsAsFactors = FALSE
    )
  }
)

site_adjusted_module_associations <- dplyr::bind_rows(
  site_adjusted_comp1,
  site_adjusted_comp2,
  site_adjusted_sex
) |>
  dplyr::group_by(
    Predictor
  ) |>
  dplyr::mutate(
    FDRWithinPredictor = stats::p.adjust(
      Pvalue,
      method = "BH"
    )
  ) |>
  dplyr::ungroup() |>
  dplyr::mutate(
    ModuleLabel = suppressWarnings(
      as.integer(
        sub(
          "^ME",
          "",
          Module
        )
      )
    )
  ) |>
  dplyr::left_join(
    module_size_summary,
    by = c(
      "Module",
      "ModuleLabel"
    )
  ) |>
  dplyr::arrange(
    Predictor,
    Pvalue
  )

site_adjusted_candidate_associations <-
  site_adjusted_module_associations |>
  dplyr::filter(
    ModuleLabel != 0,
    ModuleColor != "grey",
    Predictor %in% c(
      "sPLSDA_comp1",
      "sPLSDA_comp2"
    ),
    Pvalue < candidate_p_threshold
  ) |>
  dplyr::arrange(
    Predictor,
    Pvalue
  )

utils::write.csv(
  site_adjusted_module_associations,
  file.path(
    site_adjusted_dir,
    "module_eigengene_associations_adjusted_for_Site.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  site_adjusted_candidate_associations,
  file.path(
    site_adjusted_dir,
    "candidate_module_associations_adjusted_for_Site.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# X. FUNCTIONAL GENE MAPPING
# ------------------------------------------------------------------------------

all_wgcna_gene_symbols <- module_assignments |>
  dplyr::transmute(
    Gene = as.character(Gene),
    CleanSymbol = clean_gene_symbol(Gene)
  ) |>
  dplyr::filter(
    !is.na(CleanSymbol),
    CleanSymbol != ""
  ) |>
  dplyr::distinct(
    Gene,
    CleanSymbol
  )

human_symbol_entrez_mapping <- AnnotationDbi::select(
  org.Hs.eg.db::org.Hs.eg.db,
  keys = unique(
    all_wgcna_gene_symbols$CleanSymbol
  ),
  keytype = "SYMBOL",
  columns = c(
    "SYMBOL",
    "ENTREZID",
    "GENENAME"
  )
) |>
  dplyr::filter(
    !is.na(ENTREZID)
  ) |>
  dplyr::distinct(
    SYMBOL,
    ENTREZID,
    GENENAME
  )

wgcna_gene_mapping <- all_wgcna_gene_symbols |>
  dplyr::left_join(
    human_symbol_entrez_mapping,
    by = c(
      "CleanSymbol" = "SYMBOL"
    )
  ) |>
  dplyr::left_join(
    module_assignments |>
      dplyr::select(
        Gene,
        Module,
        ModuleLabel,
        ModuleColor
      ),
    by = "Gene"
  ) |>
  dplyr::mutate(
    MappingStatus = dplyr::case_when(
      !is.na(ENTREZID) ~
        "Mapped_to_human_ENTREZ",
      
      grepl(
        "^LOC",
        CleanSymbol
      ) ~
        "Unmapped_LOC_gene",
      
      TRUE ~
        "Unmapped_symbol"
    )
  ) |>
  dplyr::arrange(
    ModuleLabel,
    Gene,
    ENTREZID
  )

mapping_summary_global <- wgcna_gene_mapping |>
  dplyr::group_by(
    MappingStatus
  ) |>
  dplyr::summarise(
    Genes = dplyr::n_distinct(Gene),
    .groups = "drop"
  ) |>
  dplyr::mutate(
    Proportion = Genes / sum(Genes)
  )

mapping_summary_by_module <- wgcna_gene_mapping |>
  dplyr::filter(
    Module %in%
      candidate_modules$Module
  ) |>
  dplyr::group_by(
    Module,
    ModuleLabel,
    ModuleColor
  ) |>
  dplyr::summarise(
    ModuleGenes = dplyr::n_distinct(Gene),
    MappedGenes = dplyr::n_distinct(
      Gene[
        !is.na(ENTREZID)
      ]
    ),
    MappedEntrezIDs = dplyr::n_distinct(
      ENTREZID[
        !is.na(ENTREZID)
      ]
    ),
    MappingRate = MappedGenes / ModuleGenes,
    .groups = "drop"
  ) |>
  dplyr::arrange(
    ModuleLabel
  )

utils::write.csv(
  wgcna_gene_mapping,
  file.path(
    functional_gene_mapping_dir,
    "WGCNA_gene_to_human_ENTREZ_mapping.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  mapping_summary_global,
  file.path(
    functional_gene_mapping_dir,
    "WGCNA_gene_mapping_summary_global.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  mapping_summary_by_module,
  file.path(
    functional_gene_mapping_dir,
    "candidate_module_gene_mapping_summary.csv"
  ),
  row.names = FALSE
)

universe_entrez <- wgcna_gene_mapping |>
  dplyr::filter(
    !is.na(ENTREZID)
  ) |>
  dplyr::pull(
    ENTREZID
  ) |>
  unique()

if (
  length(universe_entrez) <
  functional_min_module_genes
) {
  stop(
    "Too few WGCNA genes mapped to human ENTREZ IDs."
  )
}


# ------------------------------------------------------------------------------
# Y. GO BP AND KEGG ENRICHMENT
# ------------------------------------------------------------------------------

go_results_list <- list()
kegg_results_list <- list()
functional_summary_list <- list()

for (
  module_index in
  seq_len(
    nrow(candidate_modules)
  )
) {
  
  module_name <- candidate_modules$Module[
    module_index
  ]
  
  module_label <- candidate_modules$ModuleLabel[
    module_index
  ]
  
  module_color <- candidate_modules$ModuleColor[
    module_index
  ]
  
  module_file_label <- safe_module_filename(
    paste0(
      module_name,
      "_",
      module_color
    )
  )
  
  module_mapping <- wgcna_gene_mapping |>
    dplyr::filter(
      Module == module_name
    )
  
  module_entrez <- module_mapping |>
    dplyr::filter(
      !is.na(ENTREZID)
    ) |>
    dplyr::pull(
      ENTREZID
    ) |>
    unique()
  
  module_gene_count <- dplyr::n_distinct(
    module_mapping$Gene
  )
  
  module_mapped_gene_count <- dplyr::n_distinct(
    module_mapping$Gene[
      !is.na(
        module_mapping$ENTREZID
      )
    ]
  )
  
  module_mapping_rate <- (
    module_mapped_gene_count /
      module_gene_count
  )
  
  utils::write.csv(
    module_mapping,
    file.path(
      functional_gene_mapping_dir,
      paste0(
        module_file_label,
        "_gene_mapping.csv"
      )
    ),
    row.names = FALSE
  )
  
  # --------------------------------------------------------------------------
  # Y1. GO Biological Process
  # --------------------------------------------------------------------------
  
  go_result <- safe_enrich_go(
    module_entrez = module_entrez,
    universe_entrez = universe_entrez
  )
  
  if (
    !is.null(go_result) &&
    nrow(
      as.data.frame(go_result)
    ) > 0
  ) {
    
    go_table <- as.data.frame(
      go_result
    ) |>
      dplyr::mutate(
        Module = module_name,
        ModuleLabel = module_label,
        ModuleColor = module_color,
        Database = "GO_BP"
      ) |>
      dplyr::relocate(
        Module,
        ModuleLabel,
        ModuleColor,
        Database
      )
    
    go_results_list[[length(go_results_list) + 1]] <-
      go_table
    
    utils::write.csv(
      go_table,
      file.path(
        functional_go_dir,
        paste0(
          module_file_label,
          "_GO_BP_enrichment.csv"
        )
      ),
      row.names = FALSE
    )
    
    p_go <- enrichplot::dotplot(
      go_result,
      showCategory = functional_show_categories
    ) +
      ggplot2::labs(
        title = paste0(
          module_name,
          " (",
          module_color,
          ") — GO Biological Process"
        )
      ) +
      ggplot2::theme_bw(
        base_size = 11
      )
    
    ggplot2::ggsave(
      filename = file.path(
        functional_plot_dir,
        paste0(
          module_file_label,
          "_GO_BP_dotplot.pdf"
        )
      ),
      plot = p_go,
      width = 10,
      height = 7
    )
    
  } else {
    
    writeLines(
      paste0(
        "No GO Biological Process terms passed the current thresholds for ",
        module_name,
        " (",
        module_color,
        ")."
      ),
      con = file.path(
        functional_go_dir,
        paste0(
          module_file_label,
          "_GO_BP_NO_ENRICHMENT.txt"
        )
      )
    )
  }
  
  # --------------------------------------------------------------------------
  # Y2. KEGG
  # --------------------------------------------------------------------------
  
  kegg_result <- safe_enrich_kegg(
    module_entrez = module_entrez,
    universe_entrez = universe_entrez
  )
  
  if (
    !is.null(kegg_result) &&
    nrow(
      as.data.frame(kegg_result)
    ) > 0
  ) {
    
    kegg_table <- as.data.frame(
      kegg_result
    ) |>
      dplyr::mutate(
        Module = module_name,
        ModuleLabel = module_label,
        ModuleColor = module_color,
        Database = "KEGG"
      ) |>
      dplyr::relocate(
        Module,
        ModuleLabel,
        ModuleColor,
        Database
      )
    
    kegg_results_list[[length(kegg_results_list) + 1]] <-
      kegg_table
    
    utils::write.csv(
      kegg_table,
      file.path(
        functional_kegg_dir,
        paste0(
          module_file_label,
          "_KEGG_enrichment.csv"
        )
      ),
      row.names = FALSE
    )
    
    p_kegg <- enrichplot::dotplot(
      kegg_result,
      showCategory = functional_show_categories
    ) +
      ggplot2::labs(
        title = paste0(
          module_name,
          " (",
          module_color,
          ") — KEGG pathways"
        )
      ) +
      ggplot2::theme_bw(
        base_size = 11
      )
    
    ggplot2::ggsave(
      filename = file.path(
        functional_plot_dir,
        paste0(
          module_file_label,
          "_KEGG_dotplot.pdf"
        )
      ),
      plot = p_kegg,
      width = 10,
      height = 7
    )
    
  } else {
    
    writeLines(
      paste0(
        "No KEGG pathways passed the current thresholds for ",
        module_name,
        " (",
        module_color,
        ")."
      ),
      con = file.path(
        functional_kegg_dir,
        paste0(
          module_file_label,
          "_KEGG_NO_ENRICHMENT.txt"
        )
      )
    )
  }
  
  # --------------------------------------------------------------------------
  # Y3. Module-level functional summary
  # --------------------------------------------------------------------------
  
  go_table_summary <- if (
    !is.null(go_result) &&
    nrow(
      as.data.frame(go_result)
    ) > 0
  ) {
    
    as.data.frame(go_result) |>
      dplyr::arrange(
        p.adjust
      )
    
  } else {
    
    data.frame()
  }
  
  kegg_table_summary <- if (
    !is.null(kegg_result) &&
    nrow(
      as.data.frame(kegg_result)
    ) > 0
  ) {
    
    as.data.frame(kegg_result) |>
      dplyr::arrange(
        p.adjust
      )
    
  } else {
    
    data.frame()
  }
  
  top_go_terms <- if (
    nrow(go_table_summary) > 0
  ) {
    
    paste(
      utils::head(
        go_table_summary$Description,
        10
      ),
      collapse = "; "
    )
    
  } else {
    
    "No retained GO BP enrichment"
  }
  
  top_kegg_terms <- if (
    nrow(kegg_table_summary) > 0
  ) {
    
    paste(
      utils::head(
        kegg_table_summary$Description,
        10
      ),
      collapse = "; "
    )
    
  } else {
    
    "No retained KEGG enrichment"
  }
  
  functional_summary_list[[length(functional_summary_list) + 1]] <-
    data.frame(
      Module = module_name,
      ModuleLabel = module_label,
      ModuleColor = module_color,
      ModuleGenes = module_gene_count,
      MappedGenes = module_mapped_gene_count,
      MappingRate = module_mapping_rate,
      GO_BP_terms_retained = nrow(
        go_table_summary
      ),
      KEGG_terms_retained = nrow(
        kegg_table_summary
      ),
      Top_GO_BP_terms = top_go_terms,
      Top_KEGG_pathways = top_kegg_terms,
      stringsAsFactors = FALSE
    )
}


# ------------------------------------------------------------------------------
# Y4. Combine all GO results
# ------------------------------------------------------------------------------

if (length(go_results_list) > 0) {
  
  all_go_results <- dplyr::bind_rows(
    go_results_list
  ) |>
    dplyr::arrange(
      ModuleLabel,
      p.adjust,
      pvalue
    )
  
  utils::write.csv(
    all_go_results,
    file.path(
      functional_go_dir,
      "ALL_candidate_modules_GO_BP_enrichment.csv"
    ),
    row.names = FALSE
  )
  
} else {
  
  all_go_results <- tibble::tibble()
  
  writeLines(
    "No GO Biological Process enrichment was retained for any candidate module.",
    con = file.path(
      functional_go_dir,
      "ALL_candidate_modules_GO_BP_NO_ENRICHMENT.txt"
    )
  )
}


# ------------------------------------------------------------------------------
# Y5. Combine all KEGG results
# ------------------------------------------------------------------------------

if (length(kegg_results_list) > 0) {
  
  all_kegg_results <- dplyr::bind_rows(
    kegg_results_list
  ) |>
    dplyr::arrange(
      ModuleLabel,
      p.adjust,
      pvalue
    )
  
  utils::write.csv(
    all_kegg_results,
    file.path(
      functional_kegg_dir,
      "ALL_candidate_modules_KEGG_enrichment.csv"
    ),
    row.names = FALSE
  )
  
} else {
  
  all_kegg_results <- tibble::tibble()
  
  writeLines(
    "No KEGG enrichment was retained for any candidate module.",
    con = file.path(
      functional_kegg_dir,
      "ALL_candidate_modules_KEGG_NO_ENRICHMENT.txt"
    )
  )
}


# ------------------------------------------------------------------------------
# Y6. Combine functional summaries
# ------------------------------------------------------------------------------

if (length(functional_summary_list) > 0) {
  
  functional_module_summary <- dplyr::bind_rows(
    functional_summary_list
  ) |>
    dplyr::arrange(
      ModuleLabel
    )
  
} else {
  
  functional_module_summary <- tibble::tibble(
    Module = character(0),
    ModuleLabel = integer(0),
    ModuleColor = character(0),
    ModuleGenes = integer(0),
    MappedGenes = integer(0),
    MappingRate = numeric(0),
    GO_BP_terms_retained = integer(0),
    KEGG_terms_retained = integer(0),
    Top_GO_BP_terms = character(0),
    Top_KEGG_pathways = character(0)
  )
}

candidate_module_axis_functional_summary <-
  module_interpretative_summary |>
  dplyr::left_join(
    functional_module_summary,
    by = c(
      "Module",
      "ModuleLabel",
      "ModuleColor"
    )
  ) |>
  dplyr::arrange(
    Pvalue_sPLSDA_comp1,
    Pvalue_sPLSDA_comp2
  )

utils::write.csv(
  functional_module_summary,
  file.path(
    functional_summary_dir,
    "candidate_module_functional_summary.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  candidate_module_axis_functional_summary,
  file.path(
    functional_summary_dir,
    "candidate_module_axis_and_functional_summary.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# Y7. Top GO terms per candidate module
# ------------------------------------------------------------------------------

top_go_compact <- if (
  nrow(all_go_results) > 0
) {
  
  all_go_results |>
    dplyr::group_by(
      Module,
      ModuleLabel,
      ModuleColor
    ) |>
    dplyr::arrange(
      p.adjust,
      pvalue,
      .by_group = TRUE
    ) |>
    dplyr::slice_head(
      n = 10
    ) |>
    dplyr::mutate(
      RankWithinModule = dplyr::row_number()
    ) |>
    dplyr::ungroup() |>
    dplyr::select(
      dplyr::any_of(
        c(
          "Module",
          "ModuleLabel",
          "ModuleColor",
          "RankWithinModule",
          "ID",
          "Description",
          "GeneRatio",
          "BgRatio",
          "pvalue",
          "p.adjust",
          "qvalue",
          "Count",
          "geneID"
        )
      )
    )
  
} else {
  
  tibble::tibble()
}


# ------------------------------------------------------------------------------
# Y8. Top KEGG pathways per candidate module
# ------------------------------------------------------------------------------

top_kegg_compact <- if (
  nrow(all_kegg_results) > 0
) {
  
  all_kegg_results |>
    dplyr::group_by(
      Module,
      ModuleLabel,
      ModuleColor
    ) |>
    dplyr::arrange(
      p.adjust,
      pvalue,
      .by_group = TRUE
    ) |>
    dplyr::slice_head(
      n = 10
    ) |>
    dplyr::mutate(
      RankWithinModule = dplyr::row_number()
    ) |>
    dplyr::ungroup() |>
    dplyr::select(
      dplyr::any_of(
        c(
          "Module",
          "ModuleLabel",
          "ModuleColor",
          "RankWithinModule",
          "ID",
          "Description",
          "GeneRatio",
          "BgRatio",
          "pvalue",
          "p.adjust",
          "qvalue",
          "Count",
          "geneID"
        )
      )
    )
  
} else {
  
  tibble::tibble()
}

if (nrow(top_go_compact) > 0) {
  
  utils::write.csv(
    top_go_compact,
    file.path(
      functional_summary_dir,
      "top10_GO_BP_terms_per_candidate_module.csv"
    ),
    row.names = FALSE
  )
}

if (nrow(top_kegg_compact) > 0) {
  
  utils::write.csv(
    top_kegg_compact,
    file.path(
      functional_summary_dir,
      "top10_KEGG_pathways_per_candidate_module.csv"
    ),
    row.names = FALSE
  )
}


# ------------------------------------------------------------------------------
# Z. SAVE THE COMPLETE OFFICIAL WGCNA OBJECT
# ------------------------------------------------------------------------------

official_wgcna_object <- list(
  analysis_label = "T2_04_WGCNA_ALL_ELIGIBLE_GENES_SINGLE_BLOCK",
  gene_universe = paste0(
    "All genes in the final rlog matrix with finite MAD > 0 ",
    "that passed WGCNA::goodSamplesGenes()"
  ),
  network_structure = "One single WGCNA block containing all eligible genes",
  expression_matrix = datExpr,
  metadata_scores = metadata_scores,
  splsda_model = final_splsda,
  splsda_selected_genes_long = splsda_selected_long,
  splsda_selected_genes_union = splsda_selected_union,
  splsda_gene_module_mapping = splsda_wgcna_mapping,
  network = net,
  module_colors = module_colors,
  module_assignments = module_assignments,
  module_size_summary = module_size_summary,
  module_eigengenes = module_eigengenes,
  trait_matrix = trait_matrix,
  module_trait_correlations = module_trait_cor,
  module_trait_pvalues = module_trait_p,
  module_trait_long = module_trait_long,
  candidate_axis_associations = candidate_axis_associations,
  candidate_modules = candidate_modules,
  gene_statistics = gene_statistics,
  candidate_gene_statistics = candidate_gene_statistics,
  hub_gene_summary = hub_gene_summary,
  module_interpretative_summary = module_interpretative_summary,
  site_adjusted_module_associations =
    site_adjusted_module_associations,
  site_adjusted_candidate_associations =
    site_adjusted_candidate_associations,
  functional_gene_mapping = wgcna_gene_mapping,
  functional_module_summary = functional_module_summary,
  go_enrichment = all_go_results,
  kegg_enrichment = all_kegg_results,
  selected_power = soft_power,
  soft_threshold_fit = fit_indices,
  parameters = list(
    samples = nrow(datExpr),
    genes = ncol(datExpr),
    single_block_size = max_block_size,
    number_of_blocks = length(net$dendrograms),
    network_type = network_type,
    tom_type = tom_type,
    correlation = cor_type,
    max_p_outliers = max_p_outliers,
    min_module_size = min_module_size,
    merge_cut_height = merge_cut_height,
    deep_split = deep_split,
    candidate_abs_r_threshold =
      candidate_abs_r_threshold,
    candidate_p_threshold =
      candidate_p_threshold,
    functional_pvalue_cutoff =
      functional_pvalue_cutoff,
    functional_qvalue_cutoff =
      functional_qvalue_cutoff,
    remove_cluster_outliers =
      remove_cluster_outliers,
    manual_cluster_outliers =
      manual_cluster_outliers,
    splsda_keepX =
      splsda_keepX
  )
)

saveRDS(
  official_wgcna_object,
  file.path(
    objects_dir,
    "T2_04_WGCNA_ALLGENES_SINGLEBLOCK_complete_object.rds"
  )
)

saveRDS(
  datExpr,
  file.path(
    objects_dir,
    "T2_04_WGCNA_ALLGENES_SINGLEBLOCK_datExpr.rds"
  )
)

saveRDS(
  module_assignments,
  file.path(
    objects_dir,
    "T2_04_WGCNA_ALLGENES_SINGLEBLOCK_module_assignments.rds"
  )
)

saveRDS(
  module_eigengenes,
  file.path(
    objects_dir,
    "T2_04_WGCNA_ALLGENES_SINGLEBLOCK_module_eigengenes.rds"
  )
)


# ------------------------------------------------------------------------------
# ZA. FINAL SUMMARY
# ------------------------------------------------------------------------------

summary_table <- data.frame(
  Metric = c(
    "Samples used",
    "Genes in final rlog matrix",
    "Genes with finite MAD greater than zero",
    "Genes entering WGCNA after goodSamplesGenes QC",
    "Number of network blocks",
    "Genes in the single network block",
    "Selected soft-threshold power",
    "Signed R2 at selected power",
    "Mean connectivity at selected power",
    "Detected modules excluding grey",
    "Grey genes",
    "Grey proportion",
    "Candidate non-grey sex-axis modules",
    "sPLSDA genes represented in WGCNA",
    "sPLSDA genes assigned to non-grey modules",
    "Candidate axis association absolute r threshold",
    "Candidate axis association P threshold",
    "sPLSDA keepX component 1",
    "sPLSDA keepX component 2",
    "Cluster outlier removal enabled",
    "Cluster outlier samples flagged"
  ),
  Value = c(
    nrow(datExpr),
    ncol(x_matrix),
    nrow(eligible_genes),
    ncol(datExpr),
    length(net$dendrograms),
    length(net$blockGenes[[1]]),
    soft_power,
    selected_power_row$signed_R2,
    selected_power_row$mean.k.,
    sum(
      module_size_summary$ModuleColor != "grey"
    ),
    sum(
      module_assignments$ModuleColor == "grey"
    ),
    mean(
      module_assignments$ModuleColor == "grey"
    ),
    nrow(candidate_modules),
    sum(
      !is.na(
        splsda_wgcna_mapping$ModuleLabel
      )
    ),
    sum(
      splsda_wgcna_mapping$WGCNAStatus ==
        "Assigned_to_non_grey_module"
    ),
    candidate_abs_r_threshold,
    candidate_p_threshold,
    splsda_keepX[1],
    splsda_keepX[2],
    remove_cluster_outliers,
    paste(
      cluster_outlier_samples_present,
      collapse = ";"
    )
  ),
  stringsAsFactors = FALSE
)

utils::write.csv(
  summary_table,
  file.path(
    wgcna_dir,
    "T2_04_WGCNA_ALLGENES_SINGLEBLOCK_summary.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# ZB. README AND SESSION INFORMATION
# ------------------------------------------------------------------------------

readme_lines <- c(
  "T2_04 OFFICIAL WGCNA — ALL ELIGIBLE GENES, SINGLE BLOCK",
  "=======================================================",
  "",
  paste0(
    "Run date: ",
    Sys.time()
  ),
  "",
  "Analysis population:",
  "- 48 wild individuals with known sex.",
  "- ANIMAL_031_TOKEN was excluded from network construction and testing.",
  "",
  "Official gene universe:",
  paste0(
    "- All genes in the final rlog matrix with finite MAD > 0 ",
    "that passed WGCNA::goodSamplesGenes()."
  ),
  paste0(
    "- Genes entering WGCNA: ",
    ncol(datExpr),
    "."
  ),
  "",
  "Network structure:",
  paste0(
    "- One single WGCNA block containing all ",
    ncol(datExpr),
    " eligible genes."
  ),
  paste0(
    "- maxBlockSize was set dynamically to ncol(datExpr) = ",
    max_block_size,
    "."
  ),
  paste0(
    "- Number of blocks returned by WGCNA: ",
    length(net$dendrograms),
    "."
  ),
  "",
  "Scientific rationale:",
  paste0(
    "- The all-gene universe was selected to contextualize the complete ",
    "45-gene sPLS-DA panel without imposing a fixed top-MAD cutoff."
  ),
  "",
  "Network parameters:",
  paste0(
    "- Network type: ",
    network_type
  ),
  paste0(
    "- TOM type: ",
    tom_type
  ),
  paste0(
    "- Correlation: ",
    cor_type
  ),
  paste0(
    "- Selected power: ",
    soft_power
  ),
  paste0(
    "- Minimum module size: ",
    min_module_size
  ),
  paste0(
    "- Merge cut height: ",
    merge_cut_height
  ),
  paste0(
    "- Deep split: ",
    deep_split
  ),
  "",
  "Candidate modules:",
  paste0(
    "- Non-grey modules with |r| >= ",
    candidate_abs_r_threshold,
    " and nominal P < ",
    candidate_p_threshold,
    " for sPLSDA_comp1 or sPLSDA_comp2."
  ),
  "",
  "Interpretation:",
  paste0(
    "- Associations with sPLS-DA components are descriptive and ",
    "integrative, not independent validation."
  ),
  "- ME0 / grey is excluded from biological candidate interpretation.",
  "",
  "Downstream source:",
  paste0(
    "- T2_05 ssGSEA and all subsequent module analyses must use ",
    "this all-gene single-block WGCNA object."
  ),
  "",
  "Canonical object:",
  paste0(
    "- 08_objects/",
    "T2_04_WGCNA_ALLGENES_SINGLEBLOCK_complete_object.rds"
  )
)

writeLines(
  readme_lines,
  con = file.path(
    wgcna_dir,
    "README_T2_04_WGCNA_ALLGENES_SINGLEBLOCK.txt"
  )
)

capture.output(
  sessionInfo(),
  file = file.path(
    log_dir,
    "sessionInfo_T2_04_WGCNA_ALLGENES_SINGLEBLOCK.txt"
  )
)

message("")
message(
  "T2_04 official all-gene single-block WGCNA completed successfully."
)

message(
  "Output directory: ",
  wgcna_dir
)

message(
  "Samples used: ",
  nrow(datExpr)
)

message(
  "Genes used: ",
  ncol(datExpr)
)

message(
  "Number of WGCNA blocks: ",
  length(net$dendrograms)
)

message(
  "Genes in the single WGCNA block: ",
  length(net$blockGenes[[1]])
)

message(
  "Selected soft-threshold power: ",
  soft_power
)

message(
  "Detected non-grey modules: ",
  sum(
    module_size_summary$ModuleColor != "grey"
  )
)

message(
  "Candidate sex-axis modules: ",
  nrow(candidate_modules)
)

message(
  "sPLS-DA genes assigned to non-grey modules: ",
  sum(
    splsda_wgcna_mapping$WGCNAStatus ==
      "Assigned_to_non_grey_module"
  ),
  "/",
  nrow(splsda_wgcna_mapping)
)

message(
  "Canonical downstream RDS: ",
  file.path(
    objects_dir,
    "T2_04_WGCNA_ALLGENES_SINGLEBLOCK_complete_object.rds"
  )
)

###############################################################################
# TRIAL 2 — WGCNA MODULE GO/KEGG FACETED BARPLOTS
#
# Paste this entire section at the END of the Trial 2 WGCNA functional
# mapping code.
#
# Outputs:
#   - T2_module_GO_enrichment_faceted_barplot.pdf/png
#   - T2_module_KEGG_enrichment_faceted_barplot.pdf/png
#   - Tables containing the standardized and plotted enrichment results
###############################################################################

###############################################################################
# T2.A. REQUIRED PACKAGES
###############################################################################

required_plot_packages <- c(
  "dplyr",
  "readr",
  "stringr",
  "ggplot2"
)

missing_plot_packages <- required_plot_packages[
  !vapply(
    required_plot_packages,
    requireNamespace,
    quietly = TRUE,
    FUN.VALUE = logical(1)
  )
]

if (length(missing_plot_packages) > 0) {
  stop(
    paste0(
      "Missing packages: ",
      paste(missing_plot_packages, collapse = ", ")
    )
  )
}

###############################################################################
# T2.B. PATHS
###############################################################################

base_input_dir <- "{{WORKSPACE_ROOT}}"

trial2_dir <- file.path(
  base_input_dir,
  "SexBaseline_Paper1_DESeq2_T2"
)

t2_enrichment_figure_dir <- file.path(
  trial2_dir,
  "05_WGCNA_sex_axis_ALLGENES",
  "06_functional_mapping",
  "06_plots"
)

t2_enrichment_table_dir <- file.path(
  trial2_dir,
  "05_WGCNA_sex_axis_ALLGENES",
  "06_functional_mapping",
  "07_faceted_plot_tables"
)

dir.create(
  t2_enrichment_figure_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  t2_enrichment_table_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

###############################################################################
# T2.C. HELPER FUNCTIONS
###############################################################################

t2_first_existing_file <- function(candidate_paths) {
  
  candidate_paths <- unique(candidate_paths)
  candidate_paths <- candidate_paths[!is.na(candidate_paths)]
  candidate_paths <- candidate_paths[nzchar(candidate_paths)]
  
  existing_paths <- candidate_paths[file.exists(candidate_paths)]
  
  if (length(existing_paths) == 0) {
    return(NA_character_)
  }
  
  existing_paths[1]
}

t2_recursive_find <- function(
    root_directory,
    filename_pattern
) {
  
  if (!dir.exists(root_directory)) {
    return(character(0))
  }
  
  list.files(
    path = root_directory,
    pattern = filename_pattern,
    recursive = TRUE,
    full.names = TRUE,
    ignore.case = TRUE
  )
}

t2_find_first_column <- function(
    data_object,
    candidate_names
) {
  
  matched_names <- candidate_names[
    candidate_names %in% colnames(data_object)
  ]
  
  if (length(matched_names) == 0) {
    return(NA_character_)
  }
  
  matched_names[1]
}

t2_standardize_enrichment_table <- function(
    enrichment_data,
    ontology_name,
    module_lookup
) {
  
  enrichment_data <- as.data.frame(
    enrichment_data,
    check.names = FALSE
  )
  
  module_column <- t2_find_first_column(
    enrichment_data,
    c(
      "Module",
      "module",
      "ModuleID",
      "module_id",
      "Cluster",
      "cluster"
    )
  )
  
  description_column <- t2_find_first_column(
    enrichment_data,
    c(
      "Description",
      "description",
      "Term",
      "term",
      "GO_term",
      "GOterm",
      "Pathway",
      "pathway"
    )
  )
  
  adjusted_p_column <- t2_find_first_column(
    enrichment_data,
    c(
      "p.adjust",
      "p_adjust",
      "AdjustedPValue",
      "adjusted_p_value",
      "padj",
      "FDR",
      "qvalue"
    )
  )
  
  count_column <- t2_find_first_column(
    enrichment_data,
    c(
      "Count",
      "count",
      "GeneCount",
      "gene_count"
    )
  )
  
  if (is.na(module_column)) {
    stop("Trial 2 enrichment table has no module column.")
  }
  
  if (is.na(description_column)) {
    stop("Trial 2 enrichment table has no description column.")
  }
  
  if (is.na(adjusted_p_column)) {
    stop("Trial 2 enrichment table has no adjusted p-value column.")
  }
  
  standardized_data <- enrichment_data |>
    dplyr::transmute(
      ModuleInput = as.character(.data[[module_column]]),
      Description = as.character(.data[[description_column]]),
      AdjustedPValue = suppressWarnings(
        as.numeric(.data[[adjusted_p_column]])
      ),
      Count = if (is.na(count_column)) {
        NA_real_
      } else {
        suppressWarnings(
          as.numeric(.data[[count_column]])
        )
      }
    ) |>
    dplyr::filter(
      !is.na(ModuleInput),
      nzchar(ModuleInput),
      !is.na(Description),
      nzchar(Description),
      is.finite(AdjustedPValue),
      AdjustedPValue > 0,
      AdjustedPValue <= 1
    )
  
  module_lookup_long <- dplyr::bind_rows(
    module_lookup |>
      dplyr::transmute(
        ModuleInput = as.character(Module),
        Module = as.character(Module),
        ModuleLabel = as.character(ModuleLabel),
        ModuleColor = as.character(ModuleColor)
      ),
    module_lookup |>
      dplyr::transmute(
        ModuleInput = as.character(ModuleLabel),
        Module = as.character(Module),
        ModuleLabel = as.character(ModuleLabel),
        ModuleColor = as.character(ModuleColor)
      ),
    module_lookup |>
      dplyr::transmute(
        ModuleInput = as.character(ModuleColor),
        Module = as.character(Module),
        ModuleLabel = as.character(ModuleLabel),
        ModuleColor = as.character(ModuleColor)
      )
  ) |>
    dplyr::filter(
      !is.na(ModuleInput),
      nzchar(ModuleInput)
    ) |>
    dplyr::distinct(
      ModuleInput,
      .keep_all = TRUE
    )
  
  standardized_data |>
    dplyr::left_join(
      module_lookup_long,
      by = "ModuleInput"
    ) |>
    dplyr::mutate(
      Module = dplyr::coalesce(
        Module,
        ModuleInput
      ),
      ModuleColor = dplyr::coalesce(
        ModuleColor,
        stringr::str_remove(
          ModuleInput,
          "^ME"
        )
      ),
      ModuleNumber = stringr::str_remove(
        as.character(Module),
        "^ME"
      ),
      ModuleFacet = paste0(
        ModuleColor,
        " (",
        ModuleNumber,
        ")"
      ),
      Ontology = ontology_name,
      MinusLog10AdjustedP = -log10(
        pmax(
          AdjustedPValue,
          .Machine$double.xmin
        )
      )
    )
}

t2_make_faceted_enrichment_plot <- function(
    standardized_data,
    plot_title,
    y_axis_title,
    output_pdf,
    output_png,
    output_table,
    top_terms_per_module = 5
) {
  
  top_data <- standardized_data |>
    dplyr::group_by(
      ModuleFacet
    ) |>
    dplyr::arrange(
      AdjustedPValue,
      dplyr::desc(Count),
      .by_group = TRUE
    ) |>
    dplyr::slice_head(
      n = top_terms_per_module
    ) |>
    dplyr::ungroup()
  
  if (nrow(top_data) == 0) {
    warning(
      paste0(
        "No enrichment terms available for ",
        plot_title
      )
    )
    
    return(NULL)
  }
  
  module_order <- top_data |>
    dplyr::group_by(
      ModuleFacet
    ) |>
    dplyr::summarise(
      BestAdjustedPValue = min(
        AdjustedPValue,
        na.rm = TRUE
      ),
      .groups = "drop"
    ) |>
    dplyr::arrange(
      BestAdjustedPValue
    ) |>
    dplyr::pull(
      ModuleFacet
    )
  
  top_data$ModuleFacet <- factor(
    top_data$ModuleFacet,
    levels = module_order
  )
  
  top_data <- top_data |>
    dplyr::group_by(
      ModuleFacet
    ) |>
    dplyr::mutate(
      DescriptionPlot = factor(
        Description,
        levels = unique(
          Description[
            order(MinusLog10AdjustedP)
          ]
        )
      )
    ) |>
    dplyr::ungroup()
  
  module_color_table <- top_data |>
    dplyr::select(
      ModuleFacet,
      ModuleColor
    ) |>
    dplyr::distinct()
  
  module_fill_values <- stats::setNames(
    module_color_table$ModuleColor,
    as.character(module_color_table$ModuleFacet)
  )
  
  enrichment_plot <- ggplot2::ggplot(
    top_data,
    ggplot2::aes(
      x = DescriptionPlot,
      y = MinusLog10AdjustedP,
      fill = ModuleFacet
    )
  ) +
    ggplot2::geom_col(
      width = 0.88
    ) +
    ggplot2::coord_flip() +
    ggplot2::facet_wrap(
      ~ ModuleFacet,
      scales = "free_y",
      ncol = 1
    ) +
    ggplot2::scale_fill_manual(
      values = module_fill_values
    ) +
    ggplot2::labs(
      title = plot_title,
      x = y_axis_title,
      y = expression(
        -log[10]("adjusted p-value")
      )
    ) +
    ggplot2::theme_classic(
      base_size = 11
    ) +
    ggplot2::theme(
      strip.background = ggplot2::element_rect(
        fill = "white",
        color = "black",
        linewidth = 0.7
      ),
      strip.text = ggplot2::element_text(
        face = "bold"
      ),
      legend.position = "none",
      axis.text.y = ggplot2::element_text(
        size = 9
      ),
      plot.title = ggplot2::element_text(
        hjust = 0.5,
        face = "bold"
      )
    )
  
  figure_height <- max(
    6,
    dplyr::n_distinct(top_data$ModuleFacet) * 2.25
  )
  
  readr::write_csv(
    top_data |>
      dplyr::mutate(
        ModuleFacet = as.character(ModuleFacet),
        DescriptionPlot = as.character(DescriptionPlot)
      ),
    output_table
  )
  
  ggplot2::ggsave(
    filename = output_pdf,
    plot = enrichment_plot,
    width = 10,
    height = figure_height,
    limitsize = FALSE
  )
  
  ggplot2::ggsave(
    filename = output_png,
    plot = enrichment_plot,
    width = 10,
    height = figure_height,
    dpi = 300,
    limitsize = FALSE
  )
  
  enrichment_plot
}

###############################################################################
# T2.D. LOCATE WGCNA OBJECT AND ENRICHMENT TABLES
###############################################################################

t2_wgcna_object_file <- t2_first_existing_file(
  c(
    file.path(
      trial2_dir,
      "05_WGCNA_sex_axis_ALLGENES",
      "08_objects",
      "T2_04_WGCNA_ALLGENES_SINGLEBLOCK_complete_object.rds"
    ),
    t2_recursive_find(
      trial2_dir,
      "T2_04.*WGCNA.*complete.*object.*\\.rds$"
    )
  )
)

t2_go_file <- t2_first_existing_file(
  c(
    t2_recursive_find(
      trial2_dir,
      "ALL_candidate_modules_GO_BP_enrichment.*\\.csv$"
    ),
    t2_recursive_find(
      trial2_dir,
      "GO.*enrichment.*\\.csv$"
    )
  )
)

t2_kegg_file <- t2_first_existing_file(
  c(
    t2_recursive_find(
      trial2_dir,
      "ALL_candidate_modules_KEGG_enrichment.*\\.csv$"
    ),
    t2_recursive_find(
      trial2_dir,
      "KEGG.*enrichment.*\\.csv$"
    )
  )
)

if (is.na(t2_wgcna_object_file)) {
  stop("Trial 2 WGCNA object was not found.")
}

if (is.na(t2_go_file)) {
  stop("Trial 2 GO enrichment CSV was not found.")
}

if (is.na(t2_kegg_file)) {
  stop("Trial 2 KEGG enrichment CSV was not found.")
}

t2_wgcna_object <- readRDS(
  t2_wgcna_object_file
)

t2_module_assignments <- as.data.frame(
  t2_wgcna_object$module_assignments,
  check.names = FALSE
)

t2_module_lookup <- t2_module_assignments |>
  dplyr::select(
    Module,
    ModuleLabel,
    ModuleColor
  ) |>
  dplyr::distinct() |>
  dplyr::filter(
    !is.na(Module),
    !is.na(ModuleColor)
  )

t2_go_raw <- readr::read_csv(
  t2_go_file,
  show_col_types = FALSE
)

t2_kegg_raw <- readr::read_csv(
  t2_kegg_file,
  show_col_types = FALSE
)

###############################################################################
# T2.E. STANDARDIZE AND SAVE FULL ENRICHMENT TABLES
###############################################################################

t2_go_standardized <- t2_standardize_enrichment_table(
  enrichment_data = t2_go_raw,
  ontology_name = "GO",
  module_lookup = t2_module_lookup
)

t2_kegg_standardized <- t2_standardize_enrichment_table(
  enrichment_data = t2_kegg_raw,
  ontology_name = "KEGG",
  module_lookup = t2_module_lookup
)

readr::write_csv(
  t2_go_standardized,
  file.path(
    t2_enrichment_table_dir,
    "T2_GO_enrichment_standardized.csv"
  )
)

readr::write_csv(
  t2_kegg_standardized,
  file.path(
    t2_enrichment_table_dir,
    "T2_KEGG_enrichment_standardized.csv"
  )
)

###############################################################################
# T2.F. CREATE GO AND KEGG FIGURES
###############################################################################

t2_go_plot <- t2_make_faceted_enrichment_plot(
  standardized_data = t2_go_standardized,
  plot_title = "Top enriched GO terms by WGCNA module",
  y_axis_title = "GO term",
  output_pdf = file.path(
    t2_enrichment_figure_dir,
    "T2_module_GO_enrichment_faceted_barplot.pdf"
  ),
  output_png = file.path(
    t2_enrichment_figure_dir,
    "T2_module_GO_enrichment_faceted_barplot.png"
  ),
  output_table = file.path(
    t2_enrichment_table_dir,
    "T2_GO_top5_terms_per_module.csv"
  ),
  top_terms_per_module = 5
)

t2_kegg_plot <- t2_make_faceted_enrichment_plot(
  standardized_data = t2_kegg_standardized,
  plot_title = "Top enriched KEGG pathways by WGCNA module",
  y_axis_title = "KEGG pathway",
  output_pdf = file.path(
    t2_enrichment_figure_dir,
    "T2_module_KEGG_enrichment_faceted_barplot.pdf"
  ),
  output_png = file.path(
    t2_enrichment_figure_dir,
    "T2_module_KEGG_enrichment_faceted_barplot.png"
  ),
  output_table = file.path(
    t2_enrichment_table_dir,
    "T2_KEGG_top5_terms_per_module.csv"
  ),
  top_terms_per_module = 5
)

cat("\n")
cat("============================================================\n")
cat("TRIAL 2 GO/KEGG FACETED BARPLOTS COMPLETED\n")
cat("============================================================\n")
cat("GO source:\n", t2_go_file, "\n\n")
cat("KEGG source:\n", t2_kegg_file, "\n\n")
cat("Figures:\n", t2_enrichment_figure_dir, "\n")
cat("============================================================\n")

