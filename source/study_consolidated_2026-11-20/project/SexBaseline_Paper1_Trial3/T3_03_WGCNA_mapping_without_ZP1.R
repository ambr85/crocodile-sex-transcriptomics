###############################################################################
# SexBaseline Paper 1
# TRIAL 3
#
# Script:
# T3_03_WGCNA_mapping_without_ZP1.R
#
# COMPLETE WORKFLOW
# -----------------
# 1. Map ZP1-excluded sPLS-DA genes to the official Trial 2 WGCNA network.
# 2. Summarize represented modules.
# 3. Correlate module eigengenes with the ZP1-excluded components and Sex.
# 4. Generate module representation and correlation figures.
# 5. Recover all genes from represented non-grey modules.
# 6. Map gene symbols to human ENTREZ IDs using org.Hs.eg.db as proxy.
# 7. Perform GO Biological Process enrichment by module.
# 8. Perform KEGG enrichment by module.
# 9. Generate faceted GO and KEGG barplots with WGCNA module colors.
# 10. Perform biological keyword screening.
# 11. Generate an integrated functional summary.
# 12. Compare Trial 2 and Trial 3 functional enrichment.
#
# IMPORTANT
# ---------
# - The official WGCNA network is not rebuilt.
# - Trial 3 is a sensitivity analysis in which ZP1 was excluded before
#   sPLS-DA tuning and feature selection.
# - Human annotation is used as an exploratory functional proxy.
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
  "dplyr",
  "tidyr",
  "readr",
  "stringr",
  "ggplot2",
  "pheatmap",
  "clusterProfiler",
  "org.Hs.eg.db",
  "AnnotationDbi"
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

t3_02_dir <- file.path(
  trial3_dir,
  "02_sPLSDA_without_ZP1"
)

output_dir <- file.path(
  trial3_dir,
  "03_WGCNA_mapping_without_ZP1"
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

functional_dir <- file.path(
  output_dir,
  "04_functional_mapping"
)

functional_mapping_dir <- file.path(
  functional_dir,
  "01_gene_mapping"
)

functional_go_dir <- file.path(
  functional_dir,
  "02_GO_enrichment"
)

functional_kegg_dir <- file.path(
  functional_dir,
  "03_KEGG_enrichment"
)

functional_keyword_dir <- file.path(
  functional_dir,
  "04_keyword_screen"
)

functional_summary_dir <- file.path(
  functional_dir,
  "05_integrated_summary"
)

functional_plot_dir <- file.path(
  functional_dir,
  "06_plots"
)

functional_object_dir <- file.path(
  functional_dir,
  "07_objects"
)

comparison_dir <- file.path(
  trial3_dir,
  "08_comparison_T2_vs_T3"
)

functional_comparison_dir <- file.path(
  comparison_dir,
  "WGCNA_functional_enrichment"
)

logs_dir <- file.path(
  trial3_dir,
  "11_logs_and_session_info"
)

for (directory_path in c(
  output_dir,
  tables_dir,
  figures_dir,
  objects_dir,
  functional_dir,
  functional_mapping_dir,
  functional_go_dir,
  functional_kegg_dir,
  functional_keyword_dir,
  functional_summary_dir,
  functional_plot_dir,
  functional_object_dir,
  comparison_dir,
  functional_comparison_dir,
  logs_dir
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

functional_pvalue_cutoff <- 0.05
functional_qvalue_cutoff <- 0.20
functional_min_gene_set_size <- 5
functional_max_gene_set_size <- 500
functional_top_terms_per_module <- 5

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

clean_gene_symbol <- function(x) {
  
  x <- clean_character(x)
  
  x <- stringr::str_replace(
    x,
    "\\.[0-9]+$",
    ""
  )
  
  x
}

extract_candidate_module_values <- function(candidate_object) {
  
  if (is.null(candidate_object)) {
    return(character(0))
  }
  
  if (
    is.atomic(candidate_object) &&
    is.null(dim(candidate_object))
  ) {
    
    output_values <- clean_character(candidate_object)
    
    return(
      unique(
        output_values[
          !is.na(output_values)
        ]
      )
    )
  }
  
  candidate_data <- as.data.frame(
    candidate_object,
    check.names = FALSE
  )
  
  preferred_columns <- c(
    "Module",
    "ModuleLabel",
    "ModuleColor",
    "module",
    "module_label",
    "module_color"
  )
  
  matched_columns <- preferred_columns[
    preferred_columns %in% colnames(candidate_data)
  ]
  
  if (length(matched_columns) == 0) {
    
    if (ncol(candidate_data) == 1) {
      matched_columns <- colnames(candidate_data)[1]
    } else {
      return(character(0))
    }
  }
  
  output_values <- unique(
    unlist(
      candidate_data[, matched_columns, drop = FALSE],
      use.names = FALSE
    )
  )
  
  output_values <- clean_character(output_values)
  
  unique(
    output_values[
      !is.na(output_values)
    ]
  )
}

safe_cor_test <- function(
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
        PValue = NA_real_,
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
    PValue = test_result$p.value,
    N = length(x_valid)
  )
}

map_symbols_to_entrez <- function(symbols) {
  
  symbols <- unique(
    clean_gene_symbol(symbols)
  )
  
  symbols <- symbols[
    !is.na(symbols) &
      nzchar(symbols)
  ]
  
  if (length(symbols) == 0) {
    return(
      data.frame(
        SYMBOL = character(0),
        ENTREZID = character(0),
        stringsAsFactors = FALSE
      )
    )
  }
  
  mapping <- suppressMessages(
    AnnotationDbi::select(
      org.Hs.eg.db::org.Hs.eg.db,
      keys = symbols,
      keytype = "SYMBOL",
      columns = c(
        "SYMBOL",
        "ENTREZID"
      )
    )
  )
  
  mapping <- as.data.frame(
    mapping,
    check.names = FALSE
  )
  
  mapping |>
    dplyr::filter(
      !is.na(SYMBOL),
      !is.na(ENTREZID),
      nzchar(SYMBOL),
      nzchar(ENTREZID)
    ) |>
    dplyr::distinct(
      SYMBOL,
      ENTREZID
    )
}

make_module_display <- function(
    module,
    module_label,
    module_color
) {
  
  module_number <- dplyr::coalesce(
    clean_character(module_label),
    stringr::str_remove(
      clean_character(module),
      "^ME"
    )
  )
  
  paste0(
    clean_character(module_color),
    " (",
    module_number,
    ")"
  )
}

run_module_go <- function(
    module_entrez,
    universe_entrez,
    module,
    module_label,
    module_color
) {
  
  module_entrez <- unique(
    clean_character(module_entrez)
  )
  
  module_entrez <- module_entrez[
    !is.na(module_entrez)
  ]
  
  if (length(module_entrez) < functional_min_gene_set_size) {
    return(NULL)
  }
  
  enrichment_object <- tryCatch(
    clusterProfiler::enrichGO(
      gene = module_entrez,
      universe = universe_entrez,
      OrgDb = org.Hs.eg.db::org.Hs.eg.db,
      keyType = "ENTREZID",
      ont = "BP",
      pAdjustMethod = "BH",
      pvalueCutoff = functional_pvalue_cutoff,
      qvalueCutoff = functional_qvalue_cutoff,
      minGSSize = functional_min_gene_set_size,
      maxGSSize = functional_max_gene_set_size,
      readable = TRUE
    ),
    error = function(e) {
      
      warning(
        paste0(
          "GO enrichment failed for ",
          module,
          ": ",
          conditionMessage(e)
        )
      )
      
      NULL
    }
  )
  
  if (is.null(enrichment_object)) {
    return(NULL)
  }
  
  enrichment_table <- as.data.frame(
    enrichment_object,
    check.names = FALSE
  )
  
  if (nrow(enrichment_table) == 0) {
    return(NULL)
  }
  
  enrichment_table |>
    dplyr::mutate(
      Module = module,
      ModuleLabel = module_label,
      ModuleColor = module_color,
      ModuleDisplay = make_module_display(
        module = module,
        module_label = module_label,
        module_color = module_color
      ),
      Ontology = "GO_BP",
      ModuleMappedEntrez = length(module_entrez),
      UniverseMappedEntrez = length(universe_entrez)
    ) |>
    dplyr::relocate(
      Module,
      ModuleLabel,
      ModuleColor,
      ModuleDisplay,
      Ontology
    )
}

run_module_kegg <- function(
    module_entrez,
    universe_entrez,
    module,
    module_label,
    module_color
) {
  
  module_entrez <- unique(
    clean_character(module_entrez)
  )
  
  module_entrez <- module_entrez[
    !is.na(module_entrez)
  ]
  
  if (length(module_entrez) < functional_min_gene_set_size) {
    return(NULL)
  }
  
  enrichment_object <- tryCatch(
    clusterProfiler::enrichKEGG(
      gene = module_entrez,
      universe = universe_entrez,
      organism = "hsa",
      keyType = "ncbi-geneid",
      pAdjustMethod = "BH",
      pvalueCutoff = functional_pvalue_cutoff,
      qvalueCutoff = functional_qvalue_cutoff,
      minGSSize = functional_min_gene_set_size,
      maxGSSize = functional_max_gene_set_size,
      use_internal_data = FALSE
    ),
    error = function(e) {
      
      warning(
        paste0(
          "KEGG enrichment failed for ",
          module,
          ": ",
          conditionMessage(e)
        )
      )
      
      NULL
    }
  )
  
  if (is.null(enrichment_object)) {
    return(NULL)
  }
  
  enrichment_table <- as.data.frame(
    enrichment_object,
    check.names = FALSE
  )
  
  if (nrow(enrichment_table) == 0) {
    return(NULL)
  }
  
  enrichment_table |>
    dplyr::mutate(
      Module = module,
      ModuleLabel = module_label,
      ModuleColor = module_color,
      ModuleDisplay = make_module_display(
        module = module,
        module_label = module_label,
        module_color = module_color
      ),
      Ontology = "KEGG",
      ModuleMappedEntrez = length(module_entrez),
      UniverseMappedEntrez = length(universe_entrez)
    ) |>
    dplyr::relocate(
      Module,
      ModuleLabel,
      ModuleColor,
      ModuleDisplay,
      Ontology
    )
}

make_faceted_enrichment_barplot <- function(
    enrichment_data,
    plot_title,
    term_axis_title,
    output_pdf,
    output_png,
    output_table,
    top_n = 5
) {
  
  enrichment_data <- as.data.frame(
    enrichment_data,
    check.names = FALSE
  )
  
  if (nrow(enrichment_data) == 0) {
    warning(
      paste0(
        "No enrichment data available for: ",
        plot_title
      )
    )
    
    return(NULL)
  }
  
  plot_data <- enrichment_data |>
    dplyr::mutate(
      AdjustedPValue = safe_numeric(p.adjust),
      CountNumeric = if (
        "Count" %in% colnames(enrichment_data)
      ) {
        safe_numeric(Count)
      } else {
        NA_real_
      }
    ) |>
    dplyr::filter(
      !is.na(ModuleDisplay),
      !is.na(ModuleColor),
      !is.na(Description),
      is.finite(AdjustedPValue),
      AdjustedPValue > 0,
      AdjustedPValue <= 1
    ) |>
    dplyr::group_by(
      ModuleDisplay
    ) |>
    dplyr::arrange(
      AdjustedPValue,
      dplyr::desc(CountNumeric),
      .by_group = TRUE
    ) |>
    dplyr::slice_head(
      n = top_n
    ) |>
    dplyr::ungroup() |>
    dplyr::mutate(
      MinusLog10AdjustedP = -log10(
        pmax(
          AdjustedPValue,
          .Machine$double.xmin
        )
      )
    )
  
  if (nrow(plot_data) == 0) {
    return(NULL)
  }
  
  module_order <- plot_data |>
    dplyr::group_by(
      ModuleDisplay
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
      ModuleDisplay
    )
  
  plot_data$ModuleDisplay <- factor(
    plot_data$ModuleDisplay,
    levels = module_order
  )
  
  plot_data <- plot_data |>
    dplyr::group_by(
      ModuleDisplay
    ) |>
    dplyr::arrange(
      MinusLog10AdjustedP,
      .by_group = TRUE
    ) |>
    dplyr::mutate(
      DescriptionPlot = factor(
        Description,
        levels = unique(Description)
      )
    ) |>
    dplyr::ungroup()
  
  module_color_table <- plot_data |>
    dplyr::select(
      ModuleDisplay,
      ModuleColor
    ) |>
    dplyr::distinct()
  
  module_fill_values <- stats::setNames(
    module_color_table$ModuleColor,
    as.character(module_color_table$ModuleDisplay)
  )
  
  enrichment_plot <- ggplot2::ggplot(
    plot_data,
    ggplot2::aes(
      x = DescriptionPlot,
      y = MinusLog10AdjustedP,
      fill = ModuleDisplay
    )
  ) +
    ggplot2::geom_col(
      width = 0.88
    ) +
    ggplot2::coord_flip() +
    ggplot2::facet_wrap(
      ~ ModuleDisplay,
      scales = "free_y",
      ncol = 1
    ) +
    ggplot2::scale_fill_manual(
      values = module_fill_values
    ) +
    ggplot2::labs(
      title = plot_title,
      x = term_axis_title,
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
        size = 8.5
      ),
      plot.title = ggplot2::element_text(
        hjust = 0.5,
        face = "bold"
      )
    )
  
  figure_height <- max(
    6,
    dplyr::n_distinct(plot_data$ModuleDisplay) * 2.1
  )
  
  readr::write_csv(
    plot_data |>
      dplyr::mutate(
        ModuleDisplay = as.character(ModuleDisplay),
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
  
  list(
    plot = enrichment_plot,
    plot_data = plot_data
  )
}

standardize_trial2_enrichment <- function(
    enrichment_data,
    ontology_name
) {
  
  enrichment_data <- as.data.frame(
    enrichment_data,
    check.names = FALSE
  )
  
  description_column <- c(
    "Description",
    "description",
    "Term",
    "term",
    "Pathway",
    "pathway"
  )
  
  description_column <- description_column[
    description_column %in% colnames(enrichment_data)
  ]
  
  adjusted_p_column <- c(
    "p.adjust",
    "AdjustedPValue",
    "adjusted_p_value",
    "padj",
    "FDR",
    "qvalue"
  )
  
  adjusted_p_column <- adjusted_p_column[
    adjusted_p_column %in% colnames(enrichment_data)
  ]
  
  module_column <- c(
    "Module",
    "module",
    "ModuleID",
    "module_id"
  )
  
  module_column <- module_column[
    module_column %in% colnames(enrichment_data)
  ]
  
  module_color_column <- c(
    "ModuleColor",
    "module_color",
    "Color",
    "color"
  )
  
  module_color_column <- module_color_column[
    module_color_column %in% colnames(enrichment_data)
  ]
  
  if (length(description_column) == 0) {
    stop(
      "Trial 2 enrichment table has no Description column."
    )
  }
  
  if (length(adjusted_p_column) == 0) {
    stop(
      "Trial 2 enrichment table has no adjusted p-value column."
    )
  }
  
  enrichment_data |>
    dplyr::transmute(
      Ontology = ontology_name,
      Module = if (length(module_column) == 0) {
        NA_character_
      } else {
        clean_character(.data[[module_column[1]]])
      },
      ModuleColor = if (length(module_color_column) == 0) {
        NA_character_
      } else {
        clean_character(.data[[module_color_column[1]]])
      },
      Description = clean_character(
        .data[[description_column[1]]]
      ),
      AdjustedPValue = safe_numeric(
        .data[[adjusted_p_column[1]]]
      )
    ) |>
    dplyr::filter(
      !is.na(Description),
      nzchar(Description),
      is.finite(AdjustedPValue)
    )
}

###############################################################################
# 5. LOCATE AND LOAD INPUT OBJECTS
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

t3_02_candidate_files <- c(
  file.path(
    t3_02_dir,
    "03_objects",
    "T3_02_sPLSDA_without_ZP1_complete_object.rds"
  ),
  recursive_find(
    root_directory = t3_02_dir,
    filename_pattern = "T3_02.*complete.*object.*\\.rds$"
  )
)

t3_02_object_file <- first_existing_file(
  t3_02_candidate_files
)

if (is.na(wgcna_object_file)) {
  stop(
    "Official Trial 2 WGCNA object was not found."
  )
}

if (is.na(t3_02_object_file)) {
  stop(
    "T3_02 complete sPLS-DA object was not found."
  )
}

wgcna_object <- readRDS(
  wgcna_object_file
)

t3_02_object <- readRDS(
  t3_02_object_file
)

###############################################################################
# 6. VERIFY REQUIRED FIELDS
###############################################################################

required_wgcna_fields <- c(
  "module_assignments",
  "module_eigengenes",
  "metadata_scores"
)

missing_wgcna_fields <- required_wgcna_fields[
  !required_wgcna_fields %in% names(wgcna_object)
]

if (length(missing_wgcna_fields) > 0) {
  stop(
    paste0(
      "WGCNA object is missing: ",
      paste(missing_wgcna_fields, collapse = ", ")
    )
  )
}

required_t3_fields <- c(
  "selected_gene_union",
  "selected_gene_loadings",
  "score_table"
)

missing_t3_fields <- required_t3_fields[
  !required_t3_fields %in% names(t3_02_object)
]

if (length(missing_t3_fields) > 0) {
  stop(
    paste0(
      "T3_02 object is missing: ",
      paste(missing_t3_fields, collapse = ", ")
    )
  )
}

###############################################################################
# 7. LOAD AND STANDARDIZE MODULE ASSIGNMENTS
###############################################################################

module_assignments <- as.data.frame(
  wgcna_object$module_assignments,
  check.names = FALSE
)

required_assignment_columns <- c(
  "Gene",
  "ModuleLabel",
  "ModuleColor",
  "Module"
)

missing_assignment_columns <- required_assignment_columns[
  !required_assignment_columns %in% colnames(module_assignments)
]

if (length(missing_assignment_columns) > 0) {
  stop(
    paste0(
      "module_assignments is missing: ",
      paste(missing_assignment_columns, collapse = ", ")
    )
  )
}

module_assignments <- module_assignments |>
  dplyr::transmute(
    Gene = clean_gene_symbol(Gene),
    ModuleLabel = clean_character(ModuleLabel),
    ModuleColor = clean_character(ModuleColor),
    Module = clean_character(Module)
  ) |>
  dplyr::filter(
    !is.na(Gene),
    nzchar(Gene)
  ) |>
  dplyr::distinct(
    Gene,
    .keep_all = TRUE
  )

###############################################################################
# 8. IDENTIFY OFFICIAL CANDIDATE MODULES
###############################################################################

candidate_module_values <- extract_candidate_module_values(
  wgcna_object$candidate_modules
)

candidate_module_rows <- (
  module_assignments$Module %in% candidate_module_values |
    module_assignments$ModuleLabel %in% candidate_module_values |
    module_assignments$ModuleColor %in% candidate_module_values
)

official_candidate_modules <- unique(
  module_assignments$Module[
    candidate_module_rows
  ]
)

if (length(official_candidate_modules) == 0) {
  warning(
    paste0(
      "Candidate modules could not be extracted. ",
      "Mapping will continue without candidate status."
    )
  )
}

###############################################################################
# 9. MAP T3 SELECTED GENES TO OFFICIAL WGCNA
###############################################################################

trial3_selected_genes <- unique(
  clean_gene_symbol(
    t3_02_object$selected_gene_union
  )
)

trial3_selected_genes <- trial3_selected_genes[
  !is.na(trial3_selected_genes)
]

trial3_loadings <- as.data.frame(
  t3_02_object$selected_gene_loadings,
  check.names = FALSE
) |>
  dplyr::mutate(
    Gene = clean_gene_symbol(Gene)
  )

trial3_gene_mapping <- data.frame(
  Gene = trial3_selected_genes,
  stringsAsFactors = FALSE
) |>
  dplyr::left_join(
    module_assignments,
    by = "Gene"
  ) |>
  dplyr::mutate(
    MappedToWGCNA = !is.na(Module),
    IsGrey = (
      stringr::str_to_lower(ModuleColor) == "grey" |
        stringr::str_to_lower(Module) == "megrey"
    ),
    InOfficialCandidateModule = Module %in% official_candidate_modules
  ) |>
  dplyr::left_join(
    trial3_loadings |>
      dplyr::select(
        Gene,
        Component,
        Loading,
        AbsoluteLoading,
        Direction
      ),
    by = "Gene"
  ) |>
  dplyr::arrange(
    Component,
    dplyr::desc(AbsoluteLoading)
  )

readr::write_csv(
  trial3_gene_mapping,
  file.path(
    tables_dir,
    "T3_03_selected_genes_WGCNA_mapping.csv"
  )
)

###############################################################################
# 10. MODULE REPRESENTATION SUMMARY
###############################################################################

module_representation <- trial3_gene_mapping |>
  dplyr::filter(
    MappedToWGCNA
  ) |>
  dplyr::group_by(
    Module,
    ModuleLabel,
    ModuleColor
  ) |>
  dplyr::summarise(
    SelectedGenes = dplyr::n_distinct(Gene),
    Component1Genes = dplyr::n_distinct(
      Gene[Component == 1]
    ),
    Component2Genes = dplyr::n_distinct(
      Gene[Component == 2]
    ),
    MeanAbsoluteLoading = mean(
      AbsoluteLoading,
      na.rm = TRUE
    ),
    MaximumAbsoluteLoading = max(
      AbsoluteLoading,
      na.rm = TRUE
    ),
    InOfficialCandidateModule = any(
      InOfficialCandidateModule,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) |>
  dplyr::arrange(
    dplyr::desc(SelectedGenes),
    dplyr::desc(MeanAbsoluteLoading)
  )

readr::write_csv(
  module_representation,
  file.path(
    tables_dir,
    "T3_03_module_representation_without_ZP1.csv"
  )
)

###############################################################################
# 11. UNIQUE-GENE MAPPING DIAGNOSTICS
###############################################################################

gene_level_mapping <- trial3_gene_mapping |>
  dplyr::group_by(Gene) |>
  dplyr::summarise(
    MappedToWGCNA = any(
      MappedToWGCNA,
      na.rm = TRUE
    ),
    IsGrey = any(
      IsGrey,
      na.rm = TRUE
    ),
    InOfficialCandidateModule = any(
      InOfficialCandidateModule,
      na.rm = TRUE
    ),
    Module = {
      valid_values <- Module[
        !is.na(Module) &
          nzchar(Module)
      ]
      
      if (length(valid_values) == 0) {
        NA_character_
      } else {
        valid_values[1]
      }
    },
    ModuleLabel = {
      valid_values <- ModuleLabel[
        !is.na(ModuleLabel) &
          nzchar(ModuleLabel)
      ]
      
      if (length(valid_values) == 0) {
        NA_character_
      } else {
        valid_values[1]
      }
    },
    ModuleColor = {
      valid_values <- ModuleColor[
        !is.na(ModuleColor) &
          nzchar(ModuleColor)
      ]
      
      if (length(valid_values) == 0) {
        NA_character_
      } else {
        valid_values[1]
      }
    },
    .groups = "drop"
  )

mapped_unique_genes <- dplyr::n_distinct(
  gene_level_mapping$Gene[
    gene_level_mapping$MappedToWGCNA
  ]
)

unmapped_unique_genes <- dplyr::n_distinct(
  gene_level_mapping$Gene[
    !gene_level_mapping$MappedToWGCNA
  ]
)

mapped_non_grey_unique_genes <- dplyr::n_distinct(
  gene_level_mapping$Gene[
    gene_level_mapping$MappedToWGCNA &
      !gene_level_mapping$IsGrey
  ]
)

mapped_grey_unique_genes <- dplyr::n_distinct(
  gene_level_mapping$Gene[
    gene_level_mapping$MappedToWGCNA &
      gene_level_mapping$IsGrey
  ]
)

candidate_module_unique_genes <- dplyr::n_distinct(
  gene_level_mapping$Gene[
    gene_level_mapping$InOfficialCandidateModule
  ]
)

represented_modules_unique <- dplyr::n_distinct(
  gene_level_mapping$Module[
    gene_level_mapping$MappedToWGCNA &
      !is.na(gene_level_mapping$Module)
  ]
)

represented_non_grey_modules_unique <- dplyr::n_distinct(
  gene_level_mapping$Module[
    gene_level_mapping$MappedToWGCNA &
      !gene_level_mapping$IsGrey &
      !is.na(gene_level_mapping$Module)
  ]
)

mapping_diagnostics <- data.frame(
  Metric = c(
    "Trial 3 selected genes",
    "Mapped to WGCNA",
    "Unmapped",
    "Mapped to non-grey modules",
    "Mapped to grey",
    "Mapped to official candidate modules",
    "Distinct represented modules",
    "Distinct represented non-grey modules"
  ),
  Value = c(
    dplyr::n_distinct(trial3_selected_genes),
    mapped_unique_genes,
    unmapped_unique_genes,
    mapped_non_grey_unique_genes,
    mapped_grey_unique_genes,
    candidate_module_unique_genes,
    represented_modules_unique,
    represented_non_grey_modules_unique
  ),
  stringsAsFactors = FALSE
)

readr::write_csv(
  gene_level_mapping,
  file.path(
    tables_dir,
    "T3_03_selected_genes_WGCNA_mapping_gene_level.csv"
  )
)

readr::write_csv(
  mapping_diagnostics,
  file.path(
    tables_dir,
    "T3_03_WGCNA_mapping_diagnostics.csv"
  )
)

###############################################################################
# 12. ALIGN MODULE EIGENGENES WITH T3 SCORES
###############################################################################

module_eigengenes <- as.data.frame(
  wgcna_object$module_eigengenes,
  check.names = FALSE
)

score_table <- as.data.frame(
  t3_02_object$score_table,
  check.names = FALSE
)

metadata_scores <- as.data.frame(
  wgcna_object$metadata_scores,
  check.names = FALSE
)

sample_column_candidates <- c(
  "Sample",
  "sample",
  "SampleID",
  "Sample_ID",
  "ID"
)

score_sample_column <- sample_column_candidates[
  sample_column_candidates %in% colnames(score_table)
]

metadata_sample_column <- sample_column_candidates[
  sample_column_candidates %in% colnames(metadata_scores)
]

if (length(score_sample_column) == 0) {
  stop(
    "Sample column not found in the T3 score table."
  )
}

if (length(metadata_sample_column) == 0) {
  
  if (
    !is.null(rownames(metadata_scores)) &&
    all(nzchar(rownames(metadata_scores)))
  ) {
    
    metadata_scores$Sample <- rownames(metadata_scores)
    metadata_sample_column <- "Sample"
    
  } else {
    
    stop(
      "Sample column not found in WGCNA metadata."
    )
  }
}

score_table$Sample <- clean_character(
  score_table[[score_sample_column[1]]]
)

metadata_scores$Sample <- clean_character(
  metadata_scores[[metadata_sample_column[1]]]
)

if (
  is.null(rownames(module_eigengenes)) ||
  !all(nzchar(rownames(module_eigengenes)))
) {
  
  if (nrow(module_eigengenes) == nrow(metadata_scores)) {
    
    rownames(module_eigengenes) <- metadata_scores$Sample
    
  } else {
    
    stop(
      "Module eigengene rows could not be linked to sample IDs."
    )
  }
}

module_eigengenes$Sample <- rownames(module_eigengenes)

analysis_table <- score_table |>
  dplyr::select(
    Sample,
    Component1,
    Component2,
    Sex,
    Site,
    Maturity
  ) |>
  dplyr::left_join(
    module_eigengenes,
    by = "Sample"
  )

module_columns <- base::intersect(
  module_representation$Module,
  colnames(analysis_table)
)

if (length(module_columns) == 0) {
  
  possible_module_columns <- colnames(analysis_table)[
    stringr::str_detect(
      colnames(analysis_table),
      "^ME"
    )
  ]
  
  represented_labels <- unique(
    module_representation$ModuleLabel
  )
  
  represented_colors <- unique(
    module_representation$ModuleColor
  )
  
  module_columns <- possible_module_columns[
    possible_module_columns %in% c(
      represented_labels,
      represented_colors,
      paste0("ME", represented_labels),
      paste0("ME", represented_colors)
    )
  ]
}

if (length(module_columns) == 0) {
  stop(
    "No represented module eigengene columns could be matched."
  )
}

###############################################################################
# 13. CORRELATE MODULE EIGENGENES WITH T3 COMPONENTS
###############################################################################

correlation_rows <- list()
row_counter <- 1

for (module_name in module_columns) {
  
  for (component_name in c(
    "Component1",
    "Component2"
  )) {
    
    correlation_result <- safe_cor_test(
      x = safe_numeric(
        analysis_table[[module_name]]
      ),
      y = safe_numeric(
        analysis_table[[component_name]]
      ),
      method = "spearman"
    )
    
    correlation_rows[[row_counter]] <- data.frame(
      Module = module_name,
      Component = component_name,
      Correlation = correlation_result["Correlation"],
      PValue = correlation_result["PValue"],
      N = correlation_result["N"],
      stringsAsFactors = FALSE
    )
    
    row_counter <- row_counter + 1
  }
}

module_component_correlations <- dplyr::bind_rows(
  correlation_rows
)

module_component_correlations$AdjustedPValue <- stats::p.adjust(
  module_component_correlations$PValue,
  method = "BH"
)

module_component_correlations <- module_component_correlations |>
  dplyr::arrange(
    Component,
    AdjustedPValue,
    dplyr::desc(abs(Correlation))
  )

readr::write_csv(
  module_component_correlations,
  file.path(
    tables_dir,
    "T3_03_module_correlations_with_ZP1_excluded_components.csv"
  )
)

###############################################################################
# 14. CORRELATE MODULE EIGENGENES WITH SEX
###############################################################################

analysis_table$SexNumeric <- dplyr::case_when(
  as.character(analysis_table$Sex) == "Female" ~ 0,
  as.character(analysis_table$Sex) == "Male" ~ 1,
  TRUE ~ NA_real_
)

sex_correlation_rows <- list()

for (module_index in seq_along(module_columns)) {
  
  module_name <- module_columns[module_index]
  
  correlation_result <- safe_cor_test(
    x = safe_numeric(
      analysis_table[[module_name]]
    ),
    y = analysis_table$SexNumeric,
    method = "spearman"
  )
  
  sex_correlation_rows[[module_index]] <- data.frame(
    Module = module_name,
    Trait = "Sex_Male",
    Correlation = correlation_result["Correlation"],
    PValue = correlation_result["PValue"],
    N = correlation_result["N"],
    stringsAsFactors = FALSE
  )
}

module_sex_correlations <- dplyr::bind_rows(
  sex_correlation_rows
)

module_sex_correlations$AdjustedPValue <- stats::p.adjust(
  module_sex_correlations$PValue,
  method = "BH"
)

module_sex_correlations <- module_sex_correlations |>
  dplyr::arrange(
    AdjustedPValue,
    dplyr::desc(abs(Correlation))
  )

readr::write_csv(
  module_sex_correlations,
  file.path(
    tables_dir,
    "T3_03_module_correlations_with_sex.csv"
  )
)

###############################################################################
# 15. BUILD MODULE CORRELATION HEATMAP TABLE
###############################################################################

heatmap_long <- dplyr::bind_rows(
  module_component_correlations |>
    dplyr::transmute(
      Module = Module,
      Trait = Component,
      Correlation = Correlation
    ),
  module_sex_correlations |>
    dplyr::transmute(
      Module = Module,
      Trait = Trait,
      Correlation = Correlation
    )
)

heatmap_matrix <- heatmap_long |>
  dplyr::select(
    Module,
    Trait,
    Correlation
  ) |>
  tidyr::pivot_wider(
    names_from = Trait,
    values_from = Correlation
  ) |>
  as.data.frame()

rownames(heatmap_matrix) <- heatmap_matrix$Module
heatmap_matrix$Module <- NULL

heatmap_matrix <- as.matrix(
  heatmap_matrix
)

###############################################################################
# 16. FIGURE 1 — MODULE REPRESENTATION
###############################################################################

module_representation_plot_data <- module_representation |>
  dplyr::filter(
    SelectedGenes > 0
  ) |>
  dplyr::mutate(
    ModuleDisplay = paste0(
      Module,
      " (",
      ModuleColor,
      ")"
    ),
    ModuleDisplay = factor(
      ModuleDisplay,
      levels = rev(ModuleDisplay)
    )
  )

plot_module_representation <- ggplot2::ggplot(
  module_representation_plot_data,
  ggplot2::aes(
    x = ModuleDisplay,
    y = SelectedGenes,
    fill = InOfficialCandidateModule
  )
) +
  ggplot2::geom_col() +
  ggplot2::coord_flip() +
  ggplot2::labs(
    title = "WGCNA modules represented by the ZP1-excluded signature",
    subtitle = "Official Trial 2 co-expression network",
    x = NULL,
    y = "Number of selected genes",
    fill = "Trial 2 candidate module"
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
    "T3_03_Figure01_module_representation_without_ZP1.pdf"
  ),
  plot = plot_module_representation,
  width = 8.5,
  height = max(
    5.5,
    0.35 * nrow(module_representation_plot_data)
  )
)

ggplot2::ggsave(
  filename = file.path(
    figures_dir,
    "T3_03_Figure01_module_representation_without_ZP1.png"
  ),
  plot = plot_module_representation,
  width = 8.5,
  height = max(
    5.5,
    0.35 * nrow(module_representation_plot_data)
  ),
  dpi = 300
)

###############################################################################
# 17. FIGURE 2 — MODULE CORRELATION HEATMAP
###############################################################################

grDevices::pdf(
  file = file.path(
    figures_dir,
    "T3_03_Figure02_module_component_correlation_heatmap.pdf"
  ),
  width = 7,
  height = max(
    6,
    0.35 * nrow(heatmap_matrix)
  )
)

pheatmap::pheatmap(
  mat = heatmap_matrix,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  display_numbers = TRUE,
  number_format = "%.2f",
  fontsize_row = 8,
  fontsize_col = 10,
  border_color = NA,
  main = paste0(
    "Official WGCNA modules versus ",
    "ZP1-excluded sPLS-DA axes"
  )
)

grDevices::dev.off()

grDevices::png(
  filename = file.path(
    figures_dir,
    "T3_03_Figure02_module_component_correlation_heatmap.png"
  ),
  width = 2400,
  height = max(
    2100,
    110 * nrow(heatmap_matrix)
  ),
  res = 300
)

pheatmap::pheatmap(
  mat = heatmap_matrix,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  display_numbers = TRUE,
  number_format = "%.2f",
  fontsize_row = 8,
  fontsize_col = 10,
  border_color = NA,
  main = paste0(
    "Official WGCNA modules versus ",
    "ZP1-excluded sPLS-DA axes"
  )
)

grDevices::dev.off()

###############################################################################
# 18. FIGURE 3 — GENE-TO-MODULE MAP
###############################################################################

gene_module_plot_data <- trial3_gene_mapping |>
  dplyr::filter(
    MappedToWGCNA,
    !is.na(Component),
    is.finite(AbsoluteLoading)
  ) |>
  dplyr::mutate(
    Gene = factor(
      Gene,
      levels = rev(
        unique(
          Gene[
            order(
              Component,
              -AbsoluteLoading
            )
          ]
        )
      )
    )
  )

plot_gene_module_map <- ggplot2::ggplot(
  gene_module_plot_data,
  ggplot2::aes(
    x = Gene,
    y = AbsoluteLoading,
    fill = ModuleColor
  )
) +
  ggplot2::geom_col() +
  ggplot2::facet_wrap(
    ~ Component,
    scales = "free_y"
  ) +
  ggplot2::coord_flip() +
  ggplot2::labs(
    title = "Module membership of ZP1-excluded sPLS-DA genes",
    x = NULL,
    y = "Absolute sPLS-DA loading",
    fill = "WGCNA module color"
  ) +
  ggplot2::theme_bw(base_size = 10) +
  ggplot2::theme(
    legend.position = "bottom",
    plot.title = ggplot2::element_text(
      face = "bold"
    )
  )

ggplot2::ggsave(
  filename = file.path(
    figures_dir,
    "T3_03_Figure03_gene_to_module_map_without_ZP1.pdf"
  ),
  plot = plot_gene_module_map,
  width = 10,
  height = max(
    8,
    0.22 * nrow(gene_module_plot_data)
  )
)

ggplot2::ggsave(
  filename = file.path(
    figures_dir,
    "T3_03_Figure03_gene_to_module_map_without_ZP1.png"
  ),
  plot = plot_gene_module_map,
  width = 10,
  height = max(
    8,
    0.22 * nrow(gene_module_plot_data)
  ),
  dpi = 300
)

###############################################################################
# 19. IDENTIFY REPRESENTED NON-GREY MODULES FOR FUNCTIONAL MAPPING
###############################################################################

represented_modules <- gene_level_mapping |>
  dplyr::filter(
    MappedToWGCNA,
    !IsGrey,
    !is.na(Module),
    !is.na(ModuleColor)
  ) |>
  dplyr::select(
    Module,
    ModuleLabel,
    ModuleColor
  ) |>
  dplyr::distinct() |>
  dplyr::arrange(
    ModuleLabel
  )

if (nrow(represented_modules) == 0) {
  stop(
    "No represented non-grey modules were available for functional mapping."
  )
}

readr::write_csv(
  represented_modules,
  file.path(
    functional_mapping_dir,
    "T3_represented_WGCNA_modules_without_ZP1.csv"
  )
)

###############################################################################
# 20. RECOVER ALL GENES FROM REPRESENTED MODULES
###############################################################################

represented_module_genes <- module_assignments |>
  dplyr::semi_join(
    represented_modules,
    by = c(
      "Module",
      "ModuleLabel",
      "ModuleColor"
    )
  ) |>
  dplyr::arrange(
    Module,
    Gene
  )

if (nrow(represented_module_genes) == 0) {
  stop(
    "No genes were recovered from represented WGCNA modules."
  )
}

readr::write_csv(
  represented_module_genes,
  file.path(
    functional_mapping_dir,
    "T3_all_genes_in_represented_modules_without_ZP1.csv"
  )
)

###############################################################################
# 21. DEFINE FUNCTIONAL UNIVERSE AND MAP SYMBOLS TO ENTREZ
###############################################################################

universe_symbols <- unique(
  module_assignments$Gene[
    !is.na(module_assignments$Gene)
  ]
)

represented_symbols <- unique(
  represented_module_genes$Gene
)

universe_mapping <- map_symbols_to_entrez(
  universe_symbols
)

represented_mapping <- map_symbols_to_entrez(
  represented_symbols
)

universe_entrez <- unique(
  universe_mapping$ENTREZID
)

if (length(universe_entrez) < 100) {
  stop(
    paste0(
      "Too few universe genes mapped to ENTREZ IDs: ",
      length(universe_entrez)
    )
  )
}

readr::write_csv(
  universe_mapping,
  file.path(
    functional_mapping_dir,
    "T3_WGCNA_universe_SYMBOL_to_ENTREZ_mapping.csv"
  )
)

readr::write_csv(
  represented_mapping,
  file.path(
    functional_mapping_dir,
    "T3_represented_module_SYMBOL_to_ENTREZ_mapping.csv"
  )
)

###############################################################################
# 22. MODULE-SPECIFIC SYMBOL–ENTREZ MAPPING
###############################################################################

module_mapping_list <- vector(
  mode = "list",
  length = nrow(represented_modules)
)

module_mapping_stats_list <- vector(
  mode = "list",
  length = nrow(represented_modules)
)

for (module_index in seq_len(nrow(represented_modules))) {
  
  current_module <- represented_modules$Module[module_index]
  current_label <- represented_modules$ModuleLabel[module_index]
  current_color <- represented_modules$ModuleColor[module_index]
  
  current_symbols <- represented_module_genes |>
    dplyr::filter(
      Module == current_module
    ) |>
    dplyr::pull(
      Gene
    ) |>
    unique()
  
  current_mapping <- map_symbols_to_entrez(
    current_symbols
  ) |>
    dplyr::mutate(
      Module = current_module,
      ModuleLabel = current_label,
      ModuleColor = current_color,
      ModuleDisplay = make_module_display(
        module = current_module,
        module_label = current_label,
        module_color = current_color
      )
    ) |>
    dplyr::relocate(
      Module,
      ModuleLabel,
      ModuleColor,
      ModuleDisplay
    )
  
  module_mapping_list[[module_index]] <- current_mapping
  
  module_mapping_stats_list[[module_index]] <- data.frame(
    Module = current_module,
    ModuleLabel = current_label,
    ModuleColor = current_color,
    ModuleDisplay = make_module_display(
      module = current_module,
      module_label = current_label,
      module_color = current_color
    ),
    NumberModuleSymbols = length(current_symbols),
    NumberMappedSymbols = dplyr::n_distinct(current_mapping$SYMBOL),
    NumberModuleEntrez = dplyr::n_distinct(current_mapping$ENTREZID),
    ModuleMappingRate = if (length(current_symbols) == 0) {
      NA_real_
    } else {
      dplyr::n_distinct(current_mapping$SYMBOL) /
        length(current_symbols)
    },
    stringsAsFactors = FALSE
  )
}

all_module_mapping <- dplyr::bind_rows(
  module_mapping_list
)

module_mapping_stats <- dplyr::bind_rows(
  module_mapping_stats_list
)

readr::write_csv(
  all_module_mapping,
  file.path(
    functional_mapping_dir,
    "T3_all_represented_modules_SYMBOL_to_ENTREZ_mapping.csv"
  )
)

readr::write_csv(
  module_mapping_stats,
  file.path(
    functional_mapping_dir,
    "T3_module_mapping_stats_without_ZP1.csv"
  )
)

mapping_summary <- data.frame(
  Metric = c(
    "WGCNA universe symbols",
    "WGCNA universe mapped symbols",
    "WGCNA universe mapped ENTREZ IDs",
    "Represented module symbols",
    "Represented module mapped symbols",
    "Represented module mapped ENTREZ IDs",
    "Universe symbol mapping rate",
    "Represented symbol mapping rate",
    "Represented non-grey modules"
  ),
  Value = c(
    length(universe_symbols),
    dplyr::n_distinct(universe_mapping$SYMBOL),
    dplyr::n_distinct(universe_mapping$ENTREZID),
    length(represented_symbols),
    dplyr::n_distinct(represented_mapping$SYMBOL),
    dplyr::n_distinct(represented_mapping$ENTREZID),
    dplyr::n_distinct(universe_mapping$SYMBOL) /
      length(universe_symbols),
    dplyr::n_distinct(represented_mapping$SYMBOL) /
      length(represented_symbols),
    nrow(represented_modules)
  ),
  stringsAsFactors = FALSE
)

readr::write_csv(
  mapping_summary,
  file.path(
    functional_mapping_dir,
    "T3_gene_mapping_summary_without_ZP1.csv"
  )
)

###############################################################################
# 23. GO BIOLOGICAL PROCESS ENRICHMENT BY MODULE
###############################################################################

go_results_list <- vector(
  mode = "list",
  length = nrow(represented_modules)
)

for (module_index in seq_len(nrow(represented_modules))) {
  
  current_module <- represented_modules$Module[module_index]
  current_label <- represented_modules$ModuleLabel[module_index]
  current_color <- represented_modules$ModuleColor[module_index]
  
  current_entrez <- all_module_mapping |>
    dplyr::filter(
      Module == current_module
    ) |>
    dplyr::pull(
      ENTREZID
    ) |>
    unique()
  
  current_result <- run_module_go(
    module_entrez = current_entrez,
    universe_entrez = universe_entrez,
    module = current_module,
    module_label = current_label,
    module_color = current_color
  )
  
  go_results_list[[module_index]] <- current_result
  
  if (!is.null(current_result)) {
    
    readr::write_csv(
      current_result,
      file.path(
        functional_go_dir,
        paste0(
          "T3_",
          current_module,
          "_",
          current_color,
          "_GO_BP_enrichment_without_ZP1.csv"
        )
      )
    )
  }
}

all_go_results <- dplyr::bind_rows(
  go_results_list
)

if (nrow(all_go_results) > 0) {
  
  all_go_results <- all_go_results |>
    dplyr::arrange(
      Module,
      p.adjust,
      pvalue
    )
  
  readr::write_csv(
    all_go_results,
    file.path(
      functional_go_dir,
      "T3_ALL_represented_modules_GO_BP_enrichment_without_ZP1.csv"
    )
  )
  
} else {
  
  warning(
    "No significant GO BP enrichment was obtained."
  )
}

###############################################################################
# 24. KEGG ENRICHMENT BY MODULE
###############################################################################

kegg_results_list <- vector(
  mode = "list",
  length = nrow(represented_modules)
)

for (module_index in seq_len(nrow(represented_modules))) {
  
  current_module <- represented_modules$Module[module_index]
  current_label <- represented_modules$ModuleLabel[module_index]
  current_color <- represented_modules$ModuleColor[module_index]
  
  current_entrez <- all_module_mapping |>
    dplyr::filter(
      Module == current_module
    ) |>
    dplyr::pull(
      ENTREZID
    ) |>
    unique()
  
  current_result <- run_module_kegg(
    module_entrez = current_entrez,
    universe_entrez = universe_entrez,
    module = current_module,
    module_label = current_label,
    module_color = current_color
  )
  
  kegg_results_list[[module_index]] <- current_result
  
  if (!is.null(current_result)) {
    
    readr::write_csv(
      current_result,
      file.path(
        functional_kegg_dir,
        paste0(
          "T3_",
          current_module,
          "_",
          current_color,
          "_KEGG_enrichment_without_ZP1.csv"
        )
      )
    )
  }
}

all_kegg_results <- dplyr::bind_rows(
  kegg_results_list
)

if (nrow(all_kegg_results) > 0) {
  
  all_kegg_results <- all_kegg_results |>
    dplyr::arrange(
      Module,
      p.adjust,
      pvalue
    )
  
  readr::write_csv(
    all_kegg_results,
    file.path(
      functional_kegg_dir,
      "T3_ALL_represented_modules_KEGG_enrichment_without_ZP1.csv"
    )
  )
  
} else {
  
  warning(
    "No significant KEGG enrichment was obtained."
  )
}

###############################################################################
# 25. FACETED GO AND KEGG FIGURES
###############################################################################

go_plot_result <- NULL
kegg_plot_result <- NULL

if (nrow(all_go_results) > 0) {
  
  go_plot_result <- make_faceted_enrichment_barplot(
    enrichment_data = all_go_results,
    plot_title = paste0(
      "Top enriched GO terms by WGCNA module ",
      "after excluding ZP1"
    ),
    term_axis_title = "GO term",
    output_pdf = file.path(
      functional_plot_dir,
      "T3_module_GO_enrichment_without_ZP1_faceted_barplot.pdf"
    ),
    output_png = file.path(
      functional_plot_dir,
      "T3_module_GO_enrichment_without_ZP1_faceted_barplot.png"
    ),
    output_table = file.path(
      functional_go_dir,
      "T3_GO_top5_terms_per_module_without_ZP1.csv"
    ),
    top_n = functional_top_terms_per_module
  )
}

if (nrow(all_kegg_results) > 0) {
  
  kegg_plot_result <- make_faceted_enrichment_barplot(
    enrichment_data = all_kegg_results,
    plot_title = paste0(
      "Top enriched KEGG pathways by WGCNA module ",
      "after excluding ZP1"
    ),
    term_axis_title = "KEGG pathway",
    output_pdf = file.path(
      functional_plot_dir,
      "T3_module_KEGG_enrichment_without_ZP1_faceted_barplot.pdf"
    ),
    output_png = file.path(
      functional_plot_dir,
      "T3_module_KEGG_enrichment_without_ZP1_faceted_barplot.png"
    ),
    output_table = file.path(
      functional_kegg_dir,
      "T3_KEGG_top5_terms_per_module_without_ZP1.csv"
    ),
    top_n = functional_top_terms_per_module
  )
}

###############################################################################
# 26. BIOLOGICAL KEYWORD SCREEN
###############################################################################

biological_keywords <- c(
  "sex",
  "sexual",
  "female",
  "male",
  "reproduction",
  "reproductive",
  "oocyte",
  "ovary",
  "ovarian",
  "egg",
  "vitell",
  "steroid",
  "estrogen",
  "androgen",
  "hormone",
  "endocrine",
  "gonad",
  "puberty",
  "development",
  "differentiation",
  "growth",
  "epithelial",
  "epiderm",
  "keratin",
  "extracellular matrix",
  "focal adhesion",
  "cytoskeleton",
  "immune",
  "inflammation",
  "oxidative",
  "metabolic",
  "lipid",
  "muscle",
  "bone",
  "osteoclast",
  "angiogenesis",
  "vascular"
)

keyword_pattern <- paste(
  biological_keywords,
  collapse = "|"
)

go_keyword_hits <- data.frame()
kegg_keyword_hits <- data.frame()

if (nrow(all_go_results) > 0) {
  
  go_keyword_hits <- all_go_results |>
    dplyr::filter(
      stringr::str_detect(
        stringr::str_to_lower(Description),
        keyword_pattern
      )
    ) |>
    dplyr::mutate(
      Source = "GO_BP"
    )
  
  readr::write_csv(
    go_keyword_hits,
    file.path(
      functional_keyword_dir,
      "T3_GO_biological_keyword_screen_without_ZP1.csv"
    )
  )
}

if (nrow(all_kegg_results) > 0) {
  
  kegg_keyword_hits <- all_kegg_results |>
    dplyr::filter(
      stringr::str_detect(
        stringr::str_to_lower(Description),
        keyword_pattern
      )
    ) |>
    dplyr::mutate(
      Source = "KEGG"
    )
  
  readr::write_csv(
    kegg_keyword_hits,
    file.path(
      functional_keyword_dir,
      "T3_KEGG_biological_keyword_screen_without_ZP1.csv"
    )
  )
}

all_keyword_hits <- dplyr::bind_rows(
  go_keyword_hits,
  kegg_keyword_hits
)

readr::write_csv(
  all_keyword_hits,
  file.path(
    functional_keyword_dir,
    "T3_ALL_biological_keyword_hits_without_ZP1.csv"
  )
)

###############################################################################
# 27. INTEGRATED MODULE FUNCTIONAL SUMMARY
###############################################################################

module_go_summary <- represented_modules |>
  dplyr::mutate(
    ModuleDisplay = make_module_display(
      module = Module,
      module_label = ModuleLabel,
      module_color = ModuleColor
    )
  )

if (nrow(all_go_results) > 0) {
  
  module_go_summary <- all_go_results |>
    dplyr::group_by(
      Module,
      ModuleLabel,
      ModuleColor,
      ModuleDisplay
    ) |>
    dplyr::summarise(
      NumberSignificantGOTerms = dplyr::n(),
      BestGOAdjustedPValue = min(
        p.adjust,
        na.rm = TRUE
      ),
      TopGOTerms = paste(
        utils::head(
          Description[
            order(p.adjust)
          ],
          5
        ),
        collapse = " | "
      ),
      .groups = "drop"
    )
  
} else {
  
  module_go_summary <- module_go_summary |>
    dplyr::mutate(
      NumberSignificantGOTerms = 0L,
      BestGOAdjustedPValue = NA_real_,
      TopGOTerms = NA_character_
    )
}

module_kegg_summary <- represented_modules |>
  dplyr::mutate(
    ModuleDisplay = make_module_display(
      module = Module,
      module_label = ModuleLabel,
      module_color = ModuleColor
    )
  )

if (nrow(all_kegg_results) > 0) {
  
  module_kegg_summary <- all_kegg_results |>
    dplyr::group_by(
      Module,
      ModuleLabel,
      ModuleColor,
      ModuleDisplay
    ) |>
    dplyr::summarise(
      NumberSignificantKEGGPathways = dplyr::n(),
      BestKEGGAdjustedPValue = min(
        p.adjust,
        na.rm = TRUE
      ),
      TopKEGGPathways = paste(
        utils::head(
          Description[
            order(p.adjust)
          ],
          5
        ),
        collapse = " | "
      ),
      .groups = "drop"
    )
  
} else {
  
  module_kegg_summary <- module_kegg_summary |>
    dplyr::mutate(
      NumberSignificantKEGGPathways = 0L,
      BestKEGGAdjustedPValue = NA_real_,
      TopKEGGPathways = NA_character_
    )
}

trial3_selected_gene_module_counts <- gene_level_mapping |>
  dplyr::filter(
    !is.na(Module)
  ) |>
  dplyr::group_by(
    Module,
    ModuleLabel,
    ModuleColor
  ) |>
  dplyr::summarise(
    NumberTrial3SelectedGenes = dplyr::n_distinct(Gene),
    .groups = "drop"
  )

if (nrow(all_keyword_hits) > 0) {
  
  keyword_module_counts <- all_keyword_hits |>
    dplyr::group_by(
      Module,
      ModuleLabel,
      ModuleColor
    ) |>
    dplyr::summarise(
      NumberKeywordMatchedTerms = dplyr::n(),
      KeywordMatchedTerms = paste(
        unique(Description),
        collapse = " | "
      ),
      .groups = "drop"
    )
  
} else {
  
  keyword_module_counts <- represented_modules |>
    dplyr::mutate(
      NumberKeywordMatchedTerms = 0L,
      KeywordMatchedTerms = NA_character_
    )
}

integrated_module_summary <- represented_modules |>
  dplyr::mutate(
    ModuleDisplay = make_module_display(
      module = Module,
      module_label = ModuleLabel,
      module_color = ModuleColor
    )
  ) |>
  dplyr::left_join(
    module_mapping_stats,
    by = c(
      "Module",
      "ModuleLabel",
      "ModuleColor",
      "ModuleDisplay"
    )
  ) |>
  dplyr::left_join(
    trial3_selected_gene_module_counts,
    by = c(
      "Module",
      "ModuleLabel",
      "ModuleColor"
    )
  ) |>
  dplyr::left_join(
    module_go_summary,
    by = c(
      "Module",
      "ModuleLabel",
      "ModuleColor",
      "ModuleDisplay"
    )
  ) |>
  dplyr::left_join(
    module_kegg_summary,
    by = c(
      "Module",
      "ModuleLabel",
      "ModuleColor",
      "ModuleDisplay"
    )
  ) |>
  dplyr::left_join(
    keyword_module_counts,
    by = c(
      "Module",
      "ModuleLabel",
      "ModuleColor"
    )
  ) |>
  dplyr::mutate(
    NumberTrial3SelectedGenes = dplyr::coalesce(
      NumberTrial3SelectedGenes,
      0L
    ),
    NumberSignificantGOTerms = dplyr::coalesce(
      NumberSignificantGOTerms,
      0L
    ),
    NumberSignificantKEGGPathways = dplyr::coalesce(
      NumberSignificantKEGGPathways,
      0L
    ),
    NumberKeywordMatchedTerms = dplyr::coalesce(
      NumberKeywordMatchedTerms,
      0L
    )
  ) |>
  dplyr::arrange(
    dplyr::desc(NumberTrial3SelectedGenes),
    BestGOAdjustedPValue,
    BestKEGGAdjustedPValue
  )

readr::write_csv(
  integrated_module_summary,
  file.path(
    functional_summary_dir,
    "T3_integrated_WGCNA_module_functional_summary_without_ZP1.csv"
  )
)

###############################################################################
# 28. TRIAL 2 VS TRIAL 3 FUNCTIONAL COMPARISON
###############################################################################

t2_go_file <- first_existing_file(
  c(
    file.path(
      trial2_dir,
      "05_WGCNA_sex_axis_ALLGENES",
      "09_functional_mapping",
      "02_GO_enrichment",
      "ALL_candidate_modules_GO_BP_enrichment.csv"
    ),
    recursive_find(
      root_directory = trial2_dir,
      filename_pattern = "ALL_candidate_modules_GO_BP_enrichment.*\\.csv$"
    )
  )
)

t2_kegg_file <- first_existing_file(
  c(
    file.path(
      trial2_dir,
      "05_WGCNA_sex_axis_ALLGENES",
      "09_functional_mapping",
      "03_KEGG_enrichment",
      "ALL_candidate_modules_KEGG_enrichment.csv"
    ),
    recursive_find(
      root_directory = trial2_dir,
      filename_pattern = "ALL_candidate_modules_KEGG_enrichment.*\\.csv$"
    )
  )
)

comparison_completed <- FALSE
functional_term_comparison <- data.frame()
functional_overlap_summary <- data.frame()
functional_jaccard_summary <- data.frame()

if (
  !is.na(t2_go_file) &&
  !is.na(t2_kegg_file)
) {
  
  t2_go_raw <- readr::read_csv(
    t2_go_file,
    show_col_types = FALSE
  )
  
  t2_kegg_raw <- readr::read_csv(
    t2_kegg_file,
    show_col_types = FALSE
  )
  
  t2_go_standardized <- standardize_trial2_enrichment(
    enrichment_data = t2_go_raw,
    ontology_name = "GO_BP"
  )
  
  t2_kegg_standardized <- standardize_trial2_enrichment(
    enrichment_data = t2_kegg_raw,
    ontology_name = "KEGG"
  )
  
  t3_go_standardized <- if (nrow(all_go_results) > 0) {
    
    all_go_results |>
      dplyr::transmute(
        Ontology = "GO_BP",
        Module = Module,
        ModuleColor = ModuleColor,
        Description = Description,
        AdjustedPValue = safe_numeric(p.adjust)
      )
    
  } else {
    
    data.frame(
      Ontology = character(0),
      Module = character(0),
      ModuleColor = character(0),
      Description = character(0),
      AdjustedPValue = numeric(0),
      stringsAsFactors = FALSE
    )
  }
  
  t3_kegg_standardized <- if (nrow(all_kegg_results) > 0) {
    
    all_kegg_results |>
      dplyr::transmute(
        Ontology = "KEGG",
        Module = Module,
        ModuleColor = ModuleColor,
        Description = Description,
        AdjustedPValue = safe_numeric(p.adjust)
      )
    
  } else {
    
    data.frame(
      Ontology = character(0),
      Module = character(0),
      ModuleColor = character(0),
      Description = character(0),
      AdjustedPValue = numeric(0),
      stringsAsFactors = FALSE
    )
  }
  
  trial2_functional_terms <- dplyr::bind_rows(
    t2_go_standardized,
    t2_kegg_standardized
  ) |>
    dplyr::group_by(
      Ontology,
      Description
    ) |>
    dplyr::summarise(
      BestAdjustedPValueTrial2 = min(
        AdjustedPValue,
        na.rm = TRUE
      ),
      Trial2Modules = paste(
        sort(
          unique(
            stats::na.omit(ModuleColor)
          )
        ),
        collapse = ";"
      ),
      .groups = "drop"
    )
  
  trial3_functional_terms <- dplyr::bind_rows(
    t3_go_standardized,
    t3_kegg_standardized
  ) |>
    dplyr::group_by(
      Ontology,
      Description
    ) |>
    dplyr::summarise(
      BestAdjustedPValueTrial3 = min(
        AdjustedPValue,
        na.rm = TRUE
      ),
      Trial3Modules = paste(
        sort(
          unique(
            stats::na.omit(ModuleColor)
          )
        ),
        collapse = ";"
      ),
      .groups = "drop"
    )
  
  functional_term_comparison <- dplyr::full_join(
    trial2_functional_terms,
    trial3_functional_terms,
    by = c(
      "Ontology",
      "Description"
    )
  ) |>
    dplyr::mutate(
      PresentTrial2 = !is.na(
        BestAdjustedPValueTrial2
      ),
      PresentTrial3 = !is.na(
        BestAdjustedPValueTrial3
      ),
      ComparisonStatus = dplyr::case_when(
        PresentTrial2 & PresentTrial3 ~ "Shared",
        PresentTrial2 ~ "Trial2_only",
        PresentTrial3 ~ "Trial3_only",
        TRUE ~ "Unclassified"
      )
    ) |>
    dplyr::arrange(
      Ontology,
      ComparisonStatus,
      Description
    )
  
  functional_overlap_summary <- functional_term_comparison |>
    dplyr::count(
      Ontology,
      ComparisonStatus,
      name = "NumberOfTerms"
    )
  
  functional_jaccard_summary <- functional_term_comparison |>
    dplyr::group_by(
      Ontology
    ) |>
    dplyr::summarise(
      Trial2Terms = sum(PresentTrial2),
      Trial3Terms = sum(PresentTrial3),
      SharedTerms = sum(
        PresentTrial2 &
          PresentTrial3
      ),
      UnionTerms = sum(
        PresentTrial2 |
          PresentTrial3
      ),
      JaccardSimilarity = if (
        UnionTerms == 0
      ) {
        NA_real_
      } else {
        SharedTerms / UnionTerms
      },
      .groups = "drop"
    )
  
  readr::write_csv(
    functional_term_comparison,
    file.path(
      functional_comparison_dir,
      "T2_vs_T3_WGCNA_functional_term_comparison.csv"
    )
  )
  
  readr::write_csv(
    functional_overlap_summary,
    file.path(
      functional_comparison_dir,
      "T2_vs_T3_WGCNA_functional_overlap_counts.csv"
    )
  )
  
  readr::write_csv(
    functional_jaccard_summary,
    file.path(
      functional_comparison_dir,
      "T2_vs_T3_WGCNA_functional_Jaccard_summary.csv"
    )
  )
  
  if (nrow(functional_overlap_summary) > 0) {
    
    maximum_count <- max(
      functional_overlap_summary$NumberOfTerms,
      na.rm = TRUE
    )
    
    overlap_plot <- ggplot2::ggplot(
      functional_overlap_summary,
      ggplot2::aes(
        x = ComparisonStatus,
        y = NumberOfTerms,
        fill = ComparisonStatus
      )
    ) +
      ggplot2::geom_col(
        width = 0.72
      ) +
      ggplot2::geom_text(
        ggplot2::aes(
          label = NumberOfTerms
        ),
        vjust = -0.35,
        size = 4
      ) +
      ggplot2::facet_wrap(
        ~ Ontology,
        scales = "free_y"
      ) +
      ggplot2::labs(
        title = paste0(
          "WGCNA functional enrichment overlap: ",
          "Trial 2 versus Trial 3"
        ),
        subtitle = "Trial 3 excludes ZP1 before sPLS-DA feature selection",
        x = NULL,
        y = "Number of enriched terms",
        fill = "Comparison"
      ) +
      ggplot2::theme_bw(
        base_size = 12
      ) +
      ggplot2::theme(
        legend.position = "bottom",
        plot.title = ggplot2::element_text(
          face = "bold"
        )
      ) +
      ggplot2::expand_limits(
        y = maximum_count * 1.10
      )
    
    ggplot2::ggsave(
      filename = file.path(
        functional_comparison_dir,
        "T2_vs_T3_WGCNA_functional_overlap.pdf"
      ),
      plot = overlap_plot,
      width = 9,
      height = 5.5
    )
    
    ggplot2::ggsave(
      filename = file.path(
        functional_comparison_dir,
        "T2_vs_T3_WGCNA_functional_overlap.png"
      ),
      plot = overlap_plot,
      width = 9,
      height = 5.5,
      dpi = 300
    )
  }
  
  comparison_completed <- TRUE
  
} else {
  
  warning(
    paste0(
      "Trial 2 GO or KEGG enrichment tables were not found. ",
      "Trial 3 functional mapping was completed, but the ",
      "T2 versus T3 functional comparison was skipped."
    )
  )
}

###############################################################################
# 29. SAVE COMPLETE OBJECT
###############################################################################

t3_03_complete_object <- list(
  script = "T3_03_WGCNA_mapping_without_ZP1.R",
  wgcna_object_file = wgcna_object_file,
  t3_02_object_file = t3_02_object_file,
  official_candidate_modules = official_candidate_modules,
  candidate_module_values = candidate_module_values,
  trial3_selected_genes = trial3_selected_genes,
  trial3_gene_mapping = trial3_gene_mapping,
  gene_level_mapping = gene_level_mapping,
  module_representation = module_representation,
  mapping_diagnostics = mapping_diagnostics,
  analysis_table = analysis_table,
  represented_module_columns = module_columns,
  module_component_correlations = module_component_correlations,
  module_sex_correlations = module_sex_correlations,
  heatmap_matrix = heatmap_matrix,
  represented_modules = represented_modules,
  represented_module_genes = represented_module_genes,
  universe_mapping = universe_mapping,
  represented_mapping = represented_mapping,
  all_module_mapping = all_module_mapping,
  module_mapping_stats = module_mapping_stats,
  mapping_summary = mapping_summary,
  all_go_results = all_go_results,
  all_kegg_results = all_kegg_results,
  all_keyword_hits = all_keyword_hits,
  integrated_module_summary = integrated_module_summary,
  comparison_completed = comparison_completed,
  functional_term_comparison = functional_term_comparison,
  functional_overlap_summary = functional_overlap_summary,
  functional_jaccard_summary = functional_jaccard_summary
)

saveRDS(
  t3_03_complete_object,
  file.path(
    objects_dir,
    "T3_03_WGCNA_mapping_without_ZP1_complete_object.rds"
  )
)

saveRDS(
  t3_03_complete_object,
  file.path(
    functional_object_dir,
    "T3_03_WGCNA_mapping_and_functional_mapping_complete_object.rds"
  )
)

###############################################################################
# 30. WRITE README
###############################################################################

readme_lines <- c(
  "T3_03 WGCNA MAPPING AND FUNCTIONAL MAPPING WITHOUT ZP1",
  "============================================================",
  "",
  paste0(
    "Unique selected genes: ",
    dplyr::n_distinct(trial3_selected_genes)
  ),
  paste0(
    "Unique genes mapped to WGCNA: ",
    mapped_unique_genes
  ),
  paste0(
    "Unique genes mapped to non-grey modules: ",
    mapped_non_grey_unique_genes
  ),
  paste0(
    "Unique genes mapped to grey: ",
    mapped_grey_unique_genes
  ),
  paste0(
    "Unique genes in official candidate modules: ",
    candidate_module_unique_genes
  ),
  paste0(
    "Represented non-grey modules: ",
    nrow(represented_modules)
  ),
  paste0(
    "Genes in represented modules: ",
    dplyr::n_distinct(represented_module_genes$Gene)
  ),
  paste0(
    "Mapped represented-module symbols: ",
    dplyr::n_distinct(represented_mapping$SYMBOL)
  ),
  paste0(
    "Mapped represented-module ENTREZ IDs: ",
    dplyr::n_distinct(represented_mapping$ENTREZID)
  ),
  paste0(
    "GO enriched terms: ",
    nrow(all_go_results)
  ),
  paste0(
    "KEGG enriched pathways: ",
    nrow(all_kegg_results)
  ),
  paste0(
    "Biological keyword hits: ",
    nrow(all_keyword_hits)
  ),
  paste0(
    "Trial 2 versus Trial 3 comparison completed: ",
    comparison_completed
  ),
  "",
  "ANNOTATION STRATEGY",
  "Gene symbols were mapped to human ENTREZ IDs using org.Hs.eg.db",
  "as an exploratory functional proxy. Crocodilian-specific genes and",
  "LOC annotations may not map.",
  "",
  "ENRICHMENT UNIVERSE",
  "All genes included in the official WGCNA network were used as the",
  "functional enrichment universe.",
  "",
  "MODULE SELECTION",
  "All non-grey modules represented by at least one ZP1-excluded",
  "sPLS-DA selected gene were included in functional mapping.",
  "",
  "IMPORTANT COUNTING NOTE",
  "MORN1 may occur in both sPLS-DA components. Diagnostic totals are",
  "therefore based on unique genes rather than component-specific rows.",
  "",
  "NEXT STEP",
  "T3_04 ssGSEA pathway-level sensitivity analysis without ZP1."
)

writeLines(
  readme_lines,
  file.path(
    output_dir,
    "README_T3_03_WGCNA_mapping_without_ZP1.txt"
  )
)

###############################################################################
# 31. UPDATE ANALYTICAL PLAN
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
        Step == "T3_03" ~ "Completed",
        TRUE ~ Status
      )
    )
  
  readr::write_csv(
    analytical_plan,
    analytical_plan_file
  )
}

###############################################################################
# 32. SESSION INFORMATION
###############################################################################

capture.output(
  sessionInfo(),
  file = file.path(
    logs_dir,
    "T3_03_WGCNA_mapping_and_functional_mapping_sessionInfo.txt"
  )
)

###############################################################################
# 33. FINAL CONSOLE SUMMARY
###############################################################################

cat("\n")
cat("============================================================\n")
cat("T3_03 WGCNA MAPPING + FUNCTIONAL MAPPING COMPLETED\n")
cat("============================================================\n")

cat("Unique selected genes:\n")
cat(
  dplyr::n_distinct(trial3_selected_genes),
  "\n\n"
)

cat("Unique genes mapped to WGCNA:\n")
cat(
  mapped_unique_genes,
  "\n\n"
)

cat("Unique genes mapped to non-grey modules:\n")
cat(
  mapped_non_grey_unique_genes,
  "\n\n"
)

cat("Unique genes mapped to grey:\n")
cat(
  mapped_grey_unique_genes,
  "\n\n"
)

cat("Represented non-grey modules:\n")
cat(
  nrow(represented_modules),
  "\n\n"
)

cat("Genes in represented modules:\n")
cat(
  dplyr::n_distinct(
    represented_module_genes$Gene
  ),
  "\n\n"
)

cat("Mapped represented-module symbols:\n")
cat(
  dplyr::n_distinct(
    represented_mapping$SYMBOL
  ),
  "\n\n"
)

cat("GO enriched terms:\n")
cat(
  nrow(all_go_results),
  "\n\n"
)

cat("KEGG enriched pathways:\n")
cat(
  nrow(all_kegg_results),
  "\n\n"
)

cat("Trial 2 versus Trial 3 comparison completed:\n")
cat(
  comparison_completed,
  "\n\n"
)

cat("GO faceted figure:\n")
cat(
  file.path(
    functional_plot_dir,
    "T3_module_GO_enrichment_without_ZP1_faceted_barplot.pdf"
  ),
  "\n\n"
)

cat("KEGG faceted figure:\n")
cat(
  file.path(
    functional_plot_dir,
    "T3_module_KEGG_enrichment_without_ZP1_faceted_barplot.pdf"
  ),
  "\n\n"
)

cat("Complete object:\n")
cat(
  file.path(
    objects_dir,
    "T3_03_WGCNA_mapping_without_ZP1_complete_object.rds"
  ),
  "\n\n"
)

cat("Next analytical step:\n")
cat(
  "T3_04 ssGSEA pathway-level sensitivity analysis without ZP1.\n"
)

cat("============================================================\n")