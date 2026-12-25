# Locate this package when run by Rscript or sourced in RStudio.
.figure_script <- tryCatch(sys.frame(1)$ofile,error=function(e)NULL)
if(is.null(.figure_script)) {
  .arg <- grep("^--file=",commandArgs(FALSE),value=TRUE)
  if(!length(.arg)) stop("Save and source this script, or run it with Rscript.")
  .figure_script <- sub("^--file=","",.arg[1])
}
final_root <- normalizePath(file.path(dirname(.figure_script),".."),mustWork=TRUE)
source(file.path(final_root,"code","figure_config.R"))
# ==============================================================================
# Figure2_global_structure_DESeq2_ZP1.R
#
# SexBaseline Paper 1
#
# FIGURE 2
# A. Global transcriptomic structure: PCA
# B. PERMANOVA effect sizes and dispersion audit
# C. DESeq2 Male versus Female volcano plot
# D. ZP1 expression by sex with Site and Maturity context
#
# Primary cohort:
#   48 wild Crocodylus moreletii individuals with known sex
#
# Accessibility:
#   - Okabe-Ito colorblind-friendly palette
#   - Sex distinguished by shape and fill where applicable
#   - Maturity distinguished by shape
#   - Significant results distinguished by symbols and labels
#   - No essential conclusion depends exclusively on color
# ==============================================================================


# ==============================================================================
# 1. CLEAN SESSION
# ==============================================================================

# Isolated script; do not erase the user workspace.
gc()

options(
  stringsAsFactors = FALSE,
  scipen = 999
)

while (grDevices::dev.cur() > 1) {
  grDevices::dev.off()
}


# ==============================================================================
# 2. REQUIRED PACKAGES
# ==============================================================================

required_packages <- c(
  "ggplot2",
  "dplyr",
  "tidyr",
  "stringr",
  "ggrepel",
  "patchwork",
  "scales"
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
    "Install the following packages before running this script: ",
    paste(
      missing_packages,
      collapse = ", "
    )
  )
}


# ==============================================================================
# 3. DIRECTORIES
# ==============================================================================

base_input_dir <- source_project

trial2_dir <- file.path(
  base_input_dir,
  "SexBaseline_Paper1_DESeq2_T2"
)

trial3_dir <- file.path(
  base_input_dir,
  "SexBaseline_Paper1_Trial3"
)

output_dir <- file.path(final_root,"figures","Figure2")

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ==============================================================================
# 4. ROBUST FILE-RESOLUTION FUNCTIONS
# ==============================================================================

resolve_file <- function(
    candidate_paths,
    description
) {
  
  candidate_paths <- unique(
    normalizePath(
      candidate_paths,
      winslash = "/",
      mustWork = FALSE
    )
  )
  
  existing_paths <- candidate_paths[
    file.exists(
      candidate_paths
    )
  ]
  
  if (length(existing_paths) == 0) {
    
    stop(
      paste0(
        "Could not find ",
        description,
        ".\n\nPaths checked:\n",
        paste(
          candidate_paths,
          collapse = "\n"
        )
      )
    )
  }
  
  selected_path <- existing_paths[1]
  
  message("")
  message(description, ":")
  message(selected_path)
  
  selected_path
}


find_file_recursive <- function(
    search_dirs,
    filename_pattern,
    description
) {
  
  search_dirs <- unique(
    search_dirs[
      dir.exists(
        search_dirs
      )
    ]
  )
  
  if (length(search_dirs) == 0) {
    stop(
      "None of the search directories exists for: ",
      description
    )
  }
  
  all_files <- unlist(
    lapply(
      search_dirs,
      function(search_dir) {
        
        list.files(
          path = search_dir,
          pattern = filename_pattern,
          full.names = TRUE,
          recursive = TRUE,
          ignore.case = TRUE
        )
      }
    ),
    use.names = FALSE
  )
  
  all_files <- unique(
    all_files[
      file.exists(
        all_files
      )
    ]
  )
  
  if (length(all_files) == 0) {
    
    stop(
      paste0(
        "Could not find ",
        description,
        " recursively.\n\nPattern used:\n",
        filename_pattern,
        "\n\nDirectories searched:\n",
        paste(
          search_dirs,
          collapse = "\n"
        )
      )
    )
  }
  
  if (length(all_files) > 1) {
    
    message("")
    message(
      "Multiple files matched ",
      description,
      ":"
    )
    
    message(
      paste0(
        seq_along(all_files),
        ". ",
        all_files,
        collapse = "\n"
      )
    )
    
    message(
      "Using the first match:"
    )
  }
  
  selected_path <- all_files[1]
  
  message("")
  message(description, ":")
  message(selected_path)
  
  selected_path
}


# ==============================================================================
# 5. INPUT FILES
# ==============================================================================

# 6. COLORBLIND-FRIENDLY PALETTES
# ==============================================================================

okabe_ito <- c(
  black = "#000000",
  orange = "#E69F00",
  sky_blue = "#56B4E9",
  bluish_green = "#009E73",
  yellow = "#F0E442",
  blue = "#0072B2",
  vermillion = "#D55E00",
  reddish_purple = "#CC79A7",
  grey = "#777777"
)

sex_colors <- c(
  Female = unname(
    okabe_ito["reddish_purple"]
  ),
  Male = unname(
    okabe_ito["blue"]
  )
)

sex_fills <- c(
  Female = unname(
    okabe_ito["reddish_purple"]
  ),
  Male = unname(
    okabe_ito["blue"]
  )
)

sex_shapes <- c(
  Female = 21,
  Male = 24
)

maturity_shapes <- c(
  Adult = 21,
  `Sub-adult` = 22,
  Juvenile = 24
)

site_colors <- c(
  CBR = "#E69F00",
  CH = "#009E73",
  IL = "#56B4E9",
  ML = "#0072B2",
  NH = "#D55E00",
  SL = "#CC79A7",
  YNC = "#000000",
  NB = "#777777",
  CC = "#999999"
)

permanova_colors <- c(
  Significant = unname(
    okabe_ito["blue"]
  ),
  `Not significant` = "#777777"
)

volcano_colors <- c(
  `Female-associated FDR` = unname(
    okabe_ito["reddish_purple"]
  ),
  `Male-associated FDR` = unname(
    okabe_ito["blue"]
  ),
  `Nominal exploratory` = unname(
    okabe_ito["orange"]
  ),
  `Not significant` = "#B3B3B3"
)

dark_text <- "#1A1A1A"
light_grid <- "#E6E6E6"

base_font_size <- 10.5

figure_width_in <- 13.5
figure_height_in <- 10.5


# ==============================================================================
# 7. COMMON MANUSCRIPT THEME
# ==============================================================================

theme_manuscript <- function(
    base_size = base_font_size
) {
  
  ggplot2::theme_classic(
    base_size = base_size
  ) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        face = "bold",
        size = base_size + 1.5,
        hjust = 0
      ),
      
      plot.subtitle = ggplot2::element_text(
        size = base_size - 0.5,
        color = "#444444",
        hjust = 0,
        margin = ggplot2::margin(
          b = 6
        )
      ),
      
      axis.title = ggplot2::element_text(
        face = "bold"
      ),
      
      axis.text = ggplot2::element_text(
        color = dark_text
      ),
      
      legend.title = ggplot2::element_text(
        face = "bold"
      ),
      
      legend.key.height = grid::unit(
        0.45,
        "cm"
      ),
      
      legend.key.width = grid::unit(
        0.55,
        "cm"
      ),
      
      plot.margin = ggplot2::margin(
        t = 8,
        r = 8,
        b = 8,
        l = 8
      )
    )
}


# ==============================================================================

# Every input is pinned to the repaired final-run reconstruction. The raw-count DE contrast is unchanged.
input_dir <- file.path(final_root,"data","repaired_discovery")
metadata <- utils::read.csv(file.path(input_dir,"metadata.csv"),check.names=FALSE)
rlog_table <- utils::read.csv(file.path(input_dir,"expression48.csv"),check.names=FALSE)
permanova <- utils::read.csv(file.path(input_dir,"permanova.csv"),check.names=FALSE)
betadisper <- utils::read.csv(file.path(input_dir,"betadisper.csv"),check.names=FALSE)
deseq2_results <- utils::read.csv(file.path(input_dir,"deseq2_results_unchanged.csv"),check.names=FALSE)
zp1_expression <- utils::read.csv(file.path(input_dir,"zp1_expression.csv"),check.names=FALSE)
zp1_expression$IncludedInTests <- TRUE
zp1_expression$DatasetRole <- "Repaired final-fit known-sex training cohort"
zp1_drop1 <- utils::read.csv(file.path(input_dir,"zp1_drop1.csv"),check.names=FALSE)

# 9. AUDIT REQUIRED COLUMNS
# ==============================================================================

required_metadata_columns <- c(
  "Sample",
  "Site",
  "Maturity",
  "TL",
  "Weight",
  "Sex"
)

required_permanova_columns <- c(
  "Term",
  "Df",
  "SumOfSqs",
  "R2",
  "F",
  "Pr(>F)"
)

required_betadisper_columns <- c(
  "Variable",
  "F",
  "Pvalue"
)

required_deseq2_columns <- c(
  "GeneID",
  "baseMean",
  "log2FoldChange",
  "lfcSE",
  "stat",
  "pvalue",
  "padj"
)

required_zp1_columns <- c(
  "Sample",
  "Sex",
  "Site",
  "Maturity",
  "TL",
  "Weight",
  "ZP1"
)

required_drop1_columns <- c(
  "Term",
  "F value",
  "Pr(>F)"
)

audit_columns <- function(
    table_object,
    required_columns,
    table_name
) {
  
  missing_columns <- setdiff(
    required_columns,
    colnames(
      table_object
    )
  )
  
  if (length(missing_columns) > 0) {
    
    stop(
      table_name,
      " is missing these columns: ",
      paste(
        missing_columns,
        collapse = ", "
      )
    )
  }
}

audit_columns(
  metadata,
  required_metadata_columns,
  "Metadata"
)

audit_columns(
  permanova,
  required_permanova_columns,
  "PERMANOVA table"
)

audit_columns(
  betadisper,
  required_betadisper_columns,
  "Betadisper table"
)

audit_columns(
  deseq2_results,
  required_deseq2_columns,
  "DESeq2 table"
)

audit_columns(
  zp1_expression,
  required_zp1_columns,
  "ZP1 expression table"
)

audit_columns(
  zp1_drop1,
  required_drop1_columns,
  "ZP1 drop-one table"
)


# ==============================================================================
# 10. STANDARDIZE METADATA
# ==============================================================================

metadata <- metadata |>
  dplyr::mutate(
    Sample = trimws(
      as.character(Sample)
    ),
    
    Site = stringr::str_to_upper(
      trimws(
        as.character(Site)
      )
    ),
    
    Sex = stringr::str_to_title(
      trimws(
        as.character(Sex)
      )
    ),
    
    Maturity = dplyr::case_when(
      stringr::str_to_lower(
        trimws(
          as.character(Maturity)
        )
      ) %in% c(
        "adult",
        "adults"
      ) ~
        "Adult",
      
      stringr::str_to_lower(
        trimws(
          as.character(Maturity)
        )
      ) %in% c(
        "sub-adult",
        "subadult",
        "sub adult"
      ) ~
        "Sub-adult",
      
      stringr::str_to_lower(
        trimws(
          as.character(Maturity)
        )
      ) %in% c(
        "juvenile",
        "juveniles"
      ) ~
        "Juvenile",
      
      TRUE ~
        as.character(Maturity)
    ),
    
    Sex = factor(
      Sex,
      levels = c(
        "Female",
        "Male"
      )
    ),
    
    Maturity = factor(
      Maturity,
      levels = c(
        "Adult",
        "Sub-adult",
        "Juvenile"
      )
    )
  ) |>
  dplyr::distinct(
    Sample,
    .keep_all = TRUE
  )


# ==============================================================================
# 11. PREPARE RLOG MATRIX — ROBUST SAMPLE-ID DETECTION
# ==============================================================================

if (ncol(rlog_table) < 2) {
  stop(
    "The rlog table contains fewer than two columns. ",
    "It must contain one sample-ID column and at least one gene column."
  )
}

if (nrow(rlog_table) == 0) {
  stop(
    "The rlog table contains no rows."
  )
}


# ------------------------------------------------------------------------------
# 11.1 Examine the first column and the row names
# ------------------------------------------------------------------------------

first_column_name <- colnames(rlog_table)[1]

first_column_values <- trimws(
  as.character(
    rlog_table[, 1, drop = TRUE]
  )
)

current_row_names <- trimws(
  as.character(
    rownames(rlog_table)
  )
)

first_column_match_count <- sum(
  first_column_values %in% metadata$Sample,
  na.rm = TRUE
)

row_names_match_count <- sum(
  current_row_names %in% metadata$Sample,
  na.rm = TRUE
)

message("")
message("Rlog sample-ID audit:")
message(
  "First column name: ",
  ifelse(
    is.na(first_column_name) ||
      first_column_name == "",
    "<blank>",
    first_column_name
  )
)
message(
  "Sample IDs matching metadata in first column: ",
  first_column_match_count,
  " / ",
  nrow(rlog_table)
)
message(
  "Sample IDs matching metadata in row names: ",
  row_names_match_count,
  " / ",
  nrow(rlog_table)
)


# ------------------------------------------------------------------------------
# 11.2 Select the source of sample identifiers
# ------------------------------------------------------------------------------

if (
  first_column_match_count == nrow(rlog_table)
) {
  
  message(
    "Sample identifiers detected in the first column."
  )
  
  sample_ids <- first_column_values
  
  rlog_numeric_table <- rlog_table[
    ,
    -1,
    drop = FALSE
  ]
  
} else if (
  row_names_match_count == nrow(rlog_table)
) {
  
  message(
    "Sample identifiers detected in the row names."
  )
  
  sample_ids <- current_row_names
  
  rlog_numeric_table <- rlog_table
  
} else {
  
  stop(
    paste0(
      "Could not identify all sample IDs in the rlog table.\n\n",
      "First-column matches: ",
      first_column_match_count,
      " / ",
      nrow(rlog_table),
      "\n",
      "Row-name matches: ",
      row_names_match_count,
      " / ",
      nrow(rlog_table),
      "\n\n",
      "First five values in the first column:\n",
      paste(
        utils::head(
          first_column_values,
          5
        ),
        collapse = ", "
      ),
      "\n\n",
      "First five metadata sample IDs:\n",
      paste(
        utils::head(
          metadata$Sample,
          5
        ),
        collapse = ", "
      )
    )
  )
}


# ------------------------------------------------------------------------------
# 11.3 Audit sample identifiers
# ------------------------------------------------------------------------------

if (any(is.na(sample_ids))) {
  stop(
    "Missing sample identifiers were found in the rlog matrix."
  )
}

if (any(sample_ids == "")) {
  stop(
    "Blank sample identifiers were found in the rlog matrix."
  )
}

if (anyDuplicated(sample_ids) > 0) {
  
  duplicated_samples <- unique(
    sample_ids[
      duplicated(sample_ids)
    ]
  )
  
  stop(
    paste0(
      "Duplicated sample identifiers were found in the rlog matrix:\n",
      paste(
        duplicated_samples,
        collapse = ", "
      )
    )
  )
}


# ------------------------------------------------------------------------------
# 11.4 Convert expression columns safely to numeric
# ------------------------------------------------------------------------------

original_gene_names <- colnames(
  rlog_numeric_table
)

rlog_numeric_table <- rlog_numeric_table |>
  dplyr::mutate(
    dplyr::across(
      dplyr::everything(),
      as.numeric
    )
  )

colnames(
  rlog_numeric_table
) <- original_gene_names

rlog_matrix <- as.matrix(
  rlog_numeric_table
)

storage.mode(
  rlog_matrix
) <- "numeric"

rownames(
  rlog_matrix
) <- sample_ids


# ------------------------------------------------------------------------------
# 11.5 Check for conversion problems
# ------------------------------------------------------------------------------

if (anyNA(rlog_matrix)) {
  
  columns_with_na <- colnames(
    rlog_matrix
  )[
    colSums(
      is.na(rlog_matrix)
    ) > 0
  ]
  
  stop(
    paste0(
      "Missing values were detected after converting the rlog matrix ",
      "to numeric format.\n",
      "Affected columns, first 20 shown:\n",
      paste(
        utils::head(
          columns_with_na,
          20
        ),
        collapse = ", "
      )
    )
  )
}

if (any(!is.finite(rlog_matrix))) {
  stop(
    "The rlog matrix contains non-finite values."
  )
}

if (anyDuplicated(colnames(rlog_matrix)) > 0) {
  
  duplicated_genes <- unique(
    colnames(rlog_matrix)[
      duplicated(
        colnames(rlog_matrix)
      )
    ]
  )
  
  stop(
    paste0(
      "Duplicated gene names were found in the rlog matrix.\n",
      "First 20 duplicated names:\n",
      paste(
        utils::head(
          duplicated_genes,
          20
        ),
        collapse = ", "
      )
    )
  )
}


# ------------------------------------------------------------------------------
# 11.6 Align the rlog matrix with the metadata
# ------------------------------------------------------------------------------

common_samples <- intersect(
  metadata$Sample,
  rownames(rlog_matrix)
)

missing_from_rlog <- setdiff(
  metadata$Sample,
  rownames(rlog_matrix)
)

extra_in_rlog <- setdiff(
  rownames(rlog_matrix),
  metadata$Sample
)

if (length(missing_from_rlog) > 0) {
  
  stop(
    paste0(
      "The following metadata samples were not found in the rlog matrix:\n",
      paste(
        missing_from_rlog,
        collapse = ", "
      )
    )
  )
}

if (length(extra_in_rlog) > 0) {
  
  stop(
    paste0(
      "The following rlog samples were not found in the metadata:\n",
      paste(
        extra_in_rlog,
        collapse = ", "
      )
    )
  )
}

if (length(common_samples) != 48) {
  
  stop(
    paste0(
      "Expected 48 shared wild known-sex samples, but found ",
      length(common_samples),
      "."
    )
  )
}


# Keep metadata order as the authoritative order

metadata <- metadata |>
  dplyr::filter(
    Sample %in% common_samples
  )

rlog_matrix <- rlog_matrix[
  metadata$Sample,
  ,
  drop = FALSE
]


# ------------------------------------------------------------------------------
# 11.7 Final alignment audit
# ------------------------------------------------------------------------------

if (
  !identical(
    rownames(rlog_matrix),
    metadata$Sample
  )
) {
  
  stop(
    "Metadata and rlog matrix sample order could not be aligned."
  )
}

message("")
message("Rlog matrix prepared successfully.")
message(
  "Samples: ",
  nrow(rlog_matrix)
)
message(
  "Genes: ",
  ncol(rlog_matrix)
)
message(
  "First sample: ",
  rownames(rlog_matrix)[1]
)
message(
  "Last sample: ",
  rownames(rlog_matrix)[nrow(rlog_matrix)]
)
message("")


# ==============================================================================
# 12. PCA
# ==============================================================================

gene_variances <- apply(
  rlog_matrix,
  2,
  stats::var,
  na.rm = TRUE
)

finite_variable_genes <- is.finite(
  gene_variances
) &
  gene_variances > 0

pca_input <- rlog_matrix[
  ,
  finite_variable_genes,
  drop = FALSE
]

pca_result <- stats::prcomp(
  pca_input,
  center = TRUE,
  scale. = FALSE
)

variance_explained <- (
  pca_result$sdev^2 /
    sum(
      pca_result$sdev^2
    )
) * 100

pca_scores <- data.frame(
  Sample = rownames(
    pca_result$x
  ),
  PC1 = pca_result$x[
    ,
    1
  ],
  PC2 = pca_result$x[
    ,
    2
  ],
  stringsAsFactors = FALSE
) |>
  dplyr::left_join(
    metadata,
    by = "Sample"
  )

if (
  any(
    is.na(
      pca_scores$Sex
    )
  )
) {
  
  stop(
    "At least one PCA sample could not be matched to metadata."
  )
}


# ==============================================================================
# 13. PANEL A — PCA
# ==============================================================================

panel_a <- ggplot2::ggplot(
  pca_scores,
  ggplot2::aes(
    x = PC1,
    y = PC2,
    color = Site,
    shape = Sex
  )
) +
  ggplot2::stat_ellipse(
    ggplot2::aes(
      group = Sex,
      linetype = Sex
    ),
    color = "#555555",
    linewidth = 0.55,
    level = 0.80,
    type = "norm",
    show.legend = FALSE
  ) +
  ggplot2::geom_point(
    size = 3.2,
    stroke = 0.8,
    alpha = 0.92
  ) +
  ggplot2::scale_color_manual(
    values = site_colors,
    drop = FALSE
  ) +
  ggplot2::scale_shape_manual(
    values = c(
      Female = 16,
      Male = 17
    ),
    drop = FALSE
  ) +
  ggplot2::scale_linetype_manual(
    values = c(
      Female = "solid",
      Male = "dashed"
    ),
    drop = FALSE
  ) +
  ggplot2::labs(
    title = "Global transcriptomic structure",
    subtitle = paste0(
      "Unsupervised PCA of ",
      scales::comma(
        ncol(
          pca_input
        )
      ),
      " variable genes from the full-cohort expression reference"
    ),
    x = paste0(
      "PC1 (",
      sprintf(
        "%.1f",
        variance_explained[1]
      ),
      "%)"
    ),
    y = paste0(
      "PC2 (",
      sprintf(
        "%.1f",
        variance_explained[2]
      ),
      "%)"
    ),
    color = "Site",
    shape = "Sex"
  ) +
  theme_manuscript() +
  ggplot2::theme(
    legend.position = "right"
  )


# ==============================================================================
# 14. PREPARE PERMANOVA PANEL
# ==============================================================================

permanova_plot_data <- permanova |>
  dplyr::filter(
    !Term %in% c(
      "Residual",
      "Total"
    )
  ) |>
  dplyr::mutate(
    Term = factor(
      Term,
      levels = rev(
        c(
          "Site",
          "Sex",
          "Maturity",
          "TL",
          "Weight"
        )
      )
    ),
    
    Significance = dplyr::if_else(
      `Pr(>F)` < 0.05,
      "Significant",
      "Not significant"
    ),
    
    PLabel = dplyr::case_when(
      `Pr(>F)` < 0.001 ~
        "P < 0.001",
      
      TRUE ~
        paste0(
          "P = ",
          sprintf(
            "%.3f",
            `Pr(>F)`
          )
        )
    ),
    
    R2Label = paste0(
      sprintf(
        "%.3f",
        R2
      ),
      "\n",
      PLabel
    )
  )

betadisper_label <- betadisper |>
  dplyr::mutate(
    Label = paste0(
      Variable,
      ": P = ",
      sprintf(
        "%.3f",
        Pvalue
      )
    )
  ) |>
  dplyr::pull(
    Label
  ) |>
  paste(
    collapse = " | "
  )


# ==============================================================================
# 15. PANEL B — PERMANOVA
# ==============================================================================

panel_b <- ggplot2::ggplot(
  permanova_plot_data,
  ggplot2::aes(
    x = R2,
    y = Term
  )
) +
  ggplot2::geom_segment(
    ggplot2::aes(
      x = 0,
      xend = R2,
      y = Term,
      yend = Term,
      linetype = Significance
    ),
    linewidth = 0.75,
    color = "#666666"
  ) +
  ggplot2::geom_point(
    ggplot2::aes(
      fill = Significance,
      shape = Significance
    ),
    size = 4,
    color = "#222222",
    stroke = 0.7
  ) +
  ggplot2::geom_text(
    ggplot2::aes(
      label = R2Label
    ),
    hjust = -0.18,
    size = 3.05,
    lineheight = 0.92,
    color = dark_text
  ) +
  ggplot2::scale_fill_manual(
    values = permanova_colors,
    drop = FALSE
  ) +
  ggplot2::scale_shape_manual(
    values = c(
      Significant = 21,
      `Not significant` = 22
    ),
    drop = FALSE
  ) +
  ggplot2::scale_linetype_manual(
    values = c(
      Significant = "solid",
      `Not significant` = "dashed"
    ),
    drop = FALSE
  ) +
  ggplot2::scale_x_continuous(
    limits = c(
      0,
      max(
        permanova_plot_data$R2,
        na.rm = TRUE
      ) * 1.40
    ),
    expand = ggplot2::expansion(
      mult = c(
        0,
        0
      )
    )
  ) +
  ggplot2::labs(
    title = "Sources of variation in global expression",
    subtitle = paste0(
      "Sequential PERMANOVA, 999 permutations\n",
      "Dispersion tests: ",
      betadisper_label
    ),
    x = expression(
      "Variance explained (" *
        R^2 *
        ")"
    ),
    y = NULL,
    fill = NULL,
    shape = NULL,
    linetype = NULL
  ) +
  theme_manuscript() +
  ggplot2::theme(
    legend.position = "bottom",
    axis.text.y = ggplot2::element_text(
      face = "bold"
    )
  )


# ==============================================================================
# 16. PREPARE DESEQ2 VOLCANO DATA
# ==============================================================================

deseq2_plot_data <- deseq2_results |>
  dplyr::mutate(
    GeneID = as.character(
      GeneID
    ),
    
    neg_log10_padj_plot = dplyr::case_when(
      is.na(
        padj
      ) ~
        NA_real_,
      
      padj <= 0 ~
        -log10(
          .Machine$double.xmin
        ),
      
      TRUE ~
        -log10(
          padj
        )
    ),
    
    VolcanoClass = dplyr::case_when(
      !is.na(
        padj
      ) &
        padj < 0.05 &
        log2FoldChange <= -1 ~
        "Female-associated FDR",
      
      !is.na(
        padj
      ) &
        padj < 0.05 &
        log2FoldChange >= 1 ~
        "Male-associated FDR",
      
      pvalue < 0.05 &
        abs(
          log2FoldChange
        ) >= 1 ~
        "Nominal exploratory",
      
      TRUE ~
        "Not significant"
    ),
    
    VolcanoClass = factor(
      VolcanoClass,
      levels = c(
        "Female-associated FDR",
        "Male-associated FDR",
        "Nominal exploratory",
        "Not significant"
      )
    )
  )

volcano_label_data <- deseq2_plot_data |>
  dplyr::filter(
    GeneID == "ZP1" |
      (
        !is.na(
          padj
        ) &
          padj < 0.05 &
          abs(
            log2FoldChange
          ) >= 1
      )
  )

zp1_deseq2 <- deseq2_plot_data |>
  dplyr::filter(
    GeneID == "ZP1"
  )

if (nrow(zp1_deseq2) != 1) {
  stop(
    "ZP1 was not found exactly once in the DESeq2 result table."
  )
}


# ==============================================================================
# 17. Explicit volcano eligibility; source/export tables retain every gene.
volcano_excluded <- deseq2_plot_data[!is.finite(deseq2_plot_data$log2FoldChange) | !is.finite(deseq2_plot_data$neg_log10_padj_plot),]
utils::write.csv(volcano_excluded,file.path(output_dir,"Figure2_volcano_not_plottable.csv"),row.names=FALSE)
volcano_draw_data <- deseq2_plot_data[is.finite(deseq2_plot_data$log2FoldChange) & is.finite(deseq2_plot_data$neg_log10_padj_plot),]
utils::write.csv(data.frame(PC=paste0("PC",seq_along(variance_explained)),PercentVariance=variance_explained,GeneUniverse="All variable genes",NumberOfGenes=ncol(pca_input)),file.path(output_dir,"Figure2_PCA_definition.csv"),row.names=FALSE)
# 17. PANEL C — VOLCANO
# ==============================================================================

panel_c <- ggplot2::ggplot(
  volcano_draw_data,
  ggplot2::aes(
    x = log2FoldChange,
    y = neg_log10_padj_plot
  )
) +
  ggplot2::geom_hline(
    yintercept = -log10(
      0.05
    ),
    linetype = "dotted",
    linewidth = 0.55,
    color = "#555555"
  ) +
  ggplot2::geom_vline(
    xintercept = c(
      -1,
      1
    ),
    linetype = "dashed",
    linewidth = 0.55,
    color = "#555555"
  ) +
  ggplot2::geom_point(
    ggplot2::aes(
      color = VolcanoClass,
      shape = VolcanoClass
    ),
    size = 1.8,
    alpha = 0.72
  ) +
  ggrepel::geom_text_repel(
    data = volcano_label_data,
    ggplot2::aes(
      label = GeneID
    ),
    size = 3.4,
    fontface = "bold",
    color = dark_text,
    box.padding = 0.4,
    point.padding = 0.25,
    min.segment.length = 0,
    max.overlaps = Inf,
    seed = 260730
  ) +
  ggplot2::scale_color_manual(
    values = volcano_colors,
    drop = FALSE
  ) +
  ggplot2::scale_shape_manual(
    values = c(
      `Female-associated FDR` = 17,
      `Male-associated FDR` = 16,
      `Nominal exploratory` = 4,
      `Not significant` = 1
    ),
    drop = FALSE
  ) +
  ggplot2::labs(
    title = "Sex-associated differential expression",
    subtitle = paste0(
      "Male versus Female; design ~ Site + Sex\n",
      "ZP1: log2FC = ",
      sprintf(
        "%.2f",
        zp1_deseq2$log2FoldChange
      ),
      ", FDR = ",
      scales::scientific(
        zp1_deseq2$padj,
        digits = 2
      )
    ),
    x = expression(
      log[2] *
        " fold change (Male / Female)"
    ),
    y = expression(
      -log[10] *
        " adjusted P"
    ),
    color = NULL,
    shape = NULL
  ) +
  theme_manuscript() +
  ggplot2::theme(
    legend.position = "bottom"
  )


# ==============================================================================
# 18. PREPARE ZP1 EXPRESSION DATA
# ==============================================================================

zp1_plot_data <- zp1_expression |>
  dplyr::filter(
    is.na(
      IncludedInTests
    ) |
      IncludedInTests
  ) |>
  dplyr::filter(
    Sex %in% c(
      "Female",
      "Male"
    )
  ) |>
  dplyr::mutate(
    Sample = as.character(
      Sample
    ),
    
    Site = stringr::str_to_upper(
      trimws(
        as.character(Site)
      )
    ),
    
    Sex = factor(
      stringr::str_to_title(
        trimws(
          as.character(Sex)
        )
      ),
      levels = c(
        "Female",
        "Male"
      )
    ),
    
    Maturity = dplyr::case_when(
      stringr::str_to_lower(
        trimws(
          as.character(Maturity)
        )
      ) %in% c(
        "adult"
      ) ~
        "Adult",
      
      stringr::str_to_lower(
        trimws(
          as.character(Maturity)
        )
      ) %in% c(
        "sub-adult",
        "subadult",
        "sub adult"
      ) ~
        "Sub-adult",
      
      stringr::str_to_lower(
        trimws(
          as.character(Maturity)
        )
      ) %in% c(
        "juvenile"
      ) ~
        "Juvenile",
      
      TRUE ~
        as.character(Maturity)
    ),
    
    Maturity = factor(
      Maturity,
      levels = c(
        "Adult",
        "Sub-adult",
        "Juvenile"
      )
    )
  )

if (nrow(zp1_plot_data) != 48) {
  stop(
    paste0(
      "Expected 48 known-sex wild samples in the ZP1 table, but found ",
      nrow(zp1_plot_data),
      "."
    )
  )
}

zp1_drop1_plot_data <- zp1_drop1 |>
  dplyr::filter(
    Term %in% c(
      "Site",
      "Sex",
      "Maturity",
      "TL_scaled",
      "Weight_scaled"
    )
  ) |>
  dplyr::mutate(
    DisplayTerm = dplyr::recode(
      Term,
      Site = "Site",
      Sex = "Sex",
      Maturity = "Maturity",
      TL_scaled = "Total length",
      Weight_scaled = "Weight"
    ),
    
    PLabel = dplyr::case_when(
      `Pr(>F)` < 0.001 ~
        "P < 0.001",
      
      TRUE ~
        paste0(
          "P = ",
          sprintf(
            "%.3f",
            `Pr(>F)`
          )
        )
    )
  )

sex_drop1 <- zp1_drop1_plot_data |>
  dplyr::filter(
    Term == "Sex"
  )

site_drop1 <- zp1_drop1_plot_data |>
  dplyr::filter(
    Term == "Site"
  )

zp1_annotation <- paste0(
  "Marginal model tests: Sex ",
  sex_drop1$PLabel,
  "; Site ",
  site_drop1$PLabel
)


# ==============================================================================
# 19. PANEL D — ZP1 EXPRESSION
# ==============================================================================

set.seed(
  260730
)

panel_d <- ggplot2::ggplot(
  zp1_plot_data,
  ggplot2::aes(
    x = Sex,
    y = ZP1
  )
) +
  ggplot2::geom_violin(
    ggplot2::aes(
      fill = Sex
    ),
    width = 0.82,
    alpha = 0.20,
    color = "#333333",
    linewidth = 0.5,
    trim = FALSE
  ) +
  ggplot2::geom_boxplot(
    ggplot2::aes(
      fill = Sex
    ),
    width = 0.30,
    alpha = 0.60,
    outlier.shape = NA,
    color = "#222222",
    linewidth = 0.65
  ) +
  ggplot2::geom_point(
    ggplot2::aes(
      color = Site,
      shape = Maturity
    ),
    position = ggplot2::position_jitter(
      width = 0.11,
      height = 0,
      seed = 260730
    ),
    size = 2.8,
    stroke = 0.75,
    alpha = 0.94
  ) +
  ggplot2::scale_fill_manual(
    values = sex_fills,
    drop = FALSE
  ) +
  ggplot2::scale_color_manual(
    values = site_colors,
    drop = FALSE
  ) +
  ggplot2::scale_shape_manual(
    values = maturity_shapes,
    drop = FALSE
  ) +
  ggplot2::labs(
    title = "ZP1 is strongly female-associated",
    subtitle = zp1_annotation,
    x = NULL,
    y = "ZP1 transformed expression",
    fill = "Sex",
    color = "Site",
    shape = "Maturity"
  ) +
  theme_manuscript() +
  ggplot2::theme(
    legend.position = "right",
    axis.text.x = ggplot2::element_text(
      face = "bold",
      size = 10.5
    )
  )


# ==============================================================================
# 20. COMBINE FIGURE
# ==============================================================================

top_row <- panel_a + panel_b +
  patchwork::plot_layout(
    widths = c(
      1.08,
      0.92
    ),
    guides = "keep"
  )

bottom_row <- panel_c + panel_d +
  patchwork::plot_layout(
    widths = c(
      1.05,
      0.95
    ),
    guides = "keep"
  )

figure_2 <- top_row / bottom_row +
  patchwork::plot_layout(
    heights = c(
      1,
      1
    )
  ) +
  patchwork::plot_annotation(
    tag_levels = "A",
    title = "Global expression structure and sex-associated expression",
    subtitle = paste0(
      "Wild Crocodylus moreletii with known sex (n = 48)"
    ),
    theme = ggplot2::theme(
      plot.title = ggplot2::element_text(
        face = "bold",
        size = 16,
        hjust = 0
      ),
      
      plot.subtitle = ggplot2::element_text(
        face = "italic",
        size = 11,
        hjust = 0
      ),
      
      plot.tag = ggplot2::element_text(
        face = "bold",
        size = 14
      ),
      
      plot.margin = ggplot2::margin(
        10,
        10,
        10,
        10
      )
    )
  )


# ==============================================================================
# 21. SAVE PANEL DATA
# ==============================================================================

utils::write.csv(
  pca_scores,
  file.path(
    output_dir,
    "Figure2_panelA_PCA_scores.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  permanova_plot_data,
  file.path(
    output_dir,
    "Figure2_panelB_PERMANOVA_plot_data.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  betadisper,
  file.path(
    output_dir,
    "Figure2_panelB_betadisper_summary.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  deseq2_plot_data,
  file.path(
    output_dir,
    "Figure2_panelC_DESeq2_volcano_data.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  zp1_plot_data,
  file.path(
    output_dir,
    "Figure2_panelD_ZP1_expression_data.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  zp1_drop1_plot_data,
  file.path(
    output_dir,
    "Figure2_panelD_ZP1_drop1_tests.csv"
  ),
  row.names = FALSE
)


# ==============================================================================
# 22. SAVE FIGURE
# ==============================================================================

pdf_file <- file.path(
  output_dir,
  "Figure2_global_structure_DESeq2_ZP1.pdf"
)

png_file <- file.path(
  output_dir,
  "Figure2_global_structure_DESeq2_ZP1.png"
)

tiff_file <- file.path(
  output_dir,
  "Figure2_global_structure_DESeq2_ZP1.tiff"
)

ggplot2::ggsave(
  filename = pdf_file,
  plot = figure_2,
  width = figure_width_in,
  height = figure_height_in,
  units = "in",
  device = grDevices::cairo_pdf,
  limitsize = FALSE
)

ggplot2::ggsave(
  filename = png_file,
  plot = figure_2,
  width = figure_width_in,
  height = figure_height_in,
  units = "in",
  dpi = export_png_dpi,
  bg = "white",
  limitsize = FALSE
)



if (
  requireNamespace(
    "svglite",
    quietly = TRUE
  )
) {
  
  svg_file <- file.path(
    output_dir,
    "Figure2_global_structure_DESeq2_ZP1.svg"
  )
  
  ggplot2::ggsave(
    filename = svg_file,
    plot = figure_2,
    width = figure_width_in,
    height = figure_height_in,
    units = "in",
    device = svglite::svglite,
    bg = "white",
    limitsize = FALSE
  )
}


# ==============================================================================
# 23. SAVE SESSION INFORMATION
# ==============================================================================

capture.output(
  sessionInfo(),
  file = file.path(
    output_dir,
    "sessionInfo_Figure2.txt"
  )
)


# ==============================================================================
# 24. DISPLAY AND COMPLETION MESSAGE
# ==============================================================================

print(
  figure_2
)

message("")
message("Figure 2 completed.")
message("Samples included: ", nrow(metadata))
message("Genes used for PCA: ", ncol(pca_input))
message("DESeq2 genes plotted: ", nrow(deseq2_plot_data))
message("Output directory: ", output_dir)
message("PDF: ", pdf_file)
message("PNG: ", png_file)

if (
  requireNamespace(
    "svglite",
    quietly = TRUE
  )
) {
  message("SVG: ", svg_file)
}