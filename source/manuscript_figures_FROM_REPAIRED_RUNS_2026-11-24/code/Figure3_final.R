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
# Figure3_sPLSDA_T2_vs_T3_ANIMAL_031_TOKEN.R
#
# SexBaseline Paper 1
#
# FIGURE 3
# A. Trial 2 sPLS-DA scores: ZP1 available
# B. Trial 3 sPLS-DA scores: ZP1 excluded before modelling
# C. Trial 2 leading selected-gene loadings
# D. Trial 3 leading selected-gene loadings without ZP1
# E. Trial 2 versus Trial 3 selected-gene overlap
# F. ANIMAL_031_TOKEN post hoc classification across components and distances
#
# ACCESSIBILITY
# - Okabe-Ito colorblind-friendly palette
# - Sex distinguished by shape as well as visual position
# - Trial distinguished by color, labels and line types
# - Positive and negative loadings distinguished by fill and direction
# - ANIMAL_031_TOKEN represented by a star and explicit label
#
# IMPORTANT INTERPRETATION
# - sPLS-DA is a supervised exploratory sex-associated axis.
# - Trial 3 excluded ZP1 before feature selection, tuning and modelling.
# - ANIMAL_031_TOKEN was excluded from all model development.
# - ANIMAL_031_TOKEN projection is post hoc and is not a confirmed sex diagnosis.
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
  "forcats",
  "ggrepel",
  "patchwork",
  "scales",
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

output_dir <- file.path(final_root,"figures","Figure3")

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ==============================================================================
# 4. ROBUST RECURSIVE FILE SEARCH
# ==============================================================================

find_file_recursive <- function(
    search_dirs,
    exact_filenames = NULL,
    filename_pattern = NULL,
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
          recursive = TRUE,
          full.names = TRUE,
          include.dirs = FALSE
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
  
  matched_files <- character(0)
  
  if (!is.null(exact_filenames)) {
    
    normalized_exact_names <- stringr::str_to_lower(
      exact_filenames
    )
    
    matched_files <- all_files[
      stringr::str_to_lower(
        basename(
          all_files
        )
      ) %in%
        normalized_exact_names
    ]
  }
  
  if (
    length(matched_files) == 0 &&
    !is.null(filename_pattern)
  ) {
    
    matched_files <- all_files[
      stringr::str_detect(
        string = basename(
          all_files
        ),
        pattern = stringr::regex(
          filename_pattern,
          ignore_case = TRUE
        )
      )
    ]
  }
  
  if (length(matched_files) == 0) {
    
    stop(
      paste0(
        "Could not find ",
        description,
        ".\n\n",
        "Directories searched:\n",
        paste(
          search_dirs,
          collapse = "\n"
        ),
        "\n\n",
        "Exact filenames:\n",
        paste(
          exact_filenames,
          collapse = "\n"
        ),
        "\n\n",
        "Pattern:\n",
        filename_pattern
      )
    )
  }
  
  # Prefer files without download suffixes such as "(1)"
  # and then prefer the shortest complete path.
  
  matched_files <- matched_files[
    order(
      stringr::str_detect(
        basename(
          matched_files
        ),
        "\\([0-9]+\\)"
      ),
      nchar(
        matched_files
      )
    )
  ]
  
  selected_file <- matched_files[1]
  
  message("")
  message(description, ":")
  message(selected_file)
  
  if (length(matched_files) > 1) {
    message(
      "Other matching files were found, but the preferred match was selected."
    )
  }
  
  selected_file
}


# ==============================================================================
# 5. LOCATE INPUT FILES
# ==============================================================================

search_roots <- c(
  trial2_dir,
  trial3_dir,
  base_input_dir
)


# ------------------------------------------------------------------------------
# Trial 2
# ------------------------------------------------------------------------------

t2_scores_file <- file.path(final_root,"data","repaired_figure3","final_splsDA_scores.csv")
t2_auc_file <- file.path(final_root,"data","repaired_figure3","final_splsDA_AUC_summary.csv")
t2_loadings_file <- file.path(final_root,"data","repaired_figure3","final_splsDA_selected_genes_long.csv")
t2_union_file <- file.path(final_root,"data","repaired_figure3","final_splsDA_selected_genes_union.csv")
t2_nb32_classes_file <- file.path(final_root,"data","repaired_figure3","ANIMAL_031_TOKEN_class_predictions_by_distance_component.csv")
t3_scores_file <- file.path(final_root,"data","repaired_figure3","T3_02_sPLSDA_scores_without_ZP1.csv")
t3_loadings_file <- file.path(final_root,"data","repaired_figure3","T3_02_all_selected_gene_loadings_without_ZP1.csv")
t3_union_file <- file.path(final_root,"data","repaired_figure3","T3_02_selected_genes_union_without_ZP1.csv")
t3_keepx_file <- file.path(final_root,"data","repaired_figure3","T3_02_tuned_keepX_without_ZP1.csv")
t3_nb32_projection_file <- file.path(final_root,"data","repaired_figure3","T3_02_ANIMAL_031_TOKEN_projection_without_ZP1.csv")
gene_comparison_file <- file.path(final_root,"data","repaired_figure3","T3_02_Trial2_vs_Trial3_sPLSDA_gene_comparison.csv")
comparison_summary_file <- file.path(final_root,"data","repaired_figure3","T3_02_Trial2_vs_Trial3_sPLSDA_summary.csv")

# 6. READ INPUT TABLES
# ==============================================================================

t2_scores <- utils::read.csv(
  t2_scores_file,
  check.names = FALSE
)

t2_auc <- utils::read.csv(
  t2_auc_file,
  check.names = FALSE
)

t2_loadings <- utils::read.csv(
  t2_loadings_file,
  check.names = FALSE
)

t2_union <- utils::read.csv(
  t2_union_file,
  check.names = FALSE
)

t2_nb32_classes <- utils::read.csv(
  t2_nb32_classes_file,
  check.names = FALSE
)

t3_scores <- utils::read.csv(
  t3_scores_file,
  check.names = FALSE
)

t3_loadings <- utils::read.csv(
  t3_loadings_file,
  check.names = FALSE
)

t3_union <- utils::read.csv(
  t3_union_file,
  check.names = FALSE
)

t3_keepx <- utils::read.csv(
  t3_keepx_file,
  check.names = FALSE
)

t3_nb32_projection <- utils::read.csv(
  t3_nb32_projection_file,
  check.names = FALSE
)

gene_comparison <- utils::read.csv(
  gene_comparison_file,
  check.names = FALSE
)

comparison_summary <- utils::read.csv(
  comparison_summary_file,
  check.names = FALSE
)


# ==============================================================================
# 7. COLUMN AUDIT
# ==============================================================================

audit_columns <- function(
    data_object,
    required_columns,
    data_name
) {
  
  missing_columns <- setdiff(
    required_columns,
    colnames(
      data_object
    )
  )
  
  if (length(missing_columns) > 0) {
    stop(
      data_name,
      " is missing the following columns: ",
      paste(
        missing_columns,
        collapse = ", "
      ),
      "\n\nAvailable columns:\n",
      paste(
        colnames(
          data_object
        ),
        collapse = ", "
      )
    )
  }
}


audit_columns(
  data_object = t2_scores,
  required_columns = c(
    "Sample",
    "comp1",
    "comp2",
    "Site",
    "Maturity",
    "Sex"
  ),
  data_name = "All genes scores"
)

audit_columns(
  data_object = t2_auc,
  required_columns = c(
    "keepX_comp1",
    "keepX_comp2",
    "AUC_comp1",
    "AUC_comp2",
    "BER_perf_comp1",
    "BER_perf_comp2"
  ),
  data_name = "All genes performance summary"
)

audit_columns(
  data_object = t2_loadings,
  required_columns = c(
    "GeneID",
    "Component",
    "Loading",
    "AbsLoading"
  ),
  data_name = "All genes loadings"
)

audit_columns(
  data_object = t2_union,
  required_columns = c(
    "GeneID"
  ),
  data_name = "All genes selected-gene union"
)

audit_columns(
  data_object = t2_nb32_classes,
  required_columns = c(
    "Distance",
    "Sample",
    "Component",
    "PredictedSex"
  ),
  data_name = "All genes ANIMAL_031_TOKEN classifications"
)

audit_columns(
  data_object = t3_scores,
  required_columns = c(
    "Sample",
    "Component1",
    "Component2",
    "Sex",
    "Site",
    "Maturity"
  ),
  data_name = "ZP1 excluded scores"
)

audit_columns(
  data_object = t3_loadings,
  required_columns = c(
    "Gene",
    "Component",
    "Loading",
    "AbsoluteLoading"
  ),
  data_name = "ZP1 excluded loadings"
)

audit_columns(
  data_object = t3_union,
  required_columns = c(
    "Gene",
    "SelectedComponent1",
    "SelectedComponent2"
  ),
  data_name = "ZP1 excluded selected-gene union"
)

audit_columns(
  data_object = t3_keepx,
  required_columns = c(
    "Component",
    "SelectedKeepX"
  ),
  data_name = "ZP1 excluded keepX summary"
)

audit_columns(
  data_object = t3_nb32_projection,
  required_columns = c(
    "Sample",
    "Component1",
    "Component2",
    "PredictedClass_Component1",
    "PredictedClass_Component2",
    "ZP1Excluded"
  ),
  data_name = "ZP1 excluded ANIMAL_031_TOKEN projection"
)

audit_columns(
  data_object = gene_comparison,
  required_columns = c(
    "Gene",
    "SelectedTrial2",
    "SelectedTrial3_without_ZP1",
    "SelectionStatus"
  ),
  data_name = "All genes versus ZP1 excluded gene comparison"
)

audit_columns(
  data_object = comparison_summary,
  required_columns = c(
    "Metric",
    "Value"
  ),
  data_name = "All genes versus ZP1 excluded summary"
)


# ==============================================================================
# 8. ACCESSIBLE PALETTES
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

sex_shapes <- c(
  Female = 16,
  Male = 17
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

trial_colors <- c(
  `All genes` = unname(
    okabe_ito["blue"]
  ),
  `ZP1 excluded` = unname(
    okabe_ito["orange"]
  )
)

loading_colors <- c(
  Positive = unname(
    okabe_ito["blue"]
  ),
  Negative = unname(
    okabe_ito["orange"]
  )
)

selection_colors <- c(
  Shared = unname(
    okabe_ito["bluish_green"]
  ),
  `All genes only` = unname(
    okabe_ito["blue"]
  ),
  `ZP1 excluded only` = unname(
    okabe_ito["orange"]
  )
)

prediction_colors <- c(
  Female = unname(
    okabe_ito["reddish_purple"]
  ),
  Male = unname(
    okabe_ito["blue"]
  ),
  Undetermined = unname(
    okabe_ito["grey"]
  )
)

prediction_shapes <- c(
  Female = 21,
  Male = 24,
  Undetermined = 22
)

dark_text <- "#1A1A1A"

base_font_size <- 10.5

figure_width_in <- 15
figure_height_in <- 13


# ==============================================================================
# 9. COMMON THEME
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
        0.42,
        "cm"
      ),
      
      legend.key.width = grid::unit(
        0.52,
        "cm"
      ),
      
      strip.background = ggplot2::element_rect(
        fill = "#F2F2F2",
        color = "#777777",
        linewidth = 0.5
      ),
      
      strip.text = ggplot2::element_text(
        face = "bold"
      ),
      
      plot.margin = ggplot2::margin(
        8,
        8,
        8,
        8
      )
    )
}


# ==============================================================================
# 10. STANDARDIZE SCORE TABLES
# ==============================================================================

standardize_sex <- function(x) {
  
  x <- stringr::str_to_lower(
    trimws(
      as.character(x)
    )
  )
  
  factor(
    dplyr::case_when(
      x %in% c(
        "female",
        "f"
      ) ~
        "Female",
      
      x %in% c(
        "male",
        "m"
      ) ~
        "Male",
      
      TRUE ~
        NA_character_
    ),
    levels = c(
      "Female",
      "Male"
    )
  )
}


standardize_maturity <- function(x) {
  
  x_original <- trimws(
    as.character(x)
  )
  
  x_lower <- stringr::str_to_lower(
    x_original
  )
  
  factor(
    dplyr::case_when(
      x_lower %in% c(
        "adult",
        "adults"
      ) ~
        "Adult",
      
      x_lower %in% c(
        "sub-adult",
        "subadult",
        "sub adult"
      ) ~
        "Sub-adult",
      
      x_lower %in% c(
        "juvenile",
        "juveniles"
      ) ~
        "Juvenile",
      
      TRUE ~
        x_original
    ),
    levels = c(
      "Adult",
      "Sub-adult",
      "Juvenile"
    )
  )
}


t2_scores_plot <- t2_scores |>
  dplyr::transmute(
    Sample = trimws(
      as.character(Sample)
    ),
    
    Component1 = as.numeric(
      comp1
    ),
    
    Component2 = as.numeric(
      comp2
    ),
    
    Sex = standardize_sex(
      Sex
    ),
    
    Site = stringr::str_to_upper(
      trimws(
        as.character(Site)
      )
    ),
    
    Maturity = standardize_maturity(
      Maturity
    ),
    
    Trial = "All genes"
  )


t3_scores_plot <- t3_scores |>
  dplyr::transmute(
    Sample = trimws(
      as.character(Sample)
    ),
    
    Component1 = as.numeric(
      Component1
    ),
    
    Component2 = as.numeric(
      Component2
    ),
    
    Sex = standardize_sex(
      Sex
    ),
    
    Site = stringr::str_to_upper(
      trimws(
        as.character(Site)
      )
    ),
    
    Maturity = standardize_maturity(
      Maturity
    ),
    
    Trial = "ZP1 excluded"
  )


# ==============================================================================
# 11. SAMPLE AUDITS
# ==============================================================================

if (nrow(t2_scores_plot) != 48) {
  stop(
    "All genes score table contains ",
    nrow(t2_scores_plot),
    " rows instead of 48."
  )
}

if (nrow(t3_scores_plot) != 48) {
  stop(
    "ZP1 excluded score table contains ",
    nrow(t3_scores_plot),
    " rows instead of 48."
  )
}

if (
  !setequal(
    t2_scores_plot$Sample,
    t3_scores_plot$Sample
  )
) {
  
  stop(
    "All genes and ZP1 excluded score tables do not contain the same 48 samples."
  )
}

if (
  any(
    is.na(
      t2_scores_plot$Sex
    )
  ) ||
  any(
    is.na(
      t3_scores_plot$Sex
    )
  )
) {
  
  stop(
    "At least one training sample has an unrecognized sex label."
  )
}


# ==============================================================================
# 12. MODEL SUMMARY VALUES
# ==============================================================================

t2_keepx_comp1 <- as.numeric(
  t2_auc$keepX_comp1[1]
)

t2_keepx_comp2 <- as.numeric(
  t2_auc$keepX_comp2[1]
)

t2_auc_comp1 <- as.numeric(
  t2_auc$AUC_comp1[1]
)

t2_auc_comp2 <- as.numeric(
  t2_auc$AUC_comp2[1]
)

t2_ber_comp1 <- as.numeric(
  t2_auc$BER_perf_comp1[1]
)

t2_ber_comp2 <- as.numeric(
  t2_auc$BER_perf_comp2[1]
)


t3_keepx_comp1 <- t3_keepx |>
  dplyr::filter(
    Component == 1
  ) |>
  dplyr::pull(
    SelectedKeepX
  )

t3_keepx_comp2 <- t3_keepx |>
  dplyr::filter(
    Component == 2
  ) |>
  dplyr::pull(
    SelectedKeepX
  )

if (
  length(t3_keepx_comp1) != 1 ||
  length(t3_keepx_comp2) != 1
) {
  
  stop(
    "Could not extract exactly one keepX value for each ZP1 excluded component."
  )
}


# ==============================================================================
# 13. PANEL A — TRIAL 2 SCORES
# ==============================================================================

panel_a <- ggplot2::ggplot(
  t2_scores_plot,
  ggplot2::aes(
    x = Component1,
    y = Component2,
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
  ggplot2::geom_hline(
    yintercept = 0,
    linewidth = 0.35,
    color = "#B3B3B3"
  ) +
  ggplot2::geom_vline(
    xintercept = 0,
    linewidth = 0.35,
    color = "#B3B3B3"
  ) +
  ggplot2::geom_point(
    size = 3.1,
    stroke = 0.8,
    alpha = 0.92
  ) +
  ggplot2::scale_color_manual(
    values = site_colors,
    drop = FALSE
  ) +
  ggplot2::scale_shape_manual(
    values = sex_shapes,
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
    title = "All genes: supervised structure",
    subtitle = paste0(
      "ZP1 available; keepX = ",
      t2_keepx_comp1,
      ", ",
      t2_keepx_comp2,
      "; full-cohort fit"
    ),
    x = "sPLS-DA component 1",
    y = "sPLS-DA component 2",
    color = "Site",
    shape = "Sex"
  ) +
  theme_manuscript() +
  ggplot2::theme(
    legend.position = "right"
  )


# ==============================================================================
# 14. PANEL B — TRIAL 3 SCORES AND ANIMAL_031_TOKEN
# ==============================================================================

t3_nb32_plot <- t3_nb32_projection |>
  dplyr::transmute(
    Sample = as.character(
      Sample
    ),
    
    Component1 = as.numeric(
      Component1
    ),
    
    Component2 = as.numeric(
      Component2
    ),
    
    PredictedComponent1 = as.character(
      PredictedClass_Component1
    ),
    
    PredictedComponent2 = as.character(
      PredictedClass_Component2
    )
  )

if (nrow(t3_nb32_plot) != 1) {
  stop(
    "Expected exactly one ANIMAL_031_TOKEN projection row for ZP1 excluded."
  )
}


panel_b <- ggplot2::ggplot(
  t3_scores_plot,
  ggplot2::aes(
    x = Component1,
    y = Component2,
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
  ggplot2::geom_hline(
    yintercept = 0,
    linewidth = 0.35,
    color = "#B3B3B3"
  ) +
  ggplot2::geom_vline(
    xintercept = 0,
    linewidth = 0.35,
    color = "#B3B3B3"
  ) +
  ggplot2::geom_point(
    size = 3.1,
    stroke = 0.8,
    alpha = 0.92
  ) +
  ggplot2::geom_point(
    data = t3_nb32_plot,
    ggplot2::aes(
      x = Component1,
      y = Component2
    ),
    inherit.aes = FALSE,
    shape = 8,
    size = 5.2,
    stroke = 1.1,
    color = unname(
      okabe_ito["black"]
    )
  ) +
  ggrepel::geom_label_repel(
    data = t3_nb32_plot,
    ggplot2::aes(
      x = Component1,
      y = Component2,
      label = paste0(
        "ANIMAL_031_TOKEN\n",
        PredictedComponent1,
        " / ",
        PredictedComponent2
      )
    ),
    inherit.aes = FALSE,
    size = 3.1,
    fontface = "bold",
    color = dark_text,
    fill = "white",
    box.padding = 0.45,
    point.padding = 0.45,
    min.segment.length = 0,
    seed = 260731
  ) +
  ggplot2::scale_color_manual(
    values = site_colors,
    drop = FALSE
  ) +
  ggplot2::scale_shape_manual(
    values = sex_shapes,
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
    title = "ZP1 excluded: supervised structure",
    subtitle = paste0(
      "ZP1 excluded before feature selection and tuning; keepX = ",
      t3_keepx_comp1,
      ", ",
      t3_keepx_comp2
    ),
    x = "sPLS-DA component 1",
    y = "sPLS-DA component 2",
    color = "Site",
    shape = "Sex"
  ) +
  theme_manuscript() +
  ggplot2::theme(
    legend.position = "right"
  )


# ==============================================================================
# 15. PREPARE LOADING TABLES
# ==============================================================================

top_genes_per_component <- 10


t2_loadings_plot <- t2_loadings |>
  dplyr::transmute(
    Gene = as.character(
      GeneID
    ),
    
    Component = factor(
      paste0(
        "Component ",
        Component
      ),
      levels = c(
        "Component 1",
        "Component 2"
      )
    ),
    
    Loading = as.numeric(
      Loading
    ),
    
    AbsoluteLoading = as.numeric(
      AbsLoading
    ),
    
    Direction = dplyr::if_else(
      Loading >= 0,
      "Positive",
      "Negative"
    )
  ) |>
  dplyr::group_by(
    Component
  ) |>
  dplyr::slice_max(
    order_by = AbsoluteLoading,
    n = top_genes_per_component,
    with_ties = FALSE
  ) |>
  dplyr::ungroup() |>
  dplyr::mutate(
    Trial = "All genes",
    GeneDisplay = paste(
      Gene,
      Component,
      sep = "___"
    )
  )


t3_loadings_plot <- t3_loadings |>
  dplyr::transmute(
    Gene = as.character(
      Gene
    ),
    
    Component = factor(
      paste0(
        "Component ",
        Component
      ),
      levels = c(
        "Component 1",
        "Component 2"
      )
    ),
    
    Loading = as.numeric(
      Loading
    ),
    
    AbsoluteLoading = as.numeric(
      AbsoluteLoading
    ),
    
    Direction = dplyr::if_else(
      Loading >= 0,
      "Positive",
      "Negative"
    )
  ) |>
  dplyr::group_by(
    Component
  ) |>
  dplyr::slice_max(
    order_by = AbsoluteLoading,
    n = top_genes_per_component,
    with_ties = FALSE
  ) |>
  dplyr::ungroup() |>
  dplyr::mutate(
    Trial = "ZP1 excluded",
    GeneDisplay = paste(
      Gene,
      Component,
      sep = "___"
    )
  )


# ==============================================================================
# 16. PANEL C — TRIAL 2 LOADINGS
# ==============================================================================

panel_c <- ggplot2::ggplot(
  t2_loadings_plot,
  ggplot2::aes(
    x = Loading,
    y = forcats::fct_reorder(
      GeneDisplay,
      Loading
    ),
    fill = Direction
  )
) +
  ggplot2::geom_vline(
    xintercept = 0,
    linewidth = 0.45,
    color = "#555555"
  ) +
  ggplot2::geom_col(
    width = 0.72,
    color = "#222222",
    linewidth = 0.35
  ) +
  ggplot2::facet_wrap(
    facets = ggplot2::vars(
      Component
    ),
    scales = "free_y",
    ncol = 2
  ) +
  ggplot2::scale_y_discrete(
    labels = function(x) {
      stringr::str_remove(
        x,
        "___Component [12]$"
      )
    }
  ) +
  ggplot2::scale_fill_manual(
    values = loading_colors,
    drop = FALSE
  ) +
  ggplot2::labs(
    title = "Leading All genes selected-gene loadings",
    subtitle = paste0(
      "Top ",
      top_genes_per_component,
      " absolute loadings per component"
    ),
    x = "Signed loading",
    y = NULL,
    fill = "Direction"
  ) +
  theme_manuscript() +
  ggplot2::theme(
    legend.position = "bottom",
    axis.text.y = ggplot2::element_text(
      size = 8.3
    )
  )


# ==============================================================================
# 17. PANEL D — TRIAL 3 LOADINGS
# ==============================================================================

panel_d <- ggplot2::ggplot(
  t3_loadings_plot,
  ggplot2::aes(
    x = Loading,
    y = forcats::fct_reorder(
      GeneDisplay,
      Loading
    ),
    fill = Direction
  )
) +
  ggplot2::geom_vline(
    xintercept = 0,
    linewidth = 0.45,
    color = "#555555"
  ) +
  ggplot2::geom_col(
    width = 0.72,
    color = "#222222",
    linewidth = 0.35
  ) +
  ggplot2::facet_wrap(
    facets = ggplot2::vars(
      Component
    ),
    scales = "free_y",
    ncol = 2
  ) +
  ggplot2::scale_y_discrete(
    labels = function(x) {
      stringr::str_remove(
        x,
        "___Component [12]$"
      )
    }
  ) +
  ggplot2::scale_fill_manual(
    values = loading_colors,
    drop = FALSE
  ) +
  ggplot2::labs(
    title = "Leading ZP1 excluded loadings after ZP1 exclusion",
    subtitle = paste0(
      "Top ",
      top_genes_per_component,
      " absolute loadings per component"
    ),
    x = "Signed loading",
    y = NULL,
    fill = "Direction"
  ) +
  theme_manuscript() +
  ggplot2::theme(
    legend.position = "bottom",
    axis.text.y = ggplot2::element_text(
      size = 8.3
    )
  )


# ==============================================================================
# 18. PREPARE GENE-OVERLAP DATA
# ==============================================================================

overlap_counts <- gene_comparison |>
  dplyr::count(
    SelectionStatus,
    name = "N"
  ) |>
  dplyr::mutate(
    SelectionGroup = dplyr::recode(
      SelectionStatus,
      Shared = "Shared",
      Trial2_only = "All genes only",
      Trial3_only = "ZP1 excluded only",
      .default = SelectionStatus
    ),
    
    SelectionGroup = factor(
      SelectionGroup,
      levels = c(
        "Shared",
        "All genes only",
        "ZP1 excluded only"
      )
    )
  ) |>
  dplyr::filter(
    SelectionGroup %in% c(
      "Shared",
      "All genes only",
      "ZP1 excluded only"
    )
  )


get_summary_value <- function(
    metric_pattern
) {
  
  extracted_value <- comparison_summary |>
    dplyr::filter(
      stringr::str_detect(
        Metric,
        stringr::regex(
          metric_pattern,
          ignore_case = TRUE
        )
      )
    ) |>
    dplyr::pull(
      Value
    )
  
  if (length(extracted_value) == 0) {
    return(
      NA_real_
    )
  }
  
  as.numeric(
    extracted_value[1]
  )
}


n_t2_genes <- get_summary_value(
  "^Trial 2 selected genes$"
)

n_t3_genes <- get_summary_value(
  "^Trial 3 selected genes"
)

n_shared_genes <- get_summary_value(
  "^Shared genes$"
)

jaccard_similarity <- get_summary_value(
  "Jaccard"
)

if (
  any(
    is.na(
      c(
        n_t2_genes,
        n_t3_genes,
        n_shared_genes,
        jaccard_similarity
      )
    )
  )
) {
  
  stop(
    "Could not extract all expected gene-overlap summary values."
  )
}


shared_gene_names <- gene_comparison |>
  dplyr::filter(
    SelectionStatus == "Shared"
  ) |>
  dplyr::pull(
    Gene
  ) |>
  sort()


# ==============================================================================
# 19. PANEL E — GENE OVERLAP
# ==============================================================================

panel_e <- ggplot2::ggplot(
  overlap_counts,
  ggplot2::aes(
    x = SelectionGroup,
    y = N,
    fill = SelectionGroup
  )
) +
  ggplot2::geom_col(
    width = 0.68,
    color = "#222222",
    linewidth = 0.5
  ) +
  ggplot2::geom_text(
    ggplot2::aes(
      label = N
    ),
    vjust = -0.4,
    fontface = "bold",
    size = 4
  ) +
  ggplot2::scale_fill_manual(
    values = selection_colors,
    drop = FALSE
  ) +
  ggplot2::scale_y_continuous(
    expand = ggplot2::expansion(
      mult = c(
        0,
        0.16
      )
    )
  ) +
  ggplot2::labs(
    title = "Discovery-gene overlap after ZP1 exclusion",
    subtitle = paste0(
      "All genes = ",
      n_t2_genes,
      "; ZP1 excluded = ",
      n_t3_genes,
      "; Jaccard = ",
      sprintf(
        "%.3f",
        jaccard_similarity
      ),
      "\n",
      stringr::str_wrap(paste0("Shared genes: ",paste(shared_gene_names,collapse=", ")),width=53)
    ),
    x = NULL,
    y = "Number of selected genes",
    fill = NULL
  ) +
  theme_manuscript() +
  ggplot2::theme(
    legend.position = "none",
    axis.text.x = ggplot2::element_text(
      face = "bold"
    )
  )


# ==============================================================================
# 20. PREPARE ANIMAL_031_TOKEN CLASSIFICATION MATRIX
# ==============================================================================

t2_nb32_plot <- t2_nb32_classes |>
  dplyr::transmute(
    Trial = "All genes\nZP1 available",
    
    Distance = dplyr::recode(
      as.character(
        Distance
      ),
      "max.dist" = "Maximum",
      "centroids.dist" = "Centroid",
      "mahalanobis.dist" = "Mahalanobis",
      .default = as.character(
        Distance
      )
    ),
    
    Component = dplyr::recode(
      as.character(
        Component
      ),
      "comp1" = "Component 1",
      "comp2" = "Component 2",
      .default = as.character(
        Component
      )
    ),
    
    PredictedSex = stringr::str_to_title(
      as.character(
        PredictedSex
      )
    )
  )


t3_nb32_plot_matrix <- utils::read.csv(file.path(final_root,"data","repaired_discovery","ANIMAL_031_TOKEN_classes.csv")) |>
  dplyr::filter(Trial=="T3") |>
  dplyr::transmute(Trial="ZP1 excluded\nZP1 excluded",Distance=dplyr::recode(Distance,`max.dist`="Maximum",`centroids.dist`="Centroid",`mahalanobis.dist`="Mahalanobis"),Component=dplyr::recode(Component,comp1="Component 1",comp2="Component 2"),PredictedSex)

nb32_prediction_plot_data <- dplyr::bind_rows(
  t2_nb32_plot,
  t3_nb32_plot_matrix
) |>
  dplyr::mutate(
    PredictedSex = dplyr::case_when(
      PredictedSex %in% c(
        "Female",
        "Male"
      ) ~
        PredictedSex,
      
      TRUE ~
        "Undetermined"
    ),
    
    PredictedSex = factor(
      PredictedSex,
      levels = c(
        "Female",
        "Male",
        "Undetermined"
      )
    ),
    
    Component = factor(
      Component,
      levels = c(
        "Component 1",
        "Component 2"
      )
    ),
    
    Distance = factor(
      Distance,
      levels = c(
        "Maximum",
        "Centroid",
        "Mahalanobis"
      )
    ),
    
    Trial = factor(
      Trial,
      levels = c(
        "All genes\nZP1 available",
        "ZP1 excluded\nZP1 excluded"
      )
    )
  )


# ==============================================================================
# 21. PANEL F — ANIMAL_031_TOKEN CLASSIFICATIONS
# ==============================================================================

panel_f <- ggplot2::ggplot(
  nb32_prediction_plot_data,
  ggplot2::aes(
    x = Component,
    y = Distance
  )
) +
  ggplot2::geom_tile(
    ggplot2::aes(
      fill = PredictedSex
    ),
    color = "white",
    linewidth = 1,
    width = 0.92,
    height = 0.92
  ) +
  ggplot2::geom_point(
    ggplot2::aes(
      shape = PredictedSex
    ),
    size = 4.2,
    color = "#111111",
    fill = "white",
    stroke = 1
  ) +
  ggplot2::geom_text(
    ggplot2::aes(
      label = PredictedSex
    ),
    vjust = -1.25,
    fontface = "bold",
    size = 3.2,
    color = "#111111"
  ) +
  ggplot2::facet_wrap(
    facets = ggplot2::vars(
      Trial
    ),
    ncol = 2
  ) +
  ggplot2::scale_fill_manual(
    values = prediction_colors,
    drop = FALSE
  ) +
  ggplot2::scale_shape_manual(
    values = prediction_shapes,
    drop = FALSE
  ) +
  ggplot2::labs(
    title = "ANIMAL_031_TOKEN: post hoc descriptive projection",
    subtitle = paste0(
      "Post hoc projection only; classification is not a confirmed sex diagnosis\n",
      "Maximum, centroid and Mahalanobis projection rules"
    ),
    x = NULL,
    y = "Classification\ndistance",
    fill = "Projected profile",
    shape = "Projected profile"
  ) +
  theme_manuscript() +
  ggplot2::guides(
    fill = ggplot2::guide_legend(
      nrow = 1,
      byrow = TRUE,
      order = 1
    ),
    shape = ggplot2::guide_legend(
      nrow = 1,
      byrow = TRUE,
      order = 1
    )
  ) +
  ggplot2::theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box = "horizontal",
    legend.spacing.x = grid::unit(
      0.15,
      "cm"
    ),
    axis.text.x = ggplot2::element_text(
      face = "bold",
      size = 8.8
    ),
    axis.text.y = ggplot2::element_text(
      face = "bold",
      size = 8.8
    ),
    axis.title.y = ggplot2::element_text(
      face = "bold",
      lineheight = 0.95,
      margin = ggplot2::margin(
        r = 6
      )
    )
  )


# ==============================================================================
# 22. COMBINE FIGURE
# ==============================================================================

top_row <- panel_a + panel_b +
  patchwork::plot_layout(
    widths = c(
      1,
      1
    ),
    guides = "keep"
  )

middle_row <- panel_c + panel_d +
  patchwork::plot_layout(
    widths = c(
      1,
      1
    ),
    guides = "collect"
  )

bottom_row <- panel_e + panel_f +
  patchwork::plot_layout(
    widths = c(
      0.76,
      1.24
    ),
    guides = "keep"
  )

figure_3 <- top_row / middle_row / bottom_row +
  patchwork::plot_layout(
    heights = c(
      1,
      1.15,
      0.82
    )
  ) +
  patchwork::plot_annotation(
    tag_levels = "A",
    title = "sPLS-DA structure and gene selection with and without ZP1",
    subtitle = paste0(
      "Supervised sPLS-DA of 48 wild ",
      "Crocodylus moreletii individuals with known sex"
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
# 23. SAVE PANEL DATA
# ==============================================================================

utils::write.csv(
  t2_scores_plot,
  file.path(
    output_dir,
    "Figure3_panelA_T2_scores.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  t3_scores_plot,
  file.path(
    output_dir,
    "Figure3_panelB_T3_scores_without_ZP1.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  t3_nb32_plot,
  file.path(
    output_dir,
    "Figure3_panelB_ANIMAL_031_TOKEN_T3_projection.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  t2_loadings_plot,
  file.path(
    output_dir,
    "Figure3_panelC_T2_top_loadings.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  t3_loadings_plot,
  file.path(
    output_dir,
    "Figure3_panelD_T3_top_loadings_without_ZP1.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  overlap_counts,
  file.path(
    output_dir,
    "Figure3_panelE_gene_overlap_counts.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  gene_comparison,
  file.path(
    output_dir,
    "Figure3_panelE_gene_comparison_complete.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  nb32_prediction_plot_data,
  file.path(
    output_dir,
    "Figure3_panelF_ANIMAL_031_TOKEN_classification_matrix.csv"
  ),
  row.names = FALSE
)


# ==============================================================================
# 24. SAVE FIGURE
# ==============================================================================

pdf_file <- file.path(
  output_dir,
  "Figure3_sPLSDA_T2_vs_T3_ANIMAL_031_TOKEN.pdf"
)

png_file <- file.path(
  output_dir,
  "Figure3_sPLSDA_T2_vs_T3_ANIMAL_031_TOKEN.png"
)

tiff_file <- file.path(
  output_dir,
  "Figure3_sPLSDA_T2_vs_T3_ANIMAL_031_TOKEN.tiff"
)

ggplot2::ggsave(
  filename = pdf_file,
  plot = figure_3,
  width = figure_width_in,
  height = figure_height_in,
  units = "in",
  device = grDevices::cairo_pdf,
  limitsize = FALSE
)

ggplot2::ggsave(
  filename = png_file,
  plot = figure_3,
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
    "Figure3_sPLSDA_T2_vs_T3_ANIMAL_031_TOKEN.svg"
  )
  
  ggplot2::ggsave(
    filename = svg_file,
    plot = figure_3,
    width = figure_width_in,
    height = figure_height_in,
    units = "in",
    device = svglite::svglite,
    bg = "white",
    limitsize = FALSE
  )
}


# ==============================================================================
# 25. SAVE AUDIT SUMMARY
# ==============================================================================

figure3_audit <- data.frame(
  Metric = c(
    "All genes samples",
    "ZP1 excluded samples",
    "All genes selected genes",
    "ZP1 excluded selected genes without ZP1",
    "Shared selected genes",
    "Gene-level Jaccard similarity",
    "All genes keepX component 1",
    "All genes keepX component 2",
    "ZP1 excluded keepX component 1",
    "ZP1 excluded keepX component 2",
    "All genes AUC component 1",
    "All genes AUC component 2",
    "All genes BER component 1",
    "All genes BER component 2"
  ),
  
  Value = c(
    nrow(
      t2_scores_plot
    ),
    nrow(
      t3_scores_plot
    ),
    n_t2_genes,
    n_t3_genes,
    n_shared_genes,
    jaccard_similarity,
    t2_keepx_comp1,
    t2_keepx_comp2,
    t3_keepx_comp1,
    t3_keepx_comp2,
    t2_auc_comp1,
    t2_auc_comp2,
    t2_ber_comp1,
    t2_ber_comp2
  ),
  
  stringsAsFactors = FALSE
)

utils::write.csv(
  figure3_audit,
  file.path(
    output_dir,
    "Figure3_analysis_audit.csv"
  ),
  row.names = FALSE
)


# ==============================================================================
# 26. SAVE SESSION INFORMATION
# ==============================================================================

capture.output(
  sessionInfo(),
  file = file.path(
    output_dir,
    "sessionInfo_Figure3.txt"
  )
)


# ==============================================================================
# 27. DISPLAY AND COMPLETION MESSAGE
# ==============================================================================

print(
  figure_3
)

message("")
message("Figure 3 completed.")
message("All genes samples: ", nrow(t2_scores_plot))
message("ZP1 excluded samples: ", nrow(t3_scores_plot))
message("All genes selected genes: ", n_t2_genes)
message("ZP1 excluded selected genes: ", n_t3_genes)
message("Shared genes: ", n_shared_genes)
message(
  "Gene-level Jaccard similarity: ",
  sprintf(
    "%.3f",
    jaccard_similarity
  )
)
message("ANIMAL_031_TOKEN ZP1 excluded component 1: ", t3_nb32_plot$PredictedComponent1)
message("ANIMAL_031_TOKEN ZP1 excluded component 2: ", t3_nb32_plot$PredictedComponent2)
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