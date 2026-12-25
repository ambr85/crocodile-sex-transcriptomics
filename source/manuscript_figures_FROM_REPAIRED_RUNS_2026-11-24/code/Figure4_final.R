# RESULTS RECONCILIATION: A-D retain the descriptive reference; E-F are replaced by code/figure4_repaired_results.R.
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
# Figure4_WGCNA_ssGSEA_functional_context.R
#
# SexBaseline Paper 1
#
# FIGURE 4
# A. Candidate WGCNA module associations with Sex and sPLS-DA axes
# B. Candidate module–axis correlation strength
# C. Trial 2 category-level ssGSEA associations
# D. Trial 3 category-level ssGSEA associations after ZP1 exclusion
# E. Persistence of nominal category–axis associations across trials
# F. Functional overlap of WGCNA module enrichment between trials
#
# PRIMARY COHORT
# - 48 wild Crocodylus moreletii individuals with known sex
# - ANIMAL_031_TOKEN excluded from network construction and all inferential testing
#
# IMPORTANT INTERPRETATION
# - WGCNA module associations with sPLS-DA axes are integrative and descriptive.
# - They are not independent validation because both analyses use the same cohort.
# - Trial 2 and Trial 3 latent-component signs and absolute coordinates must not
#   be compared as if they belonged to the same mathematical coordinate system.
# - Cross-trial comparison therefore emphasizes persistence of functional
#   categories and enrichment overlap, rather than direct subtraction of betas.
#
# ACCESSIBILITY
# - Diverging color scale centered at zero
# - Numerical values and significance symbols printed inside cells
# - No conclusion depends exclusively on color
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

output_dir <- file.path(final_root,"figures","Figure4")

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ==============================================================================
# 4. RECURSIVE FILE SEARCH
# ==============================================================================

find_file_recursive <- function(
    search_dirs,
    filename_pattern,
    description
) {
  
  valid_dirs <- unique(
    search_dirs[
      dir.exists(
        search_dirs
      )
    ]
  )
  
  if (length(valid_dirs) == 0) {
    
    stop(
      "No valid search directory exists for: ",
      description
    )
  }
  
  matching_files <- unlist(
    lapply(
      valid_dirs,
      function(search_dir) {
        
        list.files(
          path = search_dir,
          pattern = filename_pattern,
          recursive = TRUE,
          full.names = TRUE,
          ignore.case = TRUE
        )
      }
    ),
    use.names = FALSE
  )
  
  matching_files <- unique(
    matching_files[
      file.exists(
        matching_files
      )
    ]
  )
  
  if (length(matching_files) == 0) {
    
    stop(
      paste0(
        "Could not find ",
        description,
        ".\n\nPattern:\n",
        filename_pattern,
        "\n\nDirectories searched:\n",
        paste(
          valid_dirs,
          collapse = "\n"
        )
      )
    )
  }
  
  # Prefer a file without download suffixes such as "(1)".
  matching_files <- matching_files[
    order(
      stringr::str_detect(
        basename(
          matching_files
        ),
        "\\([0-9]+\\)"
      ),
      nchar(
        matching_files
      )
    )
  ]
  
  selected_file <- matching_files[1]
  
  message("")
  message(description, ":")
  message(selected_file)
  
  if (length(matching_files) > 1) {
    
    message(
      "Additional matching files were found; the preferred match was selected."
    )
  }
  
  selected_file
}


# ==============================================================================
# 5. LOCATE INPUT FILES
# ==============================================================================

input_dir <- file.path(final_root,"data","repaired_discovery")
wgcna_t2 <- readRDS(file.path(input_dir,"wgcna.rds"))
ssgsea_t2 <- readRDS(file.path(input_dir,"T2_ssgsea.rds"))
ssgsea_t3 <- readRDS(file.path(input_dir,"T3_ssgsea.rds"))

# 7. OBJECT AUDIT
# ==============================================================================

required_wgcna_elements <- c(
  "module_trait_long",
  "candidate_axis_associations",
  "candidate_modules",
  "module_interpretative_summary",
  "module_assignments",
  "go_enrichment",
  "kegg_enrichment",
  "selected_power",
  "parameters"
)

required_ssgsea_elements <- c(
  "metadata",
  "axis_adjusted_results",
  "category_scores",
  "candidate_axis_categories",
  "parameters"
)

audit_list_elements <- function(
    object,
    required_elements,
    object_name
) {
  
  missing_elements <- setdiff(
    required_elements,
    names(
      object
    )
  )
  
  if (length(missing_elements) > 0) {
    
    stop(
      object_name,
      " is missing these expected elements: ",
      paste(
        missing_elements,
        collapse = ", "
      )
    )
  }
}

audit_list_elements(
  object = wgcna_t2,
  required_elements = required_wgcna_elements,
  object_name = "All genes WGCNA object"
)

audit_list_elements(
  object = ssgsea_t2,
  required_elements = required_ssgsea_elements,
  object_name = "All genes ssGSEA object"
)

audit_list_elements(
  object = ssgsea_t3,
  required_elements = required_ssgsea_elements,
  object_name = "ZP1 excluded ssGSEA object"
)


# ==============================================================================
# 8. EXTRACT CORE TABLES
# ==============================================================================

module_trait_long <- as.data.frame(
  wgcna_t2[["module_trait_long"]]
)

candidate_axis_associations <- as.data.frame(
  wgcna_t2[["candidate_axis_associations"]]
)

candidate_modules <- as.data.frame(
  wgcna_t2[["candidate_modules"]]
)

module_interpretative_summary <- as.data.frame(
  wgcna_t2[["module_interpretative_summary"]]
)

t2_axis_results <- as.data.frame(
  ssgsea_t2[["axis_adjusted_results"]]
)

t3_axis_results <- as.data.frame(
  ssgsea_t3[["axis_adjusted_results"]]
)


# ==============================================================================
# 9. COLUMN AUDIT
# ==============================================================================

audit_columns <- function(
    data_object,
    required_columns,
    object_name
) {
  
  missing_columns <- setdiff(
    required_columns,
    colnames(
      data_object
    )
  )
  
  if (length(missing_columns) > 0) {
    
    stop(
      object_name,
      " is missing these columns: ",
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
  data_object = module_trait_long,
  required_columns = c(
    "Module",
    "Trait",
    "Correlation",
    "Pvalue",
    "FDR_within_trait",
    "FDR_global",
    "ModuleColor",
    "ModuleSize"
  ),
  object_name = "WGCNA module-trait table"
)

audit_columns(
  data_object = candidate_axis_associations,
  required_columns = c(
    "Module",
    "Trait",
    "Correlation",
    "Pvalue",
    "FDR_within_trait",
    "FDR_global",
    "ModuleColor",
    "ModuleSize"
  ),
  object_name = "WGCNA candidate-axis associations"
)

audit_columns(
  data_object = candidate_modules,
  required_columns = c(
    "Module",
    "ModuleColor",
    "ModuleSize"
  ),
  object_name = "WGCNA candidate modules"
)

audit_columns(
  data_object = t2_axis_results,
  required_columns = c(
    "Category",
    "Predictor",
    "StandardizedBeta",
    "Pvalue",
    "FDRWithinAxis",
    "CategoryLabel"
  ),
  object_name = "All genes ssGSEA axis results"
)

audit_columns(
  data_object = t3_axis_results,
  required_columns = c(
    "Category",
    "Predictor",
    "StandardizedBeta",
    "Pvalue",
    "FDRWithinAxis",
    "CategoryLabel"
  ),
  object_name = "ZP1 excluded ssGSEA axis results"
)

# 10. GENERAL AUDIT OF ANALYSIS PARAMETERS
# ==============================================================================

n_wgcna_samples <- wgcna_t2[["parameters"]][["samples"]]
n_wgcna_genes <- wgcna_t2[["parameters"]][["genes"]]
selected_power <- wgcna_t2[["selected_power"]]
network_type <- wgcna_t2[["parameters"]][["network_type"]]
correlation_method <- wgcna_t2[["parameters"]][["correlation"]]
number_of_blocks <- wgcna_t2[["parameters"]][["number_of_blocks"]]

if (n_wgcna_samples != 48) {
  
  stop(
    "Expected 48 samples in the WGCNA object, but found ",
    n_wgcna_samples,
    "."
  )
}

if (n_wgcna_genes != 14795) {
  
  warning(
    "The WGCNA object contains ",
    n_wgcna_genes,
    " genes rather than the expected 14,795."
  )
}


# ==============================================================================
# 11. COLORBLIND-FRIENDLY PALETTE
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

negative_color <- unname(
  okabe_ito["blue"]
)

zero_color <- "#F5F5F5"

positive_color <- unname(
  okabe_ito["vermillion"]
)

trial_colors <- c(
  `All genes` = unname(
    okabe_ito["blue"]
  ),
  `ZP1 excluded` = unname(
    okabe_ito["vermillion"]
  )
)

persistence_colors <- c(
  `Significant in both` = unname(
    okabe_ito["bluish_green"]
  ),
  `All genes only` = unname(
    okabe_ito["blue"]
  ),
  `ZP1 excluded only` = unname(
    okabe_ito["vermillion"]
  ),
  `Not nominally significant` = "#BDBDBD"
)

overlap_colors <- c(
  Shared = unname(
    okabe_ito["bluish_green"]
  ),
  `All genes only` = unname(
    okabe_ito["blue"]
  ),
  `ZP1 excluded only` = unname(
    okabe_ito["vermillion"]
  )
)

dark_text <- "#1A1A1A"

base_font_size <- 10.5

figure_width_in <- 15
figure_height_in <- 13.5


# ==============================================================================
# 12. MANUSCRIPT THEME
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
# 13. HELPER FUNCTIONS
# ==============================================================================

significance_symbol <- function(
    pvalue,
    fdr
) {
  
  dplyr::case_when(
    !is.na(fdr) &
      fdr < 0.05 ~
      "***",
    
    !is.na(fdr) &
      fdr < 0.10 ~
      "**",
    
    !is.na(pvalue) &
      pvalue < 0.05 ~
      "*",
    
    TRUE ~
      ""
  )
}


clean_category_label <- function(x) {
  
  dplyr::recode(
    as.character(
      x
    ),
    
    "Sex / Reproduction / Hormone" =
      "Sex / hormone",
    
    "ECM / Collagen / Adhesion" =
      "ECM / adhesion",
    
    "Epidermis / Keratin / Barrier" =
      "Epidermis / barrier",
    
    "Vasculature / Angiogenesis" =
      "Vasculature",
    
    "Lipid / Metabolic / Adipocytokine" =
      "Lipid metabolism",
    
    "Immune / Inflammatory" =
      "Immune / inflammatory",
    
    "Oxidative Stress" =
      "Oxidative stress",
    
    "Xenobiotic / Detox" =
      "Xenobiotic detox",
    
    "Cell State / Apoptosis / Proliferation" =
      "Cell state",
    
    "RNA / Chromatin / Translation" =
      "RNA / chromatin",
    
    .default = as.character(
      x
    )
  )
}


clean_trait_label <- function(x) {
  
  dplyr::recode(
    as.character(x),
    Sex_Male = "Sex\n(Male)",
    sPLSDA_comp1 = "sPLS-DA\ncomponent 1",
    sPLSDA_comp2 = "sPLS-DA\ncomponent 2",
    T3_sPLSDA_comp1 = "sPLS-DA\ncomponent 1",
    T3_sPLSDA_comp2 = "sPLS-DA\ncomponent 2",
    .default = as.character(x)
  )
}


# ==============================================================================
# 14. PANEL A DATA — MODULE-TRAIT HEATMAP
# ==============================================================================

candidate_module_names <- candidate_modules |>
  dplyr::filter(
    Module != "ME0"
  ) |>
  dplyr::pull(
    Module
  ) |>
  unique()


panel_a_data <- module_trait_long |>
  dplyr::filter(
    Module %in% candidate_module_names,
    Trait %in% c(
      "Sex_Male",
      "sPLSDA_comp1",
      "sPLSDA_comp2"
    )
  ) |>
  dplyr::mutate(
    TraitLabel = clean_trait_label(
      Trait
    ),
    
    Significance = significance_symbol(
      pvalue = Pvalue,
      fdr = FDR_within_trait
    ),
    
    CellLabel = paste0(
      sprintf(
        "%.2f",
        Correlation
      ),
      Significance
    ),
    
    ModuleLabelPlot = paste0(
      Module,
      " (n=",
      ModuleSize,
      ")"
    )
  )


module_order <- panel_a_data |>
  dplyr::filter(
    Trait == "sPLSDA_comp1"
  ) |>
  dplyr::arrange(
    Correlation
  ) |>
  dplyr::pull(
    ModuleLabelPlot
  )


panel_a_data <- panel_a_data |>
  dplyr::mutate(
    ModuleLabelPlot = factor(
      ModuleLabelPlot,
      levels = module_order
    ),
    
    TraitLabel = factor(
      TraitLabel,
      levels = c(
        "Sex\n(Male)",
        "sPLS-DA\ncomponent 1",
        "sPLS-DA\ncomponent 2"
      )
    )
  )


# ==============================================================================
# 15. PANEL A — WGCNA MODULE-TRAIT HEATMAP
# ==============================================================================

panel_a <- ggplot2::ggplot(
  panel_a_data,
  ggplot2::aes(
    x = TraitLabel,
    y = ModuleLabelPlot,
    fill = Correlation
  )
) +
  ggplot2::geom_tile(
    color = "white",
    linewidth = 0.75
  ) +
  ggplot2::geom_text(
    ggplot2::aes(
      label = CellLabel
    ),
    size = 3.1,
    fontface = "bold",
    color = dark_text
  ) +
  ggplot2::scale_fill_gradient2(
    low = negative_color,
    mid = zero_color,
    high = positive_color,
    midpoint = 0,
    limits = c(
      -1,
      1
    ),
    name = "Correlation"
  ) +
  ggplot2::labs(
    title = "Module associations with sPLS-DA axes",
    subtitle = paste0(
      "Signed bicor network; ",
      n_wgcna_genes,
      " genes; power ",
      selected_power,
      "\n",
      "*** FDR < 0.05; ** FDR < 0.10; * nominal P < 0.05"
    ),
    x = NULL,
    y = "Candidate module"
  ) +
  theme_manuscript() +
  ggplot2::theme(
    legend.position = "bottom",
    axis.text.x = ggplot2::element_text(
      face = "bold"
    ),
    axis.text.y = ggplot2::element_text(
      size = 7.7
    )
  )


# ==============================================================================
# 16. PANEL B DATA — CANDIDATE MODULE-AXIS ASSOCIATIONS
# ==============================================================================

panel_b_data <- candidate_axis_associations |>
  dplyr::filter(
    Trait %in% c(
      "sPLSDA_comp1",
      "sPLSDA_comp2"
    ),
    Module != "ME0"
  ) |>
  dplyr::mutate(
    TraitLabel = clean_trait_label(
      Trait
    ),
    
    Significance = significance_symbol(
      pvalue = Pvalue,
      fdr = FDR_within_trait
    ),
    
    NegativeLog10FDR = -log10(
      pmax(
        FDR_within_trait,
        .Machine$double.xmin
      )
    ),
    
    ModuleLabelPlot = Module
  )


panel_b_module_order <- panel_b_data |>
  dplyr::group_by(
    ModuleLabelPlot
  ) |>
  dplyr::summarise(
    MaximumAbsoluteCorrelation = max(
      abs(
        Correlation
      ),
      na.rm = TRUE
    ),
    .groups = "drop"
  ) |>
  dplyr::arrange(
    MaximumAbsoluteCorrelation
  ) |>
  dplyr::pull(
    ModuleLabelPlot
  )


panel_b_data <- panel_b_data |>
  dplyr::mutate(
    ModuleLabelPlot = factor(
      ModuleLabelPlot,
      levels = panel_b_module_order
    )
  )


# ==============================================================================
# 17. PANEL B — MODULE-AXIS ASSOCIATION DOT PLOT
# ==============================================================================

panel_b <- ggplot2::ggplot(
  panel_b_data,
  ggplot2::aes(
    x = Correlation,
    y = ModuleLabelPlot
  )
) +
  ggplot2::geom_vline(
    xintercept = 0,
    color = "#777777",
    linewidth = 0.45,
    linetype = "dashed"
  ) +
  ggplot2::geom_segment(
    ggplot2::aes(
      x = 0,
      xend = Correlation,
      y = ModuleLabelPlot,
      yend = ModuleLabelPlot
    ),
    color = "#999999",
    linewidth = 0.55
  ) +
  ggplot2::geom_point(
    ggplot2::aes(
      fill = Correlation,
      size = NegativeLog10FDR
    ),
    shape = 21,
    color = "#222222",
    stroke = 0.55
  ) +
  ggplot2::geom_text(
    ggplot2::aes(
      label = Significance
    ),
    nudge_y = 0.22,
    fontface = "bold",
    size = 3.2
  ) +
  ggplot2::facet_wrap(
    facets = ggplot2::vars(
      TraitLabel
    ),
    ncol = 2
  ) +
  ggplot2::scale_fill_gradient2(
    low = negative_color,
    mid = zero_color,
    high = positive_color,
    midpoint = 0,
    limits = c(
      -0.7,
      0.7
    ),
    name = "Correlation"
  ) +
  ggplot2::scale_size_continuous(
    range = c(
      2.5,
      7
    ),
    name = expression(
      -log[10] *
        " FDR"
    )
  ) +
  ggplot2::scale_x_continuous(
    limits = c(
      -0.75,
      0.75
    ),
    breaks = seq(
      -0.6,
      0.6,
      by = 0.3
    )
  ) +
  ggplot2::labs(
    title = "Module associations span both sPLS-DA components",
    subtitle = paste0(
      "Candidate threshold: |r| ≥ 0.30 and nominal P < 0.05\n",
      "Associations are descriptive and not independent validation"
    ),
    x = "Module–component correlation",
    y = NULL
  ) +
  theme_manuscript() +
  ggplot2::theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    panel.spacing.x = grid::unit(
      0.65,
      "cm"
    ),
    axis.text.y = ggplot2::element_text(
      size = 8.2,
      face = "bold"
    ),
    strip.text = ggplot2::element_text(
      face = "bold",
      size = 9
    )
  )


# ==============================================================================
# 18. STANDARDIZE ssGSEA AXIS TABLES
# ==============================================================================

prepare_axis_results <- function(
    axis_results,
    trial_label
) {
  
  axis_results |>
    dplyr::transmute(
      Category = as.character(
        Category
      ),
      
      CategoryLabel = as.character(
        CategoryLabel
      ),
      
      PredictorOriginal = as.character(
        Predictor
      ),
      
      ComponentNumber = dplyr::case_when(
        stringr::str_detect(
          PredictorOriginal,
          "comp1$"
        ) ~
          1L,
        
        stringr::str_detect(
          PredictorOriginal,
          "comp2$"
        ) ~
          2L,
        
        TRUE ~
          NA_integer_
      ),
      
      ComponentLabel = factor(
        paste0(
          "Component ",
          ComponentNumber
        ),
        levels = c(
          "Component 1",
          "Component 2"
        )
      ),
      
      StandardizedBeta = as.numeric(
        StandardizedBeta
      ),
      
      Pvalue = as.numeric(
        Pvalue
      ),
      
      FDRWithinAxis = as.numeric(
        FDRWithinAxis
      ),
      
      Significance = significance_symbol(
        pvalue = Pvalue,
        fdr = FDRWithinAxis
      ),
      
      Trial = trial_label
    ) |>
    dplyr::filter(
      !is.na(
        ComponentNumber
      )
    )
}


t2_axis_plot_data <- prepare_axis_results(
  axis_results = t2_axis_results,
  trial_label = "All genes"
)

t3_axis_plot_data <- prepare_axis_results(
  axis_results = t3_axis_results,
  trial_label = "ZP1 excluded"
)


# ==============================================================================
# 19. COMMON CATEGORY ORDER
# ==============================================================================

category_order <- t2_axis_plot_data |>
  dplyr::filter(
    ComponentNumber == 1
  ) |>
  dplyr::arrange(
    StandardizedBeta
  ) |>
  dplyr::pull(
    CategoryLabel
  )


t2_axis_plot_data <- t2_axis_plot_data |>
  dplyr::mutate(
    CategoryLabelPlot = factor(
      clean_category_label(
        CategoryLabel
      ),
      levels = clean_category_label(
        category_order
      )
    ),
    
    CellLabel = paste0(
      sprintf(
        "%.2f",
        StandardizedBeta
      ),
      Significance
    )
  )


t3_axis_plot_data <- t3_axis_plot_data |>
  dplyr::mutate(
    CategoryLabelPlot = factor(
      clean_category_label(
        CategoryLabel
      ),
      levels = clean_category_label(
        category_order
      )
    ),
    
    CellLabel = paste0(
      sprintf(
        "%.2f",
        StandardizedBeta
      ),
      Significance
    )
  )


ssgsea_beta_limit <- max(
  abs(
    c(
      t2_axis_plot_data$StandardizedBeta,
      t3_axis_plot_data$StandardizedBeta
    )
  ),
  na.rm = TRUE
)

ssgsea_beta_limit <- ceiling(
  ssgsea_beta_limit * 10
) / 10


# ==============================================================================
# 20. PANEL C — TRIAL 2 ssGSEA
# ==============================================================================

panel_c <- ggplot2::ggplot(
  t2_axis_plot_data,
  ggplot2::aes(
    x = ComponentLabel,
    y = CategoryLabelPlot,
    fill = StandardizedBeta
  )
) +
  ggplot2::geom_tile(
    color = "white",
    linewidth = 0.8
  ) +
  ggplot2::geom_text(
    ggplot2::aes(
      label = CellLabel
    ),
    size = 3.15,
    fontface = "bold",
    color = dark_text
  ) +
  ggplot2::scale_fill_gradient2(
    low = negative_color,
    mid = zero_color,
    high = positive_color,
    midpoint = 0,
    limits = c(
      -ssgsea_beta_limit,
      ssgsea_beta_limit
    ),
    name = "Standardized\nβ"
  ) +
  ggplot2::labs(
    title = "All genes functional context",
    subtitle = paste0(
      "Category-level ssGSEA association adjusted for Site\n",
      "*** FDR < 0.05; ** FDR < 0.10; * nominal P < 0.05"
    ),
    x = NULL,
    y = NULL
  ) +
  theme_manuscript() +
  ggplot2::theme(
    legend.position = "bottom",
    axis.text.x = ggplot2::element_text(
      face = "bold"
    ),
    axis.text.y = ggplot2::element_text(
      size = 7.8
    )
  )


# ==============================================================================
# 21. PANEL D — TRIAL 3 ssGSEA WITHOUT ZP1
# ==============================================================================

panel_d <- ggplot2::ggplot(
  t3_axis_plot_data,
  ggplot2::aes(
    x = ComponentLabel,
    y = CategoryLabelPlot,
    fill = StandardizedBeta
  )
) +
  ggplot2::geom_tile(
    color = "white",
    linewidth = 0.8
  ) +
  ggplot2::geom_text(
    ggplot2::aes(
      label = CellLabel
    ),
    size = 3.15,
    fontface = "bold",
    color = dark_text
  ) +
  ggplot2::scale_fill_gradient2(
    low = negative_color,
    mid = zero_color,
    high = positive_color,
    midpoint = 0,
    limits = c(
      -ssgsea_beta_limit,
      ssgsea_beta_limit
    ),
    name = "Standardized\nβ"
  ) +
  ggplot2::labs(
    title = "ZP1 excluded functional context",
    subtitle = paste0(
      "Category-level ssGSEA association adjusted for Site\n",
      "Components are interpreted within ZP1 excluded, not as All genes coordinates"
    ),
    x = NULL,
    y = NULL
  ) +
  theme_manuscript() +
  ggplot2::theme(
    legend.position = "bottom",
    axis.text.x = ggplot2::element_text(
      face = "bold"
    ),
    axis.text.y = ggplot2::element_text(
      size = 7.8
    )
  )


# ==============================================================================
# 26. COMBINE FIGURE
# ==============================================================================

source(file.path(final_root,"code","figure4_repaired_results.R"))

top_row <- panel_a + panel_b +
  patchwork::plot_layout(
    widths = c(
      0.98,
      1.02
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
      1.08,
      1.02
    ),
    guides = "keep"
  )


figure_4 <- top_row / middle_row / bottom_row +
  patchwork::plot_layout(
    heights = c(
      1.18,
      1,
      1.12
    )
  ) +
  patchwork::plot_annotation(
    tag_levels = "A",
    title = "Network context and functions of predictive gene candidates",
    subtitle = paste0(
      "A-D: full-cohort network and sPLS-DA axes in ",
      "Crocodylus moreletii; E-F: predictive-gene functional context"
    ),
    caption = paste0("A-D use the full-cohort network and expression; predictive outer/inner training-fold networks are separate.\n",
      "WGCNA module–axis associations are descriptive and integrative, ",
      "not independent validation.\n",
      "E documents adult final-panel functions without an FDR filter. F summarizes all 14 completed predictive-gene report contexts; none passes FDR < 0.05."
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
      
      plot.caption = ggplot2::element_text(
        size = 8.5,
        color = "#444444",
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
# 27. SAVE PANEL DATA
# ==============================================================================

utils::write.csv(
  panel_a_data,
  file.path(
    output_dir,
    "Figure4_panelA_module_trait_heatmap_data.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  panel_b_data,
  file.path(
    output_dir,
    "Figure4_panelB_candidate_module_axis_associations.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  t2_axis_plot_data,
  file.path(
    output_dir,
    "Figure4_panelC_T2_ssGSEA_axis_results.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  t3_axis_plot_data,
  file.path(
    output_dir,
    "Figure4_panelD_T3_ssGSEA_axis_results_without_ZP1.csv"
  ),
  row.names = FALSE
)

utils::write.csv(data.frame(TrainingAnimals=n_wgcna_samples,NetworkGenes=n_wgcna_genes,Power=selected_power,CandidateModules=nrow(candidate_modules),CandidateAssociations=nrow(candidate_axis_associations),Source="runs/final48_v2 saved final network and exactly replayed discovery"),file.path(output_dir,"Figure4_analysis_audit.csv"),row.names=FALSE)

# 29. SAVE INDIVIDUAL PANELS
# ==============================================================================

panel_list <- list(
  A_module_trait_heatmap = panel_a,
  B_module_axis_associations = panel_b,
  C_T2_ssGSEA = panel_c,
  D_T3_ssGSEA_without_ZP1 = panel_d,
  E_repaired_adult_functions = panel_e,
  F_repaired_enrichment_summary = panel_f
)

for (panel_name in names(panel_list)) {
  
  ggplot2::ggsave(
    filename = file.path(
      output_dir,
      paste0(
        "Figure4_",
        panel_name,
        ".pdf"
      )
    ),
    plot = panel_list[[panel_name]],
    width = 7.2,
    height = 6.2,
    units = "in",
    device = grDevices::cairo_pdf,
    limitsize = FALSE
  )
}


# ==============================================================================
# 30. SAVE COMPLETE FIGURE
# ==============================================================================

pdf_file <- file.path(
  output_dir,
  "Figure4_WGCNA_ssGSEA_functional_context.pdf"
)

png_file <- file.path(
  output_dir,
  "Figure4_WGCNA_ssGSEA_functional_context.png"
)

tiff_file <- file.path(
  output_dir,
  "Figure4_WGCNA_ssGSEA_functional_context.tiff"
)


ggplot2::ggsave(
  filename = pdf_file,
  plot = figure_4,
  width = figure_width_in,
  height = figure_height_in,
  units = "in",
  device = grDevices::cairo_pdf,
  limitsize = FALSE
)

ggplot2::ggsave(
  filename = png_file,
  plot = figure_4,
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
    "Figure4_WGCNA_ssGSEA_functional_context.svg"
  )
  
  ggplot2::ggsave(
    filename = svg_file,
    plot = figure_4,
    width = figure_width_in,
    height = figure_height_in,
    units = "in",
    device = svglite::svglite,
    bg = "white",
    limitsize = FALSE
  )
}


# ==============================================================================
# 31. SAVE SESSION INFORMATION
# ==============================================================================

capture.output(
  sessionInfo(),
  file = file.path(
    output_dir,
    "sessionInfo_Figure4.txt"
  )
)


# ==============================================================================
# 32. DISPLAY FIGURE AND COMPLETION MESSAGE
# ==============================================================================

print(
  figure_4
)

message("")
message("Figure 4 completed.")
message("WGCNA samples: ", n_wgcna_samples)
message("WGCNA genes: ", n_wgcna_genes)
message("WGCNA blocks: ", number_of_blocks)
message("Network type: ", network_type)
message("Correlation method: ", correlation_method)
message("Selected power: ", selected_power)
message("Candidate modules: ", nrow(candidate_modules))
message(
  "Candidate module-axis associations: ",
  nrow(candidate_axis_associations)
)
message("E-F use the repaired predictive-gene reports, separate from final-fit network/axis context.")
