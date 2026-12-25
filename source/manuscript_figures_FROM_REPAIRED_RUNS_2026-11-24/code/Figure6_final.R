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
# Figure6_transportability_and_juvenile_feasibility.R
#
# SexBaseline Paper 1
#
# FIGURE 6
#
# A. Captive projections across all wild-trained models
# B. Captive transportability compared with an always-female baseline
# C. Transfer of existing models to known-sex juveniles
# D. Juvenile-specific nested LOOCV predictions and performance
# E. Juvenile feature stability in glmnet and sPLS-DA
# F. Overlap of stable feature sets
#
# ANALYSES KEPT DISTINCT
#
# Step 06:
#   Wild-trained models projected onto five captive known-sex individuals.
#
# Step 07A:
#   Existing all-known-sex and mature-trained models evaluated in juveniles.
#
# Step 07B:
#   New models trained exclusively in eleven known-sex juveniles.
#   glmnet: nested LOOCV.
#   sPLS-DA: repeated stratified subsampling stability.
#
# IMPORTANT
# - Trial 2 = ZP1 available.
# - Trial 3 = ZP1 excluded before supervised feature selection.
# - ANIMAL_031_TOKEN is not included in this figure.
# - Data, metrics and analyses are unchanged.
# - Revisions in this script concern formatting only.
# - No [[...]] indexing is split across lines.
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
  "ggtext",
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
# 3. Panel inputs from the completed model runs and reporting tables.
output_dir <- file.path(final_root,"figures","Figure6")
dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
captive_projection_raw <- read_final("figure6_corrected_captive.csv")
names(captive_projection_raw)[names(captive_projection_raw)=="Correct_0_5"] <- "Correct_0.5"
names(captive_projection_raw)[names(captive_projection_raw)=="PredictedSex_0_5"] <- "PredictedSex_0.5"
juvenile_07a_nested_performance_raw <- read_final("figure6_corrected_juvenile_subgroup.csv")
juvenile_07a_transfer_performance_raw <- read_final("figure6_corrected_juvenile_transfer.csv")
juvenile_07b_predictions_raw <- read_final("figure6_corrected_juvenile_refit_predictions.csv")
juvenile_07b_performance_raw <- read_final("figure6_corrected_juvenile_refit_metrics.csv")
# 7. COLUMN AUDIT
# ==============================================================================

audit_columns <- function(
    data_object,
    required_columns,
    object_name
) {
  
  missing_columns <- setdiff(
    required_columns,
    colnames(data_object)
  )
  
  if (length(missing_columns) > 0) {
    stop(
      object_name,
      " is missing these required columns: ",
      paste(
        missing_columns,
        collapse = ", "
      ),
      "\n\nAvailable columns:\n",
      paste(
        colnames(data_object),
        collapse = ", "
      )
    )
  }
}


audit_columns(
  captive_projection_raw,
  c(
    "Trial",
    "Model",
    "Sample",
    "Sex",
    "P_Male",
    "PredictedSex_0.5",
    "Correct_0.5"
  ),
  "Captive projection table"
)

audit_columns(
  juvenile_07a_nested_performance_raw,
  c(
    "Trial",
    "Model",
    "AUC",
    "Accuracy",
    "BalancedAccuracy"
  ),
  "07A nested juvenile performance table"
)

audit_columns(
  juvenile_07a_transfer_performance_raw,
  c(
    "Trial",
    "Model",
    "AUC",
    "Accuracy",
    "BalancedAccuracy"
  ),
  "07A mature-trained transfer table"
)

audit_columns(
  juvenile_07b_predictions_raw,
  c(
    "Trial",
    "Sample",
    "Sex",
    "P_Male",
    "PredictedSex",
    "Correct"
  ),
  "07B juvenile nested prediction table"
)

audit_columns(
  juvenile_07b_performance_raw,
  c(
    "Trial",
    "AUC",
    "Accuracy",
    "BalancedAccuracy",
    "MajorityClassAccuracy"
  ),
  "07B juvenile performance table"
)

# 8. STANDARDIZATION HELPERS
# ==============================================================================

standardize_trial <- function(x) {
  
  factor(
    dplyr::case_when(
      x %in% c(
        "Trial2",
        "Juvenile_T2_ZP1_allowed"
      ) ~
        "All genes",
      
      x %in% c(
        "Trial3",
        "Trial3_without_ZP1",
        "Juvenile_T3_ZP1_excluded"
      ) ~
        "ZP1 excluded",
      
      TRUE ~
        as.character(x)
    ),
    levels = c(
      "All genes",
      "ZP1 excluded"
    )
  )
}


standardize_model <- function(x) {
  
  dplyr::case_when(
    x == "NestedClean_genesOnly" ~
      "Genes only",
    
    x == "NestedClean_genesPlusMaturity" ~
      "Genes + maturity",
    
    x == "NestedClean_genesPlusTLWeight" ~
      "Genes + TL/weight",
    
    x == "AdultOnly_nestedGenesOnly" ~
      "Adults only",
    
    x == "NoJuvenile_nestedGenesOnly" ~
      "Subadults and adults",
    
    TRUE ~
      as.character(x)
  )
}


as_logical_flag <- function(x) {
  
  tolower(trimws(as.character(x))) %in% c("true", "t", "1", "correct")
}


trial_levels <- c(
  "All genes",
  "ZP1 excluded"
)

trial_colors <- c(
  `All genes` = "#0072B2",
  `ZP1 excluded` = "#D55E00"
)

trial_shapes <- c(
  `All genes` = 21,
  `ZP1 excluded` = 24
)


# Colored point/triangle key shown as a second subtitle line in every panel.
trial_key_html <- paste0(
  "<span style='color:#0072B2'><b>●</b></span>",
  "&nbsp;<b>All genes</b>",
  "&nbsp;&nbsp;&nbsp;&nbsp;",
  "<span style='color:#D55E00'><b>▲</b></span>",
  "&nbsp;<b>ZP1 excluded</b>"
)


subtitle_with_trial_key <- function(main_text) {
  
  paste0(
    main_text,
    "<br>",
    trial_key_html
  )
}


dark_text <- "#1A1A1A"

base_font_size <- 12

# Wider than the original sheet, but not excessively wide.
# The plots retain compact proportions inside the larger canvas.
figure_width_in <- 20
figure_height_in <- 17.8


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
        hjust = 0,
        margin = ggplot2::margin(
          b = 3
        )
      ),
      
      plot.subtitle = ggtext::element_markdown(
        size = base_size - 1.0,
        color = "#444444",
        hjust = 0,
        lineheight = 1.12,
        margin = ggplot2::margin(
          b = 9
        )
      ),
      
      axis.title = ggplot2::element_text(
        face = "bold"
      ),
      
      axis.text = ggplot2::element_text(
        color = dark_text
      ),
      
      legend.position = "none",
      
      strip.background = ggplot2::element_rect(
        fill = "#F2F2F2",
        color = "#777777",
        linewidth = 0.5
      ),
      
      strip.text = ggplot2::element_text(
        face = "bold"
      ),
      
      panel.spacing = grid::unit(
        0.65,
        "cm"
      ),
      
      plot.margin = ggplot2::margin(
        t = 9,
        r = 14,
        b = 11,
        l = 10
      )
    )
}


# ==============================================================================
# 10. PANEL A DATA — CAPTIVE PROJECTIONS
# ==============================================================================

model_order <- c(
  "Genes only",
  "Genes + maturity",
  "Genes + TL/weight",
  "Adults only",
  "Subadults and adults"
)

sample_order <- c(
  "ANIMAL_001_TOKEN",
  "ANIMAL_002_TOKEN",
  "ANIMAL_003_TOKEN",
  "ANIMAL_004_TOKEN",
  "ANIMAL_005_TOKEN"
)


captive_plot_data <- captive_projection_raw |>
  dplyr::transmute(
    Trial = standardize_trial(
      Trial
    ),
    
    Model = factor(
      standardize_model(
        Model
      ),
      levels = model_order
    ),
    
    Sample = factor(
      Sample,
      levels = sample_order
    ),
    
    Sex = factor(
      Sex,
      levels = c(
        "Female",
        "Male"
      )
    ),
    
    ProbabilityMale = as.numeric(
      P_Male
    ),
    
    CorrectLogical = as_logical_flag(
      Correct_0.5
    )
  ) |>
  dplyr::mutate(
    Correctness = factor(
      dplyr::if_else(
        CorrectLogical,
        "Correct",
        "Incorrect"
      ),
      levels = c(
        "Correct",
        "Incorrect"
      )
    )
  )


captive_facet_labels <- captive_plot_data |>
  dplyr::distinct(
    Sample,
    Sex
  ) |>
  dplyr::mutate(
    FacetLabel = paste0(
      Sample,
      " (",
      Sex,
      ")"
    )
  )


captive_plot_data <- captive_plot_data |>
  dplyr::left_join(
    captive_facet_labels,
    by = c(
      "Sample",
      "Sex"
    )
  ) |>
  dplyr::mutate(
    FacetLabel = factor(
      FacetLabel,
      levels = captive_facet_labels$FacetLabel
    )
  )


# ==============================================================================
# 11. PANEL A — CAPTIVE INDIVIDUAL PROJECTIONS
# ==============================================================================

panel_a <- ggplot2::ggplot(
  captive_plot_data,
  ggplot2::aes(
    x = Model,
    y = ProbabilityMale,
    fill = Trial,
    shape = Trial,
    group = Trial
  )
) +
  ggplot2::annotate(
    geom = "rect",
    xmin = -Inf,
    xmax = Inf,
    ymin = 0,
    ymax = 0.30,
    fill = "#E5E5E5"
  ) +
  ggplot2::annotate(
    geom = "rect",
    xmin = -Inf,
    xmax = Inf,
    ymin = 0.30,
    ymax = 0.70,
    fill = "#F7F7F7"
  ) +
  ggplot2::annotate(
    geom = "rect",
    xmin = -Inf,
    xmax = Inf,
    ymin = 0.70,
    ymax = 1,
    fill = "#D8D8D8"
  ) +
  ggplot2::geom_hline(
    yintercept = 0.50,
    linetype = "longdash",
    linewidth = 0.65,
    color = "#111111"
  ) +
  ggplot2::geom_hline(
    yintercept = c(
      0.30,
      0.70
    ),
    linetype = "dotted",
    linewidth = 0.55,
    color = "#555555"
  ) +
  ggplot2::geom_point(
    position = ggplot2::position_dodge(
      width = 0.48
    ),
    size = 4.1,
    color = "#111111",
    stroke = 0.75
  ) +
  ggplot2::facet_wrap(
    facets = ggplot2::vars(
      FacetLabel
    ),
    ncol = 5
  ) +
  ggplot2::scale_fill_manual(
    values = trial_colors,
    drop = FALSE
  ) +
  ggplot2::scale_shape_manual(
    values = trial_shapes,
    drop = FALSE
  ) +
  ggplot2::scale_y_continuous(
    limits = c(
      0,
      1
    ),
    breaks = seq(
      0,
      1,
      by = 0.2
    )
  ) +
  ggplot2::labs(
    title = "Wild-trained models project every captive individual as female",
    subtitle = subtitle_with_trial_key(
      "Five model configurations were evaluated in each trial; ANIMAL_002_TOKEN is the only captive male."
    ),
    x = NULL,
    y = "Post hoc probability of Male"
  ) +
  theme_manuscript() +
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(
      angle = 38,
      hjust = 1,
      vjust = 1,
      face = "bold",
      size = 8.1,
      margin = ggplot2::margin(
        t = 5
      )
    ),
    
    strip.text = ggplot2::element_text(
      face = "bold",
      size = 9.5
    ),
    
    panel.spacing.x = grid::unit(
      0.90,
      "cm"
    ),
    
    plot.margin = ggplot2::margin(
      t = 9,
      r = 15,
      b = 14,
      l = 10
    )
  )


# ==============================================================================
# 12. PANEL B DATA — CAPTIVE TRANSPORTABILITY SUMMARY
# ==============================================================================

captive_summary_data <- captive_plot_data |>
  dplyr::group_by(
    Trial,
    Model
  ) |>
  dplyr::summarise(
    FemaleAccuracy = mean(
      Correctness[
        Sex == "Female"
      ] ==
        "Correct"
    ),
    
    MaleAccuracy = mean(
      Correctness[
        Sex == "Male"
      ] ==
        "Correct"
    ),
    
    BalancedAccuracy = mean(
      c(
        FemaleAccuracy,
        MaleAccuracy
      )
    ),
    
    Accuracy = mean(
      Correctness ==
        "Correct"
    ),
    
    .groups = "drop"
  ) |>
  dplyr::group_by(
    Trial
  ) |>
  dplyr::summarise(
    `Overall accuracy` = mean(
      Accuracy
    ),
    
    `Female accuracy` = mean(
      FemaleAccuracy
    ),
    
    `Male accuracy` = mean(
      MaleAccuracy
    ),
    
    `Balanced accuracy` = mean(
      BalancedAccuracy
    ),
    
    .groups = "drop"
  ) |>
  tidyr::pivot_longer(
    cols = c(
      "Overall accuracy",
      "Female accuracy",
      "Male accuracy",
      "Balanced accuracy"
    ),
    names_to = "Metric",
    values_to = "Value"
  ) |>
  dplyr::mutate(
    Metric = factor(
      Metric,
      levels = c(
        "Overall accuracy",
        "Female accuracy",
        "Male accuracy",
        "Balanced accuracy"
      )
    )
  )


# ==============================================================================
# 13. PANEL B — CAPTIVE TRANSPORTABILITY SUMMARY
# ==============================================================================

panel_b_t2 <- captive_summary_data |>
  dplyr::filter(
    Trial == "All genes"
  )

panel_b_t3 <- captive_summary_data |>
  dplyr::filter(
    Trial == "ZP1 excluded"
  )


panel_b <- ggplot2::ggplot(
  captive_summary_data,
  ggplot2::aes(
    x = Metric,
    y = Value,
    fill = Trial,
    shape = Trial,
    group = Trial
  )
) +
  ggplot2::geom_hline(
    yintercept = 0.50,
    linetype = "dotted",
    linewidth = 0.65,
    color = "#555555"
  ) +
  ggplot2::geom_point(
    position = ggplot2::position_dodge(
      width = 0.58
    ),
    size = 4.6,
    color = "#111111",
    stroke = 0.80
  ) +
  
  # Trial 2 label: left and below the blue point.
  ggplot2::geom_text(
    data = panel_b_t2,
    ggplot2::aes(
      label = sprintf(
        "%.2f",
        Value
      ),
      color = Trial
    ),
    position = ggplot2::position_dodge(
      width = 0.58
    ),
    hjust = 1.55,
    vjust = 1.65,
    size = 3.6,
    fontface = "bold",
    show.legend = FALSE
  ) +
  
  # Trial 3 label: right and above the vermillion point.
  ggplot2::geom_text(
    data = panel_b_t3,
    ggplot2::aes(
      label = sprintf(
        "%.2f",
        Value
      ),
      color = Trial
    ),
    position = ggplot2::position_dodge(
      width = 0.58
    ),
    hjust = -0.50,
    vjust = -0.90,
    size = 3.6,
    fontface = "bold",
    show.legend = FALSE
  ) +
  ggplot2::scale_fill_manual(
    values = trial_colors,
    drop = FALSE
  ) +
  ggplot2::scale_shape_manual(
    values = trial_shapes,
    drop = FALSE
  ) +
  ggplot2::scale_color_manual(
    values = trial_colors,
    drop = FALSE
  ) +
  ggplot2::scale_y_continuous(
    limits = c(
      -0.04,
      1.08
    ),
    breaks = seq(
      0,
      1,
      by = 0.2
    )
  ) +
  
  # Symmetrical expansion keeps the categorical axis visually centered.
  ggplot2::scale_x_discrete(
    expand = ggplot2::expansion(
      add = c(
        0.62,
        0.62
      )
    )
  ) +
  ggplot2::coord_cartesian(
    clip = "off"
  ) +
  ggplot2::labs(
    title = "Apparent 80% accuracy reflects failure in the only captive male",
    subtitle = paste0(
      "All models classify the four females correctly but miss the male;<br>",
      "balanced accuracy therefore equals the always-female baseline.<br>",
      trial_key_html
    ),
    x = NULL,
    y = "Classification rate"
  ) +
  theme_manuscript() +
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(
      face = "bold",
      size = 8.8,
      angle = 18,
      hjust = 1,
      lineheight = 0.92
    ),
    
    plot.subtitle = ggtext::element_markdown(
      size = base_font_size - 1,
      color = "#444444",
      hjust = 0,
      lineheight = 1.13,
      margin = ggplot2::margin(
        b = 11
      )
    ),
    
    plot.margin = ggplot2::margin(
      t = 9,
      r = 24,
      b = 12,
      l = 11
    )
  )


# ==============================================================================
# 14. PANEL C DATA — EXISTING-MODEL TRANSFER TO JUVENILES
# ==============================================================================

juvenile_07a_nested <- juvenile_07a_nested_performance_raw |>
  dplyr::transmute(
    Trial = standardize_trial(
      Trial
    ),
    
    AnalysisGroup = "All-age models",
    
    Model = factor(
      standardize_model(
        Model
      ),
      levels = c(
        "Genes only",
        "Genes + maturity",
        "Genes + TL/weight"
      )
    ),
    
    AUC = as.numeric(
      AUC
    ),
    
    BalancedAccuracy = as.numeric(
      BalancedAccuracy
    )
  )


juvenile_07a_transfer <- juvenile_07a_transfer_performance_raw |>
  dplyr::transmute(
    Trial = standardize_trial(
      Trial
    ),
    
    AnalysisGroup = "Models trained without juveniles",
    
    Model = factor(
      standardize_model(
        Model
      ),
      levels = c(
        "Adults only",
        "Subadults and adults"
      )
    ),
    
    AUC = as.numeric(
      AUC
    ),
    
    BalancedAccuracy = as.numeric(
      BalancedAccuracy
    )
  )


juvenile_07a_performance <- dplyr::bind_rows(
  juvenile_07a_nested,
  juvenile_07a_transfer
) |>
  tidyr::pivot_longer(
    cols = c(
      "AUC",
      "BalancedAccuracy"
    ),
    names_to = "Metric",
    values_to = "Value"
  ) |>
  dplyr::mutate(
    Metric = factor(
      dplyr::recode(
        Metric,
        AUC = "AUC",
        BalancedAccuracy = "Balanced accuracy"
      ),
      levels = c(
        "AUC",
        "Balanced accuracy"
      )
    ),
    
    ModelDisplay = factor(
      as.character(
        Model
      ),
      levels = c(
        "Genes only",
        "Genes + maturity",
        "Genes + TL/weight",
        "Adults only",
        "Subadults and adults"
      )
    )
  )


# ==============================================================================
# 15. PANEL C — TRANSFER OF EXISTING MODELS
# ==============================================================================

panel_c_t2 <- juvenile_07a_performance |>
  dplyr::filter(
    Trial == "All genes"
  )

panel_c_t3 <- juvenile_07a_performance |>
  dplyr::filter(
    Trial == "ZP1 excluded"
  )


panel_c <- ggplot2::ggplot(
  juvenile_07a_performance,
  ggplot2::aes(
    x = ModelDisplay,
    y = Value,
    fill = Trial,
    shape = Trial,
    group = Trial
  )
) +
  ggplot2::geom_hline(
    yintercept = 0.50,
    linetype = "dotted",
    linewidth = 0.60,
    color = "#555555"
  ) +
  ggplot2::geom_point(
    position = ggplot2::position_dodge(
      width = 0.58
    ),
    size = 4.2,
    color = "#111111",
    stroke = 0.78
  ) +
  
  # Trial 2 labels: left and below.
  ggplot2::geom_text(
    data = panel_c_t2,
    ggplot2::aes(
      label = sprintf(
        "%.2f",
        Value
      ),
      color = Trial
    ),
    position = ggplot2::position_dodge(
      width = 0.58
    ),
    hjust = 1.55,
    vjust = 1.65,
    size = 3.25,
    fontface = "bold",
    show.legend = FALSE
  ) +
  
  # Trial 3 labels: right and above.
  ggplot2::geom_text(
    data = panel_c_t3,
    ggplot2::aes(
      label = sprintf(
        "%.2f",
        Value
      ),
      color = Trial
    ),
    position = ggplot2::position_dodge(
      width = 0.58
    ),
    hjust = -0.50,
    vjust = -0.90,
    size = 3.25,
    fontface = "bold",
    show.legend = FALSE
  ) +
  ggplot2::facet_grid(
    rows = ggplot2::vars(
      AnalysisGroup
    ),
    cols = ggplot2::vars(
      Metric
    ),
    scales = "free_x",
    space = "free_x"
  ) +
  ggplot2::scale_fill_manual(
    values = trial_colors,
    drop = FALSE
  ) +
  ggplot2::scale_shape_manual(
    values = trial_shapes,
    drop = FALSE
  ) +
  ggplot2::scale_color_manual(
    values = trial_colors,
    drop = FALSE
  ) +
  ggplot2::scale_y_continuous(
    limits = c(
      -0.03,
      1.02
    ),
    breaks = seq(
      0,
      1,
      by = 0.2
    )
  ) +
  ggplot2::scale_x_discrete(
    expand = ggplot2::expansion(
      add = c(
        0.58,
        0.78
      )
    )
  ) +
  ggplot2::coord_cartesian(
    clip = "off"
  ) +
  ggplot2::labs(
    title = "Existing models show inconsistent transfer to juveniles",
    subtitle = subtitle_with_trial_key(
      paste0(
        "Juvenile outer-fold performance and post hoc projection from ",
        "models trained without juveniles are shown separately."
      )
    ),
    x = NULL,
    y = "Performance"
  ) +
  theme_manuscript() +
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(
      face = "bold",
      size = 8.2,
      angle = 22,
      hjust = 1,
      vjust = 1,
      margin = ggplot2::margin(
        t = 5
      )
    ),
    
    strip.text.x = ggplot2::element_text(
      face = "bold",
      size = 9.5
    ),
    
    strip.text.y = ggplot2::element_text(
      face = "bold",
      size = 9.1,
      angle = 0
    ),
    
    panel.spacing.x = grid::unit(
      0.75,
      "cm"
    ),
    
    panel.spacing.y = grid::unit(
      0.62,
      "cm"
    ),
    
    plot.margin = ggplot2::margin(
      t = 9,
      r = 22,
      b = 13,
      l = 11
    )
  )


# ==============================================================================
# 16. PANEL D DATA — JUVENILE-SPECIFIC MODEL
# ==============================================================================

juvenile_07b_predictions <- juvenile_07b_predictions_raw |>
  dplyr::transmute(
    Trial = standardize_trial(
      Trial
    ),
    
    Sample = as.character(
      Sample
    ),
    
    Sex = factor(
      Sex,
      levels = c(
        "Female",
        "Male"
      )
    ),
    
    ProbabilityMale = as.numeric(
      P_Male
    ),
    
    CorrectLogical = as_logical_flag(
      Correct
    )
  ) |>
  dplyr::mutate(
    Correctness = factor(
      dplyr::if_else(
        CorrectLogical,
        "Correct",
        "Incorrect"
      ),
      levels = c(
        "Correct",
        "Incorrect"
      )
    )
  )


juvenile_order <- juvenile_07b_predictions |>
  dplyr::group_by(
    Sample
  ) |>
  dplyr::summarise(
    Sex = dplyr::first(
      Sex
    ),
    
    MeanProbability = mean(
      ProbabilityMale,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  ) |>
  dplyr::arrange(
    Sex,
    MeanProbability
  ) |>
  dplyr::pull(
    Sample
  )


juvenile_07b_predictions <- juvenile_07b_predictions |>
  dplyr::mutate(
    Sample = factor(
      Sample,
      levels = juvenile_order
    )
  )


juvenile_07b_performance <- juvenile_07b_performance_raw |>
  dplyr::transmute(
    Trial = standardize_trial(
      Trial
    ),
    
    AUC = as.numeric(
      AUC
    ),
    
    Accuracy = as.numeric(
      Accuracy
    ),
    
    `Balanced accuracy` = as.numeric(
      BalancedAccuracy
    ),
    
    MajorityBaseline = as.numeric(
      MajorityClassAccuracy
    )
  ) |>
  tidyr::pivot_longer(
    cols = c(
      "AUC",
      "Accuracy",
      "Balanced accuracy"
    ),
    names_to = "Metric",
    values_to = "Value"
  ) |>
  dplyr::mutate(
    Metric = factor(
      Metric,
      levels = c(
        "AUC",
        "Accuracy",
        "Balanced accuracy"
      )
    )
  )


# ==============================================================================
# 17. PANEL D LEFT — JUVENILE-SPECIFIC OUTER-FOLD PREDICTIONS
# ==============================================================================

juvenile_07b_predictions$SampleX <- as.numeric(juvenile_07b_predictions$Sample) + ifelse(juvenile_07b_predictions$Trial=="All genes",-.14,.14)

panel_d_predictions <- ggplot2::ggplot(
  juvenile_07b_predictions,
  ggplot2::aes(
    x = SampleX,
    y = ProbabilityMale,
    fill = Trial,
    shape = Trial,
    group = Trial
  )
) +
  ggplot2::annotate(
    geom = "rect",
    xmin = -Inf,
    xmax = Inf,
    ymin = 0,
    ymax = 0.30,
    fill = "#E5E5E5"
  ) +
  ggplot2::annotate(
    geom = "rect",
    xmin = -Inf,
    xmax = Inf,
    ymin = 0.30,
    ymax = 0.70,
    fill = "#F7F7F7"
  ) +
  ggplot2::annotate(
    geom = "rect",
    xmin = -Inf,
    xmax = Inf,
    ymin = 0.70,
    ymax = 1,
    fill = "#D8D8D8"
  ) +
  ggplot2::geom_hline(
    yintercept = 0.50,
    linetype = "longdash",
    linewidth = 0.65,
    color = "#111111"
  ) +
  ggplot2::geom_hline(
    yintercept = c(
      0.30,
      0.70
    ),
    linetype = "dotted",
    linewidth = 0.55,
    color = "#555555"
  ) +
  ggplot2::geom_point(
    size = 4.2,
    color = "#111111",
    stroke = 0.78
  ) +
  ggplot2::geom_point(
    data = juvenile_07b_predictions |>
      dplyr::filter(
        Correctness == "Incorrect"
      ),
    ggplot2::aes(
      x = SampleX,
      y = ProbabilityMale,
      group = Trial
    ),
    inherit.aes = FALSE,
    shape = 4,
    size = 3.85,
    stroke = 1.85,
    color = "#111111"
  ) +
  ggplot2::scale_x_continuous(breaks=seq_along(levels(juvenile_07b_predictions$Sample)), labels=levels(juvenile_07b_predictions$Sample)) +
  ggplot2::facet_wrap(
    facets = ggplot2::vars(
      Sex
    ),
    ncol = 2,
    scales = "free_x"
  ) +
  ggplot2::scale_fill_manual(
    values = trial_colors,
    drop = FALSE
  ) +
  ggplot2::scale_shape_manual(
    values = trial_shapes,
    drop = FALSE
  ) +
  ggplot2::scale_y_continuous(
    limits = c(
      0,
      1
    ),
    breaks = seq(
      0,
      1,
      by = 0.2
    )
  ) +
  ggplot2::labs(
    title = "Juvenile feasibility: fixed-candidate refitting",
      subtitle = paste0(
        "Fixed adult-derived candidates were refitted in 11 juveniles;<br>",
        "a black X marks an incorrect classification.<br>",
        trial_key_html
      ),
    x = "Juvenile individual",
    y = "Out-of-fold probability of Male"
  ) +
  theme_manuscript() +
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(
      angle = 35,
      hjust = 1,
      face = "bold",
      size = 8.1
    ),
    
    strip.text = ggplot2::element_text(
      face = "bold",
      size = 9.5
    ),
    
    panel.spacing.x = grid::unit(
      0.75,
      "cm"
    ),
    
    plot.margin = ggplot2::margin(
      t = 9,
      r = 18,
      b = 12,
      l = 10
    )
  )


# ==============================================================================
# 18. PANEL D RIGHT — JUVENILE-SPECIFIC PERFORMANCE
# ==============================================================================

panel_d_performance_t2 <- juvenile_07b_performance |>
  dplyr::filter(
    Trial == "All genes"
  )

panel_d_performance_t3 <- juvenile_07b_performance |>
  dplyr::filter(
    Trial == "ZP1 excluded"
  )


panel_d_performance <- ggplot2::ggplot(
  juvenile_07b_performance,
  ggplot2::aes(
    x = Metric,
    y = Value,
    fill = Trial,
    shape = Trial,
    group = Trial
  )
) +
  ggplot2::geom_hline(
    yintercept = 0.50,
    linetype = "dotted",
    linewidth = 0.60,
    color = "#555555"
  ) +
  ggplot2::geom_hline(
    yintercept = 6 / 11,
    linetype = "longdash",
    linewidth = 0.60,
    color = "#777777"
  ) +
  ggplot2::geom_point(
    position = ggplot2::position_dodge(
      width = 0.62
    ),
    size = 4.6,
    color = "#111111",
    stroke = 0.80
  ) +
  
  # Trial 2 labels: left and below.
  ggplot2::geom_text(
    data = panel_d_performance_t2,
    ggplot2::aes(
      label = sprintf(
        "%.2f",
        Value
      ),
      color = Trial
    ),
    position = ggplot2::position_dodge(
      width = 0.62
    ),
    hjust = 1.55,
    vjust = 1.65,
    size = 3.6,
    fontface = "bold",
    show.legend = FALSE
  ) +
  
  # Trial 3 labels: right and above.
  ggplot2::geom_text(
    data = panel_d_performance_t3,
    ggplot2::aes(
      label = sprintf(
        "%.2f",
        Value
      ),
      color = Trial
    ),
    position = ggplot2::position_dodge(
      width = 0.62
    ),
    hjust = -0.50,
    vjust = -0.90,
    size = 3.6,
    fontface = "bold",
    show.legend = FALSE
  ) +
  ggplot2::scale_fill_manual(
    values = trial_colors,
    drop = FALSE
  ) +
  ggplot2::scale_shape_manual(
    values = trial_shapes,
    drop = FALSE
  ) +
  ggplot2::scale_color_manual(
    values = trial_colors,
    drop = FALSE
  ) +
  ggplot2::scale_x_discrete(
    labels = c(
      AUC = "AUC",
      Accuracy = "Accuracy",
      `Balanced accuracy` = "Balanced\naccuracy"
    ),
    expand = ggplot2::expansion(
      add = c(
        0.62,
        0.82
      )
    )
  ) +
  ggplot2::scale_y_continuous(
    limits = c(
      -0.04,
      1.02
    ),
    breaks = seq(
      0,
      1,
      by = 0.2
    )
  ) +
  ggplot2::coord_cartesian(
    clip = "off"
  ) +
  ggplot2::labs(
    title = "Fixed-candidate refit:\ninternal performance",
    subtitle = paste0(
      "Juvenile outer LOOCV with inner LOO tuning.<br>",
      "Adult-derived candidate lists; no juvenile sPLS-DA discovery.<br>",
      trial_key_html
    ),
    x = NULL,
    y = "Nested LOOCV performance"
  ) +
  theme_manuscript() +
  ggplot2::theme(
    plot.title = ggplot2::element_text(
      face = "bold",
      size = base_font_size + 1.3,
      hjust = 0,
      lineheight = 1.02,
      margin = ggplot2::margin(
        b = 4
      )
    ),
    
    plot.subtitle = ggtext::element_markdown(
      size = base_font_size - 1.1,
      color = "#444444",
      hjust = 0,
      lineheight = 1.13,
      margin = ggplot2::margin(
        b = 9
      )
    ),
    
    axis.text.x = ggplot2::element_text(
      face = "bold",
      size = 8.6,
      lineheight = 0.90
    ),
    
    plot.margin = ggplot2::margin(
      t = 9,
      r = 25,
      b = 12,
      l = 13
    )
  )

# ==============================================================================
# 18B. COMBINE JUVENILE-SPECIFIC PREDICTIONS AND PERFORMANCE
# ==============================================================================

# Completed juvenile ZP1-only comparator; distinct from the two fixed-candidate analyses.
zp1_baseline <- read_final("juvenile_metrics.csv") |>
  dplyr::filter(Model == "ZP1_only") |>
  dplyr::transmute(AUC, Accuracy, `Balanced accuracy`=BalancedAccuracy) |>
  tidyr::pivot_longer(dplyr::everything(), names_to="Metric", values_to="Value")
zp1_baseline$Metric <- factor(zp1_baseline$Metric, levels=c("AUC","Accuracy","Balanced accuracy"))
panel_d_performance <- panel_d_performance +
  ggplot2::geom_point(data=zp1_baseline, ggplot2::aes(x=Metric,y=Value), inherit.aes=FALSE,
                      shape=23, fill="#777777",colour="#111111",size=3.7) +
  ggplot2::geom_text(data=zp1_baseline, ggplot2::aes(x=Metric,y=Value,label=sprintf("%.2f",Value)),
                     inherit.aes=FALSE,colour="#555555",nudge_y=.07,size=3.2) +
  ggplot2::labs(title="Juvenile internal performance",
    subtitle=paste0("Fixed adult-derived candidates: blue/orange.<br>",
      "Grey diamond: completed ZP1-only refit.<br>",trial_key_html))
utils::write.csv(zp1_baseline,file.path(output_dir,"Figure6_panelD_ZP1_only_comparator.csv"),row.names=FALSE)


panel_d_composite <- panel_d_predictions + panel_d_performance +
  patchwork::plot_layout(
    widths = c(
      1.12,
      0.88
    )
  )


panel_d <- patchwork::wrap_elements(
  full = panel_d_composite
)

# ==============================================================================
# 19-20. PANEL E: CURRENT JUVENILE FIXED-CANDIDATE RUN
source(file.path(final_root,"code","figure6_current_gene_selection.R"))

# 21. PANEL F DATA — JUVENILE FEATURE OVERLAP
# ==============================================================================

source(file.path(final_root,"code","figure6_current_gene_overlap.R"))

# 22. PANEL F — JUVENILE FEATURE OVERLAP
# ==============================================================================

panel_f <- ggplot2::ggplot(
  overlap_plot_data,
  ggplot2::aes(
    x = Jaccard,
    y = ComparisonLabel
  )
) +
  ggplot2::geom_segment(
    ggplot2::aes(
      x = 0,
      xend = Jaccard,
      yend = ComparisonLabel
    ),
    linewidth = 1.10,
    color = "#BDBDBD"
  ) +
  ggplot2::geom_point(
    shape = 21,
    size = 5.2,
    fill = "#777777",
    color = "#111111",
    stroke = 0.80
  ) +
  ggplot2::geom_point(
    data = overlap_plot_data |>
      dplyr::filter(
        Jaccard == 0
      ),
    shape = 4,
    size = 5.0,
    stroke = 1.8,
    color = "#111111"
  ) +
  ggplot2::geom_text(
    ggplot2::aes(
      label = paste0(
        "J = ",
        sprintf(
          "%.3f",
          Jaccard
        ),
        "; shared = ",
        Intersection
      )
    ),
    nudge_x = 0.038,
    hjust = 0,
    size = 3.25,
    fontface = "bold"
  ) +
  ggplot2::scale_x_continuous(
    limits = c(
      -0.075,
      0.86
    ),
    breaks = seq(
      0,
      0.8,
      by = 0.1
    ),
    expand = ggplot2::expansion(
      mult = c(
        0,
        0.01
      )
    )
  ) +
  ggplot2::coord_cartesian(
    clip = "off"
  ) +
  ggplot2::labs(
    title = "Gene overlap between analysis configurations",
    subtitle = paste0(
      "All genes versus ZP1 excluded at each selection stage.<br>",
      "The final ZP1-excluded juvenile fit retains no gene coefficients."
    ),
    x = "Jaccard similarity",
    y = NULL
  ) +
  theme_manuscript() +
  ggplot2::theme(
    plot.subtitle = ggtext::element_markdown(
      size = base_font_size - 1,
      color = "#444444",
      hjust = 0,
      lineheight = 1.13,
      margin = ggplot2::margin(
        b = 10
      )
    ),
    
    axis.text.y = ggplot2::element_text(
      face = "bold",
      size = 9.0
    ),
    
    plot.margin = ggplot2::margin(
      t = 9,
      r = 38,
      b = 11,
      l = 20
    )
  )


# ==============================================================================
# 23. COMBINE FIGURE
# ==============================================================================

top_row <- panel_a + panel_b +
  patchwork::plot_layout(
    widths = c(
      1.28,
      0.72
    )
  )


middle_row <- panel_c + panel_d +
  patchwork::plot_layout(
    widths = c(
      0.72,
      1.28
    )
  )


bottom_row <- panel_e + panel_f +
  patchwork::plot_layout(
    widths = c(
      1.14,
      0.86
    )
  )


figure_6 <- top_row / middle_row / bottom_row +
  patchwork::plot_layout(
    heights = c(
      1.02,
      1.26,
      1.02
    )
  ) +
  patchwork::plot_annotation(
    tag_levels = "A",
    
    title = "Captive projection and exploratory juvenile feasibility",
    
    subtitle = paste0(
      "Captive projection, juvenile transfer and fixed-candidate refitting. ",
      "juvenile-specific modelling in Crocodylus moreletii"
    ),
    
    caption = paste0(
      "A-C: captive predictions and juvenile transfer assessments. D: fixed adult-derived candidate refits and a separate ZP1-only comparator.\n",
      "E: juvenile gene-selection frequencies. F: candidate-list, outer-fit union and final fitted-panel overlap.\n",
      "Juveniles: 5 females and 6 males. Captive animals: 4 females and 1 male. ANIMAL_031_TOKEN has unknown sex; see Figure 5F."
    ),
    theme = ggplot2::theme(
      plot.title = ggplot2::element_text(
        face = "bold",
        size = 18,
        hjust = 0
      ),
      
      plot.subtitle = ggplot2::element_text(
        face = "italic",
        size = 12,
        hjust = 0,
        margin = ggplot2::margin(
          b = 11
        )
      ),
      
      plot.caption = ggplot2::element_text(
        size = 9.0,
        color = "#444444",
        hjust = 0,
        lineheight = 1.08,
        margin = ggplot2::margin(
          t = 10
        )
      ),
      
      plot.tag = ggplot2::element_text(
        face = "bold",
        size = 15
      ),
      
      plot.margin = ggplot2::margin(
        t = 14,
        r = 17,
        b = 19,
        l = 14
      )
    )
  )


# ==============================================================================
# 24. SAVE PANEL DATA
# ==============================================================================

utils::write.csv(
  captive_plot_data,
  file.path(
    output_dir,
    "Figure6_panelA_captive_projections.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  captive_summary_data,
  file.path(
    output_dir,
    "Figure6_panelB_captive_summary.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  juvenile_07a_performance,
  file.path(
    output_dir,
    "Figure6_panelC_07A_existing_model_transfer.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  juvenile_07b_predictions,
  file.path(
    output_dir,
    "Figure6_panelD_07B_nested_predictions.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  juvenile_07b_performance,
  file.path(
    output_dir,
    "Figure6_panelD_07B_nested_performance.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  feature_stability_all,
  file.path(
    output_dir,
    "Figure6_panelE_current_selection_frequency.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  top_feature_stability,
  file.path(
    output_dir,
    "Figure6_panelE_current_plot_data.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  overlap_plot_data,
  file.path(
    output_dir,
    "Figure6_panelF_07B_feature_overlap.csv"
  ),
  row.names = FALSE
)


# ==============================================================================
# 25. SAVE INDIVIDUAL PANELS
# ==============================================================================

panel_list <- list(
  A_captive_projections = panel_a,
  B_captive_summary = panel_b,
  C_existing_model_transfer = panel_c,
  D_juvenile_specific_predictions_and_performance = panel_d,
  E_current_gene_selection = panel_e,
  F_feature_overlap = panel_f
)


for (panel_name in names(panel_list)) {
  
  ggplot2::ggsave(
    filename = file.path(
      output_dir,
      paste0(
        "Figure6_",
        panel_name,
        ".pdf"
      )
    ),
    plot = panel_list[[panel_name]],
    width = 10.5,
    height = 7.3,
    units = "in",
    device = grDevices::cairo_pdf,
    limitsize = FALSE
  )
}


# ==============================================================================
# 26. SAVE COMPLETE FIGURE
# ==============================================================================

pdf_file <- file.path(
  output_dir,
  "Figure6_transportability_and_juvenile_feasibility.pdf"
)

png_file <- file.path(
  output_dir,
  "Figure6_transportability_and_juvenile_feasibility.png"
)

tiff_file <- file.path(
  output_dir,
  "Figure6_transportability_and_juvenile_feasibility.tiff"
)


ggplot2::ggsave(
  filename = pdf_file,
  plot = figure_6,
  width = figure_width_in,
  height = figure_height_in,
  units = "in",
  device = grDevices::cairo_pdf,
  limitsize = FALSE
)

ggplot2::ggsave(
  filename = png_file,
  plot = figure_6,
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
    "Figure6_transportability_and_juvenile_feasibility.svg"
  )
  
  ggplot2::ggsave(
    filename = svg_file,
    plot = figure_6,
    width = figure_width_in,
    height = figure_height_in,
    units = "in",
    device = svglite::svglite,
    bg = "white",
    limitsize = FALSE
  )
}


# ==============================================================================
# 27. SAVE SESSION INFORMATION
# ==============================================================================

capture.output(
  sessionInfo(),
  file = file.path(
    output_dir,
    "sessionInfo_Figure6.txt"
  )
)


# ==============================================================================
# 28. DISPLAY AND COMPLETION MESSAGE
# ==============================================================================

print(
  figure_6
)

message("")
message("Figure 6 completed.")
message(
  "Captive projection rows: ",
  nrow(
    captive_plot_data
  )
)
message(
  "Existing-model juvenile performance rows: ",
  nrow(
    juvenile_07a_performance
  )
)
message(
  "Juvenile-specific nested predictions: ",
  nrow(
    juvenile_07b_predictions
  )
)
message(
  "Juvenile-specific performance rows: ",
  nrow(
    juvenile_07b_performance
  )
)
message("Current juvenile candidate genes plotted: ",dplyr::n_distinct(feature_stability_all$Gene))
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