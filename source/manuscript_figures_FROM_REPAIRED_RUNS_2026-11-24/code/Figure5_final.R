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
# Figure5_nested_glmnet_T2_vs_T3_ANIMAL_031_TOKEN.R
#
# SexBaseline Paper 1
#
# FIGURE 5
# A. Nested LOOCV AUC across five model configurations
# B. Nested LOOCV balanced accuracy across five model configurations
# C. Performance by maturity for the all-sample genes-only model
# D. Out-of-fold male probabilities for the all-sample genes-only model
# E. Most stable genes across nested LOOCV folds and model configurations
# F. Post hoc ANIMAL_031_TOKEN projection across final T2 and T3 models
#
# PRIMARY INTERPRETATION
# - Trial 2 allows ZP1 to enter supervised analyses.
# - Trial 3 excludes ZP1 before feature selection, tuning and modelling.
# - All reported validation metrics derive from nested LOOCV.
# - Gene ranking and site-associated-gene exclusion occur inside outer folds.
# - AdultOnly and NoJuvenile models use smaller, different training cohorts.
# - ANIMAL_031_TOKEN was excluded from training and is shown only as a post hoc projection.
# - ANIMAL_031_TOKEN probabilities are not calibrated diagnostic probabilities.
#
# ACCESSIBILITY
# - Okabe-Ito-compatible colorblind-friendly palette
# - Trial encoded consistently as:
#       Trial 2 = blue circle
#       Trial 3 = vermillion triangle
# - No pale yellow is used
# - Maturity is encoded only by shape in Panel D
# - Correctness is encoded only by fill in Panel D
# - ANIMAL_031_TOKEN model projections are shown independently without connecting lines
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
# 3. Explicit verified sources; no recursive search or historical model loading
revision_root <- final_root
output_dir <- file.path(final_root,"figures","Figure5")
dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
source(file.path(revision_root,"code","figure5_adapter.R"))
# 7. OBJECT AUDIT
# ==============================================================================

required_elements <- c(
  "metadata_known",
  "nested_performance_overall",
  "nested_performance_by_maturity",
  "nested_predictions_all",
  "nested_feature_frequency_all",
  "ANIMAL_031_TOKEN_projection_all",
  "parameters"
)

audit_list_elements <- function(
    object,
    required_names,
    object_name
) {
  
  missing_names <- setdiff(
    required_names,
    names(
      object
    )
  )
  
  if (length(missing_names) > 0) {
    
    stop(
      object_name,
      " is missing these expected elements: ",
      paste(
        missing_names,
        collapse = ", "
      )
    )
  }
}

audit_list_elements(
  glmnet_t2,
  required_elements,
  "Trial 2 object"
)

audit_list_elements(
  glmnet_t3,
  required_elements,
  "Trial 3 object"
)


# ==============================================================================
# 8. EXTRACT TABLES
# ==============================================================================

t2_performance <- as.data.frame(
  glmnet_t2[["nested_performance_overall"]]
)

t3_performance <- as.data.frame(
  glmnet_t3[["nested_performance_overall"]]
)

t2_maturity <- as.data.frame(
  glmnet_t2[["nested_performance_by_maturity"]]
)

t3_maturity <- as.data.frame(
  glmnet_t3[["nested_performance_by_maturity"]]
)

t2_predictions <- as.data.frame(
  glmnet_t2[["nested_predictions_all"]]
)

t3_predictions <- as.data.frame(
  glmnet_t3[["nested_predictions_all"]]
)

t2_feature_frequency <- as.data.frame(
  glmnet_t2[["nested_feature_frequency_all"]]
)

t3_feature_frequency <- as.data.frame(
  glmnet_t3[["nested_feature_frequency_all"]]
)

t2_nb32 <- as.data.frame(
  glmnet_t2[["ANIMAL_031_TOKEN_projection_all"]]
)

t3_nb32 <- as.data.frame(
  glmnet_t3[["ANIMAL_031_TOKEN_projection_all"]]
)

t2_parameters <- glmnet_t2[["parameters"]]
t3_parameters <- glmnet_t3[["parameters"]]


# ==============================================================================
# 9. PARAMETER AUDIT
# ==============================================================================

if (isTRUE(t2_parameters[["ANIMAL_031_TOKEN_used_for_training"]])) {
  
  stop(
    "Trial 2 object indicates that ANIMAL_031_TOKEN was used for training."
  )
}

if (isTRUE(t3_parameters[["ANIMAL_031_TOKEN_used_for_training"]])) {
  
  stop(
    "Trial 3 object indicates that ANIMAL_031_TOKEN was used for training."
  )
}

if (
  !"ZP1_excluded" %in% names(t3_parameters) ||
  !isTRUE(t3_parameters[["ZP1_excluded"]])
) {
  
  stop(
    "Trial 3 object does not confirm complete ZP1 exclusion."
  )
}


# ==============================================================================
# 10. MODEL ORDER AND DISPLAY LABELS
# ==============================================================================

model_order <- c(
  "NestedClean_genesOnly",
  "NestedClean_genesPlusMaturity",
  "NestedClean_genesPlusTLWeight",
  "AdultOnly_nestedGenesOnly",
  "NoJuvenile_nestedGenesOnly"
)

# Shorter labels for Panels A and B
performance_model_labels <- c(
  NestedClean_genesOnly =
    "Genes only\nAll-age models",
  
  NestedClean_genesPlusMaturity =
    "Genes +\nmaturity",
  
  NestedClean_genesPlusTLWeight =
    "Genes +\nsize",
  
  AdultOnly_nestedGenesOnly =
    "Adults\nonly",
  
  NoJuvenile_nestedGenesOnly =
    "Subadults +\nadults"
)

# Slightly more explicit labels for Panel F
nb32_model_labels <- c(
  NestedClean_genesOnly =
    "Genes only",
  
  NestedClean_genesPlusMaturity =
    "Genes +\nmaturity",
  
  NestedClean_genesPlusTLWeight =
    "Genes +\nTL/weight",
  
  AdultOnly_nestedGenesOnly =
    "Adults only",
  
  NoJuvenile_nestedGenesOnly =
    "Subadults + adults"
)


# ==============================================================================
# 11. COLORBLIND-FRIENDLY PALETTE
# ==============================================================================

trial_colors <- c(
  `All genes` = "#0072B2",
  `ZP1 excluded` = "#D55E00"
)

trial_shapes <- c(
  `All genes` = 16,
  `ZP1 excluded` = 17
)

correctness_colors <- c(
  Correct = "#009E73",
  Incorrect = "#CC79A7"
)

dark_text <- "#1A1A1A"

base_font_size <- 10.5

figure_width_in <- 15
figure_height_in <- 15.4


# ==============================================================================
# 12. COMMON THEME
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
        size = base_size - 0.7,
        color = "#444444",
        hjust = 0,
        margin = ggplot2::margin(
          b = 7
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
      
      strip.background = ggplot2::element_rect(
        fill = "#F2F2F2",
        color = "#777777",
        linewidth = 0.5
      ),
      
      strip.text = ggplot2::element_text(
        face = "bold"
      ),
      
      plot.margin = ggplot2::margin(
        t = 10,
        r = 10,
        b = 12,
        l = 10
      )
    )
}


# ==============================================================================
# 13. PREPARE OVERALL PERFORMANCE
# ==============================================================================

prepare_performance <- function(
    performance_table,
    trial_label
) {
  
  performance_table |>
    dplyr::filter(
      Model %in% model_order
    ) |>
    dplyr::transmute(
      Model = factor(
        Model,
        levels = model_order
      ),
      
      ModelLabel = factor(
        dplyr::recode(
          as.character(Model),
          !!!performance_model_labels
        ),
        levels = unname(
          performance_model_labels[
            model_order
          ]
        )
      ),
      
      N = as.integer(N),
      AUC = as.numeric(AUC),
      BalancedAccuracy = as.numeric(BalancedAccuracy),
      
      Trial = factor(
        trial_label,
        levels = c(
          "All genes",
          "ZP1 excluded"
        )
      )
    )
}


performance_plot_data <- dplyr::bind_rows(
  prepare_performance(
    t2_performance,
    "All genes"
  ),
  prepare_performance(
    t3_performance,
    "ZP1 excluded"
  )
)


performance_t2 <- performance_plot_data |>
  dplyr::filter(
    Trial == "All genes"
  )

performance_t3 <- performance_plot_data |>
  dplyr::filter(
    Trial == "ZP1 excluded"
  )


# ==============================================================================
# 14. PANEL A — NESTED LOOCV AUC
# ==============================================================================

panel_a <- ggplot2::ggplot(
  performance_plot_data,
  ggplot2::aes(
    x = ModelLabel,
    y = AUC,
    color = Trial,
    shape = Trial,
    group = Trial
  )
) +
  ggplot2::geom_hline(
    yintercept = 0.5,
    linetype = "dotted",
    linewidth = 0.55,
    color = "#555555"
  ) +
  ggplot2::geom_line(
    linewidth = 0.75
  ) +
  ggplot2::geom_point(
    size = 3.8
  ) +
  
  ggplot2::geom_text(
    data = performance_t2,
    ggplot2::aes(
      label = sprintf(
        "%.2f",
        AUC
      )
    ),
    vjust = -1.15,
    size = 3.0,
    fontface = "bold",
    show.legend = FALSE
  ) +
  
  ggplot2::geom_text(
    data = performance_t3,
    ggplot2::aes(
      label = sprintf(
        "%.2f",
        AUC
      )
    ),
    vjust = 1.70,
    size = 3.0,
    fontface = "bold",
    show.legend = FALSE
  ) +
  
  ggplot2::scale_color_manual(
    values = trial_colors
  ) +
  
  ggplot2::scale_shape_manual(
    values = trial_shapes
  ) +
  
  ggplot2::scale_y_continuous(
    limits = c(
      0.45,
      1.02
    ),
    breaks = seq(
      0.5,
      1,
      by = 0.1
    ),
    expand = ggplot2::expansion(
      mult = c(
        0,
        0.04
      )
    )
  ) +
  
  ggplot2::labs(
    title = "Internal discrimination across training cohorts",
    subtitle = "Nested LOOCV AUC; dotted line indicates chance-level performance.",
    x = NULL,
    y = "Nested LOOCV AUC",
    color = "Analysis",
    shape = "Analysis"
  ) +
  
  theme_manuscript() +
  
  ggplot2::theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box = "horizontal",
    axis.text.x = ggplot2::element_text(
      face = "bold",
      size = 7.7,
      lineheight = 0.88,
      margin = ggplot2::margin(
        t = 5
      )
    )
  )


# ==============================================================================
# 15. PANEL B — BALANCED ACCURACY
# ==============================================================================

panel_b <- ggplot2::ggplot(
  performance_plot_data,
  ggplot2::aes(
    x = ModelLabel,
    y = BalancedAccuracy,
    color = Trial,
    shape = Trial,
    group = Trial
  )
) +
  ggplot2::geom_hline(
    yintercept = 0.5,
    linetype = "dotted",
    linewidth = 0.55,
    color = "#555555"
  ) +
  ggplot2::geom_line(
    linewidth = 0.75
  ) +
  ggplot2::geom_point(
    size = 3.8
  ) +
  
  ggplot2::geom_text(
    data = performance_t2,
    ggplot2::aes(
      label = sprintf(
        "%.2f",
        BalancedAccuracy
      )
    ),
    vjust = -1.15,
    size = 3.0,
    fontface = "bold",
    show.legend = FALSE
  ) +
  
  ggplot2::geom_text(
    data = performance_t3,
    ggplot2::aes(
      label = sprintf(
        "%.2f",
        BalancedAccuracy
      )
    ),
    vjust = 1.70,
    size = 3.0,
    fontface = "bold",
    show.legend = FALSE
  ) +
  
  ggplot2::scale_color_manual(
    values = trial_colors
  ) +
  
  ggplot2::scale_shape_manual(
    values = trial_shapes
  ) +
  
  ggplot2::scale_y_continuous(
    limits = c(
      0.45,
      1.02
    ),
    breaks = seq(
      0.5,
      1,
      by = 0.1
    ),
    expand = ggplot2::expansion(
      mult = c(
        0,
        0.04
      )
    )
  ) +
  
  ggplot2::labs(
    title = "Balanced accuracy decreases after ZP1 exclusion",
    subtitle = "Nested predictions evaluated at the binary threshold of 0.5.",
    x = NULL,
    y = "Balanced accuracy",
    color = "Analysis",
    shape = "Analysis"
  ) +
  
  theme_manuscript() +
  
  ggplot2::theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box = "horizontal",
    axis.text.x = ggplot2::element_text(
      face = "bold",
      size = 7.7,
      lineheight = 0.88,
      margin = ggplot2::margin(
        t = 5
      )
    )
  )


# ==============================================================================
# 16. PREPARE MATURITY PERFORMANCE
# ==============================================================================

extract_base_model <- function(x) {
  
  dplyr::case_when(
    stringr::str_starts(
      x,
      "NestedClean_genesOnly"
    ) ~
      "NestedClean_genesOnly",
    
    stringr::str_starts(
      x,
      "NestedClean_genesPlusMaturity"
    ) ~
      "NestedClean_genesPlusMaturity",
    
    stringr::str_starts(
      x,
      "NestedClean_genesPlusTLWeight"
    ) ~
      "NestedClean_genesPlusTLWeight",
    
    stringr::str_starts(
      x,
      "AdultOnly_nestedGenesOnly"
    ) ~
      "AdultOnly_nestedGenesOnly",
    
    stringr::str_starts(
      x,
      "NoJuvenile_nestedGenesOnly"
    ) ~
      "NoJuvenile_nestedGenesOnly",
    
    TRUE ~
      NA_character_
  )
}


prepare_maturity <- function(
    maturity_table,
    trial_label
) {
  
  maturity_table |>
    dplyr::mutate(
      BaseModel = extract_base_model(
        as.character(Model)
      )
    ) |>
    dplyr::filter(
      BaseModel == "NestedClean_genesOnly"
    ) |>
    dplyr::transmute(
      Maturity = factor(
        Maturity,
        levels = c(
          "Adult",
          "Sub-adult",
          "Juvenile"
        )
      ),
      
      N = as.integer(N),
      AUC = as.numeric(AUC),
      BalancedAccuracy = as.numeric(BalancedAccuracy),
      
      Trial = factor(
        trial_label,
        levels = c(
          "All genes",
          "ZP1 excluded"
        )
      )
    )
}


maturity_plot_data <- dplyr::bind_rows(
  prepare_maturity(
    t2_maturity,
    "All genes"
  ),
  prepare_maturity(
    t3_maturity,
    "ZP1 excluded"
  )
) |>
  tidyr::pivot_longer(
    cols = c(
      AUC,
      BalancedAccuracy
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
    )
  )


maturity_t2 <- maturity_plot_data |>
  dplyr::filter(
    Trial == "All genes"
  )

maturity_t3 <- maturity_plot_data |>
  dplyr::filter(
    Trial == "ZP1 excluded"
  )

# Separate the labels of the two juvenile balanced-accuracy estimates.
# These are treated as a special visual case because their labels and points
# occupy a narrow portion of the panel.

maturity_t2_regular <- maturity_t2 |>
  dplyr::filter(
    !(
      Metric == "Balanced accuracy" &
        Maturity == "Juvenile"
    )
  )

maturity_t3_regular <- maturity_t3 |>
  dplyr::filter(
    !(
      Metric == "Balanced accuracy" &
        Maturity == "Juvenile"
    )
  )

maturity_t2_juvenile_ba <- maturity_t2 |>
  dplyr::filter(
    Metric == "Balanced accuracy",
    Maturity == "Juvenile"
  )

maturity_t3_juvenile_ba <- maturity_t3 |>
  dplyr::filter(
    Metric == "Balanced accuracy",
    Maturity == "Juvenile"
  )

# ==============================================================================
# 17. PANEL C — PERFORMANCE BY MATURITY
# ==============================================================================

panel_c <- ggplot2::ggplot(
  maturity_plot_data,
  ggplot2::aes(
    x = Maturity,
    y = Value,
    color = Trial,
    shape = Trial,
    group = Trial
  )
) +
  ggplot2::geom_hline(
    yintercept = 0.5,
    linetype = "dotted",
    linewidth = 0.5,
    color = "#555555"
  ) +
  ggplot2::geom_line(
    linewidth = 0.75
  ) +
  ggplot2::geom_point(
    size = 3.6
  ) +
  
  # Regular Trial 2 labels above the points
  ggplot2::geom_text(
    data = maturity_t2_regular,
    ggplot2::aes(
      label = paste0(
        sprintf(
          "%.2f",
          Value
        ),
        "\n",
        "n=",
        N
      )
    ),
    vjust = -1.00,
    size = 2.75,
    lineheight = 0.88,
    show.legend = FALSE
  ) +
  
  # Regular Trial 3 labels below the points
  ggplot2::geom_text(
    data = maturity_t3_regular,
    ggplot2::aes(
      label = paste0(
        sprintf(
          "%.2f",
          Value
        ),
        "\n",
        "n=",
        N
      )
    ),
    vjust = 1.80,
    size = 2.75,
    lineheight = 0.88,
    show.legend = FALSE
  ) +
  
  # Juvenile balanced accuracy, Trial 2:
  # move label down and slightly left
  ggplot2::geom_text(
    data = maturity_t2_juvenile_ba,
    ggplot2::aes(
      label = paste0(
        sprintf(
          "%.2f",
          Value
        ),
        "\n",
        "n=",
        N
      )
    ),
    nudge_x = -0.10,
    nudge_y = -0.075,
    hjust = 1,
    vjust = 1,
    size = 2.75,
    lineheight = 0.88,
    show.legend = FALSE
  ) +
  
  # Juvenile balanced accuracy, Trial 3:
  # move label upward and slightly right
  ggplot2::geom_text(
    data = maturity_t3_juvenile_ba,
    ggplot2::aes(
      label = paste0(
        sprintf(
          "%.2f",
          Value
        ),
        "\n",
        "n=",
        N
      )
    ),
    nudge_x = 0.10,
    nudge_y = 0.075,
    hjust = 0,
    vjust = 0,
    size = 2.75,
    lineheight = 0.88,
    show.legend = FALSE
  ) +
  
  ggplot2::facet_wrap(
    facets = ggplot2::vars(
      Metric
    ),
    ncol = 2
  ) +
  
  ggplot2::scale_color_manual(
    values = trial_colors
  ) +
  
  ggplot2::scale_shape_manual(
    values = trial_shapes
  ) +
  
  ggplot2::scale_y_continuous(
    limits = c(
      0,
      1.06
    ),
    breaks = seq(
      0,
      1,
      by = 0.2
    )
  ) +
  
  ggplot2::labs(
    title = "All-age predictions by maturity class",
    subtitle = "Genes-only model evaluated within each maturity group.",
    x = NULL,
    y = "Nested LOOCV performance",
    color = "Analysis",
    shape = "Analysis"
  ) +
  
  theme_manuscript() +
  
  # Trial encoding is already defined in the shared legend below Panels A and B.
  ggplot2::theme(
    legend.position = "none",
    axis.text.x = ggplot2::element_text(
      face = "bold",
      size = 8.5
    ),
    plot.margin = ggplot2::margin(
      t = 10,
      r = 18,
      b = 12,
      l = 10
    )
  )


# ==============================================================================
# 18. PREPARE OUT-OF-FOLD PREDICTIONS
# ==============================================================================

prepare_predictions <- function(
    prediction_table,
    trial_label
) {
  
  prediction_table |>
    dplyr::filter(
      Model == "NestedClean_genesOnly"
    ) |>
    dplyr::transmute(
      Sample = as.character(Sample),
      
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
      ),
      
      ProbabilityMale = as.numeric(
        P_Male_NestedLOOCV
      ),
      
      Correctness = factor(
        dplyr::if_else(
          Correct_0.5,
          "Correct",
          "Incorrect"
        ),
        levels = c(
          "Correct",
          "Incorrect"
        )
      ),
      
      Trial = factor(
        trial_label,
        levels = c(
          "All genes",
          "ZP1 excluded"
        )
      )
    )
}


prediction_plot_data <- dplyr::bind_rows(
  prepare_predictions(
    t2_predictions,
    "All genes"
  ),
  prepare_predictions(
    t3_predictions,
    "ZP1 excluded"
  )
)


# ==============================================================================
# 19–20. PANEL D — OUT-OF-FOLD PROBABILITIES
#
# Single ggplot:
# - preserves the full plotting area
# - places probability-region labels outside the right edge
# - does not create an additional patchwork panel or panel letter
# ==============================================================================

panel_d <- ggplot2::ggplot(
  prediction_plot_data,
  ggplot2::aes(
    x = Sex,
    y = ProbabilityMale
  )
) +
  
  # ---------------------------------------------------------------------------
# Probability regions
# ---------------------------------------------------------------------------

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
  
  # ---------------------------------------------------------------------------
# Decision thresholds
# ---------------------------------------------------------------------------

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
  
  # ---------------------------------------------------------------------------
# Distribution summaries and individual outer-fold predictions
# ---------------------------------------------------------------------------

ggplot2::geom_boxplot(
  width = 0.30,
  fill = "white",
  color = "#444444",
  linewidth = 0.60,
  outlier.shape = NA,
  alpha = 0.82
) +
  
  ggplot2::geom_point(
    ggplot2::aes(
      shape = Maturity,
      fill = Correctness
    ),
    position = ggplot2::position_jitter(
      width = 0.10,
      height = 0,
      seed = 260731
    ),
    size = 3.0,
    color = "#111111",
    stroke = 0.70
  ) +
  
  # ---------------------------------------------------------------------------
# Separate T2 and T3
# ---------------------------------------------------------------------------

ggplot2::facet_wrap(
  facets = ggplot2::vars(
    Trial
  ),
  ncol = 2
) +
  
  # ---------------------------------------------------------------------------
# External probability-region labels
#
# x = Inf anchors the labels to the right edge of each facet.
# hjust < 0 moves them outside the plotting area.
# ---------------------------------------------------------------------------

ggplot2::annotate(
  geom = "text",
  x = Inf,
  y = 0.85,
  label = "Male-like",
  hjust = -0.12,
  size = 3.0,
  fontface = "bold",
  color = "#444444"
) +
  
  ggplot2::annotate(
    geom = "text",
    x = Inf,
    y = 0.50,
    label = "Intermediate",
    hjust = -0.12,
    size = 3.0,
    fontface = "bold",
    color = "#444444"
  ) +
  
  ggplot2::annotate(
    geom = "text",
    x = Inf,
    y = 0.15,
    label = "Female-like",
    hjust = -0.12,
    size = 3.0,
    fontface = "bold",
    color = "#444444"
  ) +
  
  # ---------------------------------------------------------------------------
# Manual scales
# ---------------------------------------------------------------------------

ggplot2::scale_shape_manual(
  values = c(
    Adult = 21,
    `Sub-adult` = 22,
    Juvenile = 24
  ),
  drop = FALSE
) +
  
  ggplot2::scale_fill_manual(
    values = correctness_colors,
    drop = FALSE
  ) +
  
  # ---------------------------------------------------------------------------
# Expanded vertical range preserves points at 0 and 1
# ---------------------------------------------------------------------------

ggplot2::scale_y_continuous(
  breaks = seq(
    0,
    1,
    by = 0.2
  ),
  expand = ggplot2::expansion(
    mult = c(
      0.035,
      0.035
    )
  )
) +
  
  ggplot2::coord_cartesian(
    ylim = c(
      -0.035,
      1.055
    ),
    clip = "off"
  ) +
  
  # ---------------------------------------------------------------------------
# Labels
# ---------------------------------------------------------------------------

ggplot2::labs(
  title = "All-age outer-fold male scores by observed sex",
  subtitle = "Genes-only nested LOOCV; thresholds at 0.3, 0.5 and 0.7.",
  x = "Observed sex",
  y = "Out-of-fold probability of Male",
  shape = "Maturity",
  fill = "Binary prediction"
) +
  
  theme_manuscript() +
  
  # ---------------------------------------------------------------------------
# Two separate legend rows
# ---------------------------------------------------------------------------

ggplot2::guides(
  shape = ggplot2::guide_legend(
    order = 1,
    nrow = 1,
    title.position = "left",
    override.aes = list(
      fill = "white"
    )
  ),
  
  fill = ggplot2::guide_legend(
    order = 2,
    nrow = 1,
    title.position = "left",
    override.aes = list(
      shape = 21
    )
  )
) +
  
  ggplot2::theme(
    legend.position = "bottom",
    legend.box = "vertical",
    legend.direction = "horizontal",
    legend.box.just = "left",
    
    legend.spacing.y = grid::unit(
      0.08,
      "cm"
    ),
    
    legend.margin = ggplot2::margin(
      t = 3,
      r = 0,
      b = 0,
      l = 0
    ),
    
    axis.text.x = ggplot2::element_text(
      face = "bold"
    ),
    
    # Extra right margin provides room for the three external labels.
    plot.margin = ggplot2::margin(
      t = 10,
      r = 72,
      b = 12,
      l = 10
    )
  )


# ==============================================================================
# 21. PREPARE FEATURE STABILITY
# ==============================================================================

summarize_feature_stability <- function(
    frequency_table,
    trial_label
) {
  
  frequency_table |>
    dplyr::group_by(
      Feature
    ) |>
    dplyr::summarise(
      ModelsSelected = dplyr::n_distinct(
        Model
      ),
      
      TotalNonzeroFrequency = sum(
        NestedLOOCV_nonzero_frequency,
        na.rm = TRUE
      ),
      
      .groups = "drop"
    ) |>
    dplyr::mutate(
      Trial = trial_label
    )
}


t2_stability <- summarize_feature_stability(
  t2_feature_frequency,
  "All genes"
)

t3_stability <- summarize_feature_stability(
  t3_feature_frequency,
  "ZP1 excluded"
)


top_stable_features <- dplyr::bind_rows(
  t2_stability,
  t3_stability
) |>
  dplyr::group_by(
    Feature
  ) |>
  dplyr::summarise(
    CrossTrialModelsSelected = sum(
      ModelsSelected
    ),
    
    CrossTrialTotalFrequency = sum(
      TotalNonzeroFrequency
    ),
    
    .groups = "drop"
  ) |>
  dplyr::arrange(
    dplyr::desc(
      CrossTrialModelsSelected
    ),
    dplyr::desc(
      CrossTrialTotalFrequency
    )
  ) |>
  dplyr::slice_head(
    n = 15
  ) |>
  dplyr::pull(
    Feature
  )


stability_plot_data <- dplyr::bind_rows(
  t2_stability,
  t3_stability
) |>
  dplyr::filter(
    Feature %in% top_stable_features
  ) |>
  dplyr::mutate(
    Trial = factor(
      Trial,
      levels = c(
        "All genes",
        "ZP1 excluded"
      )
    )
  )


feature_order <- stability_plot_data |>
  dplyr::group_by(
    Feature
  ) |>
  dplyr::summarise(
    Total = sum(
      TotalNonzeroFrequency
    ),
    .groups = "drop"
  ) |>
  dplyr::arrange(
    Total
  ) |>
  dplyr::pull(
    Feature
  )


stability_plot_data <- stability_plot_data |>
  dplyr::mutate(
    Feature = factor(
      Feature,
      levels = feature_order
    )
  )


# ==============================================================================
# 22. PANEL E — FEATURE STABILITY
# ==============================================================================

stability_plot_data$FeatureY <- as.numeric(stability_plot_data$Feature) + ifelse(stability_plot_data$Trial=="All genes",-.11,.11)

panel_e <- ggplot2::ggplot(
  stability_plot_data,
  ggplot2::aes(
    x = TotalNonzeroFrequency,
    y = FeatureY,
    color = Trial,
    shape = Trial
  )
) +
  ggplot2::geom_segment(
    ggplot2::aes(
      x = 0,
      xend = TotalNonzeroFrequency,
      yend = FeatureY
    ),
    linewidth = 0.55,
    alpha = 0.55
  ) +
  ggplot2::geom_point(
    size = 3.2
  ) +
  ggplot2::scale_y_continuous(breaks=seq_along(feature_order),labels=feature_order) +
  ggplot2::scale_color_manual(
    values = trial_colors
  ) +
  ggplot2::scale_shape_manual(
    values = trial_shapes
  ) +
  ggplot2::labs(
    title = "Cumulative selection frequency across models",
    subtitle = NULL,
    x = "Cumulative nonzero frequency across nested LOOCV folds",
    y = NULL,
    color = "Analysis",
    shape = "Analysis"
  ) +
  theme_manuscript() +
  ggplot2::theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    axis.text.y = ggplot2::element_text(
      face = "bold",
      size = 8.2
    ),
    plot.margin = ggplot2::margin(
      t = 18,
      r = 24,
      b = 10,
      l = 10
    )
  )


# ==============================================================================
# 23. PREPARE ANIMAL_031_TOKEN PROJECTIONS
# ==============================================================================

prepare_nb32 <- function(
    nb32_table,
    trial_label
) {
  
  nb32_table |>
    dplyr::filter(
      Model %in% model_order
    ) |>
    dplyr::transmute(
      Model = factor(
        Model,
        levels = model_order
      ),
      
      ModelLabel = factor(
        dplyr::recode(
          as.character(Model),
          !!!nb32_model_labels
        ),
        levels = unname(
          nb32_model_labels[
            model_order
          ]
        )
      ),
      
      ProbabilityMale = as.numeric(
        P_Male_final_model
      ),
      
      ProjectedClass = factor(
        PredictedClass_3level,
        levels = c(
          "Female-like",
          "Intermediate",
          "Male-like"
        )
      ),
      
      Trial = factor(
        trial_label,
        levels = c(
          "All genes",
          "ZP1 excluded"
        )
      )
    )
}


nb32_plot_data <- dplyr::bind_rows(
  prepare_nb32(
    t2_nb32,
    "All genes"
  ),
  prepare_nb32(
    t3_nb32,
    "ZP1 excluded"
  )
) |>
  dplyr::mutate(
    ProbabilityLabel = paste0(
      sprintf(
        "%.2f",
        ProbabilityMale
      ),
      " ",
      dplyr::recode(
        as.character(
          ProjectedClass
        ),
        `Female-like` = "(F)",
        Intermediate = "(I)",
        `Male-like` = "(M)",
        .default = "(?)"
      )
    )
  )

# Stagger probability labels vertically so that Trial 2 and Trial 3 remain
# readable when their probabilities are similar.

nb32_plot_data <- nb32_plot_data |>
  dplyr::mutate(
    LabelOffset = dplyr::case_when(
      Trial == "All genes" ~
        0.035,
      
      Trial == "ZP1 excluded" ~
        0.14,
      
      TRUE ~
        0.055
    ),
    
    # The two Genes + TL/weight estimates are especially close.
    # Increase their vertical separation.
    
    LabelOffset = dplyr::case_when(
      Model == "NestedClean_genesPlusTLWeight" &
        Trial == "All genes" ~
        0.045,
      
      Model == "NestedClean_genesPlusTLWeight" &
        Trial == "ZP1 excluded" ~
        0.135,
      
      TRUE ~
        LabelOffset
    ),
    
    LabelY = ProbabilityMale +
      LabelOffset
  )

# ==============================================================================
# 24. PANEL F — VERTICAL ANIMAL_031_TOKEN PROJECTION
# ==============================================================================

panel_f <- ggplot2::ggplot(
  nb32_plot_data,
  ggplot2::aes(
    x = ModelLabel,
    y = ProbabilityMale,
    color = Trial,
    shape = Trial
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
      width = 0.46
    ),
    size = 4.1,
    stroke = 0.90
  ) +
  
  ggplot2::geom_text(
    ggplot2::aes(
      y = LabelY,
      label = ProbabilityLabel
    ),
    position = ggplot2::position_dodge(
      width = 0.46
    ),
    vjust = 0,
    size = 2.80,
    fontface = "bold",
    show.legend = FALSE
  ) +
  
  ggplot2::scale_color_manual(
    values = trial_colors
  ) +
  
  ggplot2::scale_shape_manual(
    values = trial_shapes
  ) +
  
  ggplot2::scale_y_continuous(
    breaks = seq(
      0,
      1,
      by = 0.2
    ),
    expand = ggplot2::expansion(
      mult = c(
        0.02,
        0.15
      )
    )
  ) +
  
  ggplot2::coord_cartesian(
    ylim = c(
      0,
      1.18
    ),
    clip = "off"
  ) +
  
  ggplot2::labs(
    title = "ANIMAL_031_TOKEN projections depend on the training cohort",
    subtitle = "Separate final-model projections; F/I/M are descriptive score regions.",
    x = NULL,
    y = "Post hoc probability of Male",
    color = "Analysis",
    shape = "Analysis"
  ) +
  
  theme_manuscript() +
  
  ggplot2::theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    axis.text.x = ggplot2::element_text(
      face = "bold",
      size = 7.8,
      lineheight = 0.88,
      margin = ggplot2::margin(
        t = 5
      )
    ),
    plot.margin = ggplot2::margin(
      t = 18,
      r = 10,
      b = 10,
      l = 24
    )
  )


# ==============================================================================
# 25. COMBINE FIGURE
# ==============================================================================

# A and B share one legend positioned below both panels.

top_row <- panel_a + panel_b +
  patchwork::plot_layout(
    widths = c(
      1,
      1
    ),
    guides = "collect"
  ) &
  ggplot2::theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box = "horizontal",
    legend.justification = "center"
  )


middle_row <- panel_c + panel_d +
  patchwork::plot_layout(
    widths = c(
      0.84,
      1.16
    ),
    guides = "keep"
  )


bottom_row <- panel_e + panel_f +
  patchwork::plot_layout(
    widths = c(
      0.94,
      1.06
    ),
    guides = "keep"
  )


figure_5 <- top_row / middle_row / bottom_row +
  patchwork::plot_layout(
    heights = c(
      1.04,
      1.38,
      1.12
    )
  ) +
  patchwork::plot_annotation(
    tag_levels = "A",
    
    title = "Nested validation of sex-associated multigene models",
    
    subtitle = paste0(
      "Elastic-net glmnet models in 48 wild ",
      "Crocodylus moreletii individuals with known sex"
    ),
    
    caption = paste0(
      "Selection frequency is descriptive, not permutation-calibrated evidence.\nValidation uses nested LOOCV. ",
      "Adults-only and subadult-adult models use distinct training cohorts. ",
      "ANIMAL_031_TOKEN was excluded from training and is shown only as an exploratory ",
      "post hoc projection."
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
        size = 8.3,
        color = "#444444",
        hjust = 0
      ),
      
      plot.tag = ggplot2::element_text(
        face = "bold",
        size = 14
      ),
      
      plot.margin = ggplot2::margin(
        12,
        12,
        12,
        12
      )
    )
  )


# ==============================================================================
# 26. SAVE PANEL DATA
# ==============================================================================

utils::write.csv(
  performance_plot_data,
  file.path(
    output_dir,
    "Figure5_panelsAB_overall_performance.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  maturity_plot_data,
  file.path(
    output_dir,
    "Figure5_panelC_performance_by_maturity.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  prediction_plot_data,
  file.path(
    output_dir,
    "Figure5_panelD_nested_predictions.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  stability_plot_data,
  file.path(
    output_dir,
    "Figure5_panelE_feature_stability.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  nb32_plot_data,
  file.path(
    output_dir,
    "Figure5_panelF_ANIMAL_031_TOKEN_projection.csv"
  ),
  row.names = FALSE
)


# ==============================================================================
# 27. SAVE INDIVIDUAL PANELS
# ==============================================================================

panel_list <- list(
  A_AUC = panel_a,
  B_balanced_accuracy = panel_b,
  C_performance_by_maturity = panel_c,
  D_out_of_fold_probabilities = panel_d,
  E_feature_stability = panel_e,
  F_ANIMAL_031_TOKEN_projection = panel_f
)

for (panel_name in names(panel_list)) {
  
  ggplot2::ggsave(
    filename = file.path(
      output_dir,
      paste0(
        "Figure5_",
        panel_name,
        ".pdf"
      )
    ),
    plot = panel_list[[panel_name]],
    width = 7.5,
    height = 6.5,
    units = "in",
    device = grDevices::cairo_pdf,
    limitsize = FALSE
  )
}


# ==============================================================================
# 28. SAVE COMPLETE FIGURE
# ==============================================================================

pdf_file <- file.path(
  output_dir,
  "Figure5_nested_glmnet_T2_vs_T3_ANIMAL_031_TOKEN.pdf"
)

png_file <- file.path(
  output_dir,
  "Figure5_nested_glmnet_T2_vs_T3_ANIMAL_031_TOKEN.png"
)

tiff_file <- file.path(
  output_dir,
  "Figure5_nested_glmnet_T2_vs_T3_ANIMAL_031_TOKEN.tiff"
)


ggplot2::ggsave(
  filename = pdf_file,
  plot = figure_5,
  width = figure_width_in,
  height = figure_height_in,
  units = "in",
  device = grDevices::cairo_pdf,
  limitsize = FALSE
)

ggplot2::ggsave(
  filename = png_file,
  plot = figure_5,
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
    "Figure5_nested_glmnet_T2_vs_T3_ANIMAL_031_TOKEN.svg"
  )
  
  ggplot2::ggsave(
    filename = svg_file,
    plot = figure_5,
    width = figure_width_in,
    height = figure_height_in,
    units = "in",
    device = svglite::svglite,
    bg = "white",
    limitsize = FALSE
  )
}


# ==============================================================================
# 29. SAVE SESSION INFORMATION
# ==============================================================================

capture.output(
  sessionInfo(),
  file = file.path(
    output_dir,
    "sessionInfo_Figure5.txt"
  )
)


# ==============================================================================
# 30. DISPLAY AND COMPLETION MESSAGE
# ==============================================================================

print(
  figure_5
)

message("")
message("Figure 5 completed.")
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