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
# Figure_captive_inclusion_FINAL.R
#
# SexBaseline Paper 1
#
# PURPOSE
# -------
# Summarize the captive-inclusion and validation-framework sensitivity analyses.
#
# PANEL A
#   Pooled nested LOOCV versus repeated stratified 80/20.
#   Same 53-individual pooled cohort.
#   Shows AUC and Balanced Accuracy.
#
# PANEL B
#   Captive-domain performance under:
#     1. Wild-only model -> external captive projection
#     2. Pooled nested LOOCV
#     3. Leave-one-captive-out
#
#   Metrics:
#     - Accuracy
#     - Balanced Accuracy
#     - Male sensitivity
#
# PANEL C
#   P(Male) for all five captive individuals under:
#     1. Wild-only external projection
#     2. Pooled nested LOOCV
#     3. Leave-one-captive-out
#     4. Repeated stratified 80/20 median + IQR
#
# IMPORTANT
# ---------
# - Uses genes-only glmnet models throughout.
# - T2 = ZP1 available.
# - T3 = ZP1 excluded.
# - Corrected AUC values are used.
# - No model is refitted here.
# - ANIMAL_031_TOKEN is not involved.
# ==============================================================================


# ==============================================================================
# 1. CLEAN SESSION
# ==============================================================================

# Isolated script; do not erase the user workspace.
gc()

options(
  stringsAsFactors = FALSE,
  scipen = 999,
  width = 180
)

while (grDevices::dev.cur() > 1) {
  grDevices::dev.off()
}


# ==============================================================================
# 2. REQUIRED PACKAGES
# ==============================================================================

required_packages <- c(
  "dplyr",
  "tidyr",
  "stringr",
  "ggplot2",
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
# 3. Verified source adapters; explicit data, no historical searches
revision_root <- final_root
output_dir <- file.path(final_root,"figures","Figure7")
dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
# 7. FORMATTING CONSTANTS
# ==============================================================================

# Okabe-Ito
trial2_color <- "#0072B2"
trial3_color <- "#D55E00"

trial_colors <- c(
  "All genes" = trial2_color,
  "ZP1 excluded" = trial3_color
)

trial_shapes <- c(
  "All genes" = 21,
  "ZP1 excluded" = 24
)

validation_shapes <- c(
  "Nested LOOCV" = 21,
  "Repeated 80/20" = 24
)

captive_method_shapes <- c(
  "Wild-only projection" = 21,
  "Pooled nested LOOCV" = 22,
  "Leave-one-captive-out" = 23,
  "Repeated 80/20" = 24
)

female_like_threshold <- 0.30
binary_threshold <- 0.50
male_like_threshold <- 0.70

base_font_size <- 12.5


# ==============================================================================
# 8. HELPER FUNCTIONS
# ==============================================================================

standardize_trial <- function(x) {
  
  x <- as.character(
    x
  )
  
  dplyr::case_when(
    stringr::str_detect(
      x,
      "Trial ?2|Trial2"
    ) ~
      "All genes",
    
    stringr::str_detect(
      x,
      "Trial ?3|Trial3|without_ZP1"
    ) ~
      "ZP1 excluded",
    
    TRUE ~
      x
  )
}


theme_paper <- function() {
  
  ggplot2::theme_classic(
    base_size = base_font_size
  ) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        face = "bold",
        size = 14,
        margin = ggplot2::margin(
          b = 6
        )
      ),
      
      plot.subtitle = ggplot2::element_text(
        size = 10.5,
        lineheight = 1.05,
        margin = ggplot2::margin(
          b = 7
        )
      ),
      
      axis.title = ggplot2::element_text(
        size = 11.5
      ),
      
      axis.text = ggplot2::element_text(
        size = 10.5
      ),
      
      strip.text = ggplot2::element_text(
        face = "bold",
        size = 11
      ),
      
      legend.title = ggplot2::element_text(
        face = "bold",
        size = 10.2
      ),
      
      legend.text = ggplot2::element_text(
        size = 9.8
      ),
      
      legend.position = "bottom",
      
      legend.box = "vertical",
      
      plot.margin = ggplot2::margin(
        8,
        10,
        8,
        10
      )
    )
}


calculate_binary_performance <- function(
    data,
    probability_column
) {
  
  temporary_data <- data |>
    dplyr::filter(
      Sex %in% c(
        "Female",
        "Male"
      ),
      is.finite(
        .data[[probability_column]]
      )
    ) |>
    dplyr::mutate(
      PredictedSex = dplyr::if_else(
        .data[[probability_column]] >= 0.50,
        "Male",
        "Female"
      )
    )
  
  TP <- sum(
    temporary_data$Sex == "Male" &
      temporary_data$PredictedSex == "Male",
    na.rm = TRUE
  )
  
  TN <- sum(
    temporary_data$Sex == "Female" &
      temporary_data$PredictedSex == "Female",
    na.rm = TRUE
  )
  
  FP <- sum(
    temporary_data$Sex == "Female" &
      temporary_data$PredictedSex == "Male",
    na.rm = TRUE
  )
  
  FN <- sum(
    temporary_data$Sex == "Male" &
      temporary_data$PredictedSex == "Female",
    na.rm = TRUE
  )
  
  sensitivity <- if (
    TP + FN > 0
  ) {
    TP / (TP + FN)
  } else {
    NA_real_
  }
  
  specificity <- if (
    TN + FP > 0
  ) {
    TN / (TN + FP)
  } else {
    NA_real_
  }
  
  balanced_accuracy <- if (
    is.finite(
      sensitivity
    ) &&
    is.finite(
      specificity
    )
  ) {
    mean(
      c(
        sensitivity,
        specificity
      )
    )
  } else {
    NA_real_
  }
  
  data.frame(
    N = nrow(
      temporary_data
    ),
    
    Accuracy = mean(
      temporary_data$PredictedSex ==
        temporary_data$Sex
    ),
    
    BalancedAccuracy = balanced_accuracy,
    
    MaleSensitivity = sensitivity,
    
    FemaleSpecificity = specificity,
    
    TP = TP,
    TN = TN,
    FP = FP,
    FN = FN,
    
    stringsAsFactors = FALSE
  )
}


# ==============================================================================
# 9. Read corrected plotting tables
read_revision <- function(n) read.csv(file.path(revision_root,"data",n),stringsAsFactors=FALSE)
wild <- read_revision("figure7_wild_captive.csv")
t2_wild_captive <- wild[wild$Trial=="T2",];t3_wild_captive <- wild[wild$Trial=="T3",]
pooled_performance <- read_revision("figure7_pooled_performance.csv")
pooled_captive <- read_revision("figure7_pooled_captive.csv")
loco_predictions <- read_revision("figure7_loco.csv")
repeated_summary <- read_revision("figure7_split_summary.csv")
repeated_captive_summary <- read_revision("figure7_split_captive_summary.csv")
# 10. STANDARDIZE ORIGINAL WILD-ONLY PROJECTIONS
# ==============================================================================

t2_wild_captive <- t2_wild_captive |>
  dplyr::mutate(
    TrialPlot = "All genes"
  )

t3_wild_captive <- t3_wild_captive |>
  dplyr::mutate(
    TrialPlot = "ZP1 excluded"
  )

wild_captive <- dplyr::bind_rows(
  t2_wild_captive,
  t3_wild_captive
)


required_wild_columns <- c(
  "Sample",
  "Sex",
  "P_Male"
)

missing_wild_columns <- setdiff(
  required_wild_columns,
  colnames(
    wild_captive
  )
)

if (length(missing_wild_columns) > 0) {
  stop(
    "Original captive projection is missing: ",
    paste(
      missing_wild_columns,
      collapse = ", "
    )
  )
}


# ==============================================================================
# 11. STANDARDIZE OTHER TABLES
# ==============================================================================

pooled_performance <- pooled_performance |>
  dplyr::mutate(
    TrialPlot = standardize_trial(
      Trial
    )
  )

pooled_captive <- pooled_captive |>
  dplyr::mutate(
    TrialPlot = standardize_trial(
      Trial
    )
  )

loco_predictions <- loco_predictions |>
  dplyr::mutate(
    TrialPlot = standardize_trial(
      Trial
    )
  )

repeated_summary <- repeated_summary |>
  dplyr::mutate(
    TrialPlot = standardize_trial(
      Trial
    )
  )

repeated_captive_summary <- repeated_captive_summary |>
  dplyr::mutate(
    TrialPlot = standardize_trial(
      Trial
    )
  )


trial_levels <- c(
  "All genes",
  "ZP1 excluded"
)


# ==============================================================================
# 12. PANEL A DATA
#
# Same 53-individual pooled cohort:
#   Nested LOOCV vs repeated 80/20
#
# This is the clean validation-framework comparison.
# ==============================================================================

panel_a_nested <- pooled_performance |>
  dplyr::filter(
    Group == "Overall"
  ) |>
  dplyr::transmute(
    TrialPlot = TrialPlot,
    
    AUC = AUC,
    AUC_Lower = NA_real_,
    AUC_Upper = NA_real_,
    
    BalancedAccuracy = BalancedAccuracy,
    BalancedAccuracy_Lower = NA_real_,
    BalancedAccuracy_Upper = NA_real_,
    
    Validation = "Nested LOOCV"
  )


panel_a_repeated <- repeated_summary |>
  dplyr::transmute(
    TrialPlot = TrialPlot,
    
    AUC = AUC_median,
    AUC_Lower = AUC_Q1,
    AUC_Upper = AUC_Q3,
    
    BalancedAccuracy = BalancedAccuracy_median,
    BalancedAccuracy_Lower = BalancedAccuracy_Q1,
    BalancedAccuracy_Upper = BalancedAccuracy_Q3,
    
    Validation = "Repeated 80/20"
  )


panel_a_data <- dplyr::bind_rows(
  panel_a_nested,
  panel_a_repeated
) |>
  tidyr::pivot_longer(
    cols = c(
      AUC,
      BalancedAccuracy
    ),
    names_to = "Metric",
    values_to = "Estimate"
  )


panel_a_limits <- dplyr::bind_rows(
  panel_a_nested |>
    dplyr::transmute(
      TrialPlot = TrialPlot,
      Validation = Validation,
      Metric = "AUC",
      Lower = AUC_Lower,
      Upper = AUC_Upper
    ),
  
  panel_a_nested |>
    dplyr::transmute(
      TrialPlot = TrialPlot,
      Validation = Validation,
      Metric = "BalancedAccuracy",
      Lower = BalancedAccuracy_Lower,
      Upper = BalancedAccuracy_Upper
    ),
  
  panel_a_repeated |>
    dplyr::transmute(
      TrialPlot = TrialPlot,
      Validation = Validation,
      Metric = "AUC",
      Lower = AUC_Lower,
      Upper = AUC_Upper
    ),
  
  panel_a_repeated |>
    dplyr::transmute(
      TrialPlot = TrialPlot,
      Validation = Validation,
      Metric = "BalancedAccuracy",
      Lower = BalancedAccuracy_Lower,
      Upper = BalancedAccuracy_Upper
    )
)


panel_a_data <- panel_a_data |>
  dplyr::left_join(
    panel_a_limits,
    by = c(
      "TrialPlot",
      "Validation",
      "Metric"
    )
  ) |>
  dplyr::mutate(
    TrialPlot = factor(
      TrialPlot,
      levels = trial_levels
    ),
    
    Validation = factor(
      Validation,
      levels = c(
        "Nested LOOCV",
        "Repeated 80/20"
      )
    ),
    
    Metric = factor(
      Metric,
      levels = c(
        "AUC",
        "BalancedAccuracy"
      ),
      labels = c(
        "AUC",
        "Balanced accuracy"
      )
    )
  )


# ==============================================================================
# 13. PANEL A
# ==============================================================================

panel_a <- ggplot2::ggplot(
  panel_a_data,
  ggplot2::aes(
    x = Metric,
    y = Estimate,
    fill = TrialPlot,
    shape = Validation
  )
) +
  ggplot2::geom_hline(
    yintercept = 0.50,
    linetype = "dotted",
    linewidth = 0.65,
    color = "#666666"
  ) +
  ggplot2::geom_errorbar(
    data = panel_a_data |>
      dplyr::filter(
        Validation == "Repeated 80/20"
      ),
    ggplot2::aes(
      ymin = Lower,
      ymax = Upper,
      group = interaction(
        TrialPlot,
        Validation
      )
    ),
    position = ggplot2::position_dodge(
      width = 0.42
    ),
    width = 0.10,
    linewidth = 0.85,
    color = "#333333"
  ) +
  ggplot2::geom_point(
    position = ggplot2::position_dodge(
      width = 0.42
    ),
    size = 4.8,
    color = "#111111",
    stroke = 0.90
  ) +
  ggplot2::geom_text(
    ggplot2::aes(
      label = sprintf(
        "%.2f",
        Estimate
      ),
      color = TrialPlot
    ),
    position = ggplot2::position_dodge(
      width = 0.42
    ),
    vjust = -1.15,
    size = 3.55,
    fontface = "bold",
    show.legend = FALSE
  ) +
  ggplot2::scale_fill_manual(
    values = trial_colors,
    drop = FALSE
  ) +
  ggplot2::scale_color_manual(
    values = trial_colors,
    drop = FALSE
  ) +
  ggplot2::scale_shape_manual(
    values = validation_shapes,
    drop = FALSE
  ) +
  ggplot2::scale_y_continuous(
    limits = c(
      0.00,
      1.00
    ),
    breaks = seq(
      0,
      1.0,
      by = 0.2
    ),
    expand = ggplot2::expansion(
      mult = c(
        0.01,
        0.08
      )
    )
  ) +
  ggplot2::labs(
    title = "Validation framework",
    subtitle = "Nested LOOCV and repeated 80/20 median with IQR.",
    x = NULL,
    y = "Performance",
    fill = "Analysis",
    shape = "Validation"
  ) +
  theme_paper() +
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(
      face = "bold"
    )
  )


# ==============================================================================
# 14. PANEL B DATA
#
# Captive-domain performance:
#
# 1. Wild-only external projection
# 2. Pooled nested LOOCV
# 3. Leave-one-captive-out
# ==============================================================================

wild_performance <- dplyr::bind_rows(
  calculate_binary_performance(
    data = wild_captive |>
      dplyr::filter(
        TrialPlot == "All genes"
      ),
    probability_column = "P_Male"
  ) |>
    dplyr::mutate(
      TrialPlot = "All genes"
    ),
  
  calculate_binary_performance(
    data = wild_captive |>
      dplyr::filter(
        TrialPlot == "ZP1 excluded"
      ),
    probability_column = "P_Male"
  ) |>
    dplyr::mutate(
      TrialPlot = "ZP1 excluded"
    )
) |>
  dplyr::mutate(
    Method = "Wild-only projection"
  )


pooled_domain_performance <- dplyr::bind_rows(
  calculate_binary_performance(
    data = pooled_captive |>
      dplyr::filter(
        TrialPlot == "All genes"
      ),
    probability_column = "P_Male_NestedLOOCV"
  ) |>
    dplyr::mutate(
      TrialPlot = "All genes"
    ),
  
  calculate_binary_performance(
    data = pooled_captive |>
      dplyr::filter(
        TrialPlot == "ZP1 excluded"
      ),
    probability_column = "P_Male_NestedLOOCV"
  ) |>
    dplyr::mutate(
      TrialPlot = "ZP1 excluded"
    )
) |>
  dplyr::mutate(
    Method = "Pooled nested LOOCV"
  )


loco_domain_performance <- dplyr::bind_rows(
  calculate_binary_performance(
    data = loco_predictions |>
      dplyr::filter(
        TrialPlot == "All genes"
      ),
    probability_column = "P_Male"
  ) |>
    dplyr::mutate(
      TrialPlot = "All genes"
    ),
  
  calculate_binary_performance(
    data = loco_predictions |>
      dplyr::filter(
        TrialPlot == "ZP1 excluded"
      ),
    probability_column = "P_Male"
  ) |>
    dplyr::mutate(
      TrialPlot = "ZP1 excluded"
    )
) |>
  dplyr::mutate(
    Method = "Leave-one-captive-out"
  )


panel_b_data <- dplyr::bind_rows(
  wild_performance,
  pooled_domain_performance,
  loco_domain_performance
) |>
  dplyr::select(
    TrialPlot,
    Method,
    Accuracy,
    BalancedAccuracy,
    MaleSensitivity
  ) |>
  tidyr::pivot_longer(
    cols = c(
      Accuracy,
      BalancedAccuracy,
      MaleSensitivity
    ),
    names_to = "Metric",
    values_to = "Value"
  ) |>
  dplyr::mutate(
    TrialPlot = factor(
      TrialPlot,
      levels = trial_levels
    ),
    
    Method = factor(
      Method,
      levels = c(
        "Wild-only projection",
        "Pooled nested LOOCV",
        "Leave-one-captive-out"
      ),
      labels = c(
        "Wild-only\nprojection",
        "Pooled\nnested",
        "Leave-one-\ncaptive-out"
      )
    ),
    
    Metric = factor(
      Metric,
      levels = c(
        "Accuracy",
        "BalancedAccuracy",
        "MaleSensitivity"
      ),
      labels = c(
        "Accuracy",
        "Balanced accuracy",
        "Male sensitivity"
      )
    )
  )


# ==============================================================================
# 15. PANEL B
# ==============================================================================

panel_b <- ggplot2::ggplot(
  panel_b_data,
  ggplot2::aes(
    x = Method,
    y = Value,
    fill = TrialPlot,
    shape = TrialPlot
  )
) +
  ggplot2::geom_hline(
    yintercept = 0.50,
    linetype = "dotted",
    linewidth = 0.60,
    color = "#777777"
  ) +
  ggplot2::geom_point(
    position = ggplot2::position_dodge(
      width = 0.42
    ),
    size = 4.5,
    color = "#111111",
    stroke = 0.85
  ) +
  ggplot2::geom_text(
    ggplot2::aes(
      label = sprintf(
        "%.2f",
        Value
      ),
      color = TrialPlot
    ),
    position = ggplot2::position_dodge(
      width = 0.42
    ),
    vjust = -1.05,
    size = 3.25,
    fontface = "bold",
    show.legend = FALSE
  ) +
  ggplot2::facet_wrap(
    facets = ggplot2::vars(
      Metric
    ),
    nrow = 1
  ) +
  ggplot2::scale_fill_manual(
    values = trial_colors,
    drop = FALSE
  ) +
  ggplot2::scale_color_manual(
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
      1.05
    ),
    breaks = seq(
      0,
      1,
      by = 0.2
    )
  ) +
  ggplot2::labs(
    title = "Captive-domain performance",
    subtitle = "Adding captive-labelled samples does not recover the captive male.",
    x = NULL,
    y = "Classification performance",
    fill = "Analysis",
    shape = "Analysis"
  ) +
  theme_paper() +
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(
      size = 9.3,
      lineheight = 0.95
    ),
    
    strip.text = ggplot2::element_text(
      face = "bold",
      size = 10.3
    )
  )


# ==============================================================================
# 16. PANEL C DATA — POINT ESTIMATES
# ==============================================================================

wild_prediction_points <- wild_captive |>
  dplyr::transmute(
    TrialPlot = TrialPlot,
    Sample = Sample,
    Sex = Sex,
    Method = "Wild-only projection",
    PMale = P_Male,
    Lower = NA_real_,
    Upper = NA_real_
  )


pooled_prediction_points <- pooled_captive |>
  dplyr::transmute(
    TrialPlot = TrialPlot,
    Sample = Sample,
    Sex = Sex,
    Method = "Pooled nested LOOCV",
    PMale = P_Male_NestedLOOCV,
    Lower = NA_real_,
    Upper = NA_real_
  )


loco_prediction_points <- loco_predictions |>
  dplyr::transmute(
    TrialPlot = TrialPlot,
    Sample = Sample,
    Sex = Sex,
    Method = "Leave-one-captive-out",
    PMale = P_Male,
    Lower = NA_real_,
    Upper = NA_real_
  )


repeated_prediction_points <- repeated_captive_summary |>
  dplyr::transmute(
    TrialPlot = TrialPlot,
    Sample = Sample,
    Sex = Sex,
    Method = "Repeated 80/20",
    PMale = PMale_median,
    Lower = PMale_Q1,
    Upper = PMale_Q3
  )


panel_c_data <- dplyr::bind_rows(
  wild_prediction_points,
  pooled_prediction_points,
  loco_prediction_points,
  repeated_prediction_points
)


# ==============================================================================
# 17. PANEL C — SAMPLE ORDER AND VERTICAL OFFSETS
# ==============================================================================

sample_order <- c(
  "ANIMAL_001_TOKEN",
  "ANIMAL_003_TOKEN",
  "ANIMAL_004_TOKEN",
  "ANIMAL_005_TOKEN",
  "ANIMAL_002_TOKEN"
)

sample_labels <- c(
  "ANIMAL_001_TOKEN (F)",
  "ANIMAL_003_TOKEN (F)",
  "ANIMAL_004_TOKEN (F)",
  "ANIMAL_005_TOKEN (F)",
  "ANIMAL_002_TOKEN (M)"
)

method_offsets <- c(
  "Wild-only projection" = 0.24,
  "Pooled nested LOOCV" = 0.08,
  "Leave-one-captive-out" = -0.08,
  "Repeated 80/20" = -0.24
)


panel_c_data <- panel_c_data |>
  dplyr::mutate(
    TrialPlot = factor(
      TrialPlot,
      levels = trial_levels
    ),
    
    SampleIndex = match(
      Sample,
      sample_order
    ),
    
    Method = factor(
      Method,
      levels = c(
        "Wild-only projection",
        "Pooled nested LOOCV",
        "Leave-one-captive-out",
        "Repeated 80/20"
      )
    ),
    
    YPlot =
      SampleIndex +
      unname(
        method_offsets[
          as.character(
            Method
          )
        ]
      )
  )


if (
  any(
    is.na(
      panel_c_data$SampleIndex
    )
  )
) {
  stop(
    "Unexpected captive sample detected in Panel C."
  )
}


# ==============================================================================
# 18. PANEL C
# ==============================================================================

panel_c <- ggplot2::ggplot(
  panel_c_data,
  ggplot2::aes(
    x = PMale,
    y = YPlot,
    fill = TrialPlot,
    shape = Method
  )
) +
  ggplot2::annotate(
    geom = "rect",
    xmin = 0,
    xmax = female_like_threshold,
    ymin = -Inf,
    ymax = Inf,
    fill = "#F0F0F0"
  ) +
  ggplot2::annotate(
    geom = "rect",
    xmin = female_like_threshold,
    xmax = male_like_threshold,
    ymin = -Inf,
    ymax = Inf,
    fill = "#FAFAFA"
  ) +
  ggplot2::annotate(
    geom = "rect",
    xmin = male_like_threshold,
    xmax = 1,
    ymin = -Inf,
    ymax = Inf,
    fill = "#E8E8E8"
  ) +
  ggplot2::geom_vline(
    xintercept = binary_threshold,
    linetype = "longdash",
    linewidth = 0.75,
    color = "#333333"
  ) +
  ggplot2::geom_vline(
    xintercept = c(
      female_like_threshold,
      male_like_threshold
    ),
    linetype = "dotted",
    linewidth = 0.55,
    color = "#666666"
  ) +
  ggplot2::geom_segment(
    data = panel_c_data |>
      dplyr::filter(
        Method == "Repeated 80/20",
        is.finite(
          Lower
        ),
        is.finite(
          Upper
        )
      ),
    ggplot2::aes(
      x = Lower,
      xend = Upper,
      y = YPlot,
      yend = YPlot,
      color = TrialPlot
    ),
    inherit.aes = FALSE,
    linewidth = 1.35,
    lineend = "round",
    show.legend = FALSE
  ) +
  ggplot2::geom_point(
    size = 4.25,
    color = "#111111",
    stroke = 0.85
  ) +
  ggplot2::facet_wrap(
    facets = ggplot2::vars(
      TrialPlot
    ),
    nrow = 1
  ) +
  ggplot2::scale_fill_manual(
    values = trial_colors,
    drop = FALSE
  ) +
  ggplot2::scale_color_manual(
    values = trial_colors,
    drop = FALSE
  ) +
  ggplot2::scale_shape_manual(
    values = captive_method_shapes,
    drop = FALSE
  ) +
  ggplot2::scale_x_continuous(
    limits = c(
      0,
      1
    ),
    breaks = seq(
      0,
      1,
      by = 0.2
    ),
    expand = ggplot2::expansion(
      mult = c(
        0.01,
        0.01
      )
    )
  ) +
  ggplot2::scale_y_continuous(
    breaks = seq_along(
      sample_order
    ),
    labels = sample_labels,
    limits = c(
      0.55,
      5.45
    )
  ) +
  ggplot2::labs(
    title = "Captive individual predictions across sensitivity analyses",
    subtitle = "Repeated 80/20 is shown as median P(Male) with IQR; other approaches show single held-out or exploratory-projection estimates.",
    x = "Probability of Male",
    y = NULL,
    fill = "Analysis",
    shape = "Evaluation"
  ) +
  theme_paper() +
  ggplot2::theme(
    axis.text.y = ggplot2::element_text(
      face = "bold",
      size = 10.8
    ),
    
    strip.text = ggplot2::element_text(
      face = "bold",
      size = 11.5
    ),
    
    panel.spacing.x = grid::unit(
      1.2,
      "lines"
    )
  )


# ==============================================================================
# 19. Final legend clarity; retain accepted method/validation shapes
panel_a <- panel_a + ggplot2::guides(fill=ggplot2::guide_legend(override.aes=list(shape=21,color="#111111")))
panel_c <- panel_c + ggplot2::guides(fill=ggplot2::guide_legend(override.aes=list(shape=21,color="#111111")))
# 19. COMBINE FIGURE
# ==============================================================================

top_row <- panel_a + panel_b +
  patchwork::plot_layout(
    widths = c(
      0.78,
      1.22
    )
  )


final_figure <- top_row / panel_c +
  patchwork::plot_layout(
    heights = c(
      0.92,
      1.08
    )
  ) +
  patchwork::plot_annotation(
    title = "Captive-inclusion and validation-framework sensitivity analysis",
    subtitle = paste0(
      "Pooled nested validation and repeated 80/20 partitions are shown separately; ",
      "captive-domain predictions include only one male and remain ",
      "exploratory."
    ),
    tag_levels = "A",
    theme = ggplot2::theme(
      plot.title = ggplot2::element_text(
        face = "bold",
        size = 18,
        margin = ggplot2::margin(
          b = 5
        )
      ),
      
      plot.subtitle = ggplot2::element_text(
        size = 11.5,
        margin = ggplot2::margin(
          b = 10
        )
      ),
      
      plot.tag = ggplot2::element_text(
        face = "bold",
        size = 15
      )
    )
  )


# ==============================================================================
# 20. SAVE FIGURE
# ==============================================================================

figure_width_in <- 18.5
figure_height_in <- 13.5

pdf_file <- file.path(
  output_dir,
  "Figure_captive_inclusion_validation_FINAL.pdf"
)

png_file <- file.path(
  output_dir,
  "Figure_captive_inclusion_validation_FINAL.png"
)

tiff_file <- file.path(
  output_dir,
  "Figure_captive_inclusion_validation_FINAL.tiff"
)


ggplot2::ggsave(
  filename = pdf_file,
  plot = final_figure,
  width = figure_width_in,
  height = figure_height_in,
  units = "in",
  device = grDevices::cairo_pdf,
  limitsize = FALSE
)

ggplot2::ggsave(
  filename = png_file,
  plot = final_figure,
  width = figure_width_in,
  height = figure_height_in,
  units = "in",
  dpi = export_png_dpi,
  bg = "white",
  limitsize = FALSE
)




# ==============================================================================
# 21. SAVE PLOTTING TABLES
# ==============================================================================

utils::write.csv(
  panel_a_data,
  file.path(
    output_dir,
    "Figure_panelA_validation_performance_data.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  panel_b_data,
  file.path(
    output_dir,
    "Figure_panelB_captive_performance_data.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  panel_c_data,
  file.path(
    output_dir,
    "Figure_panelC_captive_predictions_data.csv"
  ),
  row.names = FALSE
)


# ==============================================================================
# 22. SESSION INFO
# ==============================================================================

capture.output(
  sessionInfo(),
  file = file.path(
    output_dir,
    "sessionInfo_Figure_captive_inclusion_validation_FINAL.txt"
  )
)


# ==============================================================================
# 23. DISPLAY AND SUMMARY
# ==============================================================================

print(
  final_figure
)

message("")
message("============================================================")
message("FINAL CAPTIVE-INCLUSION FIGURE COMPLETED")
message("============================================================")
message("")
message("Original T2 captive file:")
message("Verified final48_v2 captive projections; internal identifier T2")
message("")
message("Original T3 captive file:")
message("Verified final48_v2 captive projections; internal identifier T3")
message("")
message("PDF:")
message(pdf_file)
message("")
message("PNG:")
message(png_file)
message("")


message("")
message("Panel B captive-domain performance:")
print(
  panel_b_data |>
    dplyr::arrange(
      Metric,
      Method,
      TrialPlot
    )
)
# Editable vector export, consistent with the other final figure scripts.
if (requireNamespace("svglite", quietly = TRUE)) {
  ggplot2::ggsave(filename = sub("\\.pdf$", ".svg", pdf_file),
                 plot = final_figure, width = figure_width_in,
                 height = figure_height_in, units = "in",
                 device = svglite::svglite, bg = "white", limitsize = FALSE)
}
