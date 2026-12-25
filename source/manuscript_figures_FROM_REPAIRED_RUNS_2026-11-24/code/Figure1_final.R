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
# Figure1_study_design_colorblind_COMPLETE.R
#
# SexBaseline Paper 1
#
# FIGURE 1
# A. Cohort composition
# B. Study partitions and sample use
# C. Analytical workflow
#
# Origin is inferred from Site:
#   CC = Captive
#   all other sites = Wild
#
# Accessibility:
#   Okabe-Ito colorblind-friendly palette
#   interpretation does not depend exclusively on color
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
  "patchwork",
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
    "Install the following packages before running the script: ",
    paste(
      missing_packages,
      collapse = ", "
    )
  )
}


# ==============================================================================
# 3. PATHS
# ==============================================================================

base_input_dir <- source_project

metadata_file <- file.path(
  base_input_dir,
  "Ind_traits.csv"
)

trial3_dir <- file.path(
  base_input_dir,
  "SexBaseline_Paper1_Trial3"
)

output_dir <- file.path(final_root,"figures","Figure1")

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

if (!file.exists(metadata_file)) {
  stop(
    "Metadata file was not found:\n",
    metadata_file
  )
}


# ==============================================================================
# 4. COLORBLIND-FRIENDLY PALETTE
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
  ),
  Undetermined = unname(
    okabe_ito["grey"]
  )
)

role_colors <- c(
  Primary = unname(
    okabe_ito["blue"]
  ),
  Network = unname(
    okabe_ito["bluish_green"]
  ),
  Sensitivity = unname(
    okabe_ito["orange"]
  ),
  Captive = unname(
    okabe_ito["vermillion"]
  ),
  Juvenile = unname(
    okabe_ito["sky_blue"]
  ),
  Projection = unname(
    okabe_ito["grey"]
  )
)

role_linetypes <- c(
  Primary = "solid",
  Network = "solid",
  Sensitivity = "dashed",
  Captive = "dotdash",
  Juvenile = "longdash",
  Projection = "dotted"
)

box_fills <- c(
  Primary = "#DCEAF4",
  Network = "#DDF1E9",
  Sensitivity = "#F8EACB",
  Captive = "#F6DDD3",
  Juvenile = "#DDEEF7",
  Projection = "#EEEEEE"
)

dark_text <- "#1A1A1A"
arrow_color <- "#4D4D4D"

base_font_size <- 12

figure_width_in <- 17
figure_height_in <- 10


# ==============================================================================
# 5. HELPER FUNCTIONS
# ==============================================================================

normalize_sex <- function(x) {
  
  x <- stringr::str_to_lower(
    trimws(
      as.character(x)
    )
  )
  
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
      "Undetermined"
  )
}


normalize_maturity <- function(x) {
  
  original_value <- trimws(
    as.character(x)
  )
  
  lower_value <- stringr::str_to_lower(
    original_value
  )
  
  dplyr::case_when(
    lower_value %in% c(
      "adult",
      "adults"
    ) ~
      "Adult",
    
    lower_value %in% c(
      "sub-adult",
      "subadult",
      "sub adult",
      "sub-adults",
      "subadults"
    ) ~
      "Sub-adult",
    
    lower_value %in% c(
      "juvenile",
      "juveniles"
    ) ~
      "Juvenile",
    
    TRUE ~
      original_value
  )
}


add_arrow <- function(
    x,
    xend,
    y,
    yend,
    linetype = "solid",
    color = arrow_color,
    linewidth = 0.65
) {
  
  ggplot2::annotate(
    "segment",
    x = x,
    xend = xend,
    y = y,
    yend = yend,
    linewidth = linewidth,
    linetype = linetype,
    color = color,
    arrow = grid::arrow(
      length = grid::unit(
        0.12,
        "inches"
      ),
      type = "closed"
    )
  )
}


# ==============================================================================
# 6. READ METADATA
# ==============================================================================

metadata <- utils::read.csv(
  metadata_file,
  check.names = FALSE
)

required_columns <- c(
  "Sample",
  "Site",
  "Maturity",
  "TL",
  "Weight",
  "Sex"
)

missing_columns <- setdiff(
  required_columns,
  colnames(metadata)
)

if (length(missing_columns) > 0) {
  stop(
    "Metadata is missing the following required columns: ",
    paste(
      missing_columns,
      collapse = ", "
    )
  )
}


# ==============================================================================
# 7. STANDARDIZE METADATA AND DERIVE ORIGIN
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
    
    Sex = normalize_sex(
      Sex
    ),
    
    Maturity = normalize_maturity(
      Maturity
    ),
    
    Origin = dplyr::if_else(
      Site == "CC",
      "Captive",
      "Wild"
    )
  ) |>
  dplyr::distinct(
    Sample,
    .keep_all = TRUE
  ) |>
  dplyr::mutate(
    IsWildKnownSex =
      Origin == "Wild" &
      Sex %in% c(
        "Female",
        "Male"
      ) &
      Sample != "ANIMAL_031_TOKEN",
    
    IsCaptiveKnownSex =
      Origin == "Captive" &
      Sex %in% c(
        "Female",
        "Male"
      ),
    
    IsWildKnownSexJuvenile =
      IsWildKnownSex &
      Maturity == "Juvenile",
    
    IsNB32 =
      Sample == "ANIMAL_031_TOKEN"
  )


# ==============================================================================
# 8. CREATE ALL SAMPLE COUNTS
# ==============================================================================

n_total <- nrow(
  metadata
)

n_wild_known <- sum(
  metadata$IsWildKnownSex,
  na.rm = TRUE
)

n_wild_female <- sum(
  metadata$IsWildKnownSex &
    metadata$Sex == "Female",
  na.rm = TRUE
)

n_wild_male <- sum(
  metadata$IsWildKnownSex &
    metadata$Sex == "Male",
  na.rm = TRUE
)

n_captive_known <- sum(
  metadata$IsCaptiveKnownSex,
  na.rm = TRUE
)

n_captive_female <- sum(
  metadata$IsCaptiveKnownSex &
    metadata$Sex == "Female",
  na.rm = TRUE
)

n_captive_male <- sum(
  metadata$IsCaptiveKnownSex &
    metadata$Sex == "Male",
  na.rm = TRUE
)

n_known_juveniles <- sum(
  metadata$IsWildKnownSexJuvenile,
  na.rm = TRUE
)

n_juvenile_female <- sum(
  metadata$IsWildKnownSexJuvenile &
    metadata$Sex == "Female",
  na.rm = TRUE
)

n_juvenile_male <- sum(
  metadata$IsWildKnownSexJuvenile &
    metadata$Sex == "Male",
  na.rm = TRUE
)

n_nb32 <- sum(
  metadata$IsNB32,
  na.rm = TRUE
)


# ==============================================================================
# 9. PRINT COUNTS BEFORE CONTINUING
# ==============================================================================

message("")
message("Metadata successfully loaded.")
message("Total samples: ", n_total)
message("Wild known-sex samples: ", n_wild_known)
message("Wild females: ", n_wild_female)
message("Wild males: ", n_wild_male)
message("Captive known-sex samples: ", n_captive_known)
message("Known-sex wild juveniles: ", n_known_juveniles)
message("ANIMAL_031_TOKEN occurrences: ", n_nb32)
message("")


# ==============================================================================
# 10. COHORT AUDIT
# ==============================================================================

cohort_audit <- data.frame(
  Check = c(
    "Total samples",
    "Wild known-sex samples",
    "Wild known-sex females",
    "Wild known-sex males",
    "Captive known-sex samples",
    "Captive females",
    "Captive males",
    "Known-sex wild juveniles",
    "Known-sex juvenile females",
    "Known-sex juvenile males",
    "ANIMAL_031_TOKEN occurrences"
  ),
  
  Expected = c(
    54,
    48,
    22,
    26,
    5,
    4,
    1,
    11,
    5,
    6,
    1
  ),
  
  Observed = c(
    n_total,
    n_wild_known,
    n_wild_female,
    n_wild_male,
    n_captive_known,
    n_captive_female,
    n_captive_male,
    n_known_juveniles,
    n_juvenile_female,
    n_juvenile_male,
    n_nb32
  ),
  
  stringsAsFactors = FALSE
) |>
  dplyr::mutate(
    Passed =
      Expected ==
      Observed
  )

print(
  cohort_audit
)

utils::write.csv(
  cohort_audit,
  file.path(
    output_dir,
    "Figure1_cohort_audit.csv"
  ),
  row.names = FALSE
)

if (any(!cohort_audit$Passed)) {
  
  failed_audit <- cohort_audit |>
    dplyr::filter(
      !Passed
    )
  
  stop(
    paste0(
      "The cohort audit failed:\n",
      paste(
        paste0(
          failed_audit$Check,
          ": expected ",
          failed_audit$Expected,
          ", observed ",
          failed_audit$Observed
        ),
        collapse = "\n"
      )
    )
  )
}


# ==============================================================================
# 11. PANEL A DATA
# ==============================================================================

panel_a_data <- data.frame(
  Cohort = factor(
    c(
      "Wild known sex",
      "Wild known sex",
      "Captive known sex",
      "Captive known sex",
      "ANIMAL_031_TOKEN"
    ),
    levels = c(
      "Wild known sex",
      "Captive known sex",
      "ANIMAL_031_TOKEN"
    )
  ),
  
  Sex = factor(
    c(
      "Female",
      "Male",
      "Female",
      "Male",
      "Undetermined"
    ),
    levels = c(
      "Female",
      "Male",
      "Undetermined"
    )
  ),
  
  N = c(
    n_wild_female,
    n_wild_male,
    n_captive_female,
    n_captive_male,
    n_nb32
  ),
  
  stringsAsFactors = FALSE
)

panel_a_totals <- panel_a_data |>
  dplyr::group_by(
    Cohort
  ) |>
  dplyr::summarise(
    Total = sum(
      N
    ),
    .groups = "drop"
  )

cohort_axis_labels <- c(
  `Wild known sex` = paste0(
    "Wild known sex\n",
    n_wild_female,
    " female | ",
    n_wild_male,
    " male"
  ),
  
  `Captive known sex` = paste0(
    "Captive known sex\n",
    n_captive_female,
    " female | ",
    n_captive_male,
    " male"
  ),
  
  ANIMAL_031_TOKEN = paste0(
    "ANIMAL_031_TOKEN\n",
    n_nb32,
    " undetermined"
  )
)

# ==============================================================================
# 12. PANEL A — COHORT COMPOSITION
# ==============================================================================

panel_a <- ggplot2::ggplot(
  panel_a_data,
  ggplot2::aes(
    x = Cohort,
    y = N,
    fill = Sex
  )
) +
  ggplot2::geom_col(
    width = 0.78,
    color = "#222222",
    linewidth = 0.65
  ) +
  
  # Only cohort totals are displayed.
  # Sex-specific counts are moved to the x-axis labels.
  ggplot2::geom_text(
    data = panel_a_totals,
    ggplot2::aes(
      x = Cohort,
      y = Total,
      label = paste0(
        "n = ",
        Total
      )
    ),
    inherit.aes = FALSE,
    vjust = -0.65,
    fontface = "bold",
    size = 4.4,
    color = dark_text
  ) +
  
  ggplot2::scale_fill_manual(
    values = sex_colors,
    drop = FALSE
  ) +
  
  ggplot2::scale_x_discrete(
    labels = cohort_axis_labels,
    expand = ggplot2::expansion(
      add = c(
        0.45,
        0.45
      )
    )
  ) +
  
  ggplot2::scale_y_continuous(
    limits = c(
      0,
      53
    ),
    breaks = seq(
      0,
      50,
      by = 10
    ),
    expand = ggplot2::expansion(
      mult = c(
        0,
        0.015
      )
    )
  ) +
  
  ggplot2::labs(
    title = "Cohort composition",
    subtitle = paste0(
      "Total caudal-scute RNA-seq cohort: n = ",
      n_total
    ),
    x = NULL,
    y = "Number of crocodiles",
    fill = "Sex"
  ) +
  
  ggplot2::theme_classic(
    base_size = base_font_size
  ) +
  
  ggplot2::theme(
    plot.title = ggplot2::element_text(
      face = "bold",
      size = 14
    ),
    
    plot.subtitle = ggplot2::element_text(
      size = 11
    ),
    
    axis.title.y = ggplot2::element_text(
      face = "bold",
      size = 11.5
    ),
    
    axis.text.y = ggplot2::element_text(
      size = 10.5
    ),
    
    axis.text.x = ggplot2::element_text(
      face = "bold",
      size = 9.7,
      lineheight = 1.05,
      margin = ggplot2::margin(
        t = 7
      )
    ),
    
    legend.position = "bottom",
    
    legend.title = ggplot2::element_text(
      face = "bold",
      size = 10.5
    ),
    
    legend.text = ggplot2::element_text(
      size = 10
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
      10,
      14,
      12,
      10
    )
  )


# ==============================================================================
# 13. PANEL B DATA
# ==============================================================================

panel_b_boxes <- data.frame(
  xmin = c(
    0.2,
    3.4,
    3.4,
    3.4,
    6.8,
    6.8,
    6.8,
    6.8
  ),
  
  xmax = c(
    2.5,
    5.8,
    5.8,
    5.8,
    9.3,
    9.3,
    9.3,
    9.3
  ),
  
  ymin = c(
    3.55,
    5.85,
    3.70,
    1.55,
    5.95,
    4.05,
    2.15,
    0.25
  ),
  
  ymax = c(
    5.20,
    7.25,
    5.10,
    2.95,
    7.35,
    5.45,
    3.55,
    1.65
  ),
  
  Role = c(
    "Primary",
    "Primary",
    "Captive",
    "Juvenile",
    "Primary",
    "Captive",
    "Juvenile",
    "Projection"
  ),
  
  Label = c(
    paste0(
      "Complete RNA-seq cohort\nn = ",
      n_total
    ),
    
    paste0(
      "Wild known sex\nn = ",
      n_wild_known,
      "\n",
      n_wild_female,
      " female | ",
      n_wild_male,
      " male"
    ),
    
    paste0(
      "Captive known sex\nn = ",
      n_captive_known,
      "\n",
      n_captive_female,
      " female | ",
      n_captive_male,
      " male"
    ),
    
    paste0(
      "Wild known-sex juveniles\nn = ",
      n_known_juveniles,
      "\n",
      n_juvenile_female,
      " female | ",
      n_juvenile_male,
      " male"
    ),
    
    paste0(
      "Primary discovery and\nmodel-development cohort\nn = ",
      n_wild_known
    ),
    
    "Exploratory projection\nand captive-inclusion\nsensitivity",
    
    paste0(
      "Transfer audit\n",
      "Juvenile-specific feasibility\n",
      "n = ",
      n_known_juveniles
    ),
    
    paste0(
      "ANIMAL_031_TOKEN undetermined\n",
      "Wild juvenile\n",
      "Post hoc projection only"
    )
  ),
  
  stringsAsFactors = FALSE
) |>
  dplyr::mutate(
    Fill = unname(
      box_fills[Role]
    ),
    
    Border = unname(
      role_colors[Role]
    ),
    
    BorderType = unname(
      role_linetypes[Role]
    )
  )


# ==============================================================================
# 14. PANEL B — STUDY PARTITIONS
# ==============================================================================

panel_b <- ggplot2::ggplot() +
  ggplot2::geom_rect(
    data = panel_b_boxes,
    ggplot2::aes(
      xmin = xmin,
      xmax = xmax,
      ymin = ymin,
      ymax = ymax,
      fill = Fill,
      color = Border,
      linetype = BorderType
    ),
    linewidth = 1.10
  ) +
  
  ggplot2::geom_text(
    data = panel_b_boxes,
    ggplot2::aes(
      x = (
        xmin +
          xmax
      ) / 2,
      y = (
        ymin +
          ymax
      ) / 2,
      label = Label
    ),
    size = 3.65,
    lineheight = 0.96,
    color = dark_text
  ) +
  
  add_arrow(
    2.5,
    3.4,
    4.38,
    6.55
  ) +
  
  add_arrow(
    2.5,
    3.4,
    4.38,
    4.40
  ) +
  
  add_arrow(
    2.5,
    3.4,
    4.38,
    2.25
  ) +
  
  add_arrow(
    5.8,
    6.8,
    6.55,
    6.65
  ) +
  
  add_arrow(
    5.8,
    6.8,
    4.40,
    4.75,
    linetype = "dotdash",
    color = unname(
      role_colors["Captive"]
    )
  ) +
  
  add_arrow(
    5.8,
    6.8,
    2.25,
    2.85,
    linetype = "longdash",
    color = unname(
      role_colors["Juvenile"]
    )
  ) +
  
  add_arrow(
    2.5,
    6.8,
    4.38,
    0.95,
    linetype = "dotted",
    color = unname(
      role_colors["Projection"]
    )
  ) +
  
  ggplot2::annotate(
    "text",
    x = 5.05,
    y = 0.18,
    label = paste0(
      "Never used for feature selection, tuning or model fitting"
    ),
    size = 3.1,
    fontface = "italic",
    color = unname(
      role_colors["Projection"]
    )
  ) +
  
  ggplot2::scale_fill_identity() +
  ggplot2::scale_color_identity() +
  ggplot2::scale_linetype_identity() +
  
  ggplot2::coord_cartesian(
    xlim = c(
      0,
      9.55
    ),
    ylim = c(
      -0.05,
      7.55
    ),
    clip = "off"
  ) +
  
  ggplot2::labs(
    title = "Study partitions and sample use",
    subtitle = paste0(
      "Training, transfer and post hoc projection sets were kept analytically separate"
    )
  ) +
  
  ggplot2::theme_void(
    base_size = base_font_size
  ) +
  
  ggplot2::theme(
    plot.title = ggplot2::element_text(
      face = "bold",
      size = 14
    ),
    
    plot.subtitle = ggplot2::element_text(
      size = 11
    ),
    
    plot.margin = ggplot2::margin(
      10,
      10,
      10,
      10
    )
  )


# ==============================================================================
# 15. PANEL C DATA
# ==============================================================================

panel_c_boxes <- data.frame(
  xmin = c(
    0.2,
    2.55,
    4.9,
    7.25,
    9.6,
    11.95,
    14.3,
    16.65,
    19.0,
    19.0,
    19.0
  ),
  
  xmax = c(
    2.0,
    4.35,
    6.7,
    9.05,
    11.4,
    13.75,
    16.1,
    18.45,
    21.4,
    21.4,
    21.4
  ),
  
  ymin = c(
    3.4,
    3.4,
    3.4,
    3.4,
    3.4,
    3.4,
    3.4,
    3.4,
    5.4,
    3.4,
    1.4
  ),
  
  ymax = c(
    5.0,
    5.0,
    5.0,
    5.0,
    5.0,
    5.0,
    5.0,
    5.0,
    7.0,
    5.0,
    3.0
  ),
  
  Role = c(
    "Primary",
    "Primary",
    "Primary",
    "Primary",
    "Sensitivity",
    "Network",
    "Network",
    "Sensitivity",
    "Captive",
    "Juvenile",
    "Projection"
  ),
  
  Label = c(
    "Caudal-scute\nRNA-seq",
    
    "Quality control\nalignment and\ngene counts",
    
    "DESeq2\nPCA + PERMANOVA\nsex-associated DE",
    
    "All genes sPLS-DA\nZP1 available",
    
    "ZP1 excluded sPLS-DA\nZP1 excluded",
    
    "WGCNA\nfull-cohort\nshared network",
    
    "GO, KEGG\nand ssGSEA",
    
    "Nested prediction\ntraining-only discovery\nselection + tuning",
    
    paste0(
      "Captive analyses\nprojection + sensitivity\n",
      "transportability"
    ),
    
    "Juvenile analyses\nTransfer audit\nFeasibility",
    
    paste0(
      "ANIMAL_031_TOKEN projection\nsPLS-DA + glmnet\n",
      "post hoc only"
    )
  ),
  
  stringsAsFactors = FALSE
) |>
  dplyr::mutate(
    Fill = unname(
      box_fills[Role]
    ),
    
    Border = unname(
      role_colors[Role]
    ),
    
    BorderType = unname(
      role_linetypes[Role]
    )
  )


# ==============================================================================
# 16. PANEL C — ANALYTICAL WORKFLOW
# ==============================================================================

panel_c <- ggplot2::ggplot() +
  ggplot2::geom_rect(
    data = panel_c_boxes,
    ggplot2::aes(
      xmin = xmin,
      xmax = xmax,
      ymin = ymin,
      ymax = ymax,
      fill = Fill,
      color = Border,
      linetype = BorderType
    ),
    linewidth = 0.95
  ) +
  ggplot2::geom_text(
    data = panel_c_boxes,
    ggplot2::aes(
      x = (
        xmin +
          xmax
      ) / 2,
      y = (
        ymin +
          ymax
      ) / 2,
      label = Label
    ),
    size = 3.05,
    lineheight = 0.95,
    color = dark_text
  ) +
  add_arrow(
    2.0,
    2.55,
    4.2,
    4.2
  ) +
  add_arrow(
    4.35,
    4.9,
    4.2,
    4.2
  ) +
  add_arrow(
    6.7,
    7.25,
    4.2,
    4.2
  ) +
  add_arrow(
    9.05,
    9.6,
    4.2,
    4.2,
    linetype = "dashed",
    color = unname(
      role_colors["Sensitivity"]
    )
  ) +
  add_arrow(
    11.4,
    11.95,
    4.2,
    4.2,
    color = unname(
      role_colors["Network"]
    )
  ) +
  add_arrow(
    13.75,
    14.3,
    4.2,
    4.2,
    color = unname(
      role_colors["Network"]
    )
  ) +
  # Separate predictive branch: full-cohort final-fit outputs do not feed held-out validation.
  ggplot2::annotate("segment",x=4.35,xend=4.35,y=3.4,yend=2.75,colour="#555555") +
  ggplot2::annotate("segment",x=4.35,xend=17.55,y=2.75,yend=2.75,colour="#555555") +
  ggplot2::annotate("segment",x=17.55,xend=17.55,y=2.75,yend=3.4,colour="#555555",
    arrow=grid::arrow(length=grid::unit(.10,"inches"))) +
  ggplot2::annotate("text",x=10.9,y=2.25,
    label="Predictive branch: preprocessing and discovery are learned within training folds",
    size=2.8,colour="#444444") +
  add_arrow(
    18.45,
    19.0,
    4.2,
    6.2,
    linetype = "dotdash",
    color = unname(
      role_colors["Captive"]
    )
  ) +
  add_arrow(
    18.45,
    19.0,
    4.2,
    4.2,
    linetype = "longdash",
    color = unname(
      role_colors["Juvenile"]
    )
  ) +
  add_arrow(
    18.45,
    19.0,
    4.2,
    2.2,
    linetype = "dotted",
    color = unname(
      role_colors["Projection"]
    )
  ) +
  ggplot2::annotate(
    "text",
    x = 10.5,
    y = 5.35,
    label = "ZP1 sensitivity track",
    size = 3.15,
    fontface = "italic",
    color = unname(
      role_colors["Sensitivity"]
    )
  ) +
  ggplot2::annotate(
    "text",
    x = 20.2,
    y = 7.3,
    label = "Boundary conditions",
    size = 2.8,
    fontface = "italic",
    color = dark_text
  ) +
  ggplot2::scale_fill_identity() +
  ggplot2::scale_color_identity() +
  ggplot2::scale_linetype_identity() +
  ggplot2::coord_cartesian(
    xlim = c(
      0,
      21.65
    ),
    ylim = c(
      1.1,
      7.5
    ),
    clip = "off"
  ) +
  ggplot2::labs(
    title = "Analytical workflow",
    subtitle = paste0(
      "Primary analysis used ",
      n_wild_known,
      " wild known-sex crocodiles; ",
      "captive inclusion was evaluated separately; ANIMAL_031_TOKEN remained projection-only"
    )
  ) +
  ggplot2::theme_void(
    base_size = base_font_size
  ) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(
      face = "bold",
      size = 14
    ),
    
    plot.subtitle = ggplot2::element_text(
      size = 11
    ),
    plot.margin = ggplot2::margin(
      8,
      8,
      8,
      8
    )
  )


# ==============================================================================
# 17. COMBINE PANELS
# ==============================================================================

top_row <- panel_a + panel_b +
  patchwork::plot_layout(
    widths = c(
      1.05,
      1.35
    )
  )

figure_1 <- top_row / panel_c +
  patchwork::plot_layout(
    heights = c(
      1.05,
      0.95
    ),
    guides = "collect"
  ) +
  patchwork::plot_annotation(
    tag_levels = "A",
    title = "Study design and analytical framework",
    subtitle = paste0(
      "Non-lethal caudal-scute transcriptomics in ",
      "Crocodylus moreletii"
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
        hjust = 0
      ),
      
      plot.tag = ggplot2::element_text(
        face = "bold",
        size = 15
      ),
      legend.position = "bottom",
      plot.margin = ggplot2::margin(
        10,
        10,
        10,
        10
      )
    )
  )


# ==============================================================================
# 18. OUTPUT FILES
# ==============================================================================

pdf_file <- file.path(
  output_dir,
  "Figure1_study_design_colorblind.pdf"
)

png_file <- file.path(
  output_dir,
  "Figure1_study_design_colorblind.png"
)

tiff_file <- file.path(
  output_dir,
  "Figure1_study_design_colorblind.tiff"
)


# ==============================================================================
# 19. SAVE FIGURE
# ==============================================================================

ggplot2::ggsave(
  filename = pdf_file,
  plot = figure_1,
  width = figure_width_in,
  height = figure_height_in,
  units = "in",
  device = grDevices::cairo_pdf,
  limitsize = FALSE
)

ggplot2::ggsave(
  filename = png_file,
  plot = figure_1,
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
    "Figure1_study_design_colorblind.svg"
  )
  
  ggplot2::ggsave(
    filename = svg_file,
    plot = figure_1,
    width = figure_width_in,
    height = figure_height_in,
    units = "in",
    device = svglite::svglite,
    bg = "white",
    limitsize = FALSE
  )
}


# ==============================================================================
# 20. SAVE FIGURE DATA
# ==============================================================================

utils::write.csv(
  panel_a_data,
  file.path(
    output_dir,
    "Figure1_panelA_cohort_composition.csv"
  ),
  row.names = FALSE
)

study_partition_summary <- data.frame(
  Analysis = c(
    "Primary discovery and modelling",
    "Captive transportability",
    "Juvenile transfer audit 07A",
    "Juvenile-specific feasibility 07B",
    "ANIMAL_031_TOKEN projection"
  ),
  
  N = c(
    n_wild_known,
    n_captive_known,
    n_known_juveniles,
    n_known_juveniles,
    n_nb32
  ),
  
  TrainingStatus = c(
    "Primary training cohort",
    "Projection only",
    "OOF extraction or post hoc transfer",
    "Juvenile-only exploratory training",
    "Post hoc only"
  ),
  
  Purpose = c(
    paste0(
      "DESeq2; sPLS-DA; WGCNA; ",
      "ssGSEA; nested glmnet"
    ),
    "Assess wild-to-captive transportability",
    paste0(
      "Assess transfer of all-age and ",
      "mature-trained models"
    ),
    paste0(
      "Assess feasibility of a distinct ",
      "juvenile-only model"
    ),
    paste0(
      "Generate a sex-associated ",
      "transcriptomic projection"
    )
  ),
  
  stringsAsFactors = FALSE
)

utils::write.csv(
  study_partition_summary,
  file.path(
    output_dir,
    "Figure1_study_partition_summary.csv"
  ),
  row.names = FALSE
)


# ==============================================================================
# 21. SAVE PALETTE
# ==============================================================================

palette_table <- data.frame(
  Category = c(
    rep(
      "Sex",
      length(
        sex_colors
      )
    ),
    rep(
      "Role",
      length(
        role_colors
      )
    )
  ),
  
  Level = c(
    names(
      sex_colors
    ),
    names(
      role_colors
    )
  ),
  
  Color = c(
    unname(
      sex_colors
    ),
    unname(
      role_colors
    )
  ),
  
  stringsAsFactors = FALSE
)

utils::write.csv(
  palette_table,
  file.path(
    output_dir,
    "Figure1_colorblind_palette.csv"
  ),
  row.names = FALSE
)


# ==============================================================================
# 22. SAVE SESSION INFORMATION
# ==============================================================================

capture.output(
  sessionInfo(),
  file = file.path(
    output_dir,
    "sessionInfo_Figure1_study_design.txt"
  )
)


# ==============================================================================
# 23. DISPLAY FIGURE AND FINAL MESSAGE
# ==============================================================================

print(
  figure_1
)

message("")
message("Figure 1 completed.")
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