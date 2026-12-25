############################################################
# T2_01_global_QC_PCA_PERMANOVA.R
#
# Sex baseline paper - Trial 2
#
# Purpose:
#   Start clean from original inputs:
#     - Ind_traits.csv
#     - HTSeq/STAR count .out files named:
#         paste0(Sample, "countREV.out")
#
#   Prepare DESeq2/rlog objects and evaluate global
#   transcriptomic structure using PCA and PERMANOVA.
#
# Trial 2 rule:
#   Inputs are read from original Pipeline2 folders.
#   Outputs are written only to SexBaseline_Paper1_DESeq2_T2.
#
# Plotting rule:
#   Avoid shape = Site because Site has >6 levels.
#   Prefer color = Site and shape = Sex or Maturity.
############################################################


# ==========================================================
# A. SETUP
# ==========================================================

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(DESeq2)
  library(tidyverse)
  library(ggplot2)
  library(ggrepel)
  library(vegan)
  library(broom)
  library(pheatmap)
  library(matrixStats)
  library(tibble)
})

set.seed(123)

start_time_script <- Sys.time()


# ==========================================================
# B. PATHS AND INPUT MANIFEST
# ==========================================================

base_input_dir <- "{{WORKSPACE_ROOT}}"

metadata_file <- file.path(base_input_dir, "Ind_traits.csv")

counts_dir <- file.path(
  base_input_dir,
  "CountsSTAR(allPipeline2)"
)

outdir <- "{{WORKSPACE_ROOT}}/SexBaseline_Paper1_DESeq2_T2"

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

dir.create(file.path(outdir, "00_metadata"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "01_objects"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "02_global_QC_PCA_PERMANOVA"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "02_global_QC_PCA_PERMANOVA/01_input_QC"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "02_global_QC_PCA_PERMANOVA/02_PCA"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "02_global_QC_PCA_PERMANOVA/03_PERMANOVA"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "02_global_QC_PCA_PERMANOVA/04_final_matrices"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "09_logs_sessionInfo"), showWarnings = FALSE, recursive = TRUE)

if (!dir.exists(base_input_dir)) {
  stop("base_input_dir does not exist: ", base_input_dir)
}

if (!file.exists(metadata_file)) {
  stop("metadata_file does not exist: ", metadata_file)
}

if (!dir.exists(counts_dir)) {
  stop("counts_dir does not exist: ", counts_dir)
}


# ==========================================================
# C. PARAMETERS
# ==========================================================

# Same low-count filter logic as Trial 1:
# keep genes with counts >= 10 in at least 3 samples.
min_count_per_sample <- 10
min_samples_expressed <- 3

# Exploratory object:
# design = ~ 1
# rlog blind = TRUE
exploratory_design <- ~ 1
exploratory_rlog_blind <- TRUE

# Final rlog matrix including ANIMAL_031_TOKEN:
# ANIMAL_031_TOKEN has Sex = Undetermined, so Sex cannot be in the design.
final_design_with_ANIMAL_031_TOKEN <- ~ Site
final_rlog_blind <- FALSE

# Known-sex DESeq2 design for downstream sex contrasts:
final_design_known_sex <- ~ Site + Sex

# Manual shape palette with >6 symbols available.
# This prevents ggplot2 from dropping points when shape_var has >6 levels.
manual_shape_values <- c(
  16, 17, 15, 3, 7, 8, 0, 1, 2, 5, 6, 9, 10, 11, 12, 13, 14
)


# ==========================================================
# D. READ AND PREPARE METADATA
# ==========================================================

traits <- read.csv(metadata_file, stringsAsFactors = FALSE, check.names = FALSE)

required_cols <- c("Sample", "Site", "Sex", "Maturity", "TL", "Weight")
missing_cols <- setdiff(required_cols, colnames(traits))

if (length(missing_cols) > 0) {
  stop(
    "Ind_traits.csv is missing required columns: ",
    paste(missing_cols, collapse = ", ")
  )
}

traits <- traits %>%
  dplyr::mutate(
    Sample = as.character(Sample),
    Site = as.character(Site),
    Sex = as.character(Sex),
    Maturity = as.character(Maturity),
    TL = suppressWarnings(as.numeric(TL)),
    Weight = suppressWarnings(as.numeric(Weight))
  )

# ANIMAL_031_TOKEN safety overwrite
traits <- traits %>%
  dplyr::mutate(
    Sex = ifelse(Sample == "ANIMAL_031_TOKEN", "Undetermined", Sex),
    Site = ifelse(Sample == "ANIMAL_031_TOKEN", "NB", Site),
    Maturity = ifelse(Sample == "ANIMAL_031_TOKEN", "Juvenile", Maturity),
    TL = ifelse(Sample == "ANIMAL_031_TOKEN" & (is.na(TL) | TL == 0), 54.5, TL),
    Weight = ifelse(Sample == "ANIMAL_031_TOKEN" & (is.na(Weight) | Weight == 0), 0.34, Weight)
  )

traits <- traits %>%
  dplyr::mutate(
    Site = factor(Site),
    Origin = ifelse(as.character(Site) == "CC", "Captive", "Wild"),
    Origin = factor(Origin, levels = c("Wild", "Captive")),
    Sex = factor(Sex, levels = c("Female", "Male", "Undetermined")),
    Known_sex = Sex %in% c("Female", "Male"),
    Maturity = factor(Maturity),
    fileName = paste0(Sample, "countREV.out")
  )

# Save clean metadata
write.csv(
  traits,
  file.path(outdir, "00_metadata/metadata_clean_all_samples.csv"),
  row.names = FALSE
)

write.csv(
  as.data.frame(table(traits$Site)),
  file.path(outdir, "00_metadata/table_site.csv"),
  row.names = FALSE
)

write.csv(
  as.data.frame(table(traits$Sex)),
  file.path(outdir, "00_metadata/table_sex.csv"),
  row.names = FALSE
)

write.csv(
  as.data.frame(table(traits$Origin)),
  file.path(outdir, "00_metadata/table_origin.csv"),
  row.names = FALSE
)

write.csv(
  as.data.frame(table(traits$Origin, traits$Sex)),
  file.path(outdir, "00_metadata/table_origin_by_sex.csv"),
  row.names = FALSE
)

write.csv(
  as.data.frame(table(traits$Site, traits$Sex)),
  file.path(outdir, "00_metadata/table_site_by_sex.csv"),
  row.names = FALSE
)

write.csv(
  as.data.frame(table(traits$Maturity, traits$Sex)),
  file.path(outdir, "00_metadata/table_maturity_by_sex.csv"),
  row.names = FALSE
)

dataset_summary <- traits %>%
  dplyr::summarise(
    n_total = dplyr::n(),
    n_wild_all = sum(Origin == "Wild"),
    n_captive = sum(Origin == "Captive"),
    n_wild_known_sex = sum(Origin == "Wild" & Known_sex),
    n_ANIMAL_031_TOKEN = sum(Sample == "ANIMAL_031_TOKEN")
  )

write.csv(
  dataset_summary,
  file.path(outdir, "00_metadata/dataset_summary_T2.csv"),
  row.names = FALSE
)


# ==========================================================
# E. CHECK COUNT FILES
# ==========================================================

traits <- traits %>%
  dplyr::mutate(
    count_file_full_path = file.path(counts_dir, fileName),
    count_file_exists = file.exists(count_file_full_path)
  )

missing_files <- traits %>%
  dplyr::filter(!count_file_exists) %>%
  dplyr::select(Sample, fileName, count_file_full_path)

write.csv(
  missing_files,
  file.path(outdir, "02_global_QC_PCA_PERMANOVA/01_input_QC/missing_count_files.csv"),
  row.names = FALSE
)

if (nrow(missing_files) > 0) {
  print(missing_files)
  stop("Some count files are missing. Check fileName pattern and counts_dir.")
}

sampleTable_all <- traits %>%
  dplyr::transmute(
    sampleName = Sample,
    fileName = fileName,
    Site = Site,
    Origin = Origin,
    Sex = Sex,
    Known_sex = Known_sex,
    Maturity = Maturity,
    TL = TL,
    Weight = Weight
  )

write.csv(
  sampleTable_all,
  file.path(outdir, "02_global_QC_PCA_PERMANOVA/01_input_QC/sampleTable_all_for_HTSeqCount.csv"),
  row.names = FALSE
)


# ==========================================================
# F. EXPLORATORY DESeq2 OBJECT + RLOG
# ==========================================================
# This object is NOT for contrasts.
# It is for neutral exploratory PCA, PERMANOVA, QC.
#
# design = ~ 1
# rlog blind = TRUE

dds_exploratory_all <- DESeqDataSetFromHTSeqCount(
  sampleTable = sampleTable_all,
  directory = counts_dir,
  design = exploratory_design
)

keep <- rowSums(counts(dds_exploratory_all) >= min_count_per_sample) >= min_samples_expressed

dds_exploratory_all <- dds_exploratory_all[keep, ]

dds_exploratory_all <- estimateSizeFactors(dds_exploratory_all)

rld_exploratory_all <- rlog(
  dds_exploratory_all,
  blind = exploratory_rlog_blind
)

saveRDS(
  dds_exploratory_all,
  file.path(outdir, "01_objects/dds_exploratory_all_design_intercept.rds")
)

saveRDS(
  rld_exploratory_all,
  file.path(outdir, "01_objects/rld_exploratory_all_blindTRUE.rds")
)

mat_rlog_exploratory_all <- assay(rld_exploratory_all)

write.csv(
  mat_rlog_exploratory_all,
  file.path(outdir, "01_objects/RLOG_exploratory_all_genes_x_samples.csv")
)

write.csv(
  t(mat_rlog_exploratory_all),
  file.path(outdir, "01_objects/RLOG_exploratory_all_samples_x_genes.csv")
)


# ==========================================================
# G. PCA FUNCTION
# ==========================================================

run_custom_pca <- function(
    rlog_mat,
    metadata,
    ntop = 500,
    out_prefix,
    color_var = "Site",
    shape_var = "Sex",
    label_points = TRUE,
    manual_shapes = manual_shape_values
) {
  
  rv <- matrixStats::rowVars(rlog_mat)
  select_genes <- order(rv, decreasing = TRUE)[seq_len(min(ntop, length(rv)))]
  
  pca <- prcomp(t(rlog_mat[select_genes, , drop = FALSE]))
  
  percentVar <- pca$sdev^2 / sum(pca$sdev^2)
  
  pca_df <- as.data.frame(pca$x) %>%
    tibble::rownames_to_column("Sample") %>%
    dplyr::left_join(metadata, by = "Sample")
  
  # Drop unused levels to avoid ghost levels in legends
  if (color_var %in% colnames(pca_df)) {
    if (is.factor(pca_df[[color_var]])) {
      pca_df[[color_var]] <- droplevels(pca_df[[color_var]])
    }
  }
  
  if (shape_var %in% colnames(pca_df)) {
    if (is.factor(pca_df[[shape_var]])) {
      pca_df[[shape_var]] <- droplevels(pca_df[[shape_var]])
    }
  }
  
  write.csv(
    pca_df,
    paste0(out_prefix, "_scores.csv"),
    row.names = FALSE
  )
  
  write.csv(
    data.frame(
      PC = paste0("PC", seq_along(percentVar)),
      PercentVariance = percentVar * 100
    ),
    paste0(out_prefix, "_variance_explained.csv"),
    row.names = FALSE
  )
  
  shape_levels <- unique(as.character(stats::na.omit(pca_df[[shape_var]])))
  
  p <- ggplot2::ggplot(
    pca_df,
    ggplot2::aes(
      x = PC1,
      y = PC2,
      color = .data[[color_var]],
      shape = .data[[shape_var]]
    )
  ) +
    ggplot2::geom_point(size = 3, alpha = 0.9) +
    ggplot2::theme_bw() +
    ggplot2::labs(
      x = paste0("PC1: ", round(percentVar[1] * 100, 1), "% variance"),
      y = paste0("PC2: ", round(percentVar[2] * 100, 1), "% variance"),
      color = color_var,
      shape = shape_var
    )
  
  # ggplot2 default discrete shape scale supports only 6 levels.
  # If shape_var has >6 levels, use manual shapes to avoid removed points.
  if (length(shape_levels) > 6) {
    
    if (length(shape_levels) > length(manual_shapes)) {
      stop(
        "shape_var has ",
        length(shape_levels),
        " levels but only ",
        length(manual_shapes),
        " manual shapes were provided."
      )
    }
    
    shape_values_named <- stats::setNames(
      manual_shapes[seq_along(shape_levels)],
      shape_levels
    )
    
    p <- p +
      ggplot2::scale_shape_manual(values = shape_values_named)
  }
  
  if (label_points) {
    p <- p +
      ggrepel::geom_text_repel(
        ggplot2::aes(label = Sample),
        size = 2.5,
        max.overlaps = 50
      )
  }
  
  pdf(paste0(out_prefix, ".pdf"), width = 7, height = 5.5)
  print(p)
  dev.off()
  
  png(paste0(out_prefix, ".png"), width = 1800, height = 1400, res = 250)
  print(p)
  dev.off()
  
  invisible(
    list(
      pca = pca,
      scores = pca_df,
      percentVar = percentVar
    )
  )
}


# ==========================================================
# H. EXPLORATORY PCA
# ==========================================================

metadata_all <- as.data.frame(colData(dds_exploratory_all)) %>%
  tibble::rownames_to_column("Sample") %>%
  dplyr::mutate(
    Site = factor(Site),
    Origin = factor(Origin),
    Sex = factor(Sex, levels = c("Female", "Male", "Undetermined")),
    Maturity = factor(Maturity),
    TL = as.numeric(TL),
    Weight = as.numeric(Weight)
  )

# Safe mapping:
# Site/Origin/Maturity can be color.
# Sex is shape because it has <=3 levels.

pca_all_site <- run_custom_pca(
  rlog_mat = mat_rlog_exploratory_all,
  metadata = metadata_all,
  ntop = 500,
  out_prefix = file.path(outdir, "02_global_QC_PCA_PERMANOVA/02_PCA/PCA_exploratory_all_colorSite_shapeSex"),
  color_var = "Site",
  shape_var = "Sex",
  label_points = TRUE
)

pca_all_origin <- run_custom_pca(
  rlog_mat = mat_rlog_exploratory_all,
  metadata = metadata_all,
  ntop = 500,
  out_prefix = file.path(outdir, "02_global_QC_PCA_PERMANOVA/02_PCA/PCA_exploratory_all_colorOrigin_shapeSex"),
  color_var = "Origin",
  shape_var = "Sex",
  label_points = TRUE
)

pca_all_maturity <- run_custom_pca(
  rlog_mat = mat_rlog_exploratory_all,
  metadata = metadata_all,
  ntop = 500,
  out_prefix = file.path(outdir, "02_global_QC_PCA_PERMANOVA/02_PCA/PCA_exploratory_all_colorMaturity_shapeSex"),
  color_var = "Maturity",
  shape_var = "Sex",
  label_points = TRUE
)


# ==========================================================
# I. PERMANOVA EXPLORATORY
# ==========================================================

run_permanova <- function(
    rlog_mat,
    metadata,
    formula_text,
    out_prefix,
    permutations = 999
) {
  
  common_samples <- intersect(colnames(rlog_mat), metadata$Sample)
  
  rlog_mat <- rlog_mat[, common_samples, drop = FALSE]
  
  metadata <- metadata %>%
    dplyr::filter(Sample %in% common_samples) %>%
    dplyr::arrange(match(Sample, common_samples))
  
  stopifnot(all(colnames(rlog_mat) == metadata$Sample))
  
  dist_mat <- dist(t(rlog_mat))
  
  formula_obj <- as.formula(paste("dist_mat", formula_text))
  
  set.seed(123)
  
  ad <- vegan::adonis2(
    formula_obj,
    data = metadata,
    permutations = permutations,
    by = "terms"
  )
  
  capture.output(
    ad,
    file = paste0(out_prefix, "_adonis2.txt")
  )
  
  write.csv(
    as.data.frame(ad) %>%
      tibble::rownames_to_column("Term"),
    paste0(out_prefix, "_adonis2.csv"),
    row.names = FALSE
  )
  
  invisible(ad)
}

# All samples, including captive and ANIMAL_031_TOKEN.
# Sex includes Undetermined, so this is exploratory only.
permanova_all_origin <- run_permanova(
  rlog_mat = mat_rlog_exploratory_all,
  metadata = metadata_all,
  formula_text = "~ Origin + Site + Sex + Maturity + TL + Weight",
  out_prefix = file.path(outdir, "02_global_QC_PCA_PERMANOVA/03_PERMANOVA/PERMANOVA_exploratory_all_Origin_Site_Sex_traits")
)

# Wild known-sex only.
wild_known_samples <- traits %>%
  dplyr::filter(Origin == "Wild", Known_sex) %>%
  dplyr::pull(Sample)

mat_wild_known_exploratory <- mat_rlog_exploratory_all[, wild_known_samples, drop = FALSE]

metadata_wild_known_exploratory <- metadata_all %>%
  dplyr::filter(Sample %in% wild_known_samples) %>%
  dplyr::arrange(match(Sample, wild_known_samples))

permanova_wild_known <- run_permanova(
  rlog_mat = mat_wild_known_exploratory,
  metadata = metadata_wild_known_exploratory,
  formula_text = "~ Site + Sex + Maturity + TL + Weight",
  out_prefix = file.path(outdir, "02_global_QC_PCA_PERMANOVA/03_PERMANOVA/PERMANOVA_wild_known_Site_Sex_Maturity_TL_Weight")
)

# Model comparison terms, wild known-sex
dist_wild_known <- dist(t(mat_wild_known_exploratory))

permanova_models <- list(
  Site_only = dist_wild_known ~ Site,
  Sex_only = dist_wild_known ~ Sex,
  Maturity_only = dist_wild_known ~ Maturity,
  Size_only = dist_wild_known ~ TL + Weight,
  Site_Sex = dist_wild_known ~ Site + Sex,
  Site_Sex_Maturity = dist_wild_known ~ Site + Sex + Maturity,
  Site_Sex_Size = dist_wild_known ~ Site + Sex + TL + Weight
)

permanova_model_summaries <- purrr::map_dfr(
  names(permanova_models),
  function(model_name) {
    
    set.seed(123)
    
    res <- vegan::adonis2(
      permanova_models[[model_name]],
      data = metadata_wild_known_exploratory,
      permutations = 999,
      by = "terms"
    )
    
    as.data.frame(res) %>%
      tibble::rownames_to_column("Term") %>%
      dplyr::mutate(Model = model_name)
  }
)

write.csv(
  permanova_model_summaries,
  file.path(outdir, "02_global_QC_PCA_PERMANOVA/03_PERMANOVA/PERMANOVA_model_comparison_terms.csv"),
  row.names = FALSE
)

run_betadisper <- function(distance_object, group_vector, group_name) {
  
  ok <- !is.na(group_vector)
  
  if (length(unique(group_vector[ok])) < 2) {
    return(
      data.frame(
        Variable = group_name,
        F = NA_real_,
        Pvalue = NA_real_,
        Note = "Skipped: fewer than 2 groups",
        stringsAsFactors = FALSE
      )
    )
  }
  
  bd <- vegan::betadisper(distance_object, group = as.factor(group_vector))
  p <- vegan::permutest(bd, permutations = 999)
  
  data.frame(
    Variable = group_name,
    F = p$tab[1, "F"],
    Pvalue = p$tab[1, "Pr(>F)"],
    Note = "OK",
    stringsAsFactors = FALSE
  )
}

betadisper_summary <- dplyr::bind_rows(
  run_betadisper(dist_wild_known, metadata_wild_known_exploratory$Site, "Site"),
  run_betadisper(dist_wild_known, metadata_wild_known_exploratory$Sex, "Sex"),
  run_betadisper(dist_wild_known, metadata_wild_known_exploratory$Maturity, "Maturity")
)

write.csv(
  betadisper_summary,
  file.path(outdir, "02_global_QC_PCA_PERMANOVA/03_PERMANOVA/betadisper_summary.csv"),
  row.names = FALSE
)


# ==========================================================
# J. FINAL RLOG MATRICES FOR DOWNSTREAM T2
# ==========================================================
# Final matrix includes wild known-sex samples + ANIMAL_031_TOKEN.
# Since ANIMAL_031_TOKEN has Sex = Undetermined, design cannot include Sex.
# Use design = ~ Site.

traits_final_matrix <- traits %>%
  dplyr::filter(Origin == "Wild") %>%
  dplyr::filter(Known_sex | Sample == "ANIMAL_031_TOKEN") %>%
  dplyr::mutate(
    Site = factor(Site),
    Sex = factor(Sex, levels = c("Female", "Male", "Undetermined")),
    Maturity = factor(Maturity)
  )

sampleTable_final_with_ANIMAL_031_TOKEN <- traits_final_matrix %>%
  dplyr::transmute(
    sampleName = Sample,
    fileName = fileName,
    Site = Site,
    Origin = Origin,
    Sex = Sex,
    Known_sex = Known_sex,
    Maturity = Maturity,
    TL = TL,
    Weight = Weight
  )

write.csv(
  sampleTable_final_with_ANIMAL_031_TOKEN,
  file.path(outdir, "02_global_QC_PCA_PERMANOVA/01_input_QC/sampleTable_final_with_ANIMAL_031_TOKEN_for_HTSeqCount.csv"),
  row.names = FALSE
)

dds_final_with_ANIMAL_031_TOKEN <- DESeqDataSetFromHTSeqCount(
  sampleTable = sampleTable_final_with_ANIMAL_031_TOKEN,
  directory = counts_dir,
  design = final_design_with_ANIMAL_031_TOKEN
)

keep_final <- rowSums(counts(dds_final_with_ANIMAL_031_TOKEN) >= min_count_per_sample) >= min_samples_expressed

dds_final_with_ANIMAL_031_TOKEN <- dds_final_with_ANIMAL_031_TOKEN[keep_final, ]

dds_final_with_ANIMAL_031_TOKEN <- DESeq(dds_final_with_ANIMAL_031_TOKEN)

rld_final_with_ANIMAL_031_TOKEN <- rlog(
  dds_final_with_ANIMAL_031_TOKEN,
  blind = final_rlog_blind
)

mat_rlog_final_with_ANIMAL_031_TOKEN <- assay(rld_final_with_ANIMAL_031_TOKEN)

saveRDS(
  dds_final_with_ANIMAL_031_TOKEN,
  file.path(outdir, "01_objects/dds_final_wild_all_with_ANIMAL_031_TOKEN_design_Site.rds")
)

saveRDS(
  rld_final_with_ANIMAL_031_TOKEN,
  file.path(outdir, "01_objects/rld_final_wild_all_with_ANIMAL_031_TOKEN_design_Site.rds")
)

write.csv(
  mat_rlog_final_with_ANIMAL_031_TOKEN,
  file.path(outdir, "02_global_QC_PCA_PERMANOVA/04_final_matrices/RLOG_final_wild_all_with_ANIMAL_031_TOKEN_genes_x_samples.csv")
)

write.csv(
  t(mat_rlog_final_with_ANIMAL_031_TOKEN),
  file.path(outdir, "02_global_QC_PCA_PERMANOVA/04_final_matrices/RLOG_final_wild_all_with_ANIMAL_031_TOKEN_samples_x_genes.csv")
)

write.csv(
  traits_final_matrix,
  file.path(outdir, "00_metadata/metadata_final_wild_all_with_ANIMAL_031_TOKEN.csv"),
  row.names = FALSE
)

# Wild known-sex only matrix for sPLS-DA, WGCNA, ML
splsda_samples <- traits_final_matrix %>%
  dplyr::filter(Known_sex) %>%
  dplyr::pull(Sample)

mat_rlog_wild_known <- mat_rlog_final_with_ANIMAL_031_TOKEN[, splsda_samples, drop = FALSE]

metadata_wild_known <- traits_final_matrix %>%
  dplyr::filter(Sample %in% splsda_samples) %>%
  dplyr::arrange(match(Sample, colnames(mat_rlog_wild_known)))

stopifnot(all(metadata_wild_known$Sample == colnames(mat_rlog_wild_known)))

write.csv(
  mat_rlog_wild_known,
  file.path(outdir, "02_global_QC_PCA_PERMANOVA/04_final_matrices/RLOG_final_wild_known48_no_ANIMAL_031_TOKEN_genes_x_samples.csv")
)

write.csv(
  t(mat_rlog_wild_known),
  file.path(outdir, "02_global_QC_PCA_PERMANOVA/04_final_matrices/RLOG_final_wild_known48_no_ANIMAL_031_TOKEN_samples_x_genes.csv")
)

write.csv(
  t(mat_rlog_wild_known),
  file.path(outdir, "02_global_QC_PCA_PERMANOVA/04_final_matrices/RLOG_final_wild_known48_no_ANIMAL_031_TOKEN_samples_x_genes_for_sPLSDA.csv")
)

write.csv(
  metadata_wild_known,
  file.path(outdir, "00_metadata/metadata_wild_known48_no_ANIMAL_031_TOKEN.csv"),
  row.names = FALSE
)

write.csv(
  metadata_wild_known,
  file.path(outdir, "02_global_QC_PCA_PERMANOVA/04_final_matrices/metadata_wild_known48_no_ANIMAL_031_TOKEN_for_sPLSDA.csv"),
  row.names = FALSE
)

# ANIMAL_031_TOKEN matrix for later projection
if ("ANIMAL_031_TOKEN" %in% colnames(mat_rlog_final_with_ANIMAL_031_TOKEN)) {
  
  mat_ANIMAL_031_TOKEN <- mat_rlog_final_with_ANIMAL_031_TOKEN[, "ANIMAL_031_TOKEN", drop = FALSE]
  
  write.csv(
    mat_ANIMAL_031_TOKEN,
    file.path(outdir, "02_global_QC_PCA_PERMANOVA/04_final_matrices/RLOG_final_ANIMAL_031_TOKEN_genes_x_sample_for_projection.csv")
  )
}


# ==========================================================
# K. FINAL PCA USING FINAL MATRICES
# ==========================================================

# Safe PCA mappings:
# 1. Site as color, Sex as shape.
# 2. Maturity as color, Sex as shape.
# 3. Never shape = Site unless manual shapes are explicitly needed.

pca_final_matrix_site <- run_custom_pca(
  rlog_mat = mat_rlog_final_with_ANIMAL_031_TOKEN,
  metadata = traits_final_matrix,
  ntop = 500,
  out_prefix = file.path(outdir, "02_global_QC_PCA_PERMANOVA/02_PCA/PCA_final_matrix_wild_all_with_ANIMAL_031_TOKEN_colorSite_shapeSex"),
  color_var = "Site",
  shape_var = "Sex",
  label_points = TRUE
)

pca_final_matrix_maturity <- run_custom_pca(
  rlog_mat = mat_rlog_final_with_ANIMAL_031_TOKEN,
  metadata = traits_final_matrix,
  ntop = 500,
  out_prefix = file.path(outdir, "02_global_QC_PCA_PERMANOVA/02_PCA/PCA_final_matrix_wild_all_with_ANIMAL_031_TOKEN_colorMaturity_shapeSex"),
  color_var = "Maturity",
  shape_var = "Sex",
  label_points = TRUE
)

pca_final_wild_known_site <- run_custom_pca(
  rlog_mat = mat_rlog_wild_known,
  metadata = metadata_wild_known,
  ntop = 500,
  out_prefix = file.path(outdir, "02_global_QC_PCA_PERMANOVA/02_PCA/PCA_final_wild_known48_colorSite_shapeSex"),
  color_var = "Site",
  shape_var = "Sex",
  label_points = TRUE
)

pca_final_wild_known_maturity <- run_custom_pca(
  rlog_mat = mat_rlog_wild_known,
  metadata = metadata_wild_known,
  ntop = 500,
  out_prefix = file.path(outdir, "02_global_QC_PCA_PERMANOVA/02_PCA/PCA_final_wild_known48_colorMaturity_shapeSex"),
  color_var = "Maturity",
  shape_var = "Sex",
  label_points = TRUE
)


# ==========================================================
# L. README AND SESSION INFO
# ==========================================================

end_time_script <- Sys.time()
elapsed_script <- difftime(end_time_script, start_time_script, units = "mins")

sink(file.path(outdir, "09_logs_sessionInfo/README_T2_01_global_QC_PCA_PERMANOVA.txt"))

cat("T2_01_global_QC_PCA_PERMANOVA\n")
cat("================================\n\n")

cat("Purpose:\n")
cat("Start from original Ind_traits.csv and .out count files; create Trial 2 DESeq2/rlog objects.\n\n")

cat("Input paths:\n")
cat("base_input_dir:", base_input_dir, "\n")
cat("metadata_file:", metadata_file, "\n")
cat("counts_dir:", counts_dir, "\n\n")

cat("Count file pattern:\n")
cat("fileName = paste0(Sample, 'countREV.out')\n\n")

cat("Dataset summary:\n")
print(dataset_summary)
cat("\n\n")

cat("Metadata table Site x Sex:\n")
print(table(traits$Site, traits$Sex))
cat("\n\n")

cat("Metadata table Maturity x Sex:\n")
print(table(traits$Maturity, traits$Sex))
cat("\n\n")

cat("Gene filtering:\n")
cat("min_count_per_sample:", min_count_per_sample, "\n")
cat("min_samples_expressed:", min_samples_expressed, "\n")
cat("Exploratory genes retained:", nrow(dds_exploratory_all), "\n")
cat("Final genes retained:", nrow(dds_final_with_ANIMAL_031_TOKEN), "\n\n")

cat("Designs:\n")
cat("Exploratory design:", deparse(exploratory_design), "\n")
cat("Final with ANIMAL_031_TOKEN design:", deparse(final_design_with_ANIMAL_031_TOKEN), "\n")
cat("Final known-sex design for next script:", deparse(final_design_known_sex), "\n\n")

cat("PCA plotting rule:\n")
cat("Site was used as color, not shape, to avoid ggplot2 shape-limit warnings.\n")
cat("Shape was assigned to Sex in PCA plots.\n\n")

cat("PERMANOVA all exploratory:\n")
print(permanova_all_origin)
cat("\n\n")

cat("PERMANOVA wild known-sex:\n")
print(permanova_wild_known)
cat("\n\n")

cat("Betadisper summary:\n")
print(betadisper_summary)
cat("\n\n")

cat("Key outputs:\n")
cat("- 00_metadata/metadata_clean_all_samples.csv\n")
cat("- 00_metadata/metadata_final_wild_all_with_ANIMAL_031_TOKEN.csv\n")
cat("- 00_metadata/metadata_wild_known48_no_ANIMAL_031_TOKEN.csv\n")
cat("- 01_objects/dds_final_wild_all_with_ANIMAL_031_TOKEN_design_Site.rds\n")
cat("- 01_objects/rld_final_wild_all_with_ANIMAL_031_TOKEN_design_Site.rds\n")
cat("- 02_global_QC_PCA_PERMANOVA/04_final_matrices/RLOG_final_wild_all_with_ANIMAL_031_TOKEN_genes_x_samples.csv\n")
cat("- 02_global_QC_PCA_PERMANOVA/04_final_matrices/RLOG_final_wild_known48_no_ANIMAL_031_TOKEN_genes_x_samples.csv\n")
cat("- 02_global_QC_PCA_PERMANOVA/04_final_matrices/RLOG_final_ANIMAL_031_TOKEN_genes_x_sample_for_projection.csv\n")

sink()

sink(file.path(outdir, "09_logs_sessionInfo/sessionInfo_T2_01.txt"))
sessionInfo()
sink()

message("T2_01 completed.")
message("Elapsed time: ", round(as.numeric(elapsed_script), 2), " minutes")

############################################################
# END T2_01
############################################################