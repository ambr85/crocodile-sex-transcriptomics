############################################################
# T2_02_DESeq2_sex_contrast.R
#
# Sex baseline paper - Trial 2
#
# Purpose:
#   Run DESeq2 sex-associated differential expression analysis
#   in wild known-sex crocodiles only.
#
# Main model:
#   design = ~ Site + Sex
#   contrast = Male vs Female
#
# Interpretation:
#   This is gene-level differential expression.
#   Negative log2FC means higher expression in females
#   because the contrast is Male vs Female.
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

script_outdir <- file.path(outdir, "03_DESeq2_sex")

dir.create(script_outdir, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(script_outdir, "01_input_QC"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(script_outdir, "02_objects"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(script_outdir, "03_contrast_tables"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(script_outdir, "04_figures_volcano_MA"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(script_outdir, "05_figures_expression"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(script_outdir, "06_heatmaps"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(script_outdir, "07_gene_lists_for_integration"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(script_outdir, "08_sensitivity_models"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "09_logs_sessionInfo"), showWarnings = FALSE, recursive = TRUE)

if (!dir.exists(outdir)) {
  stop("T2 outdir does not exist. Run T2_01 first: ", outdir)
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

min_count_per_sample <- 10
min_samples_expressed <- 3

main_design <- ~ Site + Sex
main_contrast <- c("Sex", "Male", "Female")

rlog_blind <- FALSE

alpha_fdr <- 0.05
lfc_threshold <- 1

top_heatmap_n <- c(25, 50, 100)

gene_of_interest <- "ZP1"

# Sensitivity models kept simple and clearly secondary.
run_sensitivity_models <- TRUE

sensitivity_models <- list(
  Sex_only = ~ Sex,
  Site_Sex = ~ Site + Sex,
  TL_Sex = ~ TL + Sex,
  Site_TL_Sex = ~ Site + TL + Sex
)


# ==========================================================
# D. READ METADATA
# ==========================================================

# Prefer cleaned T2 metadata from T2_01 if available
metadata_t2_file <- file.path(outdir, "00_metadata/metadata_wild_known48_no_ANIMAL_031_TOKEN.csv")

if (file.exists(metadata_t2_file)) {
  
  metadata_known <- read.csv(
    metadata_t2_file,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  
} else {
  
  traits <- read.csv(metadata_file, stringsAsFactors = FALSE, check.names = FALSE)
  
  required_cols <- c("Sample", "Site", "Sex", "Maturity", "TL", "Weight")
  missing_cols <- setdiff(required_cols, colnames(traits))
  
  if (length(missing_cols) > 0) {
    stop(
      "Ind_traits.csv is missing required columns: ",
      paste(missing_cols, collapse = ", ")
    )
  }
  
  metadata_known <- traits %>%
    dplyr::mutate(
      Sample = as.character(Sample),
      Site = as.character(Site),
      Sex = as.character(Sex),
      Maturity = as.character(Maturity),
      TL = suppressWarnings(as.numeric(TL)),
      Weight = suppressWarnings(as.numeric(Weight)),
      Origin = ifelse(Site == "CC", "Captive", "Wild"),
      Known_sex = Sex %in% c("Female", "Male")
    ) %>%
    dplyr::filter(
      Origin == "Wild",
      Known_sex,
      Sample != "ANIMAL_031_TOKEN"
    )
}

metadata_known <- metadata_known %>%
  dplyr::mutate(
    Sample = as.character(Sample),
    Site = factor(Site),
    Sex = factor(Sex, levels = c("Female", "Male")),
    Maturity = factor(Maturity),
    TL = suppressWarnings(as.numeric(TL)),
    Weight = suppressWarnings(as.numeric(Weight)),
    fileName = paste0(Sample, "countREV.out")
  ) %>%
  dplyr::filter(Sex %in% c("Female", "Male"))

metadata_known <- metadata_known %>%
  dplyr::arrange(Sample)

write.csv(
  metadata_known,
  file.path(script_outdir, "01_input_QC/metadata_wild_known_sex_for_DESeq2.csv"),
  row.names = FALSE
)

write.csv(
  as.data.frame(table(metadata_known$Site, metadata_known$Sex)),
  file.path(script_outdir, "01_input_QC/table_site_by_sex.csv"),
  row.names = FALSE
)

write.csv(
  as.data.frame(table(metadata_known$Maturity, metadata_known$Sex)),
  file.path(script_outdir, "01_input_QC/table_maturity_by_sex.csv"),
  row.names = FALSE
)


# ==========================================================
# E. CHECK COUNT FILES
# ==========================================================

metadata_known <- metadata_known %>%
  dplyr::mutate(
    count_file_full_path = file.path(counts_dir, fileName),
    count_file_exists = file.exists(count_file_full_path)
  )

missing_files <- metadata_known %>%
  dplyr::filter(!count_file_exists) %>%
  dplyr::select(Sample, fileName, count_file_full_path)

write.csv(
  missing_files,
  file.path(script_outdir, "01_input_QC/missing_count_files.csv"),
  row.names = FALSE
)

if (nrow(missing_files) > 0) {
  print(missing_files)
  stop("Some count files are missing. Check fileName pattern and counts_dir.")
}

sampleTable_known <- metadata_known %>%
  dplyr::transmute(
    sampleName = Sample,
    fileName = fileName,
    Site = Site,
    Sex = Sex,
    Maturity = Maturity,
    TL = TL,
    Weight = Weight
  )

write.csv(
  sampleTable_known,
  file.path(script_outdir, "01_input_QC/sampleTable_wild_known_for_HTSeqCount.csv"),
  row.names = FALSE
)


# ==========================================================
# F. BUILD MAIN DESEQ2 OBJECT
# ==========================================================

dds_main <- DESeqDataSetFromHTSeqCount(
  sampleTable = sampleTable_known,
  directory = counts_dir,
  design = main_design
)

keep <- rowSums(counts(dds_main) >= min_count_per_sample) >= min_samples_expressed

dds_main <- dds_main[keep, ]

dds_main$Site <- droplevels(dds_main$Site)
dds_main$Sex <- factor(dds_main$Sex, levels = c("Female", "Male"))
dds_main$Maturity <- droplevels(dds_main$Maturity)

dds_main <- DESeq(dds_main)

saveRDS(
  dds_main,
  file.path(script_outdir, "02_objects/dds_wild_known48_design_Site_Sex.rds")
)

write.csv(
  counts(dds_main, normalized = FALSE),
  file.path(script_outdir, "02_objects/counts_filtered_raw_wild_known48_genes_x_samples.csv")
)

write.csv(
  counts(dds_main, normalized = TRUE),
  file.path(script_outdir, "02_objects/counts_filtered_normalized_wild_known48_genes_x_samples.csv")
)


# ==========================================================
# G. RLOG FOR FIGURES
# ==========================================================

rld_main <- rlog(dds_main, blind = rlog_blind)

saveRDS(
  rld_main,
  file.path(script_outdir, "02_objects/rld_wild_known48_design_Site_Sex.rds")
)

rlog_mat <- assay(rld_main)

write.csv(
  rlog_mat,
  file.path(script_outdir, "02_objects/RLOG_wild_known48_genes_x_samples.csv")
)

write.csv(
  t(rlog_mat),
  file.path(script_outdir, "02_objects/RLOG_wild_known48_samples_x_genes.csv")
)


# ==========================================================
# H. MAIN DESEQ2 CONTRAST: MALE VS FEMALE
# ==========================================================

res_main <- results(
  dds_main,
  contrast = main_contrast,
  alpha = alpha_fdr
)

res_main_df <- as.data.frame(res_main) %>%
  tibble::rownames_to_column("GeneID") %>%
  dplyr::mutate(
    Direction = dplyr::case_when(
      is.na(log2FoldChange) ~ NA_character_,
      log2FoldChange > 0 ~ "Male_up",
      log2FoldChange < 0 ~ "Female_up",
      TRUE ~ "No_change"
    ),
    Significant_FDR05_LFC1 = !is.na(padj) &
      padj < alpha_fdr &
      abs(log2FoldChange) >= lfc_threshold,
    Significant_FDR05 = !is.na(padj) &
      padj < alpha_fdr,
    Nominal_p05_LFC1 = !is.na(pvalue) &
      pvalue < 0.05 &
      abs(log2FoldChange) >= lfc_threshold,
    neg_log10_padj = -log10(padj),
    neg_log10_pvalue = -log10(pvalue)
  ) %>%
  dplyr::arrange(padj, pvalue)

write.csv(
  res_main_df,
  file.path(script_outdir, "03_contrast_tables/DESeq2_main_Male_vs_Female_design_Site_Sex_all_genes.csv"),
  row.names = FALSE
)

res_strict <- res_main_df %>%
  dplyr::filter(Significant_FDR05_LFC1)

res_fdr05 <- res_main_df %>%
  dplyr::filter(Significant_FDR05)

res_nominal <- res_main_df %>%
  dplyr::filter(Nominal_p05_LFC1)

write.csv(
  res_strict,
  file.path(script_outdir, "03_contrast_tables/DESeq2_main_Male_vs_Female_FDR05_LFC1.csv"),
  row.names = FALSE
)

write.csv(
  res_fdr05,
  file.path(script_outdir, "03_contrast_tables/DESeq2_main_Male_vs_Female_FDR05_anyLFC.csv"),
  row.names = FALSE
)

write.csv(
  res_nominal,
  file.path(script_outdir, "03_contrast_tables/DESeq2_main_Male_vs_Female_nominalP05_LFC1_exploratory.csv"),
  row.names = FALSE
)

summary_main <- data.frame(
  Contrast = "Male_vs_Female",
  Design = "~ Site + Sex",
  n_genes_tested = nrow(res_main_df),
  n_FDR05_anyLFC = nrow(res_fdr05),
  n_FDR05_LFC1 = nrow(res_strict),
  n_nominalP05_LFC1 = nrow(res_nominal),
  n_Male_up_FDR05_LFC1 = sum(res_strict$Direction == "Male_up", na.rm = TRUE),
  n_Female_up_FDR05_LFC1 = sum(res_strict$Direction == "Female_up", na.rm = TRUE),
  stringsAsFactors = FALSE
)

write.csv(
  summary_main,
  file.path(script_outdir, "03_contrast_tables/DESeq2_main_summary_counts.csv"),
  row.names = FALSE
)


# ==========================================================
# I. VOLCANO PLOT
# ==========================================================

volcano_df <- res_main_df %>%
  dplyr::mutate(
    VolcanoClass = dplyr::case_when(
      Significant_FDR05_LFC1 & Direction == "Male_up" ~ "Male_up_FDR05_LFC1",
      Significant_FDR05_LFC1 & Direction == "Female_up" ~ "Female_up_FDR05_LFC1",
      !is.na(pvalue) & pvalue < 0.05 & abs(log2FoldChange) >= lfc_threshold ~ "Nominal_p05_LFC1",
      TRUE ~ "Not_significant"
    ),
    Label = dplyr::case_when(
      GeneID == gene_of_interest ~ GeneID,
      Significant_FDR05_LFC1 ~ GeneID,
      TRUE ~ NA_character_
    )
  )

p_volcano <- ggplot2::ggplot(
  volcano_df,
  ggplot2::aes(
    x = log2FoldChange,
    y = neg_log10_pvalue,
    color = VolcanoClass
  )
) +
  ggplot2::geom_point(alpha = 0.7, size = 1.6) +
  ggplot2::geom_vline(
    xintercept = c(-lfc_threshold, lfc_threshold),
    linetype = "dashed",
    linewidth = 0.3
  ) +
  ggplot2::geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed",
    linewidth = 0.3
  ) +
  ggrepel::geom_text_repel(
    ggplot2::aes(label = Label),
    max.overlaps = 50,
    size = 3,
    na.rm = TRUE
  ) +
  ggplot2::theme_bw() +
  ggplot2::labs(
    title = "DESeq2 sex contrast: Male vs Female",
    subtitle = "Design: ~ Site + Sex; negative log2FC = Female-up",
    x = "log2 fold change (Male vs Female)",
    y = "-log10 nominal p-value",
    color = "Class"
  )

pdf(
  file.path(script_outdir, "04_figures_volcano_MA/Volcano_Male_vs_Female_design_Site_Sex.pdf"),
  width = 7.5,
  height = 6
)
print(p_volcano)
dev.off()

png(
  file.path(script_outdir, "04_figures_volcano_MA/Volcano_Male_vs_Female_design_Site_Sex.png"),
  width = 2000,
  height = 1600,
  res = 250
)
print(p_volcano)
dev.off()


# ==========================================================
# J. MA PLOT
# ==========================================================

ma_df <- res_main_df %>%
  dplyr::mutate(
    MAClass = dplyr::case_when(
      Significant_FDR05_LFC1 & Direction == "Male_up" ~ "Male_up_FDR05_LFC1",
      Significant_FDR05_LFC1 & Direction == "Female_up" ~ "Female_up_FDR05_LFC1",
      TRUE ~ "Not_strict"
    ),
    Label = dplyr::case_when(
      GeneID == gene_of_interest ~ GeneID,
      Significant_FDR05_LFC1 ~ GeneID,
      TRUE ~ NA_character_
    )
  )

p_ma <- ggplot2::ggplot(
  ma_df,
  ggplot2::aes(
    x = baseMean,
    y = log2FoldChange,
    color = MAClass
  )
) +
  ggplot2::geom_point(alpha = 0.7, size = 1.5) +
  ggplot2::scale_x_log10() +
  ggplot2::geom_hline(yintercept = 0, linewidth = 0.3) +
  ggplot2::geom_hline(
    yintercept = c(-lfc_threshold, lfc_threshold),
    linetype = "dashed",
    linewidth = 0.3
  ) +
  ggrepel::geom_text_repel(
    ggplot2::aes(label = Label),
    max.overlaps = 50,
    size = 3,
    na.rm = TRUE
  ) +
  ggplot2::theme_bw() +
  ggplot2::labs(
    title = "MA plot: Male vs Female",
    subtitle = "Design: ~ Site + Sex; negative log2FC = Female-up",
    x = "Mean normalized count",
    y = "log2 fold change (Male vs Female)",
    color = "Class"
  )

pdf(
  file.path(script_outdir, "04_figures_volcano_MA/MAplot_Male_vs_Female_design_Site_Sex.pdf"),
  width = 7.5,
  height = 6
)
print(p_ma)
dev.off()

png(
  file.path(script_outdir, "04_figures_volcano_MA/MAplot_Male_vs_Female_design_Site_Sex.png"),
  width = 2000,
  height = 1600,
  res = 250
)
print(p_ma)
dev.off()


# ==========================================================
# K. GENE OF INTEREST EXPRESSION PLOT
# ==========================================================

if (gene_of_interest %in% rownames(rlog_mat)) {
  
  goi_df <- data.frame(
    Sample = colnames(rlog_mat),
    Expression = as.numeric(rlog_mat[gene_of_interest, ]),
    stringsAsFactors = FALSE
  ) %>%
    dplyr::left_join(
      metadata_known %>%
        dplyr::select(Sample, Site, Sex, Maturity, TL, Weight),
      by = "Sample"
    )
  
  goi_stats <- res_main_df %>%
    dplyr::filter(GeneID == gene_of_interest)
  
  write.csv(
    goi_df,
    file.path(script_outdir, "05_figures_expression/ZP1_rlog_expression_by_sample.csv"),
    row.names = FALSE
  )
  
  write.csv(
    goi_stats,
    file.path(script_outdir, "05_figures_expression/ZP1_DESeq2_result.csv"),
    row.names = FALSE
  )
  
  p_goi <- ggplot2::ggplot(
    goi_df,
    ggplot2::aes(
      x = Sex,
      y = Expression,
      fill = Sex
    )
  ) +
    ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.75) +
    ggplot2::geom_jitter(
      ggplot2::aes(color = Site, shape = Maturity),
      width = 0.15,
      size = 2.5,
      alpha = 0.9
    ) +
    ggplot2::theme_bw() +
    ggplot2::labs(
      title = paste0(gene_of_interest, " rlog expression"),
      subtitle = "Color = Site; shape = Maturity",
      x = "Field-confirmed sex",
      y = "rlog expression"
    )
  
  pdf(
    file.path(script_outdir, "05_figures_expression/ZP1_rlog_expression_by_Sex.pdf"),
    width = 6.5,
    height = 5.5
  )
  print(p_goi)
  dev.off()
  
  png(
    file.path(script_outdir, "05_figures_expression/ZP1_rlog_expression_by_Sex.png"),
    width = 1700,
    height = 1400,
    res = 250
  )
  print(p_goi)
  dev.off()
  
} else {
  
  warning(gene_of_interest, " was not found in rlog matrix rownames.")
}


# ==========================================================
# L. HEATMAPS
# ==========================================================

metadata_heatmap <- metadata_known %>%
  dplyr::select(Sample, Site, Sex, Maturity, TL, Weight) %>%
  dplyr::arrange(match(Sample, colnames(rlog_mat)))

rownames(metadata_heatmap) <- metadata_heatmap$Sample

annotation_col <- metadata_heatmap %>%
  dplyr::select(Site, Sex, Maturity)

for (n_top in top_heatmap_n) {
  
  ranked_genes_for_heatmap <- res_main_df %>%
    dplyr::filter(!is.na(pvalue)) %>%
    dplyr::arrange(pvalue)
  
  n_take <- min(n_top, nrow(ranked_genes_for_heatmap))
  
  top_genes <- ranked_genes_for_heatmap %>%
    dplyr::slice_head(n = n_take) %>%
    dplyr::pull(GeneID)
  
  top_genes <- top_genes[top_genes %in% rownames(rlog_mat)]
  
  heat_mat <- rlog_mat[top_genes, , drop = FALSE]
  
  heat_mat_z <- t(scale(t(heat_mat)))
  heat_mat_z[!is.finite(heat_mat_z)] <- 0
  
  pdf(
    file.path(
      script_outdir,
      "06_heatmaps",
      paste0("Heatmap_top", n_top, "_nominalP_genes_Male_vs_Female.pdf")
    ),
    width = 9,
    height = 8
  )
  
  pheatmap::pheatmap(
    heat_mat_z,
    annotation_col = annotation_col,
    show_colnames = TRUE,
    show_rownames = TRUE,
    fontsize_row = ifelse(n_top > 50, 5, 7),
    fontsize_col = 6,
    main = paste0("Top ", n_top, " DESeq2 nominal genes: Male vs Female")
  )
  
  dev.off()
  
  png(
    file.path(
      script_outdir,
      "06_heatmaps",
      paste0("Heatmap_top", n_top, "_nominalP_genes_Male_vs_Female.png")
    ),
    width = 2200,
    height = 2000,
    res = 250
  )
  
  pheatmap::pheatmap(
    heat_mat_z,
    annotation_col = annotation_col,
    show_colnames = TRUE,
    show_rownames = TRUE,
    fontsize_row = ifelse(n_top > 50, 5, 7),
    fontsize_col = 6,
    main = paste0("Top ", n_top, " DESeq2 nominal genes: Male vs Female")
  )
  
  dev.off()
  
  write.csv(
    data.frame(GeneID = top_genes),
    file.path(
      script_outdir,
      "06_heatmaps",
      paste0("genes_top", n_top, "_nominalP_for_heatmap.csv")
    ),
    row.names = FALSE
  )
}


# ==========================================================
# M. EXPORT GENE LISTS FOR INTEGRATION
# ==========================================================

candidate_gene_lists <- list(
  DESeq2_FDR05_LFC1 = res_strict$GeneID,
  DESeq2_FDR05_anyLFC = res_fdr05$GeneID,
  DESeq2_nominalP05_LFC1 = res_nominal$GeneID,
  DESeq2_top25_nominalP = res_main_df %>%
    dplyr::filter(!is.na(pvalue)) %>%
    dplyr::arrange(pvalue) %>%
    dplyr::slice_head(n = 25) %>%
    dplyr::pull(GeneID),
  DESeq2_top50_nominalP = res_main_df %>%
    dplyr::filter(!is.na(pvalue)) %>%
    dplyr::arrange(pvalue) %>%
    dplyr::slice_head(n = 50) %>%
    dplyr::pull(GeneID),
  DESeq2_top100_nominalP = res_main_df %>%
    dplyr::filter(!is.na(pvalue)) %>%
    dplyr::arrange(pvalue) %>%
    dplyr::slice_head(n = 100) %>%
    dplyr::pull(GeneID)
)

for (nm in names(candidate_gene_lists)) {
  
  write.csv(
    data.frame(GeneID = unique(candidate_gene_lists[[nm]])),
    file.path(
      script_outdir,
      "07_gene_lists_for_integration",
      paste0(nm, ".csv")
    ),
    row.names = FALSE
  )
}

saveRDS(
  candidate_gene_lists,
  file.path(script_outdir, "07_gene_lists_for_integration/DESeq2_candidate_gene_lists.rds")
)


# ==========================================================
# N. SIMPLE SENSITIVITY MODELS
# ==========================================================

sensitivity_summary_list <- list()

if (run_sensitivity_models) {
  
  for (model_name in names(sensitivity_models)) {
    
    message("Running sensitivity model: ", model_name)
    
    model_design <- sensitivity_models[[model_name]]
    
    dds_sens <- DESeqDataSetFromHTSeqCount(
      sampleTable = sampleTable_known,
      directory = counts_dir,
      design = model_design
    )
    
    keep_sens <- rowSums(counts(dds_sens) >= min_count_per_sample) >= min_samples_expressed
    dds_sens <- dds_sens[keep_sens, ]
    
    dds_sens$Site <- droplevels(dds_sens$Site)
    dds_sens$Sex <- factor(dds_sens$Sex, levels = c("Female", "Male"))
    dds_sens$Maturity <- droplevels(dds_sens$Maturity)
    
    dds_sens <- DESeq(dds_sens)
    
    res_sens <- results(
      dds_sens,
      contrast = main_contrast,
      alpha = alpha_fdr
    )
    
    res_sens_df <- as.data.frame(res_sens) %>%
      tibble::rownames_to_column("GeneID") %>%
      dplyr::mutate(
        Model = model_name,
        Design = deparse(model_design),
        Direction = dplyr::case_when(
          is.na(log2FoldChange) ~ NA_character_,
          log2FoldChange > 0 ~ "Male_up",
          log2FoldChange < 0 ~ "Female_up",
          TRUE ~ "No_change"
        ),
        Significant_FDR05_LFC1 = !is.na(padj) &
          padj < alpha_fdr &
          abs(log2FoldChange) >= lfc_threshold,
        Significant_FDR05 = !is.na(padj) &
          padj < alpha_fdr,
        Nominal_p05_LFC1 = !is.na(pvalue) &
          pvalue < 0.05 &
          abs(log2FoldChange) >= lfc_threshold
      ) %>%
      dplyr::arrange(padj, pvalue)
    
    write.csv(
      res_sens_df,
      file.path(
        script_outdir,
        "08_sensitivity_models",
        paste0("DESeq2_sensitivity_", model_name, "_Male_vs_Female_all_genes.csv")
      ),
      row.names = FALSE
    )
    
    sensitivity_summary_list[[model_name]] <- data.frame(
      Model = model_name,
      Design = deparse(model_design),
      n_genes_tested = nrow(res_sens_df),
      n_FDR05_anyLFC = sum(res_sens_df$Significant_FDR05, na.rm = TRUE),
      n_FDR05_LFC1 = sum(res_sens_df$Significant_FDR05_LFC1, na.rm = TRUE),
      n_nominalP05_LFC1 = sum(res_sens_df$Nominal_p05_LFC1, na.rm = TRUE),
      n_Male_up_FDR05_LFC1 = sum(
        res_sens_df$Significant_FDR05_LFC1 &
          res_sens_df$Direction == "Male_up",
        na.rm = TRUE
      ),
      n_Female_up_FDR05_LFC1 = sum(
        res_sens_df$Significant_FDR05_LFC1 &
          res_sens_df$Direction == "Female_up",
        na.rm = TRUE
      ),
      stringsAsFactors = FALSE
    )
  }
}

sensitivity_summary <- dplyr::bind_rows(sensitivity_summary_list)

write.csv(
  sensitivity_summary,
  file.path(script_outdir, "08_sensitivity_models/DESeq2_sensitivity_summary.csv"),
  row.names = FALSE
)


# ==========================================================
# O. README AND SESSION INFO
# ==========================================================

end_time_script <- Sys.time()
elapsed_script <- difftime(end_time_script, units = "mins")

sink(file.path(outdir, "09_logs_sessionInfo/README_T2_02_DESeq2_sex_contrast.txt"))

cat("T2_02_DESeq2_sex_contrast\n")
cat("================================\n\n")

cat("Purpose:\n")
cat("Run DESeq2 sex-associated differential expression in wild known-sex samples only.\n\n")

cat("Input paths:\n")
cat("metadata_file:", metadata_file, "\n")
cat("counts_dir:", counts_dir, "\n")
cat("T2 metadata used if available:", metadata_t2_file, "\n\n")

cat("Main model:\n")
cat("design:", deparse(main_design), "\n")
cat("contrast: Sex Male vs Female\n\n")

cat("Interpretation:\n")
cat("Negative log2FC means Female-up because contrast is Male vs Female.\n\n")

cat("Sample table:\n")
cat("n samples:", nrow(sampleTable_known), "\n")
cat("Sex table:\n")
print(table(sampleTable_known$Sex))
cat("\nSite x Sex:\n")
print(table(sampleTable_known$Site, sampleTable_known$Sex))
cat("\nMaturity x Sex:\n")
print(table(sampleTable_known$Maturity, sampleTable_known$Sex))
cat("\n\n")

cat("Filtering:\n")
cat("min_count_per_sample:", min_count_per_sample, "\n")
cat("min_samples_expressed:", min_samples_expressed, "\n")
cat("genes retained:", nrow(dds_main), "\n\n")

cat("Main DESeq2 summary:\n")
print(summary_main)
cat("\n\n")

cat("Top 20 genes by adjusted p-value:\n")
print(head(res_main_df, 20))
cat("\n\n")

if (gene_of_interest %in% res_main_df$GeneID) {
  cat("Gene of interest result:\n")
  print(res_main_df %>% dplyr::filter(GeneID == gene_of_interest))
  cat("\n\n")
}

cat("Sensitivity summary:\n")
print(sensitivity_summary)
cat("\n\n")

cat("Key outputs:\n")
cat("- 03_DESeq2_sex/03_contrast_tables/DESeq2_main_Male_vs_Female_design_Site_Sex_all_genes.csv\n")
cat("- 03_DESeq2_sex/03_contrast_tables/DESeq2_main_Male_vs_Female_FDR05_LFC1.csv\n")
cat("- 03_DESeq2_sex/04_figures_volcano_MA/Volcano_Male_vs_Female_design_Site_Sex.pdf\n")
cat("- 03_DESeq2_sex/04_figures_volcano_MA/MAplot_Male_vs_Female_design_Site_Sex.pdf\n")
cat("- 03_DESeq2_sex/05_figures_expression/ZP1_rlog_expression_by_Sex.pdf\n")
cat("- 03_DESeq2_sex/06_heatmaps/Heatmap_top50_nominalP_genes_Male_vs_Female.pdf\n")
cat("- 03_DESeq2_sex/07_gene_lists_for_integration/DESeq2_candidate_gene_lists.rds\n")

sink()

sink(file.path(outdir, "09_logs_sessionInfo/sessionInfo_T2_02.txt"))
sessionInfo()
sink()

message("T2_02 completed.")
message("Elapsed time: ", round(as.numeric(elapsed_script), 2), " minutes")

############################################################
# END T2_02
############################################################