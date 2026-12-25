#!/usr/bin/env Rscript
# Installs compatible current packages, not a certified historical lockfile.
cran<-c('WGCNA','glmnet','filelock','jsonlite','dplyr','pROC','ggplot2','tidyr','stringr','patchwork','ggrepel','scales','svglite','vegan','permute','broom','ggtext','forcats','matrixStats','msigdbr','pheatmap','purrr','readr','tibble','tidyverse')
bioc<-c('DESeq2','mixOmics','GSVA','clusterProfiler','org.Hs.eg.db','AnnotationDbi','GO.db','KEGGREST','BiocParallel','SummarizedExperiment','S4Vectors','enrichplot')
options(repos=c(CRAN='https://cloud.r-project.org'))
if(!requireNamespace('BiocManager',quietly=TRUE))install.packages('BiocManager')
missing<-cran[!vapply(cran,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing))install.packages(missing)
missing<-bioc[!vapply(bioc,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing))BiocManager::install(missing,ask=FALSE,update=FALSE)
cat('Use the environment profiles for exact recorded versions. This installer does not restore those historical versions.\n')
