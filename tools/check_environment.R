#!/usr/bin/env Rscript
a<-commandArgs(TRUE)
groups<-list(
  models=c('DESeq2','WGCNA','mixOmics','glmnet','filelock','jsonlite','dplyr','pROC'),
  figures=c('ggplot2','dplyr','tidyr','stringr','patchwork','ggrepel','scales','svglite','vegan'),
  functional=c('DESeq2','AnnotationDbi','org.Hs.eg.db','GO.db','clusterProfiler','KEGGREST'),
  developmental=c('vegan','permute'))
which<-if(length(a))a[1]else'all'
if(!which %in% c(names(groups),'all'))stop('Use models, figures, functional, developmental or all')
packages<-unique(if(which=='all')unlist(groups)else groups[[which]])
versions<-vapply(packages,function(p)if(requireNamespace(p,quietly=TRUE))as.character(packageVersion(p))else'MISSING',character(1))
cat(R.version.string,'\n');print(data.frame(Package=packages,Installed=versions),row.names=FALSE)
if(any(versions=='MISSING'))quit(status=1)
cat('Dependency availability check passed. This is not an exact historical-environment verification.\n')
