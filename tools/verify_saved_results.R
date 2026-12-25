#!/usr/bin/env Rscript
# Read-only checks; reports aggregate results only and never fits a model.
a<-commandArgs(TRUE)
if(length(a)!=1)stop('Usage: Rscript tools/verify_saved_results.R /absolute/private/workspace')
workspace<-normalizePath(a[1]);study<-file.path(workspace,'study_consolidated_2026-11-20')
spec<-data.frame(run=c('final48_v2','genes_maturity_local_v1','genes_size_local_v1','adult24_local_v1','mature37_v1'),T2=c(22,18,18,15,17),T3=c(16,16,16,7,16))
all<-list();count<-0L
for(i in seq_len(nrow(spec))) {
  dir<-file.path(study,'runs',spec$run[i]);csv<-read.csv(file.path(dir,'final_model_genes.csv'),stringsAsFactors=FALSE)
  for(trial in c('T2','T3')) {
    z<-readRDS(file.path(dir,paste0('final_model_',trial,'.rds')))
    if(!is.null(z$schema)){stopifnot(z$status=='complete');z<-z$value}
    co<-z$fit$nonzero
    co<-co[!startsWith(co$Gene,'COV_') & abs(co$Coefficient)>1e-12,,drop=FALSE]
    d<-csv[csv$Trial==trial & abs(csv$Coefficient)>1e-12,,drop=FALSE]
    stopifnot(nrow(co)==spec[[trial]][i],setequal(co$Gene,d$Gene),!anyDuplicated(co$Gene))
    stopifnot(max(abs(co$Coefficient-d$Coefficient[match(co$Gene,d$Gene)]))<1e-12)
    if(trial=='T3')stopifnot(!'ZP1' %in% co$Gene)
    count<-count+1L;all[[count]]<-co$Gene
  }
}
stopifnot(sum(lengths(all))==161,length(unique(unlist(all)))==56)
plot<-file.path(workspace,'manuscript_figures_FROM_REPAIRED_RUNS_2026-11-24/data/all_five_final_gene_panels.csv')
if(file.exists(plot)){
  p<-read.csv(plot,stringsAsFactors=FALSE)
  stopifnot(nrow(p)==161,length(unique(p$Gene))==56)
}
cat('PASS: ten final panels; 161 gene-model entries; 56 distinct genes; final coefficient CSV/object agreement; ZP1 exclusion.\n')
cat('No predictive models were refitted. This is not an end-to-end numerical rerun.\n')
