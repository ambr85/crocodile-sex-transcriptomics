# New integration only. Completed stage-5 pipeline and fitted results remain untouched.
strict_prediction_context <- function(ctx,trial,cache,network,training,counts,snapshot,pathway_config,work_dir,shared_cache) {
 local<-stage5_prediction_context(ctx,trial,cache,network,training)
 if(length(training)>=48)stop('Full-48 processing is forbidden in this pilot repair')
 id<-paste0('pathway_',repair_hash(cache$reference$genes))
 p<-repair_pathway_jobs(setNames(list(cache$reference$genes),id),snapshot,pathway_config,
  file.path(shared_cache,'pathways'),file.path(work_dir,'pathway'),workers=1L)
 value<-repair_read_checkpoint(p[[1]]$path)$value
 local$unwanted<-value$unwanted_genes
 local$pathway_reference<-list(database_id=value$database_id,training_genes_hash=value$training_genes_hash,checkpoint=p[[1]]$path)
 local$strict_counts<-counts;local$strict_work_dir<-work_dir;local$strict_shared_cache<-shared_cache
 local
}
strict_select <- function(ctx,trial,train,root,tuning_dir,seed,repeats=50L) {
 if(!identical(ctx$network_training_samples,train)||!identical(ctx$preprocessing_training_samples,train)||is.null(ctx$pathway_reference))
  stop('Matching training-only preprocessing, network and pathway references are required')
 if(repeats!=50L||length(train)>=48)stop('Production pilot selection requires the original budget and fewer than 48 training animals')
 o<-ctx$original[[trial]]
 tune<-strict_tune(ctx$strict_counts,o$metadata_known,train,trial,tuning_dir,
  file.path(ctx$strict_shared_cache,'strict_tuning'),repeats=50L)
 if(isTRUE(tune$smoke)||tune$repeats!=50L)stop('Smoke tuning cannot produce scientific candidate panels')
 local<-ctx;local$keep[[trial]]<-tune$keepX
 meta<-o$metadata_known[match(train,o$metadata_known$Sample),,drop=FALSE]
 discovery<-controlled_discovery(local,trial,o$expression_known[train,,drop=FALSE],meta,seed)
 e<-ctx$env[[trial]];e$candidate_source_table<-discovery$source
 ranking<-e$compute_training_fold_gene_metrics(discovery$genes,o$expression_known[train,,drop=FALSE],discovery$metadata)
 if(nrow(ranking)<2)stop('Too few eligible genes')
 genes<-head(ranking$Gene,e$preselect_n_genes)
 raw<-e$prepare_model_matrix(o$expression_known,discovery$metadata,genes,character(),list())
 if(trial=='T3'&&any(e$clean_gene_id(colnames(raw))=='ZP1'))stop('T3 exclusion failed')
 list(raw=raw,genes=genes,training_samples=train,keepX=tune$keepX,chosen_grid=tune$chosen_grid,
  tuning_summary=tune$summary,tuning_training_samples=tune$training_samples,repeats=tune$repeats,
  panel=discovery$panel,modules=discovery$modules,ranking=ranking,
  preprocessing_training_samples=ctx$preprocessing_training_samples,pathway_reference=ctx$pathway_reference,
  strict_fold_plan_hash=tune$fold_plan_hash,warnings=unique(unlist(lapply(tune$grid_results,`[[`,'warnings'))))
}
strict_inner_fit <- function(ctx,trial,cache,network,train,validation,counts,snapshot,pathway_config,root,work_dir,shared_cache,seed,cfg=stage3_config()) {
 local<-strict_prediction_context(ctx,trial,cache,network,train,counts,snapshot,pathway_config,work_dir,shared_cache)
 stage3_inner_fit(local,trial,train,validation,root,file.path(work_dir,'tuning'),seed,cfg,selector=strict_select)
}
