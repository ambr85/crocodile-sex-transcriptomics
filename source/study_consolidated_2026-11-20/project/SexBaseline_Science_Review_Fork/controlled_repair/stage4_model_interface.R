# Model wiring only; no model run is performed by sourcing this file.
# Fresh value-aware tuning signatures prevent reusing old-matrix CV caches.
stage4_tune <- function(ctx,trial,train,root,checkpoint_dir,tune_function=NULL,repeats=50L) {
  if(ctx$preprocessing_role!='prediction_train_only'||
     !identical(ctx$preprocessing_training_samples,train))stop('A matching prediction reference is required')
  input<-stage2_training_input(ctx,trial,train)
  descriptor<-list(X=input$X,Y=input$Y,training_samples=train,config=stage2_config(trial),
    repeats=as.integer(repeats),mixOmics=as.character(packageVersion('mixOmics')),
    tuning_body=deparse(body(stage2_tune)),choice_body=deparse(body(stage2_choose)))
  tmp<-tempfile('stage4_tuning_signature_',tmpdir=tempdir()) # COLAB PORT: was macOS-only '/private/tmp'
  saveRDS(descriptor,tmp,compress=FALSE);hash<-unname(tools::md5sum(tmp));unlink(tmp)
  signature<-list(hash=hash,training_samples=train,dimensions=dim(input$X),
                  role=ctx$preprocessing_role,repeats=as.integer(repeats))
  marker<-file.path(checkpoint_dir,'input_signature.rds')
  if(file.exists(marker)){
    if(!identical(readRDS(marker),signature))stop('Tuning cache belongs to different values/settings: use a new directory')
  }else{
    if(dir.exists(checkpoint_dir)&&length(list.files(checkpoint_dir,all.files=FALSE)))
      stop('Existing unverified tuning cache: use a fresh stage-4 directory')
    dir.create(checkpoint_dir,recursive=TRUE,showWarnings=FALSE)
    saveRDS(signature,marker)
  }
  stage2_tune(ctx,trial,train,root,checkpoint_dir,tune_function=tune_function,repeats=repeats)
}

stage4_select <- function(ctx,trial,train,root,tuning_dir,seed,repeats=50L) {
  tune<-stage4_tune(ctx,trial,train,root,tuning_dir,repeats=repeats)
  local<-ctx;local$keep[[trial]]<-tune$keepX
  o<-ctx$original[[trial]];meta<-o$metadata_known[match(train,o$metadata_known$Sample),,drop=FALSE]
  discovery<-controlled_discovery(local,trial,o$expression_known[train,,drop=FALSE],meta,seed)
  e<-ctx$env[[trial]];e$candidate_source_table<-discovery$source
  ranking<-e$compute_training_fold_gene_metrics(discovery$genes,
      o$expression_known[train,,drop=FALSE],discovery$metadata)
  if(nrow(ranking)<2)stop('Too few eligible genes')
  genes<-head(ranking$Gene,e$preselect_n_genes)
  raw<-e$prepare_model_matrix(o$expression_known,discovery$metadata,genes,character(),list())
  if(trial=='T3'&&any(e$clean_gene_id(colnames(raw))=='ZP1'))stop('ZP1 exclusion failed')
  list(raw=raw,genes=genes,training_samples=train,keepX=tune$keepX,
    chosen_grid=tune$chosen_grid,tuning_summary=tune$summary,
    tuning_training_samples=tune$training_samples,repeats=tune$repeats,
    panel=discovery$panel,modules=discovery$modules,ranking=ranking,
    preprocessing_training_samples=ctx$preprocessing_training_samples,
    warnings=unique(unlist(lapply(tune$grid_results,`[[`,'warnings'))))
}

stage4_inner_fit <- function(ctx,trial,cache,train,validation,root,tuning_dir,seed,
                            cfg=stage3_config()) {
  local<-stage4_prediction_context(ctx,trial,cache,train)
  stage3_inner_fit(local,trial,train,validation,root,tuning_dir,seed,cfg,selector=stage4_select)
}
