# Stage 3: train-only discovery/selection/scaling inside regression CV.
# Shared original rlog/network remain conditional references, as in stages 1/2.
stage3_config <- function() list(alpha=.5,folds=5L,top_n=30L,
  fractions=10^seq(0,-4,length.out=100),probability_clip=1e-5,repeats=50L)

stage3_compact_context <- function(ctx) {
  # Existing objects also store large, unnecessary past fold results.
  # Removing them affects memory only, not any calculations used here.
  for(t in c('T2','T3'))ctx$original[[t]]<-ctx$original[[t]][c('expression_known','metadata_known','parameters')]
  ctx
}

stage3_design <- function(raw) {
  raw<-as.matrix(raw);storage.mode(raw)<-'numeric'
  if(any(!is.finite(raw)))stop('Non-finite expression: do not impute using validation samples')
  s<-apply(raw,2,sd);keep<-is.finite(s)&s>0
  raw<-raw[,keep,drop=FALSE]
  if(ncol(raw)<2)stop('Too few varying features')
  x<-scale(raw)
  list(x=x,features=colnames(x),center=attr(x,'scaled:center'),scale=attr(x,'scaled:scale'))
}
stage3_apply <- function(d,raw) {
  raw<-as.matrix(raw[,d$features,drop=FALSE])
  if(any(!is.finite(raw)))stop('Non-finite validation expression')
  sweep(sweep(raw,2,d$center,'-'),2,d$scale,'/')
}
stage3_path <- function(x,y,cfg=stage3_config(),lambda=NULL) {
  if(length(unique(y))!=2||anyNA(y)||any(!y %in% c(0,1)))stop('Invalid binomial training labels')
  maximum<-max(abs(drop(crossprod(x,y-mean(y)))))/length(y)/cfg$alpha
  maximum<-max(maximum,1e-8)
  if(is.null(lambda))lambda<-maximum*cfg$fractions
  fit<-glmnet::glmnet(x,y,family='binomial',alpha=cfg$alpha,
    lambda=lambda,standardize=FALSE,intercept=TRUE)
  if(length(fit$lambda)!=length(lambda)||!isTRUE(all.equal(unname(fit$lambda),unname(lambda))))
    stop('Incomplete or changed penalty path')
  list(fit=fit,lambda=fit$lambda,maximum=maximum)
}
stage3_predictions <- function(path,newx) {
  p<-as.matrix(predict(path$fit,newx=newx,s=path$lambda,type='response'))
  if(any(!is.finite(p))||any(p<0|p>1))stop('Invalid path predictions')
  p
}
stage3_deviance <- function(p,y,cfg=stage3_config()) {
  if(nrow(p)!=length(y)||anyNA(y)||any(!y %in% c(0,1)))stop('Invalid validation labels')
  p<-pmin(pmax(p,cfg$probability_clip),1-cfg$probability_clip)
  -2*(y*log(p)+(1-y)*log1p(-p))
}

stage3_select <- function(ctx,trial,train,root,tuning_dir,seed,repeats=50L) {
  # Retune discovery sizes on this smaller training subset as well. Reusing
  # outer-selected sizes or axes would leak the inner validation animal back in.
  tune<-stage2_tune(ctx,trial,train,root,tuning_dir,repeats=repeats)
  local<-ctx;local$keep[[trial]]<-tune$keepX
  o<-ctx$original[[trial]];meta<-o$metadata_known[match(train,o$metadata_known$Sample),,drop=FALSE]
  discovery<-controlled_discovery(local,trial,o$expression_known[train,,drop=FALSE],meta,seed)
  e<-ctx$env[[trial]];e$candidate_source_table<-discovery$source
  ranking<-e$compute_training_fold_gene_metrics(discovery$genes,
                o$expression_known[train,,drop=FALSE],discovery$metadata)
  if(nrow(ranking)<2)stop('Too few genes in inner training selection')
  genes<-head(ranking$Gene,e$preselect_n_genes)
  raw<-e$prepare_model_matrix(o$expression_known,discovery$metadata,genes,character(),list())
  if(trial=='T3'&&any(e$clean_gene_id(colnames(raw))=='ZP1'))stop('ZP1 exclusion failed')
  list(raw=raw,genes=genes,training_samples=train,keepX=tune$keepX,
    chosen_grid=tune$chosen_grid,tuning_summary=tune$summary,
    tuning_training_samples=tune$training_samples,repeats=tune$repeats,
    panel=discovery$panel,modules=discovery$modules,ranking=ranking,
    warnings=unique(unlist(lapply(tune$grid_results,`[[`,'warnings'))))
}

stage3_inner_fit <- function(ctx,trial,train,validation,root,tuning_dir,seed,
                            cfg=stage3_config(),selector=stage3_select) {
  stopifnot(!any(train %in% validation),!('ANIMAL_031_TOKEN' %in% c(train,validation)))
  selection<-selector(ctx,trial,train,root,tuning_dir,seed,repeats=cfg$repeats)
  stopifnot(identical(selection$training_samples,train))
  d<-stage3_design(selection$raw)
  o<-ctx$original[[trial]];meta<-o$metadata_known;rownames(meta)<-meta$Sample
  y<-as.numeric(meta[train,'Sex']=='Male')
  path<-stage3_path(d$x,y,cfg)
  p<-stage3_predictions(path,stage3_apply(d,o$expression_known[validation,,drop=FALSE]))
  truth<-as.numeric(meta[validation,'Sex']=='Male')
  loss<-stage3_deviance(p,truth,cfg)
  # Store the path coefficients, but not a redundant raw selection matrix.
  selection$raw<-NULL
  list(training_samples=train,validation_samples=validation,selection=selection,
    center=d$center,scale=d$scale,features=d$features,lambda=path$lambda,
    lambda_maximum=path$maximum,coefficients=as.matrix(coef(path$fit)),
    predictions=p,truth=truth,deviance=loss)
}

stage3_final <- function(d,train_sex,test_raw,index,cfg=stage3_config()) {
  path<-stage3_path(d$x,as.numeric(train_sex=='Male'),cfg)
  lambda<-path$lambda[index]
  p<-drop(predict(path$fit,newx=stage3_apply(d,test_raw),s=lambda,type='response'))
  co<-as.matrix(coef(path$fit,s=lambda))
  nonzero<-data.frame(Gene=rownames(co),Coefficient=co[,1],row.names=NULL)
  nonzero<-nonzero[nonzero$Gene!='(Intercept)'&nonzero$Coefficient!=0,,drop=FALSE]
  list(probability=p,nonzero=nonzero,index=index,fraction=cfg$fractions[index],lambda=lambda,
    preselected=d$features,center=d$center,scale=d$scale,fit=path$fit)
}

stage3_bridge <- function(ctx,trial,outer_train,test,outer_genes,ids,cfg=stage3_config()) {
  # Bridge control: same new relative penalty grid as stage 3, but keep the old
  # outer-selected genes and outer-trained scaling inside all validation folds.
  # This intentionally preserves the old selection boundary for comparison.
  o<-ctx$original[[trial]];meta<-o$metadata_known;rownames(meta)<-meta$Sample
  d<-stage3_design(o$expression_known[outer_train,outer_genes,drop=FALSE])
  y<-as.numeric(meta[outer_train,'Sex']=='Male')
  predictions<-matrix(NA_real_,length(outer_train),length(cfg$fractions))
  for(f in sort(unique(ids))) {
    tr<-which(ids!=f);va<-which(ids==f)
    path<-stage3_path(d$x[tr,,drop=FALSE],y[tr],cfg)
    predictions[va,]<-stage3_predictions(path,d$x[va,,drop=FALSE])
  }
  loss<-stage3_deviance(predictions,y,cfg);cvm<-colMeans(loss)
  index<-which.min(cvm) # Stronger penalty wins exact ties, matching lambda.min.
  final<-stage3_final(d,meta[outer_train,'Sex'],o$expression_known[test,,drop=FALSE],index,cfg)
  list(final=final,cvm=cvm,predictions=predictions,truth=y,inner_ids=ids)
}
