# Fine-grained native sPLS-DA fits on explicit, checkpointed subfold matrices.
# Fold generation, component-wise search/choice rules and final aggregation remain separate.
repair_tuning_jobs <- function(tasks,metadata,cache_dir,status_dir,workers=4L,heartbeat=5) {
 stopifnot(requireNamespace('mixOmics',quietly=TRUE),!anyDuplicated(metadata$Sample))
 # SPEED (no result change): verify each fold checkpoint once and keep only the
 # small fields the checks need, rather than re-reading ~7 MB per candidate task.
 fold_info<-new.env(parent=emptyenv())
 lookup<-function(path,signature){
  key<-paste(path,signature)
  if(!exists(key,envir=fold_info,inherits=FALSE)){
   f<-repair_read_checkpoint(path,signature);v<-f$value
   assign(key,list(signature=f$signature,value_hash=f$value_hash,value=list(
    training=if(is.null(v$training))NULL else matrix(0,0,ncol(v$training),dimnames=list(NULL,colnames(v$training))),
    validation=if(is.null(v$validation))NULL else TRUE,
    training_samples=v$training_samples,validation_samples=v$validation_samples,trial=v$trial)),envir=fold_info)
  }
  get(key,envir=fold_info,inherits=FALSE)
 }
 jobs<-lapply(tasks,function(t){
  f<-lookup(t$fold_path,t$fold_signature)
  x<-f$value
  if(is.null(x$training)||is.null(x$validation)||any(x$training_samples %in% x$validation_samples))stop('Invalid preprocessed fold')
  if(length(t$keepX)<1||length(t$keepX)>2||any(t$keepX<1|t$keepX!=as.integer(t$keepX)|t$keepX>ncol(x$training)))stop('Invalid fixed keepX candidate')
  if(!length(t$distances)||any(!t$distances %in% c('max.dist','centroids.dist','mahalanobis.dist')))stop('Invalid prediction distance')
  ytr<-metadata$Sex[match(x$training_samples,metadata$Sample)];yva<-metadata$Sex[match(x$validation_samples,metadata$Sample)]
  if(anyNA(c(ytr,yva))||!setequal(unique(ytr),c('Female','Male'))||!setequal(unique(yva),c('Female','Male')))stop('Both sexes required in fitting and checking fold')
  if(x$trial=='T3'&&'ZP1' %in% colnames(x$training))stop('T3 feature exclusion failed')
  list(id=t$id,seed=t$seed,payload=list(fold_path=t$fold_path,fold_signature=f$signature,
   fold_value_hash=f$value_hash,keepX=as.integer(t$keepX),distances=t$distances,training_labels=ytr,validation_labels=yva))
 })
 handler<-function(job,progress){
  p<-job$payload;fold<-repair_read_checkpoint(p$fold_path,p$fold_signature)
  stopifnot(identical(fold$value_hash,p$fold_value_hash))
  x<-fold$value;y<-factor(p$training_labels,levels=c('Female','Male'))
  progress('fitting sPLS-DA candidate',0L,2L)
  fit<-mixOmics::splsda(x$training,y,ncomp=length(p$keepX),keepX=p$keepX,scale=TRUE)
  progress('predicting checking animals',1L,2L)
  pred<-predict(fit,newdata=x$validation,dist=p$distances)
  classes<-lapply(p$distances,function(distance){
   v<-pred$class[[distance]];if(is.null(dim(v)))v<-matrix(v,ncol=1)
   as.character(v[,length(p$keepX)])
  });names(classes)<-p$distances
  errors<-lapply(classes,function(v){
   if(length(v)!=length(p$validation_labels)||anyNA(v)||any(!v %in% c('Female','Male')))stop('Invalid class predictions')
   totals<-table(factor(p$validation_labels,levels=c('Female','Male')))
   wrong<-v!=p$validation_labels
   count<-vapply(c('Female','Male'),function(sex)sum(wrong[p$validation_labels==sex]),integer(1))
   list(errors=count,totals=totals,fold_BER=mean(count/as.numeric(totals)))
  })
  selected<-apply(abs(fit$loadings$X),1,max)>0
  progress('candidate checkpoint ready',2L,2L)
  list(training_samples=x$training_samples,validation_samples=x$validation_samples,
   keepX=p$keepX,predicted_classes=classes,truth=p$validation_labels,errors=errors,
   selected_loadings=fit$loadings$X[selected,,drop=FALSE],
   scope='Individual candidate/fold results; repeated aggregation and original choice rules are handled by strict_tuning.R')
 }
 repair_run_jobs(jobs,handler,cache_dir,status_dir,
  list(phase_label='innermost candidate tests',mixOmics=as.character(packageVersion('mixOmics')),
   scaling='Training-standardized X; native scale=TRUE retains original Y-indicator scaling'),workers,'light',heartbeat)
}
