# Checkpointed strict-subfold preprocessing; NO split-generation or tuning-score aggregation.
repair_compact_reference <- function(m) {
 fields<-c('genes','reference_genes','log_geomeans','log_size_anchor','intercept','betaPriorVar','dispFit',
 'training_samples','training_size_factors','design','min_count','min_samples','DESeq2_version',
 'training_convergence','training_IRLS_iterations','solver',
 'dropped_nonconverged','genes_before_convergence_filter') # DROP-AND-LOG: keep the audit trail
 m[intersect(fields,names(m))]
}
repair_fold_data_hash <- function(counts,metadata,training) {
 repair_hash(list(counts=counts[,training,drop=FALSE],
  metadata=metadata[match(training,metadata$Sample),c('Sample','Site'),drop=FALSE]))
}
repair_validate_folds <- function(folds,counts,metadata) {
 if(!length(folds)||is.null(rownames(counts))||is.null(colnames(counts))||anyDuplicated(metadata$Sample))stop('Invalid fold input')
 ids<-vapply(folds,function(f)f$id,character(1))
 if(anyDuplicated(ids)||any(!grepl('^[A-Za-z0-9_-]+$',ids)))stop('Unique simple fold IDs required')
 for(f in folds){
  tr<-f$training;va<-f$validation;parent<-f$parent_training
  if(!length(tr)||!length(va)||anyDuplicated(c(tr,va))||anyDuplicated(parent)||!setequal(c(tr,va),parent)||
   !all(parent %in% colnames(counts))||!all(parent %in% metadata$Sample)||
   any(c(tr,va) %in% c('ANIMAL_031_TOKEN',f$excluded))||!f$trial %in% c('T2','T3'))stop('Invalid or leaking fold: ',f$id)
  if(any(!metadata$Sex[match(parent,metadata$Sample)] %in% c('Female','Male')))stop('Known-sex training animals required')
 }
 invisible(TRUE)
}
repair_prepare_innermost <- function(folds,counts,metadata,cache_dir,status_dir,workers=2L,heartbeat=5,
 fit=stage4_fit_guarded,apply_reference=stage4_apply_guarded,fit_context=NULL) {
 repair_validate_folds(folds,counts,metadata)
 refs<-list();ref_for_fold<-character()
 for(f in folds){
  h<-repair_fold_data_hash(counts,metadata,f$training);id<-paste0('reference_',h)
  ref_for_fold[f$id]<-id
  refs[[id]]<-list(id=id,seed=1L,payload=list(training=f$training,data_hash=h))
 }
 context<-list(phase_label='innermost expression references',method='guarded training-only rlog',DESeq2=as.character(packageVersion('DESeq2')),
  fit_context=fit_context,methods=lapply(list(fit,stage4_fit_rlog,stage4_frozen_map,stage4_frozen_score,
   stage4_size_factors,repair_compact_reference,repair_fold_data_hash),function(f)deparse(body(f))))
 handler<-function(job,progress){
  tr<-job$payload$training
  stopifnot(identical(job$payload$data_hash,repair_fold_data_hash(counts,metadata,tr)))
  progress('fitting expression reference',0L,1L)
  m<-fit(counts[,tr,drop=FALSE],metadata[match(tr,metadata$Sample),,drop=FALSE])
  stopifnot(identical(m$training_samples,tr),all(m$training_convergence))
  progress('compacting converged reference',1L,1L);repair_compact_reference(m)
 }
 r<-repair_run_jobs(unname(refs),handler,file.path(cache_dir,'references'),file.path(status_dir,'references'),
  context,workers,'preprocessing',heartbeat)
 byid<-setNames(r,vapply(r,`[[`,character(1),'id'))
 jobs<-lapply(folds,function(f){
  ref<-byid[[ref_for_fold[[f$id]]]];signature<-repair_read_checkpoint(ref$path)$signature
  list(id=f$id,seed=1L,payload=list(fold=f,reference_path=ref$path,reference_signature=signature,
    checking_counts_hash=repair_hash(counts[,f$validation,drop=FALSE])))
 })
 handler<-function(job,progress){
  f<-job$payload$fold
  stopifnot(identical(job$payload$checking_counts_hash,repair_hash(counts[,f$validation,drop=FALSE])))
  m<-repair_read_checkpoint(job$payload$reference_path,job$payload$reference_signature)$value
  stopifnot(identical(m$training_samples,f$training))
  progress('applying frozen reference to training animals',0L,2L)
  tr<-apply_reference(m,counts[,f$training,drop=FALSE])
  progress('applying frozen reference to checking animals',1L,2L)
  va<-apply_reference(m,counts[,f$validation,drop=FALSE])
  if(f$trial=='T3'){tr<-tr[,colnames(tr)!='ZP1',drop=FALSE];va<-va[,colnames(va)!='ZP1',drop=FALSE]}
  sd<-apply(tr,2,stats::sd);keep<-is.finite(sd)&sd>0
  tr<-tr[,keep,drop=FALSE];va<-va[,colnames(tr),drop=FALSE]
  scaled<-scale(tr);center<-attr(scaled,'scaled:center');spread<-attr(scaled,'scaled:scale')
  checking<-sweep(sweep(va,2,center,'-'),2,spread,'/')
  if(ncol(tr)<2||any(!is.finite(scaled))||any(!is.finite(checking)))stop('Invalid training-only scaled matrices')
  progress('fold preprocessing complete',2L,2L)
  list(training_samples=f$training,validation_samples=f$validation,trial=f$trial,
   training=scaled,validation=checking,center=center,scale=spread,reference_signature=job$payload$reference_signature,
   scope='Preprocessing inputs only; do not score or aggregate as completed strict tuning')
 }
 repair_run_jobs(jobs,handler,file.path(cache_dir,'folds'),file.path(status_dir,'folds'),
  list(phase_label='innermost frozen transforms and scaling',method='training-only scaling',reference_context=context,
   apply_code=deparse(body(apply_reference)),frozen_map=deparse(body(stage4_frozen_map)),
   note='Native scale=TRUE preserves response-indicator scaling; X already has training-only unit scale'),workers,'preprocessing',heartbeat)
}
