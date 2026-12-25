# Separate cohort-description references from prediction-training references.
stage4_training_scores <- function(x,assignments) {
  finite<-apply(x,2,function(v)all(is.finite(v)))
  variability<-apply(x,2,stats::mad)
  eligible<-finite & is.finite(variability) & variability>0
  x<-x[,eligible,drop=FALSE]
  qc<-WGCNA::goodSamplesGenes(x,verbose=0)
  if(any(!qc$goodSamples))stop('Module-score QC would remove training animals; review required')
  additionally_removed<-colnames(x)[!qc$goodGenes]
  x<-x[,qc$goodGenes,drop=FALSE]
  scores<-stage4_module_scores(x,assignments)
  list(scores=scores,genes=colnames(x),removed=names(eligible)[!eligible],
       additionally_removed=additionally_removed)
}

stage4_build_reference <- function(ctx,raw,metadata,training,role,preflight=NULL) {
  stopifnot(role %in% c('prediction_train_only','discovery_only'),
    !anyDuplicated(training),!('ANIMAL_031_TOKEN' %in% training))
  if(role=='prediction_train_only'&&length(training)>=nrow(metadata))
    stop('Prediction reference must leave out checking animals')
  start<-proc.time()[['elapsed']];warnings<-character();reused<-FALSE
  result<-withCallingHandlers({
    if(!is.null(preflight)&&file.exists(preflight)){
      p<-readRDS(preflight)
      if(identical(p$train,training)&&identical(p$files,tools::md5sum(names(p$files)))&&
         identical(p$guarded_code,tools::md5sum(names(p$guarded_code)))){
        reference<-p$reference;x<-p$x;reused<-TRUE
      }
    }
    if(!reused){
      reference<-stage4_fit_guarded(raw[,training,drop=FALSE],metadata[training,,drop=FALSE])
      x<-stage4_apply_guarded(reference,raw)
    }
    audit<-attr(x,'projection_audit')
    stopifnot(identical(reference$training_samples,training),all(reference$training_convergence))
    # Preserve the existing feature schema for shared genes; append new names.
    old_order<-colnames(ctx$original$T2$expression_known)
    order<-c(intersect(old_order,colnames(x)),sort(setdiff(colnames(x),old_order)))
    x<-x[,order,drop=FALSE]
    scores<-stage4_training_scores(x[training,,drop=FALSE],ctx$assignments)
    old_scores<-stage4_training_scores(ctx$original$T2$expression_known[training,,drop=FALSE],ctx$assignments)
    stopifnot(identical(rownames(scores$scores),training))
    sf<-stage4_size_factors(reference,raw[,training,drop=FALSE])
    frozen<-x[training,reference$genes,drop=FALSE]
    old_diff<-abs(reference$guarded_training-reference$native_training)
    frozen_diff<-abs(frozen-reference$guarded_training)
    summary<-data.frame(Role=role,TrainingAnimals=length(training),Genes=length(reference$genes),
      SharedOriginalGenes=length(intersect(reference$genes,old_order)),
      TrainingConverged=all(reference$training_convergence),
      IRLSLimitRescued=sum(reference$training_IRLS_iterations>=1000),
      SizeFactorRecoveryError=max(abs(log(sf/reference$training_size_factors))),
      MaximumProjectionScore=max(audit$MaxInteriorScore),
      NativeVsGuardedMedian=median(old_diff),NativeVsGuardedMax=max(old_diff),
      FrozenVsGuardedMedian=median(frozen_diff),FrozenVsGuardedMax=max(frozen_diff),
      ReusedPreflight=reused,ElapsedSeconds=proc.time()[['elapsed']]-start)
    list(reference=reference,expression=x,training_samples=training,role=role,
      module_scores=scores$scores,module_genes=scores$genes,
      legacy_training_module_scores=old_scores$scores,projection_audit=audit,summary=summary)
  },warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')})
  result$warnings<-unique(warnings);result
}

stage4_prediction_context <- function(ctx,trial,cache,training_samples) {
  if(cache$role!='prediction_train_only')stop('A cohort-discovery reference cannot be used for prediction validation')
  if(!identical(cache$training_samples,training_samples))stop('Reference training IDs do not match the fitting group')
  local<-ctx
  local$original[[trial]]$expression_known<-cache$expression
  local$eigengenes<-cache$module_scores
  local$preprocessing_training_samples<-cache$training_samples
  local$preprocessing_role<-cache$role
  local
}
