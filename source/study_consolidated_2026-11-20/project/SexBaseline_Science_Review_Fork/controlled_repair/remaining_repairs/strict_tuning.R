# Complete repeated-fold controller. Explicit frozen folds; training-only preprocessing.
strict_make_folds <- function(metadata,training,trial,repeats=50L,folds=5L) {
 conf<-stage2_config(trial)
 if(length(training)>=48||anyDuplicated(training)||'ANIMAL_031_TOKEN' %in% training)stop('Only bounded pilot fitting groups (<48 animals) are supported')
 m<-metadata[match(training,metadata$Sample),,drop=FALSE]
 if(anyNA(m$Sample)||!identical(m$Sample,training))stop('Unknown/out-of-order parent training IDs')
 y<-factor(m$Sex,levels=c('Female','Male'))
 if(anyNA(y)||min(table(y))<folds)stop('Each sex must support the stated stratified folds')
 sample_folds<-getFromNamespace('stratified.subsampling','mixOmics')
 set.seed(conf$seed);result<-list()
 # Predeclare two independent repeat streams before evaluating candidates. Same
 # frozen streams across grids; reproducible independently of scheduling/ties.
 for(component in 1:2)for(rep in seq_len(repeats)){
  native<-sample_folds(y,folds=folds)
  if(native$stop>0)stop('Stratification omitted a class')
  for(f in seq_len(folds)){
   va<-sort(as.integer(native$SAMPLE[[f]]))
   id<-sprintf('C%d_R%03d_F%02d',component,rep,f)
   result[[id]]<-list(id=id,trial=trial,component=component,repeat_id=rep,fold=f,
    training=training[-va],validation=training[va],parent_training=training,
    excluded=setdiff(metadata$Sample,training))
  }
 }
 result
}
strict_aggregate <- function(tasks,results,folds,candidates,distances,metadata,training,repeats) {
 records<-lapply(results,function(r)repair_read_checkpoint(r$path))
 values<-setNames(lapply(records,`[[`,'value'),vapply(results,`[[`,character(1),'id'))
 matrices<-setNames(lapply(distances,function(d)matrix(NA_real_,length(candidates),repeats,
  dimnames=list(as.character(candidates),paste0('nrep.',seq_len(repeats))))),distances)
 for(k in seq_along(candidates))for(rep in seq_len(repeats))for(distance in distances){
  selected<-tasks[vapply(tasks,function(t)t$candidate==candidates[k]&&t$repeat_id==rep,logical(1))]
  if(length(selected)!=length(unique(vapply(folds,`[[`,integer(1),'fold'))))stop('Missing candidate/repeat folds')
  ids<-unlist(lapply(selected,function(t)values[[t$id]]$validation_samples),use.names=FALSE)
  if(anyDuplicated(ids)||!setequal(ids,training))stop('Each animal must be predicted once per candidate/repeat')
  wrong<-c(Female=0,Male=0);totals<-c(Female=0,Male=0)
  for(t in selected){
   v<-values[[t$id]];f<-folds[[t$fold_id]]
   stopifnot(identical(v$training_samples,f$training),identical(v$validation_samples,f$validation),
    identical(v$truth,metadata$Sex[match(f$validation,metadata$Sample)]))
   e<-v$errors[[distance]]
   wrong<-wrong+e$errors[c('Female','Male')];totals<-totals+as.numeric(e$totals[c('Female','Male')])
  }
  if(any(totals==0))stop('Missing class denominator')
  matrices[[distance]][k,rep]<-mean(wrong/totals)
 }
 means<-lapply(matrices,function(m)apply(m,1,mean))
 # Original native tuner selects smallest sorted keepX on an exact mean-BER tie.
 choices<-vapply(means,function(v)candidates[which.min(v)],numeric(1))
 list(error_by_repeat=matrices,error_mean=means,choices=choices,
  warnings=unique(unlist(lapply(records,`[[`,'warnings'),use.names=FALSE)),
  chosen=unname(choices[1]),selection_distance=distances[1],
  aggregation='Pool all five held-out folds per repeat, compute class-balanced error, then average repeats')
}
strict_tune <- function(counts,metadata,training,trial,out_dir,cache_dir,
                        repeats=50L,grids=NULL,smoke=FALSE,
                        # COLAB PORT: defaults 2/4 unless SB_WORKERS_* env vars are set.
                        workers_preprocessing=as.integer(Sys.getenv('SB_WORKERS_PREPROCESSING','2')),
                        workers_candidates=as.integer(Sys.getenv('SB_WORKERS_CANDIDATES','4')),
                        heartbeat=5,prepare=repair_prepare_innermost,
                        preparation_context=NULL) {
 config<-stage2_config(trial)
 if(is.null(grids))grids<-config$grids
 if(!smoke&&(!identical(as.integer(repeats),50L)||!identical(grids,config$grids)||!identical(prepare,repair_prepare_innermost)))
  stop('Production retains original 50 repeats/grids and guarded preprocessing; overrides require smoke=TRUE')
 if(repeats<1||repeats!=as.integer(repeats))stop('Invalid repeat budget')
 grids<-lapply(grids,function(x){x<-sort(unique(as.integer(x)));if(length(x)<2||any(x<1))stop('At least two positive keepX choices required');x})
 plan<-strict_make_folds(metadata,training,trial,as.integer(repeats))
 dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
 manifest<-list(training=training,trial=trial,counts_hash=repair_hash(counts[,training,drop=FALSE]),
  metadata=metadata[match(training,metadata$Sample),c('Sample','Site','Sex'),drop=FALSE],config=config,
  grids=grids,repeats=as.integer(repeats),smoke=smoke,fold_plan=plan,preparation_context=preparation_context,
  package=as.character(packageVersion('mixOmics')),
  DESeq2=as.character(packageVersion('DESeq2')),
  code=lapply(list(strict_tune,strict_make_folds,strict_aggregate,prepare,repair_tuning_jobs,stage2_choose,
    stage4_fit_guarded,stage4_fit_rlog,stage4_apply_guarded,stage4_frozen_map,stage4_frozen_score,
    stage4_size_factors,repair_run_jobs,repair_job,repair_read_checkpoint,repair_hash,repair_atomic),function(f)deparse(body(f))))
 mf<-file.path(out_dir,'manifest.rds')
 if(file.exists(mf)&&!identical(readRDS(mf),manifest))stop('Strict-tuning inputs/code changed; use a new run directory')
 if(!file.exists(mf))repair_atomic(manifest,mf)
 final<-file.path(out_dir,'strict_tuning.rds');signature<-repair_hash(manifest)
 if(file.exists(final)){
  message('Reusing verified completed strict tuning: ',out_dir)
  return(repair_read_checkpoint(final,signature)$value)
 }
 repair_atomic(plan,file.path(out_dir,'fold_plan.rds'))
 stages<-list();chosen<-list();preprocessing_warnings<-list()
 for(component in 1:2){
  f<-plan[vapply(plan,function(x)x$component==component,logical(1))]
  message(trial,': strict component ',component,'; ',length(f),' frozen subfolds')
  prepared<-prepare(f,counts,metadata,file.path(cache_dir,'preprocessing'),
   file.path(out_dir,paste0('component_',component),'preprocessing'),workers=workers_preprocessing,heartbeat=heartbeat)
  paths<-setNames(vapply(prepared,`[[`,character(1),'path'),vapply(prepared,`[[`,character(1),'id'))
  # SPEED (no result change): read and hash-verify each fold checkpoint ONCE here,
  # instead of once per candidate task (formerly up to 18 serial reads per fold
  # in the parent while all workers sat idle). Signatures are identical.
  fold_signatures<-vapply(paths,function(p)repair_read_checkpoint(p)$signature,character(1))
  preprocessing_warnings[[component]]<-unique(unlist(lapply(prepared,function(r){
   z<-repair_read_checkpoint(r$path);w<-z$warnings;sig<-z$value$reference_signature
   if(!is.null(sig)){
    reference<-file.path(cache_dir,'preprocessing','references',paste0(sig,'.rds'))
    w<-c(w,repair_read_checkpoint(reference,sig)$warnings)
   }
   w
  }),use.names=FALSE))
  for(grid in names(grids)){
   candidates<-grids[[grid]];tasks<-list()
   for(fold in f)for(k in candidates){
    keep<-if(component==1)k else c(chosen[[grid]][1],k)
    id<-paste0(fold$id,'_K',paste(sprintf('%03d',keep),collapse='_'))
    tasks[[length(tasks)+1]]<-list(id=id,seed=as.integer(config$seed+component*100000L+fold$repeat_id*100L+fold$fold),
     fold_path=paths[[fold$id]],fold_signature=fold_signatures[[fold$id]],
     keepX=keep,distances=config$distances,repeat_id=fold$repeat_id,candidate=k,fold_id=fold$id)
   }
   results<-repair_tuning_jobs(tasks,metadata,file.path(cache_dir,'candidates'),
    file.path(out_dir,paste0('component_',component),grid),workers=workers_candidates,heartbeat=heartbeat)
   aggregate<-strict_aggregate(tasks,results,f,candidates,config$distances,metadata,training,as.integer(repeats))
   if(is.null(stages[[grid]]))stages[[grid]]<-list()
   stages[[grid]][[component]]<-aggregate;chosen[[grid]]<-c(chosen[[grid]],aggregate$chosen)
   repair_atomic(list(aggregate=aggregate,keepX=chosen[[grid]],tasks=tasks),
    file.path(out_dir,paste0(grid,'_component_',component,'.rds')))
  }
 }
 summaries<-list();grid_results<-list()
 for(grid in names(grids)){
  a<-stages[[grid]];best<-chosen[[grid]];err<-cbind(a[[1]]$error_mean[[1]],a[[2]]$error_mean[[1]])
  dimnames(err)<-list(as.character(grids[[grid]]),c('comp1','comp2'))
  repeat_errors<-cbind(a[[1]]$error_by_repeat[[1]][as.character(best[1]),],a[[2]]$error_by_repeat[[1]][as.character(best[2]),])
  advisory<-if(repeats>=3)getFromNamespace('t.test.process','mixOmics')(repeat_errors)else NULL
  ber<-err[as.character(best[2]),2]
  object<-list(choice.keepX=best,error.rate=err,
   error.rate.all=list(comp1=a[[1]]$error_by_repeat[[1]],comp2=a[[2]]$error_by_repeat[[1]]),
   choice.ncomp=list(ncomp=advisory,values=repeat_errors))
  grid_results[[grid]]<-list(training_samples=training,config=config,repeats=as.integer(repeats),
   object=object,keepX=best,BER=ber,component_results=a,
   warnings=unique(c(unlist(preprocessing_warnings,use.names=FALSE),a[[1]]$warnings,a[[2]]$warnings)))
  summaries[[grid]]<-data.frame(Grid=grid,MaxKeepX=max(grids[[grid]]),KeepComp1=best[1],KeepComp2=best[2],BER=ber)
 }
 summary<-do.call(rbind,summaries);decision<-stage2_choose(trial,summary,chosen)
 result<-list(training_samples=training,trial=trial,keepX=decision$keepX,chosen_grid=decision$grid,
  reason=decision$reason,summary=summary,grid_results=grid_results,repeats=as.integer(repeats),smoke=smoke,
  scope=if(smoke)'SMOKE_ONLY: not a scientific candidate panel'else'Training-only strict repeated tuning; original grids/selection rules; explicit frozen stratified folds',
  fold_plan_hash=repair_hash(plan),manifest_hash=signature)
 repair_atomic(list(schema=1L,status='complete',signature=signature,value=result,value_hash=repair_hash(result)),final)
 write.csv(summary,file.path(out_dir,'tuning_summary.csv'),row.names=FALSE)
 message('Completed strict tuning: ',out_dir)
 result
}
