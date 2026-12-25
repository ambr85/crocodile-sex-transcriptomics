# Full-cohort leave-one-animal-out orchestration; never pools test animals into training.
full48_make_cases <- function(metadata,fold_makers,cfg=stage3_config()) {
 stopifnot(nrow(metadata)==48L,!anyDuplicated(metadata$Sample),all(metadata$Sex %in% c('Female','Male')))
 cases<-list()
 # SHARED FOLDS (decided 2026-11-07): T2 and T3 use the SAME splits for each
 # held-out animal (T2's original seeds and fold maker), so a T2-vs-T3 difference
 # reflects ZP1 removal rather than different random splits. Identical training
 # sets also let both trials share cached label-free references and networks.
 # (Formerly T3 used 20260727+j and its own fold maker.)
 for(j in seq_len(nrow(metadata)))for(trial in c('T2','T3')){
  test<-metadata$Sample[j];train<-metadata$Sample[-j]
  seed<-20260722L+j
  ids<-fold_makers[['T2']](metadata$Sex[-j],cfg$folds,seed+1000L)
  stopifnot(length(ids)==47L,setequal(unique(ids),1:5))
  if(trial=='T3')stopifnot(identical(ids,cases[[paste('T2',test,sep='_')]]$inner_ids))
  key<-paste(trial,test,sep='_')
  cases[[key]]<-list(key=key,trial=trial,test=test,training=train,inner_ids=ids,
   outer_index=j,outer_seed=seed,inner_seeds=260724L+j+(1:5)*10000L)
 }
 cases
}
full48_assemble <- function(case,metadata,inner_callback,outer_callback,cfg=stage3_config()) {
 predictions<-matrix(NA_real_,47,length(cfg$fractions),dimnames=list(case$training,NULL));inner<-list()
 for(f in 1:5){
  tr<-case$training[case$inner_ids!=f];va<-case$training[case$inner_ids==f]
  stopifnot(!case$test %in% c(tr,va),!any(tr %in% va),setequal(c(tr,va),case$training))
  z<-inner_callback(case,f,tr,va)
  stopifnot(identical(z$training_samples,tr),identical(z$validation_samples,va),
   nrow(z$predictions)==length(va),ncol(z$predictions)==length(cfg$fractions))
  predictions[va,]<-z$predictions;inner[[f]]<-z
 }
 stopifnot(!anyNA(predictions))
 truth<-as.numeric(metadata$Sex[match(case$training,metadata$Sample)]=='Male')
 loss<-colMeans(stage3_deviance(predictions,truth,cfg));index<-which.min(loss)
 final<-outer_callback(case,index)
 stopifnot(identical(final$training_samples,case$training),identical(final$test,case$test),
  final$fit$index==index,all(is.finite(final$fit$probability)))
 list(trial=case$trial,test=case$test,training_samples=case$training,inner_ids=case$inner_ids,
  inner_predictions=predictions,inner_truth=truth,cvm=loss,index=index,final=final,
  scope='48-animal internal LOOCV; training-only preprocessing/network/pathways/strict tuning; not external validation')
}
full48_compact_group <- function(cache_dir,tuning_dir,parent_training,group_result_path,archive_dir) {
 # Release only newly generated, recomputable dense caches after BOTH summaries commit.
 repair_read_checkpoint(group_result_path)
 # Native (per-group mixOmics) tuning creates no dense strict caches: nothing to release.
 if(!file.exists(file.path(tuning_dir,'strict_tuning.rds')))return(invisible(NULL))
 tuned<-repair_read_checkpoint(file.path(tuning_dir,'strict_tuning.rds'))$value
 stopifnot(!isTRUE(tuned$smoke),tuned$repeats==50L,identical(tuned$training_samples,parent_training))
 target<-file.path(cache_dir,'strict_tuning','preprocessing')
 if(!dir.exists(target))return(invisible(NULL))
 dir.create(archive_dir,recursive=TRUE,showWarnings=FALSE)
 files<-list.files(target,pattern='[.]rds$',recursive=TRUE,full.names=TRUE)
 audit<-lapply(files,function(f){
  z<-repair_read_checkpoint(f);v<-z$value
  tr<-if(!is.null(v$training_samples))v$training_samples else character()
  if(!all(tr %in% parent_training)||length(tr)>=48)stop('Invalid cached training boundary during archive')
  if(!is.null(v$training_convergence)&&!all(v$training_convergence))stop('Unconverged reference during archive')
  data.frame(Path=f,Bytes=file.info(f)$size,MD5=unname(tools::md5sum(f)),Signature=z$signature,
   ValueHash=z$value_hash,TrainingAnimals=length(tr),TrainingIDs=paste(tr,collapse=';'),
   Converged=if(is.null(v$training_convergence))NA else all(v$training_convergence))
 })
 if(length(audit)){
  con<-gzfile(file.path(archive_dir,'dense_cache_inventory.csv.gz'),'wt')
  tryCatch(write.csv(do.call(rbind,audit),con,row.names=FALSE),finally=close(con))
 }
 # Restrict deletion to this group's known cache subtree, never sources or prior runs.
 cache_normal<-normalizePath(cache_dir);target_normal<-normalizePath(target)
 if(!startsWith(target_normal,paste0(cache_normal,.Platform$file.sep))||basename(target_normal)!='preprocessing')stop('Cache cleanup boundary mismatch')
 writeLines(c('Validated tuning and fitted group result committed before cache release.',
  'Per-candidate predictions/loadings, fold plans, tuning summaries and model results remain.',
  paste('Released dense cache:',target_normal)),file.path(archive_dir,'RETENTION.txt'))
 unlink(target_normal,recursive=TRUE)
 if(dir.exists(target_normal))stop('Dense cache cleanup failed')
 invisible(NULL)
}
