#!/usr/bin/env Rscript
args<-commandArgs(trailingOnly=TRUE)
script<-sub('^--file=','',commandArgs()[startsWith(commandArgs(),'--file=')][1]);home<-dirname(normalizePath(script));here<-dirname(home);repair<-file.path(here,'remaining_repairs');root<-normalizePath(file.path(here,'..','..'))
arg<-function(k,d){a<-args[startsWith(args,paste0('--',k,'='))];if(length(a))sub(paste0('^--',k,'='),'',tail(a,1))else d}
run<-arg('run','full48_validation_2026-11-07');if(!grepl('^[A-Za-z0-9_-]+$',run))stop('Simple run name required')
# COLAB PORT: --out=/abs/path writes the run outside the source tree (e.g. fast
# local disk {{PATH_001}}<run>); default keeps the original location.
out<-arg('out',file.path(here,run));if(!startsWith(out,'/'))stop('--out must be an absolute path')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
# COLAB PORT: --shard=k/n runs only animals whose position j satisfies (j-1) %% n == k-1.
# T2 and T3 cases for one animal stay in the same shard so they share the cached
# parent reference/network. The manifest still lists ALL 96 cases, so every shard
# has an identical manifest hash and its case checkpoints merge into one run.
shard<-arg('shard','1/1');sp<-as.integer(strsplit(shard,'/',fixed=TRUE)[[1]])
if(length(sp)!=2||anyNA(sp)||sp[2]<1||sp[1]<1||sp[1]>sp[2])stop('--shard must look like k/n')
core<-c('controlled_engine.R','stage2_tuning.R','stage3_inner.R','stage4_preprocessing.R','stage4_guarded_rlog.R','stage4_reference_cache.R','stage4_model_interface.R','stage5_network.R')
# 2026-11-07: --tuning=native (default; per-group mixOmics tuner, ~tens of CPU-hours)
# or --tuning=strict (per-subfold re-normalization, ~1,000-2,000 CPU-hours).
tuning<-arg('tuning','native');if(!tuning %in% c('native','strict'))stop('--tuning must be native or strict')
new<-c('checkpoint_jobs.R','pathway_jobs.R','innermost_jobs.R','tuning_jobs.R','strict_tuning.R','strict_model_interface.R')
for(f in core)source(file.path(here,f));for(f in new)source(file.path(repair,f));source(file.path(home,'engine.R'))
source(file.path(home,'diagnostics.R')) # 2026-11-07: audit-only diagnostics, never used by models
source(file.path(home,'native_select.R'))
selector<-if(tuning=='native')native_select else strict_select
for(p in c('DESeq2','WGCNA','mixOmics','glmnet','filelock','jsonlite','dplyr','pROC'))stopifnot(requireNamespace(p,quietly=TRUE))
lock<-filelock::lock(file.path(out,'run.lock'),timeout=0);if(is.null(lock))stop('This full run is already active')
guard<-new.env();guard$lock<-lock;reg.finalizer(guard,function(e)try(filelock::unlock(e$lock),silent=TRUE),onexit=TRUE)
ctx<-stage3_compact_context(controlled_load(root));cfg<-stage3_config()
old<-ctx$original$T2$metadata_known;known<-old$Sample
metadata<-read.csv(file.path(root,'Ind_traits.csv'),stringsAsFactors=FALSE);metadata<-metadata[match(known,metadata$Sample),,drop=FALSE]
stopifnot(length(known)==48,identical(metadata$Sample,known),sum(metadata$Sex=='Female')==22,sum(metadata$Sex=='Male')==26)
for(k in c('Site','Sex','Maturity','TL','Weight'))stopifnot(identical(as.character(metadata[[k]]),as.character(old[[k]])))
# Use one canonical metadata representation for all parent/subfold boundaries.
for(t in c('T2','T3'))ctx$original[[t]]$metadata_known<-metadata
raw<-stage4_read_counts(root,known)
cases<-full48_make_cases(metadata,lapply(ctx$env,function(e)e$make_stratified_fold_id),cfg)
snapshot_path<-file.path(repair,'pathway_repair/historical_snapshot.rds');config_path<-file.path(repair,'pathway_repair/config.rds')
snapshot<-readRDS(snapshot_path);pathway_config<-readRDS(config_path);repair_validate_pathways(snapshot)
network_source<-file.path(root,'SexBaseline_Paper1_DESeq2_T2/T2_04_WGCNA_sex_axis_modules_ALLGENES.R')
settings<-stage5_settings(network_source);choose_power<-load_original_functions(network_source,list())$choose_soft_power
code<-c(file.path(here,core),file.path(repair,new),file.path(home,c('engine.R','run_full48.R','diagnostics.R','native_select.R')))
inputs<-c(ctx$files,raw$files,file.path(root,'Ind_traits.csv'),snapshot_path,config_path,network_source)
manifest<-list(inputs=tools::md5sum(inputs),code=tools::md5sum(code),cases=cases,config=cfg,settings=settings,
 packages=sapply(c('DESeq2','WGCNA','mixOmics','glmnet'),function(p)as.character(packageVersion(p))),
 R=R.version.string,BLAS=extSoftVersion()['BLAS'],threads=Sys.getenv(c('VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS')),
 tuning=tuning,
 scope=paste0('Full 48-animal LOOCV, both T2/T3, original 50-repeat grids, ',tuning,' keepX tuning; no pooled all-48 final/deployment fit'),
 retention='Per-group dense strict-tuning caches released only after verified tuning + model commits; audit hashes and candidate predictions retained')
mf<-file.path(out,'manifest.rds');if(file.exists(mf)&&!identical(readRDS(mf),manifest))stop('Inputs/code/environment changed: use a new run directory')
if(!file.exists(mf))repair_atomic(manifest,mf)
manifest_hash<-repair_hash(manifest)
write.csv(do.call(rbind,lapply(cases,function(c)data.frame(Case=c$key,Trial=c$trial,Test=c$test,Training=47))),file.path(out,'case_plan.csv'),row.names=FALSE)
selected_cases<-Filter(function(c)(c$outer_index-1L)%%sp[2]==sp[1]-1L,cases)
message('Shard ',shard,': ',length(selected_cases),' of ',length(cases),' outer cases (',
 paste(unique(vapply(selected_cases,`[[`,character(1),'test')),collapse=','),')')
if('--preflight-only' %in% args){
 cat('PREFLIGHT PASS: 48 animals, 96 outer cases, 480 inner regression fits, 576 strict tuning groups; up to 288000 subfold references before reuse.\n');quit(status=0)
}
started<-Sys.time();current_case<-NULL;current_group<-NULL;finished<-FALSE
status<-function(phase,error=NULL){
 done<-list.files(file.path(out,'cases'),pattern='[.]rds$',full.names=TRUE)
 repair_atomic(list(phase=phase,updated=repair_clock(),timezone='Asia/Tokyo',pid=Sys.getpid(),
  animals=48,outer_cases_total=96,outer_cases_completed=length(done),
  current_case=current_case,current_group=current_group,elapsed_seconds=as.numeric(difftime(Sys.time(),started,units='secs')),
  repeats=50,shard=shard,shard_cases=length(selected_cases),
  preprocessing_workers=Sys.getenv('SB_WORKERS_PREPROCESSING','2'),candidate_workers=Sys.getenv('SB_WORKERS_CANDIDATES','4'),error=error,
  detailed_progress='Nested status.json files and run.log update every five seconds during active jobs'),file.path(out,'status.json'),json=TRUE)
}
free_bytes<-function(){z<-system2('df',c('-Pk',shQuote(out)),stdout=TRUE);v<-strsplit(trimws(tail(z,1)),'[[:space:]]+')[[1]];as.numeric(v[4])*1024}
check_space<-function(){if(!is.finite(free_bytes())||free_bytes()<20*1024^3)stop('Less than 20 GiB free; stopped safely with checkpoints retained')}
# Execute a complete fitting group in a fresh child. Controllers remain serial;
# only its strict preprocessing/candidate queues perform active parallel work.
checkpoint_group<-function(id,spec,fun){
 path<-file.path(out,'groups',id,'result.rds');sig<-repair_hash(list(run=manifest_hash,spec=spec))
 groupcache<-file.path(out,'groups',id,'cache');tuningdir<-file.path(out,'groups',id,'tuning')
 if(file.exists(path)){
  z<-repair_read_checkpoint(path,sig)$value
  full48_compact_group(groupcache,tuningdir,spec$training,path,file.path(out,'groups',id,'archive'))
  return(z)
 }
 check_space();message(repair_clock(),' START GROUP ',id);current_group<<-id;status('running')
 proc<-parallel::mcparallel({
  value<-fun()
  repair_atomic(list(schema=1L,status='complete',signature=sig,value=value,value_hash=repair_hash(value)),path)
  full48_compact_group(groupcache,tuningdir,spec$training,path,file.path(out,'groups',id,'archive'))
  list(ok=TRUE,path=path)
 },silent=FALSE,mc.set.seed=FALSE)
 repeat{
  z<-parallel::mccollect(proc,wait=FALSE)
  if(length(z))break
  status('running');Sys.sleep(5)
 }
 z<-z[[1]]
 # 2026-11-07: surface the child's own error (previously lost; only "Group failed" was logged).
 if(!is.list(z)||!isTRUE(z$ok)){
  why<-if(inherits(z,'try-error'))paste(as.character(z),collapse=' ')else paste(utils::capture.output(str(z)),collapse=' ')
  message(repair_clock(),' GROUP ERROR ',id,': ',why)
  stop('Group failed: ',id,': ',why,' Completed checkpoints retained.')
 }
 message(repair_clock(),' COMPLETE GROUP ',id)
 repair_read_checkpoint(path,sig)$value
}
parent_context<-function(trial,training,id){
 # Only a training reference is fitted. Checking samples are independently projected.
 datahash<-repair_hash(list(training=training,counts=raw$counts[,training,drop=FALSE],Site=metadata$Site[match(training,known)]))
 refid<-paste0('parent_',datahash)
 handler<-function(job,progress){
  progress('fitting parent training reference')
  m<-stage4_fit_guarded(raw$counts[,training,drop=FALSE],metadata[match(training,known),,drop=FALSE])
  x<-stage4_apply_guarded(m,raw$counts)
  order<-c(intersect(colnames(ctx$original$T2$expression_known),colnames(x)),sort(setdiff(colnames(x),colnames(ctx$original$T2$expression_known))))
  x<-x[,order,drop=FALSE]
  list(reference=repair_compact_reference(m),expression=x,training_samples=training,role='prediction_train_only',module_scores=NULL)
 }
 r<-repair_run_jobs(list(list(id=refid,seed=1L,payload=list(training=training,datahash=datahash))),handler,
  file.path(out,'parent_references'),file.path(out,'groups',id,'parent_reference_status'),
  list(run=manifest_hash,phase_label='parent training reference'),workers=1L,kind='preprocessing')
 cache<-repair_read_checkpoint(r[[1]]$path)$value
 network_handler<-function(job,progress){progress('building training-only network');stage5_fit_network(cache,settings,choose_power,threads=1L)}
 n<-repair_run_jobs(list(list(id=refid,seed=1L,payload=list(reference=r[[1]]$path,input_hash=stage5_hash(stage5_network_input(cache))))),network_handler,
  file.path(out,'parent_networks'),file.path(out,'groups',id,'network_status'),
  list(run=manifest_hash,phase_label='training-only gene network'),workers=1L,kind='preprocessing')
 network<-repair_read_checkpoint(n[[1]]$path)$value
 # Audit-only: training-only DESeq2 ZP1 rule + ZP1-free network (see diagnostics.R).
 diag_run_group(id,refid,training,raw$counts,metadata,known,cache,network,settings,choose_power,out,manifest_hash,
  with_network=grepl('_outer$',id))
 strict_prediction_context(ctx,trial,cache,network,training,raw$counts,snapshot,pathway_config,
  file.path(out,'groups',id),file.path(out,'groups',id,'cache'))
}
write_outputs<-function(){
 files<-list.files(file.path(out,'cases'),pattern='[.]rds$',full.names=TRUE)
 if(!length(files))return(invisible(NULL))
 values<-lapply(files,function(f)repair_read_checkpoint(f)$value)
 rows<-lapply(values,function(z){f<-z$final$fit
  data.frame(Trial=z$trial,Sample=z$test,Truth=metadata$Sex[match(z$test,known)],P_Male=f$probability,
   Predicted=if(f$probability>=.5)'Male'else'Female',Genes=sum(abs(f$nonzero$Coefficient)>1e-12),Fraction=f$fraction)})
 table<-do.call(rbind,rows);write.csv(table,file.path(out,'out_of_fold_predictions.csv'),row.names=FALSE)
 membership<-lapply(values,function(z){v<-z$final$fit$nonzero;v<-v[abs(v$Coefficient)>1e-12,,drop=FALSE]
  if(!nrow(v))return(NULL);data.frame(Trial=z$trial,Sample=z$test,v)})
 write.csv(do.call(rbind,membership),file.path(out,'gene_membership.csv'),row.names=FALSE)
 if(nrow(table)==96){
  stats<-lapply(split(table,table$Trial),function(t){
   stopifnot(nrow(t)==48,!anyDuplicated(t$Sample));truth<-factor(t$Truth,levels=c('Female','Male'))
   data.frame(Trial=t$Trial[1],Animals=48,Accuracy=mean(t$Truth==t$Predicted),
    BalancedAccuracy=mean(c(mean(t$Predicted[t$Truth=='Female']=='Female'),mean(t$Predicted[t$Truth=='Male']=='Male'))),
    AUC=as.numeric(pROC::auc(pROC::roc(truth,t$P_Male,levels=c('Female','Male'),direction='<',quiet=TRUE))))
  });write.csv(do.call(rbind,stats),file.path(out,'validation_metrics.csv'),row.names=FALSE)
 }
}
tryCatch({
 status('running')
 for(case in selected_cases){
  current_case<-case$key;current_group<-NULL;status('running')
  dest<-file.path(out,'cases',paste0(case$key,'.rds'));sig<-repair_hash(list(run=manifest_hash,case=case))
  if(file.exists(dest)){repair_read_checkpoint(dest,sig);message('VERIFIED CASE CACHE ',case$key);next}
  inner_callback<-function(c,f,tr,va){
   id<-sprintf('%s_inner_%02d',c$key,f)
   checkpoint_group(id,list(trial=c$trial,training=tr,validation=va,seed=c$inner_seeds[f]),function(){
    local<-parent_context(c$trial,tr,id)
    stage3_inner_fit(local,c$trial,tr,va,root,file.path(out,'groups',id,'tuning'),c$inner_seeds[f],cfg,selector=selector)
   })
  }
  outer_callback<-function(c,index){
   id<-paste0(c$key,'_outer')
   checkpoint_group(id,list(trial=c$trial,training=c$training,test=c$test,index=index,seed=c$outer_seed),function(){
    local<-parent_context(c$trial,c$training,id)
    selection<-selector(local,c$trial,c$training,root,file.path(out,'groups',id,'tuning'),c$outer_seed)
    d<-stage3_design(selection$raw)
    fit<-stage3_final(d,metadata$Sex[match(c$training,known)],local$original[[c$trial]]$expression_known[c$test,,drop=FALSE],index,cfg)
    selection$raw<-NULL
    list(training_samples=c$training,test=c$test,selection=selection,fit=fit)
   })
  }
  value<-full48_assemble(case,metadata,inner_callback,outer_callback,cfg)
  repair_atomic(list(schema=1L,status='complete',signature=sig,value=value,value_hash=repair_hash(value)),dest)
  write_outputs();status('running')
 }
 write_outputs();status('complete');finished<-TRUE
 message('FULL 48-ANIMAL VALIDATION COMPLETE. Final all-48 deployment/discovery fitting remains separate.')
},error=function(e){status('failed',conditionMessage(e));stop(e)})
