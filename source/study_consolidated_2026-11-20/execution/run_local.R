#!/usr/bin/env Rscript
args<-commandArgs(TRUE); script<-sub('^--file=','',commandArgs()[startsWith(commandArgs(),'--file=')][1]);home<-dirname(normalizePath(script))
arg<-function(k,d=''){a<-args[startsWith(args,paste0('--',k,'='))];if(length(a))sub(paste0('^--',k,'='),'',tail(a,1))else d}
source(file.path(home,'local_plan.R'))
if('--selftest' %in% args){local_plan_selftest();quit(status=0)}
root<-normalizePath(arg('root'));here<-file.path(root,'SexBaseline_Science_Review_Fork/controlled_repair')
out<-arg('out');shared<-arg('cache');pipeline<-arg('pipeline');workers<-as.integer(arg('workers','8'))
stopifnot(startsWith(out,'/'),startsWith(shared,'/'),workers>=1,workers<=24)
core<-c('controlled_engine.R','stage2_tuning.R','stage3_inner.R','stage4_preprocessing.R','stage4_guarded_rlog.R','stage4_reference_cache.R','stage4_model_interface.R','stage5_network.R')
repairs<-c('checkpoint_jobs.R','pathway_jobs.R','innermost_jobs.R','tuning_jobs.R','strict_tuning.R','strict_model_interface.R')
for(f in core)source(file.path(here,f));for(f in repairs)source(file.path(here,'remaining_repairs',f))
source(file.path(here,'full48_execution/native_select.R'));source(file.path(here,'final48/final48_engine.R'))
source(file.path(here,'adult24/adult24_engine.R'))
# Remove only the historical pilot cohort-size guards in these local copies.
# All local jobs retain exact training-membership and held-out separation checks.
b<-deparse(body(strict_prediction_context));stopifnot(any(grepl('Full-48 processing is forbidden',b,fixed=TRUE)))
b<-b[!grepl('if (length(training) >= 48)',b,fixed=TRUE)&!grepl('stop("Full-48 processing is forbidden',b,fixed=TRUE)]
body(strict_prediction_context)<-parse(text=paste(b,collapse='\n'))[[1]]
b<-paste(deparse(body(native_select)),collapse='\n');b<-sub('repeats != 50L || length(train) >= 48','repeats != 50L',b,fixed=TRUE);body(native_select)<-parse(text=b)[[1]]
stage5_hash<-function(x){p<-tempfile();on.exit(unlink(p));saveRDS(x,p,compress=FALSE);unname(tools::md5sum(p))}
for(p in c('DESeq2','WGCNA','mixOmics','glmnet','filelock','jsonlite','dplyr'))stopifnot(requireNamespace(p,quietly=TRUE))
dir.create(out,recursive=TRUE,showWarnings=FALSE);dir.create(shared,recursive=TRUE,showWarnings=FALSE)
lock<-filelock::lock(file.path(out,'run.lock'),timeout=0);if(is.null(lock))stop('Run already active')
ctx<-stage3_compact_context(controlled_load(root));cfg<-stage3_config();traits<-read.csv(file.path(root,'Ind_traits.csv'),stringsAsFactors=FALSE)
meta48<-traits[match(ctx$original$T2$metadata_known$Sample,traits$Sample),,drop=FALSE]
plan<-local_plan(meta48,traits,pipeline,cfg);metadata<-plan$cohort;jobs<-plan$jobs
allids<-c(meta48$Sample,'ANIMAL_031_TOKEN','ANIMAL_001_TOKEN','ANIMAL_002_TOKEN','ANIMAL_003_TOKEN','ANIMAL_004_TOKEN','ANIMAL_005_TOKEN');raw<-stage4_read_counts(root,allids)
for(t in c('T2','T3'))ctx$original[[t]]$metadata_known<-metadata
snapfile<-file.path(here,'remaining_repairs/pathway_repair/historical_snapshot.rds');confile<-file.path(dirname(snapfile),'config.rds')
snapshot<-readRDS(snapfile);pathconfig<-readRDS(confile);repair_validate_pathways(snapshot)
network_source<-file.path(root,'SexBaseline_Paper1_DESeq2_T2/T2_04_WGCNA_sex_axis_modules_ALLGENES.R')
settings<-stage5_settings(network_source);choose_power<-load_original_functions(network_source,list())$choose_soft_power
code<-c(list.files(here,pattern='[.]R$',recursive=TRUE,full.names=TRUE),file.path(home,c('run_local.R','local_plan.R')))
# Hash contents without absolute paths, permitting a verified portable copy to resume.
hashes<-function(paths)setNames(unname(tools::md5sum(paths)),make.unique(basename(paths)))
base<-list(inputs=hashes(c(ctx$files,raw$files,file.path(root,'Ind_traits.csv'),snapfile,confile,network_source)),code=hashes(code),config=cfg,settings=settings,
 packages=sapply(c('DESeq2','WGCNA','mixOmics','glmnet','filelock','jsonlite','dplyr'),function(p)as.character(packageVersion(p))),R=R.version.string)
manifest<-list(base=base,pipeline=pipeline,plan=plan);mf<-file.path(out,'manifest.rds')
if(file.exists(mf)&&!identical(readRDS(mf),manifest))stop('Manifest changed: use a new run version; never overwrite old results')
if(!file.exists(mf))repair_atomic(manifest,mf);mh<-repair_hash(manifest);bh<-repair_hash(base)
write.csv(do.call(rbind,lapply(jobs,function(j)data.frame(Job=j$id,Training=length(j$training),Trial=j$trial,Kind=j$kind))),file.path(out,'job_plan.csv'),row.names=FALSE)
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
if('--preflight' %in% args){cat('PREFLIGHT PASS',pipeline,nrow(metadata),'animals',length(jobs),'jobs\n');quit(status=0)}
# Predetermined covariate encoding; estimates of centers/scales remain fit-specific.
covs<-matrix(numeric(0),nrow=nrow(traits),ncol=0,dimnames=list(traits$Sample,NULL))
if(pipeline=='genes_size')covs<-as.matrix(traits[,c('TL','Weight')])
if(pipeline=='genes_maturity')covs<-cbind(Subadult=as.numeric(tolower(traits$Maturity)=='sub-adult'),Adult=as.numeric(tolower(traits$Maturity)=='adult'))
if(ncol(covs)){rownames(covs)<-traits$Sample;colnames(covs)<-paste0('COV_',colnames(covs));stopifnot(all(is.finite(covs)))}
parent_context<-function(trial,training,id){
 stopifnot(all(training %in% metadata$Sample),!anyDuplicated(training))
 meta<-metadata[match(training,metadata$Sample),,drop=FALSE];key<-repair_hash(list(training=training,counts=raw$counts[,training,drop=FALSE],Site=meta$Site));rid<-paste0('parent_',key)
 handler<-function(job,progress){progress('fit training-only guarded rlog');m<-stage4_fit_guarded(raw$counts[,training,drop=FALSE],meta);x<-stage4_apply_guarded(m,raw$counts)
  order<-c(intersect(colnames(ctx$original$T2$expression_known),colnames(x)),sort(setdiff(colnames(x),colnames(ctx$original$T2$expression_known))))
  list(reference=repair_compact_reference(m),expression=x[,order,drop=FALSE],training_samples=training,role='prediction_train_only',module_scores=NULL)}
 r<-repair_run_jobs(list(list(id=rid,seed=1L,payload=list(training=training,datahash=key))),handler,file.path(shared,'references'),file.path(out,'groups',id,'reference_status'),list(run=bh,phase_label='local reference'),workers=1L,kind='preprocessing')
 cache<-repair_read_checkpoint(r[[1]]$path)$value
 nh<-function(job,progress){progress('training-only WGCNA');stage5_fit_network(cache,settings,choose_power,threads=1L)}
 nn<-repair_run_jobs(list(list(id=rid,seed=1L,payload=list(reference_key=key,input_hash=stage5_hash(stage5_network_input(cache))))),nh,file.path(shared,'networks'),file.path(out,'groups',id,'network_status'),list(run=bh,phase_label='local network'),workers=1L,kind='preprocessing')
 net<-repair_read_checkpoint(nn[[1]]$path)$value
 local<-strict_prediction_context(ctx,trial,cache,net,training,raw$counts,snapshot,pathconfig,file.path(out,'groups',id),file.path(shared,'pathway_cache',key))
 if(ncol(covs))local$original[[trial]]$expression_known<-cbind(local$original[[trial]]$expression_known,covs[rownames(cache$expression),,drop=FALSE])
 local
}
select_local<-function(ctx,trial,train,root,tuning_dir,seed,repeats=50L){
 clean<-ctx;clean$original[[trial]]$expression_known<-ctx$original[[trial]]$expression_known[,!startsWith(colnames(ctx$original[[trial]]$expression_known),'COV_'),drop=FALSE]
 # A content signature prevents cross-cohort, label, or seed reuse. Covariates do not change gene discovery.
 sig<-repair_hash(list(base=bh,training=train,sex=clean$original[[trial]]$metadata_known$Sex[match(train,clean$original[[trial]]$metadata_known$Sample)],trial=trial,seed=seed))
 path<-file.path(shared,'discovery',paste0(sig,'.rds'));dir.create(dirname(path),showWarnings=FALSE,recursive=TRUE)
 lk<-filelock::lock(paste0(path,'.lock'));on.exit(filelock::unlock(lk))
 if(file.exists(path))sel<-repair_read_checkpoint(path,sig)$value else {
  sel<-native_select(clean,trial,train,root,tuning_dir,seed,repeats)
  repair_atomic(list(schema=1L,status='complete',signature=sig,value=sel,value_hash=repair_hash(sel)),path)
 }
 if(ncol(covs))sel$raw<-cbind(sel$raw,covs[rownames(sel$raw),,drop=FALSE]);sel
}
jobpath<-function(j)file.path(out,'groups',j$id,'result.rds');signature<-function(j)repair_hash(list(run=mh,job=j))
state<-function(j,s)repair_atomic(list(job=j$id,state=s,updated=repair_clock()),file.path(out,'groups',j$id,'state.json'),json=TRUE)
runjob<-function(j){
 path<-jobpath(j);sig<-signature(j)
 if(file.exists(path)){repair_read_checkpoint(path,sig);state(j,'complete');return(TRUE)}
 state(j,'running');message(repair_clock(),' START ',j$id)
 local<-parent_context(j$trial,j$training,j$id);td<-file.path(out,'groups',j$id,'tuning')
 value<-if(j$kind=='inner')stage3_inner_fit(local,j$trial,j$training,j$validation,root,td,j$seed,cfg,selector=select_local) else {
  sel<-select_local(local,j$trial,j$training,root,td,j$seed);x<-sel$raw;sel$raw<-NULL
  list(training_samples=j$training,raw=x,new_raw=local$original[[j$trial]]$expression_known[j$new,colnames(x),drop=FALSE],selection=sel,assignments=local$assignments)
 }
 repair_atomic(list(schema=1L,status='complete',signature=sig,value=value,value_hash=repair_hash(value)),path);state(j,'complete');message(repair_clock(),' COMPLETE ',j$id);TRUE
}
status<-function(phase,error=NULL){s<-vapply(jobs,function(j){p<-file.path(out,'groups',j$id,'state.json');if(file.exists(p))jsonlite::read_json(p)$state else 'pending'},character(1));repair_atomic(list(phase=phase,updated=repair_clock(),pipeline=pipeline,total=length(jobs),complete=sum(s=='complete'),failed=sum(startsWith(s,'failed')),workers=workers,error=error),file.path(out,'status.json'),json=TRUE)}
queue<-function(q){if(!length(q))return();res<-parallel::mclapply(q,function(j)tryCatch(runjob(j),error=function(e){state(j,paste0('failed: ',conditionMessage(e)));message(conditionMessage(e));FALSE}),mc.cores=workers,mc.preschedule=FALSE,mc.set.seed=FALSE);status('running');if(!all(vapply(res,isTRUE,logical(1))))stop('Job failures: inspect run.log/state files. Completed results retained.')}
readjob<-function(id){j<-jobs[[id]];repair_read_checkpoint(jobpath(j),signature(j))$value}
assemble<-function(t,c){inn<-lapply(seq_along(c$inner_seeds),function(f)readjob(sprintf('%s_%s_inner_%02d',t,c$key,f)));z<-final48_assemble(t,c,inn,readjob(paste(t,c$key,'outer',sep='_')),metadata,cfg);z$scope<-paste('local',pipeline,'training-only development; internal or exploratory evaluation');z}
tryCatch({
 status('running');queue(plan$final_jobs)
 if(!is.null(plan$final)){
  finals<-lapply(c(T2='T2',T3='T3'),function(t)assemble(t,plan$final));tb<-final48_tables(finals)
  for(t in names(finals))tb$predictions$Genes[tb$predictions$Trial==t]<-sum(!startsWith(finals[[t]]$fit$nonzero$Gene,'COV_'))
  pf<-file.path(out,'final_predictions.csv');tmp<-tempfile(tmpdir=out);write.csv(tb$predictions,tmp,row.names=FALSE)
  if(file.exists(pf)&&!identical(unname(tools::md5sum(tmp)),unname(tools::md5sum(pf))))stop('Final predictions changed on resume')
  if(!file.exists(pf))file.rename(tmp,pf) else unlink(tmp)
  write.csv(tb$genes[!startsWith(tb$genes$Gene,'COV_'),,drop=FALSE],file.path(out,'final_model_genes.csv'),row.names=FALSE)
  write.csv(tb$genes[startsWith(tb$genes$Gene,'COV_'),,drop=FALSE],file.path(out,'final_model_covariates.csv'),row.names=FALSE)
  for(t in names(finals)){repair_atomic(finals[[t]],file.path(out,paste0('final_model_',t,'.rds')));write.csv(readjob(paste(t,'final_outer',sep='_'))$assignments,file.path(out,paste0('final_network_',t,'.csv')),row.names=FALSE)}
 }
 queue(plan$validation_jobs)
 predictions<-list();members<-list();metrics<-list();universes<-list()
 for(t in c('T2','T3'))for(c in plan$cases){z<-assemble(t,c);p<-z$fit$probability;i<-match(names(p),metadata$Sample)
  d<-data.frame(Trial=t,Case=c$key,Sample=names(p),Truth=metadata$Sex[i],Maturity=metadata$Maturity[i],Site=metadata$Site[i],P_Male=unname(p),Predicted=ifelse(p>=.5,'Male','Female'),Genes=sum(!startsWith(z$fit$nonzero$Gene,'COV_')),Features=nrow(z$fit$nonzero))
  u<-z$selection$ranking$Gene;universes[[length(universes)+1]]<-data.frame(Trial=t,Case=c$key,Gene=u)
  predictions[[length(predictions)+1]]<-d;g<-z$fit$nonzero;g$Trial<-rep(t,nrow(g));g$Case<-rep(c$key,nrow(g));members[[length(members)+1]]<-g
 }
 write.csv(do.call(rbind,universes),file.path(out,'eligible_genes.csv'),row.names=FALSE)
 pred<-do.call(rbind,predictions);write.csv(pred,file.path(out,'out_of_fold_predictions.csv'),row.names=FALSE);mem<-do.call(rbind,members);write.csv(mem[!startsWith(mem$Gene,'COV_'),,drop=FALSE],file.path(out,'gene_membership.csv'),row.names=FALSE);write.csv(mem[startsWith(mem$Gene,'COV_'),,drop=FALSE],file.path(out,'covariate_membership.csv'),row.names=FALSE)
 groups<-if(pipeline=='split80')split(pred,interaction(pred$Trial,pred$Case,drop=TRUE)) else split(pred,pred$Trial)
 for(d in groups){m<-a24_metrics(d);m$Case<-d$Case[1];metrics[[length(metrics)+1]]<-m}
 write.csv(do.call(rbind,metrics),file.path(out,'validation_metrics.csv'),row.names=FALSE);status('complete')
},error=function(e){status('failed',conditionMessage(e));stop(e)})
filelock::unlock(lock)
