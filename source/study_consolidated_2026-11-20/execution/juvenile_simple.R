#!/usr/bin/env Rscript
# Exploratory, fixed adult-derived gene lists; no juvenile sPLS-DA/WGCNA discovery.
args<-commandArgs(TRUE);script<-sub('^--file=','',commandArgs()[startsWith(commandArgs(),'--file=')][1]);home<-dirname(normalizePath(script))
arg<-function(k,d=''){a<-args[startsWith(args,paste0('--',k,'='))];if(length(a))sub(paste0('^--',k,'='),'',tail(a,1))else d}
# Label-free training-only median-ratio/log2 transform, deliberately not guarded rlog.
fit_reference<-function(counts){
 lg<-rowMeans(log(counts));ok<-is.finite(lg);if(sum(ok)<20)stop('Fewer than 20 all-positive reference genes')
 ref<-list(genes=rownames(counts)[ok],lg=lg[ok]);sf<-apply(counts[ok,,drop=FALSE],2,function(x)exp(median(log(x)-ref$lg)))
 ref$anchor<-exp(mean(log(sf)));ref
}
apply_reference<-function(ref,counts,genes){
 if(!all(genes %in% rownames(counts)))stop('Fixed candidate genes absent from counts')
 sf<-apply(counts[ref$genes,,drop=FALSE],2,function(x){ok<-x>0;if(sum(ok)<20)stop('Too few positive reference genes');exp(median(log(x[ok])-ref$lg[ok]))/ref$anchor})
 t(log2(sweep(counts[genes,,drop=FALSE],2,sf,'/')+1))
}
if('--selftest' %in% args){
 set.seed(8);c<-matrix(rpois(80*12,30)+1,80,12,dimnames=list(paste0('G',1:80),paste0('S',1:12)))
 r<-fit_reference(c[,1:10]);x<-apply_reference(r,c[,11:12],c('G1','G2'));c[,11]<-c[,11]*100
 stopifnot(identical(r,fit_reference(c[,1:10])),identical(x[2,,drop=FALSE],apply_reference(r,c[,12,drop=FALSE],c('G1','G2'))))
 cat('PASS juvenile transform: perturbed held-out counts do not change training reference or other test sample\n');quit(status=0)
}
root<-normalizePath(arg('root'));here<-file.path(root,'SexBaseline_Science_Review_Fork/controlled_repair')
source(file.path(here,'stage3_inner.R'));source(file.path(here,'stage4_preprocessing.R'));source(file.path(here,'remaining_repairs/checkpoint_jobs.R'))
stopifnot(requireNamespace('glmnet',quietly=TRUE),requireNamespace('jsonlite',quietly=TRUE),requireNamespace('filelock',quietly=TRUE))
meta<-read.csv(file.path(root,'Ind_traits.csv'),stringsAsFactors=FALSE);cc<-c('ANIMAL_001_TOKEN','ANIMAL_002_TOKEN','ANIMAL_003_TOKEN','ANIMAL_004_TOKEN','ANIMAL_005_TOKEN')
juvenile<-meta[tolower(meta$Maturity)=='juvenile' & !meta$Sample %in% c('ANIMAL_031_TOKEN',cc),]
stopifnot(nrow(juvenile)==11,sum(juvenile$Sex=='Female')==5,sum(juvenile$Sex=='Male')==6)
panelpath<-normalizePath(arg('adult-genes'));panel<-read.csv(panelpath,stringsAsFactors=FALSE)
stopifnot(all(c('Trial','Gene') %in% names(panel)),all(c('T2','T3') %in% panel$Trial))
genes<-list(AdultCandidates_T2=unique(panel$Gene[panel$Trial=='T2']),AdultCandidates_T3=unique(panel$Gene[panel$Trial=='T3']),ZP1_only='ZP1')
stopifnot(!'ZP1' %in% genes$AdultCandidates_T3,all(lengths(genes)>=1))
out<-arg('out');dir.create(out,recursive=TRUE,showWarnings=FALSE);lock<-filelock::lock(file.path(out,'run.lock'),timeout=0);if(is.null(lock))stop('Already active')
raw<-stage4_read_counts(root,meta$Sample);cfg<-stage3_config()
manifest<-list(purpose='exploratory juvenile refit of fixed adult-derived candidate panels and ZP1-only benchmark',counts=unname(tools::md5sum(raw$files)),traits=unname(tools::md5sum(file.path(root,'Ind_traits.csv'))),code=unname(tools::md5sum(c(script,file.path(here,'stage3_inner.R')))),genes=genes,adult_source_hash=unname(tools::md5sum(panelpath)),config=cfg,R=R.version.string,glmnet=as.character(packageVersion('glmnet')))
mf<-file.path(out,'manifest.rds');if(file.exists(mf)&&!identical(readRDS(mf),manifest))stop('Changed manifest: use a new output version');if(!file.exists(mf))repair_atomic(manifest,mf)
if('--preflight' %in% args){cat('PREFLIGHT PASS: 11 juveniles; fixed adult lists; inner LOO; median-ratio log2; no sPLS-DA/WGCNA\n');quit(status=0)}
write.csv(panel,file.path(out,'fixed_candidate_source.csv'),row.names=FALSE)
getx<-function(train,new,g){ref<-fit_reference(raw$counts[,train,drop=FALSE]);list(train=apply_reference(ref,raw$counts[,train,drop=FALSE],g),new=apply_reference(ref,raw$counts[,new,drop=FALSE],g))}
sex<-function(ids)as.numeric(juvenile$Sex[match(ids,juvenile$Sample)]=='Male')
fitcase<-function(train,new,g,model){
 if(model=='ZP1_only'){
  x<-getx(train,new,g);mu<-mean(x$train[,1]);sdv<-sd(x$train[,1]);if(!is.finite(sdv)||sdv==0)stop('Constant ZP1 in juvenile training set')
  d<-data.frame(y=sex(train),z=(x$train[,1]-mu)/sdv);warnings<-character()
  f<-withCallingHandlers(glm(y~z,data=d,family=binomial()),warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')})
  p<-as.numeric(predict(f,newdata=data.frame(z=(x$new[,1]-mu)/sdv),type='response'))
  return(list(p=p,coefficients=coef(f),converged=f$converged,warnings=warnings,lambda_fraction=NA_real_))
 }
 pred<-matrix(NA_real_,length(train),length(cfg$fractions))
 for(i in seq_along(train)){
  tr<-train[-i];v<-train[i];x<-getx(tr,v,g);d<-stage3_design(x$train);path<-stage3_path(d$x,sex(tr),cfg);pred[i,]<-stage3_predictions(path,stage3_apply(d,x$new))
 }
 idx<-which.min(colMeans(stage3_deviance(pred,sex(train),cfg)));x<-getx(train,new,g);d<-stage3_design(x$train);f<-stage3_final(d,ifelse(sex(train)==1,'Male','Female'),x$new,idx,cfg)
 list(p=f$probability,coefficients=f$nonzero,converged=TRUE,warnings=character(),lambda_fraction=f$fraction)
}
rows<-list();finalrows<-list();members<-list();jobn<-0L;allwarnings<-character()
withCallingHandlers({
for(model in names(genes)){
 cases<-c(as.list(juvenile$Sample),list('final'))
 for(case in cases){jobn<-jobn+1L;id<-paste(model,case,sep='_');dir<-file.path(out,'groups',id);dir.create(dir,recursive=TRUE,showWarnings=FALSE);path<-file.path(dir,'result.rds')
  train<-if(case=='final')juvenile$Sample else setdiff(juvenile$Sample,case);new<-if(case=='final')setdiff(meta$Sample,train) else case
  if(file.exists(path))z<-readRDS(path) else {
   repair_atomic(list(state='running',job=id),file.path(dir,'state.json'),json=TRUE)
   z<-fitcase(train,new,genes[[model]],model);stopifnot(all(is.finite(z$p)),!any(train %in% new));repair_atomic(z,path)
  }
  allwarnings<-c(allwarnings,z$warnings)
  repair_atomic(list(state='complete',job=id),file.path(dir,'state.json'),json=TRUE)
  d<-data.frame(Model=model,Sample=new,P_Male=as.numeric(z$p),Predicted=ifelse(z$p>=.5,'Male','Female'),Truth=meta$Sex[match(new,meta$Sample)],Converged=z$converged)
  if(case=='final')finalrows[[length(finalrows)+1]]<-d else {
   rows[[length(rows)+1]]<-d
   co<-z$coefficients
   if(is.numeric(co)){co<-data.frame(Gene=names(co),Coefficient=unname(co));co$Gene[co$Gene=='z']<-'ZP1'}
   co<-co[!co$Gene %in% '(Intercept)' & co$Coefficient!=0,,drop=FALSE];co$Model<-rep(model,nrow(co));co$Case<-rep(case,nrow(co));members[[length(members)+1]]<-co
  }
  repair_atomic(list(phase='running',complete=jobn,total=36,updated=as.character(Sys.time())),file.path(out,'status.json'),json=TRUE)
 }
}
},warning=function(w){allwarnings<<-c(allwarnings,conditionMessage(w));invokeRestart('muffleWarning')})
writeLines(unique(allwarnings),file.path(out,'fit_warnings.txt'))
write.csv(do.call(rbind,members),file.path(out,'gene_membership.csv'),row.names=FALSE)
pred<-do.call(rbind,rows);write.csv(pred,file.path(out,'out_of_fold_predictions.csv'),row.names=FALSE);write.csv(do.call(rbind,finalrows),file.path(out,'final_predictions.csv'),row.names=FALSE)
metrics<-do.call(rbind,lapply(split(pred,pred$Model),function(d){m<-d$P_Male[d$Truth=='Male'];f<-d$P_Male[d$Truth=='Female'];data.frame(Model=d$Model[1],N=nrow(d),AUC=mean(outer(m,f,function(a,b)(a>b)+.5*(a==b))),Accuracy=mean(d$Predicted==d$Truth),BalancedAccuracy=mean(c(mean(d$Predicted[d$Truth=='Male']=='Male'),mean(d$Predicted[d$Truth=='Female']=='Female'))),Nonconverged=sum(!d$Converged))}))
set.seed(20261116)
auc<-function(y,p){m<-p[y=='Male'];f<-p[y=='Female'];mean(outer(m,f,function(a,b)(a>b)+.5*(a==b)))}
for(i in seq_len(nrow(metrics))){d<-pred[pred$Model==metrics$Model[i],];boot<-replicate(2000,{ii<-c(sample(which(d$Truth=='Female'),5,TRUE),sample(which(d$Truth=='Male'),6,TRUE));auc(d$Truth[ii],d$P_Male[ii])});metrics$AUC_lower[i]<-quantile(boot,.025);metrics$AUC_upper[i]<-quantile(boot,.975)}
writeLines('Intervals resample fixed predictions by sex; overlapping LOO training uncertainty is not fully captured. Fixed adult candidates and ZP1 nomination are post hoc, not independently prespecified.',file.path(out,'LIMITATIONS.txt'))
write.csv(metrics,file.path(out,'validation_metrics.csv'),row.names=FALSE);capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
repair_atomic(list(phase='complete',complete=36,total=36),file.path(out,'status.json'),json=TRUE);filelock::unlock(lock);print(metrics)
