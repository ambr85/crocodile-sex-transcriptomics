# Pure planning; no data fitting or package downloads.
local_fold <- function(y,k,seed) {
 set.seed(seed); ids<-integer(length(y))
 for(s in unique(y)){i<-which(y==s);ids[i]<-sample(rep(seq_len(k),length.out=length(i)))}
 ids
}
local_plan <- function(meta48,traits,pipeline,cfg) {
 stopifnot(nrow(meta48)==48,!anyDuplicated(meta48$Sample))
 cc<-c('ANIMAL_001_TOKEN','ANIMAL_002_TOKEN','ANIMAL_003_TOKEN','ANIMAL_004_TOKEN','ANIMAL_005_TOKEN'); extra<-traits[match(cc,traits$Sample),,drop=FALSE]
 stopifnot(!anyNA(extra$Sample),!any(cc %in% meta48$Sample))
 pooled<-rbind(meta48,extra[,names(meta48),drop=FALSE])
 cohort<-switch(pipeline,adult24=meta48[tolower(meta48$Maturity)=='adult',],mature37=meta48[tolower(meta48$Maturity)!='juvenile',],
  genes_maturity=meta48,genes_size=meta48,all48=meta48,pooled53=pooled,captive_loo=pooled,split80=pooled,stop('Unknown pipeline'))
 expected<-switch(pipeline,adult24=24,mature37=37,genes_maturity=48,genes_size=48,all48=48,53)
 stopifnot(nrow(cohort)==expected,all(cohort$Sex %in% c('Female','Male')))
 if(pipeline=='adult24')stopifnot(sum(cohort$Sex=='Female')==12,sum(cohort$Sex=='Male')==12)
 make<-function(key,train,new,j){
  seed<-20260722L+j; ids<-local_fold(cohort$Sex[match(train,cohort$Sample)],cfg$folds,seed+1000L)
  for(f in seq_len(cfg$folds)){
   y<-cohort$Sex[match(train[ids!=f],cohort$Sample)]
   stopifnot(min(table(factor(y,levels=c('Female','Male'))))>=5)
  }
  stopifnot(!any(train %in% new),!('ANIMAL_031_TOKEN' %in% train))
  list(key=key,training=train,new=new,inner_ids=ids,outer_seed=seed,inner_seeds=260724L+j+(1:cfg$folds)*10000L)
 }
 cases<-list()
 if(pipeline=='split80') {
  for(i in 1:100){set.seed(20261116L+i);tr<-unlist(lapply(c('Female','Male'),function(s) sample(cohort$Sample[cohort$Sex==s],21)))
   tr<-cohort$Sample[cohort$Sample %in% tr];cases[[sprintf('split_%03d',i)]]<-make(sprintf('split_%03d',i),tr,setdiff(cohort$Sample,tr),1000L+i)}
 } else {
  tests<-if(pipeline=='captive_loo')cc else cohort$Sample
  for(s in tests){j<-match(s,pooled$Sample);cases[[s]]<-make(s,setdiff(cohort$Sample,s),s,j)}
 }
 new<-setdiff(c(meta48$Sample,cc,'ANIMAL_031_TOKEN'),cohort$Sample)
 # No redundant final model for split80 or captive-only evaluation.
 final<-if(pipeline %in% c('split80','captive_loo'))NULL else make('final',cohort$Sample,new,0L)
 jobs_for<-function(trial,case){
  out<-list();id<-paste(trial,case$key,'outer',sep='_');out[[id]]<-list(id=id,trial=trial,kind='outer',case=case$key,training=case$training,new=case$new,seed=case$outer_seed)
  for(f in seq_len(cfg$folds)){id<-sprintf('%s_%s_inner_%02d',trial,case$key,f);out[[id]]<-list(id=id,trial=trial,kind='inner',case=case$key,training=case$training[case$inner_ids!=f],validation=case$training[case$inner_ids==f],seed=case$inner_seeds[f])};out
 }
 fj<-if(is.null(final))list() else c(jobs_for('T2',final),jobs_for('T3',final))
 vj<-do.call(c,lapply(c('T2','T3'),function(t)do.call(c,lapply(cases,function(c)jobs_for(t,c)))))
 names(vj)<-vapply(vj,`[[`,character(1),'id')
 list(cohort=cohort,cases=cases,final=final,final_jobs=fj,validation_jobs=vj,jobs=c(fj,vj))
}
local_plan_selftest<-function(){
 m<-data.frame(Sample=paste0('A',1:48),Sex=c(rep('Female',12),rep('Male',12),rep('Female',10),rep('Male',14)),Maturity=c(rep('Adult',24),rep('Sub-adult',13),rep('Juvenile',11)),Site=rep(c('S1','S2'),24))
 cc<-data.frame(Sample=c('ANIMAL_001_TOKEN','ANIMAL_002_TOKEN','ANIMAL_003_TOKEN','ANIMAL_004_TOKEN','ANIMAL_005_TOKEN'),Sex=c('Female','Male','Female','Female','Female'),Maturity='Adult',Site='CC')
 for(p in c('adult24','mature37','genes_maturity','genes_size','all48','pooled53','captive_loo','split80')){
  q<-local_plan(m,rbind(m,cc),p,list(folds=5L));expected<-switch(p,adult24=300,mature37=456,pooled53=648,captive_loo=60,split80=1200,588)
  stopifnot(length(q$jobs)==expected)
  for(j in q$jobs){stopifnot(!any(j$training %in% c(j$new,j$validation)))
   if(j$trial=='T2'){b<-q$jobs[[sub('^T2_','T3_',j$id)]];stopifnot(identical(j$training,b$training),identical(j$seed,b$seed))}}
 }
 cat('PASS local plans: all eight pipelines, sizes, both-sex inner training, train/test separation, shared T2/T3 groups\n')
}
