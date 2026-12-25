# Inspect saved coefficients/matrices; no model fitting or discovery.
a<-commandArgs(TRUE);study<-normalizePath(a[1]);out<-a[2];dir.create(out,recursive=TRUE,showWarnings=FALSE)
runs<-file.path(study,'runs');traits<-read.csv(file.path(study,'project/Ind_traits.csv'),stringsAsFactors=FALSE)
code<-file.path(study,'project/SexBaseline_Science_Review_Fork/controlled_repair');source(file.path(code,'stage3_inner.R'))
prevalence<-list();effects<-list();rankings<-list();nets<-NULL
for(dir in list.dirs(runs,recursive=FALSE)){
 name<-basename(dir);if(!grepl('_local_v1$',name))next
 p<-file.path(dir,'gene_membership.csv');if(!file.exists(p))next
 d<-read.csv(p,stringsAsFactors=FALSE);m<-readRDS(file.path(dir,'manifest.rds'));juvenile<-name=='juvenile_simple_local_v1'
 cat('Checking saved matrices:',name,'\n');flush.console()
 if(juvenile){
  meta<-traits[tolower(traits$Maturity)=='juvenile' & !traits$Sample %in% c('ANIMAL_031_TOKEN','ANIMAL_001_TOKEN','ANIMAL_002_TOKEN','ANIMAL_003_TOKEN','ANIMAL_004_TOKEN','ANIMAL_005_TOKEN'),]
  cases<-lapply(meta$Sample,function(s)list(key=s,training=setdiff(meta$Sample,s),new=s))
 }else{cases<-m$plan$cases;meta<-if(is.data.frame(m$plan$cohort))m$plan$cohort else traits[match(m$plan$cohort,traits$Sample),]}
 for(case in cases){
  y<-meta$Sex[match(case$training,meta$Sample)];stopifnot(!anyNA(y))
  prevalence[[length(prevalence)+1]]<-data.frame(Run=name,Case=case$key,Training=length(y),Training_Males=sum(y=='Male'),P_Intercept=mean(y=='Male'))
 }
 small<-d[abs(d$Coefficient)<=1e-12 & d$Coefficient!=0,,drop=FALSE]
 if(nrow(small))for(i in seq_len(nrow(small))){
  row<-small[i,];label<-if(juvenile)row$Model else row$Trial;case<-Filter(function(c)c$key==row$Case,cases)[[1]]
  if(juvenile){
   # Reconstruct the label-free saved transform only, without refitting a model.
   source(file.path(code,'stage4_preprocessing.R'))
   raw<-stage4_read_counts(file.path(study,'project'),traits$Sample)
   # Apply exactly the original count-ID reference used by juvenile_simple.R.
   ct<-raw$counts;lg<-rowMeans(log(ct[,case$training,drop=FALSE]));ok<-is.finite(lg)
   sf<-apply(ct[ok,case$training,drop=FALSE],2,function(x)exp(median(log(x)-lg[ok])));anchor<-exp(mean(log(sf)))
   scales<-apply(ct[ok,c(case$training,case$new),drop=FALSE],2,function(x){kk<-x>0;exp(median(log(x[kk])-lg[ok][kk]))/anchor})
   vals<-log2(ct[row$Gene,c(case$training,case$new)]/scales+1);train<-vals[case$training];test<-vals[case$new]
   z<-c((train-mean(train))/sd(train),(test-mean(train))/sd(train))
   saved<-readRDS(file.path(dir,'groups',paste(label,row$Case,sep='_'),'result.rds'))
   saved_range<-max(abs(saved$p-mean(y<-meta$Sex[match(case$training,meta$Sample)]=='Male')))
  }else{
   x<-readRDS(file.path(dir,'groups',paste(label,row$Case,'outer',sep='_'),'result.rds'))$value
   dd<-stage3_design(x$raw);z<-c(dd$x[,row$Gene],stage3_apply(dd,x$new_raw)[,row$Gene]);saved_range<-NA_real_
  }
  bound<-max(abs(z*row$Coefficient));effects[[length(effects)+1]]<-data.frame(Run=name,Label=label,Case=row$Case,Gene=row$Gene,Coefficient=row$Coefficient,Max_abs_standardized_value=max(abs(z)),Max_abs_logit_contribution=bound,Probability_effect_upper_bound=bound/4,Juvenile_saved_distance_from_intercept=saved_range)
 }
 # Adult24 eligibility export follows the newer runner's ranking-based rule.
 if(name=='adult24_local_v1'){
  ad<-file.path(out,'adult24_eligibility');dir.create(ad,recursive=TRUE,showWarnings=FALSE)
  rows<-list();final<-list()
  for(t in c('T2','T3')){
   for(case in m$plan$cases){
    z<-readRDS(file.path(dir,'groups',paste(t,case$key,'outer',sep='_'),'result.rds'))$value
    stopifnot(identical(z$training_samples,case$training),!any(case$new %in% z$training_samples))
    rows[[length(rows)+1]]<-data.frame(Trial=t,Case=case$key,Gene=unique(z$selection$ranking$Gene))
   }
   z<-readRDS(file.path(dir,'groups',paste(t,'final_outer',sep='_'),'result.rds'))$value
   final[[length(final)+1]]<-data.frame(Trial=t,Case='final',Gene=unique(z$selection$ranking$Gene))
  }
  write.csv(do.call(rbind,rows),file.path(ad,'eligible_genes.csv'),row.names=FALSE)
  write.csv(do.call(rbind,final),file.path(ad,'final_eligible_genes.csv'),row.names=FALSE)
  # Recover final-cohort network from existing label-free network checkpoint.
  hit<-list()
  for(p in list.files(file.path(dir,'parent_networks'),pattern='\\.rds$',full.names=TRUE)){
   n<-readRDS(p)$value
   if(identical(n$training_samples,m$plan$final$training))hit[[p]]<-n$assignments
  }
  stopifnot(length(hit)>0)
  if(length(hit)>1)stopifnot(all(vapply(hit,function(n)identical(n,hit[[1]]),logical(1))))
  for(t in c('T2','T3'))write.csv(hit[[1]],file.path(ad,paste0('final_network_',t,'.csv')),row.names=FALSE)
  writeLines(names(hit),file.path(ad,'network_checkpoint_sources.txt'))
 }
}
write.csv(do.call(rbind,prevalence),file.path(out,'case_training_prevalence.csv'),row.names=FALSE)
write.csv(do.call(rbind,effects),file.path(out,'tiny_coefficient_effect_bounds.csv'),row.names=FALSE)
cat('SAVED-CHECKPOINT AUDIT COMPLETE:',length(effects),'tiny coefficient entries\n')
