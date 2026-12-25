a<-commandArgs(TRUE);study<-normalizePath(a[1]);out<-normalizePath(a[2]);dir<-file.path(out,'runs/juvenile_simple_local_v1');pred<-read.csv(file.path(dir,'out_of_fold_predictions.csv'),stringsAsFactors=FALSE);metrics<-read.csv(file.path(dir,'validation_metrics.csv'),stringsAsFactors=FALSE)
auc<-function(y,p){m<-p[y=='Male'];f<-p[y=='Female'];mean(outer(m,f,function(a,b)(a>b)+.5*(a==b)))}
set.seed(20261116)
for(i in seq_len(nrow(metrics))){d<-pred[pred$Model==metrics$Model[i],];stopifnot(sum(d$Truth=='Female')==5,sum(d$Truth=='Male')==6)
 boot<-replicate(2000,{ii<-c(sample(which(d$Truth=='Female'),5,TRUE),sample(which(d$Truth=='Male'),6,TRUE));auc(d$Truth[ii],d$P_Male[ii])});metrics$AUC_lower[i]<-quantile(boot,.025);metrics$AUC_upper[i]<-quantile(boot,.975)}
write.csv(metrics,file.path(dir,'validation_metrics.csv'),row.names=FALSE)
writeLines('Intervals resample fixed predictions by sex; overlapping LOO training uncertainty is not fully captured. Fixed adult candidates and ZP1 nomination are post hoc. Same 2,000-draw seed/procedure as original; updated after numerical reporting cleanup.',file.path(dir,'LIMITATIONS.txt'))
old<-read.csv(file.path(study,'runs/juvenile_simple_local_v1/validation_metrics.csv'));j<-match(metrics$Model,old$Model)
compare<-data.frame(Model=metrics$Model,Old_lower=old$AUC_lower[j],New_lower=metrics$AUC_lower,Old_upper=old$AUC_upper[j],New_upper=metrics$AUC_upper)
write.csv(compare,file.path(out,'audit/juvenile_interval_comparison.csv'),row.names=FALSE)
old<-read.csv(file.path(study,'runs/split80_local_v1/validation_metrics.csv'));new<-read.csv(file.path(out,'runs/split80_local_v1/validation_metrics.csv'))
rows<-list()
for(t in c('T2','T3'))for(metric in c('AUC','Accuracy','BalancedAccuracy')){
 b<-old[old$Trial==t,metric];n<-new[new$Trial==t,metric]
 rows[[length(rows)+1]]<-data.frame(Trial=t,Metric=metric,Splits=length(n),Mean_before=mean(b),Mean_after=mean(n),Median_before=median(b),Median_after=median(n),P025_before=quantile(b,.025),P025_after=quantile(n,.025),P975_before=quantile(b,.975),P975_after=quantile(n,.975))
}
write.csv(do.call(rbind,rows),file.path(out,'audit/split80_distribution_comparison.csv'),row.names=FALSE)
cat('Secondary tables refreshed; split percentiles are descriptive, not confidence intervals\n')
