# Recover plot inputs from the saved repaired final48_v2 fits, expression and network.
# Frozen keepX is replayed only to recover missing scores/loadings; no tuning or CV rerun.
args<-grep('^--file=',commandArgs(FALSE),value=TRUE);script<-sub('^--file=','',args[1]);final_root<-dirname(dirname(normalizePath(script)))
source(file.path(final_root,'code/figure_config.R'))
suppressPackageStartupMessages({library(dplyr);library(tidyr);library(mixOmics);library(WGCNA);library(vegan)})
select <- dplyr::select
base<-source_project;study<-file.path(base,'study_consolidated_2026-11-20');run<-file.path(study,'runs/final48_v2')
out<-file.path(final_root,'data/repaired_discovery');dir.create(out,recursive=TRUE,showWarnings=FALSE)
read_checkpoint<-function(p){x<-readRDS(p);stopifnot(x$status=='complete');x$value}
cachefile<-file.path(run,'parent_references/06959baa4a6e920398a5dfd328f0df82.rds')
netfile<-file.path(run,'parent_networks/45c247c47dc96d956948870c0254d09d.rds')
cache<-read_checkpoint(cachefile);net<-read_checkpoint(netfile);tr<-cache$training_samples
stopifnot(length(tr)==48,identical(tr,net$training_samples),!('ANIMAL_031_TOKEN'%in%tr),ncol(cache$expression)==14795)
meta<-read.csv(file.path(study,'project/SexBaseline_Paper1_DESeq2_T2/00_metadata/metadata_wild_known48_no_ANIMAL_031_TOKEN.csv'))|>select(Sample,Sex,Site,Maturity,TL,Weight)
meta<-meta[match(tr,meta$Sample),];rownames(meta)<-tr;stopifnot(!anyNA(meta),identical(meta$Sample,tr))
write.csv(meta,file.path(out,'metadata.csv'),row.names=FALSE)
fits<-list();discoveries<-list();nbclasses<-list();audit<-list()
for(t in c('T2','T3')){
 message('Recovering ',t,' saved final-cohort discovery')
 z<-read_checkpoint(file.path(run,paste0('final_model_',t,'.rds')))
 x<-cache$expression[tr,,drop=FALSE];sd<-apply(x,2,sd);x<-x[,is.finite(sd)&sd>0,drop=FALSE]
 if(t=='T3')x<-x[,colnames(x)!='ZP1',drop=FALSE]
 X<-if(t=='T3')scale(x)else x
 set.seed(20260722L)
 fit<-mixOmics::splsda(X,factor(meta$Sex,levels=c('Female','Male')),ncomp=2,keepX=z$selection$keepX)
 l<-fit$loadings$X
 if(t=='T2'){mx<-apply(abs(l),1,max);panel<-names(sort(mx[mx>0],decreasing=TRUE))}else panel<-unique(unlist(lapply(1:2,function(k){v<-l[,k];names(sort(abs(v[v!=0]),decreasing=TRUE))})))
 stopifnot(identical(panel,z$selection$panel))
 if(t=='T2'){
  co<-WGCNA::bicorAndPvalue(net$eigengenes,fit$variates$X,maxPOutliers=.1,robustY=FALSE,use='pairwise.complete.obs');p<-if(!is.null(co$p))co$p else co$p.value
  mods<-rownames(co$bicor)[apply(abs(co$bicor)>=.3&p<.05,1,any)];mods<-setdiff(mods,'ME0')
 }else mods<-setdiff(unique(net$assignments$Module[net$assignments$Gene%in%panel]),'ME0')
 stopifnot(setequal(mods,z$selection$modules))
 # All-gene vs excluded fits both use exactly the saved 48-animal reference/network.
 rawnew<-cache$expression['ANIMAL_031_TOKEN',colnames(x),drop=FALSE]
 newX<-if(t=='T3')sweep(sweep(rawnew,2,attr(X,'scaled:center'),'-'),2,attr(X,'scaled:scale'),'/')else rawnew
 pr<-predict(fit,newdata=newX,dist=c('max.dist','centroids.dist','mahalanobis.dist'))
 saveRDS(list(fit=fit,prediction=pr,panel=panel,modules=mods,metadata=meta),file.path(out,paste0(t,'_recovered_fit.rds')))
 write.csv(cbind(meta,Component1=fit$variates$X[,1],Component2=fit$variates$X[,2]),file.path(out,paste0(t,'_scores.csv')),row.names=FALSE)
 ll<-bind_rows(lapply(1:2,function(k)data.frame(Gene=rownames(l),Component=k,Loading=l[,k])))|>filter(Loading!=0)|>mutate(AbsoluteLoading=abs(Loading),Direction=ifelse(Loading>0,'Positive','Negative'))
 write.csv(ll,file.path(out,paste0(t,'_loadings.csv')),row.names=FALSE)
 write.csv(data.frame(Gene=panel,SelectedComponent1=l[panel,1]!=0,SelectedComponent2=l[panel,2]!=0),file.path(out,paste0(t,'_panel.csv')),row.names=FALSE)
 for(distance in names(pr$class))for(k in 1:2)nbclasses[[length(nbclasses)+1]]<-data.frame(Trial=t,Distance=distance,Sample='ANIMAL_031_TOKEN',Component=paste0('comp',k),PredictedSex=pr$class[[distance]][1,k])
 fits[[t]]<-fit;discoveries[[t]]<-list(panel=panel,modules=mods,axis=fit$variates$X,keepX=z$selection$keepX,prediction=pr)
 audit[[t]]<-data.frame(Trial=t,TrainingAnimals=48,ExpressionGenes=ncol(x),SelectedDiscoveryGenes=length(panel),KeepX1=z$selection$keepX[1],KeepX2=z$selection$keepX[2],SelectedModules=length(mods),ExactPanelReplay=TRUE,ExactModuleReplay=TRUE)
}
write.csv(bind_rows(audit),file.path(out,'saved_fit_replay_checks.csv'),row.names=FALSE)
write.csv(bind_rows(nbclasses),file.path(out,'ANIMAL_031_TOKEN_classes.csv'),row.names=FALSE)
saveRDS(discoveries,file.path(out,'discoveries.rds'))
# Replacement Figure4A-B: saved final-cohort network, not the original reference network.
a<-net$assignments;modulemeta<-a|>count(Module,ModuleLabel,ModuleColor,name='ModuleSize')
traits<-cbind(Sex_Male=as.numeric(meta$Sex=='Male'),sPLSDA_comp1=discoveries$T2$axis[,1],sPLSDA_comp2=discoveries$T2$axis[,2])
co<-WGCNA::bicorAndPvalue(net$eigengenes,traits,maxPOutliers=.1,robustY=FALSE,use='pairwise.complete.obs');pv<-if(!is.null(co$p))co$p else co$p.value
mt<-expand.grid(Module=rownames(co$bicor),Trait=colnames(co$bicor),stringsAsFactors=FALSE)|>mutate(Correlation=as.vector(co$bicor),Pvalue=as.vector(pv))|>group_by(Trait)|>mutate(FDR_within_trait=p.adjust(Pvalue,'BH'))|>ungroup()|>mutate(FDR_global=p.adjust(Pvalue,'BH'))|>left_join(modulemeta,by='Module')
ca<-mt|>filter(Trait!='Sex_Male',abs(Correlation)>=.3,Pvalue<.05,Module!='ME0');cm<-ca|>distinct(Module,ModuleLabel,ModuleColor,ModuleSize)
w<-list(module_trait_long=mt,candidate_axis_associations=ca,candidate_modules=cm,module_interpretative_summary=cm,module_assignments=a,go_enrichment=data.frame(),kegg_enrichment=data.frame(),selected_power=net$power,parameters=list(samples=48,genes=nrow(a)))
saveRDS(w,file.path(out,'wgcna.rds'))
# Replacement global PCA/PERMANOVA/ZP1 context uses the same repaired final training expression.
x<-cache$expression[tr,,drop=FALSE]
write.csv(data.frame(Sample=tr,x,check.names=FALSE),file.path(out,'expression48.csv'),row.names=FALSE)
set.seed(123);per<-vegan::adonis2(x~Site+Sex+Maturity+TL+Weight,data=meta,method='euclidean',permutations=999,by='terms')
write.csv(data.frame(Term=rownames(per),per,check.names=FALSE),file.path(out,'permanova.csv'),row.names=FALSE)
dd<-dist(x);bd<-bind_rows(lapply(c('Site','Sex','Maturity'),function(v){set.seed(123L+match(v,c('Site','Sex','Maturity')));z<-vegan::permutest(vegan::betadisper(dd,factor(meta[[v]])),permutations=999)$tab;data.frame(Variable=v,F=z[1,'F'],Pvalue=z[1,'Pr(>F)'])}))
write.csv(bd,file.path(out,'betadisper.csv'),row.names=FALSE)
zp<-meta;zp$ZP1<-x[,'ZP1'];write.csv(zp,file.path(out,'zp1_expression.csv'),row.names=FALSE)
zp$TL_scaled<-as.numeric(scale(zp$TL));zp$Weight_scaled<-as.numeric(scale(zp$Weight));lmz<-lm(ZP1~Site+Sex+Maturity+TL_scaled+Weight_scaled,data=zp);drop<-drop1(lmz,test='F');write.csv(data.frame(Term=rownames(drop),drop,check.names=FALSE),file.path(out,'zp1_drop1.csv'),row.names=FALSE)
# Reapply the saved training-universe pathway rule to the exact full-48 gene universe.
here<-file.path(study,'project/SexBaseline_Science_Review_Fork/controlled_repair')
source(file.path(here,'controlled_engine.R'));source(file.path(here,'remaining_repairs/checkpoint_jobs.R'));source(file.path(here,'remaining_repairs/pathway_jobs.R'))
pdir<-file.path(here,'remaining_repairs/pathway_repair');snapshot<-readRDS(file.path(pdir,'historical_snapshot.rds'));config<-readRDS(file.path(pdir,'config.rds'))
ps<-repair_select_pathways(snapshot,colnames(x),config)
write.csv(ps$selected,file.path(out,'training_selected_pathways.csv'),row.names=FALSE)
# Recover the existing scoring/category regression functions, not old fitted scores.
helper<-file.path(base,'SexBaseline_Paper1_DESeq2_T2/T2_05_ssGSEA_category_context.R')
e<-load_original_functions(helper,list(min_gene_set_size=5,max_gene_set_size=200,ssgsea_alpha=.25,ssgsea_normalize=TRUE))
ann<-readRDS(file.path(base,'SexBaseline_Paper1_DESeq2_T2/06_ssGSEA_category_context/07_objects/T2_05_ssGSEA_category_context_complete_object.rds'))
categorylabels<-ann$gene_set_metadata|>distinct(Category,CategoryLabel)
setmeta<-ps$selected|>left_join(categorylabels,by='Category')
BiocParallel::register(BiocParallel::SerialParam(),default=TRUE)
for(t in c('T2','T3')){
 message('Recalculating ',t,' ssGSEA context on repaired final training expression')
 xx<-x;if(t=='T3')xx<-xx[,colnames(xx)!='ZP1',drop=FALSE]
 sc<-e$run_ssgsea(t(xx),ps$gene_sets)
 long<-as.data.frame(t(sc))|>tibble::rownames_to_column('Sample')|>pivot_longer(-Sample,names_to='GeneSetName',values_to='ssGSEA_score')|>left_join(setmeta|>select(GeneSetName,Category,CategoryLabel),by='GeneSetName')
 m<-meta;m$sPLSDA_comp1<-discoveries[[t]]$axis[,1];m$sPLSDA_comp2<-discoveries[[t]]$axis[,2]
 cs<-long|>group_by(Sample,Category,CategoryLabel)|>summarise(CategoryScore=mean(ssGSEA_score),.groups='drop')|>left_join(m,by='Sample')
 rr<-list();for(axis in c('sPLSDA_comp1','sPLSDA_comp2'))for(cat in unique(cs$Category))rr[[length(rr)+1]]<-e$fit_continuous_predictor_adjusted_for_site(cat,axis,cs,'sPLSDA_axis')
 ar<-bind_rows(rr)|>group_by(Predictor)|>mutate(FDRWithinAxis=p.adjust(Pvalue,'BH'))|>ungroup()|>left_join(categorylabels,by='Category')
 stopifnot(nrow(ar)==20,all(ar$N==48),!anyNA(ar$StandardizedBeta))
 saveRDS(list(metadata=m,axis_adjusted_results=ar,category_scores=cs,candidate_axis_categories=filter(ar,Pvalue<.05),parameters=ann$parameters,gene_set_scores=sc),file.path(out,paste0(t,'_ssgsea.rds')))
 write.csv(ar,file.path(out,paste0(t,'_ssgsea_axis_results.csv')),row.names=FALSE)
}
writeLines(capture.output(sessionInfo()),file.path(out,'recovery_sessionInfo.txt'))
message('Repaired final-fit discovery/network/pathway inputs recovered and checked')
