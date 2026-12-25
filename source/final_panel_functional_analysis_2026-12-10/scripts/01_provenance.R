a<-commandArgs(TRUE);study<-normalizePath(a[1]);out<-normalizePath(a[2]);dir.create(file.path(out,'cache'),showWarnings=FALSE)
code<-file.path(study,'project/SexBaseline_Science_Review_Fork/controlled_repair');source(file.path(code,'remaining_repairs/checkpoint_jobs.R'));source(file.path(code,'stage4_preprocessing.R'));source(file.path(code,'remaining_repairs/pathway_jobs.R'))
meta<-read.csv(file.path(study,'project/Ind_traits.csv'),stringsAsFactors=FALSE);raw<-stage4_read_counts(file.path(study,'project'),meta$Sample)
spec<-data.frame(run=c('final48_v2','genes_maturity_local_v1','genes_size_local_v1','adult24_local_v1','mature37_v1'),model=c('All-age, genes only','All-age, including maturity','All-age, including size','Adults only','Subadults and adults'),n=c(48,48,48,24,37),T2=c(22,18,18,15,17),T3=c(16,16,16,7,16))
unwrap<-function(p){x<-readRDS(p);if(!is.null(x$schema)){stopifnot(x$status=='complete');x$value}else x}
refs<-list();refpaths<-list();panels<-list();provenance<-list();integrated<-list();backgrounds<-list();used<-character();balance<-list();designs<-list()
snapshot<-readRDS(file.path(code,'remaining_repairs/pathway_repair/historical_snapshot.rds'));config<-readRDS(file.path(code,'remaining_repairs/pathway_repair/config.rds'))
reference_for<-function(run,fit){
 key<-paste(run,collapse='');cp<-file.path(out,'cache',paste0('reference_',run,'.rds'))
 if(file.exists(cp)){r<-readRDS(cp);return(r)}
 candidates<-list.files(file.path(study,'runs',run,'parent_references'),pattern='\\.rds$',full.names=TRUE)
 if(!length(candidates))candidates<-list.files(file.path(study,'cache/references'),pattern='\\.rds$',full.names=TRUE)
 cat('Finding exact final preprocessing reference:',run,'among',length(candidates),'checkpoints\n');flush.console()
 for(i in seq_along(candidates)){
  x<-unwrap(candidates[i]);if(!identical(x$training_samples,fit$training_samples))next
  genes<-setdiff(names(fit$fit$center),grep('^COV_',names(fit$fit$center),value=TRUE));if(!all(genes %in% colnames(x$expression)))next
  z<-x$expression[fit$training_samples,genes,drop=FALSE];err<-max(abs(colMeans(z)-fit$fit$center[genes]),abs(apply(z,2,stats::sd)-fit$fit$scale[genes]));if(err>1e-8)next
  r<-list(path=candidates[i],reference=x,max_center_scale_difference=err);saveRDS(r,cp);return(r)
 }
 stop('No exact final preprocessing reference for ',run)
}
for(j in seq_len(nrow(spec))){
 run<-spec$run[j];dir<-file.path(study,'runs',run);coef_file<-file.path(dir,'final_model_genes.csv');co<-read.csv(coef_file,stringsAsFactors=FALSE)
 for(t in c('T2','T3')){
  id<-paste(run,t,sep='_');p<-file.path(dir,paste0('final_model_',t,'.rds'));fit<-unwrap(p);train<-fit$training_samples;stopifnot(length(train)==spec$n[j]);md<-meta[match(train,meta$Sample),];stopifnot(!anyNA(md$Sex));md$Sex<-factor(md$Sex,levels=c('Female','Male'));md$Site<-droplevels(factor(md$Site))
  retained<-fit$fit$nonzero;retained<-retained[!startsWith(retained$Gene,'COV_') & abs(retained$Coefficient)>1e-12,];csv<-co[co$Trial==t,];stopifnot(setequal(retained$Gene,csv$Gene),nrow(retained)==spec[j,t],max(abs(retained$Coefficient-csv$Coefficient[match(retained$Gene,csv$Gene)]))<1e-12)
  cfg<-if(t=='T2')'All genes' else 'ZP1 excluded';cohort<-if(length(train)==48)'All-age models' else 'Exploratory maturity-stratified analyses'
  if(t=='T2')refs[[run]]<-reference_for(run,fit)
  ref<-refs[[run]]$reference;stopifnot(identical(ref$training_samples,train));expr<-ref$expression[train,,drop=FALSE]
  genes<-retained$Gene;stopifnot(all(genes %in% colnames(expr)))
  # Background before supervised sPLS-DA/network-module nomination and ranking.
  if(t=='T2'){
   cat('Replaying frozen pathway exclusions and label-free hard filters:',run,'\n');flush.console()
   pw<-repair_select_pathways(snapshot,ref$reference$genes,config)
   y<-expr;g<-colnames(y);vary<-apply(y,2,stats::sd)>0
   X<-model.matrix(~Site,md);R<-qr.resid(qr(X),y);ss1<-colSums(R^2);ss0<-colSums(sweep(y,2,colMeans(y),'-')^2);df1<-ncol(X)-1;df2<-nrow(X)-ncol(X)
   sp<-if(df1>0)pf(pmax(0,(ss0-ss1)/df1)/(ss1/df2),df1,df2,lower.tail=FALSE)else rep(1,length(g))
   bg<-data.frame(Gene=g,Variable=vary,LOC_identifier=grepl('^LOC',g),Core_pathway_exclusion=g %in% pw$unwanted_genes,Site_P=sp,Strong_site_exclusion=is.finite(sp)&sp<.001)
   refs[[run]]$background<-bg
  }
  bg<-refs[[run]]$background;bg$Configuration_exclusion<-t=='T3' & bg$Gene=='ZP1';bg$Eligible<-with(bg,Variable & !LOC_identifier & !Core_pathway_exclusion & !Strong_site_exclusion & !Configuration_exclusion);bg$In_final_ranked_pool<-bg$Gene %in% fit$selection$ranking$Gene
  stopifnot(all(genes %in% bg$Gene[bg$Eligible]),all(fit$selection$ranking$Gene %in% bg$Gene[bg$Eligible]))
  bg$Panel<-id;backgrounds[[id]]<-bg;write.csv(bg,file.path(out,'tables',paste0(id,'_background.csv')),row.names=FALSE)
  # Outer-fit signs/frequencies: full48 from the six native-v2 shards; other cohorts from their run membership.
  if(run=='final48_v2'){
   members<-list();outerpaths<-character()
   for(shard_dir in list.dirs(file.path(study,'runs'),recursive=FALSE))if(grepl('full48_colab_native_v2_shard[1-6]of6$',basename(shard_dir))){
    f<-file.path(shard_dir,'gene_membership.csv');if(file.exists(f)){d<-read.csv(f,stringsAsFactors=FALSE);members[[f]]<-d;outerpaths<-c(outerpaths,f)}
   }
   if(!length(members))stop('No full48 outer membership files');mem<-do.call(rbind,members)
  }else{f<-file.path(dir,'gene_membership.csv');mem<-read.csv(f,stringsAsFactors=FALSE);outerpaths<-f}
  mem<-mem[mem$Trial==t & abs(mem$Coefficient)>1e-12,,drop=FALSE];casecol<-if('Case' %in% names(mem))'Case' else if('Sample' %in% names(mem))'Sample' else stop('No fold identifier');stopifnot(!anyDuplicated(paste(mem[[casecol]],mem$Gene)))
  rows<-lapply(seq_len(nrow(retained)),function(i){gene<-retained$Gene[i];b<-retained$Coefficient[i];v<-mem[mem$Gene==gene,];data.frame(Panel=id,Model=spec$model[j],Group=cohort,Configuration=cfg,Internal_trial=t,Run=run,Training_n=length(train),Gene=gene,Coefficient=b,Center=fit$fit$center[gene],Scale=fit$fit$scale[gene],Coefficient_unit='log odds of P(Male) per training-standardized guarded-rlog SD',Selected_fits=nrow(v),Total_outer_fits=length(train),Selection_frequency=nrow(v)/length(train),Positive_outer_coefficients=sum(v$Coefficient>0),Negative_outer_coefficients=sum(v$Coefficient<0),Same_sign_as_final=sum(sign(v$Coefficient)==sign(b)),Sign_agreement_if_selected=if(nrow(v))mean(sign(v$Coefficient)==sign(b))else NA)})
  integrated[[id]]<-do.call(rbind,rows)
  attempted<-grep('^COV_',fit$fit$preselected,value=TRUE);actual<-fit$fit$nonzero[startsWith(fit$fit$nonzero$Gene,'COV_') & abs(fit$fit$nonzero$Coefficient)>1e-12,]
  provenance[[id]]<-data.frame(Panel=id,Model=spec$model[j],Group=cohort,Configuration=cfg,Run=run,Training_n=length(train),Female=sum(md$Sex=='Female'),Male=sum(md$Sex=='Male'),Panel_genes=length(genes),Attempted_covariates=paste(attempted,collapse=';'),Retained_covariates=paste(actual$Gene,collapse=';'),Fitted_object=p,Coefficient_file=coef_file,Reference_checkpoint=refs[[run]]$path,Background_genes=sum(bg$Eligible),Ranked_pool_genes=sum(bg$In_final_ranked_pool),Reference_center_scale_error=refs[[run]]$max_center_scale_difference,Threshold=1e-12)
  panels[[id]]<-list(fit=fit,genes=genes,background=bg$Gene[bg$Eligible],ranked_background=bg$Gene[bg$In_final_ranked_pool],metadata=md,expression=expr[,genes,drop=FALSE],reference_path=refs[[run]]$path)
  used<-unique(c(used,p,coef_file,refs[[run]]$path,outerpaths))
 }
}
all<-do.call(rbind,integrated);stopifnot(nrow(all)==161,length(unique(all$Gene))==56)
write.csv(all,file.path(out,'tables/final_panels_integrated_base.csv'),row.names=FALSE);write.csv(do.call(rbind,provenance),file.path(out,'tables/panel_provenance_manifest.csv'),row.names=FALSE)
used<-unique(c(used,raw$files,file.path(study,'project/Ind_traits.csv'),file.path(study,'project/SexBaseline_Paper1_DESeq2_T2/03_DESeq2_sex/03_contrast_tables/DESeq2_main_Male_vs_Female_design_Site_Sex_all_genes.csv'),file.path(code,'remaining_repairs/pathway_repair/historical_snapshot.rds'),file.path(code,'remaining_repairs/pathway_repair/config.rds'),file.path(study,'reporting_repair_2026-11-20/reports/panels/KEGG_hsa_snapshot.rds'),file.path(code,'remaining_repairs/checkpoint_jobs.R'),file.path(code,'stage4_preprocessing.R'),file.path(code,'remaining_repairs/pathway_jobs.R')))
write.csv(data.frame(Path=used,MD5=unname(tools::md5sum(used))),file.path(out,'tables/input_file_hashes.csv'),row.names=FALSE)
saveRDS(panels,file.path(out,'cache/verified_panels.rds'))
# Expression: reuse approved all-age DESeq2 table; new cohort-matched exploratory contrasts only.
full<-read.csv(file.path(study,'project/SexBaseline_Paper1_DESeq2_T2/03_DESeq2_sex/03_contrast_tables/DESeq2_main_Male_vs_Female_design_Site_Sex_all_genes.csv'),stringsAsFactors=FALSE)
expression<-list();suppressPackageStartupMessages(library(DESeq2))
for(cohort in c('all_age','adult','mature')){
 ids<-if(cohort=='all_age')panels[['final48_v2_T2']]$fit$training_samples else panels[[paste0(if(cohort=='adult')'adult24_local_v1' else 'mature37_v1','_T2')]]$fit$training_samples
 md<-meta[match(ids,meta$Sample),];md$Site<-droplevels(factor(md$Site));md$Sex<-factor(md$Sex,levels=c('Female','Male'));rownames(md)<-md$Sample;X<-model.matrix(~Site+Sex,md)
 b<-as.data.frame(table(md$Site,md$Sex));names(b)<-c('Site','Sex','N');b$Cohort<-cohort;balance[[cohort]]<-b
 designs[[cohort]]<-data.frame(Cohort=cohort,N=nrow(X),Columns=ncol(X),Rank=qr(X)$rank,Residual_df=nrow(X)-qr(X)$rank,Full_rank=qr(X)$rank==ncol(X),Condition_number=kappa(X),Design='~ Site + Sex',Contrast='Male versus Female')
 stopifnot(qr(X)$rank==ncol(X),nrow(X)-ncol(X)>2)
 cp<-file.path(out,'cache',paste0('expression_',cohort,'.rds'))
 if(cohort=='all_age'){res<-full;res$Expression_source<-'Approved all-age DESeq2 Site-adjusted sex contrast';res$New_calculation<-FALSE}else if(file.exists(cp)){res<-readRDS(cp)}else{
  cat('Fitting exploratory expression contrast:',cohort,'~ Site + Sex; full-rank design\n');flush.console()
  counts<-raw$counts[,ids,drop=FALSE];counts<-counts[rowSums(counts>=10)>=3,,drop=FALSE]
  dds<-DESeqDataSetFromMatrix(counts,md,~Site+Sex);dds<-DESeq(dds,quiet=TRUE,parallel=FALSE)
  z<-results(dds,contrast=c('Sex','Male','Female'));res<-data.frame(GeneID=rownames(z),as.data.frame(z),Beta_converged=mcols(dds)$betaConv)
  res$Expression_source<-paste('New exploratory cohort-specific DESeq2 Site-adjusted sex contrast:',cohort);res$New_calculation<-TRUE
  saveRDS(res,cp);capture.output(sessionInfo(),file=file.path(out,'logs',paste0('expression_',cohort,'_sessionInfo.txt')))
 }
 res$Cohort<-cohort;expression[[cohort]]<-res
 write.csv(res,file.path(out,'tables',paste0('expression_',cohort,'_all_tested_genes.csv')),row.names=FALSE)
}
write.csv(do.call(rbind,balance),file.path(out,'tables/site_sex_balance.csv'),row.names=FALSE);write.csv(do.call(rbind,designs),file.path(out,'tables/expression_design_estimability.csv'),row.names=FALSE)
for(nm in c('Expression_log2FC','Expression_SE','Expression_P','Expression_FDR'))all[[nm]]<-NA_real_
all$Expression_source<-NA_character_
for(id in names(panels)){
 cohort<-if(panels[[id]]$metadata$Sample[1] %in% character())'none' else if(length(panels[[id]]$fit$training_samples)==48)'all_age' else if(length(panels[[id]]$fit$training_samples)==24)'adult' else 'mature'
 ix<-which(all$Panel==id);r<-expression[[cohort]];ii<-match(all$Gene[ix],r$GeneID)
 all$Expression_log2FC[ix]<-r$log2FoldChange[ii];all$Expression_SE[ix]<-r$lfcSE[ii];all$Expression_P[ix]<-r$pvalue[ii];all$Expression_FDR[ix]<-r$padj[ii];all$Expression_source[ix]<-r$Expression_source[ii]
}
all$Expression_direction<-ifelse(is.na(all$Expression_log2FC),'Unavailable',ifelse(abs(all$Expression_log2FC)<.1,'Near zero (|log2FC|<0.1)',ifelse(all$Expression_log2FC>0,'Male higher','Female higher')))
write.csv(all,file.path(out,'tables/final_panels_expression_coefficients.csv'),row.names=FALSE)
cat('PROVENANCE COMPLETE: 10 final panels / 161 entries / 56 distinct genes\n')
