# Missing Adult24 enrichment, with explicit CV-union versus final-panel backgrounds.
# Reuse unchanged historical contexts; update their selection frequencies only.
a<-commandArgs(TRUE);study<-normalizePath(a[1]);out<-normalizePath(a[2]);script<-sub('^--file=','',commandArgs()[startsWith(commandArgs(),'--file=')][1])
suppressPackageStartupMessages(library(clusterProfiler));suppressPackageStartupMessages(library(org.Hs.eg.db));stopifnot(requireNamespace('jsonlite',quietly=TRUE))
org<-org.Hs.eg.db;original<-file.path(study,'reports/panels');report<-file.path(out,'reports/panels');dir.create(report,recursive=TRUE,showWarnings=FALSE)
kp<-file.path(original,'KEGG_hsa_snapshot.rds');stopifnot(file.exists(kp));k<-readRDS(kp);file.copy(kp,file.path(report,basename(kp)),overwrite=TRUE)
# Existing non-Adult24 ORA inputs have unchanged selected unions and eligibility backgrounds.
for(d in list.dirs(original,recursive=FALSE))if(!startsWith(basename(d),'adult24_')){
 target<-file.path(report,basename(d));dir.create(target,showWarnings=FALSE)
 for(p in list.files(d,full.names=TRUE))if(file.info(p)$isdir==FALSE)file.copy(p,file.path(target,basename(p)),overwrite=TRUE)
 run<-sub('_T[23]$','',basename(d));t<-sub('^.*_(T[23])$','\\1',basename(d));membership<-read.csv(file.path(out,'runs',run,'gene_membership.csv'),stringsAsFactors=FALSE)
 genes<-unique(membership$Gene[membership$Trial==t]);old<-read.csv(file.path(study,'runs',run,'gene_membership.csv'),stringsAsFactors=FALSE)
 stopifnot(setequal(genes,old$Gene[old$Trial==t]))
 stopifnot(identical(unname(tools::md5sum(file.path(out,'runs',run,'eligible_genes.csv'))),unname(tools::md5sum(file.path(study,'runs',run,'eligible_genes.csv')))))
 counts<-sort(table(membership$Gene[membership$Trial==t]),decreasing=TRUE);write.csv(data.frame(Gene=names(counts),Selected_fits=as.integer(counts)),file.path(target,'selection_frequency.csv'),row.names=FALSE)
 writeLines('GO/KEGG/module ORA retained from the original Linux report: selected gene union and eligibility file are unchanged. Selection frequencies refreshed after numerical-zero cleanup. Original report environment is recorded separately.',file.path(target,'PROVENANCE.txt'))
}
ad<-file.path(out,'runs/adult24_local_v1');m<-read.csv(file.path(ad,'gene_membership.csv'),stringsAsFactors=FALSE);fg<-read.csv(file.path(ad,'final_model_genes.csv'),stringsAsFactors=FALSE)
summaries<-list();elapsed_rows<-list()
contexts<-list()
for(t in c('T2','T3')){
 contexts[[paste0('adult24_local_v1_',t)]]<-list(trial=t,scope='cross_validation_gene_union',genes=unique(m$Gene[m$Trial==t]),membership=m[m$Trial==t,],universe_file=file.path(ad,'eligible_genes.csv'))
 contexts[[paste0('adult24_final_panel_',t)]]<-list(trial=t,scope='final_24_animal_panel',genes=unique(fg$Gene[fg$Trial==t]),membership=fg[fg$Trial==t,],universe_file=file.path(ad,'final_eligible_genes.csv'))
}
for(context in names(contexts)){
 z<-contexts[[context]];u<-read.csv(z$universe_file,stringsAsFactors=FALSE);universe<-unique(u$Gene[u$Trial==z$trial]);genes<-z$genes
 stopifnot(!any(startsWith(genes,'COV_')),all(genes %in% universe),!anyDuplicated(genes),!anyDuplicated(universe))
 if(z$trial=='T3')stopifnot(!'ZP1' %in% c(genes,universe))
 target<-file.path(report,context);dir.create(target,showWarnings=FALSE)
 signature<-list(scope=z$scope,genes=sort(genes),universe=sort(universe),kegg_md5=unname(tools::md5sum(kp)),script_md5=unname(tools::md5sum(script)),packages=sapply(c('clusterProfiler','org.Hs.eg.db','GO.db','AnnotationDbi'),function(p)as.character(packageVersion(p))))
 cp<-file.path(target,'context_checkpoint.rds')
 if(file.exists(cp)){
  old<-readRDS(cp)
  if(identical(old$signature,signature)&&all(file.exists(file.path(target,c('GO_BP.csv','KEGG.csv','human_proxy_annotations.csv','mapped_eligibility_background.csv','final_network_module_ORA.csv'))))){summaries[[context]]<-old$summary;cat('REUSED verified context',context,'\n');next}
 }
 start<-proc.time()[['elapsed']];cat('ENRICHMENT START',context,length(genes),'selected /',length(universe),'eligible genes\n');flush.console()
 map<-suppressMessages(bitr(genes,fromType='SYMBOL',toType=c('ENTREZID','GENENAME'),OrgDb=org));bg<-suppressMessages(bitr(universe,fromType='SYMBOL',toType='ENTREZID',OrgDb=org))
 stopifnot(all(unique(map$ENTREZID) %in% unique(bg$ENTREZID)))
 write.csv(map,file.path(target,'human_proxy_annotations.csv'),row.names=FALSE);write.csv(bg,file.path(target,'mapped_eligibility_background.csv'),row.names=FALSE)
 write.csv(data.frame(Gene=genes),file.path(target,'selected_genes.csv'),row.names=FALSE);write.csv(data.frame(Gene=universe),file.path(target,'eligible_gene_universe.csv'),row.names=FALSE)
 write.csv(data.frame(Gene=setdiff(genes,map$SYMBOL)),file.path(target,'unmapped_selected_genes.csv'),row.names=FALSE);write.csv(data.frame(Gene=setdiff(universe,bg$SYMBOL)),file.path(target,'unmapped_background_genes.csv'),row.names=FALSE)
 counts<-sort(table(z$membership$Gene),decreasing=TRUE);write.csv(data.frame(Gene=names(counts),Selected_fits=as.integer(counts)),file.path(target,'selection_frequency.csv'),row.names=FALSE)
 go<-enrichGO(unique(map$ENTREZID),OrgDb=org,keyType='ENTREZID',ont='BP',universe=unique(bg$ENTREZID),pAdjustMethod='BH',pvalueCutoff=1,qvalueCutoff=1)
 kg<-enricher(unique(map$ENTREZID),universe=unique(bg$ENTREZID),TERM2GENE=k$term2gene,TERM2NAME=k$term2name,pAdjustMethod='BH',pvalueCutoff=1,qvalueCutoff=1)
 write.csv(as.data.frame(go),file.path(target,'GO_BP.csv'),row.names=FALSE);write.csv(as.data.frame(kg),file.path(target,'KEGG.csv'),row.names=FALSE)
 saveRDS(list(GO=go,KEGG=kg),file.path(target,'enrichment_objects.rds'))
 # Descriptive panel-to-final-network context; never fed back into model selection.
 net<-read.csv(file.path(ad,paste0('final_network_',z$trial,'.csv')),stringsAsFactors=FALSE);stopifnot(!anyDuplicated(net$Gene));net<-net[net$Gene %in% universe,,drop=FALSE]
 sel<-intersect(genes,net$Gene);N<-nrow(net);K<-length(sel);stopifnot(N>0,K>0)
 mod<-do.call(rbind,lapply(unique(net$Module),function(module){s<-net[net$Module==module,,drop=FALSE];size<-nrow(s);hits<-sum(s$Gene %in% sel);data.frame(Module=module,Background_genes=size,Selected_genes=hits,P=phyper(hits-1,size,N-size,K,lower.tail=FALSE),Unassigned=if('ModuleLabel' %in% names(s))all(s$ModuleLabel==0)else module %in% c('ME0','grey'))}))
 mod$FDR<-p.adjust(mod$P,'BH');write.csv(mod,file.path(target,'final_network_module_ORA.csv'),row.names=FALSE)
 g<-as.data.frame(go);q<-as.data.frame(kg);summary<-data.frame(Context=context,Scope=z$scope,Genes=length(genes),Mapped=length(unique(map$SYMBOL)),Background=length(universe),Mapped_background=length(unique(bg$ENTREZID)),Unmapped_selected=length(setdiff(genes,map$SYMBOL)),Unmapped_background=length(setdiff(universe,bg$SYMBOL)),GO_annotated_background=length(go@universe),KEGG_annotated_background=length(kg@universe),GO_tested=nrow(g),GO_FDR_005=sum(g$p.adjust<.05,na.rm=TRUE),KEGG_tested=nrow(q),KEGG_FDR_005=sum(q$p.adjust<.05,na.rm=TRUE),Network_background=N,Network_selected=K)
 summaries[[context]]<-summary;write.csv(summary,file.path(target,'context_summary.csv'),row.names=FALSE)
 writeLines(c(paste('Scope:',z$scope),'Exploratory human-proxy functional annotation; not crocodile functional validation.','Cross-validation unions summarize dependent fits; enrichment p-values are descriptive.','The final-panel context uses the final 24-animal ranking background; it is distinct from the cross-validation union.','Final-network context intersects selected and eligible genes with the saved all-24 network.','Unassigned network genes are flagged and must not be described as a biological module.','BH adjusted p-values are reported within each context, not jointly across all study contexts.'),file.path(target,'INTERPRETATION.txt'))
 saveRDS(list(signature=signature,summary=summary),cp)
 elapsed_rows[[context]]<-data.frame(Context=context,Seconds=proc.time()[['elapsed']]-start)
 cat('ENRICHMENT COMPLETE',context,'GO FDR<0.05:',summary$GO_FDR_005,'KEGG:',summary$KEGG_FDR_005,'\n');flush.console()
}
write.csv(do.call(rbind,summaries),file.path(report,'adult24_enrichment_summary.csv'),row.names=FALSE)
if(length(elapsed_rows))write.csv(do.call(rbind,elapsed_rows),file.path(report,'enrichment_timings.csv'),row.names=FALSE)
file.copy(file.path(original,'sessionInfo.txt'),file.path(report,'original_Linux_sessionInfo.txt'),overwrite=TRUE)
capture.output(sessionInfo(),file=file.path(report,'repaired_Mac_sessionInfo.txt'))
# Environment compatibility control: compare an unchanged existing GO context.
control<-file.path(out,'runs/captive_loo_local_v1');d<-read.csv(file.path(control,'gene_membership.csv'));u<-read.csv(file.path(control,'eligible_genes.csv'));genes<-unique(d$Gene[d$Trial=='T2']);bggenes<-unique(u$Gene[u$Trial=='T2'])
mp<-suppressMessages(bitr(genes,fromType='SYMBOL',toType='ENTREZID',OrgDb=org));bm<-suppressMessages(bitr(bggenes,fromType='SYMBOL',toType='ENTREZID',OrgDb=org));now<-as.data.frame(enrichGO(unique(mp$ENTREZID),OrgDb=org,keyType='ENTREZID',ont='BP',universe=unique(bm$ENTREZID),pAdjustMethod='BH',pvalueCutoff=1,qvalueCutoff=1));old<-read.csv(file.path(original,'captive_loo_local_v1_T2/GO_BP.csv'))
stopifnot(setequal(now$ID,old$ID));old<-old[match(now$ID,old$ID),];delta<-max(abs(now$p.adjust-old$p.adjust),abs(now$pvalue-old$pvalue));stopifnot(delta<1e-12)
write.csv(data.frame(Context='captive_loo_local_v1_T2',Terms=nrow(now),Max_absolute_P_or_FDR_difference=delta,Pass=delta<1e-12),file.path(report,'annotation_environment_control.csv'),row.names=FALSE)
cat('FUNCTIONAL REPORT COMPLETE; original-context environment control passed\n')
