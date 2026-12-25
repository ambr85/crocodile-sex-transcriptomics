a<-commandArgs(TRUE);study<-normalizePath(a[1]);out<-normalizePath(a[2]);suppressPackageStartupMessages(library(AnnotationDbi));suppressPackageStartupMessages(library(org.Hs.eg.db));suppressPackageStartupMessages(library(GO.db))
panels<-readRDS(file.path(out,'cache/verified_panels.rds'));base<-read.csv(file.path(out,'tables/final_panels_expression_coefficients.csv'),stringsAsFactors=FALSE)
allgenes<-sort(unique(unlist(lapply(panels,function(p)c(p$background,p$ranked_background)))));org<-org.Hs.eg.db;valid<-intersect(allgenes,keys(org,keytype='SYMBOL'))
cat('Mapping',length(allgenes),'crocodilian symbols using exact human-symbol proxy matches\n');flush.console()
map<-unique(AnnotationDbi::select(org,keys=valid,keytype='SYMBOL',columns=c('ENTREZID','GENENAME')));names(map)[1]<-'Gene';map<-map[!is.na(map$ENTREZID),];nmap<-vapply(split(map$ENTREZID,map$Gene),function(z)length(unique(z)),integer(1));map$Human_IDs_for_symbol<-nmap[map$Gene];map$Ambiguous<-map$Human_IDs_for_symbol>1
mapping<-merge(data.frame(Gene=allgenes),map,by='Gene',all.x=TRUE);mapping$Mapping_status<-ifelse(is.na(mapping$ENTREZID),'Unmapped',ifelse(mapping$Ambiguous,'Ambiguous; excluded from primary ORA','Unambiguous symbol proxy'))
mapping$Original_crocodilian_identifier<-mapping$Gene;mapping$Stable_crocodilian_accession<-NA_character_;mapping$Method<-'Exact SYMBOL match in human org.Hs.eg.db; exploratory proxy, not validated orthology'
write.csv(mapping,file.path(out,'tables/gene_mapping_audit.csv'),row.names=FALSE)
accepted<-unique(map[!map$Ambiguous,c('Gene','ENTREZID')]);ids<-sort(unique(map$ENTREZID))
cat('Retrieving complete GO ancestor memberships for selected and background genes\n');flush.console()
goa<-unique(AnnotationDbi::select(org,keys=ids,keytype='ENTREZID',columns=c('GOALL','ONTOLOGYALL','EVIDENCEALL')));goa<-goa[!is.na(goa$GOALL),];names(goa)<-c('ENTREZID','GO_ID','Ontology','Evidence')
terms<-AnnotationDbi::select(GO.db,keys=unique(goa$GO_ID),keytype='GOID',columns='TERM');names(terms)<-c('GO_ID','Description');goa<-merge(goa,terms,by='GO_ID',all.x=TRUE)
write.csv(goa,file.path(out,'tables/all_background_GO_memberships.csv'),row.names=FALSE)
kfile<-file.path(study,'reporting_repair_2026-11-20/reports/panels/KEGG_hsa_snapshot.rds');k<-readRDS(kfile);kg<-unique(k$term2gene);names(kg)<-c('Pathway','ENTREZID');kn<-k$term2name;names(kn)<-c('Pathway','Description');kg<-merge(kg,kn,by='Pathway',all.x=TRUE)
write.csv(kg[kg$ENTREZID %in% ids,],file.path(out,'tables/all_background_KEGG_memberships.csv'),row.names=FALSE)
selected<-unique(base$Gene);ms<-mapping[mapping$Gene %in% selected,];go_selected<-merge(base[,c('Panel','Model','Group','Configuration','Gene')],ms[,c('Gene','ENTREZID','Mapping_status','Ambiguous')],by='Gene',all.x=TRUE)
selgo<-merge(go_selected,goa,by='ENTREZID',all.x=TRUE);selkg<-merge(go_selected,kg,by='ENTREZID',all.x=TRUE)
write.csv(selgo,file.path(out,'tables/final_panel_gene_GO_memberships_complete.csv'),row.names=FALSE);write.csv(selkg,file.path(out,'tables/final_panel_gene_KEGG_memberships_complete.csv'),row.names=FALSE)
# Direct evidence is recorded separately from inherited GO membership.
direct<-unique(AnnotationDbi::select(org,keys=unique(ms$ENTREZID[!is.na(ms$ENTREZID)]),keytype='ENTREZID',columns=c('GO','ONTOLOGY','EVIDENCE')));write.csv(direct,file.path(out,'tables/selected_gene_direct_GO_evidence.csv'),row.names=FALSE)
base$Human_Entrez<-vapply(base$Gene,function(g)paste(unique(ms$ENTREZID[ms$Gene==g & !is.na(ms$ENTREZID)]),collapse=';'),character(1));base$Mapping_confidence<-'Unambiguous human-symbol annotation proxy; orthology unvalidated'
base$KEGG_pathways<-vapply(base$Human_Entrez,function(id)paste(sort(unique(kg$Pathway[kg$ENTREZID==id])),collapse=';'),character(1))
for(ont in c('BP','MF','CC'))base[[paste0('GO_',ont,'_terms')]]<-vapply(base$Human_Entrez,function(id)length(unique(goa$GO_ID[goa$ENTREZID==id & goa$Ontology==ont])),integer(1))
write.csv(base,file.path(out,'tables/integrated_gene_expression_model_function.csv'),row.names=FALSE)
coverage<-list();enrichment<-list();ranked<-list();allsets<-list();go_uniq<-unique(goa[,c('GO_ID','Ontology','ENTREZID','Description')])
for(ont in c('BP','MF','CC')){
 d<-go_uniq[go_uniq$Ontology==ont,];allsets[[paste0('GO_',ont)]]<-list(sets=lapply(split(d$ENTREZID,d$GO_ID),unique),desc=setNames(d$Description,d$GO_ID))
}
allsets[['KEGG']]<-list(sets=lapply(split(kg$ENTREZID,kg$Pathway),unique),desc=setNames(kg$Description,kg$Pathway))
ora<-function(foreground,background,database,id,scope){
 dd<-allsets[[database]];U<-intersect(unique(background),unique(unlist(dd$sets,use.names=FALSE)));S<-intersect(unique(foreground),U);sizes<-vapply(dd$sets,function(z)length(intersect(z,U)),integer(1));keep<-sizes>=10 & sizes<=500
 sets<-dd$sets[keep];K<-sizes[keep];hit<-lapply(sets,function(z)intersect(S,z));H<-lengths(hit)
 p<-if(length(S))phyper(H-1,K,length(U)-K,length(S),lower.tail=FALSE)else rep(1,length(H));q<-p.adjust(p,'BH')
 result<-data.frame(Panel=id,Scope=scope,Database=database,Term=names(sets),Description=unname(dd$desc[names(sets)]),Supplied_background=length(unique(background)),Effective_annotated_background=length(U),Selected_annotated=length(S),Term_background=unname(K),Hits=H,P=p,FDR=q,Enrichment_ratio=if(length(S))H/length(S)/(K/length(U))else NA_real_,Contributing_Entrez=vapply(hit,paste,collapse=';',character(1)))
 result$Contributing_genes<-vapply(hit,function(z)paste(sort(unique(accepted$Gene[accepted$ENTREZID %in% z])),collapse=';'),character(1))
 result[order(result$FDR,result$P,result$Term),]
}
for(id in names(panels)){
 p<-panels[[id]];fg<-unique(accepted$ENTREZID[accepted$Gene %in% p$genes]);bg<-unique(accepted$ENTREZID[accepted$Gene %in% p$background]);bg_rank<-unique(accepted$ENTREZID[accepted$Gene %in% p$ranked_background]);stopifnot(all(fg %in% bg))
 cat('ORA',id,'selected',length(fg),'broad eligible background',length(bg),'\n');flush.console()
 dir<-file.path(out,'tables/enrichment',id);dir.create(dir,recursive=TRUE,showWarnings=FALSE)
 for(db in names(allsets)){
  z<-ora(fg,bg,db,id,'Primary: expressed genes passing hard exclusions before supervised nomination');write.csv(z,file.path(dir,paste0(db,'.csv')),row.names=FALSE)
  enrichment[[length(enrichment)+1]]<-data.frame(Panel=id,Database=db,Tested_terms=nrow(z),Significant_FDR005=sum(z$FDR<.05),Supplied_background=length(bg),Effective_background=z$Effective_annotated_background[1],Selected_annotated=z$Selected_annotated[1],Min_P=min(z$P),Min_FDR=min(z$FDR))
  if(db %in% c('GO_BP','KEGG')){zz<-ora(fg,bg_rank,db,id,'Sensitivity: sex-associated ranked candidate pool');write.csv(zz,file.path(dir,paste0(db,'_ranked_pool_sensitivity.csv')),row.names=FALSE)}
  annotated<-unique(unlist(allsets[[db]]$sets,use.names=FALSE));covered<-unique(accepted$Gene[accepted$Gene %in% p$genes & accepted$ENTREZID %in% annotated]);mapped<-unique(accepted$Gene[accepted$Gene %in% p$genes])
  coverage[[length(coverage)+1]]<-data.frame(Panel=id,Database=db,Panel_genes=length(p$genes),Unambiguously_mapped=length(mapped),With_annotation=length(covered),Mapped_without_annotation=length(setdiff(mapped,covered)),Unmapped_or_ambiguous=length(setdiff(p$genes,mapped)),Genes_without_annotation=paste(setdiff(p$genes,covered),collapse=';'))
 }
 # Complete pathway coverage ranking before display selection, independent of P values.
 for(path in sort(unique(kg$Pathway[kg$ENTREZID %in% fg]))){
  hit<-intersect(fg,kg$ENTREZID[kg$Pathway==path]);genes<-intersect(p$genes,accepted$Gene[accepted$ENTREZID %in% hit]);ranked[[length(ranked)+1]]<-data.frame(Panel=id,Pathway=path,Description=kn$Description[match(path,kn$Pathway)],Panel_gene_count=length(unique(genes)),Genes=paste(sort(unique(genes)),collapse=';'),Panel_size=length(p$genes),Annotation_method='Unambiguous human-symbol proxy; frozen KEGG snapshot')
 }
}
write.csv(do.call(rbind,enrichment),file.path(out,'tables/enrichment_summary.csv'),row.names=FALSE);write.csv(do.call(rbind,coverage),file.path(out,'tables/mapping_annotation_coverage.csv'),row.names=FALSE);write.csv(do.call(rbind,ranked),file.path(out,'tables/pathway_coverage_ranked.csv'),row.names=FALSE)
# Exact identities of the fourteen previously tested contexts.
prior<-file.path(study,'reporting_repair_2026-11-20/reports/panels');old<-list()
for(dir in list.dirs(prior,recursive=FALSE))for(db in c('GO_BP','KEGG')){
 f<-file.path(dir,paste0(db,'.csv'));if(!file.exists(f))next;d<-read.csv(f);old[[length(old)+1]]<-data.frame(Context=basename(dir),Scope=if(startsWith(basename(dir),'adult24_final_panel'))'Adult24 final fitted panel; ranked background'else 'Outer-fold selected-gene union; union background',Database=db,Terms=nrow(d),Significant_FDR005=sum(d$p.adjust<.05,na.rm=TRUE),Exact_new_primary_test=FALSE)
}
write.csv(do.call(rbind,old),file.path(out,'tables/prior_14_context_audit.csv'),row.names=FALSE)
versions<-data.frame(Package=c('org.Hs.eg.db','GO.db','AnnotationDbi'),Version=sapply(c('org.Hs.eg.db','GO.db','AnnotationDbi'),function(x)as.character(packageVersion(x))))
write.csv(versions,file.path(out,'tables/annotation_versions.csv'),row.names=FALSE);write.csv(AnnotationDbi::metadata(org),file.path(out,'tables/human_annotation_database_metadata.csv'),row.names=FALSE)
writeLines(c(paste('KEGG snapshot original retrieval:',k$retrieved),paste('Snapshot MD5:',unname(tools::md5sum(kfile))),'No new mapping/annotation database downloaded; KEGG map graphics, if retrieved, carry a separate date.'),file.path(out,'logs/annotation_provenance.txt'))
saveRDS(list(go=go_uniq,kegg=kg,mapping=accepted,panels=panels),file.path(out,'cache/annotations.rds'));capture.output(sessionInfo(),file=file.path(out,'logs/annotation_sessionInfo.txt'))
cat('ANNOTATION AND ENRICHMENT COMPLETE\n')
