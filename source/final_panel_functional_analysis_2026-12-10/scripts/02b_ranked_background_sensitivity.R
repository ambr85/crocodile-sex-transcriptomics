a<-commandArgs(TRUE);out<-normalizePath(a[1]);x<-readRDS(file.path(out,'cache/annotations.rds'));panels<-x$panels;accepted<-x$mapping;allsets<-list()
for(ont in c('BP','MF','CC')){d<-x$go[x$go$Ontology==ont,];allsets[[paste0('GO_',ont)]]<-list(sets=lapply(split(d$ENTREZID,d$GO_ID),unique),desc=setNames(d$Description,d$GO_ID))}
d<-x$kegg;allsets[['KEGG']]<-list(sets=lapply(split(d$ENTREZID,d$Pathway),unique),desc=setNames(d$Description,d$Pathway))
e<-parse(file.path(out,'scripts/02_annotation_enrichment.R'));take<-vapply(e,function(z)is.call(z)&&identical(z[[1]],as.name('<-'))&&identical(z[[2]],as.name('ora')),logical(1));stopifnot(sum(take)==1);eval(e[[which(take)]])
rows<-list()
for(id in names(panels))for(db in c('GO_MF','GO_CC')){
 p<-panels[[id]];fg<-unique(accepted$ENTREZID[accepted$Gene %in% p$genes]);bg<-unique(accepted$ENTREZID[accepted$Gene %in% p$ranked_background]);z<-ora(fg,bg,db,id,'Sensitivity: sex-associated ranked candidate pool')
 write.csv(z,file.path(out,'tables/enrichment',id,paste0(db,'_ranked_pool_sensitivity.csv')),row.names=FALSE)
 rows[[length(rows)+1]]<-data.frame(Panel=id,Database=db,Tested_terms=nrow(z),Significant_FDR005=sum(z$FDR<.05),Min_FDR=min(z$FDR))
}
write.csv(do.call(rbind,rows),file.path(out,'tables/ranked_background_sensitivity_summary.csv'),row.names=FALSE);print(do.call(rbind,rows))
