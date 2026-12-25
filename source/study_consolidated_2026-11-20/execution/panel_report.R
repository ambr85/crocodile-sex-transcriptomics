#!/usr/bin/env Rscript
# Exploratory annotation/ORA of corrected panels, with explicit eligibility backgrounds.
a<-commandArgs(TRUE);arg<-function(k,d=''){x<-a[startsWith(a,paste0('--',k,'='))];if(length(x))sub(paste0('^--',k,'='),'',x[1])else d}
runs<-normalizePath(arg('runs'));out<-arg('out');dir.create(out,recursive=TRUE,showWarnings=FALSE)
stopifnot(requireNamespace('clusterProfiler',quietly=TRUE),requireNamespace('org.Hs.eg.db',quietly=TRUE))
org<-get('org.Hs.eg.db',asNamespace('org.Hs.eg.db'));rows<-list()
for(dir in list.dirs(runs,recursive=FALSE)){
 p<-file.path(dir,'gene_membership.csv');u<-file.path(dir,'eligible_genes.csv');if(!file.exists(p))next
 d<-read.csv(p,stringsAsFactors=FALSE);if(!'Trial' %in% names(d))next # juvenile fixed lists summarized separately; ORA is not genome-wide discovery.
 for(t in unique(d$Trial)){
  genes<-unique(d$Gene[d$Trial==t & !startsWith(d$Gene,'COV_')]);if(!length(genes))next
  context<-paste(basename(dir),t,sep='_');dest<-file.path(out,context);dir.create(dest,showWarnings=FALSE)
  map<-suppressMessages(clusterProfiler::bitr(genes,fromType='SYMBOL',toType=c('ENTREZID','GENENAME'),OrgDb=org));write.csv(map,file.path(dest,'human_proxy_annotations.csv'),row.names=FALSE)
  counts<-sort(table(d$Gene[d$Trial==t]),decreasing=TRUE);write.csv(data.frame(Gene=names(counts),Selected_fits=as.integer(counts)),file.path(dest,'selection_frequency.csv'),row.names=FALSE)
  if(!file.exists(u)){writeLines('Eligibility background unavailable: ORA omitted.',file.path(dest,'ORA_NOT_RUN.txt'));next}
  universe<-read.csv(u,stringsAsFactors=FALSE);universe<-unique(universe$Gene[universe$Trial==t]);universe<-universe[!startsWith(universe,'COV_')]
  bg<-suppressMessages(clusterProfiler::bitr(universe,fromType='SYMBOL',toType='ENTREZID',OrgDb=org))
  write.csv(bg,file.path(dest,'mapped_eligibility_background.csv'),row.names=FALSE)
  go<-clusterProfiler::enrichGO(unique(map$ENTREZID),OrgDb=org,keyType='ENTREZID',ont='BP',universe=unique(bg$ENTREZID),pAdjustMethod='BH',pvalueCutoff=1,qvalueCutoff=1)
  write.csv(as.data.frame(go),file.path(dest,'GO_BP.csv'),row.names=FALSE)
  kp<-file.path(out,'KEGG_hsa_snapshot.rds')
  if(!file.exists(kp)&&'--download-kegg' %in% a){
   stopifnot(requireNamespace('KEGGREST',quietly=TRUE));links<-KEGGREST::keggLink('pathway','hsa');terms<-KEGGREST::keggList('pathway','hsa')
   saveRDS(list(retrieved=as.character(Sys.time()),term2gene=data.frame(term=sub('path:','',unname(links)),gene=sub('hsa:','',names(links))),term2name=data.frame(term=sub('path:','',names(terms)),name=unname(terms))),kp)
  }
  if(file.exists(kp)){k<-readRDS(kp);en<-clusterProfiler::enricher(unique(map$ENTREZID),universe=unique(bg$ENTREZID),TERM2GENE=k$term2gene,TERM2NAME=k$term2name,pvalueCutoff=1,qvalueCutoff=1);write.csv(as.data.frame(en),file.path(dest,'KEGG.csv'),row.names=FALSE)}else writeLines('KEGG not run: enable one-time download or provide snapshot.',file.path(dest,'KEGG_NOT_RUN.txt'))
  network<-file.path(dir,paste0('final_network_',t,'.csv'))
  if(file.exists(network)){
   net<-read.csv(network,stringsAsFactors=FALSE);stopifnot(all(c('Gene','Module') %in% names(net)))
   net<-net[net$Gene %in% universe,,drop=FALSE];sel<-intersect(genes,net$Gene);N<-nrow(net);K<-length(sel)
   mod<-do.call(rbind,lapply(unique(net$Module),function(m){size<-sum(net$Module==m);hits<-sum(net$Gene[net$Module==m] %in% sel);data.frame(Module=m,Background_genes=size,Selected_genes=hits,P=phyper(hits-1,size,N-size,K,lower.tail=FALSE))}))
   mod$FDR<-p.adjust(mod$P,'BH');write.csv(mod,file.path(dest,'final_network_module_ORA.csv'),row.names=FALSE)
  }
  rows[[length(rows)+1]]<-data.frame(Context=context,Genes=length(genes),Mapped=length(unique(map$SYMBOL)),Background=length(universe))
 }
}
write.csv(do.call(rbind,rows),file.path(out,'panel_summary.csv'),row.names=FALSE)
writeLines(c('Exploratory cross-species annotation; no direct functional validation.',
 'Gene union and eligibility-union backgrounds summarize dependent cross-validation fits; p-values are descriptive.',
 'Different cohort backgrounds preclude direct comparison of enrichment significance as evidence of biological differences.',
 'Juvenile fixed adult-derived candidate models are not de novo juvenile discovery; original Section 3.5 claims cannot be retained unchanged.',
 'Module ORA maps the corrected panel union to its final training-cohort network using intersected eligible background; it is descriptive and does not recreate original fixed-network module claims.'),file.path(out,'INTERPRETATION.txt'))
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
