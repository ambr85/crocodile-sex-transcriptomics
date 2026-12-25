#!/usr/bin/env Rscript
script<-sub('^--file=','',commandArgs()[startsWith(commandArgs(),'--file=')][1]);here<-dirname(normalizePath(script));parent<-dirname(here);root<-normalizePath(file.path(parent,'..','..'))
source(file.path(here,'checkpoint_jobs.R'));source(file.path(here,'pathway_jobs.R'))
out<-file.path(here,'pathway_repair');dir.create(out,showWarnings=FALSE)
ss<-file.path(root,'SexBaseline_Paper1_DESeq2_T2/T2_05_ssGSEA_category_context.R')
ml<-file.path(root,'SexBaseline_Paper1_DESeq2_T2/T2_06_nested_ML_sex_panel.R')
e<-new.env(parent=baseenv())
for(path in c(ss,ml))for(z in parse(path))if(is.call(z)&&identical(z[[1]],as.name('<-'))&&is.symbol(z[[2]])&&
 as.character(z[[2]]) %in% c('category_patterns','min_gene_set_size','max_gene_set_size','max_gene_sets_per_category','unwanted_core_keywords'))eval(z,e)
config<-list(min_size=e$min_gene_set_size,max_size=e$max_gene_set_size,max_per_category=e$max_gene_sets_per_category,
 target_size=40L,unwanted_keywords=e$unwanted_core_keywords)
cache<-file.path(tools::R_user_dir('msigdbr','cache'),'msigdb.2025.1.Hs.rds')
stopifnot(file.exists(cache),unname(tools::md5sum(cache))=='d898c396b109d61ef9b20b0632f0bfa7')
snapshot_path<-file.path(out,'historical_snapshot.rds')
catalog_path<-file.path(root,'SexBaseline_Paper1_DESeq2_T2/06_ssGSEA_category_context/02_gene_sets/MSigDB_gene_set_filtering_all_candidates.csv')
if(file.exists(snapshot_path)){
 snapshot<-readRDS(snapshot_path)
 stopifnot(identical(snapshot$provenance$cached_md5,unname(tools::md5sum(cache))),
  identical(snapshot$provenance$inputs,tools::md5sum(c(ss,ml,catalog_path))))
 message('Reusing verified historical annotation snapshot')
}else{
message('Recovering pinned MSigDB 2025.1.Hs from local cache')
raw<-readRDS(cache)
d<-unique(data.frame(gs_name=raw$gs_name,gs_description=raw$gs_description,gene_symbol=raw$db_gene_symbol,stringsAsFactors=FALSE))
rm(raw);gc();d<-d[!is.na(d$gs_name)&nzchar(d$gs_name)&!is.na(d$gene_symbol)&nzchar(d$gene_symbol),]
d$gs_description[is.na(d$gs_description)]<-''
text<-tolower(paste(d$gs_name,d$gs_description))
membership<-do.call(rbind,lapply(names(e$category_patterns),function(cat){
 x<-d[grepl(e$category_patterns[[cat]],text,perl=TRUE),];x$Category<-cat;x$GeneSetName<-paste(cat,x$gs_name,sep='__');x
}))
membership<-unique(membership[,c('Category','GeneSetName','gs_name','gs_description','gene_symbol')]);rownames(membership)<-NULL
catalog_path<-file.path(root,'SexBaseline_Paper1_DESeq2_T2/06_ssGSEA_category_context/02_gene_sets/MSigDB_gene_set_filtering_all_candidates.csv')
catalog<-read.csv(catalog_path,stringsAsFactors=FALSE)
snapshot<-list(membership=membership,catalog=catalog,provenance=list(database_id='MSigDB_2025.1.Hs',
 cached_file=cache,cached_md5=unname(tools::md5sum(cache)),original_msigdbr='25.1.1',
 inputs=tools::md5sum(c(ss,ml,catalog_path)),note='Full candidate membership; no new database download'))
}
repair_validate_pathways(snapshot)
# Reproduce the historical set contents on its original gene universe before training-only use.
original<-readRDS(file.path(root,'SexBaseline_Paper1_DESeq2_T2/06_ssGSEA_category_context/07_objects/T2_05_ssGSEA_category_context_complete_object.rds'))
replay<-repair_select_pathways(snapshot,colnames(original$expression_samples_x_genes),config)
stopifnot(setequal(names(replay$gene_sets),names(original$gene_sets)))
for(n in names(original$gene_sets))stopifnot(setequal(replay$gene_sets[[n]],original$gene_sets[[n]]))
if(!file.exists(snapshot_path))repair_atomic(snapshot,snapshot_path)
config_path<-file.path(out,'config.rds')
if(file.exists(config_path))stopifnot(identical(readRDS(config_path),config))else repair_atomic(config,config_path)
writeLines(sprintf('PASS: full historical catalog recovered; all %d original gene sets and memberships replay exactly',length(original$gene_sets)),file.path(out,'historical_replay.txt'))
# Predictive pilot references only: never the all-48 discovery reference.
m<-readRDS(file.path(parent,'stage4_preprocessing/manifest.rds'))
keys<-names(m$plans)[vapply(m$plans,function(p)p$role=='prediction_train_only',logical(1))]
universes<-setNames(lapply(keys,function(k){z<-readRDS(file.path(parent,'stage4_preprocessing',paste0(k,'.rds')));stopifnot(length(z$training_samples)<48);z$reference$genes}),keys)
repair_atomic(list(kind='pathway',snapshot_path=file.path(out,'historical_snapshot.rds'),universes=universes,config=config,
 cache_dir=file.path(out,'cache'),status_dir=file.path(out,'status')),file.path(out,'plan.rds'))
results<-repair_pathway_jobs(universes,snapshot,config,file.path(out,'cache'),file.path(out,'status'),workers=2L)
summary<-lapply(results,function(r){v<-repair_read_checkpoint(r$path)$value
 data.frame(Reference=r$id,SelectedSets=length(v$gene_sets),ExcludedGenes=length(v$unwanted_genes),
 TrainingGeneHash=v$training_genes_hash,Checkpoint=r$path)})
write.csv(do.call(rbind,summary),file.path(out,'training_pathway_summary.csv'),row.names=FALSE)
cat('PASS: pathway repair completed for',length(results),'pilot training references; no all-48 processing\n')
