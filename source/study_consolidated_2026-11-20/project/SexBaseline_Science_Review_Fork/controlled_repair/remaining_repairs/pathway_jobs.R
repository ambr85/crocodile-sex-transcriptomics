# Training-universe selection with the ORIGINAL availability/size/top-20 rule.
# Requires a complete, explicitly identified historical external snapshot.
repair_validate_pathways <- function(snapshot) {
 required<-c('Category','GeneSetName','gs_name','gs_description','gene_symbol')
 if(!is.list(snapshot)||is.null(snapshot$membership)||is.null(snapshot$catalog)||
    is.null(snapshot$provenance$database_id)||!nzchar(snapshot$provenance$database_id))
  stop('An identified complete pathway snapshot and candidate catalog are required')
 d<-snapshot$membership;c<-snapshot$catalog
 if(!all(required %in% names(d))||!all(c('Category','GeneSetName','n_genes_original') %in% names(c)))stop('Pathway snapshot schema mismatch')
 if(anyNA(d[,required])||anyNA(c[,c('Category','GeneSetName','n_genes_original')]))stop('Missing pathway annotation')
 key<-function(z)paste(z$Category,z$GeneSetName,sep='\r')
 if(anyDuplicated(key(c)))stop('Duplicate pathway catalog entries')
 n<-vapply(split(d$gene_symbol,key(d)),function(v)length(unique(v)),integer(1))
 if(!setequal(names(n),key(c))||any(unname(n[key(c)])!=c$n_genes_original))
  stop('Incomplete/mismatched pathway membership: selected historical sets alone are not a complete snapshot')
 invisible(TRUE)
}
repair_select_pathways <- function(snapshot,training_genes,config) {
 repair_validate_pathways(snapshot)
 d<-snapshot$membership;catalog<-snapshot$catalog
 genes<-unique(as.character(training_genes));groups<-split(seq_len(nrow(d)),paste(d$Category,d$GeneSetName,sep='\r'))
 rows<-lapply(groups,function(i){
  r<-d[i[1],c('Category','GeneSetName','gs_name','gs_description'),drop=FALSE]
  r$n_genes_original<-length(unique(d$gene_symbol[i]));r$n_genes_in_expression<-length(intersect(d$gene_symbol[i],genes));r
 })
 tab<-do.call(rbind,rows);tab$SizeDistanceFrom40<-abs(tab$n_genes_in_expression-config$target_size)
 tab$EligibleBySize<-tab$n_genes_in_expression>=config$min_size & tab$n_genes_in_expression<=config$max_size
 selected<-lapply(split(tab[tab$EligibleBySize,,drop=FALSE],tab$Category[tab$EligibleBySize]),function(z){
  z<-z[order(z$SizeDistanceFrom40,z$n_genes_in_expression,z$GeneSetName,method='radix'),,drop=FALSE]
  head(z,config$max_per_category)
 })
 selected<-do.call(rbind,selected)
 if(is.null(selected)||!nrow(selected))stop('No eligible training-only pathways')
 membership<-d[d$GeneSetName %in% selected$GeneSetName & d$gene_symbol %in% genes,,drop=FALSE]
 sets<-lapply(split(membership$gene_symbol,membership$GeneSetName),unique)
 text<-tolower(paste(selected$GeneSetName,selected$gs_name,selected$gs_description))
 unwanted<-if(length(config$unwanted_keywords))selected$GeneSetName[grepl(paste(config$unwanted_keywords,collapse='|'),text)]else character()
 list(selected=selected,gene_sets=sets,unwanted_genes=sort(unique(unlist(sets[intersect(unwanted,names(sets))],use.names=FALSE))),
  training_genes_hash=repair_hash(genes),database_id=snapshot$provenance$database_id,filtering=tab)
}
repair_pathway_jobs <- function(universes,snapshot,config,cache_dir,status_dir,workers=4L,heartbeat=5) {
 repair_validate_pathways(snapshot)
 if(is.null(names(universes))||anyDuplicated(names(universes)))stop('Named training universes required')
 stopifnot(config$min_size>=1,config$max_size>=config$min_size,config$max_per_category>=1)
 jobs<-lapply(names(universes),function(id)list(id=id,seed=1L,payload=list(genes=unique(universes[[id]]))))
 handler<-function(job,progress){progress('selecting training-only pathways');repair_select_pathways(snapshot,job$payload$genes,config)}
 context<-list(phase_label='pathway selection',snapshot=repair_hash(snapshot),config=config,
  methods=lapply(list(repair_select_pathways,repair_validate_pathways),function(f)deparse(body(f))))
 repair_run_jobs(jobs,handler,cache_dir,status_dir,context,workers,'light',heartbeat)
}
