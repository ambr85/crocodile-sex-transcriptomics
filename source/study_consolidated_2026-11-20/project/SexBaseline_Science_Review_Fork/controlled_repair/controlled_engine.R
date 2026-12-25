# Stage 1: isolate supervised discovery refitting, conditional on the original
# shared expression matrix, network and (optionally) sPLS-DA complexity settings.
# This diagnostic is NOT a fully independent end-to-end validation.
load_original_functions <- function(path,parameters) {
  env <- new.env(parent=globalenv())
  ast <- parse(path)
  for (node in ast) {
    if (is.call(node) && identical(node[[1]],as.name('<-')) &&
        is.symbol(node[[2]]) && is.call(node[[3]]) &&
        identical(node[[3]][[1]],as.name('function'))) eval(node,env)
  }
  list2env(parameters,env)
  env
}
controlled_load <- function(root) {
  files <- c(
    T2_script=file.path(root,'SexBaseline_Paper1_DESeq2_T2/T2_06_nested_ML_sex_panel.R'),
    T3_script=file.path(root,'SexBaseline_Paper1_Trial3/T3_05_nested_ML_sex_panel_without_ZP1.R'),
    T2_object=file.path(root,'SexBaseline_Paper1_DESeq2_T2/07_T2_06_nested_ML_sex_panel/09_objects/T2_06_nested_ML_sex_panel_complete_object.rds'),
    T3_object=file.path(root,'SexBaseline_Paper1_Trial3/05_glmnet_without_ZP1/10_objects/T3_05_nested_ML_sex_panel_without_ZP1_complete_object.rds'),
    network=file.path(root,'SexBaseline_Paper1_DESeq2_T2/05_WGCNA_sex_axis_ALLGENES/08_objects/T2_04_WGCNA_ALLGENES_SINGLEBLOCK_complete_object.rds'),
    annotation=file.path(root,'SexBaseline_Paper1_DESeq2_T2/06_ssGSEA_category_context/07_objects/T2_05_ssGSEA_category_context_complete_object.rds'),
    T3_axis=file.path(root,'SexBaseline_Paper1_Trial3/02_sPLSDA_without_ZP1/03_objects/T3_02_sPLSDA_without_ZP1_complete_object.rds'))
  original <- lapply(files[c('T2_object','T3_object')],readRDS);names(original)<-c('T2','T3')
  network <- readRDS(files['network']); ax3<-readRDS(files['T3_axis'])
  ann <- readRDS(files['annotation'])
  # Original annotation/keyword rule is frozen in both comparison arms.
  ast <- parse(files['T2_script'])
  keyword <- Filter(function(z) is.call(z) && identical(z[[1]],as.name('<-')) &&
                    identical(z[[2]],as.name('unwanted_core_keywords')),as.list(ast))
  keywords<-eval(keyword[[1]][[3]])
  sets<-if(!is.null(ann$selected_gene_sets)) ann$selected_gene_sets else ann$gene_sets
  sm<-if(!is.null(ann$pathway_gene_set_metadata)) ann$pathway_gene_set_metadata else ann$gene_set_metadata
  stopifnot(!is.null(sets),!is.null(sm),all(c('GeneSetName','gs_name') %in% names(sm)))
  if(!'gs_description' %in% names(sm)) sm$gs_description<-''
  unwanted_sets<-sm$GeneSetName[grepl(paste(keywords,collapse='|'),tolower(paste(sm$GeneSetName,sm$gs_name,sm$gs_description)))]
  unwanted<-unique(unlist(sets[intersect(unwanted_sets,names(sets))],use.names=FALSE))
  # Keep the original column ordering and metadata ordering for replay fidelity.
  get_keep <- function(z) {
    for(n in c('final_splsda_model','final_model','model','splsda_model'))
      if(!is.null(z[[n]]$keepX)) return(z[[n]]$keepX)
    if(!is.null(z$chosen_keepX)) return(z$chosen_keepX)
    stop('Could not recover original T3 sPLS-DA complexity')
  }
  keep<-list(T2=network$splsda_model$keepX,T3=get_keep(ax3))
  environments<-lapply(c('T2','T3'),function(t) {
    e<-load_original_functions(files[paste0(t,'_script')],original[[t]]$parameters)
    e$candidate_source_table<-original[[t]]$candidate_source_table
    e$forbidden_gene_ids<-if(t=='T3') 'ZP1' else character()
    e
  });names(environments)<-c('T2','T3')
  # Avoid retaining the large network/TOM object in memory.
  list(original=original,env=environments,keep=keep,files=files,
    assignments=network$module_assignments,eigengenes=as.matrix(network$module_eigengenes),
    network_parameters=network$parameters,unwanted=unwanted)
}

# Refit only the sPLS-DA components, panel membership and sex-axis module choice.
# Inputs are TRAINING samples only. No held-out outcome or score enters this call.
controlled_discovery <- function(ctx,trial,x,meta,seed) {
  e<-ctx$env[[trial]]
  sd<-apply(x,2,stats::sd);x<-x[,is.finite(sd)&sd>0,drop=FALSE]
  if(trial=='T3') x<-x[,!e$clean_gene_id(colnames(x)) %in% 'ZP1',drop=FALSE]
  # T3 original script explicitly scaled before splsda; preserve that operation.
  X<-if(trial=='T3') scale(x) else x
  set.seed(seed)
  fit<-mixOmics::splsda(X=X,Y=factor(meta$Sex,levels=c('Female','Male')),
                       ncomp=2,keepX=ctx$keep[[trial]])
  loadings<-fit$loadings$X
  if(trial=='T2') {
    maxloading<-apply(abs(loadings),1,max)
    panel<-names(sort(maxloading[maxloading>0],decreasing=TRUE))
  } else {
    panel<-unique(unlist(lapply(1:2,function(k) {
      v<-loadings[,k];names(sort(abs(v[v!=0]),decreasing=TRUE))
    }),use.names=FALSE))
  }
  if(trial=='T2') {
    # Original WGCNA rule: robust module-axis |r| >= .30, nominal p < .05.
    # Network itself remains fixed and is NOT described as independent validation.
    me<-ctx$eigengenes[meta$Sample,,drop=FALSE]
    cor<-WGCNA::bicorAndPvalue(me,fit$variates$X,maxPOutliers=ctx$network_parameters$max_p_outliers,
                             robustY=FALSE,use='pairwise.complete.obs')
    p<-if(!is.null(cor$p)) cor$p else cor$p.value
    if(is.null(p)) stop('Cannot recover bicor p-values')
    selected<-rownames(cor$bicor)[apply(abs(cor$bicor)>=ctx$network_parameters$candidate_abs_r_threshold &
                       p<ctx$network_parameters$candidate_p_threshold,1,function(z) any(z,na.rm=TRUE))]
    # Original ML code falls back to all non-grey modules if none qualify.
    if(!length(setdiff(selected,'ME0'))) selected<-unique(ctx$assignments$Module)
  } else {
    selected<-unique(ctx$assignments$Module[ctx$assignments$Gene %in% panel])
  }
  selected<-setdiff(selected,c('ME0','grey',NA_character_))
  modulegenes<-ctx$assignments$Gene[ctx$assignments$Module %in% selected]
  genes<-colnames(x)[e$clean_gene_id(colnames(x)) %in% e$clean_gene_id(c(panel,modulegenes))]
  if(e$remove_LOC_genes) genes<-genes[!grepl('^LOC',genes)]
  gene_key<-e$clean_gene_id(genes);panel_key<-e$clean_gene_id(panel)
  source<-data.frame(Gene=genes,CleanGene=gene_key,
    In_sPLSDA_all=gene_key %in% panel_key,
    In_sPLSDA_top25=gene_key %in% head(panel_key,25),
    In_sPLSDA_top10=gene_key %in% head(panel_key,10),
    In_unwanted_core_pathways=gene_key %in% e$clean_gene_id(ctx$unwanted),Is_ZP1=genes=='ZP1')
  source[[if(trial=='T2') 'In_WGCNA_candidate_modules' else 'In_WGCNA_represented_modules']]<-gene_key %in% e$clean_gene_id(modulegenes)
  idx<-match(source$Gene,ctx$assignments$Gene)
  source$Module<-ctx$assignments$Module[idx];source$ModuleColor<-ctx$assignments$ModuleColor[idx]
  updated<-meta;updated$comp1<-fit$variates$X[meta$Sample,1];updated$comp2<-fit$variates$X[meta$Sample,2]
  list(source=source,genes=genes,metadata=updated,panel=panel,modules=selected,
       axis=fit$variates$X,training_samples=meta$Sample,keepX=ctx$keep[[trial]])
}

controlled_fit <- function(ctx,trial,train,test,discovery=NULL,seed) {
  original<-ctx$original[[trial]];e<-ctx$env[[trial]]
  meta<-original$metadata_known; rownames(meta)<-meta$Sample
  trainmeta<-meta[train,,drop=FALSE]
  if(is.null(discovery)) {
    source<-original$candidate_source_table;genes<-original$candidate_universe
  } else {
    source<-discovery$source;genes<-discovery$genes;trainmeta<-discovery$metadata
  }
  e$candidate_source_table<-source
  metrics<-e$compute_training_fold_gene_metrics(genes,original$expression_known[train,,drop=FALSE],trainmeta)
  if(nrow(metrics)<2) stop('Too few genes after original filtering')
  selected<-head(metrics$Gene,e$preselect_n_genes)
  tr<-e$prepare_model_matrix(original$expression_known,trainmeta,selected,character(),list())
  te<-e$prepare_model_matrix(original$expression_known,meta[test,,drop=FALSE],selected,character(),list())
  model<-e$fit_glmnet_model(tr,trainmeta$Sex,seed)
  if(is.null(model)) stop('Original glmnet helper returned NULL')
  probability<-e$predict_glmnet_model(model,te)
  coef<-as.matrix(stats::coef(model$fit,s=model$lambda))
  features<-data.frame(Gene=rownames(coef),Coefficient=coef[,1])
  features<-features[features$Gene!='(Intercept)' & features$Coefficient!=0,,drop=FALSE]
  list(probability=probability,preselected=selected,nonzero=features,ranking=metrics,
       training_samples=train,lambda=model$lambda)
}
