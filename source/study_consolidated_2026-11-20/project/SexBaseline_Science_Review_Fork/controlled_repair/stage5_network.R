# Rebuild network membership within exactly the same training boundary as preprocessing.
stage5_hash <- function(x) {
 f<-tempfile('stage5_',tmpdir=tempdir()) # COLAB PORT: was macOS-only '/private/tmp';on.exit(unlink(f));saveRDS(x,f,compress=FALSE)
 unname(tools::md5sum(f))
}
stage5_settings <- function(script) {
 wanted<-c('soft_power_candidates','soft_power_r2_target','minimum_mean_connectivity',
 'network_type','tom_type','cor_type','max_p_outliers','min_module_size','merge_cut_height','deep_split')
 ast<-parse(script);e<-new.env(parent=baseenv())
 for(z in ast)if(is.call(z)&&identical(z[[1]],as.name('<-'))&&is.symbol(z[[2]])&&as.character(z[[2]]) %in% wanted)eval(z,e)
 result<-mget(wanted,e,inherits=FALSE)
 result$random_seed<-54321L # Original installed blockwiseModules default; explicit for reproducibility.
 result
}
stage5_network_input <- function(cache) {
 tr<-cache$training_samples
 stopifnot(cache$role %in% c('prediction_train_only','discovery_only'),
 identical(cache$reference$training_samples,tr),!anyDuplicated(tr),!('ANIMAL_031_TOKEN' %in% tr))
 x<-cache$expression[tr,,drop=FALSE]
 keep<-apply(x,2,function(v)all(is.finite(v))&&is.finite(stats::mad(v))&&stats::mad(v)>0)
 x<-x[,keep,drop=FALSE];qc<-WGCNA::goodSamplesGenes(x,verbose=0)
 if(any(!qc$goodSamples))stop('Network QC would remove training animals: review required')
 x<-x[,qc$goodGenes,drop=FALSE]
 if(ncol(x)<30)stop('Too few eligible genes for original network recipe')
 x
}
stage5_fit_network <- function(cache,settings,choose_power,threads=1L) {
 # WGCNA internally resolves the string 'bicor' on the search path.
 suppressPackageStartupMessages(library(WGCNA))
 # Neither validation expression nor any outcome/metadata is supplied to WGCNA.
 x<-stage5_network_input(cache);start<-proc.time()[['elapsed']]
 warnings<-character()
 result<-withCallingHandlers({
  threshold<-WGCNA::pickSoftThreshold(x,powerVector=settings$soft_power_candidates,
   networkType=settings$network_type,corFnc=WGCNA::bicor,
   corOptions=list(use='pairwise.complete.obs',maxPOutliers=settings$max_p_outliers),verbose=1)
  power<-choose_power(threshold$fitIndices,r2_target=settings$soft_power_r2_target,
   min_mean_connectivity=settings$minimum_mean_connectivity)
  message('Training network: ',nrow(x),' animals, ',ncol(x),' genes, power ',power)
  net<-WGCNA::blockwiseModules(x,power=power,maxBlockSize=ncol(x),
   TOMType=settings$tom_type,minModuleSize=settings$min_module_size,
   mergeCutHeight=settings$merge_cut_height,numericLabels=TRUE,pamRespectsDendro=FALSE,
   deepSplit=settings$deep_split,networkType=settings$network_type,corType=settings$cor_type,
   maxPOutliers=settings$max_p_outliers,saveTOMs=FALSE,randomSeed=settings$random_seed,
   nThreads=as.integer(threads),verbose=2)
  stopifnot(length(net$blockGenes)==1,length(net$dendrograms)==1,
   identical(sort(net$blockGenes[[1]]),seq_len(ncol(x))),
   length(net$colors)==ncol(x),!anyNA(net$colors))
  labels<-as.integer(net$colors)
  assignments<-data.frame(Gene=colnames(x),ModuleLabel=labels,
   ModuleColor=WGCNA::labels2colors(labels),Module=paste0('ME',labels))
  me<-as.matrix(WGCNA::orderMEs(net$MEs))
  stopifnot(identical(rownames(me),rownames(x)),all(is.finite(me)),
   all(unique(assignments$Module) %in% colnames(me)))
  list(role=cache$role,training_samples=rownames(x),input_hash=stage5_hash(x),
   genes=colnames(x),assignments=assignments,eigengenes=me,power=power,
   power_fit=threshold$fitIndices,settings=settings,WGCNA=as.character(packageVersion('WGCNA')),
   dendrogram=net$dendrograms[[1]],elapsed_seconds=proc.time()[['elapsed']]-start)
 },warning=function(w){warnings<<-c(warnings,conditionMessage(w));message('Network warning: ',conditionMessage(w));invokeRestart('muffleWarning')})
 result$warnings<-unique(warnings);result
}
stage5_prediction_context <- function(ctx,trial,cache,network,training_samples) {
 local<-stage4_prediction_context(ctx,trial,cache,training_samples)
 if(network$role!='prediction_train_only'||!identical(network$training_samples,training_samples))
  stop('Network must be fitted on exactly these prediction-training animals')
 if(!identical(network$input_hash,stage5_hash(stage5_network_input(cache))))
  stop('Network belongs to different training expression values')
 local$assignments<-network$assignments;local$eigengenes<-network$eigengenes
 local$network_training_samples<-network$training_samples
 local$network_role<-network$role
 local
}
stage5_select <- function(ctx,trial,train,root,tuning_dir,seed,repeats=50L) {
 if(!identical(ctx$network_training_samples,train)||
    !identical(ctx$network_role,'prediction_train_only'))stop('A training-only network is required')
 stage4_select(ctx,trial,train,root,tuning_dir,seed,repeats)
}
stage5_inner_fit <- function(ctx,trial,cache,network,train,validation,root,tuning_dir,seed,cfg=stage3_config()) {
 local<-stage5_prediction_context(ctx,trial,cache,network,train)
 stage3_inner_fit(local,trial,train,validation,root,tuning_dir,seed,cfg,selector=stage5_select)
}
