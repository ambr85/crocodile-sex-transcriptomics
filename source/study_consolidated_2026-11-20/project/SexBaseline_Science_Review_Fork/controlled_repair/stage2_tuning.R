# Stage 2 adds training-only sPLS-DA panel-size tuning to the unchanged stage-1
# discovery/refit code. Shared expression/network and inner glmnet remain fixed.
stage2_config <- function(trial) {
  stopifnot(trial %in% c('T2','T3'))
  if(trial=='T2') list(grids=list(
    restricted_max50=c(5,10,15,20,25,30,40,50),
    restricted_max100=c(5,10,15,20,25,30,40,50,75,100)),
    distances=c('max.dist','centroids.dist','mahalanobis.dist'),
    seed=123L,compact_tolerance=.02) else list(
    grids=list(original_T3=seq(5,50,by=5)),distances='max.dist',
    # SHARED FOLDS (2026-11-07): T3 tuning uses T2's seed (was 260724L) so that,
    # given the same training animals, mixOmics draws the same tuning splits.
    seed=123L,compact_tolerance=NA_real_)
}

stage2_training_input <- function(ctx,trial,train) {
  o<-ctx$original[[trial]]
  if(anyDuplicated(train)||length(train)<10||'ANIMAL_031_TOKEN' %in% train) stop('Invalid training IDs')
  if(!all(train %in% o$metadata_known$Sample)) stop('Unknown training samples')
  x<-o$expression_known[train,,drop=FALSE]
  meta<-o$metadata_known[match(train,o$metadata_known$Sample),,drop=FALSE]
  stopifnot(identical(rownames(x),as.character(meta$Sample)))
  spread<-apply(x,2,stats::sd);x<-x[,is.finite(spread)&spread>0,drop=FALSE]
  if(trial=='T3') {
    x<-x[,!ctx$env[[trial]]$clean_gene_id(colnames(x)) %in% 'ZP1',drop=FALSE]
    x<-scale(x) # Preserve original T3 pre-tuning scaling; no new transformation.
  }
  y<-factor(meta$Sex,levels=c('Female','Male'))
  if(anyNA(y)||min(table(y))<5) stop('Original five-fold tuning needs >=5 animals per sex')
  list(X=x,Y=y,training_samples=train)
}

stage2_choose <- function(trial,summary,choices) {
  if(trial=='T3') return(list(grid='original_T3',keepX=choices[['original_T3']],
    reason='Original T3 tune.splsda choice.keepX'))
  finite<-is.finite(summary$BER)
  if(!any(finite)) stop('No finite tuning BER: cannot choose a panel size')
  best<-min(summary$BER[finite]);compact<-which(summary$Grid=='restricted_max50')
  if(length(compact)==1 && is.finite(summary$BER[compact]) && summary$BER[compact]<=best+.02)
    idx<-compact else idx<-order(ifelse(finite,summary$BER,Inf),summary$MaxKeepX)[1]
  grid<-summary$Grid[idx]
  list(grid=grid,keepX=choices[[grid]],
       reason='Original T2 best BER; prefer max50 within 0.02 BER of best')
}

# Callback permits cheap tests of sample isolation and exact selection rules.
# Real runs always use mixOmics::tune.splsda, the original five folds and 50 repeats.
stage2_tune <- function(ctx,trial,train,root,checkpoint_dir=NULL,
                        tune_function=NULL,repeats=50L) {
  if(is.null(tune_function)) tune_function<-mixOmics::tune.splsda
  if(length(repeats)!=1 || !is.finite(repeats) || repeats<1 || repeats!=as.integer(repeats)) stop('Invalid repeat count')
  conf<-stage2_config(trial);input<-stage2_training_input(ctx,trial,train)
  path<-file.path(root,'SexBaseline_Paper1_DESeq2_T2/T2_03_sPLSDA_sex_axis_ANIMAL_031_TOKEN_projection.R')
  # Import only function definitions, not original analysis/output statements.
  helpers<-load_original_functions(path,list())
  summaries<-list();choices<-list();objects<-list()
  for(grid in names(conf$grids)) {
    checkpoint<-if(!is.null(checkpoint_dir)) file.path(checkpoint_dir,paste0(grid,'.rds')) else NULL
    if(!is.null(checkpoint)&&file.exists(checkpoint)) {
      z<-readRDS(checkpoint)
      stopifnot(identical(z$training_samples,train),identical(z$config,conf),
                identical(z$repeats,as.integer(repeats)))
    } else {
      message(trial,': tune ',grid,' on ',length(train),' training animals (',repeats,' repeats)')
      set.seed(conf$seed)
      started<-proc.time()[['elapsed']]
      warnings<-character()
      # COLAB PORT (2026-11-07): mixOmics >= ~6.24 removed `cpus` (no `...` either),
      # so the original `cpus=1` fails with "unused argument". Newer versions take
      # BPPARAM + seed: run serially with the same explicit seed (reproducible, and
      # identical tuning splits for T2/T3 given the same training animals).
      targs<-list(X=input$X,Y=input$Y,ncomp=2,validation='Mfold',folds=5,
        nrepeat=as.integer(repeats),dist=conf$distances,test.keepX=conf$grids[[grid]],
        measure='BER',progressBar=FALSE)
      formal_names<-names(formals(tune_function))
      if('cpus' %in% formal_names||'...' %in% formal_names)targs$cpus<-1 else {
        if('BPPARAM' %in% formal_names)targs$BPPARAM<-BiocParallel::SerialParam()
        if('seed' %in% formal_names)targs$seed<-conf$seed
      }
      obj<-withCallingHandlers(do.call(tune_function,targs),
        warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')})
      keep<-as.numeric(obj$choice.keepX[1:2])
      if(length(keep)!=2||anyNA(keep)||!all(keep %in% conf$grids[[grid]])) stop('Invalid chosen keepX')
      ber<-helpers$extract_tune_ber(obj,distance='max.dist',ncomp=2)
      # Audit installed return schema: do not silently accept an unrelated last-row BER.
      err<-obj$error.rate
      if(is.matrix(err)&&!is.null(rownames(err))&&'comp2' %in% colnames(err)) {
        direct<-as.numeric(err[as.character(keep[2]),'comp2'])
        if(!isTRUE(all.equal(ber,direct))) stop('Original BER helper does not match the chosen keepX')
      }
      if(!is.finite(ber)) stop('Non-finite chosen BER; do not silently substitute an old size')
      z<-list(training_samples=train,config=conf,repeats=as.integer(repeats),
        object=obj,keepX=keep,BER=ber,warnings=unique(warnings),
        elapsed_seconds=proc.time()[['elapsed']]-started)
      if(!is.null(checkpoint)) {
        dir.create(checkpoint_dir,recursive=TRUE,showWarnings=FALSE)
        tmp<-paste0(checkpoint,'.tmp');saveRDS(z,tmp)
        if(!file.rename(tmp,checkpoint)) stop('Cannot save tuning checkpoint')
      }
    }
    choices[[grid]]<-z$keepX;objects[[grid]]<-z
    summaries[[grid]]<-data.frame(Grid=grid,MaxKeepX=max(conf$grids[[grid]]),
      KeepComp1=z$keepX[1],KeepComp2=z$keepX[2],BER=z$BER,ElapsedSeconds=z$elapsed_seconds)
  }
  summary<-do.call(rbind,summaries)
  decision<-stage2_choose(trial,summary,choices)
  list(training_samples=train,trial=trial,keepX=decision$keepX,
    chosen_grid=decision$grid,reason=decision$reason,summary=summary,
    grid_results=objects,repeats=as.integer(repeats),
    scope=if(repeats==50L) 'Original-budget training-only tuning' else 'SMOKE_ONLY_NOT_SCIENTIFIC_RESULTS')
}
