# Guarded numerical evaluation of the SAME DESeq2 rlog NB + Gaussian-prior model.
# The original public rlog uses IRLS without a nonconvergence fallback for stable
# coefficient rows. This dataset exposes large errors when that limit is reached.
# Training uses DESeq2's own native fallback. Frozen sample effects are scalar,
# strictly concave problems solved by a bracketed score root, without the native
# one-column fallback's matrix-dimension failure.

stage4_fit_guarded <- function(counts,metadata,native=NULL) {
  if(is.null(native))native<-stage4_fit_rlog(counts,metadata)
  stopifnot(identical(native$training_samples,as.character(metadata$Sample)))
  k<-counts[native$genes,,drop=FALSE]
  cd<-data.frame(row.names=colnames(k))
  dds<-DESeq2::DESeqDataSetFromMatrix(k,cd,~1)
  DESeq2::sizeFactors(dds)<-native$training_size_factors
  # rlog's likelihood uses fitted dispersions, not gene-wise/MAP DE dispersions.
  DESeq2::dispersions(dds)<-native$dispFit
  mat<-cbind(Intercept=1,diag(ncol(k)))
  colnames(mat)<-c('Intercept',paste0('sample',seq_len(ncol(k))))
  fn<-getFromNamespace('fitNbinomGLMs','DESeq2')
  fit<-fn(dds,modelMatrix=mat,lambda=c(1e-6,rep(1/native$betaPriorVar,ncol(k))),
    alpha_hat=native$dispFit,renameCols=FALSE,betaTol=1e-8,maxit=1000,
    useOptim=TRUE,useQR=TRUE)
  # DROP-AND-LOG POLICY (decided 2026-11-07; replaces the former hard stop).
  # Convergence uses training counts only (no labels, no held-out animals), so
  # dropping a gene here is an unsupervised training-only filter like min_count.
  # Genes are removed AFTER the joint fit: each gene's rlog row is fitted
  # independently given the shared dispersion trend/prior, so all retained genes
  # and all size factors (reference_genes are untouched) are byte-identical to
  # the no-drop fit. Safety stops: too many failures, or a protected gene fails.
  failed<-!fit$betaConv
  dropped<-data.frame(Gene=character(),IRLS_iterations=integer())
  if(any(failed)){
    cap<-suppressWarnings(as.numeric(Sys.getenv('SB_RLOG_MAX_DROP_FRACTION','0.001')))
    if(!is.finite(cap)||cap<0)cap<-0.001
    protected<-'ZP1'
    pfile<-Sys.getenv('SB_RLOG_PROTECTED_GENES','')
    if(nzchar(pfile)){
      if(!file.exists(pfile))stop('SB_RLOG_PROTECTED_GENES file not found: ',pfile)
      protected<-unique(c(protected,trimws(readLines(pfile,warn=FALSE))))
    }
    bad<-native$genes[failed];cleaned<-sub('[.].*$','',bad)
    if(any(bad %in% protected|cleaned %in% protected))
      stop('Guarded training rlog did not converge for protected gene(s): ',
        paste(bad[bad %in% protected|cleaned %in% protected],collapse=', '))
    if(mean(failed)>cap)
      stop('Guarded training rlog did not converge for ',sum(failed),' of ',length(failed),
        ' genes (>',cap,' fraction cap); first: ',paste(head(bad,5),collapse=', '))
    dropped<-data.frame(Gene=bad,IRLS_iterations=as.integer(fit$betaIter[failed]))
    warning('Guarded rlog: dropped ',sum(failed),' non-converged gene(s) from this training reference (',
      length(native$training_samples),' animals): ',paste(head(bad,5),collapse=', '))
  }
  keep<-!failed
  result<-native
  result$genes<-native$genes[keep]
  result$dispFit<-native$dispFit[keep]
  result$native_intercept<-native$intercept[keep]
  result$intercept<-as.numeric(fit$betaMatrix[keep,1])
  result$guarded_training<-mat%*%t(fit$betaMatrix[keep,,drop=FALSE])
  dimnames(result$guarded_training)<-list(colnames(k),result$genes)
  if(!is.null(native$native_training))result$native_training<-native$native_training[,keep,drop=FALSE]
  result$training_convergence<-fit$betaConv[keep]
  result$training_IRLS_iterations<-fit$betaIter[keep]
  result$dropped_nonconverged<-dropped
  result$genes_before_convergence_filter<-length(native$genes)
  result$solver<-list(engine='DESeq2 native IRLS with native optim fallback',
    betaTol=1e-8,maxit=1000,useOptim=TRUE,intercept_precision=1e-6,
    frozen_engine='unique scalar NB/Gaussian score root',frozen_log2_bounds=c(-30,30),
    frozen_bisection_iterations=65L,DESeq2=as.character(packageVersion('DESeq2')))
  result
}

stage4_frozen_score <- function(beta,k,log_offset,dispersion,variance) {
  mu<-exp(log_offset+log(2)*beta)
  log(2)*(k-mu)/(1+dispersion*mu)-beta/variance
}
stage4_frozen_map <- function(k,log_offset,dispersion,variance) {
  # This score is strictly decreasing. Bounds and log2 coefficient units match
  # DESeq2's native optim fallback; no alternate shrinkage prior is introduced.
  lo<-rep(-30,length(k));hi<-rep(30,length(k))
  left<-stage4_frozen_score(lo,k,log_offset,dispersion,variance)
  right<-stage4_frozen_score(hi,k,log_offset,dispersion,variance)
  for(i in seq_len(65L)) {
    mid<-(lo+hi)/2
    positive<-stage4_frozen_score(mid,k,log_offset,dispersion,variance)>0
    lo[positive]<-mid[positive];hi[!positive]<-mid[!positive]
  }
  beta<-(lo+hi)/2
  beta[left<=0]<- -30;beta[right>=0]<-30
  score<-stage4_frozen_score(beta,k,log_offset,dispersion,variance)
  interior<-beta> -30+1e-8 & beta<30-1e-8
  if(any(!is.finite(beta))||any(abs(score[interior])>1e-5))stop('Frozen MAP score did not converge')
  list(beta=beta,score=score,boundary=(!interior))
}
stage4_apply_guarded <- function(model,counts) {
  if(!all(model$genes %in% rownames(counts)))stop('Counts lack reference genes')
  sf<-stage4_size_factors(model,counts)
  out<-matrix(NA_real_,ncol(counts),length(model$genes),dimnames=list(colnames(counts),model$genes))
  audit<-list()
  for(j in seq_len(ncol(counts))){
    k<-as.numeric(counts[model$genes,j])
    fit<-stage4_frozen_map(k,log(sf[j])+log(2)*model$intercept,model$dispFit,model$betaPriorVar)
    out[j,]<-model$intercept+fit$beta
    audit[[j]]<-data.frame(Sample=colnames(counts)[j],SizeFactor=sf[j],
      MaxInteriorScore=if(any(!fit$boundary))max(abs(fit$score[!fit$boundary]))else 0,
      BoundaryCoefficients=sum(fit$boundary))
  }
  attr(out,'projection_audit')<-do.call(rbind,audit)
  out
}
