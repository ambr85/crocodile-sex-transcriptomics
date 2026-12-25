# Stage 4: training-fitted DESeq2/rlog reference, independently applied samples.
# Original gene-network membership remains a fixed conditional reference.
stage4_read_counts <- function(root,samples) {
  files<-file.path(root,'CountsSTAR(allPipeline2)',paste0(samples,'countREV.out'))
  tables<-lapply(files,function(f){
    z<-read.delim(f,header=FALSE,col.names=c('Gene','Count'),stringsAsFactors=FALSE)
    z<-z[!startsWith(z$Gene,'__'),]
    if(anyDuplicated(z$Gene)||anyNA(z$Count)||any(z$Count<0|z$Count!=floor(z$Count)))stop('Invalid count file: ',f)
    z
  })
  genes<-tables[[1]]$Gene
  if(!all(vapply(tables,function(z)identical(z$Gene,genes),logical(1))))stop('Gene order differs across count files')
  counts<-vapply(tables,function(z)as.numeric(z$Count),numeric(length(genes)))
  dimnames(counts)<-list(genes,samples);storage.mode(counts)<-'integer'
  list(counts=counts,files=files)
}

stage4_size_factors <- function(reference,counts) {
  stopifnot(all(reference$reference_genes %in% rownames(counts)))
  x<-counts[reference$reference_genes,,drop=FALSE]
  sf<-apply(x,2,function(v){
    ok<-v>0
    if(sum(ok)<20)stop('Too few positive reference genes in a prediction sample')
    exp(median(log(v[ok])-reference$log_geomeans[ok])+reference$log_size_anchor)
  })
  # Do NOT recenter a new sample or prediction batch: its reference is frozen.
  sf
}

stage4_fit_rlog <- function(counts,metadata,min_count=10L,min_samples=3L) {
  if(!identical(colnames(counts),as.character(metadata$Sample)))stop('Training metadata order mismatch')
  if('ANIMAL_031_TOKEN' %in% metadata$Sample)stop('ANIMAL_031_TOKEN cannot fit a preprocessing reference')
  keep<-rowSums(counts>=min_count)>=min_samples
  filtered<-counts[keep,,drop=FALSE]
  site<-droplevels(factor(metadata$Site));cd<-data.frame(Site=site,row.names=metadata$Sample)
  design<-if(nlevels(site)>1)~Site else ~1
  dds<-DESeq2::DESeqDataSetFromMatrix(filtered,cd,design)
  # Preserve original DESeq/rlog order, design, defaults and outlier handling.
  dds<-DESeq2::DESeq(dds,quiet=TRUE,parallel=FALSE)
  rld<-DESeq2::rlog(dds,blind=FALSE)
  lg<-rowMeans(log(filtered));ref<-is.finite(lg)
  if(sum(ref)<20)stop('Too few all-positive training genes for native ratio normalization')
  predicted_sf<-apply(filtered[ref,,drop=FALSE],2,function(v)exp(median(log(v)-lg[ref])))
  native_sf<-DESeq2::sizeFactors(dds)
  anchor<-median(log(native_sf)-log(predicted_sf))
  if(max(abs(log(native_sf)-log(predicted_sf)-anchor))>1e-8)stop('Frozen reference does not reproduce native size factors')
  model<-list(genes=rownames(filtered),reference_genes=rownames(filtered)[ref],
    log_geomeans=lg[ref],log_size_anchor=anchor,
    intercept=as.numeric(S4Vectors::mcols(rld)$rlogIntercept),
    betaPriorVar=attr(rld,'betaPriorVar'),dispFit=as.numeric(S4Vectors::mcols(dds)$dispFit),
    dispersion_function=DESeq2::dispersionFunction(dds),training_samples=metadata$Sample,
    training_size_factors=native_sf,design=deparse(design),min_count=min_count,min_samples=min_samples,
    native_training=t(SummarizedExperiment::assay(rld)),
    DESeq2_version=as.character(packageVersion('DESeq2')))
  stopifnot(length(model$intercept)==nrow(filtered),all(is.finite(model$intercept)),
    all(is.finite(model$dispFit)&model$dispFit>0),is.finite(model$betaPriorVar),model$betaPriorVar>0)
  model
}

stage4_apply_rlog <- function(model,counts) {
  if(!all(model$genes %in% rownames(counts)))stop('Prediction counts lack training-reference genes')
  sf<-stage4_size_factors(model,counts)
  # One sample per application makes a sample independent of its batch mates.
  transformed<-lapply(seq_len(ncol(counts)),function(j){
    k<-counts[model$genes,j,drop=FALSE]
    storage.mode(k)<-'integer'
    dds<-withCallingHandlers(DESeq2::DESeqDataSetFromMatrix(k,data.frame(row.names=colnames(k)),~1),
      warning=function(w){
        # Generic one-column differential-analysis warning; this call only
        # applies an already fitted transform and performs no DE inference.
        if(grepl('all genes have equal values for all samples',conditionMessage(w),fixed=TRUE))
          invokeRestart('muffleWarning')
      })
    DESeq2::sizeFactors(dds)<-sf[j]
    # Supplying the frozen per-gene dispFit skips dispersion fitting entirely.
    S4Vectors::mcols(dds)$dispFit<-model$dispFit
    value<-DESeq2::rlog(dds,blind=FALSE,intercept=model$intercept,betaPriorVar=model$betaPriorVar)
    as.numeric(SummarizedExperiment::assay(value)[,1])
  })
  result<-t(vapply(transformed,identity,numeric(length(model$genes))))
  dimnames(result)<-list(colnames(counts),model$genes)
  if(any(!is.finite(result)))stop('Non-finite frozen-rlog values')
  attr(result,'size_factors')<-sf
  result
}

stage4_module_scores <- function(x,assignments) {
  labels<-assignments$ModuleLabel[match(colnames(x),assignments$Gene)]
  labels[is.na(labels)]<-0L # No new module assignment is inferred for unmapped genes.
  scores<-WGCNA::moduleEigengenes(x,colors=labels,excludeGrey=FALSE,
                                align='along average',scale=TRUE)$eigengenes
  if(any(!is.finite(as.matrix(scores))))stop('Invalid training-only module summaries')
  as.matrix(scores)
}

stage4_context <- function(ctx,trial,x,training_samples) {
  local<-ctx
  # No held-out rows enter PCA summaries; predictor application needs no module scores.
  local$eigengenes<-stage4_module_scores(x[training_samples,,drop=FALSE],ctx$assignments)
  local$original[[trial]]$expression_known<-x
  local
}
