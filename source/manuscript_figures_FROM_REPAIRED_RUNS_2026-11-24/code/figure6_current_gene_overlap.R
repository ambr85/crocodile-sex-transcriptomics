# Figure6F: All genes vs ZP1 excluded sets from the current juvenile run.
# E's inputs supply candidate eligibility, raw memberships and outer-fit denominators.
final_sets <- list();final_coefficients <- list()
for(t in c("T2","T3")) {
 model <- paste0("AdultCandidates_",t)
 path <- file.path(run_dir,"groups",paste0(model,"_final"),"result.rds")
 z <- readRDS(path);cf <- z$coefficients
 stopifnot(is.data.frame(cf),all(c("Gene","Coefficient") %in% names(cf)),isTRUE(z$converged))
 cf <- cf[is.finite(cf$Coefficient)&abs(cf$Coefficient)>1e-12,,drop=FALSE]
 final_sets[[t]] <- unique(as.character(cf$Gene))
 final_coefficients[[t]] <- data.frame(Model=rep(model,nrow(cf)),Gene=cf$Gene,Coefficient=cf$Coefficient)
}
outer_sets <- lapply(c("T2","T3"),function(t)unique(as.character(current_frequency$Gene[current_frequency$Model==paste0("AdultCandidates_",t)])))
names(outer_sets)<-c("T2","T3")
input_sets <- lapply(c("T2","T3"),function(t)unique(as.character(current_candidates$Gene[current_candidates$Trial==t])))
names(input_sets)<-c("T2","T3")
compare_sets <- function(label,sets) {
 a<-sets$T2;b<-sets$T3;shared<-intersect(a,b);un<-union(a,b)
 data.frame(Comparison=label,SetA=length(a),SetB=length(b),Intersection=length(shared),Union=length(un),
            Jaccard=if(length(un))length(shared)/length(un)else NA_real_,
            AllGenesSet=paste(sort(a),collapse=";"),ZP1ExcludedSet=paste(sort(b),collapse=";"),SharedGenes=paste(sort(shared),collapse=";"))
}
overlap_plot_data <- dplyr::bind_rows(
 compare_sets("Adult-derived input candidates",input_sets),
 compare_sets("Juvenile outer-fit gene unions",outer_sets),
 compare_sets("Final juvenile fitted gene panels",final_sets))
stopifnot(nrow(overlap_plot_data)==3L,all(is.finite(overlap_plot_data$Jaccard)))
overlap_plot_data$ComparisonLabel <- factor(overlap_plot_data$Comparison,levels=rev(overlap_plot_data$Comparison))
utils::write.csv(dplyr::bind_rows(final_coefficients),file.path(output_dir,"Figure6_panelF_final_juvenile_gene_coefficients.csv"),row.names=FALSE)
