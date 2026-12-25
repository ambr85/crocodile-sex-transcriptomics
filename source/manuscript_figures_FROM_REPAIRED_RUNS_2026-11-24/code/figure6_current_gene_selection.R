# Figure6E: current juvenile fixed-candidate fits. Denominators come from run predictions.
run_dir <- file.path(source_project,"study_consolidated_2026-11-20","runs","juvenile_simple_local_v1")
current_membership <- utils::read.csv(file.path(run_dir,"gene_membership.csv"),check.names=FALSE)
current_predictions <- utils::read.csv(file.path(run_dir,"out_of_fold_predictions.csv"),check.names=FALSE)
current_candidates <- utils::read.csv(file.path(run_dir,"fixed_candidate_source.csv"),check.names=FALSE)
stopifnot(all(c("Model","Case","Gene","Coefficient") %in% names(current_membership)),
          all(c("Model","Sample") %in% names(current_predictions)))
fit_denominators <- current_predictions |>
 dplyr::distinct(Model,Sample) |> dplyr::count(Model,name="TotalFits")
stopifnot(all(fit_denominators$TotalFits==11L))
# Same numerical membership convention as the final reporting layer.
current_frequency <- current_membership |>
 dplyr::filter(is.finite(Coefficient),abs(Coefficient)>1e-12) |>
 dplyr::distinct(Model,Case,Gene) |> dplyr::count(Model,Gene,name="SelectedFits")
eligibility <- current_candidates |>
 dplyr::transmute(Trial=dplyr::recode(Trial,T2="All genes",T3="ZP1 excluded"),
                  Model=paste0("AdultCandidates_",Trial |> dplyr::recode(`All genes`="T2",`ZP1 excluded`="T3")),Gene)
feature_stability_all <- eligibility |>
 dplyr::left_join(current_frequency,by=c("Model","Gene")) |>
 dplyr::left_join(fit_denominators,by="Model") |>
 dplyr::mutate(SelectedFits=tidyr::replace_na(SelectedFits,0L),Stability=SelectedFits/TotalFits)
stopifnot(nrow(feature_stability_all)==22L,!anyNA(feature_stability_all$Stability))
# Every retained fixed-candidate gene must belong to its corresponding input list.
stopifnot(nrow(dplyr::anti_join(current_frequency |> dplyr::filter(Model!="ZP1_only"),eligibility,by=c("Model","Gene")))==0L)
gene_order <- feature_stability_all |>
 dplyr::group_by(Gene) |> dplyr::summarise(MaxFrequency=max(Stability),.groups="drop") |>
 dplyr::arrange(MaxFrequency,Gene) |> dplyr::pull(Gene)
top_feature_stability <- feature_stability_all |>
 dplyr::mutate(Trial=factor(Trial,levels=c("All genes","ZP1 excluded")),
               Gene=factor(Gene,levels=gene_order),
               GeneY=as.numeric(Gene)+ifelse(Trial=="All genes",-.12,.12))
panel_e <- ggplot2::ggplot(top_feature_stability,ggplot2::aes(x=Stability,y=GeneY,colour=Trial,shape=Trial)) +
 ggplot2::geom_segment(ggplot2::aes(x=0,xend=Stability,yend=GeneY),linewidth=.5,alpha=.4) +
 ggplot2::geom_point(size=3.1) +
 ggplot2::scale_colour_manual(values=c(`All genes`="#0072B2",`ZP1 excluded`="#D55E00")) +
 ggplot2::scale_shape_manual(values=c(`All genes`=16,`ZP1 excluded`=17)) +
 ggplot2::scale_y_continuous(breaks=seq_along(gene_order),labels=gene_order) +
 ggplot2::scale_x_continuous(limits=c(-.025,1),breaks=c(0,.25,.5,.75,1)) +
 ggplot2::labs(title="Juvenile refitting: gene-selection frequency",
  subtitle="Fixed adult-derived candidates; 11 outer training fits per configuration.<br>Zero indicates an eligible gene never retained; ineligible genes have no marker.",
  x="Fraction of outer training fits with a nonzero gene coefficient",y=NULL,colour="Analysis",shape="Analysis") +
 theme_manuscript() + ggplot2::theme(legend.position="bottom",axis.text.y=ggplot2::element_text(size=8.4),
 plot.subtitle=ggtext::element_markdown(size=9),plot.title=ggplot2::element_text(face="bold",size=12))
utils::write.csv(fit_denominators,file.path(output_dir,"Figure6_panelE_current_fit_denominators.csv"),row.names=FALSE)
utils::write.csv(current_frequency,file.path(output_dir,"Figure6_panelE_current_run_nonzero_counts.csv"),row.names=FALSE)
