# Replaces only panels E-F; A-D remain explicitly descriptive shared-reference context.
# Human proxy links are documented regardless of P/FDR. This is not crocodile functional validation.
functions <- read_final("figure4_adult_final_functions.csv")
functions$Analysis <- factor(functions$Analysis, levels=c("All genes","ZP1 excluded"))
term_order <- unique(functions$Description[order(functions$Rank)])
functions$Term <- factor(functions$Description,levels=rev(term_order))
functions$Y <- as.numeric(functions$Term) + ifelse(functions$Analysis=="All genes",.12,-.12)
repaired_ora <- read_final("figure4_repaired_enrichment_summary.csv")
context_order <- c("Genes + maturity","Genes + size","Adults: fold union","Adults: final panel","Pooled wild + captive","Leave-one-captive-out","Repeated 80/20")
repaired_ora$ContextLabel <- factor(repaired_ora$ContextLabel,levels=rev(context_order))
repaired_ora$Analysis <- factor(repaired_ora$Analysis,levels=c("All genes","ZP1 excluded"))
repaired_ora$Y <- as.numeric(repaired_ora$ContextLabel) + ifelse(repaired_ora$Analysis=="All genes",.12,-.12)
stopifnot(nrow(repaired_ora)==28L, all(repaired_ora$SignificantTerms==0L),all(repaired_ora$MinimumFDR>=.05))
cols <- c("All genes"="#0072B2","ZP1 excluded"="#D55E00")
shapes <- c("All genes"=16,"ZP1 excluded"=17)
repaired_theme <- ggplot2::theme_bw(base_size=11) + ggplot2::theme(
  panel.spacing.x=grid::unit(.45,"cm"), panel.grid.minor=ggplot2::element_blank(), panel.grid.major.y=ggplot2::element_line(colour="#ededed"),
  plot.title=ggplot2::element_text(face="bold",size=12),plot.subtitle=ggplot2::element_text(size=9),
  legend.position="bottom",legend.title=ggplot2::element_blank(),strip.background=ggplot2::element_rect(fill="#f2f2f2"),
  axis.text=ggplot2::element_text(colour="#222222"),plot.margin=ggplot2::margin(10,14,10,10))
panel_e <- ggplot2::ggplot(functions,ggplot2::aes(x=AnnotatedGenes,y=Y,colour=Analysis,shape=Analysis)) +
  ggplot2::geom_point(size=3.4) +
  ggplot2::scale_colour_manual(values=cols,drop=FALSE) + ggplot2::scale_shape_manual(values=shapes,drop=FALSE) +
  ggplot2::scale_y_continuous(breaks=seq_along(term_order),labels=stringr::str_wrap(rev(term_order),width=32),limits=c(.5,8.5)) +
  ggplot2::scale_x_continuous(breaks=0:4,limits=c(-.2,4.3)) +
  ggplot2::labs(title="Adult final panels: documented functions",subtitle="Top 8 GO BP terms by distinct-gene coverage; no FDR filter.\nHuman-proxy links; All genes: 15 genes, ZP1 excluded: 7 genes.",
                x="Selected genes linked to the term",y=NULL) + repaired_theme
panel_f <- ggplot2::ggplot(repaired_ora,ggplot2::aes(x=MinimumFDR,y=Y,colour=Analysis,shape=Analysis)) +
  ggplot2::annotate("rect",xmin=0,xmax=.05,ymin=-Inf,ymax=Inf,fill="#e4efdf",alpha=.8) +
  ggplot2::geom_vline(xintercept=.05,linetype="dashed",colour="#555555") +
  ggplot2::geom_point(size=3.1) + ggplot2::facet_wrap(~AnnotationType,nrow=1) +
  ggplot2::scale_colour_manual(values=cols,drop=FALSE) + ggplot2::scale_shape_manual(values=shapes,drop=FALSE) +
  ggplot2::scale_y_continuous(breaks=seq_along(context_order),labels=rev(context_order),limits=c(.5,7.5)) +
  ggplot2::scale_x_continuous(limits=c(0,1),breaks=c(0,.25,.5,.75,1)) +
  ggplot2::labs(title="Predictive gene lists: no FDR-significant enrichment",subtitle="All 14 completed report contexts; BH correction within each report.\nDots show the smallest FDR; shaded region is FDR < 0.05.",
                x="Minimum adjusted P value (BH FDR)",y=NULL) + repaired_theme
utils::write.csv(functions,file.path(output_dir,"Figure4_panelE_repaired_adult_functions.csv"),row.names=FALSE)
utils::write.csv(repaired_ora,file.path(output_dir,"Figure4_panelF_repaired_enrichment_summary.csv"),row.names=FALSE)
