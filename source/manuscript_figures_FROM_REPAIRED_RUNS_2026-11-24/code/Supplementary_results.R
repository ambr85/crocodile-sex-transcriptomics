# Companion figures retain the seven-figure main layout while covering completed final panels/functions.
args <- grep("^--file=",commandArgs(FALSE),value=TRUE)
script <- if(length(args)) sub("^--file=","",args[1]) else sys.frame(1)$ofile
final_root <- dirname(dirname(normalizePath(script)))
source(file.path(final_root,"code","figure_config.R"))
suppressPackageStartupMessages({library(ggplot2);library(dplyr);library(tidyr);library(stringr)})
out <- file.path(final_root,"figures","Supplementary");dir.create(out,recursive=TRUE,showWarnings=FALSE)
save_plot <- function(p,name,w,h) {
 ggsave(file.path(out,paste0(name,".pdf")),p,width=w,height=h,device=cairo_pdf,limitsize=FALSE)
 ggsave(file.path(out,paste0(name,".png")),p,width=w,height=h,dpi=export_png_dpi,bg="white",limitsize=FALSE)
 if(requireNamespace("svglite",quietly=TRUE))ggsave(file.path(out,paste0(name,".svg")),p,width=w,height=h,device=svglite::svglite,limitsize=FALSE)
}
base_theme <- theme_bw(base_size=11)+theme(plot.title=element_text(face="bold"),plot.subtitle=element_text(size=10),legend.position="bottom",panel.grid=element_blank(),axis.text=element_text(colour="#222222"))
cols <- c("All genes"="#0072B2","ZP1 excluded"="#D55E00")
# S1: all ten final fitted panels, not cumulative outer-fold recurrence.
genes <- read_final("all_five_final_gene_panels.csv")
models <- unique(genes$Model);universe <- sort(unique(genes$Gene))
grid <- expand_grid(Gene=universe,Model=models,Analysis=names(cols)) |>
 left_join(genes|>select(Gene,Model,Analysis,Coefficient),by=c("Gene","Model","Analysis")) |>
 mutate(Gene=factor(Gene,levels=rev(universe)),Model=factor(Model,levels=models),
        Analysis=factor(Analysis,levels=names(cols)),Sign=ifelse(is.na(Coefficient),"",ifelse(Coefficient>0,"+","-")))
p <- ggplot(grid,aes(Model,Gene))+geom_tile(fill="#fafafa",colour="#dddddd")+
 geom_tile(data=filter(grid,!is.na(Coefficient)),aes(fill=Analysis),colour="white")+
 geom_text(aes(label=Sign),colour="white",size=3)+facet_wrap(~Analysis,nrow=1)+
 scale_fill_manual(values=cols,guide="none")+scale_x_discrete(labels=function(x)str_wrap(x,13))+
 labs(title="Final fitted gene panels across all five model configurations",
      subtitle="56 distinct genes across ten panels; filled cells indicate retained genes (|coefficient| > 1e-12).\nSigns describe model coefficients, not causal biological effects; blank cells are absent from that final panel.",
      x=NULL,y=NULL,caption="These are final fitted panels, distinct from cumulative outer-fold gene-selection frequencies in Figure 5E.\nCovariate model names describe eligibility; they do not imply every covariate retained a nonzero final coefficient.")+
 base_theme+theme(axis.text.x=element_text(size=8),axis.text.y=element_text(size=8),plot.caption=element_text(hjust=0,size=9))
save_plot(p,"Supplement_S1_all_final_gene_panels",13,15)
write.csv(grid,file.path(out,"Supplement_S1_final_panel_plot_data.csv"),row.names=FALSE)
# S2: document functions across all 14 contexts, without filtering by enrichment significance.
a <- read_final("gene_function_associations_no_FDR_filter.csv")
summ <- read_final("figure4_repaired_enrichment_summary.csv") |> distinct(Context,ContextLabel,Analysis,Genes)
for(type in c("GO_BP","KEGG")) {
 sub <- a |>filter(AnnotationType==type)
 top <- sub |>distinct(TermID,Description,Gene)|>count(TermID,Description,name="UniqueGenes")|>arrange(desc(UniqueGenes),TermID)|>slice_head(n=12)
 counts <- sub |>filter(TermID %in% top$TermID)|>distinct(Context,TermID,Gene)|>count(Context,TermID,name="LinkedGenes")
 dat <- expand_grid(Context=summ$Context,TermID=top$TermID)|>left_join(counts,by=c("Context","TermID"))|>
  left_join(summ,by="Context")|>left_join(top|>select(TermID,Description),by="TermID")|>
  mutate(LinkedGenes=replace_na(LinkedGenes,0L),Fraction=LinkedGenes/as.numeric(Genes),
         Term=factor(Description,levels=rev(top$Description)),Analysis=factor(Analysis,levels=names(cols)),
         ContextLabel=factor(ContextLabel,levels=unique(summ$ContextLabel)))
 p <- ggplot(dat,aes(ContextLabel,Term,fill=Fraction))+geom_tile(colour="white")+
  geom_text(aes(label=LinkedGenes),size=3)+facet_wrap(~Analysis,nrow=1)+
  scale_fill_gradient(low="white",high="#56B4E9",limits=c(0,1),name="Fraction of selected genes")+guides(fill=guide_colourbar(title.position="top",barwidth=grid::unit(5,"cm"),barheight=grid::unit(.35,"cm")))+
  scale_x_discrete(labels=function(x)str_wrap(x,12))+scale_y_discrete(labels=function(x)str_wrap(x,42))+
  labs(title=paste("Documented",ifelse(type=="GO_BP","GO Biological Process","KEGG pathway"),"links across predictive-gene reports"),
       subtitle="12 terms with the greatest distinct-gene coverage across report contexts; no P-value or FDR filtering.\nCell numbers are linked-gene counts; colour divides by the selected-gene count for that context.",
       x=NULL,y=NULL,caption="Links use human-proxy report annotations and are not direct crocodile functional validation.\nA zero means no link in these report tables, not proof that a gene or function is biologically absent. All associations are supplied in the data CSV.")+
  base_theme+theme(axis.text.x=element_text(size=8,angle=35,hjust=1),axis.text.y=element_text(size=9),plot.caption=element_text(hjust=0,size=9))
 p <- p + labs(tag=ifelse(type=="GO_BP","A","B")) + theme(plot.tag=element_text(face="bold",size=14))
 save_plot(p,paste0("Supplement_",ifelse(type=="GO_BP","S2A","S2B"),"_",type,"_functional_links"),17,9)
 write.csv(dat,file.path(out,paste0("Supplement_S2_",type,"_plot_data.csv")),row.names=FALSE)
}
# S3: distinct reviewer model definitions, shown separately from the primary multigene pipeline.
if(file.exists(file.path(final_root,"data","reviewer_baseline_metrics.csv"))) {
 b <- read_final("reviewer_baseline_metrics.csv")|>filter((Cohort=="all48" & Stratum=="All 48")|(Cohort=="mature37" & Stratum=="All 37"))
 display <- c(A="Length + weight",B="All expressed genes",B_noZP1="Expressed genes, ZP1 excluded",C="Expressed genes + size",C_fixed="Genes + size\n(size unpenalized)",ZP1="ZP1 only",Current_T2="Primary analysis: All genes",Current_T3="Sensitivity analysis: ZP1 excluded")
 b$ModelLabel <- factor(unname(display[b$Model]),levels=rev(unname(display)))
 b$CohortLabel <- ifelse(b$Cohort=="all48","All-age models (n = 48)","Subadults and adults (n = 37)")
 p <- ggplot(b,aes(AUC,ModelLabel))+geom_vline(xintercept=.5,linetype="dotted")+
  geom_segment(aes(x=AUC_low,xend=AUC_high,yend=ModelLabel),colour="#888888")+geom_point(aes(colour=ifelse(Model=="Current_T2","All genes",ifelse(Model=="Current_T3","ZP1 excluded","Other baseline")),shape=ifelse(Model=="Current_T3",17,16)),size=3)+scale_shape_identity()+scale_colour_manual(values=c(cols,`Other baseline`="#4f6e7c"),guide="none")+
  facet_wrap(~CohortLabel,nrow=1)+scale_x_continuous(limits=c(0,1))+
  labs(title="Baseline and single-gene model comparisons",subtitle="Different model definitions from the primary All genes/ZP1 excluded analysis.\nPoints: held-out AUC; intervals: 95% bootstrap intervals.",
  x="Held-out AUC",y=NULL,caption="These auxiliary baselines are not replacements for the primary pipeline. The size-only zero AUC is retained, not truncated.\nBootstrap intervals do not capture all dependence from overlapping training sets.")+base_theme+theme(plot.caption=element_text(hjust=0,size=9))
 save_plot(p,"Supplement_S3_distinct_reviewer_baselines",14,7)
 write.csv(b,file.path(out,"Supplement_S3_baseline_plot_data.csv"),row.names=FALSE)
}
capture.output(sessionInfo(),file=file.path(out,"sessionInfo_Supplementary.txt"))
# S4: separate permutation-calibrated stability analyses; not the native-pipeline recurrence in Fig5E.
st <- read_final("stability_null_context.csv")
st$Analysis <- factor(st$Analysis,levels=names(cols))
st$Cohort <- dplyr::recode(st$Cohort,`All ages (48 animals)`="All-age cohort (n = 48; either direction)",`Subadults and adults (37 animals)`="Subadults and adults (n = 37; female-up genes)")
st$Selector <- factor(st$Selector,levels=c("spls_raw_k10","spls_site_k10","spls_raw_k25","spls_site_k25","spls_raw_k50","spls_site_k50","enet_site_q50"))
st$X <- as.numeric(st$Selector)+ifelse(st$Analysis=="All genes",-.11,.11)
p <- ggplot(st,aes(X,TopFrequency,colour=Analysis,group=Analysis))+
 geom_segment(aes(y=FamilywiseThreshold95,yend=TopFrequency,xend=X),linewidth=.6)+
 geom_point(aes(shape=Analysis),size=3)+scale_shape_manual(values=c(`All genes`=16,`ZP1 excluded`=17))+
 geom_point(aes(y=FamilywiseThreshold95),shape=5,size=3)+
 geom_text(aes(label=ifelse(GenesAboveNull>0 & ((Trial=="T2" & TopGene=="ZP1") | Trial=="T3"),TopGene,"")),vjust=-1,size=2.7,show.legend=FALSE)+
 facet_wrap(~Cohort,ncol=1)+scale_colour_manual(values=cols)+guides(colour=guide_legend(override.aes=list(shape=c(16,17))),shape="none")+scale_y_continuous(limits=c(0,1.05),breaks=seq(0,1,.2))+
 scale_x_continuous(breaks=1:7,labels=c(spls_raw_k10="sPLS raw\nk = 10",spls_site_k10="sPLS site\nk = 10",spls_raw_k25="sPLS raw\nk = 25",spls_site_k25="sPLS site\nk = 25",spls_raw_k50="sPLS raw\nk = 50",spls_site_k50="sPLS site\nk = 50",enet_site_q50="Elastic net site\nq = 50"))+
 labs(title="Stability selection under within-site label permutations",
 subtitle="Filled symbols: highest observed frequency; open diamonds: 95th percentile of maximum null frequencies.\n100 complementary half-samples and 20 within-site permutations; cohort-specific direction rules are shown above.",
 x=NULL,y="Selection frequency / null threshold",colour="Analysis",
 caption="Among ZP1-excluded selectors, no gene exceeds a null threshold in the all-age analysis; TBCC does so in the subadult/adult analysis.\nExceeding a selector-specific threshold is exploratory evidence, not external validation. Full above-threshold lists are in the plotting table.")+
 base_theme+theme(plot.caption=element_text(hjust=0,size=9))
save_plot(p,"Supplement_S4_permutation_stability_context",14,9)
write.csv(st,file.path(out,"Supplement_S4_stability_plot_data.csv"),row.names=FALSE)
# S5: distinct intercept-only fits after numerical reporting repair.
z <- read_final("intercept_only_fit_summary.csv")
z$ContextLabel <- factor(z$ContextLabel,levels=rev(unique(z$ContextLabel)))
z$Analysis <- factor(z$Analysis,levels=c(names(cols),"ZP1 only"))
p <- ggplot(z,aes(Fraction,ContextLabel,colour=Analysis,shape=Analysis))+
 geom_point(position=position_dodge(width=.5),size=3.4)+
 geom_text(aes(label=paste0(InterceptOnlyFits,"/",Fits)),position=position_dodge(width=.5),hjust=-.4,size=3,show.legend=FALSE)+
 scale_colour_manual(values=c(cols,`ZP1 only`="#777777"))+scale_shape_manual(values=c(`All genes`=16,`ZP1 excluded`=17,`ZP1 only`=18))+
 scale_x_continuous(limits=c(-.03,1),breaks=seq(0,1,.2))+
 labs(title="Intercept-only fits across analysis settings",subtitle="589 distinct fits across model and evaluation settings; labels show intercept-only / total fits.\nRepeated 80/20 counts use distinct splits, not the eleven prediction rows contributed by each split.",
 x="Fraction of fitted cases with no retained gene or covariate slope",y=NULL,colour="Analysis",shape="Analysis",
 caption="Numerical-zero rule: |coefficient| <= 1e-12. Intercept-only probabilities use the exact training male fraction.\nAn intercept-only fit is different from a fit with no genes but a retained covariate.")+base_theme+theme(plot.caption=element_text(hjust=0,size=9))
save_plot(p,"Supplement_S5_intercept_only_fits",12,7)
write.csv(z,file.path(out,"Supplement_S5_intercept_only_plot_data.csv"),row.names=FALSE)
# S2C: direct GO function documentation for all five final panels, including all-age and mature models.
fg <- read_final("all_final_panel_GO_annotations_no_FDR_filter.csv") |>filter(ONTOLOGY=="BP",!is.na(GO),GO!="NA")
ftop <- fg|>distinct(GO,TERM,Gene)|>count(GO,TERM,name="GeneCoverage")|>arrange(desc(GeneCoverage),GO)|>slice_head(n=12)
fc <- fg|>filter(GO %in% ftop$GO)|>distinct(Model,Analysis,GO,Gene)|>count(Model,Analysis,GO,name="LinkedGenes")
fd <- expand_grid(Model=models,Analysis=names(cols),GO=ftop$GO)|>left_join(fc,by=c("Model","Analysis","GO"))|>
 left_join(ftop|>select(GO,TERM),by="GO")|>mutate(LinkedGenes=replace_na(LinkedGenes,0L),Model=factor(Model,levels=models),Analysis=factor(Analysis,levels=names(cols)),Term=factor(TERM,levels=rev(ftop$TERM)))
p <- ggplot(fd,aes(Model,Term,fill=LinkedGenes))+geom_tile(colour="white")+geom_text(aes(label=LinkedGenes),size=3)+
 facet_wrap(~Analysis,nrow=1)+scale_fill_gradient(low="white",high="#56B4E9",name="Linked genes")+
 scale_x_discrete(labels=function(x)str_wrap(x,13))+scale_y_discrete(labels=function(x)str_wrap(x,40))+
 guides(fill=guide_colourbar(title.position="top",barwidth=grid::unit(5,"cm"),barheight=grid::unit(.35,"cm")))+
 labs(title="Documented functions of the final fitted gene panels",subtitle="12 direct GO Biological Process terms with greatest distinct-gene coverage across the 56 final-panel genes.\nNo P-value or FDR filter; these are annotation counts, not enrichment tests.",x=NULL,y=NULL,
 caption="Offline human-symbol proxy annotation with org.Hs.eg.db and GO.db. Evidence codes and all BP/MF/CC records are exported.\nFull KEGG links are also supplied from the saved reporting snapshot. Missing links do not imply missing biological function.")+base_theme+
 theme(axis.text.x=element_text(size=8),axis.text.y=element_text(size=9),plot.caption=element_text(hjust=0,size=9))
p <- p + labs(tag="C") + theme(plot.tag=element_text(face="bold",size=14))
save_plot(p,"Supplement_S2C_all_final_panel_GO_functions",15,8)
write.csv(fd,file.path(out,"Supplement_S2C_final_function_plot_data.csv"),row.names=FALSE)
