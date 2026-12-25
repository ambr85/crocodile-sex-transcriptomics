# Recover saved ordinations. No MCIA/CIA fitting, no chemical-specific analysis.
a<-commandArgs(TRUE);src<-normalizePath(a[1]);zp<-normalizePath(a[2]);out<-normalizePath(a[3]);tab<-file.path(out,'03_Tables')
write<-function(d,n)write.table(d,file.path(tab,paste0(n,'.tsv')),sep='\t',row.names=FALSE,quote=TRUE,na='')
G<-readRDS(file.path(src,'04_Models/GLOBAL_MCIA_REPRESENTATIVE.rds'));S<-readRDS(file.path(src,'04_Models/SEX_SITE_MCIA_REPRESENTATIVE.rds'));C<-readRDS(file.path(src,'04_Models/CONTINUOUS_SENSITIVITY_CIA_FITS.rds'))
meta<-read.delim(file.path(src,'03_Tables/Global/CANDIDATE_COHORT.tsv'),check.names=FALSE);ids<-as.character(rownames(C$Global$pca$RNA$tab));meta<-meta[match(ids,meta$Sample),];stopifnot(nrow(meta)==35,!anyNA(meta$Sample),!anyDuplicated(ids),setequal(ids,rownames(G$models[[1]]$fit$SynVar)))
meta35<-data.frame(Sample=meta$Sample,Site=meta$ZP1_Site,Sex=meta$ZP1_Sex,Stage=meta$ZP1_Maturity,TL=meta$ZP1_TL)
meta35$Sex[is.na(meta35$Sex)|!meta35$Sex %in% c('Female','Male')]<-'Undetermined';write(meta35,'FROZEN_METADATA_35')
coords<-list();checks<-list();models<-list()
add<-function(model,scenario,block,ids,xy){data.frame(Model=model,Scenario=scenario,Sample=ids,Block=block,X=xy[,1],Y=xy[,2],stringsAsFactors=FALSE)}
for(i in seq_len(nrow(G$grid))){
 f<-G$models[[i]]$fit;n<-nrow(f$SynVar);model<-paste0('MCIA_global_',n);p<-f$Tl1;sample<-as.character(f$TL$L);block<-as.character(f$TL$T);block[block=='POPs']<-'POP';block[block=='Metabolome']<-'MET';coords[[model]]<-add(model,'Global',block,sample,p)
 models[[model]]<-data.frame(Model=model,N=n,Blocks='RNA;MET;POP',Fitted_object='04_Models/GLOBAL_MCIA_REPRESENTATIVE.rds',Object_selector=paste0('models[[',i,']]$fit'),Coordinates='Tl1 (native individual block projections)',Chemistry='Method A, draw 1; six archived log10 ng/g wet-weight variables',Weighting='lambda1: inverse first block PCA inertia; cohort feature centering/sample-SD scaling',Site_adjustment='None',Axes='Original frozen MCIA axes 1-2; stored 20 pseudo-eigenvalues are not a verified full spectrum',Stage_metadata='ZP1_Maturity, length-based recorded class',Original_script=if(n==35)'20_plot_mcia_superimposed_cia.R'else '13_classical_stage_mcia_figures.R')
}
f<-S$adjusted[[1]]$fit;sample<-as.character(f$TL$L);block<-as.character(f$TL$T);block[block=='POPs']<-'POP';block[block=='Metabolome']<-'MET';coords[['MCIA_withinSite_34']]<-add('MCIA_withinSite_34','Within Site',block,sample,f$Tl1)
models[['MCIA_withinSite_34']]<-transform(models[['MCIA_global_34']],Model='MCIA_withinSite_34',Fitted_object='04_Models/SEX_SITE_MCIA_REPRESENTATIVE.rds',Object_selector='adjusted[[1]]$fit',Site_adjustment='Projection off Site indicators before fit; pre-adjustment scaling preserved',Original_script='13_classical_stage_mcia_figures.R')
# Molecular-only fitted CIA projections use mX/mY, exactly as the original source exporter.
for(scenario in c('Global','Within_Site')){
 f<-C[[scenario]]$fit;id<-paste0('CIA_',scenario,'_35');stopifnot(identical(rownames(f$mX),ids),identical(rownames(f$mY),ids))
 coords[[id]]<-rbind(add(id,scenario,'RNA',ids,f$mX),add(id,scenario,'MET',ids,f$mY))
 models[[id]]<-data.frame(Model=id,N=35,Blocks='RNA;MET',Fitted_object='04_Models/CONTINUOUS_SENSITIVITY_CIA_FITS.rds',Object_selector=paste0(scenario,'$fit'),Coordinates='mX / mY (native frozen CIA molecular projections)',Chemistry='Excluded from construction; no chemical overlays used',Weighting='Unsupervised ade4 co-inertia of standardized RNA and MET; row weights 1/35',Site_adjustment=if(scenario=='Global')'None'else 'Site residualization of the same standardized blocks; same 35 IDs',Axes='Original CIA axes 1-2; distinct from MCIA or PCA coordinates',Stage_metadata='ZP1_Maturity, length-based recorded class',Original_script='21_dde_provenance_continuous_response.R (molecular ordination section only)')
}
# Verify frozen MCIA coordinates against original saved plotting tables, not filenames.
old<-read.delim(file.path(src,'03_Tables/GlobalPlotInputs/SAVED_COORDINATES.tsv'));z<-old[old$Figure=='MCIA_Stage_BlockPanels' & old$Block %in% c('RNA','MET','POPs'),];z$Block[z$Block=='POPs']<-'POP';p<-coords[['MCIA_global_35']];key<-function(d)paste(d$Sample,d$Block)
at<-match(key(p),key(z));err<-max(abs(p$X-z$X[at]),abs(p$Y-z$Y[at]));stopifnot(!anyNA(at),err<1e-10);checks[['Global35']]<-data.frame(Model='MCIA_global_35',Max_coordinate_difference=err,N_individuals=35,N_block_rows=nrow(p),Source='GlobalPlotInputs/SAVED_COORDINATES.tsv')
dev<-read.delim(file.path(src,'03_Tables/DevelopmentPlotInputs/INDIVIDUAL_BLOCK_STAR_SEGMENTS.tsv'))
for(pair in list(c('MCIA_global_34','Unadjusted'),c('MCIA_withinSite_34','Site_adjusted'))){
 p<-coords[[pair[1]]];z<-dev[dev$Model==pair[2],];z$Block[z$Block=='Metabolome']<-'MET';z$Block[z$Block=='POPs']<-'POP';at<-match(key(p),key(z));err<-max(abs(p$X-z$BX[at]),abs(p$Y-z$BY[at]));stopifnot(!anyNA(at),err<1e-10);checks[[pair[1]]]<-data.frame(Model=pair[1],Max_coordinate_difference=err,N_individuals=34,N_block_rows=nrow(p),Source='DevelopmentPlotInputs/INDIVIDUAL_BLOCK_STAR_SEGMENTS.tsv')
}
oldcia<-read.delim(file.path(src,'03_Tables/DDEContinuous/RESPONSE_ONLY_CIA_PROJECTIONS.tsv'))
for(scenario in c('Global','Within_Site')){p<-coords[[paste0('CIA_',scenario,'_35')]];z<-oldcia[oldcia$Analysis==scenario,];at<-match(key(p),key(z));err<-max(abs(p$X-z$X[at]),abs(p$Y-z$Y[at]));stopifnot(!anyNA(at),err<1e-10);checks[[scenario]]<-data.frame(Model=paste0('CIA_',scenario,'_35'),Max_coordinate_difference=err,N_individuals=35,N_block_rows=nrow(p),Source='DDEContinuous/RESPONSE_ONLY_CIA_PROJECTIONS.tsv (molecular coordinates only)')}
# Recover RNA PCA fitted only to the 35 matched animals; all expressed features, no sex-selected panel.
f<-C$Global$pca$RNA;coords[['RNA_PCA_frozen_35']]<-add('RNA_PCA_frozen_35','Global','RNA',ids,f$li)
models[['RNA_PCA_frozen_35']]<-data.frame(Model='RNA_PCA_frozen_35',N=35,Blocks='RNA',Fitted_object='04_Models/CONTINUOUS_SENSITIVITY_CIA_FITS.rds',Object_selector='Global$pca$RNA',Coordinates='li: frozen RNA PCA scores',Chemistry='Excluded',Weighting='14516 blind-VST genes, centered and sample-SD scaled; row weights 1/35',Site_adjustment='None',Axes=paste0('Frozen PC1 ',round(100*f$eig[1]/sum(f$eig),2),'%; PC2 ',round(100*f$eig[2]/sum(f$eig),2),'%'),Stage_metadata='ZP1_Maturity, length-based recorded class',Original_script='21_dde_provenance_continuous_response.R (RNA PCA section only)')
# Established unsupervised ZP1 RNA QC representation, without any sex-panel gene filter.
rlogfile<-file.path(zp,'project/SexBaseline_Paper1_DESeq2_T2/02_global_QC_PCA_PERMANOVA/04_final_matrices/RLOG_final_wild_all_with_ANIMAL_031_TOKEN_samples_x_genes.csv')
z<-read.csv(rlogfile,row.names=1,check.names=FALSE);X<-as.matrix(z);storage.mode(X)<-'double';traits<-read.csv(file.path(zp,'project/Ind_traits.csv'));wild48<-traits$Sample[traits$Site!='CC' & traits$Sample!='ANIMAL_031_TOKEN' & traits$Sex %in% c('Female','Male')];stopifnot(length(wild48)==48,all(c(ids,wild48) %in% rownames(X)))
responses<-list(RNA_VST_35=as.matrix(C$Global$pca$RNA$tab));rna35<-responses$RNA_VST_35;met35<-as.matrix(C$Global$pca$MET$tab);stopifnot(identical(rownames(rna35),ids),identical(rownames(met35),ids))
# Equal-trace full RNA-MET response preserves all dimensions, with no POP data.
responses[['RNA_MET_equalTrace_35']]<-cbind(rna35/sqrt(sum(rna35^2)),met35/sqrt(sum(met35^2)))/sqrt(2)
for(nm in c('RNA_PCA_rlog_35','RNA_PCA_rlog_48')){
 use<-if(endsWith(nm,'_35'))ids else wild48;y<-X[use,,drop=FALSE];y<-y[,apply(y,2,sd)>0,drop=FALSE];p<-prcomp(y,center=TRUE,scale.=FALSE,rank.=2)
 coords[[nm]]<-add(nm,'Global','RNA',use,p$x)
 models[[nm]]<-data.frame(Model=nm,N=length(use),Blocks='RNA',Fitted_object='New descriptive PCA from frozen ZP1 QC RNA matrix',Object_selector='prcomp(center=TRUE, scale.=FALSE)',Coordinates='New PCA scores for the indicated sample membership; axes not equivalent across fits',Chemistry='Excluded',Weighting=paste(ncol(y),'QC rlog genes, centered, no gene variance scaling'),Site_adjustment='None in PCA construction; QC RNA transform has Site design',Axes=paste0('PC1 ',round(100*p$sdev[1]^2/sum(p$sdev^2),2),'%; PC2 ',round(100*p$sdev[2]^2/sum(p$sdev^2),2),'%'),Stage_metadata='Recorded Maturity in ZP1 metadata; length-based proxy',Original_script='New supplementary descriptive PCA; no predictive gene selection')
 responses[[if(length(use)==35)'RNA_rlog_35'else 'RNA_rlog_48']]<-y
}
all<-do.call(rbind,coords);md<-traits[match(all$Sample,traits$Sample),];stopifnot(!anyNA(md$Sample));all$Stage<-md$Maturity;all$Sex<-as.character(md$Sex);all$Sex[!all$Sex %in% c('Female','Male')]<-'Undetermined';all$Site<-md$Site;all$TL<-md$TL
write(all,'ORDINATION_COORDINATES');write(do.call(rbind,models),'ORDINATION_MODEL_PROVENANCE');write(do.call(rbind,checks),'FROZEN_COORDINATE_VERIFICATION')
# Native reference limits and ellipse vertices are retained for exact approved-figure verification.
for(n in c('SHARED_AXES_LIMITS','BLOCK_ELLIPSE_PARAMETERS','BLOCK_ELLIPSE_VERTICES','VERIFIED_GROUP_COUNTS')){d<-read.delim(file.path(src,'03_Tables/DevelopmentPlotInputs',paste0(n,'.tsv')));write(d,paste0('ORIGINAL_APPROVED_',n))}
saveRDS(list(responses=responses,meta35=meta35,traits=traits,global_rna_pca_eigenvalues=f$eig),file.path(out,'01_Scripts/DESCRIPTIVE_RESPONSES.rds'))
capture.output(sessionInfo(),file=file.path(out,'01_Scripts/SESSION_INFO_RECOVERY.txt'))
cat('RECOVERED: frozen MCIA global35/global34/adjusted34; CIA global35/adjusted35; native RNA PCA35; new QC RNA PCA35/48\n')
