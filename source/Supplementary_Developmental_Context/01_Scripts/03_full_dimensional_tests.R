# Prespecified descriptive associations in full molecular spaces; no MCIA/CIA or predictive refits.
a<-commandArgs(TRUE);out<-normalizePath(a[1]);x<-readRDS(file.path(out,'01_Scripts/DESCRIPTIVE_RESPONSES.rds'));suppressPackageStartupMessages(library(vegan));suppressPackageStartupMessages(library(permute));B<-4999L;set.seed(20261210)
write<-function(d,n)write.table(d,file.path(out,'03_Tables',paste0(n,'.tsv')),sep='\t',row.names=FALSE,quote=TRUE,na='')
results<-list();dispersions<-list();support<-list();permutation_record<-list()
for(name in names(x$responses)){
 Y<-x$responses[[name]];ids<-rownames(Y);meta<-x$traits[match(ids,x$traits$Sample),];stopifnot(identical(as.character(meta$Sample),ids));meta$Stage<-factor(meta$Maturity,levels=c('Juvenile','Sub-adult','Adult'));meta$Site<-droplevels(factor(meta$Site));meta$Sex<-as.character(meta$Sex);meta$logTL<-log10(meta$TL)
 scenarios<-list(Stage_unadjusted=list(rhs=~Stage,term='Stage',known=FALSE,restricted=FALSE),Stage_after_Site=list(rhs=~Site+Stage,term='Stage',known=FALSE,restricted=TRUE),Stage_after_Site_Sex=list(rhs=~Site+Sex+Stage,term='Stage',known=TRUE,restricted=TRUE),Length_after_Site_Sex=list(rhs=~Site+Sex+logTL,term='logTL',known=TRUE,restricted=TRUE))
 for(sc in names(scenarios)){
  z<-scenarios[[sc]];use<-if(z$known)which(meta$Sex %in% c('Female','Male'))else seq_len(nrow(meta));m<-meta[use,,drop=FALSE];m$Site<-droplevels(m$Site);m$Sex<-factor(m$Sex,levels=c('Female','Male'));yy<-Y[use,,drop=FALSE];design<-model.matrix(z$rhs,m);rank<-qr(design)$rank;df<-nrow(m)-rank
  support[[length(support)+1]]<-data.frame(Response=name,Test=sc,N=nrow(m),Design=paste(deparse(z$rhs),collapse=''),Rank=rank,Columns=ncol(design),Residual_df=df,Full_rank=rank==ncol(design),Sites_with_multiple_stages=sum(vapply(split(m$Stage,m$Site),function(v)length(unique(v))>1,logical(1))),Minimum_stage_n=min(table(m$Stage)),Sex_adjusted=z$known)
  if(rank<ncol(design)||df<3){results[[length(results)+1]]<-data.frame(Response=name,Test=sc,N=nrow(m),Term=z$term,Term_df=NA,Residual_df=df,R2_total=NA,R2_partial=NA,Pseudo_F=NA,P=NA,Permutations=0,Permutation_MCSE=NA,Restriction='Not tested',Status='Not estimable or insufficient residual degrees of freedom');next}
  ctrl<-how(nperm=B);if(z$restricted)setBlocks(ctrl)<-m$Site
  perms<-shuffleSet(nrow(m),nset=B,control=ctrl);if(z$restricted)stopifnot(all(apply(perms,1,function(v)identical(as.character(m$Site[v]),as.character(m$Site)))))
  D<-dist(yy,method='euclidean');f<-as.formula(paste('D',paste(deparse(z$rhs),collapse='')));environment(f)<-environment()
  cat('Full-dimensional test:',name,sc,'n=',nrow(m),'residual df=',df,'\n');flush.console()
  fit<-adonis2(f,data=m,permutations=perms,by='margin');row<-fit[z$term,,drop=FALSE];SS<-row$SumOfSqs;RSS<-fit['Residual','SumOfSqs'];P<-row$`Pr(>F)`
  results[[length(results)+1]]<-data.frame(Response=name,Test=sc,N=nrow(m),Term=z$term,Term_df=row$Df,Residual_df=fit['Residual','Df'],R2_total=row$R2,R2_partial=SS/(SS+RSS),Pseudo_F=row$F,P=P,Permutations=nrow(perms),Permutation_MCSE=sqrt(P*(1-P)/(nrow(perms)+1)),Restriction=if(z$restricted)'Free permutations within Site; reduced-model marginal test'else 'Unrestricted; marginal test',Status='Exploratory association; not a causal developmental test')
  permutation_record[[paste(name,sc)]]<-list(Sample=m$Sample,Site=as.character(m$Site),Permutations=perms)
 }
 # Dispersion uses full molecular distances and stage spatial medians; same source data.
 D<-dist(Y);bd<-betadisper(D,meta$Stage,type='median',bias.adjust=TRUE)
 for(restricted in c(FALSE,TRUE)){
  ctrl<-how(nperm=B);if(restricted)setBlocks(ctrl)<-meta$Site
  pp<-shuffleSet(nrow(meta),nset=B,control=ctrl);test<-permutest(bd,permutations=pp)
  dispersions[[length(dispersions)+1]]<-data.frame(Response=name,N=nrow(meta),Group_df=nlevels(meta$Stage)-1,Residual_df=nrow(meta)-nlevels(meta$Stage),Dispersion='Distance to stage spatial median; small-sample bias adjustment',Restriction=if(restricted)'Within Site'else 'Unrestricted',F=test$tab$F[1],P=test$tab$`Pr(>F)`[1],Permutations=nrow(pp),Juvenile_mean=mean(bd$distances[meta$Stage=='Juvenile']),Subadult_mean=mean(bd$distances[meta$Stage=='Sub-adult']),Adult_mean=mean(bd$distances[meta$Stage=='Adult']))
 }
}
r<-do.call(rbind,results);r$BH_all_prespecified_association_tests<-p.adjust(r$P,'BH');write(r,'DEVELOPMENTAL_CONTEXT_RESULTS');write(do.call(rbind,dispersions),'DEVELOPMENTAL_DISPERSION');write(do.call(rbind,support),'DEVELOPMENTAL_DESIGN_SUPPORT');saveRDS(permutation_record,file.path(out,'01_Scripts/PERMUTATION_RECORD.rds'))
# Display-only between-stage SS; no inference on the two plotted axes.
p<-read.delim(file.path(out,'03_Tables/ORDINATION_COORDINATES.tsv'));display<-list()
for(group in split(p,paste(p$Model,p$Block,sep='::'))){
 xx<-as.matrix(group[,c('X','Y')]);total<-sum(sweep(xx,2,colMeans(xx),'-')^2);resid<-sum(vapply(split(seq_len(nrow(group)),group$Stage),function(i)sum(sweep(xx[i,,drop=FALSE],2,colMeans(xx[i,,drop=FALSE]),'-')^2),numeric(1)))
 display[[length(display)+1]]<-data.frame(Model=group$Model[1],Block=group$Block[1],N=nrow(group),Displayed_stage_R2=1-resid/total,Scope='Descriptive first-two-axis geometry only; no P value; not a full-dimensional effect estimate')
}
write(do.call(rbind,display),'DEVELOPMENTAL_CONTEXT_SENSITIVITY');capture.output(sessionInfo(),file=file.path(out,'01_Scripts/SESSION_INFO_TESTS.txt'));cat('FULL-DIMENSIONAL MOLECULAR TESTS COMPLETE\n')
