a<-commandArgs(TRUE);out<-normalizePath(a[1]);tab<-file.path(out,'03_Tables');x<-readRDS(file.path(out,'01_Scripts/DESCRIPTIVE_RESPONSES.rds'));r<-read.delim(file.path(tab,'DEVELOPMENTAL_CONTEXT_RESULTS.tsv'));perm<-readRDS(file.path(out,'01_Scripts/PERMUTATION_RECORD.rds'));rows<-list()
for(i in seq_len(nrow(r))){
 row<-r[i,];Y<-x$responses[[row$Response]];meta<-x$traits[match(rownames(Y),x$traits$Sample),];meta$Stage<-factor(meta$Maturity,levels=c('Juvenile','Sub-adult','Adult'));meta$Site<-factor(meta$Site);meta$Sex<-as.character(meta$Sex);meta$logTL<-log10(meta$TL)
 known<-row$Test %in% c('Stage_after_Site_Sex','Length_after_Site_Sex');use<-if(known)which(meta$Sex %in% c('Female','Male'))else seq_len(nrow(meta));m<-droplevels(meta[use,]);Y<-Y[use,,drop=FALSE]
 rhs<-switch(as.character(row$Test),Stage_unadjusted=~Stage,Stage_after_Site=~Site+Stage,Stage_after_Site_Sex=~Site+Sex+Stage,Length_after_Site_Sex=~Site+Sex+logTL)
 reduced<-switch(as.character(row$Test),Stage_unadjusted=~1,Stage_after_Site=~Site,Stage_after_Site_Sex=~Site+Sex,Length_after_Site_Sex=~Site+Sex)
 H<-function(f){X<-model.matrix(f,m);Q<-qr.Q(qr(X));tcrossprod(Q)};HF<-H(rhs);HR<-H(reduced);K<-tcrossprod(Y);ss<-sum((HF-HR)*K);rss<-sum((diag(nrow(K))-HF)*K);partial<-ss/(ss+rss)
 stopifnot(abs(partial-row$R2_partial)<1e-10,nrow(m)==row$N,nrow(m)-qr(model.matrix(rhs,m))$rank==row$Residual_df)
 pp<-perm[[paste(row$Response,row$Test)]];stopifnot(identical(as.character(m$Sample),as.character(pp$Sample)),nrow(pp$Permutations)==row$Permutations)
 if(row$Test!='Stage_unadjusted')stopifnot(all(apply(pp$Permutations,1,function(z)identical(as.character(m$Site[z]),as.character(m$Site)))))
 rows[[i]]<-data.frame(Response=row$Response,Test=row$Test,Independent_Gram_partial_R2=partial,Saved_partial_R2=row$R2_partial,Absolute_difference=abs(partial-row$R2_partial),N=row$N,Residual_df=row$Residual_df,Permutations_verified=row$Permutations)
}
write.table(do.call(rbind,rows),file.path(tab,'INDEPENDENT_STATISTICAL_VERIFICATION.tsv'),sep='\t',row.names=FALSE,quote=TRUE)
cat('PASS: independent full-dimensional Gram-matrix SS reproduce all 16 partial R-squared values; permutation restrictions verified\n')
