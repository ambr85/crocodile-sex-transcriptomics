w <- readRDS('manuscript_figures_FROM_REPAIRED_RUNS_2026-11-24/data/repaired_discovery/wgcna.rds')
out <- 'outputs/sex_manuscript_supplement/S6_build'
stopifnot(nrow(w$module_assignments)==14795L, length(unique(w$module_assignments$Gene))==14795L)
stopifnot(nrow(w$module_trait_long)==84L, nrow(w$candidate_axis_associations)==26L, nrow(w$candidate_modules)==18L)
a <- w$module_assignments
a$Candidate_module <- a$Module %in% w$candidate_modules$Module
write.csv(a,file.path(out,'Gene_modules.csv'),row.names=FALSE,na='')
write.csv(w$module_trait_long,file.path(out,'Module_associations.csv'),row.names=FALSE,na='')
write.csv(w$candidate_axis_associations,file.path(out,'Candidate_associations.csv'),row.names=FALSE,na='')
m <- unique(w$module_trait_long[c('Module','ModuleLabel','ModuleColor','ModuleSize')])
m$Candidate_module <- m$Module %in% w$candidate_modules$Module
m$Unassigned <- m$Module=='ME0'
m <- m[order(m$ModuleLabel),]
stopifnot(nrow(m)==28L,sum(m$ModuleSize)==14795L,sum(m$Candidate_module)==18L)
write.csv(m,file.path(out,'Modules.csv'),row.names=FALSE,na='')
cat('Exported 14795 gene assignments, 28 modules, 84 associations, 26 candidate associations. No models refitted.\n')
