# No-non-adult (24-animal) repaired validation: planning, audit and tables (no fitting here).
# Requires stage3_inner.R and final48/final48_engine.R (final48_assemble, final48_tables).
#
# Cohort: the 24 adult wild known-sex animals (12 F / 12 M), the same rule as
# the paper's NoJuvenile model (tolower(Maturity) != "non-adult").
# Seeds: the full-48 validation formula, with j = the animal's row in the 48-animal table,
# and j = 0 for the final 24-animal model (20260722 + j; folds seed + 1000; inner seeds
# 260724 + j + f * 10000).

adult24_cohort <- function(metadata) {
 keep <- tolower(metadata$Maturity) == 'adult'
 stopifnot(nrow(metadata) == 48L, !anyNA(keep))
 z <- metadata[keep, , drop = FALSE]
 stopifnot(nrow(z) == 24L, sum(z$Sex == 'Female') == 12L, sum(z$Sex == 'Male') == 12L,
           !anyDuplicated(z$Sample), !('ANIMAL_031_TOKEN' %in% z$Sample), !('final' %in% z$Sample))
 z
}

a24_case <- function(key, training, sex, new, j, fold_maker, cfg) {
 seed <- 20260722L + j
 ids <- fold_maker(sex, cfg$folds, seed + 1000L)
 stopifnot(length(ids) == length(training), setequal(unique(ids), seq_len(cfg$folds)))
 for (f in seq_len(cfg$folds)) {
  stopifnot(all(c('Female', 'Male') %in% sex[ids == f]),          # penalty choice sees both sexes
            min(table(factor(sex[ids != f], levels = c('Female', 'Male')))) >= 5L)   # five-fold keepX tuning needs >= 5 per sex
 }
 list(key = key, training = training, new = new, inner_ids = ids, outer_seed = seed,
      inner_seeds = 260724L + j + seq_len(cfg$folds) * 10000L)
}

# external: never-fitted animals outside the 48 (ANIMAL_031_TOKEN and the captive CC animals).
adult24_plan <- function(metadata48, fold_maker, external, cfg = stage3_config()) {
 cohort <- adult24_cohort(metadata48)
 excluded <- setdiff(metadata48$Sample, cohort$Sample)
 new <- c(excluded, external)
 stopifnot(length(excluded) == 24L, length(external) >= 1L, !anyDuplicated(new),
           !any(new %in% cohort$Sample), !any(external %in% metadata48$Sample))
 cases <- lapply(seq_len(nrow(cohort)), function(i) {
  a24_case(cohort$Sample[i], cohort$Sample[-i], cohort$Sex[-i], cohort$Sample[i],
           match(cohort$Sample[i], metadata48$Sample), fold_maker, cfg)
 })
 names(cases) <- cohort$Sample
 final <- a24_case('final', cohort$Sample, cohort$Sex, new, 0L, fold_maker, cfg)
 list(cohort = cohort$Sample, excluded = excluded, external = external, new = new, cases = cases, final = final)
}

a24_case_jobs <- function(trial, case) {
 out <- list()
 id <- sprintf('%s_%s_outer', trial, case$key)
 out[[id]] <- list(id = id, trial = trial, kind = 'outer', case = case$key, training = case$training, new = case$new, seed = case$outer_seed)
 for (f in seq_along(case$inner_seeds)) {
  tr <- case$training[case$inner_ids != f]; va <- case$training[case$inner_ids == f]
  stopifnot(!any(tr %in% va), setequal(c(tr, va), case$training), !any(case$new %in% c(tr, va)))
  id <- sprintf('%s_%s_inner_%02d', trial, case$key, f)
  out[[id]] <- list(id = id, trial = trial, kind = 'inner', case = case$key, fold = f, training = tr, validation = va, seed = case$inner_seeds[f])
 }
 out
}

# Queue: the 12 final-model jobs first (they double as a real-data smoke test and give the
# locked predictions early), then every T2 validation job, then every T3 one. T3 runs after
# T2 so it reuses T2's label-free references and networks rather than waiting on their locks.
adult24_jobs <- function(plan) {
 final <- c(a24_case_jobs('T2', plan$final), a24_case_jobs('T3', plan$final))
 validation <- do.call(c, lapply(c('T2', 'T3'), function(trial) do.call(c, unname(lapply(plan$cases, function(z) a24_case_jobs(trial, z))))))
 jobs <- c(final, validation)
 stopifnot(length(final) == 12L, length(jobs) == 12L + 12L * length(plan$cases), !anyDuplicated(names(jobs)))
 list(final = final, validation = validation)
}

# P(a male scores above a female), ties count one half. Never flips direction.
a24_auc <- function(truth, score) {
 stopifnot(length(truth) == length(score), all(truth %in% c('Female', 'Male')), all(is.finite(score)))
 m <- score[truth == 'Male']; f <- score[truth == 'Female']
 stopifnot(length(m) > 0L, length(f) > 0L)
 mean(outer(m, f, function(a, b) (a > b) + .5 * (a == b)))
}

a24_metrics <- function(tab) {
 rows <- lapply(split(tab, tab$Trial), function(d) {
  stopifnot(!anyDuplicated(d$Sample))
  data.frame(Trial = d$Trial[1], Animals = nrow(d), Correct = sum(d$Truth == d$Predicted),
             Accuracy = mean(d$Truth == d$Predicted),
             BalancedAccuracy = mean(c(mean(d$Predicted[d$Truth == 'Female'] == 'Female'),
                                       mean(d$Predicted[d$Truth == 'Male'] == 'Male'))),
             AUC = a24_auc(d$Truth, d$P_Male), Zero_gene_models = sum(d$Genes == 0L), row.names = NULL)
 })
 do.call(rbind, unname(rows))
}

# assembled: final48_assemble() values, one held-out animal each.
a24_oof_tables <- function(assembled, metadata) {
 pred <- do.call(rbind, lapply(unname(assembled), function(z) {
  f <- z$fit; s <- z$new
  stopifnot(length(s) == 1L, length(f$probability) == 1L, s %in% metadata$Sample, !(s %in% z$training_samples))
  p <- unname(f$probability); i <- match(s, metadata$Sample)
  data.frame(Trial = z$trial, Sample = s, Truth = metadata$Sex[i], Maturity = metadata$Maturity[i], Site = metadata$Site[i],
             P_Male = p, Predicted = if (p >= .5) 'Male' else 'Female',
             Genes = sum(abs(f$nonzero$Coefficient) > 1e-12), Fraction = f$fraction, row.names = NULL)
 }))
 genes <- do.call(rbind, lapply(unname(assembled), function(z) {
  v <- z$fit$nonzero; v <- v[abs(v$Coefficient) > 1e-12, , drop = FALSE]
  if (!nrow(v)) return(NULL)
  data.frame(Trial = z$trial, Sample = z$new, Gene = v$Gene, Coefficient = v$Coefficient, row.names = NULL)
 }))
 list(predictions = pred, genes = genes)
}

# Audit only (after selection; never feeds a model): where ZP1 stands in one T2 fit.
# term_p is the original safe_anova_term_p, so Site_P is the statistic the site filter used.
adult24_zp1_audit <- function(job, expression, meta, selection, assignments, clean, term_p, threshold) {
 stopifnot(identical(rownames(expression), as.character(meta$Sample)))
 out <- data.frame(Job = job, Training = nrow(meta), ZP1_present = FALSE, Female_minus_Male = NA_real_, Site_P = NA_real_,
                   Excluded_by_site_filter = NA, Sex_after_Site_P = NA_real_, In_sPLSDA_panel = NA, In_selected_module = NA,
                   In_candidates = NA, In_ranking = NA, Rank = NA_integer_, In_top30 = NA, stringsAsFactors = FALSE)
 key <- colnames(expression)[clean(colnames(expression)) == 'ZP1']
 if (length(key) != 1L) return(out)
 d <- data.frame(Expression = as.numeric(expression[, key]), Site = factor(meta$Site), Sex = factor(meta$Sex, levels = c('Female', 'Male')))
 out$ZP1_present <- TRUE
 out$Female_minus_Male <- mean(d$Expression[d$Sex == 'Female']) - mean(d$Expression[d$Sex == 'Male'])
 out$Site_P <- term_p(Expression ~ Site, d, 'Site')
 out$Excluded_by_site_filter <- !is.na(out$Site_P) && out$Site_P < threshold
 out$Sex_after_Site_P <- term_p(Expression ~ Site + Sex, d, 'Sex')
 out$In_sPLSDA_panel <- any(clean(selection$panel) == 'ZP1')
 module <- assignments$Module[match(key, assignments$Gene)]
 out$In_selected_module <- !is.na(module) && module %in% selection$modules
 out$In_candidates <- out$In_sPLSDA_panel || out$In_selected_module
 out$Rank <- match(key, selection$ranking$Gene)
 out$In_ranking <- !is.na(out$Rank)
 out$In_top30 <- key %in% selection$genes
 out
}

a24_coef <- function(z, gene = 'ZP1') {
 v <- z$fit$nonzero; i <- match(gene, v$Gene)
 if (is.na(i)) 0 else v$Coefficient[i]
}

# Self-test on synthetic data: base R and glmnet only. Thresholds are deliberately loose so a
# correct program cannot fail by bad luck; the leak and seed checks are exact.
adult24_selftest <- function() {
 cfg <- stage3_config()
 meta <- data.frame(Sample=paste0('A',1:48), Sex=c(rep('Female',12),rep('Male',12),rep('Female',10),rep('Male',14)), Maturity=c(rep('Adult',24),rep('Sub-adult',13),rep('Juvenile',11)), Site=rep(c('S1','S2'),24))
 fold <- function(y,k,seed) {set.seed(seed); z<-integer(length(y)); for(s in unique(y)){i<-which(y==s);z[i]<-sample(rep(seq_len(k),length.out=length(i)))};z}
 p <- adult24_plan(meta,fold,c('X1','X2'),cfg); q<-adult24_jobs(p); jobs<-c(q$final,q$validation)
 stopifnot(length(p$cohort)==24, length(jobs)==300, length(q$final)==12, length(q$validation)==288, length(p$new)==26)
 for(j in jobs) {
  stopifnot(all(j$training %in% p$cohort), !any(p$new %in% j$training), !any(j$validation %in% j$training), !any(j$new %in% j$training))
  if(j$case!='final') stopifnot(!j$case %in% j$training)
  b<-jobs[[sub('^T2_','T3_',j$id)]]
  if(j$trial=='T2') stopifnot(identical(j$training,b$training),identical(j$seed,b$seed),identical(j$validation,b$validation))
 }
 bad<-meta;bad$Maturity[1]<-'Juvenile'
 stopifnot(inherits(try(adult24_plan(bad,fold,'X1',cfg),silent=TRUE),'try-error'))
 stopifnot(a24_auc(c('Male','Female'),c(.1,.9))==0)
 # Exercise real penalty paths and final assembly, not only queue bookkeeping.
 set.seed(91)
 samples<-c(meta$Sample,'X1','X2'); x<-matrix(rnorm(length(samples)*8),length(samples),8,dimnames=list(samples,paste0('G',1:8)))
 x[meta$Sample[meta$Sex=='Male'],'G1']<-x[meta$Sample[meta$Sex=='Male'],'G1']+4
 cohort<-meta[match(p$cohort,meta$Sample),]
 assemble_test<-function(case) {
  inn<-lapply(1:5,function(f) {
   j<-jobs[[sprintf('T2_%s_inner_%02d',case$key,f)]];d<-stage3_design(x[j$training,])
   path<-stage3_path(d$x,as.numeric(meta$Sex[match(j$training,meta$Sample)]=='Male'),cfg)
   list(training_samples=j$training,validation_samples=j$validation,predictions=stage3_predictions(path,stage3_apply(d,x[j$validation,,drop=FALSE])))
  })
  outer<-list(training_samples=case$training,raw=x[case$training,,drop=FALSE],new_raw=x[case$new,,drop=FALSE],selection=NULL)
  final48_assemble('T2',case,inn,outer,cohort,cfg)
 }
 final<-assemble_test(p$final)
 stopifnot(length(final$fit$probability)==26,all(is.finite(final$fit$probability)))
 oof<-lapply(p$cases,assemble_test);tb<-a24_oof_tables(oof,cohort)
 stopifnot(nrow(tb$predictions)==24,a24_metrics(tb$predictions)$AUC>.8)
 cat('PASS adult24: 24 adults, 300 jobs, shared trial folds, held-out/non-adult separation, cohort guard, fixed AUC direction\n')
}
