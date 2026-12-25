# No-juvenile (37-animal) repaired validation: planning, audit and tables (no fitting here).
# Requires stage3_inner.R and final48/final48_engine.R (final48_assemble, final48_tables).
#
# Cohort: the 37 sub-adult and adult wild known-sex animals (17 F / 20 M), the same rule as
# the paper's NoJuvenile model (tolower(Maturity) != "juvenile").
# Seeds: the full-48 validation formula, with j = the animal's row in the 48-animal table,
# and j = 0 for the final 37-animal model (20260722 + j; folds seed + 1000; inner seeds
# 260724 + j + f * 10000).

mature37_cohort <- function(metadata) {
 keep <- tolower(metadata$Maturity) != 'juvenile'
 stopifnot(nrow(metadata) == 48L, !anyNA(keep))
 z <- metadata[keep, , drop = FALSE]
 stopifnot(nrow(z) == 37L, sum(z$Sex == 'Female') == 17L, sum(z$Sex == 'Male') == 20L,
           !anyDuplicated(z$Sample), !('ANIMAL_031_TOKEN' %in% z$Sample), !('final' %in% z$Sample))
 z
}

m37_case <- function(key, training, sex, new, j, fold_maker, cfg) {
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
mature37_plan <- function(metadata48, fold_maker, external, cfg = stage3_config()) {
 cohort <- mature37_cohort(metadata48)
 juveniles <- setdiff(metadata48$Sample, cohort$Sample)
 new <- c(juveniles, external)
 stopifnot(length(juveniles) == 11L, length(external) >= 1L, !anyDuplicated(new),
           !any(new %in% cohort$Sample), !any(external %in% metadata48$Sample))
 cases <- lapply(seq_len(nrow(cohort)), function(i) {
  m37_case(cohort$Sample[i], cohort$Sample[-i], cohort$Sex[-i], cohort$Sample[i],
           match(cohort$Sample[i], metadata48$Sample), fold_maker, cfg)
 })
 names(cases) <- cohort$Sample
 final <- m37_case('final', cohort$Sample, cohort$Sex, new, 0L, fold_maker, cfg)
 list(cohort = cohort$Sample, juveniles = juveniles, external = external, new = new, cases = cases, final = final)
}

m37_case_jobs <- function(trial, case) {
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
mature37_jobs <- function(plan) {
 final <- c(m37_case_jobs('T2', plan$final), m37_case_jobs('T3', plan$final))
 validation <- do.call(c, lapply(c('T2', 'T3'), function(trial) do.call(c, unname(lapply(plan$cases, function(z) m37_case_jobs(trial, z))))))
 jobs <- c(final, validation)
 stopifnot(length(final) == 12L, length(jobs) == 12L + 12L * length(plan$cases), !anyDuplicated(names(jobs)))
 list(final = final, validation = validation)
}

# P(a male scores above a female), ties count one half. Never flips direction.
m37_auc <- function(truth, score) {
 stopifnot(length(truth) == length(score), all(truth %in% c('Female', 'Male')), all(is.finite(score)))
 m <- score[truth == 'Male']; f <- score[truth == 'Female']
 stopifnot(length(m) > 0L, length(f) > 0L)
 mean(outer(m, f, function(a, b) (a > b) + .5 * (a == b)))
}

m37_metrics <- function(tab) {
 rows <- lapply(split(tab, tab$Trial), function(d) {
  stopifnot(!anyDuplicated(d$Sample))
  data.frame(Trial = d$Trial[1], Animals = nrow(d), Correct = sum(d$Truth == d$Predicted),
             Accuracy = mean(d$Truth == d$Predicted),
             BalancedAccuracy = mean(c(mean(d$Predicted[d$Truth == 'Female'] == 'Female'),
                                       mean(d$Predicted[d$Truth == 'Male'] == 'Male'))),
             AUC = m37_auc(d$Truth, d$P_Male), Zero_gene_models = sum(d$Genes == 0L), row.names = NULL)
 })
 do.call(rbind, unname(rows))
}

# assembled: final48_assemble() values, one held-out animal each.
m37_oof_tables <- function(assembled, metadata) {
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
mature37_zp1_audit <- function(job, expression, meta, selection, assignments, clean, term_p, threshold) {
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

m37_coef <- function(z, gene = 'ZP1') {
 v <- z$fit$nonzero; i <- match(gene, v$Gene)
 if (is.na(i)) 0 else v$Coefficient[i]
}

# Self-test on synthetic data: base R and glmnet only. Thresholds are deliberately loose so a
# correct program cannot fail by bad luck; the leak and seed checks are exact.
mature37_selftest <- function() {
 cfg <- stage3_config()
 set.seed(11)
 mature <- data.frame(Sample = paste0('A', 1:37), Sex = rep(c('Female', 'Male'), c(17, 20)),
                      Maturity = rep(c('Adult', 'Sub-adult'), length.out = 37), Site = rep(paste0('S', 1:4), length.out = 37))
 juvenile <- data.frame(Sample = paste0('J', 1:11), Sex = rep(c('Female', 'Male'), c(5, 6)),
                        Maturity = 'Juvenile', Site = rep(c('S1', 'S2'), length.out = 11))
 meta48 <- rbind(mature, juvenile); meta48 <- meta48[sample(48), ]; rownames(meta48) <- NULL
 external <- c('X1', 'X2')
 fold <- function(y, k, seed) { set.seed(seed); out <- integer(length(y))
  for (cl in unique(y)) { i <- which(y == cl); out[i] <- sample(rep(seq_len(k), length.out = length(i))) }; out }
 plan <- mature37_plan(meta48, fold, external, cfg)
 q <- mature37_jobs(plan); jobs <- c(q$final, q$validation)
 cohort <- meta48[match(plan$cohort, meta48$Sample), ]

 # Queue shape and order.
 stopifnot(length(plan$cases) == 37L, length(q$final) == 12L, length(q$validation) == 444L, length(jobs) == 456L,
           names(jobs)[1] == 'T2_final_outer', names(jobs)[7] == 'T3_final_outer',
           all(vapply(q$validation[1:222], `[[`, character(1), 'trial') == 'T2'),
           all(vapply(q$validation[223:444], `[[`, character(1), 'trial') == 'T3'))
 # No juvenile or external animal fits anything; a held-out animal never meets its own fits.
 forbidden <- c(plan$juveniles, external)
 for (j in jobs) {
  stopifnot(!any(forbidden %in% j$training), !anyDuplicated(j$training))
  if (j$kind == 'inner') stopifnot(!any(forbidden %in% j$validation), !any(j$training %in% j$validation))
  if (j$kind == 'outer') stopifnot(!any(j$training %in% j$new))
  if (j$case != 'final') stopifnot(!(j$case %in% j$training), !(j$case %in% j$validation) || j$kind == 'outer')
  if (j$kind == 'outer' && j$case == 'final') stopifnot(identical(j$new, plan$new), identical(j$training, plan$cohort))
  if (j$kind == 'outer' && j$case != 'final') stopifnot(identical(j$new, j$case), length(j$training) == 36L)
 }
 # T2 and T3 share splits and seeds.
 for (id in grep('^T2_', names(jobs), value = TRUE)) {
  a <- jobs[[id]]; b <- jobs[[sub('^T2_', 'T3_', id)]]
  stopifnot(identical(a$training, b$training), identical(a$seed, b$seed), identical(a$validation, b$validation))
 }
 # Seed formula.
 j <- match('A1', meta48$Sample); z <- plan$cases[['A1']]
 stopifnot(z$outer_seed == 20260722L + j, identical(z$inner_seeds, 260724L + j + (1:5) * 10000L),
           plan$final$outer_seed == 20260722L, identical(plan$final$inner_seeds, 260724L + (1:5) * 10000L))
 # Guards trip.
 bad <- meta48; bad$Maturity[bad$Sample == 'A1'] <- 'Juvenile'
 stopifnot(inherits(try(mature37_plan(bad, fold, external, cfg), silent = TRUE), 'try-error'),
           inherits(try(mature37_plan(meta48, fold, 'A1', cfg), silent = TRUE), 'try-error'),
           inherits(try(mature37_plan(meta48, fold, 'J1', cfg), silent = TRUE), 'try-error'))

 # Assembly through the same final48_assemble used by the real run.
 samples <- c(meta48$Sample, external); allsex <- c(meta48$Sex, 'Female', 'Male')
 x <- matrix(rnorm(length(samples) * 10), length(samples), 10, dimnames = list(samples, paste0('G', 1:10)))
 x[allsex == 'Male', 'G1'] <- x[allsex == 'Male', 'G1'] + 3      # planted sex gene
 sex_of <- function(s) cohort$Sex[match(s, cohort$Sample)]
 fit_case <- function(trial, case) {
  inner <- lapply(seq_along(case$inner_seeds), function(f) {
   v <- jobs[[sprintf('%s_%s_inner_%02d', trial, case$key, f)]]
   d <- stage3_design(x[v$training, ]); p <- stage3_path(d$x, as.numeric(sex_of(v$training) == 'Male'), cfg)
   list(training_samples = v$training, validation_samples = v$validation,
        predictions = stage3_predictions(p, stage3_apply(d, x[v$validation, , drop = FALSE])))
  })
  outer <- list(training_samples = case$training, raw = x[case$training, ], new_raw = x[case$new, , drop = FALSE], selection = NULL)
  final48_assemble(trial, case, inner, outer, cohort, cfg)
 }
 oof <- lapply(plan$cases, function(case) fit_case('T2', case))
 tb <- m37_oof_tables(oof, cohort)
 m <- m37_metrics(tb$predictions)
 stopifnot(nrow(tb$predictions) == 37L, setequal(tb$predictions$Sample, plan$cohort), m$Animals == 37L, m$AUC > .8,
           m$BalancedAccuracy > .7, 'G1' %in% tb$genes$Gene)
 final <- fit_case('T2', plan$final)
 fp <- final$fit$probability
 stopifnot(identical(names(fp), plan$new), length(fp) == 13L, 'G1' %in% final$fit$nonzero$Gene,
           sum(ifelse(fp >= .5, 'Male', 'Female') == allsex[match(plan$new, samples)]) >= 9L,
           identical(nrow(final48_tables(list(T2 = final))$predictions), 13L))
 wrong <- list(training_samples = plan$final$training, raw = x[c(plan$final$training[-1], 'X1'), ], new_raw = x[plan$final$new, , drop = FALSE], selection = NULL)
 stopifnot(inherits(try(final48_assemble('T2', plan$final, lapply(1:5, function(f) NULL), wrong, cohort, cfg), silent = TRUE), 'try-error'))

 # AUC never flips; ties are one half.
 truth <- c('Male', 'Male', 'Female', 'Female')
 stopifnot(m37_auc(truth, c(.9, .8, .2, .1)) == 1, m37_auc(truth, c(.1, .2, .8, .9)) == 0, m37_auc(truth, rep(.5, 4)) == .5)

 # ZP1 audit.
 meta <- data.frame(Sample = paste0('Z', 1:20), Site = rep(c('S1', 'S2'), 10), Sex = rep(c('Female', 'Female', 'Male', 'Male'), 5))
 e <- matrix(rnorm(40), 20, 2, dimnames = list(meta$Sample, c('ZP1', 'G2')))
 e[meta$Site == 'S1', 'ZP1'] <- e[meta$Site == 'S1', 'ZP1'] + 10
 s <- list(panel = 'ZP1', modules = 'ME2', ranking = data.frame(Gene = 'G2'), genes = 'G2')
 a <- data.frame(Gene = c('ZP1', 'G2'), Module = c('ME1', 'ME2'))
 term <- function(f, d, name) stats::anova(stats::lm(f, data = d))[name, 'Pr(>F)']
 r <- mature37_zp1_audit('J', e, meta, s, a, identity, term, .001)
 stopifnot(r$ZP1_present, r$Excluded_by_site_filter, r$In_sPLSDA_panel, !r$In_selected_module, r$In_candidates, !r$In_ranking, is.na(r$Rank), !r$In_top30)
 s2 <- list(panel = 'G2', modules = 'ME1', ranking = data.frame(Gene = c('G2', 'ZP1')), genes = c('G2', 'ZP1'))
 r2 <- mature37_zp1_audit('J', e, meta, s2, a, identity, term, 0)
 stopifnot(!r2$Excluded_by_site_filter, !r2$In_sPLSDA_panel, r2$In_selected_module, r2$Rank == 2L, r2$In_top30)
 r3 <- mature37_zp1_audit('J', e[, 'G2', drop = FALSE], meta, s, a, identity, term, .001)
 stopifnot(!r3$ZP1_present, is.na(r3$Site_P))
 v <- list(fit = list(nonzero = data.frame(Gene = c('ZP1', 'G2'), Coefficient = c(-.7, .1))))
 stopifnot(m37_coef(v) == -.7, m37_coef(list(fit = list(nonzero = data.frame(Gene = 'G2', Coefficient = .1)))) == 0)

 cat('PASS mature37 self-test: 37 cases, 456 jobs (final first, T2 then T3), juveniles and external animals never fitted,',
     'exact seed formula, cohort guards trip, planted gene recovered through the real assembly, AUC never flips, ZP1 audit correct.\n')
 invisible(TRUE)
}
