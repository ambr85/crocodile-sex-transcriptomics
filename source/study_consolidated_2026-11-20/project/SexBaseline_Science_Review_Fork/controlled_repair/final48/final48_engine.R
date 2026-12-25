# Final all-48 model: planning and assembly (pure functions, no fitting).
# Recipe = one outer case of the full-48 validation (full48_execution/engine.R) with
# training = all 48 wild known-sex animals and test = animals never used in any fit
# (ANIMAL_031_TOKEN, sex undetermined; the 5 captive CC animals).
#
# Seeds follow the validation formula at j = 0 (20260722 + j; folds seed + 1000;
# inner seeds 260724 + j + f * 10000), so the final fit is one more case of the
# same design rather than a newly tuned procedure.

final48_plan <- function(metadata, fold_maker, new, cfg = stage3_config()) {
 stopifnot(nrow(metadata) == 48L, !anyDuplicated(metadata$Sample), all(metadata$Sex %in% c('Female', 'Male')),
           length(new) >= 1L, !anyDuplicated(new), !any(new %in% metadata$Sample))
 seed <- 20260722L
 ids <- fold_maker(metadata$Sex, cfg$folds, seed + 1000L)
 stopifnot(length(ids) == 48L, setequal(unique(ids), seq_len(cfg$folds)))
 for (f in seq_len(cfg$folds)) stopifnot(all(c('Female', 'Male') %in% metadata$Sex[ids == f]))
 list(training = metadata$Sample, new = new, inner_ids = ids, outer_seed = seed,
      inner_seeds = 260724L + seq_len(cfg$folds) * 10000L)
}

final48_jobs <- function(plan) {
 jobs <- list()
 for (trial in c('T2', 'T3')) {
  id <- paste0(trial, '_outer')
  jobs[[id]] <- list(id = id, trial = trial, kind = 'outer', training = plan$training, new = plan$new, seed = plan$outer_seed)
  for (f in seq_along(plan$inner_seeds)) {
   id <- sprintf('%s_inner_%02d', trial, f)
   tr <- plan$training[plan$inner_ids != f]; va <- plan$training[plan$inner_ids == f]
   stopifnot(!any(tr %in% va), setequal(c(tr, va), plan$training), !any(plan$new %in% c(tr, va)))
   jobs[[id]] <- list(id = id, trial = trial, kind = 'inner', fold = f, training = tr, validation = va, seed = plan$inner_seeds[f])
  }
 }
 # Outer groups (48 animals, longest) first, so they never wait at the end of the queue.
 jobs[order(vapply(jobs, function(j) j$kind != 'outer', logical(1)))]
}

# inner: the 5 inner results (stage3_inner_fit values) in fold order.
# outer: list(training_samples, raw = 48-row selected-gene matrix, new_raw = new-animal rows, selection).
final48_assemble <- function(trial, plan, inner, outer, metadata, cfg = stage3_config()) {
 stopifnot(length(inner) == length(plan$inner_seeds))
 predictions <- matrix(NA_real_, length(plan$training), length(cfg$fractions), dimnames = list(plan$training, NULL))
 for (f in seq_along(inner)) {
  z <- inner[[f]]
  stopifnot(identical(z$training_samples, plan$training[plan$inner_ids != f]),
            identical(z$validation_samples, plan$training[plan$inner_ids == f]),
            !any(plan$new %in% c(z$training_samples, z$validation_samples)),
            nrow(z$predictions) == length(z$validation_samples), ncol(z$predictions) == length(cfg$fractions))
  predictions[z$validation_samples, ] <- z$predictions
 }
 stopifnot(!anyNA(predictions))
 sex <- metadata$Sex[match(plan$training, metadata$Sample)]
 truth <- as.numeric(sex == 'Male')
 cvm <- colMeans(stage3_deviance(predictions, truth, cfg)); index <- which.min(cvm)
 stopifnot(identical(outer$training_samples, plan$training), identical(rownames(outer$raw), plan$training),
           identical(rownames(outer$new_raw), plan$new), identical(colnames(outer$new_raw), colnames(outer$raw)))
 d <- stage3_design(outer$raw)
 fit <- stage3_final(d, sex, outer$new_raw, index, cfg)
 stopifnot(length(fit$probability) == length(plan$new), all(is.finite(fit$probability)))
 fit$probability <- setNames(as.numeric(fit$probability), plan$new)
 list(trial = trial, training_samples = plan$training, new = plan$new, inner_ids = plan$inner_ids,
      inner_predictions = predictions, inner_truth = truth, cvm = cvm, index = index, fit = fit,
      selection = outer$selection,
      scope = 'Final all-48 fit; penalty chosen by 5-fold CV over the 48; its accuracy is the full-48 LOOCV estimate, not these predictions')
}

final48_tables <- function(finals) {
 pred <- do.call(rbind, lapply(finals, function(z) {
  f <- z$fit; g <- sum(abs(f$nonzero$Coefficient) > 1e-12)
  data.frame(Trial = z$trial, Sample = names(f$probability), P_Male = unname(f$probability),
             Call = ifelse(f$probability >= .5, 'Male', 'Female'), Genes = g, Fraction = f$fraction,
             row.names = NULL)
 }))
 genes <- do.call(rbind, lapply(finals, function(z) {
  v <- z$fit$nonzero; v <- v[abs(v$Coefficient) > 1e-12, , drop = FALSE]
  if (!nrow(v)) return(NULL)
  v <- v[order(-abs(v$Coefficient)), , drop = FALSE]
  data.frame(Trial = z$trial, Gene = v$Gene, Coefficient = v$Coefficient, row.names = NULL)
 }))
 list(predictions = pred, genes = genes)
}

# Self-test on synthetic data: no packages beyond base R and glmnet.
final48_selftest <- function() {
 cfg <- stage3_config()
 set.seed(7)
 meta <- data.frame(Sample = paste0('S', 1:48), Sex = rep(c('Female', 'Male'), c(22, 26)))
 new <- c('N1', 'N2', 'N3', 'N4')
 newsex <- c('Female', 'Male', 'Female', 'Male')
 allsex <- c(meta$Sex, newsex)
 x <- matrix(rnorm(52 * 10), 52, 10, dimnames = list(c(meta$Sample, new), paste0('G', 1:10)))
 x[allsex == 'Male', 'G1'] <- x[allsex == 'Male', 'G1'] + 3      # planted sex gene
 fold <- function(y, k, seed) { set.seed(seed); out <- integer(length(y))
  for (cl in unique(y)) { i <- which(y == cl); out[i] <- sample(rep(1:k, length.out = length(i))) }; out }
 plan <- final48_plan(meta, fold, new, cfg)
 jobs <- final48_jobs(plan)
 stopifnot(length(jobs) == 12L, !anyDuplicated(names(jobs)), all(vapply(jobs[1:2], `[[`, character(1), 'kind') == 'outer'))
 stopifnot(inherits(try(final48_plan(rbind(meta[-1, ], data.frame(Sample = 'N1', Sex = 'Male')), fold, new, cfg), silent = TRUE), 'try-error'))
 y <- as.numeric(meta$Sex == 'Male')
 finals <- list()
 for (trial in c('T2', 'T3')) {
  inner <- lapply(1:5, function(f) {
   j <- jobs[[sprintf('%s_inner_%02d', trial, f)]]
   d <- stage3_design(x[j$training, ]); p <- stage3_path(d$x, y[match(j$training, meta$Sample)], cfg)
   list(training_samples = j$training, validation_samples = j$validation,
        predictions = stage3_predictions(p, stage3_apply(d, x[j$validation, , drop = FALSE])))
  })
  outer <- list(training_samples = plan$training, raw = x[plan$training, ], new_raw = x[new, , drop = FALSE], selection = NULL)
  z <- final48_assemble(trial, plan, inner, outer, meta, cfg)
  manual <- matrix(NA_real_, 48, length(cfg$fractions), dimnames = list(plan$training, NULL))
  for (f in 1:5) manual[inner[[f]]$validation_samples, ] <- inner[[f]]$predictions
  stopifnot(z$index == which.min(colMeans(stage3_deviance(manual, y, cfg))),
            identical(names(z$fit$probability), new),
            identical(ifelse(z$fit$probability >= .5, 'Male', 'Female'), setNames(newsex, new)),
            'G1' %in% z$fit$nonzero$Gene)
  bad <- outer; bad$raw <- x[c(plan$training[-1], 'N1'), ]
  stopifnot(inherits(try(final48_assemble(trial, plan, inner, bad, meta, cfg), silent = TRUE), 'try-error'))
  finals[[trial]] <- z
 }
 tb <- final48_tables(finals)
 stopifnot(nrow(tb$predictions) == 8L, all(tb$genes$Gene[tb$genes$Trial == 'T2'][1] == 'G1'))
 cat('PASS final48 self-test: 12-job plan (outer first), no new animal in any fit, penalty index = 5-fold CV minimum,',
     'planted gene recovered, new animals called correctly, row-order guard trips.\n')
 invisible(TRUE)
}
