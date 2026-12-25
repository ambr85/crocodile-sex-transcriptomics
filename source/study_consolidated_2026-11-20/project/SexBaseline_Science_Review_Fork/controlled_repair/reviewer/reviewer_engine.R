# Reviewer analyses (14 Nov 2026): baseline models and a ZP1-only model, all scored the same way.
# Pure functions only: no file access, no randomness except the seeded bootstrap.
#
# Models (outcome: Male = 1, Female = 0):
#   A        total length + body weight, elastic net
#   B        all expressed genes, elastic net
#   B_noZP1  all expressed genes except ZP1, elastic net (shows how much rests on ZP1)
#   C        all expressed genes + length + weight, elastic net, everything penalised
#   C_fixed  as C, but length and weight are never penalised (always in the model)
#   ZP1      ZP1 expression alone, plain logistic regression (one predictor: nothing to tune)
# Elastic net: glmnet alpha 0.5 (as the main pipeline), penalty chosen by leave-one-out
# cross-validation inside the training animals only (deviance, lambda.min), standardised
# on the training animals only. Expression is the training-only guarded rlog of each fold.

RV_MODELS <- c('A', 'B', 'B_noZP1', 'C', 'C_fixed', 'ZP1')
RV_COVARIATES <- c('cov_TL', 'cov_Weight')
RV_ALPHA <- 0.5

rv_zp1_column <- function(genes) {
 k <- genes[sub('[.].*$', '', genes) == 'ZP1']
 if (length(k) != 1L) stop('Expected exactly one ZP1 column, found ', length(k))
 k
}

# expression: animals x genes (training-only transform), rows named by animal.
# meta: rows in the same order as the rows of expression.
rv_features <- function(model, expression, meta) {
 stopifnot(model %in% RV_MODELS, identical(rownames(expression), as.character(meta$Sample)),
           !any(RV_COVARIATES %in% colnames(expression)), !anyNA(meta$TL), !anyNA(meta$Weight))
 cov <- cbind(cov_TL = as.numeric(meta$TL), cov_Weight = as.numeric(meta$Weight))
 rownames(cov) <- rownames(expression)
 zp1 <- rv_zp1_column(colnames(expression))
 switch(model,
  A = cov,
  B = expression,
  B_noZP1 = expression[, colnames(expression) != zp1, drop = FALSE],
  C = cbind(expression, cov),
  C_fixed = cbind(expression, cov),
  ZP1 = expression[, zp1, drop = FALSE])
}

# Fits on the training rows only and predicts the new rows. The new rows' labels are never passed in.
rv_fit_predict <- function(model, x_train, y_train, x_new, alpha = RV_ALPHA) {
 stopifnot(is.matrix(x_train), is.matrix(x_new), nrow(x_train) == length(y_train), all(y_train %in% c(0, 1)),
           length(unique(y_train)) == 2L, identical(colnames(x_train), colnames(x_new)), all(is.finite(x_train)), all(is.finite(x_new)))
 if (model == 'ZP1') {
  stopifnot(ncol(x_train) == 1L)
  d <- data.frame(z = x_train[, 1], y = y_train)
  warn <- character()
  fit <- withCallingHandlers(stats::glm(y ~ z, family = stats::binomial(), data = d),
   warning = function(w) { warn <<- c(warn, conditionMessage(w)); invokeRestart('muffleWarning') })
  p <- unname(stats::predict(fit, data.frame(z = x_new[, 1]), type = 'response'))
  b <- stats::coef(fit)
  return(list(p = setNames(p, rownames(x_new)), lambda = NA_real_, features_in = 1L,
   nonzero = data.frame(Feature = colnames(x_train), Coefficient = unname(b[2]), stringsAsFactors = FALSE),
   intercept = unname(b[1]), note = if (length(warn)) paste(unique(warn), collapse = '; ') else ''))
 }
 # Features constant in the training animals carry no information (decided on training rows only).
 s <- apply(x_train, 2, stats::sd); keep <- is.finite(s) & s > 0
 x_train <- x_train[, keep, drop = FALSE]; x_new <- x_new[, keep, drop = FALSE]
 if (ncol(x_train) < 2L) stop('Fewer than two varying features in the training animals')
 pf <- rep(1, ncol(x_train))
 if (model == 'C_fixed') pf[colnames(x_train) %in% RV_COVARIATES] <- 0
 n <- nrow(x_train)
 cv <- glmnet::cv.glmnet(x_train, y_train, family = 'binomial', alpha = alpha, foldid = seq_len(n), grouped = FALSE,
                         type.measure = 'deviance', standardize = TRUE, penalty.factor = pf)
 p <- as.numeric(stats::predict(cv, newx = x_new, s = 'lambda.min', type = 'response'))
 b <- as.matrix(stats::coef(cv, s = 'lambda.min'))[, 1]
 nz <- b[-1][abs(b[-1]) > 1e-12]
 list(p = setNames(p, rownames(x_new)), lambda = cv$lambda.min, features_in = ncol(x_train),
      nonzero = data.frame(Feature = names(nz), Coefficient = unname(nz), stringsAsFactors = FALSE),
      intercept = unname(b[1]), note = '')
}

# P(a male scores above a female), ties count one half. Never flips direction.
rv_auc <- function(truth, score) {
 m <- score[truth == 'Male']; f <- score[truth == 'Female']
 if (!length(m) || !length(f)) return(NA_real_)
 mean(outer(m, f, function(a, b) (a > b) + .5 * (a == b)))
}

rv_within_site_auc <- function(truth, score, site) {
 con <- 0; tot <- 0
 for (s in unique(site)) {
  m <- score[site == s & truth == 'Male']; f <- score[site == s & truth == 'Female']
  if (length(m) && length(f)) { con <- con + sum(outer(m, f, function(a, b) (a > b) + .5 * (a == b))); tot <- tot + length(m) * length(f) }
 }
 if (tot == 0) NA_real_ else con / tot
}

rv_balanced_accuracy <- function(truth, p) {
 call <- ifelse(p >= .5, 'Male', 'Female')
 parts <- c(if (any(truth == 'Female')) mean(call[truth == 'Female'] == 'Female'), if (any(truth == 'Male')) mean(call[truth == 'Male'] == 'Male'))
 mean(parts)
}

# Resample females and males separately (keeps each group's sex mix). idx: list of index vectors.
rv_boot_index <- function(truth, reps, seed) {
 set.seed(seed)
 f <- which(truth == 'Female'); m <- which(truth == 'Male')
 lapply(seq_len(reps), function(i) c(f[sample.int(length(f), length(f), replace = TRUE)], m[sample.int(length(m), length(m), replace = TRUE)]))
}

rv_ci <- function(v) { v <- v[is.finite(v)]; if (length(v) < 10) return(c(NA_real_, NA_real_)); unname(stats::quantile(v, c(.025, .975), type = 6)) }

# pred: one row per animal for one cohort/model/stratum (Truth, P_Male, Site, Features).
rv_metrics <- function(pred, reps = 2000L, seed = 20261114L) {
 truth <- pred$Truth; p <- pred$P_Male
 auc <- rv_auc(truth, p)
 boot <- if (any(truth == 'Female') && any(truth == 'Male')) vapply(rv_boot_index(truth, reps, seed), function(i) rv_auc(truth[i], p[i]), numeric(1)) else NA_real_
 ci <- rv_ci(boot)
 data.frame(Animals = nrow(pred), Females = sum(truth == 'Female'), Males = sum(truth == 'Male'),
            AUC = auc, AUC_low = ci[1], AUC_high = ci[2],
            BalancedAccuracy = rv_balanced_accuracy(truth, p), Accuracy = mean(ifelse(p >= .5, 'Male', 'Female') == truth),
            Correct = sum(ifelse(p >= .5, 'Male', 'Female') == truth),
            WithinSiteAUC = rv_within_site_auc(truth, p, pred$Site),
            MedianFeatures = if ('Features' %in% names(pred)) stats::median(pred$Features) else NA_real_,
            ZeroFeatureModels = if ('Features' %in% names(pred)) sum(pred$Features == 0, na.rm = TRUE) else NA_integer_,
            stringsAsFactors = FALSE)
}

# Paired comparison on the same animals: AUC(a) - AUC(b), resampling animals jointly.
rv_paired <- function(a, b, reps = 2000L, seed = 20261114L) {
 stopifnot(identical(a$Sample, b$Sample), identical(a$Truth, b$Truth))
 truth <- a$Truth
 d <- rv_auc(truth, a$P_Male) - rv_auc(truth, b$P_Male)
 if (!any(truth == 'Female') || !any(truth == 'Male')) return(c(Difference = NA, Low = NA, High = NA, P_two_sided = NA))
 boot <- vapply(rv_boot_index(truth, reps, seed), function(i) rv_auc(truth[i], a$P_Male[i]) - rv_auc(truth[i], b$P_Male[i]), numeric(1))
 ci <- rv_ci(boot); boot <- boot[is.finite(boot)]
 # Two-sided bootstrap p for "no difference" (share of resamples on the far side of zero, doubled).
 pv <- min(1, 2 * min(mean(boot <= 0), mean(boot >= 0)))
 c(Difference = d, Low = ci[1], High = ci[2], P_two_sided = pv)
}

# Leave-one-out plan for a cohort, plus an optional final model on the whole cohort for extra animals.
rv_plan <- function(cohort_samples, final_new = character()) {
 stopifnot(!anyDuplicated(cohort_samples), !any(final_new %in% cohort_samples))
 loo <- lapply(seq_along(cohort_samples), function(i) list(key = cohort_samples[i], training = cohort_samples[-i], new = cohort_samples[i], kind = 'loo'))
 fin <- list(list(key = 'final', training = cohort_samples, new = final_new, kind = 'final'))
 z <- c(loo, fin); names(z) <- vapply(z, `[[`, character(1), 'key'); z
}

rv_set_key <- function(samples) paste(sort(as.character(samples)), collapse = '|')

# Gene-level summary of the leave-one-out fits (biological interpretation).
rv_selection_table <- function(coefs, n_folds, final_coefs) {
 if (is.null(coefs) || !nrow(coefs)) return(NULL)
 rows <- lapply(split(coefs, coefs$Feature), function(d) data.frame(Feature = d$Feature[1], Folds_selected = nrow(d),
  Fraction_of_folds = nrow(d) / n_folds, Mean_coefficient = mean(d$Coefficient), Positive_folds = sum(d$Coefficient > 0),
  Direction = if (all(d$Coefficient > 0)) 'higher in males' else if (all(d$Coefficient < 0)) 'higher in females' else 'mixed', stringsAsFactors = FALSE))
 z <- do.call(rbind, unname(rows))
 z$In_final_model <- z$Feature %in% final_coefs$Feature
 z$Final_coefficient <- final_coefs$Coefficient[match(z$Feature, final_coefs$Feature)]
 z[order(-z$Folds_selected, -abs(z$Mean_coefficient)), , drop = FALSE]
}

rv_selftest <- function() {
 set.seed(1)
 n <- 30; g <- 300
 sex <- rep(c('Female', 'Male'), each = 15); y <- as.numeric(sex == 'Male')
 x <- matrix(rnorm(n * g), n, g, dimnames = list(paste0('S', 1:n), c('ZP1.1', paste0('G', 2:g))))
 x[, 'ZP1.1'] <- x[, 'ZP1.1'] - 2 * y; x[, 'G2'] <- x[, 'G2'] + 1.5 * y
 meta <- data.frame(Sample = rownames(x), Sex = sex, Site = rep(c('a', 'b', 'c'), 10), TL = 100 + rnorm(n, 0, 10) + 5 * y,
                    Weight = 10 + rnorm(n), Maturity = rep(c('Adult', 'Sub-adult', 'Juvenile'), each = 10), stringsAsFactors = FALSE)
 stopifnot(rv_zp1_column(colnames(x)) == 'ZP1.1', inherits(try(rv_zp1_column(c('ZP1', 'ZP1.2')), silent = TRUE), 'try-error'))
 # AUC and metrics
 stopifnot(rv_auc(c('Female', 'Male'), c(.2, .8)) == 1, rv_auc(c('Female', 'Male'), c(.8, .2)) == 0, rv_auc(c('Female', 'Male'), c(.5, .5)) == .5)
 stopifnot(rv_within_site_auc(c('Female', 'Male', 'Female'), c(.1, .9, .95), c('a', 'a', 'b')) == 1)
 stopifnot(abs(rv_balanced_accuracy(c('Female', 'Female', 'Male', 'Male'), c(.1, .9, .9, .9)) - .75) < 1e-12)
 # Plan: held-out animal never in its training set; final model trains on everything
 pl <- rv_plan(meta$Sample, 'X1')
 stopifnot(length(pl) == n + 1L, all(vapply(pl[1:n], function(k) !(k$new %in% k$training) && length(k$training) == n - 1L, logical(1))),
           identical(pl$final$training, meta$Sample), identical(pl$final$new, 'X1'))
 # Every model fits; features match the definitions
 for (m in RV_MODELS) {
  f <- rv_features(m, x, meta)
  want <- switch(m, A = 2L, B = g, B_noZP1 = g - 1L, C = g + 2L, C_fixed = g + 2L, ZP1 = 1L)
  stopifnot(ncol(f) == want)
  r <- rv_fit_predict(m, f[-1, , drop = FALSE], y[-1], f[1, , drop = FALSE])
  stopifnot(length(r$p) == 1L, is.finite(r$p), r$p >= 0, r$p <= 1)
  # Leakage check: changing the held-out animal's features does not change what was learned.
  f2 <- f; f2[1, ] <- f2[1, ] * 100 + 7
  r2 <- rv_fit_predict(m, f2[-1, , drop = FALSE], y[-1], f2[1, , drop = FALSE])
  stopifnot(identical(r$nonzero, r2$nonzero), identical(r$intercept, r2$intercept), identical(r$lambda, r2$lambda))
 }
 stopifnot(!('ZP1.1' %in% colnames(rv_features('B_noZP1', x, meta))))
 # C_fixed keeps length and weight in the model
 rc <- rv_fit_predict('C_fixed', rv_features('C_fixed', x, meta), y, rv_features('C_fixed', x, meta)[1:2, , drop = FALSE])
 stopifnot(all(RV_COVARIATES %in% rc$nonzero$Feature))
 # ZP1 model learns the direction (ZP1 higher in females here)
 rz <- rv_fit_predict('ZP1', x[-1, 'ZP1.1', drop = FALSE], y[-1], x[1, 'ZP1.1', drop = FALSE])
 stopifnot(rz$nonzero$Coefficient < 0)
 # Bootstrap: seeded and reproducible; paired difference of a model with itself is zero
 pred <- data.frame(Sample = meta$Sample, Truth = sex, P_Male = plogis(-x[, 'ZP1.1']), Site = meta$Site, Features = 1)
 m1 <- rv_metrics(pred, reps = 200L); m2 <- rv_metrics(pred, reps = 200L)
 stopifnot(identical(m1, m2), m1$AUC_low <= m1$AUC, m1$AUC_high >= m1$AUC)
 pd <- rv_paired(pred, pred, reps = 200L)
 stopifnot(pd[['Difference']] == 0, pd[['Low']] == 0, pd[['High']] == 0)
 cat('REVIEWER SELFTEST PASS: features, leave-one-out plan, no held-out influence on fits (all 6 models), metrics, bootstrap\n')
 invisible(TRUE)
}
