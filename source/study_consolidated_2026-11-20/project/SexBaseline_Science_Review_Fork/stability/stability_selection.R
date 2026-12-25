#!/usr/bin/env Rscript
# Stability selection with a within-site permutation null (added 2026-11-07).
#
# QUESTION. Which genes are selected reliably, and more often than chance, as
# multivariate sex discriminators: with ZP1 available (T2) and without it (T3)?
# This is a DESCRIPTIVE whole-cohort analysis (48 known-sex wild animals; ANIMAL_031_TOKEN
# never used). It complements, and does not replace, the nested prediction run.
#
# METHOD
#  * Normalization: one LABEL-FREE guarded rlog fit on all 48 animals (same code,
#    design ~Site and drop-and-log policy as the full run). Sex labels never
#    enter it, so every permutation reuses it.
#  * Resampling: complementary pairs of sex-stratified half-samples (Shah &
#    Samworth 2013 CPSS); default 50 pairs = 100 subsamples. T2 and T3 use the
#    SAME subsamples.
#  * Selectors per subsample (all deterministic given the subsample):
#      spls_raw   sPLS-DA as in the original (2 components, keepX k per component,
#                 genes with any nonzero loading), k in --keepx (default 10,25,50)
#      spls_site  the same on site-adjusted expression (site means removed within
#                 the subsample; label-free)
#      enet_site  elastic net (alpha 0.5, binomial) on site-adjusted expression;
#                 the first q genes to enter the path (default q = 50)
#    Site adjustment by residualizing avoids unpenalized site terms, which
#    separate perfectly in tiny single-sex site strata.
#  * Null: sex permuted WITHIN site (--perms, default 20); the whole procedure is
#    repeated, including stratified subsampling on the permuted labels.
#  * Calibration reported per trial x selector:
#      - family-wise threshold: 95th percentile over permutations of the maximum
#        selection frequency across all genes (a gene above it is selected more
#        often than ANY gene typically is under the null)
#      - empirical FDR at thresholds 0.5..0.9: mean null count / observed count
#      - Meinshausen-Buhlmann bound E[false selections] <= q^2 / ((2*pi-1) * p)
#  * Checkpoints: one .rds per analysis (observed, perm_001, ...); reruns resume.
#
# TARGET SIGNAL (added 2026-11-07, from the study owner): genes STRONG in mature
# females (sub-adults + adults) and only weakly present in males and in juveniles
# of either sex. Two options target it:
#  --cohort=mature      search only the 37 non-juvenile animals (17 F / 20 M).
#                       Normalization is still the label-free fit on all 48, so
#                       juveniles stay on the same scale for the maturity check.
#  --direction=female_up  a selected gene counts only if its female mean exceeds
#                       its male mean IN THAT HALF-SAMPLE (on the selector's own
#                       input). Applied identically under permutation, so the null
#                       is calibrated for the directional rule.
#  Maturity check (always written, descriptive, all 48 animals): per gene, a
#  site-adjusted 4-group model (juvenile/mature x female/male) gives the mature
#  F-M difference, the juvenile F-M difference, their difference (interaction:
#  is the sex difference larger in mature animals?), mature F minus juvenile F,
#  and mature M minus juvenile M. With 5 juvenile F / 6 juvenile M this check has
#  little power: "consistent with weak in juveniles", never "absent".
#
# LIMITS. Stable selection is evidence of a reproducible multivariate signal in
# THIS cohort; it is not biological validation. Half-samples have 24 animals and
# site/sex strata are small. sPLS-DA without site adjustment can pick site-linked
# genes; compare spls_raw with spls_site. In the mature cohort all CBR animals are
# female, so CBR carries no sex information after site adjustment.
#
# Usage (from the project root):
#   Rscript SexBaseline_Science_Review_Fork/stability/stability_selection.R --selftest
#   Rscript SexBaseline_Science_Review_Fork/stability/stability_selection.R --cores=8
#   Rscript .../stability_selection.R --cohort=mature --direction=female_up --norm={{PATH_003}} --out={{PATH_004}}
#   options: --pairs=50 --perms=20 --keepx=10,25,50 --q=50 --seed=20261107 --out=/abs/dir --norm=/path/normalization.rds

args <- commandArgs(trailingOnly = TRUE)
arg <- function(k, d) { a <- args[startsWith(args, paste0('--', k, '='))]; if (length(a)) sub(paste0('^--', k, '='), '', tail(a, 1)) else d }
script <- sub('^--file=', '', commandArgs()[startsWith(commandArgs(), '--file=')][1])
here <- dirname(normalizePath(script)); fork <- dirname(here); root <- dirname(fork)
for (p in c('mixOmics', 'glmnet')) if (!requireNamespace(p, quietly = TRUE)) stop('Required package not installed: ', p)

pairs <- as.integer(arg('pairs', '50')); perms <- as.integer(arg('perms', '20'))
cores <- as.integer(arg('cores', as.character(max(1L, parallel::detectCores() - 1L))))
keepx <- as.integer(strsplit(arg('keepx', '10,25,50'), ',', fixed = TRUE)[[1]])
q <- as.integer(arg('q', '50')); seed <- as.integer(arg('seed', '20261107'))
cohort <- arg('cohort', 'all'); direction <- arg('direction', 'both')
thresholds <- c(0.5, 0.6, 0.7, 0.8, 0.9)
if (.Platform$OS.type == 'windows') cores <- 1L
stopifnot(pairs >= 1, perms >= 0, length(keepx) >= 1, all(keepx >= 1), q >= 1,
          cohort %in% c('all', 'mature'), direction %in% c('both', 'female_up'))

# ---------------------------------------------------------------- helpers
make_subsamples <- function(sex, B, s) {
  set.seed(s); out <- list()
  for (b in seq_len(B)) {
    a <- integer(); c2 <- integer()
    for (lev in c('Female', 'Male')) {
      i <- sample(which(sex == lev)); h <- floor(length(i) / 2) + (b %% 2) * (length(i) %% 2)
      a <- c(a, i[seq_len(h)]); c2 <- c(c2, i[-seq_len(h)])
    }
    out[[length(out) + 1]] <- sort(a); out[[length(out) + 1]] <- sort(c2)
  }
  out
}
permute_within_site <- function(sex, site, s) {
  set.seed(s); y <- sex
  for (lev in unique(site)) { i <- which(site == lev); y[i] <- y[i][sample.int(length(i))] }
  y
}
site_residual <- function(X, site) {
  for (lev in unique(site)) { i <- which(site == lev); X[i, ] <- sweep(X[i, , drop = FALSE], 2, colMeans(X[i, , drop = FALSE])) }
  X
}
usable <- function(X) X[, apply(X, 2, function(v) stats::sd(v) > 1e-12), drop = FALSE]
select_spls <- function(X, y, k) {
  X <- usable(X); k <- min(k, ncol(X))
  fit <- mixOmics::splsda(X, y, ncomp = 2, keepX = c(k, k), scale = TRUE)
  rownames(fit$loadings$X)[apply(abs(fit$loadings$X), 1, max) > 0]
}
select_enet <- function(X, y, qq) {
  X <- usable(X)
  f <- glmnet::glmnet(X, y, family = 'binomial', alpha = 0.5, nlambda = 200, lambda.min.ratio = 1e-3, standardize = TRUE)
  nz <- Matrix::colSums(f$beta != 0); i <- which(nz >= qq)[1]; if (is.na(i)) i <- length(nz)  # beta is sparse
  b <- as.numeric(f$beta[, i]); names(b) <- rownames(f$beta); sel <- names(b)[b != 0]
  if (length(sel) > qq) sel <- names(sort(abs(b[sel]), decreasing = TRUE))[seq_len(qq)]
  sel
}
selector_keys <- c(paste0('spls_raw_k', keepx), paste0('spls_site_k', keepx), paste0('enet_site_q', q))
# direction = 'female_up': keep only selected genes whose female mean exceeds the
# male mean in this half-sample, on the matrix the selector saw (raw or site-adjusted).
keep_direction <- function(sel, X, y) {
  if (direction != 'female_up' || !length(sel)) return(sel)
  f <- y == 'Female'
  d <- colMeans(X[f, sel, drop = FALSE]) - colMeans(X[!f, sel, drop = FALSE])
  sel[d > 0]
}
one_subsample <- function(idx, x, sex, site, gene_sets) {
  y <- factor(sex[idx], levels = c('Female', 'Male')); res <- list()
  for (trial in names(gene_sets)) {
    X <- x[idx, gene_sets[[trial]], drop = FALSE]; R <- site_residual(X, site[idx])
    for (k in keepx) {
      res[[paste(trial, paste0('spls_raw_k', k), sep = '|')]] <- keep_direction(select_spls(X, y, k), X, y)
      res[[paste(trial, paste0('spls_site_k', k), sep = '|')]] <- keep_direction(select_spls(R, y, k), R, y)
    }
    res[[paste(trial, paste0('enet_site_q', q), sep = '|')]] <- keep_direction(select_enet(R, y, q), R, y)
  }
  res
}

# Maturity x sex check on ALL animals (descriptive; labels used, so never feeds
# selection). Site-adjusted cell means for juvenile/mature x female/male, then
# contrasts with t-test p-values (two-sided, unadjusted).
maturity_contrasts <- function(x, sex, site, maturity) {
  mature <- maturity != 'Juvenile'
  grp <- factor(paste(ifelse(mature, 'Mat', 'Juv'), substr(sex, 1, 1), sep = '_'),
                levels = c('Juv_F', 'Juv_M', 'Mat_F', 'Mat_M'))
  st <- factor(site)
  D <- stats::model.matrix(~ 0 + grp + st, contrasts.arg = list(st = 'contr.sum'))
  if (qr(D)$rank < ncol(D)) stop('Maturity x sex x site design is not estimable')
  fit <- stats::lm.fit(D, x); dfr <- nrow(D) - fit$rank
  s2 <- colSums(fit$residuals^2) / dfr; V <- solve(crossprod(D))
  B <- fit$coefficients[seq_len(4), , drop = FALSE]
  con <- list(Mature_FminusM = c(0, 0, 1, -1), Juvenile_FminusM = c(1, -1, 0, 0),
              Interaction = c(-1, 1, 1, -1), MatureF_minus_JuvF = c(-1, 0, 1, 0),
              MatureM_minus_JuvM = c(0, -1, 0, 1))
  out <- data.frame(Gene = colnames(x), stringsAsFactors = FALSE)
  for (g in levels(grp)) out[[paste0('Mean_', g)]] <- B[paste0('grp', g), ]
  for (nm in names(con)) {
    cv <- c(con[[nm]], rep(0, ncol(D) - 4)); est <- as.numeric(crossprod(cv, fit$coefficients))
    se <- sqrt(s2 * as.numeric(t(cv) %*% V %*% cv))
    out[[nm]] <- est; out[[paste0(nm, '_p')]] <- 2 * stats::pt(-abs(est / se), dfr)
  }
  # Target: strong in mature females, weak in males and juveniles.
  out$Target_direction <- out$Mature_FminusM > 0 & out$Interaction > 0 & out$MatureF_minus_JuvF > 0
  out$Target_supported <- out$Target_direction & out$Mature_FminusM_p < 0.05 &
    out$Interaction_p < 0.05 & out$MatureF_minus_JuvF_p < 0.05
  attr(out, 'groups') <- table(grp); attr(out, 'df') <- dfr
  out
}
run_analysis <- function(x, sex, site, gene_sets, subsamples) {
  one <- function(i) tryCatch(one_subsample(subsamples[[i]], x, sex, site, gene_sets), error = function(e) conditionMessage(e))
  sel <- if (cores > 1) parallel::mclapply(seq_along(subsamples), one, mc.cores = cores, mc.preschedule = FALSE) else lapply(seq_along(subsamples), one)
  bad <- vapply(sel, is.character, logical(1))
  if (any(bad)) stop('Subsample fits failed (first: ', sel[[which(bad)[1]]], ')')
  keys <- names(sel[[1]]); genes <- colnames(x)
  freq <- lapply(setNames(keys, keys), function(k) {
    tab <- table(factor(unlist(lapply(sel, `[[`, k), use.names = FALSE), levels = genes))
    as.numeric(tab) / length(sel)
  })
  sizes <- vapply(setNames(keys, keys), function(k) mean(vapply(sel, function(s) length(s[[k]]), numeric(1))), numeric(1))
  list(frequency = lapply(freq, setNames, genes), mean_selected = sizes, subsamples = length(sel))
}
atomic_save <- function(v, path) { tmp <- paste0(path, '.tmp'); saveRDS(v, tmp); if (!file.rename(tmp, path)) stop('save failed: ', path) }

analyse <- function(x, sex, site, out, label = 'real data') {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  gene_sets <- list(T2 = colnames(x), T3 = setdiff(colnames(x), 'ZP1'))
  params <- list(pairs = pairs, perms = perms, keepx = keepx, q = q, seed = seed, genes = colnames(x),
                 samples = rownames(x), sex = sex, site = site, cohort = cohort, direction = direction,
                 mixOmics = as.character(packageVersion('mixOmics')), glmnet = as.character(packageVersion('glmnet')))
  pf <- file.path(out, 'params.rds')
  if (file.exists(pf) && !identical(readRDS(pf), params)) stop('Different inputs/settings in ', out, ': use a new --out')
  if (!file.exists(pf)) atomic_save(params, pf)
  get <- function(tag, labels, s) {
    f <- file.path(out, paste0(tag, '.rds'))
    if (file.exists(f)) return(readRDS(f))
    t0 <- proc.time()[['elapsed']]
    v <- run_analysis(x, labels, site, gene_sets, make_subsamples(labels, pairs, s))
    v$labels <- labels; v$seconds <- proc.time()[['elapsed']] - t0
    atomic_save(v, f); message(sprintf('%s: %s done in %.1f min', label, tag, v$seconds / 60)); v
  }
  obs <- get('observed', sex, seed)
  null <- lapply(seq_len(perms), function(r) get(sprintf('perm_%03d', r), permute_within_site(sex, site, seed + r), seed + 1000L + r))
  keys <- names(obs$frequency); p <- length(colnames(x))
  calib <- do.call(rbind, lapply(keys, function(k) {
    fo <- obs$frequency[[k]]; parts <- strsplit(k, '|', fixed = TRUE)[[1]]
    nullmax <- if (perms) vapply(null, function(z) max(z$frequency[[k]]), numeric(1)) else NA_real_
    do.call(rbind, lapply(thresholds, function(th) {
      observed_n <- sum(fo >= th)
      null_n <- if (perms) mean(vapply(null, function(z) sum(z$frequency[[k]] >= th), numeric(1))) else NA_real_
      qbar <- obs$mean_selected[[k]]
      data.frame(Trial = parts[1], Selector = parts[2], Threshold = th, ObservedGenes = observed_n,
        NullMeanGenes = null_n, EmpiricalFDR = if (observed_n) min(1, null_n / observed_n) else NA_real_,
        NullAnyGeneRate = if (perms) mean(nullmax >= th) else NA_real_,
        MB_bound_false = qbar^2 / ((2 * th - 1) * p), MeanSelectedPerSubsample = qbar,
        FamilywiseThreshold95 = if (perms) unname(stats::quantile(nullmax, 0.95, type = 7)) else NA_real_)
    }))
  }))
  write.csv(calib, file.path(out, 'stability_calibration.csv'), row.names = FALSE)
  fw <- setNames(calib$FamilywiseThreshold95[calib$Threshold == thresholds[1]], paste(calib$Trial, calib$Selector, sep = '|')[calib$Threshold == thresholds[1]])
  genes <- colnames(x)
  table <- data.frame(Gene = genes, LOC = grepl('^LOC', genes), stringsAsFactors = FALSE)
  for (k in keys) {
    col <- gsub('|', '_', k, fixed = TRUE)
    table[[col]] <- unname(obs$frequency[[k]][genes])
    table[[paste0(col, '_aboveNull')]] <- if (perms) table[[col]] > fw[[k]] else NA
  }
  freqcols <- gsub('|', '_', keys, fixed = TRUE)
  table$MaxFrequency <- apply(table[, freqcols, drop = FALSE], 1, max)
  table$AboveNullAny <- if (perms) apply(table[, paste0(freqcols, '_aboveNull'), drop = FALSE], 1, any) else NA
  table <- table[order(-table$MaxFrequency, table$Gene), ]
  list(table = table, calibration = calib, observed = obs, null = null, familywise = fw, keys = keys)
}

# When sourced as a library (power_check.R sets SB_STABILITY_LIBRARY=1), stop
# here: only the helpers above are defined; nothing is run.
if (!nzchar(Sys.getenv('SB_STABILITY_LIBRARY'))) {
# ---------------------------------------------------------------- self-test
if ('--selftest' %in% args) {
  set.seed(7); n <- 48; p <- 1500
  meta <- data.frame(Sample = paste0('S', 1:n), Sex = rep(c('Female', 'Male'), c(22, 26)),
                     Site = sample(rep(LETTERS[1:6], length.out = n)))
  x <- matrix(rnorm(n * p), n, p, dimnames = list(meta$Sample, c('ZP1', paste0('G', 2:p))))
  x0 <- x   # pure-noise copy, base for the female_up test below
  planted <- c('ZP1', 'G2', 'G3', 'G4', 'G5', 'G6')
  # 2.5 SD shift: point-biserial r ~ 0.78, clearly above the ~0.67 expected maximum
  # noise correlation for 1,500 genes in 24-animal half-samples.
  x[meta$Sex == 'Male', planted] <- x[meta$Sex == 'Male', planted] + 2.5
  site_effect <- rnorm(6, sd = 2); x[, 'G7'] <- x[, 'G7'] + site_effect[match(meta$Site, LETTERS[1:6])]  # site-only gene
  pairs <- 10L; perms <- 4L; keepx <- 10L; q <- 15L
  selector_keys <- c(paste0('spls_raw_k', keepx), paste0('spls_site_k', keepx), paste0('enet_site_q', q))
  out <- file.path(tempdir(), 'stability_selftest'); unlink(out, recursive = TRUE)
  z <- analyse(x, meta$Sex, meta$Site, out, 'selftest')
  t2 <- z$table[match(planted, z$table$Gene), ]; t3 <- z$table[match(setdiff(planted, 'ZP1'), z$table$Gene), ]
  # Elastic net is sparse: once a few strong genes separate the sexes it need not add
  # every informative gene, so it is held to "typically selected and above the null"
  # rather than ">= 0.8 for every planted gene" (observed in this test: 5 of 6 planted
  # genes separate a half-sample perfectly; the sixth is then often left out).
  checks <- c(
    spls_raw_every_planted_ge_0.8 = all(t2$T2_spls_raw_k10 >= 0.8),
    spls_site_T3_every_planted_ge_0.8 = all(t3$T3_spls_site_k10 >= 0.8),
    enet_median_planted_ge_0.8 = median(t2$T2_enet_site_q15) >= 0.8,
    enet_every_planted_above_null = all(t2$T2_enet_site_q15_aboveNull),
    spls_raw_every_planted_above_null = all(t2$T2_spls_raw_k10_aboveNull),
    zp1_never_selected_in_T3 = all(vapply(grep('^T3[|]', names(z$observed$frequency), value = TRUE),
                                          function(k) z$observed$frequency[[k]][['ZP1']] == 0, logical(1))),
    site_only_gene_not_selected_after_adjustment = z$table$T2_spls_site_k10[z$table$Gene == 'G7'] < 0.5)
  # Direction filter: plant two MALE-up and three FEMALE-up genes in the pure-noise
  # copy and rerun with direction = female_up (fewer permutations).
  # 2026-11-07 fix: the first version planted the 3 female-up genes on top of the 6
  # male-up genes above. 9 strong genes then competed for keepX = 10 slots on
  # site-adjusted 24-animal halves (6 site df removed, so the best noise genes reach
  # r ~ 0.7), and the female-up genes fell below 0.8 in Colab. That was a test-design
  # crowding effect, not a filter bug (the male-up genes were correctly dropped).
  # 5 strong genes matches the spls_site check above, which passes.
  mup <- c('G2', 'G3'); fup <- c('G8', 'G9', 'G10')
  x2 <- x0; x2[meta$Sex == 'Male', mup] <- x2[meta$Sex == 'Male', mup] + 2.5
  x2[meta$Sex == 'Female', fup] <- x2[meta$Sex == 'Female', fup] + 2.5
  direction <- 'female_up'; perms <- 2L
  out2 <- file.path(tempdir(), 'stability_selftest_fup'); unlink(out2, recursive = TRUE)
  z2 <- analyse(x2, meta$Sex, meta$Site, out2, 'selftest female_up')
  direction <- 'both'
  f2 <- z2$table[match(c(mup, fup), z2$table$Gene), ]
  # Maturity check: G11 strong only in mature females; G12 constant sex difference.
  maturity <- ifelse(seq_len(n) %% 4 == 0, 'Juvenile', 'Adult')
  x3 <- x; mf <- meta$Sex == 'Female' & maturity != 'Juvenile'; jf <- meta$Sex == 'Female' & maturity == 'Juvenile'
  x3[mf, 'G11'] <- x3[mf, 'G11'] + 3; x3[jf, 'G11'] <- x3[jf, 'G11'] + 0.3
  x3[meta$Sex == 'Female', 'G12'] <- x3[meta$Sex == 'Female', 'G12'] + 2
  mc <- maturity_contrasts(x3[, c('G11', 'G12', 'G13')], meta$Sex, meta$Site, maturity)
  checks <- c(checks,
    female_up_planted_ge_0.8 = all(f2$T2_spls_site_k10[f2$Gene %in% fup] >= 0.8),
    female_up_drops_male_up_genes = all(f2$T2_spls_site_k10[f2$Gene %in% mup] == 0) &&
                                    all(f2$T2_enet_site_q15[f2$Gene %in% mup] == 0),
    maturity_interaction_detected = mc$Interaction_p[1] < 0.01 && mc$Target_direction[1],
    maturity_constant_effect_no_interaction = mc$Interaction_p[2] > 0.01 && mc$Mature_FminusM_p[2] < 0.01)
  print(t2[, c('Gene', 'T2_spls_raw_k10', 'T2_spls_site_k10', 'T2_enet_site_q15')], row.names = FALSE)
  print(f2[, c('Gene', 'T2_spls_site_k10', 'T2_enet_site_q15')], row.names = FALSE)
  print(mc[, c('Gene', 'Mature_FminusM', 'Juvenile_FminusM', 'Interaction', 'Interaction_p', 'Target_direction')], row.names = FALSE)
  print(checks)
  if (!all(checks)) stop('self-test failed: ', paste(names(checks)[!checks], collapse = ', '))
  nullmax <- max(vapply(z$null, function(r) max(r$frequency[['T2|spls_raw_k10']]), numeric(1)))
  cat(sprintf('PASS: planted genes selected >=80%% (min %.2f) and above the permutation null (null max %.2f); ZP1 absent from T3; site-only gene not selected after site adjustment; female_up keeps only female-up genes; maturity interaction detected\n',
              min(t2$T2_spls_raw_k10), nullmax))
  quit(status = 0)
}

# ---------------------------------------------------------------- real data
source(file.path(fork, 'controlled_repair', 'stage4_preprocessing.R'))
source(file.path(fork, 'controlled_repair', 'stage4_guarded_rlog.R'))
for (p in c('DESeq2', 'SummarizedExperiment', 'S4Vectors')) if (!requireNamespace(p, quietly = TRUE)) stop('Required package not installed: ', p)
out <- arg('out', file.path(here, 'stability_run'))
meta <- read.csv(file.path(root, 'SexBaseline_Paper1_DESeq2_T2/03_DESeq2_sex/01_input_QC/metadata_wild_known_sex_for_DESeq2.csv'), stringsAsFactors = FALSE)
stopifnot(nrow(meta) == 48, sum(meta$Sex == 'Female') == 22, sum(meta$Sex == 'Male') == 26, !('ANIMAL_031_TOKEN' %in% meta$Sample))
norm_path <- file.path(out, 'normalization.rds'); dir.create(out, recursive = TRUE, showWarnings = FALSE)
norm_in <- arg('norm', '')
if (!file.exists(norm_path) && nzchar(norm_in)) {   # reuse a finished label-free fit (same 48 animals)
  norm <- readRDS(norm_in)
  if (!setequal(rownames(norm$x), meta$Sample)) stop('--norm was fitted on different animals')
  atomic_save(norm, norm_path)
}
if (file.exists(norm_path)) { norm <- readRDS(norm_path) } else {
  message('Fitting label-free guarded rlog on 48 animals (design ~Site)')
  rc <- stage4_read_counts(root, meta$Sample); raw <- rc$counts
  ref <- stage4_fit_guarded(raw, meta)
  x <- stage4_apply_guarded(ref, raw)
  norm <- list(x = x, dropped_nonconverged = ref$dropped_nonconverged, genes = ref$genes,
               input_md5 = tools::md5sum(rc$files),
               DESeq2 = as.character(packageVersion('DESeq2')))
  atomic_save(norm, norm_path)
}
x48 <- norm$x[match(meta$Sample, rownames(norm$x)), , drop = FALSE]
stopifnot(identical(rownames(x48), meta$Sample))
saveRDS(meta, file.path(out, 'metadata48.rds'))
use <- if (cohort == 'mature') meta$Maturity != 'Juvenile' else rep(TRUE, nrow(meta))
z <- analyse(x48[use, , drop = FALSE], meta$Sex[use], meta$Site[use], out)
tab <- z$table
deseq <- file.path(root, 'SexBaseline_Paper1_DESeq2_T2/03_DESeq2_sex/03_contrast_tables/DESeq2_main_Male_vs_Female_design_Site_Sex_all_genes.csv')
if (file.exists(deseq)) {   # original all-48 DESeq2; log2FC is Male vs Female (negative = female higher)
  d <- read.csv(deseq, stringsAsFactors = FALSE)
  tab$DESeq2_log2FC <- d$log2FoldChange[match(tab$Gene, d$GeneID)]; tab$DESeq2_padj <- d$padj[match(tab$Gene, d$GeneID)]
  tab$DESeq2_pvalue_rank <- rank(d$pvalue, na.last = 'keep', ties.method = 'min')[match(tab$Gene, d$GeneID)]
}
mc <- maturity_contrasts(x48, meta$Sex, meta$Site, meta$Maturity)
tab <- cbind(tab, mc[match(tab$Gene, mc$Gene), setdiff(names(mc), 'Gene')])
write.csv(tab[tab$MaxFrequency >= 0.2 | (!is.na(tab$AboveNullAny) & tab$AboveNullAny), ], file.path(out, 'stability_genes.csv'), row.names = FALSE)
saveRDS(tab, file.path(out, 'stability_all_genes.rds'))

lines <- c('Stability selection with within-site permutation null',
  sprintf('Cohort %s: animals %d (%d F / %d M); direction %s; genes %d; dropped non-converged %d; subsamples %d; permutations %d',
          cohort, sum(use), sum(meta$Sex[use] == 'Female'), sum(meta$Sex[use] == 'Male'), direction,
          ncol(norm$x), NROW(norm$dropped_nonconverged), z$observed$subsamples, perms), '')
for (k in z$keys) {
  col <- gsub('|', '_', k, fixed = TRUE); top <- head(tab[order(-tab[[col]]), c('Gene', col)], 10)
  lines <- c(lines, sprintf('%s  (family-wise null threshold %.2f; ZP1 frequency %s)', k, z$familywise[[k]],
    if ('ZP1' %in% tab$Gene && !grepl('^T3', k)) sprintf('%.2f', tab[[col]][tab$Gene == 'ZP1']) else 'n/a'),
    paste0('   top: ', paste(sprintf('%s %.2f', top$Gene, top[[col]]), collapse = ', ')))
}
t3_hits <- tab$Gene[apply(tab[, grep('^T3_.*_aboveNull$', names(tab)), drop = FALSE], 1, any)]
lines <- c(lines, '', 'Genes above the family-wise null threshold in at least one T3 selector (candidates beyond ZP1):',
  paste0('   ', if (length(t3_hits)) paste(t3_hits, collapse = ', ') else 'none'))
# Maturity check for ZP1, null-beating genes and the 10 most-selected T3 genes.
show <- unique(c(intersect('ZP1', tab$Gene), tab$Gene[!is.na(tab$AboveNullAny) & tab$AboveNullAny],
                 head(tab$Gene[order(-apply(tab[, grep('^T3_[^|]*[0-9]$', names(tab)), drop = FALSE], 1, max))], 10)))
g <- attr(mc, 'groups')
lines <- c(lines, '', sprintf('Maturity check (all 48, site-adjusted, log2 scale; groups JuvF %d, JuvM %d, MatF %d, MatM %d):',
                              g[['Juv_F']], g[['Juv_M']], g[['Mat_F']], g[['Mat_M']]),
  '   gene          matF-M  juvF-M  interaction (p)   matF-juvF (p)   matM-juvM  target pattern',
  sprintf('   %-12s %7.2f %7.2f %7.2f (%.3f)   %6.2f (%.3f)   %8.2f  %s',
          show, tab$Mature_FminusM[match(show, tab$Gene)], tab$Juvenile_FminusM[match(show, tab$Gene)],
          tab$Interaction[match(show, tab$Gene)], tab$Interaction_p[match(show, tab$Gene)],
          tab$MatureF_minus_JuvF[match(show, tab$Gene)], tab$MatureF_minus_JuvF_p[match(show, tab$Gene)],
          tab$MatureM_minus_JuvM[match(show, tab$Gene)],
          ifelse(tab$Target_supported[match(show, tab$Gene)], 'supported (all p<0.05)',
                 ifelse(tab$Target_direction[match(show, tab$Gene)], 'direction only', 'no'))),
  '', 'Interpretation: frequency = share of half-samples selecting the gene. Above-null = selected more often than the',
  'most-selected gene typically is when sex is permuted within site. Descriptive evidence only; not validation.',
  'Target pattern = mature F > mature M, sex difference larger in mature than juvenile animals (interaction > 0),',
  'and mature F > juvenile F. Juvenile groups are tiny, so "direction only" is not evidence against a gene.')
writeLines(lines, file.path(out, 'stability_summary.txt')); cat(lines, sep = '\n')
} # end: not sourced as a library
