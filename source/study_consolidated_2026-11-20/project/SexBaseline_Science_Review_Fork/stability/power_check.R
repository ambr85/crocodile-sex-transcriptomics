#!/usr/bin/env Rscript
# Power check for the stability selection (added 2026-11-07).
#
# QUESTION. If no gene beyond ZP1 beats the permutation null, how strong would a
# real sex effect have had to be for us to find it? This turns "nothing found"
# into "effects of at least X were ruled out".
#
# METHOD
#  * Uses the REAL label-free normalized matrix and the REAL family-wise null
#    thresholds from a completed stability run (stability_calibration.csv): no new
#    permutations are needed.
#  * Plants a sex difference into --genes randomly chosen genes (default 10) per
#    replicate: the search cohort's FEMALES get + d x (gene's pooled within-sex SD,
#    in that cohort) on the log2 scale. For a --cohort=mature run that is mature
#    females only, so juveniles and males are untouched: the target pattern
#    (strong in mature females, weak in males and juveniles). Since 2026-11-07;
#    before, males got the shift (equivalent for the two-sided all-48 run).
#    d is a standardized effect (Cohen's d); the equivalent log2 fold change per
#    gene is recorded. Eligible genes exclude ZP1 and any gene the real run
#    already selected (max frequency >= 0.1), so planted and real signal do not mix.
#  * Runs the T3 search (ZP1 excluded; the "beyond ZP1" question) on the SAME
#    half-samples as the real run, with the same selectors.
#  * A planted gene is DETECTED by a selector if its selection frequency exceeds
#    that selector's real family-wise null threshold. The candidate rule used for
#    the paper: detected by BOTH site-adjusted selectors (spls_site at any keepX,
#    and enet_site).
#  * Uses the stability run's own cohort and direction (params.rds).
#  * Maturity check power (mature cohort only, no refitting): each planted gene is
#    also run through the 48-animal maturity x sex contrasts, recording how often
#    the interaction (mature sex difference > juvenile) reaches p < 0.05.
#  * Effects: --effects (default 0.5,0.75,1,1.5,2), --reps (default 3) different
#    random gene draws per effect. Checkpointed per effect x replicate.
#
# OUTPUT (in --out, default <stability run>/power):
#  power_genes.csv    every planted gene: d, log2FC, frequency per selector, detected flags
#  power_curve.csv    detection rate per effect size x selector (+ candidate rule)
#  power_summary.txt  minimal detectable effect (rule power >= 0.8) and where ZP1 sits
#
# LIMITS. Planted effects are clean mean shifts added to real expression; real
# sex genes may be noisier, maturity-dependent or site-confounded. Planting 10
# genes at once shares sPLS-DA's keepX budget among them, which is conservative.
#
# Usage (from the project root, after stability_selection.R has finished):
#   Rscript SexBaseline_Science_Review_Fork/stability/power_check.R --stab={{PATH_002}} --cores=8
#   Smoke test before calibration exists: add --smoke (few half-samples, threshold 0.5; NOT a result)

script <- sub('^--file=', '', commandArgs()[startsWith(commandArgs(), '--file=')][1])
here <- dirname(normalizePath(script))
Sys.setenv(SB_STABILITY_LIBRARY = '1')
source(file.path(here, 'stability_selection.R'))   # helpers only (guarded); also parses common args
args <- commandArgs(trailingOnly = TRUE)
arg <- function(k, d) { a <- args[startsWith(args, paste0('--', k, '='))]; if (length(a)) sub(paste0('^--', k, '='), '', tail(a, 1)) else d }
smoke <- '--smoke' %in% args
stab <- arg('stab', file.path(here, 'stability_run'))
out <- arg('out', file.path(stab, if (smoke) 'power_smoke' else 'power'))
effects <- as.numeric(strsplit(arg('effects', if (smoke) '2' else '0.5,0.75,1,1.5,2'), ',', fixed = TRUE)[[1]])
reps <- as.integer(arg('reps', if (smoke) '1' else '3'))
ngenes <- as.integer(arg('genes', '10'))
pseed <- as.integer(arg('power-seed', '20261108'))
dir.create(out, recursive = TRUE, showWarnings = FALSE)

norm <- readRDS(file.path(stab, 'normalization.rds'))
real_params <- readRDS(file.path(stab, 'params.rds'))
if (!all(real_params$samples %in% rownames(norm$x))) stop('Normalization and stability params disagree on samples')
x <- norm$x[real_params$samples, , drop = FALSE]
sex <- real_params$sex; site <- real_params$site
cohort <- if (is.null(real_params$cohort)) 'all' else real_params$cohort
direction <- if (is.null(real_params$direction)) 'both' else real_params$direction   # read by one_subsample()
meta48 <- if (file.exists(file.path(stab, 'metadata48.rds'))) readRDS(file.path(stab, 'metadata48.rds')) else NULL
x48 <- if (!is.null(meta48)) norm$x[meta48$Sample, , drop = FALSE] else NULL
if (smoke) { pairs <- 3L } else {
  pairs <- real_params$pairs; keepx <- real_params$keepx; q <- real_params$q; seed <- real_params$seed
}
calib_path <- file.path(stab, 'stability_calibration.csv')
if (file.exists(calib_path)) {
  calib <- read.csv(calib_path, stringsAsFactors = FALSE)
  calib <- calib[calib$Trial == 'T3' & calib$Threshold == 0.5, ]
  fw <- setNames(calib$FamilywiseThreshold95, calib$Selector)
} else if (smoke) {
  fw <- NULL; message('SMOKE: no calibration yet; using threshold 0.5 for every selector')
} else stop('stability_calibration.csv not found: run stability_selection.R to completion first')
threshold <- function(sel) if (is.null(fw)) 0.5 else fw[[sel]]

# Eligible genes: not ZP1, not already selected in the real run, non-constant.
eligible <- setdiff(colnames(x), 'ZP1')
tab_path <- file.path(stab, 'stability_all_genes.rds')
if (file.exists(tab_path)) {
  real <- readRDS(tab_path); eligible <- setdiff(eligible, real$Gene[real$MaxFrequency >= 0.1])
}
pooled_sd <- function(v) sqrt(((sum(sex == 'Female') - 1) * stats::var(v[sex == 'Female']) +
                               (sum(sex == 'Male') - 1) * stats::var(v[sex == 'Male'])) / (length(v) - 2))
sds <- vapply(eligible, function(g) pooled_sd(x[, g]), numeric(1))
eligible <- eligible[is.finite(sds) & sds > 1e-6]
zp1_d <- if ('ZP1' %in% colnames(x)) {
  v <- x[, 'ZP1']; (mean(v[sex == 'Female']) - mean(v[sex == 'Male'])) / pooled_sd(v)
} else NA_real_

subsamples <- make_subsamples(sex, pairs, seed)   # identical half-samples to the real run
selectors <- c(paste0('spls_raw_k', keepx), paste0('spls_site_k', keepx), paste0('enet_site_q', q))
rows <- list()
for (d in effects) for (r in seq_len(reps)) {
  tag <- sprintf('d%.2f_rep%02d', d, r); f <- file.path(out, paste0(tag, '.rds'))
  if (file.exists(f)) { z <- readRDS(f) } else {
    set.seed(pseed + round(d * 1000) + r)
    planted <- sample(eligible, ngenes)
    xp <- x; fem <- sex == 'Female'; lfc <- setNames(d * sds[planted], planted)
    for (g in planted) xp[fem, g] <- xp[fem, g] + lfc[[g]]
    t0 <- proc.time()[['elapsed']]
    res <- run_analysis(xp, sex, site, list(T3 = setdiff(colnames(xp), 'ZP1')), subsamples)
    z <- list(d = d, rep = r, planted = planted, log2FC = lfc, frequency = res$frequency,
              seconds = proc.time()[['elapsed']] - t0, smoke = smoke)
    atomic_save(z, f); message(sprintf('power %s: %.1f min', tag, z$seconds / 60))
  }
  mcp <- NULL
  if (cohort == 'mature' && !is.null(x48)) {   # same planted shift, in the 48-animal frame
    xm <- x48[, z$planted, drop = FALSE]; tf <- meta48$Sex == 'Female' & meta48$Maturity != 'Juvenile'
    for (g in z$planted) xm[tf, g] <- xm[tf, g] + z$log2FC[[g]]
    mcp <- maturity_contrasts(xm, meta48$Sex, meta48$Site, meta48$Maturity)
  }
  for (g in z$planted) {
    row <- data.frame(Effect_d = z$d, Rep = z$rep, Gene = g, log2FC = z$log2FC[[g]])
    row$Maturity_interaction_p05 <- if (is.null(mcp)) NA else mcp$Interaction_p[mcp$Gene == g] < 0.05
    row$Maturity_target_supported <- if (is.null(mcp)) NA else mcp$Target_supported[mcp$Gene == g]
    for (s in selectors) {
      fq <- z$frequency[[paste0('T3|', s)]][[g]]
      row[[s]] <- fq; row[[paste0(s, '_detected')]] <- fq > threshold(s)
    }
    sp <- paste0('spls_site_k', keepx, '_detected'); en <- paste0('enet_site_q', q, '_detected')
    row$Rule_detected <- any(unlist(row[sp])) && isTRUE(row[[en]])
    rows[[length(rows) + 1]] <- row
  }
}
genes_tab <- do.call(rbind, rows)
write.csv(genes_tab, file.path(out, 'power_genes.csv'), row.names = FALSE)
det_cols <- c(paste0(selectors, '_detected'), 'Rule_detected', 'Maturity_interaction_p05', 'Maturity_target_supported')
curve <- do.call(rbind, lapply(split(genes_tab, genes_tab$Effect_d), function(t)
  data.frame(Effect_d = t$Effect_d[1], PlantedGenes = nrow(t), Median_log2FC = stats::median(t$log2FC),
             Median_foldchange = 2^stats::median(t$log2FC),
             t(vapply(det_cols, function(cn) mean(t[[cn]]), numeric(1))), check.names = FALSE)))
write.csv(curve, file.path(out, 'power_curve.csv'), row.names = FALSE)
ok <- curve$Effect_d[curve$Rule_detected >= 0.8]
mde <- if (length(ok)) min(ok) else NA_real_
lines <- c(if (smoke) 'SMOKE TEST ONLY (few half-samples, threshold 0.5): not a result' else
             sprintf('Power check for stability selection (T3, ZP1 excluded; cohort %s, direction %s; shift planted in %s)',
                     cohort, direction, if (cohort == 'mature') 'mature females only' else 'all females'),
  sprintf('Planted %d genes x %d reps per effect; half-samples %d; thresholds = %s', ngenes, reps, 2L * pairs,
          if (is.null(fw)) 'placeholder 0.5 (smoke)' else 'real family-wise null (95%)'), '',
  'Detection rate by standardized effect d (fold change = median across planted genes):',
  sprintf('  d=%-4.2f  (~%.2f-fold)  rule (spls_site AND enet_site): %3.0f%%   spls_raw best k: %3.0f%%',
          curve$Effect_d, curve$Median_foldchange, 100 * curve$Rule_detected,
          100 * apply(curve[, paste0('spls_raw_k', keepx, '_detected'), drop = FALSE], 1, max)),
  if (cohort == 'mature') c('', 'Maturity check power (interaction p < 0.05 / full target pattern supported), same planted genes:',
    sprintf('  d=%-4.2f  interaction %3.0f%%   target supported %3.0f%%', curve$Effect_d,
            100 * curve$Maturity_interaction_p05, 100 * curve$Maturity_target_supported)), '',
  if (is.na(mde)) 'Minimal detectable effect (rule power >= 80%): not reached at the tested effects' else
    sprintf('Minimal detectable effect (rule power >= 80%%): d = %.2f (median ~%.2f-fold)', mde,
            curve$Median_foldchange[curve$Effect_d == mde]),
  sprintf('ZP1 for reference: d = %.2f (female higher)%s', zp1_d,
          if (is.na(mde)) '.' else sprintf(', which is %s the minimal detectable effect.', if (abs(zp1_d) >= mde) 'above' else 'below')),
  'Note: d is in units of each gene\'s own spread, so the same d means a smaller fold change for tightly regulated genes',
  '(ZP1 has a large fold change but also a wide spread between animals).',
  '', 'Reading: if the real run finds nothing beyond ZP1, sex effects of at least the minimal detectable size',
  'are unlikely to exist in this cohort; smaller effects cannot be ruled out with 48 animals.')
writeLines(lines, file.path(out, 'power_summary.txt')); cat(lines, sep = '\n')
