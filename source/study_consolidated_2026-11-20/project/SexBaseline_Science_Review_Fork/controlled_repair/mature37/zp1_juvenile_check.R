#!/usr/bin/env Rscript
# ZP1 alone as a sex score in the 11 juveniles, on the leak-free expression scale.
#
#   Rscript zp1_juvenile_check.R --runs=/abs/path/to/runs
#
# Reads the saved T2_final_outer job of the mature37 run: ZP1 for the 37 training animals and
# for the juveniles, each juvenile projected one at a time through the frozen 37-animal
# reference. Fits nothing and writes nothing inside mature37_v1. Base R only.
#
# Fixed before this script was run:
#  Primary: AUC (female higher) in the 11 juveniles, exact one-sided p. The direction comes
#  from the 37-animal T2 model, which never saw a juvenile label.
#  Secondary: juvenile calls at the mature cut-off (midpoint of the mature F and M medians);
#  female-male comparisons within sites that have both sexes; the F-M gap in each group.
# The all-48 scale gave AUC .900 (p .015) in an earlier post hoc look, so this is a check of
# that number, not an independent discovery. Out of scope: a juvenile classifier.
args <- commandArgs(trailingOnly = TRUE)
arg <- function(k, d) { a <- args[startsWith(args, paste0('--', k, '='))]; if (length(a)) sub(paste0('^--', k, '='), '', tail(a, 1)) else d }

zj_auc <- function(hi, lo) mean(outer(hi, lo, function(a, b) (a > b) + .5 * (a == b)))
# Exact: every way of labelling length(female) of these animals female.
zj_exact_p <- function(x, female) {
 obs <- zj_auc(x[female], x[!female])
 null <- combn(length(x), sum(female), function(i) zj_auc(x[i], x[-i]))
 mean(null >= obs - 1e-12)
}
# Hanley-McNeil normal interval, clipped to 0-1. Rough at these sample sizes.
zj_interval <- function(a, n1, n2) {
 q1 <- a / (2 - a); q2 <- 2 * a^2 / (1 + a)
 se <- sqrt((a * (1 - a) + (n1 - 1) * (q1 - a^2) + (n2 - 1) * (q2 - a^2)) / (n1 * n2))
 pmin(1, pmax(0, a + c(-1.96, 1.96) * se))
}
zj_site_pairs <- function(d) {
 rows <- lapply(split(d, d$Site), function(z) {
  f <- z$ZP1[z$Sex == 'Female']; m <- z$ZP1[z$Sex == 'Male']
  if (!length(f) || !length(m)) return(NULL)
  data.frame(Site = z$Site[1], Females = length(f), Males = length(m), Pairs = length(f) * length(m),
             Female_higher = sum(outer(f, m, function(a, b) (a > b) + .5 * (a == b))), row.names = NULL)
 })
 rows <- Filter(Negate(is.null), rows)
 if (length(rows)) do.call(rbind, unname(rows)) else NULL
}

# d: Sample, Group (Juvenile/Mature), Sex (Female/Male), Site, ZP1.
zj_analyse <- function(d) {
 stopifnot(all(d$Group %in% c('Juvenile', 'Mature')), all(d$Sex %in% c('Female', 'Male')), all(is.finite(d$ZP1)), !anyDuplicated(d$Sample))
 j <- d[d$Group == 'Juvenile', , drop = FALSE]; m <- d[d$Group == 'Mature', , drop = FALSE]
 jf <- j$ZP1[j$Sex == 'Female']; jm <- j$ZP1[j$Sex == 'Male']; mf <- m$ZP1[m$Sex == 'Female']; mm <- m$ZP1[m$Sex == 'Male']
 auc <- zj_auc(jf, jm)
 cut <- (median(mf) + median(mm)) / 2
 d$Call_at_mature_cut <- ifelse(d$ZP1 > cut, 'Female', 'Male')
 list(table = d[order(d$Group, d$ZP1), , drop = FALSE], auc = auc, p = zj_exact_p(j$ZP1, j$Sex == 'Female'),
      interval = zj_interval(auc, length(jf), length(jm)), cut = cut, females_right = sum(jf > cut), males_right = sum(jm <= cut),
      juveniles_above_cut = sum(j$ZP1 > cut), n_female = length(jf), n_male = length(jm), site = zj_site_pairs(j),
      gap_juvenile = mean(jf) - mean(jm), gap_mature = mean(mf) - mean(mm), mature_auc = zj_auc(mf, mm),
      medians = c(jf = median(jf), jm = median(jm), mf = median(mf), mm = median(mm)), range = range(j$ZP1))
}

zj_summary <- function(r) {
 pairs <- if (is.null(r$site)) 'no site has juveniles of both sexes' else
  sprintf('%g of %d pairs female higher (%s)', sum(r$site$Female_higher), sum(r$site$Pairs), paste(r$site$Site, collapse = ', '))
 c('ZP1 alone in the juveniles, projected through the frozen 37-animal reference',
   sprintf('Animals: %d juvenile females, %d juvenile males', r$n_female, r$n_male),
   '',
   'PRIMARY',
   sprintf('  AUC (female higher): %.3f   rough 95%% interval %.2f to %.2f', r$auc, r$interval[1], r$interval[2]),
   sprintf('  Exact one-sided p: %.4f', r$p),
   '  For reference, the earlier look on the all-48 scale: AUC .900, p .0152',
   '',
   'SECONDARY',
   sprintf('  Mature cut-off %.2f: juvenile females right %d/%d, males right %d/%d, juveniles above the cut-off %d/%d',
           r$cut, r$females_right, r$n_female, r$males_right, r$n_male, r$juveniles_above_cut, r$n_female + r$n_male),
   sprintf('  Within sites: %s', pairs),
   sprintf('  Female minus male, mean: juveniles %+.2f, mature %+.2f', r$gap_juvenile, r$gap_mature),
   sprintf('  Medians: juvenile F %.2f, juvenile M %.2f, mature F %.2f, mature M %.2f', r$medians['jf'], r$medians['jm'], r$medians['mf'], r$medians['mm']),
   sprintf('  Juvenile range: %.2f to %.2f', r$range[1], r$range[2]),
   sprintf('  Mature AUC, in-sample (these animals chose the gene, so optimistic): %.3f', r$mature_auc))
}

zj_selftest <- function() {
 stopifnot(zj_auc(c(3, 4), c(1, 2)) == 1, zj_auc(c(1, 2), c(3, 4)) == 0, zj_auc(c(1, 1), c(1, 1)) == .5)
 x <- 1:11; top <- x > 6
 stopifnot(sum(top) == 5L, abs(zj_exact_p(x, top) - 1 / 462) < 1e-12, zj_exact_p(x, x <= 5) == 1)
 stopifnot(zj_interval(1, 5, 6)[2] == 1, all(zj_interval(.5, 5, 6) >= 0), zj_interval(.5, 5, 6)[1] < .5, zj_interval(.5, 5, 6)[2] > .5)
 d <- rbind(data.frame(Sample = paste0('J', 1:11), Group = 'Juvenile', Sex = rep(c('Female', 'Male'), c(5, 6)),
                       Site = c('A', 'A', 'B', 'C', 'C', 'A', 'B', 'B', 'D', 'D', 'D'), ZP1 = c(3.6, 3.5, 3.4, 3.3, 3.2, 3.1, 3.0, 2.9, 2.8, 2.7, 2.6)),
            data.frame(Sample = paste0('M', 1:6), Group = 'Mature', Sex = rep(c('Female', 'Male'), 3), Site = 'A', ZP1 = c(6, 3, 6, 3, 6, 3)))
 r <- zj_analyse(d)
 stopifnot(r$auc == 1, abs(r$p - 1 / 462) < 1e-12, r$cut == 4.5, r$females_right == 0L, r$males_right == 6L, r$juveniles_above_cut == 0L,
           identical(r$site$Site, c('A', 'B')), identical(r$site$Pairs, c(2L, 2L)), identical(r$site$Female_higher, c(2, 2)),
           abs(r$gap_mature - 3) < 1e-12, length(zj_summary(r)) == 15L)
 cat('PASS zp1 juvenile self-test\n')
 invisible(TRUE)
}

zj_selftest()
runs <- arg('runs', ''); if (!startsWith(runs, '/')) stop('--runs=/absolute/path is required')

res <- readRDS(file.path(runs, 'mature37_v1', 'groups', 'T2_final_outer', 'result.rds'))
stopifnot(identical(res$status, 'complete'))
v <- res$value
if (sum(colnames(v$raw) == 'ZP1') != 1L) stop('ZP1 is not a single column of the saved matrix: ', paste(head(colnames(v$raw), 40), collapse = ' '))
stopifnot(identical(colnames(v$new_raw), colnames(v$raw)), identical(rownames(v$raw), v$training_samples))
genes <- read.csv(file.path(runs, 'mature37_v1', 'final_model_genes.csv'), stringsAsFactors = FALSE)
b <- genes$Coefficient[genes$Trial == 'T2' & genes$Gene == 'ZP1']
stopifnot(length(b) == 1L, b < 0)   # negative = higher in females, the direction tested here
labels <- read.csv(file.path(runs, 'full48_colab_native_v2_oof_T2.csv'), stringsAsFactors = FALSE)
stopifnot(nrow(labels) == 48L, !anyDuplicated(labels$Sample), all(c('Sample', 'Truth', 'Maturity', 'Site') %in% names(labels)))
juveniles <- labels$Sample[tolower(labels$Maturity) == 'juvenile']; mature <- setdiff(labels$Sample, juveniles)
stopifnot(length(juveniles) == 11L, length(mature) == 37L, setequal(rownames(v$raw), mature),
          all(juveniles %in% rownames(v$new_raw)), !any(juveniles %in% rownames(v$raw)))
pick <- function(s, m, group) {
 i <- match(s, labels$Sample)
 data.frame(Sample = s, Group = group, Sex = labels$Truth[i], Site = labels$Site[i], ZP1 = as.numeric(m[s, 'ZP1']), stringsAsFactors = FALSE)
}
r <- zj_analyse(rbind(pick(mature, v$raw, 'Mature'), pick(juveniles, v$new_raw, 'Juvenile')))
out <- file.path(runs, 'zp1_juvenile_check'); dir.create(out, showWarnings = FALSE)
write.csv(r$table, file.path(out, 'zp1_juvenile_animals.csv'), row.names = FALSE)
if (!is.null(r$site)) write.csv(r$site, file.path(out, 'zp1_juvenile_sites.csv'), row.names = FALSE)
writeLines(zj_summary(r), file.path(out, 'zp1_juvenile_summary.txt'))
cat(zj_summary(r), sep = '\n'); cat('\nJuveniles, lowest to highest ZP1:\n')
print(r$table[r$table$Group == 'Juvenile', c('Sample', 'Sex', 'Site', 'ZP1', 'Call_at_mature_cut')], row.names = FALSE, digits = 3)
cat('\nSaved to', out, '\n')
