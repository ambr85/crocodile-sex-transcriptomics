#!/usr/bin/env Rscript
# Reviewer analyses 1 and 2 (14 Nov 2026). Writes only inside --out. Finished runs are only read.
#
#   Rscript run_reviewer.R --selftest
#   Rscript run_reviewer.R --out=/abs/dir --runs=/abs/runs [--workers=2] [--reps=2000] [--refs=/abs/dir1,/abs/dir2]
#
# Cohorts: all48 (the 48 wild known-sex animals, leave-one-out) and mature37 (37 sub-adults and adults,
# leave-one-out, plus one model on all 37 that predicts the 11 juveniles, as the current mature model does).
# Each fold uses the training-only guarded rlog already saved by the finished runs (same transform, same
# training animals); a training set with no saved transform is fitted fresh with the same code.
args <- commandArgs(trailingOnly = TRUE)
script <- sub('^--file=', '', commandArgs()[startsWith(commandArgs(), '--file=')][1])
home <- dirname(normalizePath(script)); here <- dirname(home)
repair <- file.path(here, 'remaining_repairs')
root <- normalizePath(file.path(here, '..', '..'))
arg <- function(k, d) { a <- args[startsWith(args, paste0('--', k, '='))]; if (length(a)) sub(paste0('^--', k, '='), '', tail(a, 1)) else d }
source(file.path(home, 'reviewer_engine.R'))
for (p in c('glmnet', 'jsonlite', 'filelock')) stopifnot(requireNamespace(p, quietly = TRUE))
if ('--selftest' %in% args) { rv_selftest(); quit(status = 0) }

source(file.path(repair, 'checkpoint_jobs.R'))   # repair_hash, repair_atomic, repair_read_checkpoint, repair_clock
out <- arg('out', ''); if (!startsWith(out, '/')) stop('--out=/absolute/path is required')
runs <- arg('runs', ''); if (!startsWith(runs, '/') || !dir.exists(runs)) stop('--runs=/absolute/path to the finished runs is required')
workers <- as.integer(arg('workers', '2')); REPS <- as.integer(arg('reps', '2000'))
stopifnot(is.finite(workers), workers >= 1, is.finite(REPS), REPS >= 200)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
if (startsWith(normalizePath(out), paste0(normalizePath(runs), '/')) && !grepl('/reviewer[^/]*$', normalizePath(out)))
 stop('--out must be a new reviewer folder, not inside a finished run')
lock <- filelock::lock(file.path(out, 'run.lock'), timeout = 0); if (is.null(lock)) stop('This reviewer run is already active')
guard <- new.env(); guard$lock <- lock; reg.finalizer(guard, function(e) try(filelock::unlock(e$lock), silent = TRUE), onexit = TRUE)
say <- function(...) message(repair_clock(), ' ', ...)
status <- function(phase, note = NULL, error = NULL, done = NA_integer_, total = NA_integer_)
 repair_atomic(list(phase = phase, note = note, error = error, done = done, total = total, updated = repair_clock(),
  timezone = 'Asia/Tokyo', pid = Sys.getpid(), workers = workers), file.path(out, 'status.json'), json = TRUE)
write_csv <- function(table, name) { path <- file.path(out, name); tmp <- tempfile('.csv_', tmpdir = out); on.exit(unlink(tmp))
 write.csv(table, tmp, row.names = FALSE); if (!file.rename(tmp, path)) stop('Cannot write ', path); invisible(path) }

main <- function() {
 status('running', 'reading animals')
 EXTERNAL <- c('ANIMAL_031_TOKEN', 'ANIMAL_001_TOKEN', 'ANIMAL_002_TOKEN', 'ANIMAL_003_TOKEN', 'ANIMAL_004_TOKEN', 'ANIMAL_005_TOKEN')
 traits <- read.csv(file.path(root, 'Ind_traits.csv'), stringsAsFactors = FALSE)
 meta <- traits[traits$Sex %in% c('Female', 'Male') & !(traits$Sample %in% EXTERNAL), , drop = FALSE]
 stopifnot(nrow(meta) == 48L, sum(meta$Sex == 'Female') == 22L, sum(meta$Sex == 'Male') == 26L, !anyDuplicated(meta$Sample),
           all(meta$Maturity %in% c('Juvenile', 'Sub-adult', 'Adult')), sum(meta$Maturity == 'Juvenile') == 11L,
           !anyNA(meta$TL), !anyNA(meta$Weight))
 rownames(meta) <- meta$Sample
 known <- meta$Sample
 mature <- known[meta$Maturity != 'Juvenile']; juveniles <- known[meta$Maturity == 'Juvenile']
 stopifnot(length(mature) == 37L, sum(meta[mature, 'Sex'] == 'Female') == 17L)
 cohorts <- list(all48 = rv_plan(known), mature37 = rv_plan(mature, juveniles))

 # Saved training-only transforms, found by their exact training animals.
 extra <- strsplit(arg('refs', ''), ',', fixed = TRUE)[[1]]; extra <- extra[nzchar(extra)]
 dirs <- unique(c(extra, file.path(runs, 'mature37_v1/parent_references'),
                  file.path(runs, sprintf('full48_colab_native_v2_shard%dof6/parent_references', 1:6)), file.path(runs, 'final48_v2/parent_references')))
 dirs <- dirs[dir.exists(dirs)]
 needed <- unique(unlist(lapply(cohorts, function(pl) vapply(pl, function(k) rv_set_key(k$training), character(1)))))
 idx_file <- file.path(out, 'reference_index.csv')
 if (file.exists(idx_file)) idx <- read.csv(idx_file, stringsAsFactors = FALSE) else {
  status('running', paste('indexing saved transforms in', length(dirs), 'folders'))
  files <- unlist(lapply(dirs, list.files, pattern = '[.]rds$', full.names = TRUE))
  say('Indexing ', length(files), ' saved transforms')
  rows <- parallel::mclapply(files, function(f) tryCatch({ z <- readRDS(f)
    tr <- z$value$training_samples
    if (!identical(z$schema, 1L) || !identical(z$status, 'complete') || is.null(tr) || is.null(z$value$expression)) NULL else
     data.frame(Path = f, Key = rv_set_key(tr), Training = length(tr), ValueHash = z$value_hash, stringsAsFactors = FALSE)
   }, error = function(e) NULL), mc.cores = workers, mc.preschedule = FALSE)
  idx <- do.call(rbind, rows)
  if (is.null(idx)) idx <- data.frame(Path = character(), Key = character(), Training = integer(), ValueHash = character())
  write_csv(idx, 'reference_index.csv')
 }
 have <- needed %in% idx$Key
 say(sum(have), ' of ', length(needed), ' training sets have a saved transform; ', sum(!have), ' will be fitted fresh')

 # One expression matrix (48 animals x genes) per training set, kept on local disk.
 expr_dir <- file.path(out, 'expr'); dir.create(expr_dir, showWarnings = FALSE)
 expr_path <- function(key) file.path(expr_dir, paste0(substr(repair_hash(key), 1, 16), '.rds'))
 todo <- needed[!file.exists(vapply(needed, expr_path, character(1)))]
 if (length(todo)) {
  status('running', paste('loading', length(todo), 'training-only transforms'))
  if (any(!todo %in% idx$Key)) {
   for (f in c('stage4_preprocessing.R', 'stage4_guarded_rlog.R')) source(file.path(here, f))
   stopifnot(requireNamespace('DESeq2', quietly = TRUE))
   counts <- stage4_read_counts(root, known)$counts
  }
  res <- parallel::mclapply(todo, function(key) tryCatch({
   training <- strsplit(key, '|', fixed = TRUE)[[1]]
   if (key %in% idx$Key) {
    path <- idx$Path[match(key, idx$Key)]
    z <- repair_read_checkpoint(path)     # verifies the saved checksum
    x <- z$value$expression; vh <- z$value_hash; source_note <- path
    stopifnot(rv_set_key(z$value$training_samples) == key)
   } else {
    m <- stage4_fit_guarded(counts[, training, drop = FALSE], meta[training, c('Sample', 'Site'), drop = FALSE])
    x <- stage4_apply_guarded(m, counts); vh <- repair_hash(x); source_note <- 'fitted fresh (training animals only)'
   }
   stopifnot(all(known %in% rownames(x)))
   x <- x[known, , drop = FALSE]
   if (any(!is.finite(x))) stop('Non-finite expression')
   repair_atomic(list(key = key, value_hash = vh, source = source_note, expression = x), expr_path(key))
   TRUE
  }, error = function(e) conditionMessage(e)), mc.cores = workers, mc.preschedule = FALSE)
  bad <- !vapply(res, isTRUE, logical(1))
  if (any(bad)) stop('Could not prepare ', sum(bad), ' training transforms: ', paste(head(unlist(res[bad]), 3), collapse = ' | '))
 }
 EXPR <- setNames(lapply(needed, function(k) readRDS(expr_path(k))), needed)
 sources <- data.frame(Key_hash = vapply(needed, function(k) substr(repair_hash(k), 1, 16), character(1)), Training = vapply(needed, function(k) length(strsplit(k, '|', fixed = TRUE)[[1]]), integer(1)),
                       Genes = vapply(EXPR, function(e) ncol(e$expression), integer(1)), Source = vapply(EXPR, `[[`, character(1), 'source'), row.names = NULL)
 write_csv(sources, 'transform_sources.csv')

 # Jobs: every cohort x model x fold (plus the final model of each cohort).
 code_hash <- unname(tools::md5sum(c(file.path(home, 'reviewer_engine.R'), file.path(home, 'run_reviewer.R'))))
 jobs <- list()
 for (cn in names(cohorts)) for (m in RV_MODELS) for (k in cohorts[[cn]]) {
  id <- paste(cn, m, k$key, sep = '__'); jobs[[id]] <- list(id = id, cohort = cn, model = m, key = k$key, kind = k$kind, training = k$training, new = k$new)
 }
 job_dir <- file.path(out, 'jobs'); dir.create(job_dir, showWarnings = FALSE)
 job_path <- function(j) file.path(job_dir, paste0(j$id, '.rds'))
 signature <- function(j) repair_hash(list(code = code_hash, job = j[c('cohort', 'model', 'training', 'new')], transform = EXPR[[rv_set_key(j$training)]]$value_hash, alpha = RV_ALPHA))
 run_job <- function(j) {
  sig <- signature(j); path <- job_path(j)
  if (file.exists(path)) { z <- tryCatch(readRDS(path), error = function(e) NULL); if (!is.null(z) && identical(z$signature, sig)) return(TRUE) }
  e <- EXPR[[rv_set_key(j$training)]]$expression
  x <- rv_features(j$model, e, meta[rownames(e), , drop = FALSE])
  y <- as.numeric(meta[j$training, 'Sex'] == 'Male')
  newrows <- if (length(j$new)) j$new else j$training[1]   # final all-48 model: no animal left to predict
  r <- rv_fit_predict(j$model, x[j$training, , drop = FALSE], y, x[newrows, , drop = FALSE])
  if (!length(j$new)) r$p <- setNames(numeric(), character())
  zp1 <- rv_zp1_column(colnames(e))
  r$zp1_coefficient <- if (j$model == 'ZP1') r$nonzero$Coefficient else { v <- r$nonzero$Coefficient[r$nonzero$Feature == zp1]; if (length(v)) v else 0 }
  r$nonzero$Feature[r$nonzero$Feature == zp1] <- 'ZP1'
  r$genes_in_transform <- ncol(e)
  repair_atomic(list(signature = sig, job = j, result = r), path)
  TRUE
 }
 ids <- names(jobs)
 # Large models first so the slowest jobs are not left to the end.
 ids <- ids[order(!vapply(jobs, function(j) j$model %in% c('B', 'B_noZP1', 'C', 'C_fixed'), logical(1)))]
 say(length(ids), ' fitting jobs on ', workers, ' workers')
 status('running', 'fitting models', done = 0L, total = length(ids))
 batches <- split(ids, ceiling(seq_along(ids) / (workers * 6L)))
 done <- 0L
 for (b in batches) {
  res <- parallel::mclapply(jobs[b], function(j) tryCatch(run_job(j), error = function(e) paste(j$id, conditionMessage(e))),
                            mc.cores = workers, mc.preschedule = FALSE)
  bad <- !vapply(res, isTRUE, logical(1))
  if (any(bad)) stop(sum(bad), ' jobs failed (finished jobs are kept; re-run to resume): ', paste(head(unlist(res[bad]), 3), collapse = ' | '))
  done <- done + length(b); status('running', 'fitting models', done = done, total = length(ids))
  say('jobs complete: ', done, ' of ', length(ids))
 }

 # Predictions of the new models.
 status('running', 'summarising')
 R <- lapply(jobs, function(j) readRDS(job_path(j))$result)
 pred <- do.call(rbind, lapply(names(jobs), function(id) { j <- jobs[[id]]; r <- R[[id]]
  if (!length(j$new)) return(NULL)
  data.frame(Cohort = j$cohort, Model = j$model, Sample = j$new, P_Male = unname(r$p[j$new]),
             Features = if (j$model == 'ZP1') 1L else nrow(r$nonzero), Source = if (j$kind == 'loo') 'leave-one-out' else 'final mature model, juvenile held out',
             stringsAsFactors = FALSE) }))
 # The current (repaired) pipeline's saved predictions, same animals.
 cur48 <- do.call(rbind, lapply(c('T2', 'T3'), function(t) { d <- read.csv(file.path(runs, sprintf('full48_colab_native_v2_oof_%s.csv', t)), stringsAsFactors = FALSE)
  data.frame(Cohort = 'all48', Model = paste0('Current_', t), Sample = d$Sample, P_Male = d$P_Male, Features = d$Genes, Source = 'leave-one-out', Saved_truth = d$Truth, stringsAsFactors = FALSE) }))
 oof <- read.csv(file.path(runs, 'mature37_v1/out_of_fold_predictions.csv'), stringsAsFactors = FALSE)
 fin <- read.csv(file.path(runs, 'mature37_v1/final_predictions.csv'), stringsAsFactors = FALSE)
 fin <- fin[fin$Sample %in% juveniles, , drop = FALSE]
 cur37 <- rbind(data.frame(Cohort = 'mature37', Model = paste0('Current_', oof$Trial), Sample = oof$Sample, P_Male = oof$P_Male, Features = oof$Genes, Source = 'leave-one-out', Saved_truth = oof$Truth, stringsAsFactors = FALSE),
                data.frame(Cohort = 'mature37', Model = paste0('Current_', fin$Trial), Sample = fin$Sample, P_Male = fin$P_Male, Features = fin$Genes, Source = 'final mature model, juvenile held out', Saved_truth = NA, stringsAsFactors = FALSE))
 cur <- rbind(cur48, cur37)
 stopifnot(all(is.na(cur$Saved_truth) | cur$Saved_truth == meta[cur$Sample, 'Sex']))
 for (cn in names(cohorts)) for (t in c('Current_T2', 'Current_T3')) {
  want <- if (cn == 'all48') known else c(mature, juveniles)
  got <- cur$Sample[cur$Cohort == cn & cur$Model == t]
  if (!setequal(got, want) || anyDuplicated(got)) stop('Saved predictions of ', t, ' (', cn, ') do not cover the expected animals')
 }
 cur$Saved_truth <- NULL
 pred <- rbind(pred, cur)
 pred$Truth <- meta[pred$Sample, 'Sex']; pred$Maturity <- meta[pred$Sample, 'Maturity']; pred$Site <- meta[pred$Sample, 'Site']
 pred$Predicted <- ifelse(pred$P_Male >= .5, 'Male', 'Female')
 stopifnot(!anyNA(pred$P_Male), all(is.finite(pred$P_Male)))
 write_csv(pred[order(pred$Cohort, pred$Model, pred$Maturity, pred$Sample), ], 'predictions.csv')

 strata <- list(
  all48 = list('All 48' = function(d) rep(TRUE, nrow(d)), 'Juvenile' = function(d) d$Maturity == 'Juvenile', 'Sub-adult' = function(d) d$Maturity == 'Sub-adult',
               'Adult' = function(d) d$Maturity == 'Adult', 'Sub-adult + Adult' = function(d) d$Maturity != 'Juvenile'),
  mature37 = list('All 37' = function(d) d$Source == 'leave-one-out', 'Sub-adult' = function(d) d$Maturity == 'Sub-adult', 'Adult' = function(d) d$Maturity == 'Adult',
                  'Juvenile (mature model)' = function(d) d$Maturity == 'Juvenile'))
 models <- c(RV_MODELS, 'Current_T2', 'Current_T3')
 metrics <- list(); comps <- list()
 for (cn in names(strata)) for (sn in names(strata[[cn]])) {
  sets <- lapply(setNames(models, models), function(m) { d <- pred[pred$Cohort == cn & pred$Model == m, , drop = FALSE]; d <- d[strata[[cn]][[sn]](d), , drop = FALSE]; d[order(d$Sample), , drop = FALSE] })
  for (m in models) metrics[[length(metrics) + 1L]] <- cbind(data.frame(Cohort = cn, Stratum = sn, Model = m, stringsAsFactors = FALSE), rv_metrics(sets[[m]], REPS))
  for (ref in c('Current_T2', 'ZP1')) for (m in setdiff(models, ref)) {
   v <- rv_paired(sets[[m]], sets[[ref]], REPS)
   comps[[length(comps) + 1L]] <- data.frame(Cohort = cn, Stratum = sn, Model = m, Compared_with = ref, AUC_difference = v[['Difference']],
     Low = v[['Low']], High = v[['High']], Bootstrap_p = v[['P_two_sided']], stringsAsFactors = FALSE)
  }
 }
 metrics <- do.call(rbind, metrics); comps <- do.call(rbind, comps)
 write_csv(metrics, 'metrics_by_size_class.csv'); write_csv(comps, 'paired_comparisons.csv')

 # Fold details and gene-level interpretation (elastic-net gene models).
 folds <- do.call(rbind, lapply(names(jobs), function(id) { j <- jobs[[id]]; r <- R[[id]]
  data.frame(Cohort = j$cohort, Model = j$model, Fold = j$key, Training = length(j$training), Features_offered = r$features_in,
             Features_selected = if (j$model == 'ZP1') 1L else nrow(r$nonzero), Lambda = r$lambda, ZP1_coefficient = r$zp1_coefficient,
             Genes_in_transform = r$genes_in_transform, Note = r$note, stringsAsFactors = FALSE) }))
 write_csv(folds, 'fold_details.csv')
 genes <- do.call(rbind, lapply(names(cohorts), function(cn) do.call(rbind, lapply(c('A', 'B', 'B_noZP1', 'C', 'C_fixed'), function(m) {
  loo <- names(jobs)[vapply(jobs, function(j) j$cohort == cn && j$model == m && j$kind == 'loo', logical(1))]
  co <- do.call(rbind, lapply(loo, function(id) R[[id]]$nonzero))
  fc <- R[[paste(cn, m, 'final', sep = '__')]]$nonzero
  z <- rv_selection_table(co, length(loo), fc)
  if (is.null(z)) NULL else cbind(data.frame(Cohort = cn, Model = m, stringsAsFactors = FALSE), z) }))))
 if (!is.null(genes)) write_csv(genes, 'gene_selection.csv')

 # Plain-text summary.
 f3 <- function(x) ifelse(is.na(x), '  NA ', sprintf('%.2f', x))
 line_for <- function(cn, m) { d <- metrics[metrics$Cohort == cn & metrics$Model == m, , drop = FALSE]
  paste(sprintf('%-10s', m), paste(sprintf('%s %s [%s-%s]', d$Stratum, f3(d$AUC), f3(d$AUC_low), f3(d$AUC_high)), collapse = ' | ')) }
 zsel <- function(cn, m) { d <- folds[folds$Cohort == cn & folds$Model == m & folds$Fold != 'final', , drop = FALSE]; sprintf('%d of %d folds', sum(d$ZP1_coefficient != 0), nrow(d)) }
 lines <- c('REVIEWER ANALYSES 1 AND 2: baseline models and ZP1 alone, nested leave-one-out',
  'AUC = chance a male scores above a female (0.5 = guessing). Brackets: 95% bootstrap interval. Elastic net alpha 0.5; penalty by inner leave-one-out.',
  'A = length + weight; B = all expressed genes; B_noZP1 = all genes except ZP1; C = genes + length + weight (C_fixed: length and weight always kept);',
  'ZP1 = ZP1 expression alone; Current_T2/T3 = the repaired pipeline already run (saved predictions).', '')
 for (cn in names(cohorts)) {
  lines <- c(lines, paste0('== ', cn, if (cn == 'all48') ' (all 48 animals, leave-one-out)' else ' (37 sub-adults and adults, leave-one-out; juveniles scored by the model on all 37)'))
  for (m in models) lines <- c(lines, line_for(cn, m))
  lines <- c(lines, paste('ZP1 kept by the all-genes model (B):', zsel(cn, 'B'), '; by C:', zsel(cn, 'C')))
  key <- comps[comps$Cohort == cn & comps$Stratum == names(strata[[cn]])[1] & ((comps$Model == 'ZP1' & comps$Compared_with == 'Current_T2') | (comps$Model %in% c('B', 'C', 'Current_T2') & comps$Compared_with == 'ZP1')), , drop = FALSE]
  for (i in seq_len(nrow(key))) lines <- c(lines, sprintf('  %s minus %s: %+.2f [%+.2f to %+.2f], bootstrap p %.3f', key$Model[i], key$Compared_with[i], key$AUC_difference[i], key$Low[i], key$High[i], key$Bootstrap_p[i]))
  lines <- c(lines, '')
 }
 lines <- c(lines, 'Limits: groups are small (juveniles 5 F / 6 M, sub-adults 5 F / 8 M, adults 12 F / 12 M), so per-group intervals are wide.',
  'Sites are unbalanced by sex (CBR all female, IL all male); compare WithinSiteAUC in metrics_by_size_class.csv before reading a model as sex-specific.',
  'All animals come from the same study; none of this replaces testing in new animals.')
 writeLines(lines, file.path(out, 'reviewer_summary.txt')); cat(paste(lines, collapse = '\n'), '\n')
 status('complete', 'done', done = length(ids), total = length(ids))
}

tryCatch(main(), error = function(e) { try(status('failed', error = conditionMessage(e)), silent = TRUE); stop(e) })
say('REVIEWER ANALYSES COMPLETE')
