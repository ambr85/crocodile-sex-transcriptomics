#!/usr/bin/env Rscript
# Repaired no-juvenile validation: nested LOOCV on the 37 sub-adult and adult wild known-sex
# animals (T2 and T3), plus the final 37-animal models and locked predictions.
#
#   Rscript run_mature37.R --selftest
#   Rscript run_mature37.R --out=/abs/dir --preflight
#   Rscript run_mature37.R --out=/abs/dir --workers=6
#
# Every data-dependent step (guarded rlog ~Site, WGCNA network, pathway exclusions, native keepX
# tuning, sPLS-DA discovery, ranking, top 30, scaling, elastic net) uses only each fit's
# non-juvenile training animals. Juveniles enter no fit and their sex labels are removed from
# the modelling metadata. All recipe details: README.md in this folder.
# The validation files (full48_execution) and final48 are not changed; final48_assemble is reused.
args <- commandArgs(trailingOnly = TRUE)
script <- sub('^--file=', '', commandArgs()[startsWith(commandArgs(), '--file=')][1])
home <- dirname(normalizePath(script)); here <- dirname(home)
repair <- file.path(here, 'remaining_repairs'); full <- file.path(here, 'full48_execution'); final48 <- file.path(here, 'final48')
root <- normalizePath(file.path(here, '..', '..'))
arg <- function(k, d) { a <- args[startsWith(args, paste0('--', k, '='))]; if (length(a)) sub(paste0('^--', k, '='), '', tail(a, 1)) else d }
EXTERNAL <- c('ANIMAL_031_TOKEN', 'ANIMAL_001_TOKEN', 'ANIMAL_002_TOKEN', 'ANIMAL_003_TOKEN', 'ANIMAL_004_TOKEN', 'ANIMAL_005_TOKEN')

if ('--selftest' %in% args) {
 source(file.path(here, 'stage3_inner.R')); source(file.path(final48, 'final48_engine.R')); source(file.path(home, 'mature37_engine.R'))
 stopifnot(requireNamespace('glmnet', quietly = TRUE))
 mature37_selftest(); quit(status = 0)
}

out <- arg('out', ''); if (!startsWith(out, '/')) stop('--out=/absolute/path is required')
workers <- as.integer(arg('workers', '6')); stopifnot(is.finite(workers), workers >= 1)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
core <- c('controlled_engine.R', 'stage2_tuning.R', 'stage3_inner.R', 'stage4_preprocessing.R', 'stage4_guarded_rlog.R',
          'stage4_reference_cache.R', 'stage4_model_interface.R', 'stage5_network.R')
repairs <- c('checkpoint_jobs.R', 'pathway_jobs.R', 'innermost_jobs.R', 'tuning_jobs.R', 'strict_tuning.R', 'strict_model_interface.R')
for (f in core) source(file.path(here, f)); for (f in repairs) source(file.path(repair, f))
source(file.path(full, 'native_select.R')); source(file.path(final48, 'final48_engine.R')); source(file.path(home, 'mature37_engine.R'))
# Original Codex body of stage5_hash (see final48/run_final48.R: the ported copy always returned NA).
stage5_hash <- function(x) { f <- tempfile('stage5_', tmpdir = tempdir()); on.exit(unlink(f)); saveRDS(x, f, compress = FALSE)
 h <- unname(tools::md5sum(f)); if (is.na(h)) stop('stage5_hash failed'); h }
for (p in c('DESeq2', 'WGCNA', 'mixOmics', 'glmnet', 'filelock', 'jsonlite', 'dplyr')) stopifnot(requireNamespace(p, quietly = TRUE))
lock <- filelock::lock(file.path(out, 'run.lock'), timeout = 0); if (is.null(lock)) stop('This mature37 run is already active')
guard <- new.env(); guard$lock <- lock; reg.finalizer(guard, function(e) try(filelock::unlock(e$lock), silent = TRUE), onexit = TRUE)

ctx <- stage3_compact_context(controlled_load(root)); cfg <- stage3_config()
old <- ctx$original$T2$metadata_known; known <- old$Sample
traits <- read.csv(file.path(root, 'Ind_traits.csv'), stringsAsFactors = FALSE)
metadata <- traits[match(known, traits$Sample), , drop = FALSE]
stopifnot(length(known) == 48, identical(metadata$Sample, known), sum(metadata$Sex == 'Female') == 22, sum(metadata$Sex == 'Male') == 26)
for (k in c('Site', 'Sex', 'Maturity', 'TL', 'Weight')) stopifnot(identical(as.character(metadata[[k]]), as.character(old[[k]])))
stopifnot(all(EXTERNAL %in% traits$Sample), !any(EXTERNAL %in% known))
plan <- mature37_plan(metadata, ctx$env$T2$make_stratified_fold_id, EXTERNAL, cfg)
queue <- mature37_jobs(plan); jobs <- c(queue$final, queue$validation)
metadata37 <- metadata[match(plan$cohort, metadata$Sample), , drop = FALSE]
# Modelling code can only see the 37: juvenile sex labels are not in its metadata.
for (t in c('T2', 'T3')) ctx$original[[t]]$metadata_known <- metadata37
raw <- stage4_read_counts(root, c(known, EXTERNAL))   # non-cohort animals are only ever projected
stopifnot(identical(colnames(raw$counts), c(known, EXTERNAL)))
snapshot_path <- file.path(repair, 'pathway_repair/historical_snapshot.rds'); config_path <- file.path(repair, 'pathway_repair/config.rds')
snapshot <- readRDS(snapshot_path); pathway_config <- readRDS(config_path); repair_validate_pathways(snapshot)
network_source <- file.path(root, 'SexBaseline_Paper1_DESeq2_T2/T2_04_WGCNA_sex_axis_modules_ALLGENES.R')
settings <- stage5_settings(network_source); choose_power <- load_original_functions(network_source, list())$choose_soft_power
code <- c(file.path(here, core), file.path(repair, repairs), file.path(full, 'native_select.R'), file.path(final48, 'final48_engine.R'),
          file.path(home, c('mature37_engine.R', 'run_mature37.R')))
inputs <- c(ctx$files, raw$files, file.path(root, 'Ind_traits.csv'), snapshot_path, config_path, network_source)
manifest <- list(purpose = 'repaired no-juvenile nested LOOCV (37 animals, T2/T3) and final 37-animal models',
 inputs = tools::md5sum(inputs), code = tools::md5sum(code), plan = plan, config = cfg, settings = settings,
 packages = sapply(c('DESeq2', 'WGCNA', 'mixOmics', 'glmnet'), function(p) as.character(packageVersion(p))),
 R = R.version.string, tuning = 'native')
mf <- file.path(out, 'manifest.rds')
if (file.exists(mf) && !identical(readRDS(mf), manifest)) stop('Inputs/code/environment changed: use a new run directory')
if (!file.exists(mf)) repair_atomic(manifest, mf)
manifest_hash <- repair_hash(manifest)
write.csv(do.call(rbind, lapply(unname(jobs), function(j) data.frame(Job = j$id, Trial = j$trial, Kind = j$kind, Case = j$case,
  Training = length(j$training), Validation = length(j$validation), New = length(j$new), Seed = j$seed))), file.path(out, 'job_plan.csv'), row.names = FALSE)
if ('--preflight' %in% args) {
 sites <- table(metadata37$Site)
 cat('PREFLIGHT PASS: 37 training animals (17 F / 20 M), sites', paste(names(sites), sites, sep = '=', collapse = ' '), '\n',
     ' never fitted:', length(plan$juveniles), 'juveniles and', paste(EXTERNAL, collapse = ' '), '\n',
     ' queue: 12 final-model jobs, then', length(queue$validation), 'validation jobs (37 animals x 2 trials x 6 fits)\n')
 quit(status = 0)
}

started <- Sys.time()
status <- function(phase, error = NULL) {
 states <- vapply(jobs, function(j) { p <- file.path(out, 'groups', j$id, 'state.json')
  if (file.exists(p)) as.character(jsonlite::read_json(p)$state) else 'pending' }, character(1))
 repair_atomic(list(phase = phase, updated = repair_clock(), timezone = 'Asia/Tokyo', pid = Sys.getpid(),
  jobs_total = length(jobs), jobs_complete = sum(states == 'complete'), jobs_failed = sum(startsWith(states, 'failed')), workers = workers,
  elapsed_seconds = as.numeric(difftime(Sys.time(), started, units = 'secs')), error = error), file.path(out, 'status.json'), json = TRUE)
}
job_state <- function(j, state) repair_atomic(list(job = j$id, state = state, updated = repair_clock(), pid = Sys.getpid()),
  file.path(out, 'groups', j$id, 'state.json'), json = TRUE)

# As run_full48.R parent_context (same reference/network cache keys and handlers), minus the
# audit-only diagnostics. All 54 count columns are projected; only `training` is fitted.
parent_context <- function(trial, training, id) {
 stopifnot(all(training %in% plan$cohort), !any(plan$new %in% training))
 meta <- metadata37[match(training, metadata37$Sample), , drop = FALSE]
 datahash <- repair_hash(list(training = training, counts = raw$counts[, training, drop = FALSE], Site = meta$Site))
 refid <- paste0('parent_', datahash)
 handler <- function(job, progress) {
  progress('fitting parent training reference')
  m <- stage4_fit_guarded(raw$counts[, training, drop = FALSE], meta)
  x <- stage4_apply_guarded(m, raw$counts)
  order <- c(intersect(colnames(ctx$original$T2$expression_known), colnames(x)), sort(setdiff(colnames(x), colnames(ctx$original$T2$expression_known))))
  x <- x[, order, drop = FALSE]
  list(reference = repair_compact_reference(m), expression = x, training_samples = training, role = 'prediction_train_only', module_scores = NULL)
 }
 r <- repair_run_jobs(list(list(id = refid, seed = 1L, payload = list(training = training, datahash = datahash))), handler,
  file.path(out, 'parent_references'), file.path(out, 'groups', id, 'parent_reference_status'),
  list(run = manifest_hash, phase_label = 'parent training reference'), workers = 1L, kind = 'preprocessing')
 cache <- repair_read_checkpoint(r[[1]]$path)$value
 stopifnot(all(c(training, plan$new) %in% rownames(cache$expression)))
 network_handler <- function(job, progress) { progress('building training-only network'); stage5_fit_network(cache, settings, choose_power, threads = 1L) }
 n <- repair_run_jobs(list(list(id = refid, seed = 1L, payload = list(reference = r[[1]]$path, input_hash = stage5_hash(stage5_network_input(cache))))), network_handler,
  file.path(out, 'parent_networks'), file.path(out, 'groups', id, 'network_status'),
  list(run = manifest_hash, phase_label = 'training-only gene network'), workers = 1L, kind = 'preprocessing')
 network <- repair_read_checkpoint(n[[1]]$path)$value
 strict_prediction_context(ctx, trial, cache, network, training, raw$counts, snapshot, pathway_config,
  file.path(out, 'groups', id), file.path(out, 'groups', id, 'cache'))
}
job_path <- function(id) file.path(out, 'groups', id, 'result.rds')
job_signature <- function(j) repair_hash(list(run = manifest_hash, job = j))
run_job <- function(j) {
 path <- job_path(j$id); sig <- job_signature(j)
 if (file.exists(path)) { repair_read_checkpoint(path, sig); job_state(j, 'complete'); return(list(id = j$id, ok = TRUE, cached = TRUE)) }
 job_state(j, 'running'); message(repair_clock(), ' START JOB ', j$id, ' (', length(j$training), ' training animals)')
 tuning <- file.path(out, 'groups', j$id, 'tuning')
 local <- parent_context(j$trial, j$training, j$id)
 value <- if (j$kind == 'inner') {
  stage3_inner_fit(local, j$trial, j$training, j$validation, root, tuning, j$seed, cfg, selector = native_select)
 } else {
  selection <- native_select(local, j$trial, j$training, root, tuning, j$seed)
  x <- selection$raw; selection$raw <- NULL
  stopifnot(identical(rownames(x), j$training))
  newx <- local$original[[j$trial]]$expression_known[j$new, colnames(x), drop = FALSE]
  if (any(!is.finite(newx))) stop('Non-finite projected expression for a held-out animal')
  zp1 <- if (j$trial == 'T2') tryCatch({
   e <- local$env$T2
   mature37_zp1_audit(j$id, local$original$T2$expression_known[j$training, , drop = FALSE], metadata37[match(j$training, metadata37$Sample), , drop = FALSE],
                      selection, local$assignments, e$clean_gene_id, e$safe_anova_term_p, e$site_p_exclusion_threshold)
  }, error = function(err) data.frame(Job = j$id, Audit_error = conditionMessage(err), stringsAsFactors = FALSE)) else NULL
  list(training_samples = j$training, raw = x, new_raw = newx, selection = selection, zp1 = zp1)
 }
 repair_atomic(list(schema = 1L, status = 'complete', signature = sig, value = value, value_hash = repair_hash(value)), path)
 job_state(j, 'complete'); message(repair_clock(), ' COMPLETE JOB ', j$id)
 list(id = j$id, ok = TRUE, cached = FALSE)
}
run_queue <- function(q, label) {
 message(repair_clock(), ' ', label, ': ', length(q), ' jobs on ', workers, ' workers')
 res <- parallel::mclapply(q, function(j) tryCatch(run_job(j), error = function(e) {
   try(job_state(j, paste('failed:', conditionMessage(e))), silent = TRUE)
   message(repair_clock(), ' JOB ERROR ', j$id, ': ', conditionMessage(e)); list(id = j$id, ok = FALSE, error = conditionMessage(e)) }),
  mc.cores = workers, mc.preschedule = FALSE, mc.set.seed = FALSE)
 ok <- vapply(res, function(z) is.list(z) && isTRUE(z$ok), logical(1))
 if (!all(ok)) stop(label, ': ', sum(!ok), ' jobs failed (completed jobs are kept; re-run to resume). ',
  paste(head(paste(names(q)[!ok], vapply(res[!ok], function(z) if (is.null(z)) 'worker died (out of memory? try fewer --workers)' else if (is.list(z)) as.character(z$error)[1] else paste(as.character(z), collapse = ' '), character(1)), sep = ': '), 10), collapse = ' | '))
}
read_job <- function(id) repair_read_checkpoint(job_path(id), job_signature(jobs[[id]]))$value
assemble <- function(trial, case) {
 inner <- lapply(seq_along(case$inner_seeds), function(f) read_job(sprintf('%s_%s_inner_%02d', trial, case$key, f)))
 final48_assemble(trial, case, inner, read_job(sprintf('%s_%s_outer', trial, case$key)), metadata37, cfg)
}
# Write a table once. If it already exists it must be byte-identical (a resumed run may not change locked predictions).
write_locked <- function(table, path) {
 tmp <- tempfile('locked_', tmpdir = dirname(path)); on.exit(unlink(tmp)); write.csv(table, tmp, row.names = FALSE)
 if (file.exists(path)) { if (!identical(unname(tools::md5sum(tmp)), unname(tools::md5sum(path)))) stop('Recomputed predictions differ from the locked file: ', path); return(invisible(FALSE)) }
 if (!file.rename(tmp, path)) stop('Cannot write ', path)
 invisible(TRUE)
}

tryCatch({
 status('running')
 # Stage 1: final 37-animal models and locked predictions.
 run_queue(queue$final, 'MATURE37 FINAL MODELS')
 finals <- lapply(c(T2 = 'T2', T3 = 'T3'), function(trial) {
  z <- assemble(trial, plan$final)
  repair_atomic(list(schema = 1L, status = 'complete', signature = manifest_hash, value = z, value_hash = repair_hash(z)),
   file.path(out, paste0('final_model_', trial, '.rds')))
  z
 })
 tb <- final48_tables(finals)
 tb$predictions$Set <- ifelse(tb$predictions$Sample %in% plan$juveniles, 'Juvenile, held out', ifelse(tb$predictions$Sample == 'ANIMAL_031_TOKEN', 'ANIMAL_031_TOKEN, sex undetermined', 'Captive'))
 pf <- file.path(out, 'final_predictions.csv')
 fresh <- write_locked(tb$predictions, pf)
 write.csv(tb$genes, file.path(out, 'final_model_genes.csv'), row.names = FALSE)
 write.csv(do.call(rbind, lapply(unname(finals), function(z) data.frame(Trial = z$trial, Index = z$index, Fraction = cfg$fractions[z$index],
   CV_deviance = z$cvm[z$index], Genes = sum(abs(z$fit$nonzero$Coefficient) > 1e-12),
   Preselected = length(z$fit$preselected), keepX = paste(z$selection$keepX, collapse = '/')))),
   file.path(out, 'final_model_summary.csv'), row.names = FALSE)
 if (isTRUE(fresh)) writeLines(c(paste('Predictions written', repair_clock(), 'JST, before any comparison with recorded sex in this run.'),
  paste('final_predictions.csv md5', unname(tools::md5sum(pf))), paste('run manifest hash', manifest_hash),
  'Juveniles: held out, never fitted; a test of whether a non-juvenile model transfers to juveniles.',
  'Captive animals: their outcome under the all-48 model was already known when this run was designed, so these are secondary.',
  'ANIMAL_031_TOKEN: sex undetermined, a discussion piece.'), file.path(out, 'PREDICTIONS_LOCKED.txt'))
 status('running'); message(repair_clock(), ' MATURE37 FINAL MODELS COMPLETE. Predictions locked in ', pf); print(tb$predictions)

 # Stage 2: nested LOOCV over the 37 animals.
 run_queue(queue$validation, 'MATURE37 VALIDATION')
 oof <- lapply(c(T2 = 'T2', T3 = 'T3'), function(trial) lapply(plan$cases, function(case) assemble(trial, case)))
 val <- m37_oof_tables(c(oof$T2, oof$T3), metadata37)
 stopifnot(nrow(val$predictions) == 74L, !anyNA(val$predictions$P_Male))
 write.csv(val$predictions, file.path(out, 'out_of_fold_predictions.csv'), row.names = FALSE)
 write.csv(val$genes, file.path(out, 'gene_membership.csv'), row.names = FALSE)
 metrics <- m37_metrics(val$predictions)
 write.csv(metrics, file.path(out, 'validation_metrics.csv'), row.names = FALSE)
 # ZP1 audit: one row per T2 outer fit (the final model, then each held-out animal).
 t2 <- c(list(final = finals$T2), oof$T2)
 audit <- dplyr::bind_rows(lapply(names(t2), function(key) {
  a <- read_job(sprintf('T2_%s_outer', key))$zp1
  a$Case <- key; a$Coefficient <- m37_coef(t2[[key]]); a
 }))
 write.csv(audit, file.path(out, 'zp1_audit.csv'), row.names = FALSE)
 status('complete')
 message(repair_clock(), ' MATURE37 COMPLETE.'); print(metrics)
}, error = function(e) { status('failed', conditionMessage(e)); stop(e) })
