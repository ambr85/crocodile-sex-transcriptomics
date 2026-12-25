#!/usr/bin/env Rscript
# Final all-48 T2 and T3 models and LOCKED predictions for animals never used in fitting:
# ANIMAL_031_TOKEN (juvenile, sex undetermined) and the 5 captive CC animals (ANIMAL_001_TOKEN ANIMAL_002_TOKEN ANIMAL_003_TOKEN ANIMAL_004_TOKEN ANIMAL_005_TOKEN).
#
#   Rscript run_final48.R --selftest
#   Rscript run_final48.R --out=/abs/dir --preflight
#   Rscript run_final48.R --out=/abs/dir --workers=6
#
# Recipe: identical to one outer case of the full-48 validation (run_full48.R), with the
# 48 known-sex wild animals as training and the 6 new animals as test:
#  * 5 stratified inner folds over the 48 (5 x ~38 training animals) choose the glmnet
#    penalty by out-of-fold deviance, exactly as in each validation case;
#  * the 48-animal fit re-runs every data-dependent step on the 48 only: guarded rlog
#    reference (~Site), WGCNA network, pathway exclusions, native keepX tuning (50 repeats),
#    sPLS-DA discovery, ranking, top 30, scaling, elastic net;
#  * new animals are projected one by one through the frozen 48-animal reference; their
#    counts never enter a fit, a normalisation, a tuning step or a gene ranking.
# Code changes vs the validation: none in the validation files. The two "fewer than 48
# training animals" guards (in strict_prediction_context and native_select) are lifted
# only in local copies below, used only by the two 48-animal jobs. The inner jobs call the
# validation functions unchanged. Audit-only diagnostics are not run.
# These predictions are applications of the model, not validation: the model's accuracy
# is the full-48 LOOCV estimate. CC truth is never read here (score it separately, after
# PREDICTIONS_LOCKED.txt exists).
args <- commandArgs(trailingOnly = TRUE)
script <- sub('^--file=', '', commandArgs()[startsWith(commandArgs(), '--file=')][1])
home <- dirname(normalizePath(script)); here <- dirname(home)
repair <- file.path(here, 'remaining_repairs'); full <- file.path(here, 'full48_execution')
root <- normalizePath(file.path(here, '..', '..'))
arg <- function(k, d) { a <- args[startsWith(args, paste0('--', k, '='))]; if (length(a)) sub(paste0('^--', k, '='), '', tail(a, 1)) else d }
NEW <- c('ANIMAL_031_TOKEN', 'ANIMAL_001_TOKEN', 'ANIMAL_002_TOKEN', 'ANIMAL_003_TOKEN', 'ANIMAL_004_TOKEN', 'ANIMAL_005_TOKEN')

if ('--selftest' %in% args) {
 source(file.path(here, 'stage3_inner.R')); source(file.path(home, 'final48_engine.R'))
 stopifnot(requireNamespace('glmnet', quietly = TRUE))
 final48_selftest(); quit(status = 0)
}

out <- arg('out', ''); if (!startsWith(out, '/')) stop('--out=/absolute/path is required')
workers <- as.integer(arg('workers', '6')); stopifnot(is.finite(workers), workers >= 1)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
core <- c('controlled_engine.R', 'stage2_tuning.R', 'stage3_inner.R', 'stage4_preprocessing.R', 'stage4_guarded_rlog.R',
          'stage4_reference_cache.R', 'stage4_model_interface.R', 'stage5_network.R')
new <- c('checkpoint_jobs.R', 'pathway_jobs.R', 'innermost_jobs.R', 'tuning_jobs.R', 'strict_tuning.R', 'strict_model_interface.R')
for (f in core) source(file.path(here, f)); for (f in new) source(file.path(repair, f))
source(file.path(full, 'native_select.R')); source(file.path(home, 'final48_engine.R'))
# Correct stage5_hash. In the ported stage5_network.R a "# COLAB PORT" comment swallowed the
# rest of the line (on.exit + saveRDS), so it hashes a file that was never written and always
# returns NA; its "network built from these training values" check then always passes. Results
# were unaffected (network caches are keyed by the training-only reference), but the check was
# off. The validation files stay as they ran; this run uses the original Codex function body.
stage5_hash <- function(x) { f <- tempfile('stage5_', tmpdir = tempdir()); on.exit(unlink(f)); saveRDS(x, f, compress = FALSE)
 h <- unname(tools::md5sum(f)); if (is.na(h)) stop('stage5_hash failed'); h }
for (p in c('DESeq2', 'WGCNA', 'mixOmics', 'glmnet', 'filelock', 'jsonlite', 'dplyr')) stopifnot(requireNamespace(p, quietly = TRUE))
lock <- filelock::lock(file.path(out, 'run.lock'), timeout = 0); if (is.null(lock)) stop('This final run is already active')
guard <- new.env(); guard$lock <- lock; reg.finalizer(guard, function(e) try(filelock::unlock(e$lock), silent = TRUE), onexit = TRUE)

ctx <- stage3_compact_context(controlled_load(root)); cfg <- stage3_config()
old <- ctx$original$T2$metadata_known; known <- old$Sample
traits <- read.csv(file.path(root, 'Ind_traits.csv'), stringsAsFactors = FALSE)
metadata <- traits[match(known, traits$Sample), , drop = FALSE]
stopifnot(length(known) == 48, identical(metadata$Sample, known), sum(metadata$Sex == 'Female') == 22, sum(metadata$Sex == 'Male') == 26)
for (k in c('Site', 'Sex', 'Maturity', 'TL', 'Weight')) stopifnot(identical(as.character(metadata[[k]]), as.character(old[[k]])))
for (t in c('T2', 'T3')) ctx$original[[t]]$metadata_known <- metadata
stopifnot(all(NEW %in% traits$Sample), !any(NEW %in% known))
raw <- stage4_read_counts(root, c(known, NEW))   # new animals are only ever projected
stopifnot(identical(colnames(raw$counts), c(known, NEW)))
plan <- final48_plan(metadata, ctx$env$T2$make_stratified_fold_id, NEW, cfg)
jobs <- final48_jobs(plan)
snapshot_path <- file.path(repair, 'pathway_repair/historical_snapshot.rds'); config_path <- file.path(repair, 'pathway_repair/config.rds')
snapshot <- readRDS(snapshot_path); pathway_config <- readRDS(config_path); repair_validate_pathways(snapshot)
network_source <- file.path(root, 'SexBaseline_Paper1_DESeq2_T2/T2_04_WGCNA_sex_axis_modules_ALLGENES.R')
settings <- stage5_settings(network_source); choose_power <- load_original_functions(network_source, list())$choose_soft_power
code <- c(file.path(here, core), file.path(repair, new), file.path(full, 'native_select.R'), file.path(home, c('final48_engine.R', 'run_final48.R')))
inputs <- c(ctx$files, raw$files, file.path(root, 'Ind_traits.csv'), snapshot_path, config_path, network_source)
manifest <- list(purpose = 'final all-48 T2/T3 fit and locked predictions for never-fitted animals',
 inputs = tools::md5sum(inputs), code = tools::md5sum(code), plan = plan, config = cfg, settings = settings,
 packages = sapply(c('DESeq2', 'WGCNA', 'mixOmics', 'glmnet'), function(p) as.character(packageVersion(p))),
 R = R.version.string, tuning = 'native', new_animals = NEW)
mf <- file.path(out, 'manifest.rds')
if (file.exists(mf) && !identical(readRDS(mf), manifest)) stop('Inputs/code/environment changed: use a new run directory')
if (!file.exists(mf)) repair_atomic(manifest, mf)
manifest_hash <- repair_hash(manifest)
write.csv(do.call(rbind, lapply(jobs, function(j) data.frame(Job = j$id, Trial = j$trial, Kind = j$kind,
  Training = length(j$training), Validation = length(j$validation), Seed = j$seed))), file.path(out, 'job_plan.csv'), row.names = FALSE)
if ('--preflight' %in% args) {
 cat('PREFLIGHT PASS: 48 training animals (22 F / 26 M); new animals', paste(NEW, collapse = ' '),
     '(projected only); 12 jobs:', paste(names(jobs), collapse = ' '), '\n'); quit(status = 0)
}

started <- Sys.time()
status <- function(phase, error = NULL, done = NULL) {
 states <- lapply(jobs, function(j) { p <- file.path(out, 'groups', j$id, 'state.json')
  if (file.exists(p)) jsonlite::read_json(p)$state else 'pending' })
 repair_atomic(list(phase = phase, updated = repair_clock(), timezone = 'Asia/Tokyo', pid = Sys.getpid(),
  jobs_total = length(jobs), jobs = states, workers = workers,
  elapsed_seconds = as.numeric(difftime(Sys.time(), started, units = 'secs')), error = error), file.path(out, 'status.json'), json = TRUE)
}
job_state <- function(j, state) repair_atomic(list(job = j$id, state = state, updated = repair_clock(), pid = Sys.getpid()),
  file.path(out, 'groups', j$id, 'state.json'), json = TRUE)

# Copies of the validation functions with ONLY the "< 48 training animals" guard removed.
final_prediction_context <- function(ctx, trial, cache, network, training, counts, snapshot, pathway_config, work_dir, shared_cache) {
 local <- stage5_prediction_context(ctx, trial, cache, network, training)
 id <- paste0('pathway_', repair_hash(cache$reference$genes))
 p <- repair_pathway_jobs(setNames(list(cache$reference$genes), id), snapshot, pathway_config,
  file.path(shared_cache, 'pathways'), file.path(work_dir, 'pathway'), workers = 1L)
 value <- repair_read_checkpoint(p[[1]]$path)$value
 local$unwanted <- value$unwanted_genes
 local$pathway_reference <- list(database_id = value$database_id, training_genes_hash = value$training_genes_hash, checkpoint = p[[1]]$path)
 local$strict_counts <- counts; local$strict_work_dir <- work_dir; local$strict_shared_cache <- shared_cache
 local
}
final_select <- function(ctx, trial, train, root, tuning_dir, seed, repeats = 50L) {
 if (!identical(ctx$network_training_samples, train) || !identical(ctx$preprocessing_training_samples, train) || is.null(ctx$pathway_reference))
  stop('Matching training-only preprocessing, network and pathway references are required')
 if (repeats != 50L || !identical(train, plan$training)) stop('Final selection requires the original budget and exactly the 48 training animals')
 selection <- stage4_select(ctx, trial, train, root, tuning_dir, seed, repeats = 50L)
 if (trial == 'T3' && any(ctx$env[[trial]]$clean_gene_id(colnames(selection$raw)) == 'ZP1')) stop('T3 exclusion failed')
 selection$pathway_reference <- ctx$pathway_reference
 selection$tuning_design <- 'native mixOmics tune.splsda on the 48-animal normalized matrix'
 selection
}
# As run_full48.R parent_context (same reference/network cache keys and handlers), minus the
# audit-only diagnostics; all 54 count columns are projected, only `training` is fitted.
parent_context <- function(trial, training, id, final) {
 stopifnot(!any(NEW %in% training))
 datahash <- repair_hash(list(training = training, counts = raw$counts[, training, drop = FALSE], Site = metadata$Site[match(training, known)]))
 refid <- paste0('parent_', datahash)
 handler <- function(job, progress) {
  progress('fitting parent training reference')
  m <- stage4_fit_guarded(raw$counts[, training, drop = FALSE], metadata[match(training, known), , drop = FALSE])
  x <- stage4_apply_guarded(m, raw$counts)
  order <- c(intersect(colnames(ctx$original$T2$expression_known), colnames(x)), sort(setdiff(colnames(x), colnames(ctx$original$T2$expression_known))))
  x <- x[, order, drop = FALSE]
  list(reference = repair_compact_reference(m), expression = x, training_samples = training, role = 'prediction_train_only', module_scores = NULL)
 }
 r <- repair_run_jobs(list(list(id = refid, seed = 1L, payload = list(training = training, datahash = datahash))), handler,
  file.path(out, 'parent_references'), file.path(out, 'groups', id, 'parent_reference_status'),
  list(run = manifest_hash, phase_label = 'parent training reference'), workers = 1L, kind = 'preprocessing')
 cache <- repair_read_checkpoint(r[[1]]$path)$value
 stopifnot(all(c(training, NEW) %in% rownames(cache$expression)))
 network_handler <- function(job, progress) { progress('building training-only network'); stage5_fit_network(cache, settings, choose_power, threads = 1L) }
 n <- repair_run_jobs(list(list(id = refid, seed = 1L, payload = list(reference = r[[1]]$path, input_hash = stage5_hash(stage5_network_input(cache))))), network_handler,
  file.path(out, 'parent_networks'), file.path(out, 'groups', id, 'network_status'),
  list(run = manifest_hash, phase_label = 'training-only gene network'), workers = 1L, kind = 'preprocessing')
 network <- repair_read_checkpoint(n[[1]]$path)$value
 make <- if (final) final_prediction_context else strict_prediction_context
 make(ctx, trial, cache, network, training, raw$counts, snapshot, pathway_config,
  file.path(out, 'groups', id), file.path(out, 'groups', id, 'cache'))
}
run_job <- function(j) {
 path <- file.path(out, 'groups', j$id, 'result.rds'); sig <- repair_hash(list(run = manifest_hash, job = j))
 if (file.exists(path)) { repair_read_checkpoint(path, sig); job_state(j, 'complete'); return(list(id = j$id, ok = TRUE, cached = TRUE)) }
 job_state(j, 'running'); message(repair_clock(), ' START JOB ', j$id, ' (', length(j$training), ' training animals)')
 tuning <- file.path(out, 'groups', j$id, 'tuning')
 value <- if (j$kind == 'inner') {
  local <- parent_context(j$trial, j$training, j$id, final = FALSE)
  stage3_inner_fit(local, j$trial, j$training, j$validation, root, tuning, j$seed, cfg, selector = native_select)
 } else {
  local <- parent_context(j$trial, j$training, j$id, final = TRUE)
  selection <- final_select(local, j$trial, j$training, root, tuning, j$seed)
  x <- selection$raw; selection$raw <- NULL
  stopifnot(identical(rownames(x), j$training))
  newx <- local$original[[j$trial]]$expression_known[j$new, colnames(x), drop = FALSE]
  if (any(!is.finite(newx))) stop('Non-finite projected expression for a new animal')
  list(training_samples = j$training, raw = x, new_raw = newx, selection = selection)
 }
 repair_atomic(list(schema = 1L, status = 'complete', signature = sig, value = value, value_hash = repair_hash(value)), path)
 job_state(j, 'complete'); message(repair_clock(), ' COMPLETE JOB ', j$id)
 list(id = j$id, ok = TRUE, cached = FALSE)
}

tryCatch({
 status('running')
 message(repair_clock(), ' FINAL 48: ', length(jobs), ' jobs on ', workers, ' workers')
 res <- parallel::mclapply(jobs, function(j) tryCatch(run_job(j), error = function(e) {
   try(job_state(j, paste('failed:', conditionMessage(e))), silent = TRUE)
   message(repair_clock(), ' JOB ERROR ', j$id, ': ', conditionMessage(e)); list(id = j$id, ok = FALSE, error = conditionMessage(e)) }),
  mc.cores = workers, mc.preschedule = FALSE, mc.set.seed = FALSE)
 ok <- vapply(res, function(z) is.list(z) && isTRUE(z$ok), logical(1))
 if (!all(ok)) stop('Jobs failed (completed jobs are kept; re-run to resume): ',
  paste(names(jobs)[!ok], vapply(res[!ok], function(z) if (is.null(z)) 'worker died (out of memory? try fewer --workers)' else if (is.list(z)) as.character(z$error)[1] else paste(as.character(z), collapse = ' '), character(1)), sep = ': ', collapse = ' | '))
 read_job <- function(id) { j <- jobs[[id]]; repair_read_checkpoint(file.path(out, 'groups', id, 'result.rds'), repair_hash(list(run = manifest_hash, job = j)))$value }
 finals <- lapply(c(T2 = 'T2', T3 = 'T3'), function(trial) {
  inner <- lapply(seq_along(plan$inner_seeds), function(f) read_job(sprintf('%s_inner_%02d', trial, f)))
  z <- final48_assemble(trial, plan, inner, read_job(paste0(trial, '_outer')), metadata, cfg)
  repair_atomic(list(schema = 1L, status = 'complete', signature = manifest_hash, value = z, value_hash = repair_hash(z)),
   file.path(out, paste0('final_model_', trial, '.rds')))
  z
 })
 tb <- final48_tables(finals)
 pf <- file.path(out, 'final_predictions.csv'); write.csv(tb$predictions, pf, row.names = FALSE)
 write.csv(tb$genes, file.path(out, 'final_model_genes.csv'), row.names = FALSE)
 write.csv(do.call(rbind, lapply(finals, function(z) data.frame(Trial = z$trial, Index = z$index, Fraction = cfg$fractions[z$index],
   CV_deviance = z$cvm[z$index], Genes = sum(abs(z$fit$nonzero$Coefficient) > 1e-12),
   Preselected = length(z$fit$preselected), keepX = paste(z$selection$keepX, collapse = '/')))),
   file.path(out, 'final_model_summary.csv'), row.names = FALSE)
 writeLines(c(paste('Predictions written', repair_clock(), 'JST, before any comparison with the CC animals\' recorded sex.'),
  paste('final_predictions.csv md5', unname(tools::md5sum(pf))),
  paste('run manifest hash', manifest_hash),
  'ANIMAL_031_TOKEN: sex undetermined; its prediction is a discussion piece (a juvenile, where the validation shows no reliable signal).'),
  file.path(out, 'PREDICTIONS_LOCKED.txt'))
 status('complete')
 message(repair_clock(), ' FINAL 48 COMPLETE. Predictions locked in ', pf)
 print(tb$predictions)
}, error = function(e) { status('failed', conditionMessage(e)); stop(e) })
