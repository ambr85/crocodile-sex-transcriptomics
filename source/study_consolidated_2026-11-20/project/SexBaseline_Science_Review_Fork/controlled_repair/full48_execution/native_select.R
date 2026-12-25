# "Stage-5" selection for the full run (decided 2026-11-07): identical to
# strict_select EXCEPT that sPLS-DA keepX tuning calls mixOmics::tune.splsda
# (original 50 repeats x 5 folds, original grids and choice rules) once on the
# fitting group's training-only normalized matrix, instead of re-fitting a DESeq2
# reference inside each of the tuner's 500 subfolds.
#
# What is preserved: every data-dependent step (normalization, network, pathway
# exclusions, keepX tuning, sPLS-DA discovery, ranking, top-30, scaling, glmnet)
# still uses only the fitting group's training animals, so held-out animals at
# the outer and inner regression levels never influence their own predictions.
# What is relaxed: inside the tuner, checking subfolds share the group's
# normalization, so internal tuning BER is mildly optimistic. It is never
# reported as performance. Verified in the stage-5 pilot (STAGE5_RESULTS.md).
native_select <- function(ctx, trial, train, root, tuning_dir, seed, repeats = 50L) {
  if (!identical(ctx$network_training_samples, train) || !identical(ctx$preprocessing_training_samples, train) ||
      is.null(ctx$pathway_reference))
    stop('Matching training-only preprocessing, network and pathway references are required')
  if (repeats != 50L || length(train) >= 48) stop('Requires the original budget and fewer than 48 training animals')
  selection <- stage4_select(ctx, trial, train, root, tuning_dir, seed, repeats = 50L)
  if (trial == 'T3' && any(ctx$env[[trial]]$clean_gene_id(colnames(selection$raw)) == 'ZP1')) stop('T3 exclusion failed')
  selection$pathway_reference <- ctx$pathway_reference
  selection$tuning_design <- 'native mixOmics tune.splsda on the fitting group training-only normalized matrix'
  selection
}
