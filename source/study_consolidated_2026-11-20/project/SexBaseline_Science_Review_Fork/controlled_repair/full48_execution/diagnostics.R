# Per-group diagnostics saved for after-the-fact audits (added 2026-11-07).
# NOTHING here feeds the fitted models: predictions, rankings and panels are
# unchanged. Each diagnostic uses only that group's TRAINING animals.
#
# 1. Training-only ZP1 nomination rule. ZP1 was nominated from the full 48-animal
#    DESeq2 (~ Site + Sex, |log2FC| >= 1, padj < 0.05) before sPLS-DA, and T2's
#    ranking then gives it a hard-coded +1. Refitting that SAME rule on each
#    training set shows which genes a leakage-free version of the rule would have
#    nominated. Post hoc, the saved rankings (selection$ranking: RankScore, Is_ZP1)
#    can be re-scored with (a) no bonus and (b) a bonus for these genes, and the
#    top-30 preselection compared, with no further fitting.
#
# 2. ZP1-free network. Trial 3's stated aim is candidate discovery "without ZP1
#    affecting the networks", but the network is built with ZP1 as a node in
#    both trials (as in the original T3). This rebuilds the training-only network
#    without ZP1 and records how far module membership moves (adjusted Rand
#    index) and the saved alternative assignments, so T3's module-derived
#    candidate pool can be re-derived post hoc from selection$panel.

diag_adjusted_rand <- function(a, b) {
  tab <- table(a, b); n <- sum(tab)
  if (n < 2) return(NA_real_)
  s <- sum(choose(tab, 2)); sa <- sum(choose(rowSums(tab), 2)); sb <- sum(choose(colSums(tab), 2))
  expected <- sa * sb / choose(n, 2); maximum <- (sa + sb) / 2
  if (maximum == expected) return(1)
  (s - expected) / (maximum - expected)
}

diag_de_rule <- function(counts, metadata, lfc = 1, padj = 0.05, min_count = 10L, min_samples = 3L) {
  stopifnot(identical(colnames(counts), as.character(metadata$Sample)), !('ANIMAL_031_TOKEN' %in% metadata$Sample))
  keep <- rowSums(counts >= min_count) >= min_samples          # same filter as T2_02
  site <- droplevels(factor(metadata$Site))
  sex <- factor(metadata$Sex, levels = c('Female', 'Male'))
  cd <- data.frame(Site = site, Sex = sex, row.names = metadata$Sample)
  design <- if (nlevels(site) > 1) ~ Site + Sex else ~ Sex      # T2_02 main design
  out <- tryCatch({
    dds <- DESeq2::DESeqDataSetFromMatrix(counts[keep, , drop = FALSE], cd, design)
    dds <- DESeq2::DESeq(dds, quiet = TRUE, parallel = FALSE)
    res <- as.data.frame(DESeq2::results(dds, contrast = c('Sex', 'Male', 'Female'), alpha = padj))
    res$Gene <- rownames(res)
    pass <- !is.na(res$padj) & res$padj < padj & abs(res$log2FoldChange) >= lfc
    list(ok = TRUE, error = NULL,
      passing = res[pass, c('Gene', 'baseMean', 'log2FoldChange', 'pvalue', 'padj')],
      ZP1 = if ('ZP1' %in% res$Gene) res[res$Gene == 'ZP1', c('Gene', 'baseMean', 'log2FoldChange', 'pvalue', 'padj')] else NULL,
      top20 = head(res[order(res$pvalue), c('Gene', 'log2FoldChange', 'pvalue', 'padj')], 20),
      genes_tested = sum(keep))
  }, error = function(e) list(ok = FALSE, error = conditionMessage(e)))
  c(out, list(design = deparse(design), rule = sprintf('|log2FC| >= %g and padj < %g', lfc, padj),
              training_samples = metadata$Sample, DESeq2 = as.character(packageVersion('DESeq2'))))
}

diag_network_without_zp1 <- function(cache, main_network, settings, choose_power) {
  if (!'ZP1' %in% colnames(cache$expression))
    return(list(ok = FALSE, error = 'ZP1 not in training expression (filtered out)'))
  alt <- cache; alt$expression <- cache$expression[, colnames(cache$expression) != 'ZP1', drop = FALSE]
  net <- stage5_fit_network(alt, settings, choose_power, threads = 1L)
  m <- main_network$assignments; a <- net$assignments
  common <- intersect(m$Gene, a$Gene)
  zp1_module <- m$Module[m$Gene == 'ZP1']
  mates_main <- setdiff(m$Gene[m$Module %in% zp1_module], 'ZP1')
  mates_alt <- if (length(mates_main)) a$Module[match(mates_main, a$Gene)] else character()
  list(ok = TRUE, error = NULL,
    adjusted_rand_index = diag_adjusted_rand(m$Module[match(common, m$Gene)], a$Module[match(common, a$Gene)]),
    genes_compared = length(common),
    power_main = main_network$power, power_without_zp1 = net$power,
    modules_main = length(setdiff(unique(m$Module), 'ME0')), modules_without_zp1 = length(setdiff(unique(a$Module), 'ME0')),
    zp1_module_main = zp1_module, zp1_module_size_main = length(mates_main) + 1L,
    zp1_module_mates_kept_together = if (length(mates_alt)) max(table(mates_alt)) / length(mates_alt) else NA_real_,
    assignments_without_zp1 = a[, c('Gene', 'Module', 'ModuleColor')],
    warnings = net$warnings, WGCNA = net$WGCNA)
}

# Runs both diagnostics as cached, checkpointed jobs shared by identical
# training sets (keyed by the same data hash as the parent reference).
# with_network: the ZP1-free network rebuild costs one extra network (~5-7 min on
# Colab). Since 2026-11-07 it runs for OUTER groups only (they produce the panels;
# inner groups only choose the glmnet penalty). The DESeq2 rule runs for all groups.
diag_run_group <- function(id, refid, training, raw_counts, metadata, known, cache, network,
                           settings, choose_power, out, manifest_hash, with_network = TRUE) {
  meta <- metadata[match(training, known), , drop = FALSE]
  handler <- function(job, progress) {
    progress('training-only DESeq2 ZP1 rule')
    de <- diag_de_rule(raw_counts[, training, drop = FALSE], meta)
    nw <- if (!job$payload$with_network) list(ok = FALSE, error = 'Not computed for inner groups (by design)') else {
      progress('ZP1-free training network')
      tryCatch(diag_network_without_zp1(cache, network, settings, choose_power),
               error = function(e) list(ok = FALSE, error = conditionMessage(e)))
    }
    list(training_samples = training, de_rule = de, network_without_zp1 = nw,
         scope = 'Diagnostics only; not used by any fitted model')
  }
  r <- repair_run_jobs(list(list(id = paste0('diag_', if (with_network) 'net_' else '', refid), seed = 1L,
                                 payload = list(training = training, sex = meta$Sex, site = meta$Site,
                                                network_hash = network$input_hash, with_network = with_network))),
    handler, file.path(out, 'parent_diagnostics'), file.path(out, 'groups', id, 'diagnostic_status'),
    list(run = manifest_hash, phase_label = 'group diagnostics (not used by models)',
         code = lapply(list(diag_de_rule, diag_network_without_zp1, diag_adjusted_rand), function(f) deparse(body(f)))),
    workers = 1L, kind = 'preprocessing')
  v <- repair_read_checkpoint(r[[1]]$path)$value
  repair_atomic(v, file.path(out, 'groups', id, 'diagnostics.rds'))
  invisible(v)
}
