# Execution guide

## 1. Install and inspect

Use macOS or Linux; fork-based parallel controllers are not validated as Windows-native jobs. Read `DEPENDENCIES.md` first. A compatible setup can be installed with:

```bash
python3 -m pip install -r environment/requirements.txt
Rscript --vanilla tools/install_r_dependencies.R
Rscript --vanilla tools/check_environment.R all
```

The installer checks availability; it does not restore exact historical versions. For numerical replay use the version profile of the relevant run. Do not silently substitute the current glmnet/DESeq2 environment for a different recorded profile.

## 2. Supply local inputs

Choose an external replay workspace and supply the input layout in `INPUTS.md`. The archive and private binding file are not part of this repository. Do not run on the only approved copy of a study archive. Keep inputs and all outputs out of the checkout.

```bash
python3 tools/materialize.py --workspace /absolute/private/replay --bindings /absolute/private/bindings.json
python3 tools/run.py list
```

The following examples use `/absolute/private/replay`. Replace it with the chosen workspace. `tools/run.py` prints the command unless `--execute` appears before the stage name. Arguments after `--` are passed unchanged to the source script. The wrapper does not invent a new fitting protocol or regenerate missing private data automatically.

## 3. Models

### All-age outer evaluation

```bash
python3 tools/run.py --workspace /absolute/private/replay all_age_cv -- --out=/absolute/private/replay/new_results/full48_shard1 --tuning=native --shard=1/6
```

Execute six shards, with shard arguments `1/6` to `6/6` and distinct output directories. Each holds both configurations for its allocated animals. The paper uses the saved **native** tuning procedure. The optional strict-tuning mode in this historical source is a different procedure and is not a replacement for the approved native-v2 runs. Saved manifests and hashes record the actual source version.

### Final all-age models and projections

```bash
python3 tools/run.py --workspace /absolute/private/replay final_all_age -- --out=/absolute/private/replay/new_results/final48 --workers=2 --preflight
python3 tools/run.py --workspace /absolute/private/replay final_all_age -- --out=/absolute/private/replay/new_results/final48 --workers=2
```

Remove the preflight flag only for fitting. Final fit/projection output is not the held-out evaluation estimate.

### Adults and subadults–adults

```bash
python3 tools/run.py --workspace /absolute/private/replay adult_models -- --out=/absolute/private/replay/new_results/adult24 --workers=2
python3 tools/run.py --workspace /absolute/private/replay mature_models -- --out=/absolute/private/replay/new_results/mature37 --workers=2
```

Use the dedicated cohort controllers above for replay of those approved runs.

### Covariate and captive-inclusion sensitivity analyses

```bash
python3 tools/run.py --workspace /absolute/private/replay integrated_sensitivity -- --root=/absolute/private/replay/study_consolidated_2026-11-20/project --out=/absolute/private/replay/new_results/genes_size --cache=/absolute/private/replay/new_cache --pipeline=genes_size --workers=2 --preflight
```

The same controller accepts `genes_maturity`, `pooled53`, `captive_loo` and `split80`. Use a distinct output directory for each. Production repeated-split code uses 100 sex-stratified partitions. A full run may take substantial CPU time; preflight is not evidence that all fits completed. Start with explicit worker limits appropriate to available memory. Thread counts are limited to one per worker by the wrapper.

### Juvenile fixed-candidate refits

```bash
python3 tools/run.py --workspace /absolute/private/replay juvenile_refits -- --root=/absolute/private/replay/study_consolidated_2026-11-20/project --adult-genes=/absolute/private/replay/study_consolidated_2026-11-20/runs/adult24_local_v1/final_model_genes.csv --out=/absolute/private/replay/new_results/juvenile --preflight
```

This uses fixed adult-derived panels and a median-ratio/log2 transformation, not a new juvenile sPLS-DA/WGCNA discovery workflow. It includes the distinct juvenile ZP1-only comparator. Keep this distinction when interpreting final figures 6E–F.

### Baselines and ZP1-only comparator

```bash
python3 tools/run.py --workspace /absolute/private/replay baselines -- --runs=/absolute/private/replay/study_consolidated_2026-11-20/runs --out=/absolute/private/replay/new_results/baselines --workers=2 --reps=2000
```

The six auxiliary model definitions are A, B, B_noZP1, C, C_fixed and ZP1, as documented in `reviewer_engine.R`. ZP1-only is unpenalized logistic regression. The baseline tuning/feature definition differs from the integrated primary procedure; do not relabel all baseline fits as identical nested models.

### Auxiliary permutation stability

```bash
python3 tools/run.py --workspace /absolute/private/replay stability -- --cohort=all --direction=both --pairs=50 --perms=20 --keepx=10,25,50 --q=50 --cores=2 --out=/absolute/private/replay/new_results/stability
python3 tools/run.py --workspace /absolute/private/replay stability -- --cohort=mature --direction=female_up --norm=/absolute/private/replay/new_results/stability/normalization.rds --pairs=50 --perms=20 --keepx=10,25,50 --q=50 --cores=2 --out=/absolute/private/replay/new_results/stability_mature
```

These analyses use a shared label-free normalization reference and different direction rules. They do not form an age-only comparison or calibrate the main pipeline's cumulative selection recurrence.

## 4. Functional characterization

```bash
python3 tools/run.py --workspace /absolute/private/replay functional -- --study=/absolute/private/replay/study_consolidated_2026-11-20 --out=/absolute/private/replay/final_panel_functional_analysis_2026-12-10
```

This reads completed fits, checks final-panel provenance, characterizes all ten final panels and performs annotation/enrichment and ranked-background sensitivity analyses. It does not retrain predictive models. Use complete historical annotation inputs; KEGG requests require network access. Native map publication permission remains the authors' responsibility.

Then generate the final mature-panel literature figure/maps in order:

```bash
python3 tools/run.py --workspace /absolute/private/replay mature_context
python3 tools/run.py --workspace /absolute/private/replay figure_s7
```

`mature_context` generates the evidence table and S8 maps as well as an earlier dense S7; `figure_s7` replaces the manuscript-facing S7 with the accepted simplified asterisk figure. Do not use the superseded dense/citation-sheet variant.

## 5. Descriptive analyses, developmental context and figures

Descriptive T2/T3 sources are included and listed in `ANALYSIS_MAP.md`; their input objects are external. Full-cohort descriptive analyses are not held-out prediction validation. Some sources execute immediately when run; inspect their paths/parameters in the materialized private workspace first.

To redraw main figures and supplementary S1–S5 from supplied final plot inputs:

```bash
python3 tools/run.py --workspace /absolute/private/replay main_figures
```

The final plot package's `data/` directory must be supplied privately. The source includes recovery/adaptation scripts, but no animal-level plot tables. Output directories such as the figure package's `logs/` may need to exist; create them in the private workspace before running.

For the standalone accepted RNA48 S6:

```bash
python3 tools/run.py --workspace /absolute/private/replay figure_s6
```

This is an export of frozen PCA coordinates and full-expression tests. For the source developmental calculations, use the `developmental` entry point with `--out`, `--archive` and `--study` arguments described by its `--help`; `--rebuild` recomputes descriptive derived analyses from the curated archive. The original sixteen-test BH family must be retained for equivalent reported adjusted P values. No MCIA/CIA or prediction models are refitted by this entry point.

## 6. Numerical reporting

`reporting` exposes the final numerical-reporting controller. Use its `--help` before execution. Run it on a private replay copy because it generates revised reporting products. `Rscript --vanilla tools/verify_saved_results.R /absolute/private/workspace` checks supplied saved final panels and figure inputs without training.

Keep new fitting outputs in `new_results/`. Existing article figure scripts refer to the authoritative named run layout. To plot a new rerun, explicitly adapt the input mapping in a separate private workspace and record that provenance; do not silently overwrite the approved run archive or label a fresh run as the original.

## Completion

A process exiting successfully is not a complete study check. Inspect run status, expected fold counts, manifests and result validators. Source/package verification, original result verification and a complete fresh end-to-end rerun are three different checks. The release report records which were performed.
