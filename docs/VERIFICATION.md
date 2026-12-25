# Release verification

This report distinguishes checks performed while preparing the code release from historical validation records and from a fresh end-to-end rerun.

## Checks performed for this release

| Check | Result | Scope |
| --- | --- | --- |
| Curated source inventory | 93 source/reference files | Final model controllers/helpers, descriptive sources, baselines, stability, reporting, functional analysis and figure code; one literature-reference text required by S7 |
| Reversible privacy substitutions | 93/93 source texts | Restoring the private identifier/path bindings reconstructs each original decoded source text exactly; no numerical algorithm was rewritten |
| Execution-manifest correspondence | 317 matches, zero mismatches across 15 run manifests | Selected model sources compared with the recorded source MD5 values; the six native-v2 all-age shards are included |
| Saved final-panel agreement | Passed | Ten fitted objects agree with their coefficient CSVs at the final reporting threshold; 161 gene-model entries, 56 distinct genes and ZP1 excluded in T3 |
| R parsing | 73 source files passed | Syntax only; does not imply required data/packages are present |
| Python parsing | Passed for source and release utilities | Syntax only |
| Synthetic model/controller selftests | Passed | Final all-age, adult-only, mature, juvenile fixed-candidate and six-model baseline procedures; consolidated eight-pipeline plan |
| Materializer tests | Passed | External workspace/bindings required; missing bindings fail before writes; changed existing code is not overwritten; repeat materialization is idempotent |
| Launcher default | Passed | Prints the selected fitting command without executing it unless `--execute` is specified |
| Local dependency availability | Passed | All 22 packages checked by the environment utility are installed in the current R 4.4.2 environment; this differs from the recorded predictive-training environments |
| Public payload scan | Passed | No supplied study animal identifiers in text or filenames; no metadata/count/result spreadsheets, matrices, fitted objects, notebooks or figures bundled |

The source hash comparison is scoped to files actually indexed in the selected manifests. It does not assert that every plotting or literature script was recorded in a predictive-model manifest. `source_manifest.json` records the checksum and role of every curated source; `run_source_checks.json` records the model-run comparisons.

## Existing verification records inspected

- The final functional package reports validation of all ten panels, 80 enrichment tables and 91 authoritative source files.
- The supplementary figure audit reports 29,150 checks against saved results, with additional baseline and stability verification.
- These are inspected historical records. Their full numerical audits were not repeated to package the repository.

## Limits

- Full biological-data predictive training was not rerun. Synthetic test fits do not provide a new performance estimate.
- A complete clean-environment installation and all-stage execution with private study data have not been performed.
- Data and historical input R objects are external; a clone cannot reproduce the numerical paper results without them.
- Existing figure scripts require externally supplied final plotting inputs. Their presence is documented, not concealed by shipping animal data.
- Multiple recorded R/package environments are retained in the documentation. No exact environment lockfile was fabricated.
- Host paths are adapted when code is materialized. This is a portability change; original decoded source recovery was checked separately.
- The original developmental correction family and the distinct native/baseline/juvenile procedures remain documented. Optional strict tuning is not represented as the approved native-v2 result.

## Repeat the release checks

```bash
python3 -B tools/verify_repository.py
python3 -B -m unittest discover -s tests -v
Rscript --vanilla -e 'f <- list.files("source",pattern="[.]R$",recursive=TRUE,full.names=TRUE); invisible(lapply(f,parse)); cat(length(f),"R sources parsed\n")'
Rscript --vanilla tools/verify_saved_results.R /absolute/private/workspace
```

The last command needs external saved fits and does not train models. The author additionally used an external private identifier denylist for the payload scan; that denylist is not included in GitHub.
