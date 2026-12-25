# External input contract

Inputs and all generated results must remain outside this GitHub repository. The public source contains no animal-level records.

## Private workspace layout

The materializer recreates code relative to an external workspace. Supply the corresponding archived non-code inputs separately under these locations:

```text
PRIVATE_WORKSPACE/
  study_consolidated_2026-11-20/
    project/
      Ind_traits.csv
      CountsSTAR(allPipeline2)/
      SexBaseline_Paper1_DESeq2_T2/...external input objects...
      SexBaseline_Paper1_Trial3/...external input objects...
      SexBaseline_Science_Review_Fork/controlled_repair/remaining_repairs/pathway_repair/
        historical_snapshot.rds
        config.rds
    runs/...completed fits and prediction records for replay/reporting...
    cache/...saved training references where required...
    reporting_repair_2026-11-20/reports/...external reporting inputs...
  manuscript_figures_FROM_REPAIRED_RUNS_2026-11-24/data/...private plot inputs...
  Supplementary_Developmental_Context/03_Tables/...private frozen inputs...
```

An existing private archive can be copied to a new replay location. Do not use the approved original results directory as a new execution workspace. The materializer copies **code only**, neither downloads nor copies these inputs. Review storage requirements before copying an archive. Avoid writable symlinks to approved outputs. For sources in the consolidated `project/` tree, the materializer maps an original hardcoded project-root path to the replay workspace's `study_consolidated_2026-11-20/project/`; top-level reporting/figure packages map the workspace root directly. This is a path adaptation, not a change to model equations or settings.

## Metadata schema

`Ind_traits.csv` contains `Sample`, `Sex`, `Site`, `Maturity`, `TL`, `Weight` and any additional columns required by descriptive sources. `Sample` must uniquely identify an individual and correspond to count filenames and archived-object identifiers. Binary fitting labels are `Female` and `Male`; `Maturity` uses `Juvenile`, `Sub-adult` and `Adult`. TL is total length in centimetres and Weight is body weight in kilograms. Preserve original row order for exact replay, because fold seeds and cohort ordering can depend on it. Unknown-sex projection individuals must not enter supervised fitting. Study-specific expected cohort sizes remain assertions in the source.

This schema is documentation, not a metadata table. No example animal rows are provided.

## Count files

The final integrated loader reads `CountsSTAR(allPipeline2)/<Sample>countREV.out`, two tab-delimited columns without a header: gene identifier and integer nonnegative count. HTSeq summary rows beginning `__` are removed. Gene order must match across samples; duplicate identifiers, missing/negative/noninteger counts fail validation.

## Archived objects used by the existing loader

The integrated controllers load these external paths relative to `study_consolidated_2026-11-20/project/`:

- `SexBaseline_Paper1_DESeq2_T2/07_T2_06_nested_ML_sex_panel/09_objects/T2_06_nested_ML_sex_panel_complete_object.rds`
- `SexBaseline_Paper1_Trial3/05_glmnet_without_ZP1/10_objects/T3_05_nested_ML_sex_panel_without_ZP1_complete_object.rds`
- `SexBaseline_Paper1_DESeq2_T2/05_WGCNA_sex_axis_ALLGENES/08_objects/T2_04_WGCNA_ALLGENES_SINGLEBLOCK_complete_object.rds`
- `SexBaseline_Paper1_DESeq2_T2/06_ssGSEA_category_context/07_objects/T2_05_ssGSEA_category_context_complete_object.rds`
- `SexBaseline_Paper1_Trial3/02_sPLSDA_without_ZP1/03_objects/T3_02_sPLSDA_without_ZP1_complete_object.rds`

They supply original metadata/order, expression ordering, parameters, annotation sets and related context. Their use by the archived loader does not mean held-out predictions reuse the original fitted model: follow the final controllers' training boundaries. The objects contain study data and are deliberately absent from GitHub. Code availability alone cannot provide numerical reproduction without them.

Functional annotation requires the historical pathway candidate snapshot/configuration and the recorded KEGG snapshot. Original gene order, backgrounds, symbol mapping and annotation versions matter. Current internet annotations may not reproduce the frozen results.

## Private bindings

Copy `config/bindings.example.json` outside the repository and supply the identifier/path values used by the local archive. Placeholders refer to identities embedded in the original scripts; they are not new animal data. The authors' local binding file is deliberately held outside the public payload. It must never be committed. Path values must refer to local inputs or an external replay workspace. Materialization does not verify that arbitrary path bindings are appropriate for a particular dataset.

## Reporting and figures

Saved-result scripts additionally require the run objects, prediction tables, annotation tables and plot-input tables they read. Figure generation is not model training. The developmental S6 export reuses frozen coordinates and full-expression tests; the original sixteen-test multiple-testing family includes additional non-manuscript developmental contexts. Recomputing four RNA-only tests with a different correction family is not an equivalent replay.

The S7 evidence dictionary contains literature statements and URLs, not animal records. S8 native map assets are obtained separately under KEGG's applicable conditions. They are not bundled here.
