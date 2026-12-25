# Analysis and manuscript source map

The commands in `config/stages.json` are entry points. Included helper files are indexed in `provenance/source_manifest.json`. Source role and manuscript role are recorded separately.

| Manuscript component | Entry point/source | Required evidence or distinction |
| --- | --- | --- |
| Figures 1-2; Tables S1-S4 | T2 descriptive scripts and final Figure1/Figure2 sources | QC/PCA, site-adjusted sex contrast and ZP1 analysis are descriptive; externally supplied final input objects/tables required. |
| Figure 3; Table S5 | recover_discovery, prepare_discovery_plots and Figure3_final.R | Saved final48 discovery replay; not a fresh tuning/evaluation estimate. |
| Figure 4; Tables S6-S7 | T2_04 WGCNA ALLGENES, T2_05 / T3_04 ssGSEA; final Figure4 adapters | Shared full-cohort reference network and descriptive component associations. |
| Figure 5; Tables S8/S10; Supplement S1 | all_age_cv, final_all_age, adult_models, mature_models, integrated_sensitivity; Figure5_final.R | Final fitted panels, held-out scores and fold recurrence are different records. |
| Figure 6; Table S9 | juvenile_refits; final Figure6 and current selection/overlap adapters | Final fixed-candidate juvenile results are used for panels E-F; no original-only panel is substituted. |
| Figure 7; Table S11 | integrated_sensitivity with pooled53/captive_loo/split80; Figure7_final.R | Pooled holdouts, captive holdouts and repeated splits are separate evaluation schemes. |
| Supplement S2; Tables S6/S13 | direct_function_annotations and functional | Annotation membership is documented without FDR filtering; enrichment testing is separate. |
| Supplement S3; baseline parts of S8 | baselines and Supplementary_results.R | Distinct baseline feature/tuning definitions; bootstrap reuses fixed held-out predictions. |
| Supplement S4 | stability and Supplementary_results.R | All-age/either-direction versus mature/female-up rules; not an age-only contrast. |
| Supplement S5 | reporting and Supplementary_results.R | 589 distinct fits; numerical nonzero threshold and covariate slopes matter. |
| Supplement S6; Table S14 | developmental and figure_s6 | RNA48 export uses frozen coordinates; original 16-test BH correction is retained. |
| Supplement S7; Table S12 | mature_context then figure_s7 | 17/16 mature panels, 28 distinct genes; literature asterisk differs from expression dagger. |
| Supplement S8; Table S13 | functional map generation then mature_context | Cell-cycle/MAPK context; no pathway activation or significant enrichment inferred. |

## Historical helper scripts

The T2_06/T3_05 source files are included because `controlled_load()` extracts functions and parameters from them. Their original standalone main routines are not the approved final validation and must not be used as replacement entry points. Early audit/strict comparison functions can remain in dependency files; their presence does not make them the article procedure.

## Table packaging scope

Final Excel workbooks were assembled from approved results. This repository provides analysis/reporting code and the available WGCNA table assembler, not a claim that one command regenerates every manually formatted final Excel workbook. Source inputs for those tables remain external.
