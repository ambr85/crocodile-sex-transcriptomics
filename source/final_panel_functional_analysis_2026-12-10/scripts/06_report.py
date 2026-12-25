from pathlib import Path
import sys,json,hashlib,datetime,platform,importlib.metadata
import pandas as pd,numpy as np
out=Path(sys.argv[1]).resolve();tab=out/'tables';d=pd.read_csv(tab/'integrated_gene_expression_model_function.csv');prov=pd.read_csv(tab/'panel_provenance_manifest.csv');cov=pd.read_csv(tab/'mapping_annotation_coverage.csv');e=pd.read_csv(tab/'enrichment_summary.csv');go=pd.read_csv(tab/'final_panel_gene_GO_memberships_complete.csv');kg=pd.read_csv(tab/'final_panel_gene_KEGG_memberships_complete.csv');disp=pd.read_csv(tab/'display_GO_terms.csv');sens=pd.read_csv(tab/'ranked_background_sensitivity_summary.csv')
# Functional overlap tables retain full term memberships; broad root terms are not used as display evidence.
g=go[(go.Ontology=='BP') & go.GO_ID.notna()].drop_duplicates(['Panel','Gene','GO_ID']);shared=g.groupby(['GO_ID','Description']).agg(Panels=('Panel','nunique'),Distinct_genes=('Gene','nunique'),Genes=('Gene',lambda z:';'.join(sorted(set(z))))).reset_index();shared.sort_values(['Panels','Distinct_genes','GO_ID'],ascending=[False,False,True]).to_csv(tab/'GO_BP_shared_functions.csv',index=False)
k=kg[kg.Pathway.notna()].drop_duplicates(['Panel','Gene','Pathway']);ks=k.groupby(['Pathway','Description']).agg(Panels=('Panel','nunique'),Distinct_genes=('Gene','nunique'),Genes=('Gene',lambda z:';'.join(sorted(set(z))))).reset_index().sort_values(['Panels','Distinct_genes','Pathway'],ascending=[False,False,True]);ks.to_csv(tab/'KEGG_shared_memberships.csv',index=False)
comparison=[]
for p,z in d.groupby('Panel',sort=False):
 targets=disp[(disp.Panel==p)&~disp.Display_node.isin(['OTHER','MISSING'])].Description.tolist();cc=cov[cov.Panel==p].set_index('Database')
 comparison.append({'Panel':p,'Model':z.Model.iloc[0],'Configuration':z.Configuration.iloc[0],'Genes':len(z),'GO_BP_annotated':int(cc.loc['GO_BP','With_annotation']),'KEGG_annotated':int(cc.loc['KEGG','With_annotation']),'Display_BP_examples':'; '.join(targets),'KEGG_gene_names':';'.join(sorted(set(k.loc[k.Panel==p,'Gene'])))})
pd.DataFrame(comparison).to_csv(tab/'functional_interpretation_by_panel.csv',index=False)
# Convenient per-panel exports; full membership detail remains in shared long tables.
(tab/'final_panels').mkdir(exist_ok=True);(tab/'eligible_backgrounds').mkdir(exist_ok=True)
ma=pd.read_csv(tab/'gene_mapping_audit.csv',dtype={'ENTREZID':str})
for panel,z in d.groupby('Panel',sort=False):
 z.to_csv(tab/'final_panels'/(panel+'.csv'),index=False)
 b=pd.read_csv(tab/(panel+'_background.csv'));b=b.loc[b.Eligible,['Gene','In_final_ranked_pool']]
 b=b.merge(ma[['Gene','ENTREZID','Mapping_status','Ambiguous','Stable_crocodilian_accession']],on='Gene',how='left')
 b.to_csv(tab/'eligible_backgrounds'/(panel+'.csv'),index=False)
q=float(e.query("Panel=='adult24_local_v1_T3' and Database=='GO_MF'").Min_FDR.iloc[0]);sq=float(sens.query("Panel=='adult24_local_v1_T3' and Database=='GO_MF'").Min_FDR.iloc[0])
report='''# Final predictive panels: functional characterization

Completed 10 December 2026. This analysis characterizes the ten saved final models in the approved combined study. Predictive models, approved panels, manuscript and accepted figures were preserved.

## Verified inputs and panel identities

All expected panel sizes were confirmed against both saved fitted objects and coefficient CSVs at abs(coefficient) > 1e-12: 161 gene-model entries, 56 distinct symbols. Raw input objects were verified against the existing combined-study SHA-256 manifest. Full-cohort normalization references were matched by exact training sample IDs and by reproducing the fitted regression centers and scales.

| Model | All genes | ZP1 excluded |
|---|---:|---:|
| All-age, genes only | 22 | 16 |
| All-age, including maturity | 18 | 16 |
| All-age, including size | 18 | 16 |
| Adults only | 15 | 7 |
| Subadults and adults | 17 | 16 |

Maturity and size covariates were offered to the corresponding models, but no covariate coefficient survives in their final fits. Those two configurations have identical final gene panels and are not independent biological replications. The primary all-age All genes panel does not itself retain ZP1: All genes denotes permission during discovery, not mandatory final membership. Final genes-only All genes and ZP1 excluded panels share 12 genes, with 26 in their union. Juvenile feasibility panels are excluded from this analysis.

## Mapping and annotation

All 56 selected symbols map unambiguously to 56 human Entrez IDs. This establishes symbol-based proxy annotation only; it does not validate crocodilian orthology. The supplied count files use gene symbols as identifiers and do not provide a separate crocodilian stable-accession crosswalk. That unavailable information is explicitly recorded instead of inventing accessions.

Background symbols without an exact human SYMBOL match, and symbols with multiple possible Entrez IDs, are distinguished and excluded consistently from the primary foreground/background mapping. Entrez IDs are deduplicated. GO direct evidence and inherited ancestor memberships are exported separately. Annotation tables contain every selected gene, including explicit missing-annotation rows; they are not filtered by enrichment P values.

For the primary All genes panel, GO BP annotation is available for 17/22 genes and KEGG membership for 6/22. For ZP1 excluded, GO BP is available for 13/16 and KEGG for 5/16. The remaining 16/22 and 11/16 genes without KEGG membership are successfully mapped human-symbol proxies, not failed gene mappings. All panel/ontology coverage values and background mapping losses are in the coverage and audit tables.

## Enrichment design and findings

Primary backgrounds are cohort-specific expressed genes from the exact final normalization reference, restricted to variable, non-LOC genes passing the original core-pathway and strong-Site exclusions; ZP1 is also removed for the ZP1 excluded configuration. These sets precede supervised sPLS-DA/network-module nomination and ranking. The original sex-associated ranked candidate pools are supplied as sensitivity backgrounds, not silently substituted as genome-wide eligibility.

GO BP, MF, CC and KEGG are tested separately for each panel. Backgrounds are intersected with database annotation to form the effective universe. Terms with 10-500 genes in that effective universe are tested. All eligible terms, including zero-hit terms with P=1, are retained; BH adjustment is within each panel and ontology/database. This explicit complete family differs from hit-only reporting in the previous clusterProfiler analyses. No FDR threshold was relaxed.

No final panel has GO BP, GO CC or KEGG enrichment at FDR < 0.05. One supplementary GO MF term passes that threshold in the seven-gene adult ZP1 excluded panel: GO:0016874, ligase activity, contributed by ATP6V0C, PARS2 and UBA5. Its primary-background BH FDR is Q_PRIMARY; the corresponding ranked-pool sensitivity FDR is Q_SENSITIVITY. The finding is exploratory post-selection characterization, corrected within this one MF family, not globally across every model/ontology and not independent confirmation of a sex mechanism. Ancestor ontology annotations can group genes with different specific biochemical roles; the complete evidence tables should accompany interpretation.

The fourteen prior contexts were ten outer-fold gene unions from the maturity, size, pooled53, captive-holdout and split analyses; two Adult24 outer-fold unions; and two Adult24 final panels using ranked-pool backgrounds. All lacked BP/KEGG significance. Only the two Adult24 final foregrounds corresponded to any of the ten final panels here, and their previous background/testing families differ. The other final foregrounds and MF/CC families cannot be assumed tested from those results. Exact contexts are enumerated in prior_14_context_audit.csv.

## Functions and pathways represented

These panels span RNA/tRNA biology, signaling and protein regulation, DNA/cell-cycle functions, developmental and structural annotations. The primary All genes panel includes PARS2 in aminoacyl-tRNA biosynthesis, INSR in several signaling maps, ADM2 in ligand-receptor/hormone context, GRIP2 in IgSF CAM signaling, AUTS2 in Polycomb context, and FANCA in Fanconi/DNA-repair context. ZP1 excluded retains several of these genes and adds PER3 circadian membership while lacking the AUTS2/FANCA final entries. These are memberships, not pathway activation or evidence that an entire pathway predicts sex.

PARS2-associated aminoacyl-tRNA biosynthesis membership occurs in all ten panels; repeated memberships for a single shared gene do not establish a coordinated pathway signal. Complete shared-function and gene-by-pathway tables distinguish such redundancy. Main-figure GO terms are selected by annotation coverage/specificity and a documented redundancy rule, without consulting P values.

No KEGG pathway contains more than one selected gene in either primary all-age panel. Therefore main panels B-C use matched membership-pattern matrices, retaining the complete individual pathway tables. For example, 23 maps share the identical INSR membership pattern; displaying all as separate evidence would exaggerate coverage.

Three supplementary maps satisfy the prespecified multi-gene rule: adult All genes lysosome biogenesis (ATP6V0C, LAMTOR3); subadult-adult All genes cell cycle (ANAPC1, ESCO2); subadult-adult ZP1 excluded MAPK signaling (EFNA4, INSR, LAMTOR3). Native KEGG image relationships are preserved. Editable overlays identify selected gene boxes, and box-level audit tables disclose multiple human genes and the selected genes used for mean expression colouring. No informative non-global map with multiple genes was available for adult ZP1 excluded under this rule.

## Expression, coefficients and recurrence

Expression contrasts consistently mean Male versus Female. The approved Site-adjusted all-age DESeq2 table was reused. New exploratory adult and subadult-adult DESeq2 contrasts use ~ Site + Sex, after confirming full-rank designs with 17 and 29 residual degrees of freedom, respectively. Site-by-sex counts are provided; the global adjusted sex term is estimable despite some sites having one sex. All 161 entries have matched-cohort effect estimates. Sex-effect P values/FDR remain exploratory after gene selection, and expression estimates are distinct from coefficient effects.

Final coefficient signs agree with expression point-estimate directions for all 161 entries. Among fits where a gene is selected, available outer-fold signs agree with its final sign. Selection frequency varies substantially: the primary All genes panel median is 40.6% and ZP1 excluded 51.0%. TEDC1 in the subadult-adult All genes final panel was selected in 0/37 corresponding outer fits, so no outer-sign consistency can be assigned to it. Final-fit membership is therefore not a guarantee of stable selection. Low recurrence remains visible in the figures.

Coefficients are conditional log-odds contributions to P(Male) per training-standardized guarded-rlog SD. Centers and scales are exported for each gene. Coefficients do not measure marginal expression, pathway activation, or causal sex effects; comparisons across cohorts also involve different training SDs. No final projections are presented as out-of-fold performance.

## Overall interpretation and remaining limits

The results mainly support a heterogeneous set of predictive markers with some recurring functional themes, rather than a single, statistically established sex pathway. The adult MF result is a specific exploratory finding worth reporting accurately, not a general mechanistic conclusion. Sparse KEGG assignments and incomplete GO annotation limit interpretation; lack of annotation is distinct from lack of biological function.

All requested calculations and figures are completed. No predictive models were retrained. Validated crocodilian orthology remains unavailable from these inputs. Original KEGG diagram publication requires the authors to review/obtain the applicable copyright permission using the official form; no permission request was sent. The saved KEGG memberships were retrieved in the original snapshot, while native map images/KGML were retrieved on 10 December 2026; the dates are recorded separately and expected displayed genes were checked against current gene boxes.

Sources for map conventions and permission: https://www.kegg.jp/kegg/xml/docs/ ; https://www.kegg.jp/kegg/legal.html ; https://www.kegg.jp/feedback/copyright.html . This package does not replace external biological validation or certify the entire manuscript.
'''.replace('Q_PRIMARY',f'{q:.6f}').replace('Q_SENSITIVITY',f'{sq:.6f}')
(out/'FINDINGS.md').write_text(report)
rows='\n'.join(f"| {r['Model']} | {r['Configuration']} | {r['Genes']} | {r['GO_BP_annotated']} | {r['KEGG_annotated']} | {r['Display_BP_examples']} |" for r in comparison)
(out/'FUNCTIONS_BY_PANEL.md').write_text('# Descriptive functions represented by each final panel\n\nExamples are selected for display using the recorded coverage/redundancy rule, not significance. Complete annotations are in the gene-to-function tables.\n\n| Model | Configuration | Genes | GO BP annotated | KEGG assigned | Display examples |\n|---|---|---:|---:|---:|---|\n'+rows+'\n')
boss='''We completed a provenance-checked functional analysis of the ten approved final multigene panels. The saved objects confirm the expected 161 gene-model entries and 56 distinct genes. The prediction models and final panels were not retrained or changed. All selected symbols have unambiguous human Entrez matches, but these remain exploratory symbol-based annotation proxies rather than validated crocodilian orthologues.

The primary all-age panels have limited KEGG coverage: 6 of 22 genes in All genes and 5 of 16 in ZP1 excluded, with only one selected gene per represented pathway. We therefore used a gene-to-function network and matched membership matrices for the main figure rather than implying coordinated pathway coverage. The supplementary figures provide three maps with multiple genes in the maturity-stratified panels, alongside coefficients and outer-fold selection frequencies.

No panel shows significant GO Biological Process, Cellular Component or KEGG enrichment at FDR < 0.05. One new supplementary Molecular Function finding is present in the adult ZP1 excluded panel: ligase activity, involving ATP6V0C, PARS2 and UBA5 (BH FDR Q_PRIMARY; ranked-background sensitivity Q_SENSITIVITY). This is exploratory post-selection evidence within that ontology family, not independent proof of a sex mechanism.

Expression effects, fitted coefficients and selection recurrence are reported separately. Their directions agree in this dataset, but recurrence varies, and one final maturity-stratified marker has no outer-fold recurrence. The overall interpretation is a heterogeneous set of predictive markers with some shared functional context. Publication figures, full annotation/enrichment tables, scripts, provenance and limitations are included in the analysis package. KEGG publication permission and any validated crocodilian orthology work remain author/future-analysis items, rather than unfinished calculations.
'''.replace('Q_PRIMARY',f'{q:.4f}').replace('Q_SENSITIVITY',f'{sq:.4f}')
(out/'RESPONSE_DRAFT_FOR_BOSS.txt').write_text(boss)
captions='''# Figure captions

## Main figure. Functions represented by final predictive panels

(A) Gene-to-Biological Process annotation network for the 22-gene all-age All genes final panel. All genes are retained, including genes without KEGG or BP annotation. Circles indicate KEGG assignment; squares indicate no KEGG assignment. BP display terms are selected without P values by greedy gene coverage, background specificity and Jaccard redundancy reduction; remaining genes connect to explicit annotation-summary or missing-annotation nodes. Links denote proxy annotation, not activation. (B-C) Matched KEGG membership matrices for All genes and ZP1 excluded. No primary pathway contains multiple selected genes, so pathway maps are not forced. Rows with identical selected-gene patterns across both panels are collapsed for display; the full pathway list is retained. The printed gene supplies the membership; repeated INSR maps are not independent gene evidence. Grey cells indicate no panel membership. (D) Conditional final coefficients and corresponding outer-fit selection frequencies for genes in either primary panel. Missing dots mean absence from that final panel. Coefficients describe log odds of P(Male) per training-standardized guarded-rlog SD; frequencies use 48 outer fits. The common expression colour scale is Site-adjusted Male-versus-Female log2 fold change, -4 to +4, across main and supplementary figures. Magnitudes below 0.1 are labelled near zero in the underlying table; unavailable estimates are never replaced with zero. Functional proxy annotation does not establish enrichment or sex-specific function.

## Supplementary final-panel profiles (10 pages)

One page per final panel, ordered as all-age genes only, including maturity, including size, adults only, and subadults and adults, with All genes followed by ZP1 excluded. Each page aligns annotation context, final standardized coefficients and selection recurrence. Gene colour and symbol meanings match the main figure. Outer-fit denominators are 48, 24 or 37 according to the cohort; genes are counted at abs(coefficient)>1e-12. New cohort-matched Site-adjusted sex contrasts are exploratory. Numeric module labels or pathway memberships must not be interpreted as independent validation.

## Supplementary annotation coverage

Counts and proportions of final-panel genes with annotation, mapped genes lacking annotation, and unmapped/ambiguous identifiers for GO BP, MF, CC and KEGG. All 56 selected symbols map unambiguously in the human-symbol proxy framework, so missing annotation is not a failed symbol match. GO tables include inherited ancestor terms as well as separately documented direct evidence.

## Supplementary enrichment summary

Minimum within-family BH-adjusted P values for each final panel and ontology/database. An asterisk marks FDR < 0.05. Primary backgrounds comprise expressed variable genes passing original hard exclusions before supervised nomination. Effective annotation backgrounds and all tested terms, including zero-hit terms, are exported. BH correction is within each panel/ontology/database; the figure is exploratory post-selection characterization and not a joint family across all models. The sole marked result is adult ZP1 excluded GO MF ligase activity.

## Supplementary gene-model alignment

Conditional coefficients and outer-fit recurrence across all 56 distinct final-panel genes and ten models. Grey indicates absence from that final panel, not an estimated zero coefficient. Coefficients are standardized within their own training cohorts; their magnitudes should not be read as directly comparable causal effects across cohorts. Recurrence is conditional on repeated training selections and is not independent replication.

## Supplementary KEGG maps (three figures)

Native human KEGG diagrams are shown for adult All genes lysosome biogenesis (hsa04142), subadult-adult All genes cell cycle (hsa04110), and subadult-adult ZP1 excluded MAPK signaling (hsa04010). Pathways were selected before retrieval by at least two final-panel genes, excluding global metabolic overviews, ranking coverage then pathway identifier, with at most one map per informative panel. Selected boxes are highlighted by cohort-matched Site-adjusted Male-versus-Female expression log2 fold change. Original diagram relationships remain unchanged. A box may contain multiple human gene identifiers; only matched selected panel genes determine its mean colour, and the complete box audit is supplied. Measured near-zero effects approach the neutral colour; unavailable effects would use a grey hatch. Companion plots show conditional coefficients and outer-fit frequencies. Source images/KGML: KEGG, retrieved 10 December 2026; copyright Kanehisa Laboratories. Images are native raster backgrounds; highlights, text and companion plots are editable vector elements. Publication permission should be obtained using the official KEGG process. No map indicates whole-pathway activation/inhibition or a validated crocodilian orthology relationship.
'''
(out/'captions/FIGURE_CAPTIONS.md').write_text(captions)
readme='''# Final fitted-panel functional analysis - 10 December 2026

Start with FINDINGS.md, FUNCTIONS_BY_PANEL.md and RESPONSE_DRAFT_FOR_BOSS.txt. This is a new analysis package; approved manuscript, previous figures, fitted models and panels were preserved.

## Deliverables

- `figures/Figure_main_final_panel_functional_context.pdf` / `.svg` / 600-dpi `.png`: compact primary figure.
- `figures/Supplementary_final_panel_profiles.pdf`: ten complete final-panel profiles.
- `figures/Supplementary_annotation_coverage.*`, `Supplementary_enrichment_summary.*`, `Supplementary_gene_model_alignment.*`: companion summaries.
- `figures/Supplementary_KEGG_*`: three original-map overlays with coefficient/recurrence companions.
- `figures/Supplementary_all_figures.pdf`: combined supplementary package, if generated by the optional PDF bundling command.
- `captions/FIGURE_CAPTIONS.md`: complete English captions.
- `tables/`: exact panels, provenance, per-panel eligibility, complete foreground/background mapping and annotation, all enrichment terms, expression/model integration, shared functions, display choices and validation.
- `maps/`: original KEGG PNG/KGML, retrieval hashes and selection rationale.
- `scripts/`: reproducible stages; `logs/` and `cache/`: run record and checkpointed descriptive fits.
- `VALIDATION.json`, `MANIFEST_SHA256.json`: checks and immutable deliverable inventory.

## Important distinctions

The primary all-age final lists are 22 and 16 genes, not outer-fold unions. The ten panels total 161 entries and 56 distinct symbols. Cohort-specific broad eligibility and ranked-pool sensitivity backgrounds are both exported. All selected genes have human symbol-proxy matches; validated crocodilian orthology and separate crocodilian stable accessions are unavailable in the supplied inputs. No BP/CC/KEGG enrichments pass FDR < 0.05; one adult ZP1 excluded MF term does. Primary KEGG maps are intentionally replaced by membership matrices because each pathway has only one panel gene.

All new ORA families include every term with 10-500 effective-background genes, including zero-hit terms. This differs from the earlier hit-only output family and is recorded rather than silently reusing incompatible tests. Analyses are exploratory after supervised panel selection. Expression colours, coefficients, recurrence and memberships have separate meanings.

## Reproduction

Run from the project root:

```bash
python3 final_panel_functional_analysis_2026-12-10/scripts/run_analysis.py \\
  --study study_consolidated_2026-11-20 \\
  --out final_panel_functional_analysis_2026-12-10
```

Required R packages: DESeq2, AnnotationDbi, org.Hs.eg.db, GO.db; exact versions and session records are saved. Python requires pandas, numpy, matplotlib and Pillow. Optional merged-PDF creation uses pypdf. Mapping uses existing database versions and the frozen KEGG membership snapshot. Internet access is needed only for uncached official map PNG/KGML. Each stage prints progress and writes logs/status; completed stages are reused only when script/input signatures and output hashes agree. Cached cohort contrasts are descriptive expression estimates, not predictive retraining. To force a fresh descriptive analysis, use a new output directory or remove the relevant stage/cache deliberately; original fitted models are always read only.

Original KEGG diagram publication permission remains an author action; no external permission request was sent. See FINDINGS.md for verified/reused/new items and remaining limits.
'''
(out/'README.md').write_text(readme)
versions={'python':sys.version,'platform':platform.platform(),'packages':{k:importlib.metadata.version(k) for k in ['pandas','numpy','matplotlib','Pillow']}}
(out/'logs/python_dependencies.json').write_text(json.dumps(versions,indent=2))
summary={'verified_final_panels':10,'gene_model_entries':161,'distinct_genes':56,'analyses_new':['GO BP/MF/CC and KEGG for all ten final panels using broader eligible backgrounds','ranked-background sensitivity analyses','adult and mature Site-adjusted expression estimates','annotations and complete gene-function tables','main and supplementary figures; three KEGG maps'],'reused':['Approved all-age expression contrast','Exact saved fitted panels/coefficient/scaling objects','Outer-fit memberships','Frozen human GO annotations and KEGG memberships','Native final preprocessing references and original pathway exclusion rule'],'pending_calculations':[],'limits':['Human symbol proxies are not validated crocodilian orthologues','Separate crocodilian stable accessions not supplied','KEGG publication permission must be handled by authors','Post-selection exploratory characterization, not independent mechanism validation'],'significant_primary_families':[{'Panel':'adult24_local_v1_T3','Ontology':'GO Molecular Function','Term':'GO:0016874 ligase activity','FDR':q,'Sensitivity_FDR':sq}],'predictive_retraining':False}
(out/'ANALYSIS_STATUS.json').write_text(json.dumps(summary,indent=2));print('Findings, captions, boss response and README completed')
