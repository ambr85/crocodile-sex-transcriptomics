from pathlib import Path
import sys,json
import pandas as pd
out=Path(sys.argv[1]).resolve();tab=out/'03_Tables';textdir=out/'04_Manuscript_Text';r=pd.read_csv(tab/'DEVELOPMENTAL_CONTEXT_RESULTS.tsv',sep='\t');disp=pd.read_csv(tab/'DEVELOPMENTAL_DISPERSION.tsv',sep='\t');reg=pd.read_csv(tab/'DEVELOPMENTAL_COHORT_CORRESPONDENCE.tsv',sep='\t')
def row(response,test):return r[(r.Response==response)&(r.Test==test)].iloc[0]
def stat(response,test):
 z=row(response,test);return f"partial R² = {z.R2_partial:.4f}, pseudo-F = {z.Pseudo_F:.3f}, P = {z.P:.4f}, n = {z.N}, residual df = {z.Residual_df}"
methods='''# Proposed Supplementary Methods - for researcher review only

## Frozen developmental-context ordinations and cohort correspondence

Developmental context was explored using existing unsupervised ordinations from a separate multiblock project. The global three-block multiple co-inertia analysis (MCIA) comprised 35 matched wild animals with scute RNA-seq, plasma metabolome and plasma persistent-organic-pollutant data; 34 were also members of the 48-animal known-sex ZP1 development cohort, and the additional animal was ANIMAL_031_TOKEN, whose sex was undetermined. The frozen global subset contained 11 recorded juveniles, seven subadults and 17 adults. These stages are total-length-based recorded classes and do not directly establish reproductive or sexual maturity. The overlapping cohort was not treated as independent validation.

The source archive distinguishes the 35-animal global MCIA from the originally approved, stage-faceted within-Site MCIA figure, which included only 34 animals with recorded sex (10 juveniles, seven subadults and 17 adults). We recovered the original figure unchanged and separately prepared a stage-faceted representation of the frozen 35-animal global fit. The archived MCIA configuration used Method A draw 1 of the pre-existing six-variable log10 wet-weight concentration representation and lambda1 weighting (inverse leading block PCA inertia). Feature centering and sample-SD scaling were inherited from the original cohort-specific preprocessing. No chemistry models, MCIA fits or feature-selection procedures were changed. Chemical-specific analyses and interpretations were outside scope.

Molecular-only co-inertia analysis (CIA) used the previously fitted RNA-MET objects for the same 35 animals. POP data were not used to construct these axes. Global and within-Site CIA objects were recovered; the latter residualized the same standardized molecular inputs against Site indicators before fitting. Both representations retained identical sample membership. ANIMAL_031_TOKEN was the sole animal from Site NB, so its within-Site molecular residuals were approximately zero by construction; this is a consequence of adjustment, not a developmental or molecular phenotype.

RNA-only views comprised the frozen PCA of the 35-animal blind-VST input (14,516 genes) and a newly calculated, descriptive PCA of the eligible 48 wild known-sex animals using the established ZP1 QC-rlog matrix and all nonconstant QC genes. No sex-predictive gene panel or developmental-stage supervision was used. A matched-35 PCA using the same frozen QC-rlog transformation was included as a sensitivity comparison. Each PCA was fitted once to its stated cohort; axes from different fits or transformations were not treated as numerically equivalent.

## Visualization

Individual block projections, original sample coordinates and within-group block centroids were preserved. Developmental facets of a fitted model share equal-aspect axes and a common coordinate window; no jitter, stage-specific fitting, independent facet scaling or artificial separation was applied. The recovered approved figure retains its original sex-within-stage centroid convention. New 35-animal facets use stage-by-block means consistent with the source global-stage plotting convention. For multiblock views, thin stars link individuals to their group-block mean and black segments link block centroids. The developmental palette follows the existing orange, blue and purple families; RNA, MET and POP blocks use circles, squares and triangles.

Ellipses are 68% descriptive data-dispersion ellipses from the sample covariance, not confidence regions for group means. Ellipses require at least four observations and rank-two covariance; n = 4-6 is flagged with dashed outlines. Original omissions, including the three female subadults in the approved 34-animal figure, were retained. All three levels of integration were presented without selecting the display showing the strongest separation.

## Exploratory full-dimensional molecular associations

Associations were tested using full molecular responses rather than only the displayed axes. Responses were the frozen standardized RNA-VST matrix, a full RNA-MET response with equal total block trace, and the ZP1 QC-rlog representations in the matched subset and 48-animal cohort. The joint response used each standardized block divided by its Frobenius norm and then by sqrt(2), retaining all dimensions; it contained no POP variables. No formal chemical-block or first-two-axis MCIA test was used to infer a transcriptomic developmental mechanism.

Euclidean-distance PERMANOVA used vegan::adonis2 with marginal tests. The prespecified models were Stage alone, Site + Stage, Site + Sex + Stage, and Site + Sex + log10(total length). Stage and length were not included together. Sex-adjusted subset tests excluded ANIMAL_031_TOKEN and used 34 matched known-sex animals; unadjusted versus Site-adjusted tests within each response used identical individuals. Full-rank design matrices, residual degrees of freedom and within-Site stage support were checked before testing.

There were 4,999 permutations per test with seed 20261210. Site-adjusted tests restricted permutations within Site; unadjusted tests used unrestricted permutations. Partial R² was defined explicitly as marginal target-term SS/(target-term SS + residual SS); total-SS R² was also retained separately. Approximate permutation Monte Carlo SEs and all sample sizes are provided. Raw P values and BH-adjusted values across all 16 prespecified association tests were retained. Full-distance multivariate dispersion was evaluated with stage spatial medians and small-sample bias adjustment, using unrestricted and Site-restricted permutations as diagnostics. These exploratory tests do not identify developmental causation or effects on prediction error.

Implementation details: https://cran.r-project.org/web/packages/vegan/refman/vegan.html . Exact versions, permutations, source hashes and model provenance are archived with this supplement. No established sex-prediction model or manuscript value was recalculated or modified.
'''
(textdir/'PROPOSED_SUPPLEMENTARY_METHODS.md').write_text(methods)
results=f'''# Proposed Results and Discussion - for researcher review only

## Proposed supplementary Results

The matched global multiblock subset comprised 35 wild crocodiles, including 11 recorded juveniles, seven subadults and 17 adults. It overlapped the primary ZP1 transcriptomic cohort in 34 known-sex animals; ANIMAL_031_TOKEN was the additional animal of undetermined sex. The originally approved stage-faceted MCIA figure instead used the 34 recorded-sex animals and a within-Site fit. We retained that source figure and distinguished it from the new 35-animal global-stage display.

The global ordinations showed shifts in stage-group locations accompanied by substantial overlap of individual projections and descriptive ellipses. A developmental pattern was also visible in the RNA-MET CIA, whose axes did not use POP data. Inclusion of the chemical block was therefore not required to display some developmental organization. RNA-only views were less sharply organized by stage, and the recorded groups overlapped substantially. Coordinates and directions across independently fitted PCA, CIA and MCIA spaces were not equated.

For the full standardized RNA response in the 35-animal subset, the unadjusted Stage association was {stat('RNA_VST_35','Stage_unadjusted')}. After accounting for Site it was {stat('RNA_VST_35','Stage_after_Site')}. For the full equal-trace RNA-MET response, unadjusted Stage was {stat('RNA_MET_equalTrace_35','Stage_unadjusted')}; its BH-adjusted value across the 16 prespecified tests was {row('RNA_MET_equalTrace_35','Stage_unadjusted').BH_all_prespecified_association_tests:.3f}. After accounting for Site the association was not supported ({stat('RNA_MET_equalTrace_35','Stage_after_Site')}). With additional Sex adjustment in the 34 known-sex animals, Stage remained unsupported in both RNA and RNA-MET responses.

In the 48-animal ZP1 QC-rlog response, the unadjusted Stage result was {stat('RNA_rlog_48','Stage_unadjusted')} (BH-adjusted P = {row('RNA_rlog_48','Stage_unadjusted').BH_all_prespecified_association_tests:.4f}); after Site and Sex adjustment it was {stat('RNA_rlog_48','Stage_after_Site_Sex')}. The matched-35 QC-rlog sensitivity gave the same broad conclusion. The RNA-MET log-length association after Site/Sex adjustment had unadjusted permutation P = {row('RNA_MET_equalTrace_35','Length_after_Site_Sex').P:.4f}, but did not pass the prespecified multiple-test correction (BH-adjusted P = {row('RNA_MET_equalTrace_35','Length_after_Site_Sex').BH_all_prespecified_association_tests:.3f}). Full-response dispersion diagnostics did not provide evidence of stage differences in dispersion (all P >= {disp.P.min():.3f}); this does not prove equal dispersions.

## Proposed supplementary Discussion

These complementary views provide a descriptive account of heterogeneity among the sampled animals. They do not establish a developmental transcriptomic mechanism for sex-prediction performance. The molecular-only CIA displays some stage-related organization, whereas RNA-only associations are weaker and neither the RNA nor RNA-MET categorical association is supported after accounting for Site. Differences in body-size classes, Site composition and available multi-omics samples therefore limit a simple interpretation of the first two ordination axes. Limited sample size also precludes interpreting nonsignificant adjusted tests as proof of no developmental effect.

This context is compatible with, but does not explain causally, the established cohort-dependent prediction results. The corrected manuscript reports all-age integrated AUCs of 0.691/0.516, subadult-adult internal AUCs of 0.829/0.662, and adult-only AUCs of 0.736/0.535 for All genes/ZP1 excluded. Fixed final adult models transferred to juveniles with AUCs of 0.467/0.300; corresponding subadult-adult transfers yielded 0.533/0.367. These projections are distinct from juvenile-only refits of fixed adult-derived candidates, whose AUCs were 0.133/0.000. The separate juvenile ZP1-only comparator had AUC 0.667. None of these values was modified or newly modeled here.

The ordinations do not validate ZP1 as a sex marker, show that length-based juveniles are sexually immature, or identify a contaminant explanation for transfer limitations. The 35-animal cohort is an overlapping subset rather than independent validation. Captive transfer remains limited: all wild-trained final models call all five captives female, missing the sole male. The developmental-context supplement does not change that result or the established manuscript conclusions.

## Placement and review recommendation

If retained, a compact comparison of RNA-only, molecular-only CIA and original MCIA can show what each level of integration adds without privileging the strongest-looking separation. For a ZP1-focused supplement, RNA/PCA and molecular-only CIA have the closest scope fit; the original three-block panel can remain a clearly attributed contextual comparator. This recommendation is based on manuscript scope and overlap, not on selecting significant or visually stronger results. Do not insert the original approved figure unchanged into both future manuscripts without explicit coauthor/journal review of figure overlap and attribution. The original AOP manuscript can retain its principal multiblock display; the ZP1 supplement should emphasize its own cohort registry, molecular-only comparison and bounded biological interpretation. Researcher review is required before any manuscript insertion.
'''
(textdir/'PROPOSED_RESULTS_AND_DISCUSSION.md').write_text(results)
captions='''# Proposed supplementary figure captions - researcher-review alternatives

## Figure Sx: recovered approved stage-faceted MCIA

Frozen within-Site RNA-MET-POP MCIA stratified by recorded developmental stage, reproduced byte-for-byte from the approved classical source. This original uses 34 animals with recorded sex, not the 35-animal global fit: juveniles n=10 (4 female, 6 male), subadults n=7 (3 female, 4 male), adults n=17 (8 female, 9 male). Circles, squares and triangles identify RNA, metabolome and POP projections; source sex-specific colour families, individual-to-sex-stage-block mean stars, original block centroids/consensus links and common limits are preserved. Ellipses are 68% descriptive data ellipses; dashed contours flag n=4-6, and female-subadult ellipses are omitted at n=3. Source: classical_stage_20261203T063633Z, generated by 13_classical_stage_mcia_figures.R. The original exploratory-status label is retained. Panels are stage subsets of the same frozen fit, not separate fits.

## Figure Sx35: complementary global 35-animal stage facets

New faceting of the original frozen global MCIA coordinates, not a replacement claimed to be the previously approved artifact. Juveniles n=11, subadults n=7 and adults n=17 share the same Method A draw 1 lambda1 global fit and the original global display limits. ANIMAL_031_TOKEN is included and remains of undetermined sex. RNA, MET and POP use circles, squares and triangles, respectively; stage colours follow the source global-stage convention. Individual projections connect to their stage-block mean, and black segments link block means. Ellipses represent 68% data dispersion and do not indicate confidence in centroid differences. Unlike the recovered Sx, these new facets group by stage alone. Source coordinate convention: superimposed_cia_20261203T094852Z and 20_plot_mcia_superimposed_cia.R. Stage is length-based, not confirmed reproductive maturity. No chemical-specific interpretation is made.

## Figure Sy: molecular-only developmental context

Recorded-stage facets of the frozen RNA-MET CIA, n=35 (11 juveniles, 7 subadults, 17 adults). POP data were not used to construct these axes. Block symbols, stars, stage colours, descriptive 68% ellipses and group-block centroid links follow the comparable global plotting convention. Every facet uses the same frozen molecular fit and limits, with equal coordinate aspect and no jitter. A separate sensitivity figure provides global versus within-Site CIAs for the identical 35 IDs. ANIMAL_031_TOKEN is the only animal from Site NB and has approximately zero within-Site residual molecular values by construction. CIA axes are distinct from PCA/MCIA axes and do not constitute sex-prediction validation.

## Figure Sz: RNA-only developmental context

(A) Frozen RNA PCA for the 35 matched animals, based on 14,516 blind-VST genes followed by sample-SD feature scaling; no POP, metabolome, predictive gene panel or stage-supervised selection is used. Stages are juvenile n=11, subadult n=7 and adult n=17. (B) Newly calculated descriptive PCA for the 48 wild known-sex ZP1 animals using the established QC-rlog matrix and all nonconstant QC genes; stages are juvenile n=11, subadult n=13 and adult n=24. RNA PCA axes were recovered in A and recalculated for the stated membership in B. Transformations and fits differ, so coordinates are not numerically interchangeable. The separate harmonized QC-rlog sensitivity uses the same transformation for the matched-35 and known-sex-48 PCAs but still has independent PCA axes. Colours denote recorded length classes; ellipses are 68% descriptive dispersion contours, not centroid confidence regions.

## Combined alternative: complementary levels of integration

The same 35 matched animals are displayed in (A) frozen RNA PCA, (B) frozen RNA-MET CIA, and (C) frozen RNA-MET-POP MCIA. Stage counts are 11 juveniles, seven subadults and 17 adults. Each panel retains its own native fitted coordinate system and equal axis aspect; numerical coordinates cannot be compared across panels. Source stage colours and block symbols are consistent, all views are shown regardless of the apparent separation, and no jitter or supervised stage fitting is applied. The multiblock cohort overlaps the ZP1 development cohort and is not independent validation. Some developmental organization is visible without POPs, but full-dimensional categorical associations are not supported after Site adjustment. These displays supply exploratory context without identifying a causal developmental or contaminant mechanism.

## Sensitivity figures

The molecular global/within-Site comparison uses the same 35 IDs and a common display window across its facets; the models are separate frozen fits with native axes, not a shared numerical basis. The MCIA global/within-Site comparison uses the same 34 recorded-sex IDs and the original shared display limits; it is a new stage-coloured comparison, distinct from the recovered sex-coloured original. The harmonized RNA comparison holds the ZP1 QC-rlog transformation and feature universe fixed while recalculating unsupervised PCA for 35 and 48 animals. Stage-specific axes are never refitted. No display proves an effect on prediction error or confirms physiological maturity.

## Attribution and overlap

The original MCIA/CIA models were generated within the separate AOP_3.0_POPs_Integration workflow and recovered from its curated 10_Final_Usable/00_MCIA_CIA package. Proposed adaptations should identify this provenance and any overlapping future publication. The ZP1 manuscript receives only supplementary developmental context; chemical exposure groups, POP functional analyses, hormones, MOGSA, MB-sPLS and AOP construction are excluded. These alternatives are for researcher review, not automatic insertion.
'''
(textdir/'PROPOSED_FIGURE_CAPTIONS.md').write_text(captions)
summary=f'''# Supplementary developmental-context interpretation

## Decision for researcher review

The frozen ordinations can provide bounded context for cohort heterogeneity, but they do not establish that developmental stage causes poor juvenile transfer or independently validate ZP1. The key distinction is between a descriptive stage pattern in integrated views and an association independent of Site. No predictive models, approved panels or manuscript conclusions were changed. No original AOP workflow was run or edited.

## Provenance discrepancy resolved

The original approved stage-faceted figure is the within-Site, recorded-sex MCIA with n=34, not the global n=35 fit. Its stages are 10 juveniles, 7 subadults and 17 adults. It is preserved byte-for-byte as Figure_Sx_Approved_WithinSite_MCIA34. The global source has 35 animals (11/7/17), including ANIMAL_031_TOKEN. Its original superimposed display is also recovered. A new stage-faceted global35 rendering is supplied separately as Sx35 and clearly distinguished from the approved original. Both named source directories and plotting scripts were traced through the curated manifest; no similar filename was silently substituted.

## Cohort correspondence

The registry covers 54 transcriptomic animals. The 35-animal MCIA overlaps the primary 48 wild known-sex ZP1 cohort in 34 animals; ANIMAL_031_TOKEN is the additional animal. Fourteen primary wild RNA animals are absent from the multiblock subset. Five captive animals remain separate from wild model development. The multi-omics subset is not independent validation. Source stage, Site and length agree exactly for matched IDs. Stage is recorded from body-length classification, not a direct sexual-maturity diagnosis. Availability flags come from the frozen identity registry, not from guessing missing data.

## What the complementary views show

Global integrated views have shifted stage means with substantial overlap. The molecular-only RNA-MET CIA also shows organization, so the chemical block is not required to obtain a developmental-looking display. The frozen RNA-only representation is weaker and all RNA views contain substantial overlap. Three-block MCIA does not establish that the pattern is transcriptomic in origin. Numerical positions and axis signs from independent ordinations are not comparable.

In the prespecified full-dimensional tests, unadjusted RNA-MET Stage association is supported (partial R²={row('RNA_MET_equalTrace_35','Stage_unadjusted').R2_partial:.4f}, P={row('RNA_MET_equalTrace_35','Stage_unadjusted').P:.4f}, BH over 16 tests={row('RNA_MET_equalTrace_35','Stage_unadjusted').BH_all_prespecified_association_tests:.3f}). Its Site-adjusted Stage test is not supported (partial R²={row('RNA_MET_equalTrace_35','Stage_after_Site').R2_partial:.4f}, P={row('RNA_MET_equalTrace_35','Stage_after_Site').P:.4f}). Matched RNA-VST Stage after Site gives partial R²={row('RNA_VST_35','Stage_after_Site').R2_partial:.4f}, P={row('RNA_VST_35','Stage_after_Site').P:.4f}; known-sex RNA48 after Site/Sex gives partial R²={row('RNA_rlog_48','Stage_after_Site_Sex').R2_partial:.4f}, P={row('RNA_rlog_48','Stage_after_Site_Sex').P:.4f}. These results constrain a strong Site-independent developmental interpretation; they do not prove absence of an effect in small cohorts. The secondary continuous length result does not pass multiplicity correction. Dispersion diagnostics yield no positive evidence of stage-dependent dispersion (minimum P={disp.P.min():.3f}).

Five of the seven Sites in the matched subset have multiple stage classes. NH contains only adults and NB only ANIMAL_031_TOKEN. The latter's molecular residuals are approximately zero after Site adjustment, which must not be interpreted biologically. Sex-adjusted tests exclude ANIMAL_031_TOKEN and use the matched known-sex 34. Global-versus-Site contrasts at 35 and figure comparisons at 34 use explicitly identical sample IDs; stage and length are never jointly added as redundant covariates.

## Relationship to the established ZP1 results

The corrected December 7 manuscript remains authoritative: all-age integrated AUC 0.691/0.516, mature internal AUC 0.829/0.662 and adult internal AUC 0.736/0.535. Adult-to-juvenile fixed-model transfer AUC is 0.467/0.300; mature-to-juvenile transfer is 0.533/0.367. Juvenile fixed-candidate refits are a separate assessment (AUC 0.133/0.000); the juvenile-only ZP1 comparator has AUC 0.667. All-age ZP1-only juvenile subgroup ranking (AUC 0.767, BA 0.500) is a different procedure. The values and their source paragraphs/tables are exported without refitting predictions. The scute ZP1 expression finding and captive male failure remain unchanged. No ordination is evidence of marker validity, a cause of predictive errors, or a contaminant explanation.

## Figure choice and publication overlap

All three candidate layouts and the combined alternative are retained rather than selecting the strongest apparent separation. A RNA-first/RNA-MET comparison is closest to ZP1 manuscript scope. If the three-block MCIA is retained, label it as context and cite the frozen separate-project provenance. The principal original MCIA figure can remain with the future POP/AOP manuscript. Review potential figure duplication with coauthors/journal requirements before placing the exact original in both future papers. This is a scope/attribution recommendation, not selection on statistical or visual strength.

## Verified, new and pending

Verified/recovered: actual approved figure and original coordinate/ellipse architecture; global35 and within-Site34 MCIA; global35 and within-Site35 molecular-only CIA; native RNA35 PCA; sample identity and current manuscript values. Newly calculated: unsupervised QC-rlog PCA35/48, developmental overlays/centroids, full-dimensional molecular association/dispersion diagnostics and proposed text. No sex-prediction modeling, DDE High/Low, POP-specific associations, MOGSA, MB-sPLS, hormone integration or AOP construction was performed.

All requested supplementary calculations and figures are prepared. The source archive labels its MCIA representations provisional and retains upstream limitations; the supplement does not remove that status or revalidate upstream chemistry/metabolome processing. The working AOP repository was not located on this machine; the curated archive supplies verified frozen objects and original hashes. We verify that this archive and its copied inputs remain unchanged, without claiming a new audit of an unmounted repository. Researcher review of scientific wording, figure selection, attribution and any publication overlap remains pending. Stop here before manuscript insertion.
'''
(out/'INTERPRETATION_REPORT.md').write_text(summary)
figures=[('Figure_Sx_Approved_WithinSite_MCIA34','Recovered approved original; within-Site, 34 known-sex animals'),('Figure_Sx35_Global_MCIA_Developmental_Context','New global35 faceting; same source coordinates, distinct from approved original'),('Figure_Sy_Molecular_CIA_Developmental_Context','Frozen molecular-only CIA35; POPs excluded from axes'),('Figure_Sz_RNA_Developmental_Context','Frozen RNA PCA35 and new QC-rlog PCA48'),('Figure_Combined_RNA_CIA_MCIA_Developmental_Context','Complementary levels of integration for the same 35 animals'),('Sensitivity_CIA_Global_vs_WithinSite35','Global and adjusted molecular CIA; same 35 IDs'),('Sensitivity_RNA_QC_Rlog35_vs48','Harmonized RNA transformation, independent membership-specific PCA fits'),('Sensitivity_MCIA_Global_vs_WithinSite34','Matched-34 global and adjusted MCIA sensitivity')]
index='# Developmental-context figures for researcher review\n\nAll generated candidates have PDF, editable SVG and 600-dpi PNG. Source-recovered originals retain their original approved architecture. Ellipses describe dispersion.\n\n'
for name,desc in figures:index+=f"## {desc}\n\n[PDF](02_Figures/{name}.pdf) | [SVG](02_Figures/{name}.svg) | [PNG](02_Figures/{name}.png)\n\n"
(out/'FIGURE_INDEX.md').write_text(index)
readme='''# Supplementary developmental context

Prepared for researcher review. Original ZP1 manuscript, predictive models and separate AOP source outputs are read-only. No automatic manuscript insertion is authorized.

Start with [interpretation](INTERPRETATION_REPORT.md), [figures](FIGURE_INDEX.md), [cohort correspondence](03_Tables/DEVELOPMENTAL_COHORT_CORRESPONDENCE.tsv) and [proposed text](04_Manuscript_Text/PROPOSED_RESULTS_AND_DISCUSSION.md).

## Important source distinction

The approved stage-faceted original is a within-Site MCIA of 34 recorded-sex animals; the global model is 35 and includes ANIMAL_031_TOKEN. Both were correctly recovered. The 35-animal faceted plot is newly rendered from the frozen global coordinates and is not represented as the original approved artifact. Frozen molecular CIAs use the same 35 animals and no POPs. Native RNA35 PCA is recovered; QC-rlog PCA35/48 is newly calculated without supervised gene selection. Independent model axes cannot be equated.

## Organization

- `01_Scripts/`: reproducible scripts, unchanged source references, copied frozen models, full molecular responses, saved permutations, logs and session records.
- `02_Figures/`: three review layouts, combined alternative, sensitivities and source-recovered figures in PDF/SVG/600-dpi PNG.
- `03_Tables/`: cohort/availability registry; source/model provenance; exact coordinates, centroids, limits and ellipse decisions; all association, dispersion, estimability and sensitivity results; unchanged manuscript values and independent verification.
- `04_Manuscript_Text/`: proposed Supplementary Methods, Results/Discussion and complete captions.
- `FILE_MANIFEST.tsv`: SHA-256 output inventory; `VERIFICATION.md`: checks and boundaries.

## Reproduction

Run `python3 01_Scripts/run_supplement.py --help` for source and plot-only modes. The default verified replay uses existing frozen tables/responses; `--rebuild` extracts a read-only curated archive into a temporary mirror and rebuilds this supplementary package. It never invokes the original AOP workflow or predictive training. R requires ade4, vegan and permute; Python requires pandas, numpy, matplotlib and Pillow. Exact R sessions are included. Optional review-PDF bundling uses pypdf. Source-reference scripts beginning `Source_` are unchanged provenance copies and must not be launched against an original project because their original output paths are hard-coded.

Stage tests are exploratory. Sixteen association tests use 4,999 permutations, with BH over that stated family; eight dispersion tests are diagnostics. Partial R² is explicitly target SS/(target SS + residual SS), distinct from the total-SS R² exported by adonis2. Site-adjusted permutations are within Site. Stage and length are never indiscriminately combined. Chemical-specific interpretation and independent-validation claims are excluded.

The archived source remains provisional; no upstream chemical/metabolome processing audit was added. Current manuscript values are anchored to the verified corrected December 7 document. No field of the original manuscript or existing predictive results was changed. Researcher review is the stopping point.
'''
(out/'README.md').write_text(readme)
print('Proposed methods, results/discussion, captions, interpretation and figure index completed')
