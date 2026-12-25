from pathlib import Path
import csv,json,hashlib,datetime
import sys
study=Path(sys.argv[1]).resolve();out=study/'reporting_repair_2026-11-20';audit=out/'audit';reports=out/'reports/panels'
def read(p):
 with p.open() as f:return list(csv.DictReader(f))
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
 return h.hexdigest()
checks=json.loads((audit/'validation_summary.json').read_text());assert checks['PASS']
new=read(reports/'adult24_enrichment_summary.csv');old=read(study/'reports/panels/panel_summary.csv')
fields=list(new[0])+['Provenance']
combined=[]
for r in old:combined.append({**r,'Scope':'cross_validation_gene_union','Provenance':'Original Linux ORA retained; unchanged unions/backgrounds; recurrence counts updated'})
for r in new:combined.append({**r,'Provenance':'Recomputed Adult24 report from recovered matching backgrounds'})
with (reports/'panel_summary.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fields);w.writeheader();w.writerows(combined)
metadata={'created_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'scope':'Reporting-only repair based on saved checkpoints; original model fits and tuning unchanged','inputs':'Original study manifest supplies source digests; direct original CSV checks are in audit/original_csv_sha256.json','numerical_policy':json.loads((out/'NUMERICAL_POLICY.json').read_text()),'validation':checks,'enrichment_contexts':new}
(out/'RESULTS_SUMMARY.json').write_text(json.dumps(metadata,indent=2))
text='''# Completed functional enrichment and numerical reporting repair

This folder is the revised reporting layer for the seven new Linux analyses. Original runs and reports remain unchanged in the parent study folder. No normalization, WGCNA construction, sPLS-DA selection, penalty tuning or cross-validation fitting was repeated.

## Functional enrichment

Adult24 was missing the eligibility export required by the reporter. The eligible-gene lists were recovered from the existing outer-fit checkpoints. Final-network assignments were recovered from existing network checkpoints and matched to the exact 24-animal final training cohort. No networks were rebuilt.

| Adult24 context | Selected genes | Eligible background | GO terms tested | GO FDR < 0.05 | KEGG terms tested | KEGG FDR < 0.05 |
|---|---:|---:|---:|---:|---:|---:|
'''
for r in new:
 text+=f"| {r['Context']} | {r['Genes']} | {r['Background']} | {r['GO_tested']} | {r['GO_FDR_005']} | {r['KEGG_tested']} | {r['KEGG_FDR_005']} |\n"
text+='''
Cross-validation gene unions and final fitted panels use their own matching eligibility backgrounds. All selected genes mapped to human proxy annotations; approximately 0.85–0.90% of eligible background symbols did not map, and those lists are exported. Effective GO/KEGG annotated backgrounds are recorded separately. No Adult24 context has a GO or KEGG result passing BH FDR < 0.05. This does not establish that the genes lack biological roles; these tests do not support a statistically enriched pathway claim.

The other ten GO/KEGG report contexts were retained because their gene unions and eligibility backgrounds are unchanged. Their recurrence counts were refreshed. Org.Hs.eg.db, GO.db and AnnotationDbi versions match the original environment; clusterProfiler differs (current 4.15.0, original 4.14.0). An unchanged GO control reproduced all 669 terms with maximum p-value/FDR difference below 5e-16. Both environments are recorded. The original saved KEGG snapshot was reused; no network download occurred.

Module-overrepresentation tables are supplied as descriptive context against the saved final-cohort network. These are not independent biological validation: the gene-selection procedure itself uses network information. Numeric module labels belong to that particular network and cannot be equated across cohorts. Unassigned genes are flagged. BH correction is within each context, not a joint correction across every study context. Human-proxy annotation is not direct crocodile functional validation.

## The 21 gene-membership entries

All 21 coefficients are between about 5.6e-17 and 1.7e-16. Each is the only reported selected gene in its fit. Their maximum bounded contribution to a probability is 1.49e-16 on the saved training/validation matrices. The smallest retained coefficient is 1.94e-5: the numerical residues and substantive coefficients are separated by roughly eleven orders of magnitude.

The existing Adult24 reporting convention abs(coefficient) > 1e-12 was applied consistently. Cutoffs 1e-14 and 1e-10 remove exactly the same entries. These entries are a real reporting error (one-gene counts and inflated recurrence), not evidence of meaningful model effects.

| Analysis | Tiny membership rows removed |
|---|---:|
| Adult24 | 0 |
| Genes + maturity | 1 |
| Genes + size | 1 |
| Pooled53 | 11 |
| Captive holdouts | 1 |
| Juvenile fixed candidates | 2 |
| 100 train/test splits | 5 |

Every overall candidate-gene union is unchanged, because each affected gene also has a substantive coefficient in another fit. Recurrence counts decrease: examples include pooled T3 DENND3 40 → 35 fits and MORN1 38 → 34; split T3 INSR 38 → 37. No gene disappears from the overall candidate lists. Final fitted panels have no tiny-coefficient entries and remain unchanged.

Fits with no substantive gene or covariate slopes are reported as intercept-only and their probabilities are set to the exact training-group male fraction. Original probabilities must already agree within 1e-12. All intercept-only fits are handled consistently, including those already reported as zero-gene fits, so equivalent null predictions cannot differ merely in their last binary digit. Substantive fitted predictions are retained from the original export. Revised out-of-fold prediction CSV uses 17 significant digits; this cannot recover precision already lost in an earlier export.

## Prediction and uncertainty changes

No sex calls, accuracy or balanced accuracy changed. All revised metrics were checked against the exported probabilities using an independent rank-sum AUC calculation across 2,589 prediction rows and 589 distinct fitted cases.

T3 split_051 is corrected from AUC 0.583333333333333 to 0.5. Its earlier value arose from an INSR coefficient of 1.04e-16 producing one probability of 0.50000000000000011; all probabilities exported as 0.5. The mean T3 AUC over 100 splits changes from 0.520833333333333 to 0.520000000000000; median AUC stays 0.5. All other reported AUCs are unchanged within numerical tolerance. Juvenile bootstrap intervals were regenerated with the original 2,000-draw seed/procedure and are unchanged; those intervals still omit full overlapping-training uncertainty.

Zero-gene counts are corrected. Pooled T3 has 17/53 zero-gene held-out fits, rather than 6/53; genes+maturity and genes+size T3 each have 5/48, rather than 4/48; captive T3 has 1/5, rather than 0/5. For repeated splits, the legacy `Zero_gene_models` column counts held-out prediction rows, so a single null fit contributes eleven rows. Use the new `Zero_feature_fits` column for a distinct-fit count.

## Files to use

- `runs/`: revised membership, recurrence, prediction and validation tables. Adult24 now includes recovered eligibility and final-network exports. Final model tables and predictions are preserved for context.
- `reports/panels/`: Adult24 GO/KEGG reports, mapped backgrounds, unmapped symbols, final-network module context, and unchanged other ORA contexts with corrected recurrence counts. `panel_summary.csv` covers all fourteen enrichment contexts.
- `audit/`: all 21 contribution bounds, numerical cutoff sensitivity, exact membership/frequency/metric changes, original hashes and independent validation.
- `NUMERICAL_POLICY.json`: explicit reporting rules.
- `RESULTS_SUMMARY.json`: machine-readable outcome.
- `REPAIR_MANIFEST.json`: SHA-256 inventory of this reporting layer.

To reproduce from the study folder using the installed R dependencies:

```bash
python3 reporting_repair_2026-11-20/scripts/run_reporting_repair.py --study .
```

The runner prints progress and writes per-stage logs/status. Functional contexts retain checkpointed results tied to input sets, annotation versions, KEGG snapshot and script signature. Existing original results are read only. Use this revised reporting layer for the numerical and Adult24 functional results; this work does not by itself complete the broader manuscript/methodology audit.
'''
(out/'README.md').write_text(text)
root=study/'README.md';note='''\n## Revised reporting available\n\nFunctional enrichment and numerical membership/AUC reporting repairs are complete. Use `reporting_repair_2026-11-20/README.md` and the tables beneath that folder for revised reports. Original `runs/` and `reports/` are preserved. The earlier limitation investigation is superseded on these two points by the completed repair report.\n'''
existing=root.read_text()
if '## Revised reporting available' not in existing:root.write_text(existing+note)
status=out/'status.json';status.write_text(json.dumps({'phase':'complete','updated_utc':metadata['created_utc'],'source_calculations_repeated':False,'validation_passed':True},indent=2))
# Payload manifest excludes itself; raw source files are left intact.
rows=[]
for p in sorted(out.rglob('*')):
 if p.is_file() and p.name not in {'REPAIR_MANIFEST.json','.DS_Store','status.json'} and 'logs' not in p.relative_to(out).parts and not p.name.startswith(('._','Icon')):
  rows.append({'path':str(p.relative_to(out)),'bytes':p.stat().st_size,'sha256':sha(p)})
(out/'REPAIR_MANIFEST.json').write_text(json.dumps({'schema':1,'created_utc':metadata['created_utc'],'scope':'Immutable report payload; manifest itself, status and logs excluded','files':rows},indent=2))
# Add reporting layer to the parent inventory; exclude volatile runner status/logs.
m=study/'STUDY_MANIFEST.json';data=json.loads(m.read_text());indexed={r['path']:r for r in data['files']}
for p in [root]+[p for p in out.rglob('*') if p.is_file() and p.name!='status.json' and 'logs' not in p.relative_to(out).parts and not p.name.startswith(('._','Icon')) and p.name!='.DS_Store']:
 rel=str(p.relative_to(study));indexed[rel]={'path':rel,'bytes':p.stat().st_size,'sha256':sha(p),'source':'generated reporting-only repair from saved study artifacts','source_set':'reporting_repair_2026-11-20'}
data['files']=list(indexed.values());data['updated_utc']=metadata['created_utc'];m.write_text(json.dumps(data,indent=2));(study/'STUDY_MANIFEST.sha256').write_text(sha(m)+'  STUDY_MANIFEST.json\n')
summarypath=study/'CONSOLIDATION_REPORT.json'
summary=json.loads(summarypath.read_text());summary.update(files=len(indexed),logical_bytes=sum(r['bytes'] for r in indexed.values()),reporting_repair='reporting_repair_2026-11-20/README.md',reporting_repair_validation_passed=True)
summarypath.write_text(json.dumps(summary,indent=2))
print('Completed reporting layer:',out)
print('Repair payload files:',len(rows),'Original source CSVs unchanged:',checks['original_csv_files_unchanged'])
