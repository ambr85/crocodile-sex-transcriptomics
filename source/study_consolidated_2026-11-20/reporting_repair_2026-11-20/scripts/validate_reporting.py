"""Validate exported reports independently and check originals remain unchanged."""
from pathlib import Path
from collections import defaultdict,Counter
import csv,json,hashlib,sys,math
study=Path(sys.argv[1]).resolve();out=study/'reporting_repair_2026-11-20';audit=out/'audit'
def read(p):
 with p.open() as f:return list(csv.DictReader(f))
def rank_auc(rows):
 # Independent rank-sum implementation; tied scores receive average ranks.
 ordered=sorted(rows,key=lambda r:float(r['P_Male']));rank_sum=0.;i=0;nm=sum(r['Truth']=='Male' for r in rows);nf=len(rows)-nm
 while i<len(ordered):
  j=i+1
  while j<len(ordered) and float(ordered[j]['P_Male'])==float(ordered[i]['P_Male']):j+=1
  rank=(i+1+j)/2
  rank_sum+=rank*sum(r['Truth']=='Male' for r in ordered[i:j]);i=j
 return (rank_sum-nm*(nm+1)/2)/(nm*nf)
original=json.loads((audit/'original_csv_sha256.json').read_text())
for rel,h in original.items():assert hashlib.sha256((study/rel).read_bytes()).hexdigest()==h,rel
unions=json.loads((audit/'selected_gene_union_changes.json').read_text());assert all(not r['Removed'] and not r['Added'] for r in unions)
changed_calls=0;fits=0;rows_checked=0;retained=[]
pre={(r['Run'],r['Case']):float(r['P_Intercept']) for r in read(audit/'case_training_prevalence.csv')}
for d in sorted((out/'runs').iterdir()):
 juvenile=d.name=='juvenile_simple_local_v1';label='Model' if juvenile else 'Trial';member=read(d/'gene_membership.csv');cov=read(d/'covariate_membership.csv') if (d/'covariate_membership.csv').exists() else []
 assert all(abs(float(r['Coefficient']))>1e-12 for r in member+cov)
 retained.extend(abs(float(r['Coefficient'])) for r in member+cov)
 def key(r):return r[label],r.get('Case',r.get('Sample'))
 assert len({(key(r),r['Gene']) for r in member})==len(member)
 counts=Counter(key(r) for r in member);fc=Counter(key(r) for r in member+cov)
 pred=read(d/'out_of_fold_predictions.csv');old=read(study/'runs'/d.name/'out_of_fold_predictions.csv');assert len(pred)==len(old)
 assert [(r[label],r.get('Case'),r['Sample']) for r in pred]==[(r[label],r.get('Case'),r['Sample']) for r in old]
 for r,b in zip(pred,old):
  k=(r[label],r.get('Case',r['Sample']));assert int(r['Genes'])==counts[k] and int(r['Features'])==fc[k]
  p=float(r['P_Male']);assert math.isfinite(p) and 0<=p<=1;assert r['Predicted']==('Male' if p>=.5 else 'Female')
  if fc[k]==0:assert p==pre[(d.name,k[1])]
  changed_calls+=r['Predicted']!=b['Predicted']
 groups=defaultdict(list)
 for r in pred:groups[(r[label],r.get('Case') if d.name=='split80_local_v1' else None)].append(r)
 for m in read(d/'validation_metrics.csv'):
  rs=groups[(m[label],m.get('Case') if d.name=='split80_local_v1' else None)]
  assert abs(rank_auc(rs)-float(m['AUC']))<1e-12
  assert abs(sum(r['Truth']==r['Predicted'] for r in rs)/len(rs)-float(m['Accuracy']))<1e-12
 rows_checked+=len(pred);fits+=len({(r[label],r.get('Case',r['Sample'])) for r in pred})
assert changed_calls==0
bounds=read(audit/'tiny_coefficient_effect_bounds.csv');assert len(bounds)==21
assert max(float(r['Probability_effect_upper_bound']) for r in bounds)<1e-14
sensitivity=read(audit/'threshold_sensitivity.csv')
for run in {r['Run'] for r in sensitivity}:assert len({r['Removed_membership_rows'] for r in sensitivity if r['Run']==run})==1
summary=read(out/'reports/panels/adult24_enrichment_summary.csv');assert len(summary)==4
for s in summary:
 d=out/'reports/panels'/s['Context'];assert not list(d.glob('*NOT_RUN*'))
 mapped=read(d/'human_proxy_annotations.csv');bg=read(d/'mapped_eligibility_background.csv');assert {r['ENTREZID'] for r in mapped}<={r['ENTREZID'] for r in bg}
 for filename,field in [('GO_BP.csv','GO_FDR_005'),('KEGG.csv','KEGG_FDR_005')]:
  data=read(d/filename);assert sum(float(r['p.adjust'])<.05 for r in data)==int(s[field])
control=read(out/'reports/panels/annotation_environment_control.csv')[0];assert control['Pass']=='TRUE'
result={'original_csv_files_unchanged':len(original),'revised_prediction_rows_checked':rows_checked,'distinct_fits_checked':fits,'changed_sex_calls':changed_calls,'candidate_union_contexts_unchanged':len(unions),'tiny_memberships_removed':len(bounds),'largest_probability_effect_bound':max(float(r['Probability_effect_upper_bound']) for r in bounds),'smallest_retained_coefficient':min(retained),'threshold_sensitivity':'identical removals at 1e-14, 1e-12 and 1e-10','AUC_validation':'independent rank-sum recomputation agrees with all revised exported metrics','adult24_enrichment_contexts_completed':len(summary),'GO_KEGG_contexts_with_FDR_below_005':sum(int(s['GO_FDR_005'])>0 or int(s['KEGG_FDR_005'])>0 for s in summary),'annotation_environment_control_max_difference':float(control['Max_absolute_P_or_FDR_difference']),'PASS':True}
(audit/'validation_summary.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
