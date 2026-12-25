"""Reporting-only numerical repair; consumes saved CSVs/checkpoint-derived audit.
No discovery, tuning, model refits or replacement of original outputs.
"""
from pathlib import Path
from collections import Counter,defaultdict
import csv,json,math,shutil,hashlib,sys
study=Path(sys.argv[1]).resolve();out=study/'reporting_repair_2026-11-20';audit=out/'audit';dest=out/'runs'
TOL=1e-12

def read(p):
 with p.open(newline='') as f:
  reader=csv.DictReader(f);return reader.fieldnames,list(reader)
def write(p,fields,rows):
 p.parent.mkdir(parents=True,exist_ok=True)
 with p.open('w',newline='') as f:
  writer=csv.DictWriter(f,fieldnames=fields);writer.writeheader();writer.writerows(rows)
def key(row):return row.get('Trial',row.get('Model')),row.get('Case',row.get('Sample'))
def auc(rows):
 pos=[float(r['P_Male']) for r in rows if r['Truth']=='Male'];neg=[float(r['P_Male']) for r in rows if r['Truth']=='Female']
 assert pos and neg
 return sum((p>n)+0.5*(p==n) for p in pos for n in neg)/(len(pos)*len(neg))
def metrics(rows,juvenile=False):
 truth=[r['Truth'] for r in rows];calls=[r['Predicted'] for r in rows]
 result={'Animals':len(rows),'Correct':sum(a==b for a,b in zip(truth,calls)),'Accuracy':sum(a==b for a,b in zip(truth,calls))/len(rows),'BalancedAccuracy':sum(sum(y==s and c==s for y,c in zip(truth,calls))/truth.count(s) for s in ['Female','Male'])/2,'AUC':auc(rows),'Zero_gene_models':sum(int(r['Genes'])==0 for r in rows),'Zero_feature_fits':len({key(r) for r in rows if int(r['Features'])==0})}
 if juvenile:result['Nonconverged']=sum(r['Converged'].upper()!='TRUE' for r in rows)
 return result
_,pre=read(audit/'case_training_prevalence.csv');prev={(r['Run'],r['Case']):float(r['P_Intercept']) for r in pre}
removed=[];frequency_changes=[];union_changes=[];metric_changes=[];prediction_changes=[];counts=[];sensitivity=[];inputhash={}
for src in sorted((study/'runs').glob('*_local_v1')):
 if not (src/'gene_membership.csv').exists():continue
 run=src.name;juvenile=run=='juvenile_simple_local_v1';dst=dest/run;dst.mkdir(parents=True,exist_ok=True)
 gf,genes=read(src/'gene_membership.csv');cv=src/'covariate_membership.csv';cf,cov=read(cv) if cv.exists() else (None,[])
 allfeatures=genes+cov
 for threshold in [1e-14,1e-12,1e-10]:sensitivity.append({'Run':run,'Threshold':threshold,'Removed_membership_rows':sum(abs(float(r['Coefficient']))<=threshold for r in allfeatures)})
 clean=[r for r in genes if abs(float(r['Coefficient']))>TOL];clean_cov=[r for r in cov if abs(float(r['Coefficient']))>TOL]
 for r in genes:
  if abs(float(r['Coefficient']))<=TOL:removed.append({'Run':run,**r})
 write(dst/'gene_membership.csv',gf,clean)
 if cf:write(dst/'covariate_membership.csv',cf,clean_cov)
 gcounts=Counter(key(r) for r in clean);fcounts=Counter(key(r) for r in clean+clean_cov)
 pf,preds=read(src/'out_of_fold_predictions.csv');newpred=[];nullfits=set();foriginal=defaultdict(list)
 for r in preds:foriginal[key(r)].append(r)
 for r in preds:
  v=dict(r);k=key(r);oldp=float(r['P_Male']);p=oldp;gc=gcounts[k];fc=fcounts[k]
  # A zero-slope binomial model is exactly the training male fraction.
  # Canonicalize ALL zero-feature fits to avoid creating unequal last bits between identical null models.
  if fc==0:
   expected=prev[(run,k[1])]
   if abs(oldp-expected)>1e-12:raise RuntimeError('Non-intercept predictions in empty membership fit '+str((run,k,oldp,expected)))
   p=expected;nullfits.add(k)
  v['P_Male']=format(p,'.17g');v['Predicted']='Male' if p>=.5 else 'Female';v['Genes']=gc;v['Features']=fc
  if p!=oldp or v['Predicted']!=r['Predicted'] or ('Genes' in r and gc!=int(r['Genes'])) or ('Features' in r and fc!=int(r['Features'])):
   prediction_changes.append({'Run':run,'Label':k[0],'Case':k[1],'Sample':r['Sample'],'Old_P_Male':r['P_Male'],'New_P_Male':v['P_Male'],'Old_Call':r['Predicted'],'New_Call':v['Predicted'],'Old_Genes':r.get('Genes','not exported'),'New_Genes':gc,'Old_Features':r.get('Features','not exported'),'New_Features':fc})
  newpred.append(v)
 fields=pf+[x for x in ['Genes','Features'] if x not in pf];write(dst/'out_of_fold_predictions.csv',fields,newpred)
 labelkey='Model' if juvenile else 'Trial';oldcount=Counter((r[labelkey],r['Gene']) for r in genes);newcount=Counter((r[labelkey],r['Gene']) for r in clean)
 freq=[]
 for (label,gene),n in sorted(oldcount.items()):
  nn=newcount[(label,gene)];fits=len({key(r) for r in preds if r[labelkey]==label})
  if n!=nn:frequency_changes.append({'Run':run,'Label':label,'Gene':gene,'Before':n,'After':nn,'Fits':fits,'Removed_from_union':nn==0})
  if nn:freq.append({labelkey:label,'Gene':gene,'Selected_fits':nn,'Total_fits':fits,'Selection_fraction':nn/fits})
 write(dst/'selection_frequency.csv',[labelkey,'Gene','Selected_fits','Total_fits','Selection_fraction'],freq)
 for label in sorted({r[labelkey] for r in genes}):
  before={r['Gene'] for r in genes if r[labelkey]==label};after={r['Gene'] for r in clean if r[labelkey]==label}
  union_changes.append({'Run':run,'Label':label,'Before':len(before),'After':len(after),'Removed':sorted(before-after),'Added':sorted(after-before)})
 groups=defaultdict(list)
 for r in newpred:groups[(r[labelkey],r.get('Case') if run=='split80_local_v1' else None)].append(r)
 _,oldmet=read(src/'validation_metrics.csv');oldmap={(r[labelkey],r.get('Case') if run=='split80_local_v1' else None):r for r in oldmet}
 newmet=[]
 for group,rows in sorted(groups.items()):
  mm=metrics(rows,juvenile);old=oldmap[group];res={labelkey:group[0],**mm}
  if juvenile:res['N']=res.pop('Animals')
  if 'Case' in old:res['Case']=old['Case']
  for name,value in mm.items():
   if name in old and abs(float(old[name])-float(value))>1e-12:metric_changes.append({'Run':run,'Label':group[0],'Case':group[1],'Metric':name,'Before':float(old[name]),'After':value})
  newmet.append(res)
 mf=list(newmet[0]);write(dst/'validation_metrics.csv',mf,newmet)
 # Retain final-fit inputs/outputs for context; final panels contain no tiny residues in these runs.
 for name in ['final_model_genes.csv','final_model_covariates.csv','final_predictions.csv','fixed_candidate_source.csv','LIMITATIONS.txt','final_network_T2.csv','final_network_T3.csv','eligible_genes.csv']:
  p=src/name
  if p.exists():shutil.copy2(p,dst/name)
 if run=='adult24_local_v1':
  for p in (audit/'adult24_eligibility').iterdir():
   if p.is_file():shutil.copy2(p,dst/p.name)
 counts.append({'Run':run,'Membership_before':len(genes),'Membership_after':len(clean),'Removed_rows':len(genes)-len(clean),'Null_feature_fits':len(nullfits),'Prediction_rows':len(preds)})
 for p in src.glob('*.csv'):
  inputhash[str(p.relative_to(study))]=hashlib.sha256(p.read_bytes()).hexdigest()
 print(run,': removed',len(genes)-len(clean),'membership rows; canonicalized',len(nullfits),'null fits',flush=True)
write(audit/'membership_count_changes.csv',list(counts[0]),counts)
write(audit/'threshold_sensitivity.csv',list(sensitivity[0]),sensitivity)
write(audit/'selection_frequency_changes.csv',list(frequency_changes[0]),frequency_changes)
write(audit/'prediction_changes.csv',list(prediction_changes[0]),prediction_changes)
write(audit/'metric_changes.csv',list(metric_changes[0]),metric_changes)
(audit/'selected_gene_union_changes.json').write_text(json.dumps(union_changes,indent=2))
(audit/'removed_memberships.json').write_text(json.dumps(removed,indent=2))
(audit/'original_csv_sha256.json').write_text(json.dumps(inputhash,indent=2))
assert len(removed)==21
assert all(len({r['Removed_membership_rows'] for r in sensitivity if r['Run']==run})==1 for run in {r['Run'] for r in sensitivity})
assert all(not r['Added'] for r in union_changes)
(out/'NUMERICAL_POLICY.json').write_text(json.dumps({'coefficient_reporting_cutoff':TOL,'source_of_convention':'Existing adult24_engine.R reports nonzero coefficients only when abs(beta)>1e-12','sensitivity_cutoffs':[1e-14,1e-12,1e-10],'prediction_policy':'Fits with no retained gene or covariate slopes use the exact training male fraction; original prediction must agree within 1e-12. Other exported predictions retained. Male call uses P>=0.5. No arbitrary rounding of substantive predictions.','precision':'CSV uses 17 significant digits; retained original CSV probabilities cannot regain prior lost precision.','scope':'Reporting-only; no model refits or changed selection/tuning','Zero_gene_models':'Legacy column counts prediction rows with zero genes, not distinct fits for multi-sample splits; Zero_feature_fits is the distinct intercept-only fit count.'},indent=2))
print('REPORTING REPAIR COMPLETE; 21 entries removed; cutoff sensitivity passed',flush=True)
