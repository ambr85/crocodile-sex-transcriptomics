from pathlib import Path
from collections import Counter
import sys,hashlib,json,zipfile,xml.etree.ElementTree as ET
import pandas as pd,numpy as np
src=Path(sys.argv[1]);zp=Path(sys.argv[2]);out=Path(sys.argv[3]);tab=out/'03_Tables'
traits=pd.read_csv(zp/'project/Ind_traits.csv');m=pd.read_csv(tab/'FROZEN_METADATA_35.tsv',sep='\t');master=pd.read_csv(src/'03_Tables/Cohort/MASTER_SAMPLE_REGISTRY.tsv',sep='\t').set_index('Sample')
rows=[]
for r in traits.itertuples():
 mm=m[m.Sample==r.Sample];a=master.loc[r.Sample] if r.Sample in master.index else None;wild=r.Site!='CC';known=r.Sex in ['Female','Male'];in_mcia=len(mm)==1
 row={'Original_sample_ID':r.Sample,'In_ZP1_transcriptomic_dataset':True,'In_ZP1_primary_48':bool(wild and known and r.Sample!='ANIMAL_031_TOKEN'),'In_frozen_MCIA_35':in_mcia,'In_approved_stage_MCIA_34':in_mcia and known,'ZP1_recorded_sex':r.Sex,'ZP1_recorded_stage':r.Maturity,'Total_length_cm':r.TL,'Sampling_site':r.Site,'RNA_count_file_available':(zp/'project/CountsSTAR(allPipeline2)'/(r.Sample+'countREV.out')).is_file(),'MET_available_in_frozen_registry':bool(a.MET) if a is not None else 'Not documented','POP_available_in_frozen_registry':bool(a.POP) if a is not None else 'Not documented','MCIA_recorded_sex':mm.Sex.iloc[0] if in_mcia else '', 'MCIA_recorded_stage':mm.Stage.iloc[0] if in_mcia else '', 'MCIA_recorded_site':mm.Site.iloc[0] if in_mcia else '', 'MCIA_total_length_cm':mm.TL.iloc[0] if in_mcia else np.nan,'ZP1_adult24_training':bool(wild and known and r.Maturity=='Adult'),'ZP1_mature37_training':bool(wild and known and r.Maturity in ['Adult','Sub-adult']),'ZP1_juvenile11_internal_feasibility':bool(wild and known and r.Maturity=='Juvenile'),'ZP1_captive_transfer':r.Site=='CC','ZP1_undetermined_projection':r.Sample=='ANIMAL_031_TOKEN','Stage_interpretation':'Recorded total-length class; sexual maturity not directly confirmed'}
 if in_mcia:
  assert r.Maturity==mm.Stage.iloc[0] and r.Site==mm.Site.iloc[0] and abs(r.TL-mm.TL.iloc[0])<1e-9
  if known:assert r.Sex==mm.Sex.iloc[0]
 rows.append(row)
r=pd.DataFrame(rows);assert len(r)==54 and r.In_ZP1_primary_48.sum()==48 and r.In_frozen_MCIA_35.sum()==35 and (r.In_ZP1_primary_48&r.In_frozen_MCIA_35).sum()==34
r.to_csv(tab/'DEVELOPMENTAL_COHORT_CORRESPONDENCE.tsv',sep='\t',index=False)
distributions=[]
for name,mask in [('ZP1_primary48',r.In_ZP1_primary_48),('MCIA_global35',r.In_frozen_MCIA_35),('Approved_stage_MCIA34',r.In_approved_stage_MCIA_34),('Wild_RNA_only_primary14',r.In_ZP1_primary_48&~r.In_frozen_MCIA_35)]:
 z=r[mask]
 for keys in [['ZP1_recorded_stage'],['ZP1_recorded_sex'],['Sampling_site'],['ZP1_recorded_stage','ZP1_recorded_sex'],['Sampling_site','ZP1_recorded_stage'],['Sampling_site','ZP1_recorded_sex'],['Sampling_site','ZP1_recorded_stage','ZP1_recorded_sex']]:
  for group,n in z.groupby(keys,dropna=False).size().items():
   if not isinstance(group,tuple):group=(group,)
   distributions.append({'Cohort':name,'Grouping':'+'.join(keys),'Group':' | '.join(map(str,group)),'N':int(n),'Cohort_N':len(z)})
pd.DataFrame(distributions).to_csv(tab/'DEVELOPMENTAL_SAMPLE_DISTRIBUTION.tsv',sep='\t',index=False)
# Verify and quote the current corrected manuscript instead of inferring manuscript values from old runs.
project=zp.parent;doc=project/'manuscript_corrected_2026-12-07/Sex Determination Genes C. moreletii - Second draft (Corrected).docx'
ns={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
with zipfile.ZipFile(doc) as z:
 root=ET.fromstring(z.read('word/document.xml'));paragraphs=[] # extraction uses only visible Word text nodes
 paragraphs=[''.join(p.findall('.//w:t',ns)[i].text or '' for i in range(len(p.findall('.//w:t',ns)))) for p in root.findall('.//w:body/w:p',ns)]
keys=['0.691','0.829','0.736','0.467/0.300','0.533/0.367','0.133','0.667','0.800','0.500','ZP1 showed','ZP1 was']
quotes=[{'Paragraph':i+1,'Text':s,'Source':str(doc)} for i,s in enumerate(paragraphs) if any(k in s for k in keys)]
pd.DataFrame(quotes).to_csv(tab/'CURRENT_MANUSCRIPT_VALUE_EVIDENCE.tsv',sep='\t',index=False)
sha=hashlib.sha256(doc.read_bytes()).hexdigest();assert sha=='d2f5e58578cf923f05c94f2c9e6fdd1f82a117aa9b7e6eda008928f269df1358'
(tab/'CURRENT_MANUSCRIPT_SOURCE.json').write_text(json.dumps({'path':str(doc),'SHA256':sha,'version':'Verified corrected 2026-12-07','policy':'Read only; no predictions recalculated or manuscript edited'},indent=2))
values=[]
def add(assessment,n,auc,ba,scope):
 for config,av,bv in zip(['All genes','ZP1 excluded'],auc,ba):values.append({'Assessment':assessment,'N':n,'Configuration':config,'AUC_reported':av,'Balanced_accuracy_reported':bv,'Scope':scope,'Source':str(doc)})
add('All-age integrated internal evaluation',48,[.691,.516],[.738,.537],'Nested internal evaluation; not independent validation')
add('Subadult-adult internal evaluation',37,[.829,.662],[.778,.640],'Exploratory nested internal evaluation')
add('Adult-only internal evaluation',24,[.736,.535],[.708,.542],'Exploratory nested internal evaluation')
add('Final adult model transfer to juveniles',11,[.467,.300],[.400,.500],'Fixed-model transfer; not juvenile OOF evaluation')
add('Final mature model transfer to juveniles',11,[.533,.367],[.600,.433],'Fixed-model transfer; not juvenile OOF evaluation')
add('Juvenile refit of fixed adult candidates',11,[.133,.000],[1/3,5/12],'Exploratory juvenile LOO using fixed adult-derived candidate lists; manuscript AUC and source-table BA')
add('Captive final-model projection',5,[np.nan,np.nan],[.5,.5],'All ten final models call all five captives female; sole male missed; AUC not reported here')
# Source-table values supplement manuscript-rounded numbers without recomputing predictions.
juvenile_file=project/'manuscript_figures_FROM_REPAIRED_RUNS_2026-11-24/data/figure6_corrected_juvenile_refit_metrics.csv'
juvenile=pd.read_csv(juvenile_file)
for row in values:
 if row['Assessment']=='Juvenile refit of fixed adult candidates':
  model='AdultCandidates_T2' if row['Configuration']=='All genes' else 'AdultCandidates_T3';z=juvenile[juvenile.Model==model].iloc[0];row['AUC_reported']=z.AUC;row['Balanced_accuracy_reported']=z.BalancedAccuracy;row['Source_table']=str(juvenile_file)
baseline_file=project/'manuscript_coauthor_revision_2026-11-27/Baseline_and_ZP1_age_metrics.csv'
baseline=pd.read_csv(baseline_file)
for rr in baseline[baseline.Model=='ZP1'].itertuples():
 values.append({'Assessment':'ZP1-only comparator: all-age outer fits, '+rr.Stratum,'N':rr.Animals,'Configuration':'ZP1 only','AUC_reported':rr.AUC,'Balanced_accuracy_reported':rr.BalancedAccuracy,'Scope':'Existing held-out predictions; stratum summary is not a separately trained age-specific model','Source':str(doc),'Source_table':str(baseline_file)})
values.append({'Assessment':'Juvenile ZP1-only internal refit','N':11,'Configuration':'ZP1 only','AUC_reported':2/3,'Balanced_accuracy_reported':(4/5+4/6)/2,'Scope':'Existing juvenile-only comparator; distinct from juvenile subgroup of all-age outer fits','Source':str(doc),'Source_table':str(zp/'reporting_repair_2026-11-20/runs/juvenile_simple_local_v1/validation_metrics.csv')})
pd.DataFrame(values).to_csv(tab/'ZP1_ESTABLISHED_PREDICTION_CONTEXT.tsv',sep='\t',index=False)
# The gene-level expression effect is taken directly from the approved Site-adjusted all-age table.
deg=pd.read_csv(zp/'project/SexBaseline_Paper1_DESeq2_T2/03_DESeq2_sex/03_contrast_tables/DESeq2_main_Male_vs_Female_design_Site_Sex_all_genes.csv');deg[deg.GeneID=='ZP1'].to_csv(tab/'ZP1_ESTABLISHED_EXPRESSION.tsv',sep='\t',index=False)
print('Cohort registry complete: 54 RNA animals; frozen MCIA35 overlaps primary48 in 34; ANIMAL_031_TOKEN is the 35th')
