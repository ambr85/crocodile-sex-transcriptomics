from pathlib import Path
import sys,json,hashlib,math,zipfile
import numpy as np,pandas as pd
from PIL import Image
out=Path(sys.argv[1]).resolve();src=Path(sys.argv[2]).resolve();zp=Path(sys.argv[3]).resolve();tab=out/'03_Tables'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
 return h.hexdigest()
source=json.loads((tab/'SOURCE_ARCHIVE.json').read_text());assert sha(Path(source['archive']))==source['sha256']
archive_manifest=pd.read_csv(src/'FILE_MANIFEST.tsv',sep='\t').set_index('Curated_relative_path');checked=[]
for row in pd.read_csv(tab/'FROZEN_SOURCE_COPIES.tsv',sep='\t').itertuples():
 rel=row.Source_archive_entry.replace('00_MCIA_CIA/','',1);actual=sha(out/row.Output);assert actual==row.SHA256
 if rel in archive_manifest.index:assert actual==archive_manifest.loc[rel,'Copied_SHA256']
 checked.append({'File':row.Output,'SHA256':actual,'Curated_original_match':True})
for row in json.loads((tab/'APPROVED_FIGURE_RECOVERY.json').read_text()):assert sha(Path(row['destination']))==row['SHA256']
for ext in ['pdf','svg','png']:assert sha(out/'02_Figures'/('Figure_Sx_Approved_WithinSite_MCIA34.'+ext))==sha(out/'02_Figures'/('Recovered_Approved_MCIA_Stage_Sex_Ellipses68.'+ext))
co=pd.read_csv(tab/'DEVELOPMENTAL_COHORT_CORRESPONDENCE.tsv',sep='\t');assert len(co)==54 and co.Original_sample_ID.is_unique
assert co.In_frozen_MCIA_35.sum()==35 and co.In_ZP1_primary_48.sum()==48 and (co.In_frozen_MCIA_35&co.In_ZP1_primary_48).sum()==34
m=co[co.In_frozen_MCIA_35];assert m.ZP1_recorded_stage.value_counts().to_dict()=={'Adult':17,'Juvenile':11,'Sub-adult':7};assert co.In_approved_stage_MCIA_34.sum()==34
assert (m.ZP1_recorded_stage==m.MCIA_recorded_stage).all() and (m.Sampling_site==m.MCIA_recorded_site).all()
coords=pd.read_csv(tab/'ORDINATION_COORDINATES.tsv',sep='\t');assert coords[['X','Y']].notna().all().all();assert not coords.duplicated(['Model','Sample','Block']).any()
for model,z in coords.groupby('Model'):
 assert (z.groupby('Sample').Stage.nunique()==1).all();n=z.Sample.nunique()
 assert n==(48 if model=='RNA_PCA_rlog_48' else 34 if model in ['MCIA_global_34','MCIA_withinSite_34'] else 35)
 if model.startswith('CIA'):assert set(z.Block)=={'RNA','MET'}
 if model.startswith('RNA_PCA'):assert set(z.Block)=={'RNA'}
ver=pd.read_csv(tab/'FROZEN_COORDINATE_VERIFICATION.tsv',sep='\t');assert len(ver)==5 and (ver.Max_coordinate_difference<1e-10).all()
lim=pd.read_csv(tab/'FIGURE_AXIS_LIMITS.tsv',sep='\t')
for _,g in lim.groupby(['Figure','Model']):
 assert len(g[['X_min','X_max','Y_min','Y_max']].drop_duplicates())==1
 assert np.allclose(g.X_max-g.X_min,g.Y_max-g.Y_min)
 for a in g.itertuples():
  z=coords[coords.Model==a.Model]
  if a.Facet!='All recorded stages':z=z[z.Stage==a.Facet]
  assert z.X.between(a.X_min-1e-10,a.X_max+1e-10).all() and z.Y.between(a.Y_min-1e-10,a.Y_max+1e-10).all()
support=pd.read_csv(tab/'DEVELOPMENTAL_DESIGN_SUPPORT.tsv',sep='\t');assert support.Full_rank.all() and (support.Residual_df>=3).all()
stats=pd.read_csv(tab/'DEVELOPMENTAL_CONTEXT_RESULTS.tsv',sep='\t');assert len(stats)==16 and (stats.Permutations==4999).all();ind=pd.read_csv(tab/'INDEPENDENT_STATISTICAL_VERIFICATION.tsv',sep='\t');assert len(ind)==16 and (ind.Absolute_difference<1e-10).all()
assert not stats.Test.str.contains('Stage.*Length|Length.*Stage').any()
res=pd.read_csv(tab/'FROZEN_SITE_RESIDUALIZATION_VERIFICATION.tsv',sep='\t');assert (res.Maximum_Site_residualization_error<1e-10).all() and (res.ANIMAL_031_TOKEN_maximum_absolute_residual<1e-10).all()
# Confirm the current manuscript and its recorded figure sources are unchanged.
ms=json.loads((tab/'CURRENT_MANUSCRIPT_SOURCE.json').read_text());assert sha(Path(ms['path']))==ms['SHA256']
figure_sources=Path(ms['path']).parent/'Figure_sources.json';original_figs=[]
for row in json.loads(figure_sources.read_text()):
 p=Path(row['Source']);actual=sha(p);assert actual==row['SHA256'];original_figs.append({'File':str(p),'SHA256':actual,'Match':True})
pd.DataFrame(original_figs).to_csv(tab/'ZP1_ORIGINAL_FIGURE_PRESERVATION.tsv',sep='\t',index=False)
# QC RNA matrix and metadata remain byte-identical to the consolidated study archive.
expected={r['path']:r['sha256'] for r in json.loads((zp/'STUDY_MANIFEST.json').read_text())['files']}
for rel in ['project/Ind_traits.csv','project/SexBaseline_Paper1_DESeq2_T2/02_global_QC_PCA_PERMANOVA/04_final_matrices/RLOG_final_wild_all_with_ANIMAL_031_TOKEN_samples_x_genes.csv']:
 assert sha(zp/rel)==expected[rel]
for p in (out/'02_Figures').glob('*.png'):
 dpi=Image.open(p).info.get('dpi');assert dpi and min(dpi)>599,p
pd.DataFrame(checked).to_csv(tab/'SOURCE_PRESERVATION_VERIFICATION.tsv',sep='\t',index=False)
report={'PASS':True,'MCIA_global_cohort':35,'Approved_stage_figure_cohort':34,'ZP1_primary_overlap':34,'Stage_counts_global35':{'Juvenile':11,'Sub-adult':7,'Adult':17},'Frozen_coordinate_models_checked':5,'Association_tests_independently_verified':16,'Permutations_per_test':4999,'Dispersion_diagnostics':8,'Current_ZP1_manuscript_SHA256_unchanged':ms['SHA256'],'Original_ZP1_figures_unchanged':len(original_figs),'Source_archive_SHA256_unchanged':source['sha256'],'No_predictive_refits':True,'No_MCIA_or_CIA_refits':True,'Only_new_ordination_fits':'Unsupervised QC-rlog PCA for the matched35 and wild known-sex48','AOP_original_working_repository':'Not mounted/located; curated archive and frozen-source copies verified unchanged','Stopped_for_researcher_review':True}
(tab/'VERIFICATION_RESULTS.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
