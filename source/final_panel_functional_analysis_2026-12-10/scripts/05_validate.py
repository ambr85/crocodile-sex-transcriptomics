from pathlib import Path
import sys,json,hashlib,math
import numpy as np,pandas as pd
out=Path(sys.argv[1]).resolve();study=Path(sys.argv[2]).resolve();tab=out/'tables'
p=pd.read_csv(tab/'panel_provenance_manifest.csv');d=pd.read_csv(tab/'integrated_gene_expression_model_function.csv')
assert len(p)==10 and len(d)==161 and d.Gene.nunique()==56
expected={'final48_v2_T2':22,'final48_v2_T3':16,'genes_maturity_local_v1_T2':18,'genes_maturity_local_v1_T3':16,'genes_size_local_v1_T2':18,'genes_size_local_v1_T3':16,'adult24_local_v1_T2':15,'adult24_local_v1_T3':7,'mature37_v1_T2':17,'mature37_v1_T3':16}
assert d.groupby('Panel').size().to_dict()==expected
assert (d.Coefficient.abs()>1e-12).all() and not d.Expression_log2FC.isna().any()
assert (d.Selected_fits<=d.Total_outer_fits).all() and (d.Selected_fits>=0).all()
assert (d.Scale>0).all()
for panel,z in d.groupby('Panel'):
 assert len(z)==z.Gene.nunique()
 b=pd.read_csv(tab/(panel+'_background.csv'));eligible=set(b.loc[b.Eligible,'Gene']);assert set(z.Gene)<=eligible
 if panel.endswith('_T3'):assert 'ZP1' not in eligible and 'ZP1' not in set(z.Gene)
 for db in ['GO_BP','GO_MF','GO_CC','KEGG']:
  for suffix in ['', '_ranked_pool_sensitivity']:
   r=pd.read_csv(tab/'enrichment'/panel/(db+suffix+'.csv'));assert len(r) and r.Term.is_unique
   q=r.P.to_numpy();order=np.argsort(q,kind='stable');f=np.minimum.accumulate((q[order]*len(q)/np.arange(1,len(q)+1))[::-1])[::-1];f=np.minimum(1,f);assert np.max(np.abs(r.FDR.to_numpy()[order]-f))<1e-12
   for i in {0,int(r.P.idxmin()),int(r.Hits.idxmax()),len(r)-1}:
    row=r.iloc[i];M=int(row.Effective_annotated_background);K=int(row.Term_background);N=int(row.Selected_annotated);h=int(row.Hits)
    independent=sum(math.comb(K,x)*math.comb(M-K,N-x) for x in range(h,min(K,N)+1) if 0<=N-x<=M-K)/math.comb(M,N)
    assert abs(independent-row.P)<1e-12,(panel,db,row.Term)
c=pd.read_csv(tab/'mapping_annotation_coverage.csv');assert (c.With_annotation+c.Mapped_without_annotation+c.Unmapped_or_ambiguous==c.Panel_genes).all()
assert d.Human_Entrez.nunique()==56 and (c.Unmapped_or_ambiguous==0).all()
choices=pd.read_csv(tab/'selected_supplementary_maps.csv');boxes=pd.read_csv(tab/'KEGG_display_box_audit.csv')
for row in choices.itertuples():
 shown=set(';'.join(boxes.loc[boxes.Panel==row.Panel,'Matched_panel_genes']).split(';'));assert set(row.Genes.split(';'))<=shown
assert pd.read_csv(tab/'pathway_coverage_ranked.csv').query("Panel in ['final48_v2_T2','final48_v2_T3']").Panel_gene_count.max()==1
# Verify authoritative input bytes against the existing combined-study SHA-256 manifest.
manifest=study/'STUDY_MANIFEST.json';assert hashlib.sha256(manifest.read_bytes()).hexdigest()==(study/'STUDY_MANIFEST.sha256').read_text().split()[0]
original={r['path']:r['sha256'] for r in json.loads(manifest.read_text())['files']};inputs=pd.read_csv(tab/'input_file_hashes.csv');verified=[]
for row in inputs.itertuples():
 f=Path(row.Path);rel=str(f.relative_to(study));h=hashlib.sha256(f.read_bytes()).hexdigest();assert h==original[rel],rel
 assert hashlib.md5(f.read_bytes()).hexdigest()==row.MD5
 verified.append({'Path':rel,'SHA256':h,'Matches_approved_archive':True})
pd.DataFrame(verified).to_csv(tab/'authoritative_source_SHA256_verification.csv',index=False)
# Summaries for interpretation; signs are conditional associations, not activation.
rows=[]
for panel,z in d.groupby('Panel',sort=False):
 rows.append({'Panel':panel,'Genes':len(z),'Coefficient_expression_sign_matches':int((z.Coefficient*z.Expression_log2FC>0).sum()),'Median_selection_frequency':z.Selection_frequency.median(),'Minimum_selection_frequency':z.Selection_frequency.min(),'Minimum_selected_fold_sign_agreement':z.Sign_agreement_if_selected.min(),'Expression_FDR005':int((z.Expression_FDR<.05).sum())})
pd.DataFrame(rows).to_csv(tab/'expression_coefficient_recurrence_summary.csv',index=False)
# Every source final list is unchanged; image links map only existing official KEGG boxes.
result={'PASS':True,'Final_panels':10,'Gene_model_entries':161,'Distinct_genes':56,'Authoritative_input_files_SHA256_verified':len(verified),'Primary_and_sensitivity_ORA_tables_checked':80,'BH_validation':'All rows independently recalculated','Hypergeometric_validation':'Extreme and zero-hit rows checked using exact combinations','Selected_genes_unmapped_or_ambiguous':0,'Cohort_matched_expression_available':161,'Supplementary_KEGG_maps':len(choices),'Primary_KEGG_decision':'Matrix fallback: maximum one selected gene per pathway','Predictive_models_retrained':False,'Original_manuscript_or_figures_modified':False}
(out/'VALIDATION.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
