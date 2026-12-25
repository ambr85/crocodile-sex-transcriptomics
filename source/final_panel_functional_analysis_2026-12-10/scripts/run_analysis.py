"""Reproduce final-panel characterization; no predictive training commands."""
from pathlib import Path
import argparse,subprocess,sys,json,time,hashlib,datetime,shutil,importlib.util,importlib.metadata
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--study',required=True);p.add_argument('--out',required=True);p.add_argument('--pdf-python');p.add_argument('--record-existing',action='store_true',help='Register independently validated completed outputs without recalculation');a=p.parse_args()
study=Path(a.study).resolve();out=Path(a.out).resolve();source=Path(__file__).resolve().parent
for name in ['scripts','tables','cache/stages','logs','figures','maps','captions']:(out/name).mkdir(parents=True,exist_ok=True)
for f in source.glob('*'):
 if f.is_file() and f.resolve()!=(out/'scripts'/f.name).resolve():shutil.copy2(f,out/'scripts'/f.name)
scripts=out/'scripts'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
 return h.hexdigest()
def status(**r):
 r['updated_utc']=datetime.datetime.now(datetime.timezone.utc).isoformat();t=out/'status.tmp';t.write_text(json.dumps(r,indent=2));t.replace(out/'status.json')
rver=subprocess.run(['Rscript','--vanilla','-e',"cat(R.version.string);for(p in c('DESeq2','org.Hs.eg.db','GO.db','AnnotationDbi'))cat('\\n',p,as.character(packageVersion(p)))"],capture_output=True,text=True,check=True).stdout
pdfpython=a.pdf_python
if not pdfpython:
 candidate=Path.home()/'.cache/codex-runtimes/codex-primary-runtime/dependencies/python/bin/python3'
 pdfpython=sys.executable if importlib.util.find_spec('pypdf') else str(candidate) if candidate.exists() else None
stages=[('01_provenance.R',['Rscript','--vanilla'],[str(study),str(out)]),('02_annotation_enrichment.R',['Rscript','--vanilla'],[str(study),str(out)]),('02b_ranked_background_sensitivity.R',['Rscript','--vanilla'],[str(out)]),('03_select_maps.py',[sys.executable],[str(out)]),('04_figures.py',[sys.executable],[str(out)]),('05_validate.py',[sys.executable],[str(out),str(study)]),('06_report.py',[sys.executable],[str(out)])]
if pdfpython:stages.append(('07_bundle_pdf.py',[pdfpython],[str(out)]))
else:print('Optional combined PDF skipped: install pypdf or set --pdf-python. Individual PDFs remain available.',flush=True)
base={'approved_study_manifest':sha(study/'STUDY_MANIFEST.json'),'R_environment':rver,'python':sys.version,'packages':{k:importlib.metadata.version(k) for k in ['pandas','numpy','matplotlib','Pillow']}}
(out/'logs/reproduction_environment.json').write_text(json.dumps(base,indent=2))
def outputs(stage):
 t=out/'tables'
 if stage.startswith('01_'):return list(t.glob('*_background.csv'))+[t/x for x in ['final_panels_integrated_base.csv','panel_provenance_manifest.csv','input_file_hashes.csv','final_panels_expression_coefficients.csv','expression_design_estimability.csv','site_sex_balance.csv']]+list(t.glob('expression_*_all_tested_genes.csv'))+[out/'cache/verified_panels.rds']
 if stage.startswith('02_annotation'):
  return [t/x for x in ['gene_mapping_audit.csv','all_background_GO_memberships.csv','all_background_KEGG_memberships.csv','final_panel_gene_GO_memberships_complete.csv','final_panel_gene_KEGG_memberships_complete.csv','selected_gene_direct_GO_evidence.csv','integrated_gene_expression_model_function.csv','enrichment_summary.csv','mapping_annotation_coverage.csv','pathway_coverage_ranked.csv','prior_14_context_audit.csv','annotation_versions.csv','human_annotation_database_metadata.csv']]+[f for f in (t/'enrichment').rglob('*.csv') if 'ranked_pool_sensitivity' not in f.name or f.name.startswith(('GO_BP','KEGG'))]+[out/'cache/annotations.rds']
 if stage.startswith('02b_'):return [f for f in (t/'enrichment').rglob('*_ranked_pool_sensitivity.csv') if f.name.startswith(('GO_MF','GO_CC'))]+[t/'ranked_background_sensitivity_summary.csv']
 if stage.startswith('03_'):return list((out/'maps').glob('*.xml'))+list((out/'maps').glob('*.png'))+[out/'maps'/x for x in ['retrieval_manifest.json','map_selection_policy.json']]+[t/x for x in ['pathway_display_ranking.csv','selected_supplementary_maps.csv']]
 if stage.startswith('04_'):return [f for f in (out/'figures').iterdir() if f.suffix in ['.pdf','.png','.svg'] and f.name!='Supplementary_all_figures.pdf']+[t/x for x in ['KEGG_display_box_audit.csv','display_GO_terms.csv','primary_panel_by_pathway_membership_patterns.csv']]+[out/'captions/display_rules.json']
 if stage.startswith('05_'):return [out/'VALIDATION.json',t/'authoritative_source_SHA256_verification.csv',t/'expression_coefficient_recurrence_summary.csv']
 if stage.startswith('06_'):return [out/x for x in ['README.md','FINDINGS.md','FUNCTIONS_BY_PANEL.md','RESPONSE_DRAFT_FOR_BOSS.txt','ANALYSIS_STATUS.json','captions/FIGURE_CAPTIONS.md']]+[t/'GO_BP_shared_functions.csv',t/'KEGG_shared_memberships.csv',t/'functional_interpretation_by_panel.csv']+list((t/'final_panels').glob('*.csv'))+list((t/'eligible_backgrounds').glob('*.csv'))
 return [out/'figures/Supplementary_all_figures.pdf']
if a.record_existing:assert json.loads((out/'VALIDATION.json').read_text())['PASS']
previous=[];start=time.monotonic()
try:
 for i,(stage,interpreter,args) in enumerate(stages,1):
  sig=hashlib.sha256(json.dumps({'base':base,'script':sha(scripts/stage),'upstream':previous},sort_keys=True).encode()).hexdigest();checkpoint=out/'cache/stages'/(stage+'.json')
  old=json.loads(checkpoint.read_text()) if checkpoint.exists() else None
  reusable=old and old['signature']==sig and all((out/r).is_file() and sha(out/r)==h for r,h in old['outputs'].items())
  if not reusable and not a.record_existing:
   if stage.startswith('01_') and old:
    archive=out/'cache'/('previous_descriptive_cache_'+datetime.datetime.now().strftime('%Y%m%dT%H%M%S'));archive.mkdir()
    for f in list((out/'cache').glob('reference_*.rds'))+list((out/'cache').glob('expression_*.rds')):shutil.move(str(f),archive/f.name)
   status(phase='running',stage=stage,number=i,total=len(stages));print(f'[{i}/{len(stages)}] {stage}',flush=True)
   with (out/'logs'/(stage+'.log')).open('w') as log:
    proc=subprocess.Popen(interpreter+[str(scripts/stage)]+args,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    for line in proc.stdout:print(line,end='',flush=True);log.write(line);log.flush()
    if proc.wait():raise RuntimeError('Stage failed: '+stage)
  else:print(('REGISTERED ' if a.record_existing else 'REUSED ')+stage,flush=True)
  files=outputs(stage);assert files and all(f.is_file() for f in files),stage
  record={'signature':sig,'outputs':{str(f.relative_to(out)):sha(f) for f in files}}
  checkpoint.write_text(json.dumps(record,indent=2));previous.append(sig)
 status(phase='complete',stages_complete=len(stages),predictive_models_retrained=False,elapsed_seconds=time.monotonic()-start)
 manifest=[]
 for f in sorted(out.rglob('*')):
  rel=f.relative_to(out)
  if not f.is_file() or 'cache' in rel.parts or 'logs' in rel.parts or f.name in ['MANIFEST_SHA256.json','status.json','.DS_Store'] or f.name.startswith(('._','Icon')):continue
  manifest.append({'path':str(rel),'bytes':f.stat().st_size,'sha256':sha(f)})
 (out/'MANIFEST_SHA256.json').write_text(json.dumps({'schema':1,'date':'2026-12-10','scope':'Immutable deliverables; cache, logs, status and manifest excluded','files':manifest},indent=2));print('COMPLETE:',len(manifest),'auditable payload files',flush=True)
except BaseException as ex:status(phase='failed',error=str(ex));raise
