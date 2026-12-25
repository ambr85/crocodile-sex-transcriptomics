"""Verify the frozen supplementary package; optionally rebuild derived analyses."""
import argparse,csv,hashlib,json,subprocess,sys,tempfile,zipfile
from pathlib import Path

def digest(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''): h.update(b)
 return h.hexdigest()

def main():
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('--out',type=Path,default=Path(__file__).resolve().parents[1])
 p.add_argument('--archive',type=Path,help='Override location of unchanged curated ZIP')
 p.add_argument('--study',type=Path,help='Combined ZP1 study directory')
 p.add_argument('--rebuild',action='store_true',help='Recalculate derived PCA/tests/plots, without MCIA/CIA or predictive refits')
 p.add_argument('--plots-only',action='store_true',help='Redraw derived figures from verified saved coordinates')
 p.add_argument('--write-manifest',action='store_true',help='Refresh inventory after an intentional rebuild or packaging change')
 a=p.parse_args();out=a.out.resolve();scripts=out/'01_Scripts';record=json.loads((out/'03_Tables/SOURCE_ARCHIVE.json').read_text());archive=a.archive or Path(record['archive']);study=a.study or out.parent/'study_consolidated_2026-11-20'
 assert digest(archive)==record['sha256'],'Source archive differs'
 manifest=out/'FILE_MANIFEST.tsv'
 if not (a.rebuild or a.write_manifest):
  with manifest.open() as f:
   for r in csv.DictReader(f,delimiter='\t'): assert digest(out/r['Path'])==r['SHA256'],r['Path']
  print('PASS: existing payload inventory',flush=True)
 def run(name,*args):
  print('Running '+name,flush=True)
  cmd=['Rscript' if name.endswith('.R') else sys.executable,str(scripts/name),*map(str,args)]
  subprocess.run(cmd,check=True)
 with tempfile.TemporaryDirectory(prefix='croc_frozen_verify_') as tmp:
  with zipfile.ZipFile(archive) as z:
   for name in z.namelist():
    assert Path(name).is_absolute() is False and '..' not in Path(name).parts
   z.extractall(tmp)
  src=Path(tmp)/'00_MCIA_CIA'
  if a.rebuild:
   run('01_recover_frozen.R',src,study,out)
   run('02_cohort_registry.py',src,study,out)
   run('03_full_dimensional_tests.R',out)
  if a.rebuild or a.plots_only:run('04_figures.py',out)
  run('05_validate_frozen.R',out);run('05_site_residualization_check.R',out)
  if a.rebuild:run('06_write_reports.py',out)
  run('07_verify_package.py',out,src,study)
 if a.write_manifest:
  rows=[]
  for f in sorted(out.rglob('*')):
   if f.is_file() and f!=manifest and f.name!='Icon\r' and '__pycache__' not in f.parts:
    rows.append({'Path':str(f.relative_to(out)),'Bytes':f.stat().st_size,'SHA256':digest(f)})
  with manifest.open('w') as f:
   w=csv.DictWriter(f,fieldnames=['Path','Bytes','SHA256'],delimiter='\t');w.writeheader();w.writerows(rows)
  print('Wrote inventory: '+str(len(rows))+' files',flush=True)
 print('PASS: frozen inputs, source coordinates, statistical checks and original manuscript preservation',flush=True)
if __name__=='__main__':main()
