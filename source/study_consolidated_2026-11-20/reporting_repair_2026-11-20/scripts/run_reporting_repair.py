"""Reproduce the reporting repair without rerunning discovery or validation."""
from pathlib import Path
import argparse,subprocess,sys,json,time,datetime
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--study',required=True);a=p.parse_args();study=Path(a.study).resolve();out=study/'reporting_repair_2026-11-20';scripts=out/'scripts';logs=out/'logs';logs.mkdir(exist_ok=True)
commands=[('checkpoint_audit',['Rscript','--vanilla',str(scripts/'audit_checkpoint_effects.R'),str(study),str(out/'audit')]),('numerical_reporting',[sys.executable,str(scripts/'repair_reporting.py'),str(study)]),('intervals_and_summaries',['Rscript','--vanilla',str(scripts/'refresh_secondary_tables.R'),str(study),str(out)]),('functional_enrichment',['Rscript','--vanilla',str(scripts/'functional_enrichment.R'),str(study),str(out)]),('validation',[sys.executable,str(scripts/'validate_reporting.py'),str(study)]),('final_report',[sys.executable,str(scripts/'finalize_reports.py'),str(study)])]
def status(value):
 value['updated_utc']=datetime.datetime.now(datetime.timezone.utc).isoformat();p=out/'status.json';t=p.with_suffix('.tmp');t.write_text(json.dumps(value,indent=2));t.replace(p)
start=time.monotonic()
try:
 for i,(label,cmd) in enumerate(commands,1):
  status({'phase':'running','stage':label,'stage_number':i,'total_stages':len(commands)})
  print(f'[{i}/{len(commands)}] {label}',flush=True)
  with (logs/(label+'.log')).open('w') as log:
   proc=subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
   for line in proc.stdout:print(line,end='',flush=True);log.write(line);log.flush()
   if proc.wait():raise RuntimeError('Stage failed: '+label+'; see '+str(logs/(label+'.log')))
 status({'phase':'complete','stages_complete':len(commands),'elapsed_seconds':time.monotonic()-start})
except BaseException as e:
 status({'phase':'failed','error':str(e),'elapsed_seconds':time.monotonic()-start});raise
