#!/usr/bin/env python3
"""List or launch an explicit analysis stage from an external private workspace."""
import argparse,json,os,shlex,subprocess,sys
from pathlib import Path

REPO=Path(__file__).resolve().parents[1]

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage',nargs='?',default='list')
    p.add_argument('--workspace')
    p.add_argument('--execute',action='store_true',help='Without this flag, print the command only.')
    p.add_argument('arguments',nargs=argparse.REMAINDER,help='Script arguments follow --.')
    a=p.parse_args()
    stages=json.loads((REPO/'config/stages.json').read_text())
    if a.stage=='list':
        for key,z in stages.items():print(key+'\t'+z['kind']+'\t'+z['description'])
        return
    if a.stage not in stages:p.error('Unknown stage. Run: python3 tools/run.py list')
    if not a.workspace:p.error('--workspace is required')
    work=Path(a.workspace).expanduser().resolve()
    try:work.relative_to(REPO);p.error('Workspace must be outside the repository')
    except ValueError:pass
    if not (work/'.code-replay-workspace.json').is_file():p.error('Run tools/materialize.py first.')
    z=stages[a.stage];script=work/z['script']
    if not script.is_file():p.error('Missing materialized source: '+str(script))
    extra=a.arguments
    if extra and extra[0]=='--':extra=extra[1:]
    cmd=(['Rscript','--vanilla'] if script.suffix=='.R' else [sys.executable])+[str(script)]+extra
    env=os.environ.copy()
    env['SEXBASELINE_PROJECT']=str(work)
    for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS']:env[key]='1'
    print('Stage:',a.stage,'|',z['kind'],flush=True)
    print('Working directory:',work,flush=True)
    print(shlex.join(cmd),flush=True)
    if a.execute:subprocess.run(cmd,cwd=work,env=env,check=True)
    else:print('Command preview only. Add --execute before the stage name to run it.')

if __name__=='__main__':main()
