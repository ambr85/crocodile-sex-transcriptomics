#!/usr/bin/env python3
"""Materialize code into an external private replay workspace; never copies data."""
import argparse, hashlib, json, re
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]

def inside(path, parent):
    try:
        path.resolve().relative_to(parent.resolve())
        return True
    except ValueError:
        return False

def materialize(workspace, bindings_file):
    workspace = Path(workspace).expanduser().resolve()
    bindings_file = Path(bindings_file).expanduser().resolve()
    if inside(workspace, REPO) or inside(bindings_file, REPO):
        raise ValueError('Workspace and private bindings must both be outside the repository.')
    config = json.loads(bindings_file.read_text())
    original_root = config.get('workspace_root_original')
    if original_root and workspace == Path(original_root).resolve():
        raise ValueError('Choose a separate replay workspace, not the original study directory.')
    values = config['bindings']
    if not all(isinstance(k,str) and isinstance(v,str) and v and not v.startswith('<') for k,v in values.items()):
        raise ValueError('Bindings must contain actual local strings, not example placeholders.')
    def fill(text):
        text = text.replace('{{WORKSPACE_ROOT}}',str(workspace))
        for key,value in values.items():
            token = key+'_TOKEN' if key.startswith('ANIMAL_') else '{{'+key+'}}'
            # Remap original-root references to the replay workspace.
            if original_root:
                value = value.replace(original_root,str(workspace))
            text = text.replace(token,value)
        if re.search(r'\{\{[A-Z_0-9]+\}\}|ANIMAL_\d{3}_TOKEN',text):
            raise ValueError('Missing local binding; no files have been written.')
        return text
    records=json.loads((REPO/'provenance/source_manifest.json').read_text())
    pending=[]
    for record in records:
        source=REPO/record['path']
        data=source.read_bytes()
        if hashlib.sha256(data).hexdigest()!=record['public_sha256']:
            raise ValueError('Public source checksum differs: '+record['path'])
        raw_target=workspace/fill(record['target'])
        if raw_target.is_symlink():raise ValueError('Refusing to write through a symlink.')
        target=raw_target.resolve()
        if not inside(target,workspace):raise ValueError('Source target escapes private workspace.')
        source_text=data.decode()
        # Earlier descriptive scripts used the original project root directly.
        # In the consolidated layout their private inputs live under project/.
        if record['target'].startswith('study_consolidated_2026-11-20/project/'):
            source_text=source_text.replace('{{WORKSPACE_ROOT}}',str(workspace/'study_consolidated_2026-11-20/project'))
        content=fill(source_text)
        if target.exists() and target.read_text()!=content:
            raise ValueError('Existing code differs; choose a fresh workspace: '+str(target))
        pending.append((target,content))
    workspace.mkdir(parents=True,exist_ok=True)
    for target,content in pending:
        target.parent.mkdir(parents=True,exist_ok=True)
        if not target.exists():target.write_text(content)
    marker={'schema':1,'source_files':len(pending),'repository_manifest_sha256':hashlib.sha256((REPO/'provenance/source_manifest.json').read_bytes()).hexdigest()}
    (workspace/'.code-replay-workspace.json').write_text(json.dumps(marker,indent=2))
    print('Materialized',len(pending),'source files outside GitHub. No input data were copied.')
    return len(pending)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--workspace',required=True)
    p.add_argument('--bindings',required=True)
    a=p.parse_args()
    materialize(a.workspace,a.bindings)
