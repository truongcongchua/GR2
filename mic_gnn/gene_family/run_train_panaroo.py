#!/usr/bin/env python3
"""Run Panaroo on exactly the train isolates, recording source GFF hashes."""
import argparse
import csv
import hashlib
import json
import os
import subprocess
from pathlib import Path


def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(1024*1024), b''): h.update(block)
    return h.hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--splits',type=Path,required=True)
    p.add_argument('--inventory',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--threads',type=int,default=4)
    a=p.parse_args()
    if a.threads < 1: p.error('threads must be positive')
    with a.splits.open(newline='') as f: split=list(csv.DictReader(f,delimiter='\t'))
    ids=[r['sample_id'] for r in split if r['split']=='train']
    if not ids or len({r['sample_id'] for r in split}) != len(split): raise ValueError('Empty train or duplicate sample')
    with (a.inventory/'manifest.tsv').open(newline='') as f: sources={r['sample_id']:r for r in csv.DictReader(f,delimiter='\t')}
    a.output.mkdir(parents=True,exist_ok=False)
    gffs=[]
    with (a.output/'gff_manifest.tsv').open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n'); w.writerow(['sample_id','gff_path','sha256'])
        for sid in sorted(ids):
            row=sources[sid]; path=Path(row['gff3_path']); digest=sha(path)
            if digest != row['gff3_sha256']: raise ValueError(f'{sid}: GFF hash differs from inventory')
            if path.name != sid+'.gff3': raise ValueError(f'{sid}: GFF basename is not sample ID')
            gffs.append(str(path)); w.writerow([sid,str(path),digest])
    version=subprocess.check_output(['panaroo','--version'],text=True).strip()
    command=['panaroo','-i',*gffs,'-o',str(a.output/'panaroo'),'--clean-mode','strict','--remove-invalid-genes','-t',str(a.threads)]
    (a.output/'run_metadata.json').write_text(json.dumps({'status':'running','split_sha256':sha(a.splits),'inventory_manifest_sha256':sha(a.inventory/'manifest.tsv'),'gff_manifest_sha256':sha(a.output/'gff_manifest.tsv'),'panaroo_version':version,'threads':a.threads,'train_samples':len(ids),'flags':['--clean-mode','strict','--remove-invalid-genes'],'scope':'train-only; sample split may be exploratory'},indent=2)+'\n')
    print(f'Running Panaroo for {len(ids)} train isolates',flush=True)
    result=subprocess.run(command)
    meta=json.loads((a.output/'run_metadata.json').read_text()); meta['status']='success' if result.returncode==0 else 'failed'; meta['exit_code']=result.returncode
    (a.output/'run_metadata.json').write_text(json.dumps(meta,indent=2)+'\n')
    if result.returncode: raise SystemExit(result.returncode)

if __name__=='__main__': main()
