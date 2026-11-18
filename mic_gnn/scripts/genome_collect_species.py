#!/usr/bin/env python3
"""Collect only completed Kleborate species batches, preserving failure status."""
import csv,json
from pathlib import Path
R=Path(__file__).resolve().parents[1];S=R/'genome_processing';out=S/'species_all'
with (S/'assembly_metrics.tsv').open() as f: rows=[r for r in csv.DictReader(f,delimiter='\t') if r['status']=='measured' and r['hash_match']=='true']
chunks=[rows[i:i+100] for i in range(0,len(rows),100)];allrows=[];states=[];fields=None
for i,chunk in enumerate(chunks):
 status=out/f'batch_{i:02d}.status.json';folder=out/f'batch_{i:02d}'
 if not status.exists():states.append({'batch':i,'status':'pending'});continue
 state=json.loads(status.read_text());states.append(state)
 if state['status']!='success':continue
 found=[]
 for file in folder.glob('*_output.txt'):
  with file.open() as f:
   reader=csv.DictReader(f,delimiter='\t'); fields=reader.fieldnames if fields is None else fields
   if fields!=reader.fieldnames:raise ValueError('Differing output schemas')
   found.extend(reader)
 if {r['strain'] for r in found}!={r['sample_id'] for r in chunk} or len(found)!=len(chunk):raise ValueError(f'Batch {i} missing/duplicate/unexpected samples')
 allrows.extend(found)
if fields:
 tmp=out/'species_and_qc.tsv.tmp'
 with tmp.open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(allrows)
 tmp.replace(out/'species_and_qc.tsv')
print(json.dumps({'expected_samples':len(rows),'completed_samples':len(allrows),'completed_batches':sum(x['status']=='success' for x in states),'total_batches':len(chunks),'other_states':[x for x in states if x['status'] not in ('success','pending')]},indent=2))
