#!/usr/bin/env python3
"""Inventory species and contig warnings over all manifest genomes, no exclusions."""
import csv, json, os, subprocess, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
R=Path(__file__).resolve().parents[1];S=R/'genome_processing';E=S/'env_kleborate';out=S/'species_all';out.mkdir(exist_ok=True)
env=os.environ.copy();env['PATH']=str(E/'bin')+os.pathsep+env['PATH']
with (S/'assembly_metrics.tsv').open() as f: rows=[r for r in csv.DictReader(f,delimiter='\t') if r['status']=='measured' and r['hash_match']=='true']
chunks=[rows[i:i+100] for i in range(0,len(rows),100)]
def go(x):
 i,chunk=x;path=out/f'batch_{i:02d}';status=out/f'batch_{i:02d}.status.json'
 if status.exists():
  prev=json.loads(status.read_text())
  if prev['status']=='success': return prev
 if path.exists():return {'batch':i,'status':'prior_incomplete_needs_review','expected':len(chunk)}
 cmd=[E/'bin/kleborate','-a',*[r['genome_path'] for r in chunk],'-o',path,'-m','enterobacterales__species,general__contig_stats'];start=time.time()
 with (out/f'batch_{i:02d}.log').open('w') as f:p=subprocess.run(['/usr/bin/time','-v',*map(str,cmd)],env=env,stdout=f,stderr=subprocess.STDOUT)
 result={'batch':i,'expected':len(chunk),'status':'success' if p.returncode==0 else 'error','exit_code':p.returncode,'seconds':round(time.time()-start,1)}
 status.write_text(json.dumps(result,indent=2)+'\n');return result
with ThreadPoolExecutor(max_workers=2) as pool:results=list(pool.map(go,enumerate(chunks)))
(out/'run_summary.json').write_text(json.dumps(results,indent=2)+'\n')
