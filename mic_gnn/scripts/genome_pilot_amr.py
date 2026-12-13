#!/usr/bin/env python3
"""Analyze completed pilot CDS annotations using AMRFinderPlus with plus genes."""
import csv, json, os, subprocess, time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
ROOT=Path(__file__).resolve().parents[1]; S=ROOT/'genome_processing'; E=S/'env_amr'; DB=S/'db/amrfinder/latest'
env=os.environ.copy();env['PATH']=str(E/'bin')+os.pathsep+env['PATH']
with (S/'pilot_selection.tsv').open() as f: rows=list(csv.DictReader(f,delimiter='\t'))
with (S/'kleborate_pilot/klebsiella_pneumo_complex_output.txt').open() as f: species={r['strain']:r['enterobacterales__species__species'] for r in csv.DictReader(f,delimiter='\t')}
assert set(species)=={r['sample_id'] for r in rows},'Kleborate pilot results incomplete or other species output needs review'
if not DB.exists(): raise SystemExit('AMRFinder database missing')
def run(row):
 sid=row['sample_id']; p=S/'pilot'/sid; deadline=time.monotonic()+7200
 while not (p/'status.json').exists():
  if time.monotonic()>deadline: return {'sample_id':sid,'status':'annotation_timeout'}
  time.sleep(5)
 annot=json.loads((p/'status.json').read_text()); result={'sample_id':sid,'species':species[sid],'status':'not_run'}
 if annot['annotation']!='success': result['status']='annotation_error'
 else:
  sp=species[sid].lower(); iskpsc=any(x in sp for x in ['pneumoniae','variicola','quasipneumoniae','quasivariicola','africana'])
  cmd=[E/'bin/amrfinder','-n',row['genome_path'],'-p',p/'prokka/annotation.faa','-g',p/'prokka/annotation.gff','--annotation_format','prokka','--database',DB,'--plus','--threads','2','-o',p/'amrfinder.tsv']
  if iskpsc: cmd+=['-O','Klebsiella_pneumoniae']
  result['organism']='Klebsiella_pneumoniae' if iskpsc else 'not_assigned';start=time.time()
  with (p/'amrfinder.log').open('w') as f: proc=subprocess.run(['/usr/bin/time','-v',*map(str,cmd)],stdout=f,stderr=subprocess.STDOUT,env=env)
  result['seconds']=round(time.time()-start,2);result['exit_code']=proc.returncode;result['status']='success' if proc.returncode==0 and (p/'amrfinder.tsv').exists() else 'error'
 (p/'amr_status.json').write_text(json.dumps(result,indent=2)+'\n');return result
with ThreadPoolExecutor(max_workers=4) as pool: results=list(pool.map(run,rows))
fields=sorted({k for row in results for k in row})
with (S/'pilot_amr_status.tsv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(results)
