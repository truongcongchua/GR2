#!/usr/bin/env python3
"""Run Prokka then AMRFinderPlus on selected pilot assemblies with explicit status."""
import csv, json, os, subprocess, time, concurrent.futures, sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
S=ROOT/'genome_processing'; ENV=S/'env_core'; AMR_ENV=S/'env_amr'; DB=S/'db/amrfinder/latest'
env=os.environ.copy(); env['PATH']=str(ENV/'bin')+os.pathsep+env['PATH']
with (S/'pilot_selection.tsv').open() as f: rows=list(csv.DictReader(f,delimiter='\t'))
annotation_only = '--annotation-only' in sys.argv
species={}
if not annotation_only:
 with (S/'kleborate_pilot/klebsiella_pneumo_complex_output.txt').open() as f: species={r['strain']:r['enterobacterales__species__species'] for r in csv.DictReader(f,delimiter='\t')}
 if not DB.exists(): raise SystemExit('AMRFinder database missing')

def run(row):
 sid=row['sample_id']; p=S/'pilot'/sid;p.mkdir(parents=True,exist_ok=True)
 status={'sample_id':sid,'genome_path':row['genome_path'],'species':species.get(sid,''),'annotation':'not_run','amrfinder':'not_run'}
 def call(name,cmd,run_env=env):
  start=time.time()
  with (p/(name+'.log')).open('w') as log:
   result=subprocess.run(['/usr/bin/time','-v',*map(str,cmd)],stdout=log,stderr=subprocess.STDOUT,env=run_env)
  status[name+'_seconds']=round(time.time()-start,2);status[name+'_exit_code']=result.returncode
  return result.returncode==0
 annot=p/'prokka'; prefix='annotation'
 cmd=[ENV/'bin/prokka','--noanno','--outdir',annot,'--prefix',prefix,'--locustag','PILOT','--cpus','2','--kingdom','Bacteria',row['genome_path']]
 prior=p/'status.json'
 if prior.exists():
  previous=json.loads(prior.read_text())
 else: previous={}
 if previous.get('annotation')=='success' and all((annot/(prefix+'.'+ext)).is_file() for ext in ('faa','ffn','gff')):
  status.update(previous); status['species']=species.get(sid,'')
 else:
  ok=call('prokka',cmd); status['annotation']='success' if ok and all((annot/(prefix+'.'+ext)).is_file() for ext in ('faa','ffn','gff')) else 'error'
 if status['annotation']=='success' and not annotation_only:
  # Organism-dependent point mutation calls require a supported species call.
  spec=status['species'].lower(); is_kpsc=any(x in spec for x in ('pneumoniae','variicola','quasipneumoniae','quasivariicola','africana'))
  cmd=[AMR_ENV/'bin/amrfinder','-n',row['genome_path'],'-p',annot/'annotation.faa','-g',annot/'annotation.gff','--annotation_format','prokka','--database',DB,'--plus','--threads','2','-o',p/'amrfinder.tsv']
  if is_kpsc: cmd+=['-O','Klebsiella_pneumoniae']
  status['amrfinder_organism']='Klebsiella_pneumoniae' if is_kpsc else 'not_assigned'
  amr_env=env.copy(); amr_env['PATH']=str(AMR_ENV/'bin')+os.pathsep+amr_env['PATH']
  ok=call('amrfinder',cmd,amr_env);status['amrfinder']='success' if ok and (p/'amrfinder.tsv').is_file() else 'error'
 (p/'status.json').write_text(json.dumps(status,indent=2)+'\n')
 return status

with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
 results=list(pool.map(run,rows))
fields=sorted({k for row in results for k in row})
with (S/'pilot_status.tsv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(results)
