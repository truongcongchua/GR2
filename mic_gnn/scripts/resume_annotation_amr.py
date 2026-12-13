#!/usr/bin/env python3
"""Reproducible full-cohort CDS and AMRFinder calls; QC eligibility remains pending."""
import concurrent.futures,csv,hashlib,json,os,subprocess,time,shutil,fcntl
from pathlib import Path
R=Path(__file__).resolve().parents[1];S=R/'genome_processing';OUT=S/'annotation_amr';OUT.mkdir(exist_ok=True)
lock=(S/'annotation_amr_resume.lock').open('w')
try: fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
except BlockingIOError: raise SystemExit('Another annotation resume is already running')
ARCHIVE=S/'annotation_amr_interrupted';ARCHIVE.mkdir(exist_ok=True)
core=S/'env_core'; amr=S/'env_amr';db=S/'db/amrfinder/2026-08-07.1'
with (S/'assembly_metrics.tsv').open() as f: samples=list(csv.DictReader(f,delimiter='\t'))
with (S/'species_qc/species_and_qc.tsv').open() as f: species={r['strain']:r for r in csv.DictReader(f,delimiter='\t')}
if set(species)!={r['sample_id'] for r in samples}:raise SystemExit('Species QC must cover manifest exactly')
print(f'Selected {len(samples)} genomes from original assembly inventory; running 4 CPU workers, 2 threads each.', flush=True)
if not db.is_dir():raise SystemExit('Pinned AMRFinder database unavailable')
roots={'amrfinder_db':db,'kleborate_package':S/'env_kleborate/lib/python3.15/site-packages/kleborate','prokka_db':core/'db'}
with (S/'database_sha256.tsv').open() as f:
 for r in csv.DictReader(f,delimiter='\t'):
  path=roots[r['source']]/r['relative_path']; h=hashlib.sha256()
  if not path.is_file() or path.stat().st_size!=int(r['size_bytes']):raise SystemExit('Database file missing or size changed: '+str(path))
  with path.open('rb') as source:
   for block in iter(lambda:source.read(1048576),b''):h.update(block)
  if h.hexdigest()!=r['sha256']:raise SystemExit('Database checksum changed: '+str(path))

def run(row):
 sid=row['sample_id'];p=OUT/sid;sf=p/'status.json'
 if sf.exists():
  try: existing=json.loads(sf.read_text())
  except (OSError,ValueError): existing={}
  required=[p/'amrfinder.tsv',p/'prokka/annotation.faa',p/'prokka/annotation.ffn',p/'prokka/annotation.gff']
  if existing.get('sample_id')==sid and existing.get('input_sha256')==row['expected_sha256'] and existing.get('annotation')=='success' and existing.get('amrfinder')=='success' and all(x.is_file() and x.stat().st_size for x in required): return existing
 if p.exists():
  backup=ARCHIVE/(sid+'_'+time.strftime('%Y%m%d_%H%M%S'))
  if backup.exists(): raise RuntimeError('Backup already exists: '+str(backup))
  shutil.move(str(p),str(backup))
  print(f'{sid}: preserved incomplete prior run at {backup}',flush=True)
 p.mkdir(exist_ok=False);sf=p/'status.json'
 result={'sample_id':sid,'input_sha256':row['expected_sha256'],'annotation':'not_run','amrfinder':'not_run','eligibility':'pending'}
 def finish():
  tmp=sf.with_suffix('.tmp');tmp.write_text(json.dumps(result,indent=2)+'\n');tmp.replace(sf);print(f'{sid}: annotation={result["annotation"]} amrfinder={result["amrfinder"]}',flush=True);return result
 def execute(name,cmd,bindir):
  env=os.environ.copy();env['PATH']=str(bindir)+os.pathsep+env['PATH'];t=time.time()
  with (p/(name+'.log')).open('w') as f:x=subprocess.run(['/usr/bin/time','-v',*map(str,cmd)],stdout=f,stderr=subprocess.STDOUT,env=env)
  result[name+'_exit_code']=x.returncode;result[name+'_seconds']=round(time.time()-t,2);return x.returncode==0
 try:
  path=Path(row['genome_path']);h=hashlib.sha256()
  with path.open('rb') as f:
   for block in iter(lambda:f.read(1048576),b''):h.update(block)
  if h.hexdigest()!=row['expected_sha256']:result['error']='sha256_mismatch';return finish()
  sp=species[sid];result['species']=sp['enterobacterales__species__species'];result['species_match']=sp['enterobacterales__species__species_match'];result['qc_warnings']=sp['general__contig_stats__QC_warnings']
  d=p/'prokka'
  if d.exists():result['error']='prior_incomplete_prokka_requires_review';return finish()
  cmd=[core/'bin/prokka','--noanno','--outdir',d,'--prefix','annotation','--locustag','GENOME','--cpus','2','--kingdom','Bacteria',path]
  ok=execute('prokka',cmd,core/'bin');result['annotation']='success' if ok and all((d/('annotation.'+e)).is_file() for e in ('faa','ffn','gff')) else 'error'
  if result['annotation']!='success':return finish()
  supported=('pneumoniae','variicola','quasipneumoniae','quasivariicola','africana')
  strong=result['species_match']=='strong';iskpsc=strong and result['species'].lower().startswith('klebsiella ') and any(x in result['species'].lower() for x in supported)
  cmd=[amr/'bin/amrfinder','-n',path,'-p',d/'annotation.faa','-g',d/'annotation.gff','--annotation_format','prokka','--database',db,'--plus','--threads','2','-o',p/'amrfinder.tsv']
  if iskpsc:cmd+=['-O','Klebsiella_pneumoniae']
  result['amrfinder_organism']='Klebsiella_pneumoniae' if iskpsc else 'not_assigned'
  ok=execute('amrfinder',cmd,amr/'bin');result['amrfinder']='success' if ok and (p/'amrfinder.tsv').is_file() else 'error'
 except Exception as e:result['error']=type(e).__name__+': '+str(e)
 return finish()
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
 results=list(pool.map(run,samples))
fields=sorted({k for r in results for k in r})
with (OUT/'summary.tsv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(results)
