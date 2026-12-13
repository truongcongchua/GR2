#!/usr/bin/env python3
"""Side-by-side pilot Omp results; do not treat different databases as identical."""
import csv,json
from pathlib import Path
S=Path(__file__).resolve().parents[1]/'genome_processing'
with (S/'kleborate_pilot/klebsiella_pneumo_complex_output.txt').open() as f: rows=list(csv.DictReader(f,delimiter='\t'))
with (S/'pilot_porin_comparison.tsv').open('w',newline='') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['sample_id','kleborate_omp_summary','amrfinder_status','amrfinder_omp_calls','review'])
 for r in rows:
  sid=r['strain'];p=S/'pilot'/sid;state=p/'amr_status.json'
  if not state.exists():w.writerow([sid,r['klebsiella_pneumo_complex__amr__Omp_mutations'],'not_completed','','pending']);continue
  status=json.loads(state.read_text())['status'];hits=[]
  if status=='success':
   with (p/'amrfinder.tsv').open() as fp:
    for h in csv.DictReader(fp,delimiter='\t'):
     if h['Element symbol'].lower().startswith(('ompk35','ompk36')):hits.append(h['Element symbol']+'|'+h['Method']+'|'+h['Contig id']+':'+h['Start']+'-'+h['Stop'])
  kleb=r['klebsiella_pneumo_complex__amr__Omp_mutations'];review='review_definitions_and_coverage' if (bool(hits)!=(kleb!='-')) else 'compare_variant_definitions'
  w.writerow([sid,kleb,status,';'.join(hits),review if status=='success' else 'run_failed'])
