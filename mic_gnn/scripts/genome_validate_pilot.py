#!/usr/bin/env python3
"""Check annotation identifiers, AMR coordinates, and flag edge/partial hits."""
import csv,json
from pathlib import Path
R=Path(__file__).resolve().parents[1];S=R/'genome_processing'
with (S/'pilot_selection.tsv').open() as f: samples=list(csv.DictReader(f,delimiter='\t'))
summary=[]; calls=[]
for row in samples:
 sid=row['sample_id'];p=S/'pilot'/sid; rec={'sample_id':sid,'status':'not_run'}
 try:
  a=json.loads((p/'status.json').read_text());b=json.loads((p/'amr_status.json').read_text())
  if a['annotation']!='success' or b['status']!='success': raise ValueError('annotation or AMRFinder failed')
  faa=p/'prokka/annotation.faa';gff=p/'prokka/annotation.gff';counts={}
  ids=[]
  with faa.open() as f:
   for line in f:
    if line.startswith('>'):ids.append(line[1:].split()[0])
  cds={};contigs={};seqid=None
  with gff.open() as f:
   for line in f:
    if line.startswith('##sequence-region '):
     z=line.split();contigs[z[1]]=int(z[3])
    if line.startswith('##FASTA'):break
    if line.startswith('#'):continue
    fields=line.rstrip('\n').split('\t')
    if len(fields)!=9 or fields[2]!='CDS':continue
    attrs=dict(x.split('=',1) for x in fields[8].split(';') if '=' in x)
    gene=attrs['ID'];cds[gene]=(fields[0],int(fields[3]),int(fields[4]),fields[6])
  if len(ids)!=len(set(ids)) or len(ids)!=len(cds) or set(ids)!=set(cds):raise ValueError('protein and CDS identifiers mismatch')
  with (p/'amrfinder.tsv').open() as f: hits=list(csv.DictReader(f,delimiter='\t'))
  for h in hits:
   contig=h['Contig id'];start=h['Start'];stop=h['Stop'];protein=h['Protein id']; flags=[]
   if contig not in contigs or not start.isdigit() or not stop.isdigit(): flags.append('missing_coordinate')
   else:
    start=int(start);stop=int(stop)
    if min(start,stop)<1 or max(start,stop)>contigs[contig]:flags.append('invalid_coordinate')
    elif min(min(start,stop)-1,contigs[contig]-max(start,stop))<=30:flags.append('within_30bp_contig_end')
   if protein not in ('NA','-','') and protein not in cds:flags.append('protein_id_not_in_prokka')
   elif protein in cds and isinstance(start,int) and isinstance(stop,int):
    ref=cds[protein]
    if contig!=ref[0] or min(start,stop)!=ref[1] or max(start,stop)!=ref[2]:flags.append('protein_coordinate_differs_from_cds')
   try:
    if float(h['% Coverage of reference'])<90:flags.append('coverage_lt_90_percent')
   except ValueError:flags.append('coverage_unavailable')
   try:
    if float(h['% Identity to reference'])<90:flags.append('identity_lt_90_percent')
   except ValueError:flags.append('identity_unavailable')
   calls.append({'sample_id':sid,'element':h['Element symbol'],'type':h['Type'],'method':h['Method'],'protein_id':protein,'contig':contig,'start':h['Start'],'stop':h['Stop'],'reference_coverage':h['% Coverage of reference'],'reference_identity':h['% Identity to reference'],'reference_accession':h['Closest reference accession'],'review_flags':';'.join(flags)})
   for flag in flags:counts[flag]=counts.get(flag,0)+1
  rec.update(status='success',protein_count=len(ids),cds_count=len(cds),amr_plus_hit_count=len(hits),flags=json.dumps(counts,sort_keys=True))
 except (OSError,ValueError,KeyError,json.JSONDecodeError) as e: rec.update(status='error_or_incomplete',error=str(e))
 summary.append(rec)
def write(path,records,fields):
 with path.open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(records)
write(S/'pilot_validation.tsv',summary,['sample_id','status','protein_count','cds_count','amr_plus_hit_count','flags','error'])
write(S/'pilot_call_review.tsv',calls,['sample_id','element','type','method','protein_id','contig','start','stop','reference_coverage','reference_identity','reference_accession','review_flags'])
print(json.dumps({'samples':len(summary),'passed':sum(x['status']=='success' for x in summary),'incomplete':sum(x['status']!='success' for x in summary),'calls':len(calls)},indent=2))
