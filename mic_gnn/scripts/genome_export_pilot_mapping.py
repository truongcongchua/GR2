#!/usr/bin/env python3
"""Export protein/CDS to contig coordinates for successfully annotated pilot genomes."""
import csv,json
from pathlib import Path
root=Path(__file__).resolve().parents[1]/'genome_processing'
with (root/'pilot_selection.tsv').open() as f: samples=list(csv.DictReader(f,delimiter='\t'))
with (root/'pilot_protein_coordinates.tsv').open('w',newline='') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['sample_id','protein_id','contig_id','start','end','strand','gff','faa','ffn'])
 for row in samples:
  sid=row['sample_id'];p=root/'pilot'/sid
  if not (p/'status.json').exists() or json.loads((p/'status.json').read_text())['annotation']!='success':continue
  gff=p/'prokka/annotation.gff';faa=p/'prokka/annotation.faa';ffn=p/'prokka/annotation.ffn'
  with gff.open() as g:
   for line in g:
    if line.startswith('##FASTA'):break
    if line.startswith('#'):continue
    z=line.rstrip('\n').split('\t')
    if len(z)!=9 or z[2]!='CDS':continue
    attrs=dict(x.split('=',1) for x in z[8].split(';') if '=' in x)
    w.writerow([sid,attrs['ID'],z[0],z[3],z[4],z[6],str(gff),str(faa),str(ffn)])
