#!/usr/bin/env python3
"""Find identical sets of oriented contig sequences independent of FASTA headers/order."""
import csv, hashlib, json
from collections import defaultdict
from pathlib import Path
root=Path(__file__).resolve().parents[1]
with (root/'genome_processing/assembly_metrics.tsv').open(newline='') as f: rows=list(csv.DictReader(f,delimiter='\t'))
groups=defaultdict(list)
for row in rows:
    if row['status']!='measured' or row['hash_match']!='true': continue
    data=Path(row['genome_path']).read_bytes()
    if hashlib.sha256(data).hexdigest()!=row['expected_sha256']: raise RuntimeError('Genome changed: '+row['sample_id'])
    contigs=[]
    for part in data.split(b'>')[1:]:
        seq=part.partition(b'\n')[2].translate(None,b' \t\r\n\v\f').upper()
        contigs.append(hashlib.sha256(seq).hexdigest())
    key=hashlib.sha256(('\n'.join(sorted(contigs))).encode()).hexdigest()
    groups[key].append(row['sample_id'])
with (root/'genome_processing/identical_contig_sets.tsv').open('w',newline='') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['contig_set_sha256','sample_id','group_size'])
    for key,ids in sorted(groups.items()):
        if len(ids)>1:
            for sid in sorted(ids): w.writerow([key,sid,len(ids)])
print(json.dumps({'genomes':sum(map(len,groups.values())),'duplicate_groups':sum(len(x)>1 for x in groups.values()),'genomes_in_duplicate_groups':sum(len(x) for x in groups.values() if len(x)>1)}))
