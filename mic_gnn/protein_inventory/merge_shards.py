#!/usr/bin/env python3
"""Combine completed disjoint inventory shards after checking cohort coverage."""
import collections,csv,json,shutil,sys
from pathlib import Path
from build_inventory import QC,rows,sha
root=Path(__file__).resolve().parent
shards=root/'shards'; out=root/'inventory_v1'
parts=sorted(shards.glob('part[0-9]'))
if len(parts)!=8: raise ValueError('expected eight shards')
metadata=[json.loads((p/'metadata.json').read_text()) for p in parts]
cohort={r['sample_id'] for r in rows(QC) if r['genome_eligible']=='true'}
manifest=[r for p in parts for r in rows(p/'manifest.tsv')]
ids=[r['sample_id'] for r in manifest]
if len(ids)!=len(set(ids)) or set(ids)!=cohort: raise ValueError('duplicate or missing cohort samples')
for m in metadata:
    if m['qc_sha256']!=sha(QC): raise ValueError('QC changed across shards')
for m in metadata[1:]:
    for key in ('variant_provenance_sha256','variant_events_sha256','references_sha256'):
        if m[key]!=metadata[0][key]: raise ValueError('variant inputs differ across shards')
out.mkdir(exist_ok=False); (out/'samples').mkdir()
for r in manifest:
    src=Path(r['output']); dst=out/'samples'/src.name
    shutil.move(src,dst); r['output']=str(dst)
with (out/'manifest.tsv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=sorted(set().union(*(r.keys() for r in manifest))),delimiter='\t',lineterminator='\n'); w.writeheader();w.writerows(sorted(manifest,key=lambda x:x['sample_id']))
totals=collections.Counter()
for m in metadata: totals.update(m['counts'])
m=metadata[0];m['samples']=len(ids);m['counts']=dict(totals);m['build_shards']=len(parts)
(out/'metadata.json').write_text(json.dumps(m,indent=2,ensure_ascii=False)+'\n')
print(json.dumps(m,indent=2,ensure_ascii=False))
