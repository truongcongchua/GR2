#!/usr/bin/env python3
"""Make provisional transitive clusters from complete Mash dist output."""
import csv,json
from collections import Counter
from pathlib import Path
root=Path(__file__).resolve().parents[1]/'genome_processing'
with (root/'assembly_metrics.tsv').open() as f: ids=[r['sample_id'] for r in csv.DictReader(f,delimiter='\t') if r['status']=='measured' and r['hash_match']=='true']
parent={x:x for x in ids}
def find(x):
 while parent[x]!=x:
  parent[x]=parent[parent[x]]; x=parent[x]
 return x
pairs=set(); seen=set()
with (root/'mash_pairs_le_0.001.tsv').open() as f:
 for line in f:
  a,b,d,p,shared=line.rstrip('\n').split('\t');a=Path(a).stem;b=Path(b).stem
  if a not in parent or b not in parent: raise ValueError('unknown sample')
  if a==b: seen.add(a);continue
  if float(d)>0.001: raise ValueError('distance above limit')
  a,b=sorted((a,b));pairs.add((a,b));x,y=find(a),find(b)
  if x!=y: parent[max(x,y)]=min(x,y)
if seen!=set(ids): raise ValueError('Missing self distances; Mash output may be incomplete')
groups={x:find(x) for x in ids}; sizes=Counter(groups.values())
with (root/'mash_provisional_groups.tsv').open('w',newline='') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['sample_id','group_id','group_size','method','threshold'])
 for x in ids: w.writerow([x,groups[x],sizes[groups[x]],'mash_k21_s10000_single_linkage','0.001'])
(root/'mash_summary.json').write_text(json.dumps({'samples':len(ids),'unique_pairs_within_threshold':len(pairs),'groups':len(sizes),'groups_with_multiple_samples':sum(n>1 for n in sizes.values()),'samples_in_multisample_groups':sum(n for n in sizes.values() if n>1),'largest_group':max(sizes.values()),'threshold':0.001,'warning':'Mash estimate, transitive single-linkage and provisional threshold; confirm borderline pairs and QC before final split.'},indent=2)+'\n')
