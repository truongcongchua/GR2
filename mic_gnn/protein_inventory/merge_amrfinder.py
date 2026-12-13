#!/usr/bin/env python3
import collections,csv,json
from pathlib import Path
from build_inventory import QC,rows,sha
root=Path(__file__).resolve().parent; parts=sorted((root/'amr_shards').glob('part[0-9]')); out=root/'inventory_v1'
if len(parts)!=8: raise ValueError('expected eight completed shards')
metas=[json.loads((p/'amrfinder_link_metadata.json').read_text()) for p in parts]
if any(m['qc_sha256']!=sha(QC) for m in metas): raise ValueError('QC changed')
sources=[r for p in parts for r in rows(p/'amrfinder_link_sources.tsv')]
expected={r['sample_id'] for r in rows(QC) if r['genome_eligible']=='true'}; ids=[r['sample_id'] for r in sources]
missing=sum(m['counts'].get('missing_source_sample',0) for m in metas)
if missing or len(set(ids))!=len(ids) or set(ids)!=expected: raise ValueError('missing/duplicate AMRFinder source samples')
for name in ('amrfinder_link_sources.tsv','amrfinder_exact_links.tsv'):
    sourcefiles=[p/name for p in parts]
    with (out/name).open('x',newline='') as f:
        writer=None
        for source in sourcefiles:
            with source.open(newline='') as g:
                reader=csv.DictReader(g,delimiter='\t')
                if writer is None:
                    writer=csv.DictWriter(f,fieldnames=reader.fieldnames,delimiter='\t',lineterminator='\n');writer.writeheader()
                elif reader.fieldnames != writer.fieldnames: raise ValueError('inconsistent schema')
                writer.writerows(reader)
counts=collections.Counter()
for m in metas: counts.update(m['counts'])
meta=metas[0];meta['counts']=dict(counts);meta['samples']=len(ids);meta['shards']=len(parts)
(out/'amrfinder_link_metadata.json').write_text(json.dumps(meta,indent=2)+'\n')
print(json.dumps(meta,indent=2))
