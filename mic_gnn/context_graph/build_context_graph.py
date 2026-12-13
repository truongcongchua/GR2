"""Gene-context graph (G1): edges join genes that are neighbours on the same contig.

Nodes are the physical protein records of one isolate, in the same order as
shared_encoder/<inputs>/samples/<id>.pt (and therefore protein_graphs.pt).
No family, STRING ID, allele or label is used, so the graph does not depend on
the split. Only train/validation samples listed in the shared-encoder inputs
are built; no test inventory is read.
"""
import argparse
import csv
import gzip
import hashlib
import json
import math
import sys
from multiprocessing import Pool
from pathlib import Path

import torch

ROOT = Path(__file__).resolve().parents[2]
csv.field_size_limit(sys.maxsize)
EDGE_FEATURES = ['rank_distance/k', 'log1p(gap_bp)/log(1e4)', 'same_strand', 'source_upstream_of_destination']
NODE_FEATURES = ['left_context/k', 'right_context/k']


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(4 << 20), b''):
            h.update(block)
    return h.hexdigest()


def build_sample(args):
    sid, inventory, order, k = args
    rows = {}
    with gzip.open(inventory / 'samples' / (sid + '.tsv.gz'), 'rt', newline='') as f:
        for r in csv.DictReader(f, delimiter='\t'):
            rows[r['protein_id']] = (r['contig'], int(r['start_1based']), int(r['end_1based']), r['strand'])
    if set(rows) != set(order) or len(rows) != len(order):
        raise ValueError(f'{sid}: inventory and shared-encoder protein IDs differ')
    position = {pid: i for i, pid in enumerate(order)}
    by_contig = {}
    for pid, (contig, start, end, strand) in rows.items():
        by_contig.setdefault(contig, []).append((start, end, strand, position[pid]))
    src, dst, attr = [], [], []
    ctx = torch.zeros(len(order), 2)
    for genes in by_contig.values():
        genes.sort()
        n = len(genes)
        for i, (start, end, strand, node) in enumerate(genes):
            ctx[node, 0] = min(i, k) / k
            ctx[node, 1] = min(n-1-i, k) / k
            for j in range(i+1, min(n, i+k+1)):
                s2, e2, strand2, node2 = genes[j]
                gap = max(s2-end-1, 0)
                same = float(strand == strand2)
                features = [(j-i)/k, math.log1p(gap)/math.log(1e4), same]
                # Edge i -> j: source i lies upstream of destination j (1); reverse edge: 0.
                src += [node, node2]; dst += [node2, node]
                attr += [features+[1.], features+[0.]]
    edge_index = torch.tensor([src, dst], dtype=torch.int32)
    return sid, {'edge_index': edge_index, 'edge_attr': torch.tensor(attr, dtype=torch.float32).reshape(-1, 4), 'ctx': ctx,
                 'n_contigs': len(by_contig)}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--inputs', type=Path, default=ROOT / 'mic_gnn/shared_encoder/exploratory_seed42')
    p.add_argument('--inventory', type=Path, default=ROOT / 'mic_gnn/protein_inventory/inventory_v1')
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('-k', type=int, default=3, help='neighbours on each side')
    p.add_argument('--workers', type=int, default=8)
    a = p.parse_args()
    if a.output.exists():
        raise SystemExit('output exists; use a new directory')
    graphs = torch.load(a.inputs / 'protein_graphs.pt', weights_only=True, map_location='cpu')['graphs']
    splits = {s: g['split'] for s, g in graphs.items()}
    if 'test' in splits.values():
        raise SystemExit('test samples present in inputs')
    jobs = []
    for sid in sorted(graphs):
        order = torch.load(a.inputs / 'samples' / (sid + '.pt'), weights_only=True, map_location='cpu')['protein_ids']
        if len(order) != len(graphs[sid]['family']):
            raise ValueError(f'{sid}: protein count differs from protein_graphs.pt')
        jobs.append((sid, a.inventory, order, a.k))
    out = {}
    with Pool(a.workers) as pool:
        for i, (sid, g) in enumerate(pool.imap_unordered(build_sample, jobs, chunksize=4)):
            out[sid] = g
            if (i+1) % 100 == 0:
                print('built', i+1, '/', len(jobs), flush=True)
    a.output.mkdir(parents=True)
    torch.save({'graphs': out, 'k': a.k, 'edge_features': EDGE_FEATURES, 'node_features': NODE_FEATURES, 'splits': splits},
               a.output / 'context_graphs.pt')
    edges = [g['edge_index'].shape[1] for g in out.values()]
    meta = {'samples': len(out), 'k': a.k, 'edge_features': EDGE_FEATURES, 'node_features': NODE_FEATURES,
            'directed_edges_per_sample': {'min': min(edges), 'median': sorted(edges)[len(edges)//2], 'max': max(edges)},
            'scope': 'train and validation only; no label, family, STRING or split information used to choose edges',
            'sources': {'protein_graphs.pt': digest(a.inputs / 'protein_graphs.pt'), 'builder': digest(Path(__file__))}}
    (a.output / 'metadata.json').write_text(json.dumps(meta, indent=2)+'\n')
    print(json.dumps(meta, indent=2))


if __name__ == '__main__':
    main()
