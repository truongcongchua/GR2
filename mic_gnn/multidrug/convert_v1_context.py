"""Convert the G1 v1 gene-context graph (context_graph/k3_seed42: every protein is a node, k=3 neighbours on the
same contig) into the multidrug context format (nodes / node_feat / edge_index / edge_attr / labels), so that G1 v1
can be re-run on all 20 drugs with the same encoder, split, head and budget as G1 v2. No labels are read.

  python convert_v1_context.py --v1 ../context_graph/k3_seed42 --inputs ../shared_encoder/exploratory_seed42 --output ctx_v1_k3_seed42
"""
import argparse, hashlib, json
from pathlib import Path
import torch


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--v1', type=Path, required=True)
    p.add_argument('--inputs', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args()
    if a.output.exists():
        raise SystemExit('output directory must be new')
    v1 = torch.load(a.v1 / 'context_graphs.pt', weights_only=True, map_location='cpu')
    proteins = torch.load(a.inputs / 'protein_graphs.pt', weights_only=True, map_location='cpu')['graphs']
    out, splits = {}, {}
    for sid, g in v1['graphs'].items():
        n = len(proteins[sid]['family'])
        if g['ctx'].shape[0] != n or g.get('n_proteins', n) != n:
            raise ValueError(f'{sid}: v1 graph has {g["ctx"].shape[0]} nodes, protein graph has {n}')
        ei = g['edge_index']
        if ei.numel() and (ei.min() < 0 or ei.max() >= n):
            raise ValueError(f'{sid}: edge index out of range')
        out[sid] = {'nodes': torch.arange(n, dtype=torch.int32), 'node_feat': g['ctx'].to(torch.float16),
                    'edge_index': ei.to(torch.int32), 'edge_attr': g['edge_attr'].float(), 'labels': [''] * n}
        splits[sid] = proteins[sid]['split']
    if any(s == 'test' for s in splits.values()):
        raise ValueError('test isolates present')
    a.output.mkdir(parents=True)
    torch.save({'k': v1['k'], 'edge_features': v1['edge_features'], 'node_features': v1['node_features'], 'splits': splits,
                'graphs': out}, a.output / 'context_graphs.pt')
    meta = {'source': str(a.v1.resolve()), 'source_metadata_sha256': hashlib.sha256((a.v1 / 'metadata.json').read_bytes()).hexdigest(),
            'samples': len(out), 'k': v1['k'], 'node_features': v1['node_features'], 'edge_features': v1['edge_features'],
            'note': 'G1 v1 graph (all proteins are nodes) in multidrug format; use with configs v1_*'}
    (a.output / 'metadata.json').write_text(json.dumps(meta, indent=2) + '\n')
    print('converted', len(out), 'isolates;', sum(len(g['nodes']) for g in out.values()) / len(out), 'nodes/isolate')


if __name__ == '__main__':
    main()
