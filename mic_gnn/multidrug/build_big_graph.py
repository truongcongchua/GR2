"""Shared ("big") gene-context graph: one fixed node set for every isolate, each isolate switches part of it on.

Nodes are gene families (shared id = family id of protein_graphs.pt; family 0 = "not assigned" placeholder, dropped)
plus AMRFinder point-mutation nodes `pm:` (ids from runs/rank_mi/node_names.json, read from the raw *_amr.txt).
Per isolate (fold independent, no labels):
  node_family  family id of each active family node (copies of one family merged into one node)
  protein_node node index of each protein (-1 = family 0, not in the graph)
  copies       number of proteins merged into the node (the model uses log1p)
  flags        AMRFinder class / MGE flags of the node = max over its copies (from the G1 v2 subgraph node features,
               without the 2 position features; proteins outside the v2 subgraph have no flag)
  edge_index   directed family-level edges: two families are linked in THIS isolate only if two of their proteins are
               adjacent on a contig (<= k=3 genes, from context_graph/k3_seed42); edges between copies of one family
               are dropped. Duplicate (a,b) pairs keep the closest occurrence and get a count.
  edge_attr    [rank_distance/k, log1p(gap)/log(1e4), same_strand, source_upstream, log1p(n_adjacent_pairs)]
  pm           point-mutation node ids carried by the isolate (isolated nodes, no edges)
Which families are in the node set (all / prior T1-T3 / random) and the train edge list are chosen per fold at training
time (train_big.py); this file only stores what each genome contains.

  python mic_gnn/multidrug/build_big_graph.py --output mic_gnn/multidrug/big_graph_k3
"""
import argparse, csv, hashlib, json
from pathlib import Path
import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[2]
AMR_TXT = Path('/media/data3/users/huydd/amrfinder_result_rawdata/result-txt')
EDGE_FEATURES = ['rank_distance/k', 'log1p(gap_bp)/log(1e4)', 'same_strand', 'source_upstream_of_destination', 'log1p(n_adjacent_pairs)']


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def point_calls(sid):
    with open(AMR_TXT / f'{sid}_amr.txt') as f:
        return {r['Element symbol'] for r in csv.DictReader(f, delimiter='\t') if r['Subtype'].startswith('POINT')}


def isolate_graph(fam, k3, v2, flag_cols, pidx, sid):
    fam = fam.astype(np.int64)
    valid = fam > 0
    node_family, inv = np.unique(fam[valid], return_inverse=True)
    protein_node = np.full(len(fam), -1, dtype=np.int64); protein_node[valid] = inv
    copies = np.bincount(inv, minlength=len(node_family)).astype(np.float32)
    flags = np.zeros((len(node_family), len(flag_cols)), dtype=np.float32)
    vn = v2['nodes'].long().numpy(); vf = v2['node_feat'].float().numpy()[:, flag_cols]
    keep = protein_node[vn] >= 0
    np.maximum.at(flags, protein_node[vn[keep]], vf[keep])
    ei = k3['edge_index'].long().numpy(); ea = k3['edge_attr'].float().numpy()
    a, b = protein_node[ei[0]], protein_node[ei[1]]
    m = (a >= 0) & (b >= 0) & (a != b)
    a, b, ea = a[m], b[m], ea[m]
    key = a*len(node_family) + b
    order = np.lexsort((ea[:, 1], ea[:, 0], key))           # per (a,b): smallest rank distance, then smallest gap first
    key, a, b, ea = key[order], a[order], b[order], ea[order]
    first = np.ones(len(key), dtype=bool); first[1:] = key[1:] != key[:-1]
    count = np.diff(np.append(np.flatnonzero(first), len(key)))
    edge_index = np.stack((a[first], b[first]))
    edge_attr = np.concatenate((ea[first], np.log1p(count)[:, None]), 1).astype(np.float32)
    pm = sorted(pidx[n] for n in point_calls(sid) if n in pidx)
    return {'node_family': torch.from_numpy(node_family), 'protein_node': torch.from_numpy(protein_node),
            'copies': torch.from_numpy(copies), 'flags': torch.from_numpy(flags),
            'edge_index': torch.from_numpy(edge_index), 'edge_attr': torch.from_numpy(edge_attr),
            'pm': torch.tensor(pm, dtype=torch.long)}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--inputs', type=Path, default=ROOT / 'mic_gnn/shared_encoder/exploratory_seed42')
    p.add_argument('--k3', type=Path, default=ROOT / 'mic_gnn/context_graph/k3_seed42/context_graphs.pt')
    p.add_argument('--v2', type=Path, default=ROOT / 'mic_gnn/multidrug/ctx_r5_seed42/context_graphs.pt')
    p.add_argument('--node-names', type=Path, default=ROOT / 'mic_gnn/multidrug/runs/rank_mi/node_names.json')
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args()
    if a.output.exists():
        raise SystemExit('output exists; use a new directory')
    G = torch.load(a.inputs / 'protein_graphs.pt', weights_only=True, map_location='cpu')['graphs']
    K3 = torch.load(a.k3, weights_only=True, map_location='cpu')
    V2 = torch.load(a.v2, weights_only=True, map_location='cpu')
    names = json.loads(a.node_names.read_text()); F = names['n_families']
    pidx = {n[3:]: i for i, n in enumerate(names['names']) if n.startswith('pm:')}
    nf = V2['node_features']; flag_cols = [i for i, n in enumerate(nf) if not n.startswith(('left_context', 'right_context'))]
    out = {}
    for i, sid in enumerate(sorted(G)):
        if G[sid]['split'] == 'test':
            raise ValueError('test isolate in inputs')
        if len(K3['graphs'][sid]['ctx']) != len(G[sid]['family']):
            raise ValueError(f'{sid}: protein order differs between k3 graph and protein_graphs')
        out[sid] = isolate_graph(G[sid]['family'].numpy(), K3['graphs'][sid], V2['graphs'][sid], flag_cols, pidx, sid)
        if i % 200 == 0:
            print(i, len(G), flush=True)
    a.output.mkdir(parents=True)
    torch.save({'graphs': out, 'n_families': F, 'node_names': names['names'], 'flag_names': [nf[i] for i in flag_cols],
                'edge_features': EDGE_FEATURES, 'k': K3['k']}, a.output / 'big_graph.pt')
    tr = [s for s in out if G[s]['split'] == 'train']
    med = lambda f: float(np.median([f(out[s]) for s in tr]))
    meta = {'isolates': len(out), 'k': K3['k'], 'n_families': F, 'pm_vocabulary': len(pidx), 'flag_names': [nf[i] for i in flag_cols],
            'edge_features': EDGE_FEATURES, 'median_train': {'family_nodes': med(lambda g: len(g['node_family'])),
            'directed_edges': med(lambda g: g['edge_index'].shape[1]), 'pm_nodes': med(lambda g: len(g['pm'])),
            'merged_proteins': med(lambda g: float(g['copies'].sum()-len(g['copies']))),
            'dropped_family0_proteins': med(lambda g: float((g['protein_node'] < 0).sum()))},
            'sha256': {'protein_graphs.pt': sha(a.inputs / 'protein_graphs.pt'), 'k3': sha(a.k3), 'v2': sha(a.v2), 'node_names': sha(a.node_names),
                       'code': sha(__file__)}, 'labels_read': False, 'test_read': False}
    (a.output / 'metadata.json').write_text(json.dumps(meta, indent=2)+'\n')
    print(json.dumps(meta['median_train'], indent=1))


if __name__ == '__main__':
    main()
