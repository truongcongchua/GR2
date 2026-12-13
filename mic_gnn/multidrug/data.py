"""Inputs for multi-drug training: protein graphs, G1 subgraphs, all-drug labels (train/validation only)."""
import csv, sys
from pathlib import Path
import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'mic_gnn/shared_encoder')); sys.path.insert(0, str(ROOT / 'baselines'))
import dual_train as dt

KINDS = {'exact': 0, 'left_censored': 1, 'right_censored': 2, 'interval_censored': 3}


def load_inputs(inputs, ctx_dir, device):
    c = torch.load(inputs / 'corpus.pt', weights_only=True, map_location='cpu')
    g = torch.load(inputs / 'protein_graphs.pt', weights_only=True, map_location='cpu')['graphs']
    vf = np.load(inputs / 'variant_features.npy', mmap_mode='r'); sc = np.load(inputs / 'variant_scaler.npz')
    variants = torch.from_numpy((np.asarray(vf)-sc['mean'])/sc['std']).to(device)
    emb = np.asarray(np.load(inputs / 'sequence_embeddings.npy', mmap_mode='r'), dtype=np.float32)
    weight = np.zeros(len(emb), dtype=np.float64)          # train-only normalisation, as in dual_train
    for graph in g.values():
        if graph['split'] == 'train':
            weight += np.bincount(graph['seq'].numpy(), minlength=len(emb))
    mean = (emb*weight[:, None]).sum(0)/weight.sum(); second = (emb*emb*weight[:, None]).sum(0)/weight.sum()
    std = np.sqrt(np.maximum(second-mean*mean, 0)).clip(.05)
    embeddings = torch.from_numpy(((emb-mean)/std).astype(np.float32)).to(device)
    ctx = torch.load(ctx_dir / 'context_graphs.pt', weights_only=True, map_location='cpu')
    drugs = [r['antibiotic_id'] for r in csv.DictReader((ROOT / 'mic_gnn/data/targets/antibiotic_catalog.tsv').open(), delimiter='\t')]
    didx = {d: i for i, d in enumerate(drugs)}
    D = len(drugs)
    labels, pairs = {}, 0
    with (ROOT / 'mic_gnn/data/targets/mic_targets.tsv').open() as f:
        for r in csv.DictReader(f, delimiter='\t'):
            if r['sample_id'] not in g or r['eligible_mic'] != 'true' or r['pre_qc_target_eligible'] != 'true':
                continue
            if r['sample_id'] not in labels:
                labels[r['sample_id']] = {'kind': torch.zeros(D, dtype=torch.long), 'lo': torch.zeros(D), 'hi': torch.zeros(D), 'mask': torch.zeros(D, dtype=torch.bool)}
            L, i = labels[r['sample_id']], didx[r['antibiotic_id']]
            if L['mask'][i]:
                raise ValueError('duplicate (sample, drug) target')
            L['kind'][i], L['lo'][i], L['hi'][i], L['mask'][i] = KINDS[r['observation_type']], float(r['log2_lower']), float(r['log2_upper']), True
            pairs += 1
    parts = {p: sorted(s for s in labels if g[s]['split'] == p) for p in ('train', 'validation')}
    if not all(parts.values()) or any(g[s]['split'] == 'test' for s in labels):
        raise ValueError('invalid evaluation scope')
    return {'corpus': c, 'graphs': g, 'ctx': ctx['graphs'], 'ctx_meta': ctx, 'variants': variants, 'embeddings': embeddings,
            'labels': labels, 'parts': parts, 'drugs': drugs, 'pairs': pairs}


import os
# Overridable for remote runs (e.g. Modal); default is the server path used by every run so far.
AMR_TXT = Path(os.environ.get('AMR_TXT', '/media/data3/users/huydd/amrfinder_result_rawdata/result-txt'))


def load_point_mutations(data, min_train=1):
    """Isolate x point-mutation matrix from AMRFinder POINT / POINT_DISRUPT calls (absent from result.csv).
    Columns are chosen on train isolates only (present in >= min_train of them). Adds data['point'] {sid: tensor}
    and data['point_names']; make_batch then passes ctx['point']. Same feature set as precheck_interactions.py."""
    calls = {}
    for sid in data['graphs']:
        with open(AMR_TXT / f'{sid}_amr.txt') as f:
            calls[sid] = {r['Element symbol'] for r in csv.DictReader(f, delimiter='\t') if r['Subtype'].startswith('POINT')}
    count = {}
    for sid in data['parts']['train']:
        for n in calls[sid]:
            count[n] = count.get(n, 0) + 1
    names = sorted(n for n, k in count.items() if k >= min_train)
    data['point_names'] = names
    data['point'] = {sid: torch.tensor([float(n in calls[sid]) for n in names]) for sid in data['graphs']}
    return names


def drug_mean_from_train(data):
    """Per-drug mean of exact train log2 MIC (a data statistic used as the offset origin, not a learned drug ID)."""
    D = len(data['drugs']); s, n = torch.zeros(D), torch.zeros(D)
    for sid in data['parts']['train']:
        L = data['labels'][sid]; m = L['mask'] & (L['kind'] == 0)
        s[m] += L['lo'][m]; n[m] += 1
    return s/n.clamp_min(1)


def make_batch(samples, data, device, perm_generator=None):
    base = dt.make_batch(samples, data['graphs'], data['variants'], data['embeddings'], device)
    nodes, feats, edges, attrs, perms, poff, soff = [], [], [], [], [], 0, 0
    for sid in samples:
        c = data['ctx'][sid]; k = len(c['nodes'])
        nodes.append(c['nodes'].long()+poff); feats.append(c['node_feat']); edges.append(c['edge_index'].long()+soff)
        attrs.append(c['edge_attr']); perms.append(torch.randperm(k, generator=perm_generator)+soff)
        poff += len(data['graphs'][sid]['family']); soff += k
    a = torch.cat(attrs)
    # GatedLayer expects 8 score channels: channel 0 edge confidence (1 for observed adjacency), then 4 edge features.
    scores = torch.cat((torch.ones(len(a), 1), a, torch.zeros(len(a), 3)), 1).to(device)
    ctx = {'nodes': torch.cat(nodes).to(device), 'node_feat': torch.cat(feats).float().to(device),
           'edge_index': torch.cat(edges, 1).to(device), 'edge_attr': scores, 'perm': torch.cat(perms).to(device)}
    if 'point' in data:       # only when load_point_mutations was called; old configs never see this key
        ctx['point'] = torch.stack([data['point'][s] for s in samples]).to(device)
    labels = {k: torch.stack([data['labels'][s][k] for s in samples]).to(device) for k in ('kind', 'lo', 'hi', 'mask')}
    return base, ctx, labels
