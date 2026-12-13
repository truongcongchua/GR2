"""Four controlled train/validation experiments on physical protein records."""
import argparse
import csv
import hashlib
import json
import math
import random
import statistics
import sys
import time
from pathlib import Path

import numpy as np
import torch
from torch import nn

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'baselines'))
from run_m6 import GatedLayer, metrics
from mic_loss import normal_mic_nll

EXPERIMENTS = {
    'E1': {'sequence': False, 'all_proteins': False, 'gnn': False, 'description': 'family/verified allele + family-relative variants + quality masks, mapped proteins, DeepSets'},
    'E2': {'sequence': True, 'all_proteins': False, 'gnn': False, 'description': 'E1 plus shared frozen train-only CNN sequence encoder'},
    'E3': {'sequence': True, 'all_proteins': True, 'gnn': False, 'description': 'E2 plus all remaining inventory proteins, DeepSets'},
    'E4': {'sequence': True, 'all_proteins': True, 'gnn': True, 'description': 'same inputs as E3 plus two layers of STRING message passing'},
}


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(4 << 20), b''):
            h.update(block)
    return h.hexdigest()


class ProteinModel(nn.Module):
    def __init__(self, families, alleles, variant_dim, quality_dim, width=64, sequence=True, gnn=False):
        super().__init__()
        self.use_sequence, self.use_gnn = sequence, gnn
        self.family_embedding = nn.Embedding(families, 16, padding_idx=0)
        self.allele_embedding = nn.Embedding(alleles, 8, padding_idx=0)
        self.encoder = nn.Sequential(nn.Linear(variant_dim+quality_dim+128+24, width), nn.ReLU())
        self.layers = nn.ModuleList([GatedLayer(width) for _ in range(2)])
        self.empty = nn.Parameter(torch.zeros(4, width))
        self.head = nn.Sequential(nn.Linear(4*width+4, 64), nn.ReLU(), nn.Dropout(.2), nn.Linear(64, 2))

    def forward(self, batch):
        variant, seq, quality, family, allele, group, membership, edges, scores, nsamples = batch
        if not self.use_sequence:
            seq = torch.zeros_like(seq)
        h = self.encoder(torch.cat((variant, seq, quality, self.family_embedding(family), self.allele_embedding(allele)), 1))
        if not self.use_gnn:
            edges, scores = edges[:, :0], scores[:0]
        for layer in self.layers:
            h = layer(h, edges, scores)
        index = membership*4+group
        pooled = h.new_zeros(nsamples*4, h.shape[1])
        pooled.index_add_(0, index, h)
        counts = torch.bincount(index, minlength=nsamples*4)
        pooled = pooled/counts.clamp_min(1)[:, None]
        pooled = torch.where(counts[:, None] > 0, pooled, self.empty.repeat(nsamples, 1))
        pooled = pooled.reshape(nsamples, -1)
        pred = self.head(torch.cat((pooled, torch.log1p(counts.reshape(nsamples, 4).float())), 1))
        return pred[:, 0], torch.nn.functional.softplus(pred[:, 1])+.1


def select_graph(g, all_proteins):
    if all_proteins:
        return g
    keep = g['mapping'].eq(0)
    ids = keep.nonzero().flatten()
    remap = torch.full((len(keep),), -1, dtype=torch.long)
    remap[ids] = torch.arange(len(ids))
    edge = g['edge_index'].long()
    ek = keep[edge].all(0)
    return {**{k: g[k][ids] for k in ('variant', 'seq', 'quality', 'family', 'allele', 'mapping')},
            'edge_index': remap[edge[:, ek]], 'scores': g['scores'][ek], 'split': g['split']}


def make_batch(samples, graphs, variants, embeddings, device):
    columns = {k: [] for k in ('variant', 'seq', 'quality', 'family', 'allele', 'mapping')}
    membership, edges, scores, offset = [], [], [], 0
    for i, sid in enumerate(samples):
        g = graphs[sid]
        for k in columns:
            columns[k].append(g[k])
        n = len(g['family'])
        membership.append(torch.full((n,), i, dtype=torch.long))
        edges.append(g['edge_index'].long()+offset); scores.append(g['scores'])
        offset += n
    ids = {k: torch.cat(v).to(device, non_blocking=True) for k, v in columns.items()}
    return (variants[ids['variant'].long()], embeddings[ids['seq'].long()], ids['quality'],
            ids['family'].long(), ids['allele'].long(), ids['mapping'].long(),
            torch.cat(membership).to(device), torch.cat(edges, 1).to(device), torch.cat(scores).to(device), len(samples))


def targets_for(samples, targets, device):
    kinds = {'exact': 0, 'left_censored': 1, 'right_censored': 2, 'interval_censored': 3}
    return (torch.tensor([kinds[targets[s]['observation_type']] for s in samples], device=device),
            torch.tensor([float(targets[s]['log2_lower']) for s in samples], device=device),
            torch.tensor([float(targets[s]['log2_upper']) for s in samples], device=device))


def load_inputs(a):
    c = torch.load(a.inputs / 'corpus.pt', weights_only=True, map_location='cpu')
    g = torch.load(a.inputs / 'protein_graphs.pt', weights_only=True, map_location='cpu')['graphs']
    vf = np.load(a.inputs / 'variant_features.npy', mmap_mode='r')
    sc = np.load(a.inputs / 'variant_scaler.npz')
    variants = torch.from_numpy((np.asarray(vf)-sc['mean'])/sc['std']).to(a.device)
    emb = np.asarray(np.load(a.inputs / 'sequence_embeddings.npy', mmap_mode='r'), dtype=np.float32)
    # Train-only sequence normalization, weighted by physical train protein occurrences.
    weight = np.zeros(len(emb), dtype=np.float64)
    for graph in g.values():
        if graph['split'] == 'train':
            weight += np.bincount(graph['seq'].numpy(), minlength=len(emb))
    mean = (emb*weight[:, None]).sum(0)/weight.sum()
    second = (emb*emb*weight[:, None]).sum(0)/weight.sum()
    std = np.sqrt(np.maximum(second-mean*mean, 0)).clip(.05)
    embeddings = torch.from_numpy(((emb-mean)/std).astype(np.float32)).to(a.device)
    with (ROOT / 'mic_gnn/data/targets/mic_targets.tsv').open() as f:
        target_rows = [r for r in csv.DictReader(f, delimiter='\t')
                   if r['sample_id'] in g and r['antibiotic_id'] == 'meropenem'
                   and r['eligible_mic'] == 'true' and r['pre_qc_target_eligible'] == 'true']
    targets = {r['sample_id']: r for r in target_rows}
    if len(targets) != len(target_rows):
        raise ValueError('duplicate meropenem target')
    parts = {p: sorted(s for s in targets if g[s]['split'] == p) for p in ('train', 'validation')}
    if not all(parts.values()) or any(g[s]['split'] == 'test' for s in targets):
        raise ValueError('invalid evaluation scope')
    return c, g, variants, embeddings, targets, parts, {'mean': mean.tolist(), 'std': std.tolist()}


def train_one(a, experiment, seed, c, graphs, variants, embeddings, targets, parts):
    spec = EXPERIMENTS[experiment]
    out = a.output / experiment / f'seed{seed}'
    if (out / 'results.json').exists():
        print('Resume completed', experiment, seed, flush=True)
        return json.loads((out / 'results.json').read_text())
    out.mkdir(parents=True, exist_ok=True)
    torch.manual_seed(seed); random.seed(seed)
    # Same initialization and node MLP depth for every setting; edges are the E3/E4 difference.
    model_args = {'families': len(c['family_names']), 'alleles': len(c['allele_names']), 'variant_dim': variants.shape[1],
                  'quality_dim': next(iter(graphs.values()))['quality'].shape[1], 'width': a.width,
                  'sequence': spec['sequence'], 'gnn': spec['gnn']}
    model = ProteinModel(**model_args).to(a.device)
    exact = [float(targets[s]['log2_lower']) for s in parts['train'] if targets[s]['observation_type'] == 'exact']
    with torch.no_grad():
        model.head[-1].bias.copy_(torch.tensor([statistics.mean(exact) if exact else 0, 2.], device=a.device))
    optimizer = torch.optim.AdamW(model.parameters(), lr=a.lr, weight_decay=1e-4)

    def forward(samples):
        mu, sigma = model(make_batch(samples, graphs, variants, embeddings, a.device))
        kind, lower, upper = targets_for(samples, targets, a.device)
        return mu, sigma, normal_mic_nll(mu, sigma, kind, lower, upper)

    def evaluate(samples):
        model.eval(); values = []
        with torch.no_grad():
            for j in range(0, len(samples), a.batch_size):
                values.append(tuple(v.cpu() for v in forward(samples[j:j+a.batch_size])))
        return tuple(torch.cat([v[i] for v in values]) for i in range(3))

    start, best, best_epoch = time.monotonic(), float('inf'), 0
    with (out / 'history.tsv').open('w') as f:
        f.write('epoch\ttrain_nll\tvalidation_nll\n')
        for epoch in range(1, a.epochs+1):
            model.train(); samples = parts['train'].copy(); random.shuffle(samples); total = 0
            for j in range(0, len(samples), a.batch_size):
                batch = samples[j:j+a.batch_size]
                optimizer.zero_grad(); _, _, loss = forward(batch); loss = loss.mean()
                if not torch.isfinite(loss):
                    raise ValueError('nonfinite loss')
                loss.backward(); nn.utils.clip_grad_norm_(model.parameters(), 5, error_if_nonfinite=True)
                optimizer.step(); total += float(loss.detach())*len(batch)
            _, _, loss = evaluate(parts['validation'])
            val = float(loss.mean())
            f.write(f'{epoch}\t{total/len(samples)}\t{val}\n'); f.flush()
            if not math.isfinite(val):
                raise ValueError('nonfinite validation loss')
            if val < best:
                best, best_epoch = val, epoch
                torch.save({'state_dict': model.state_dict(), 'model_args': model_args, 'seed': seed,
                            'experiment': experiment, 'spec': spec, 'epoch': epoch,
                            'input_manifest_sha256': digest(a.output / 'inputs_manifest.json')}, out / 'best.pt')
            if epoch % 10 == 0 or epoch == 1:
                print(experiment, seed, 'epoch', epoch, 'val', round(val, 4), 'seconds', round(time.monotonic()-start), flush=True)
            if epoch-best_epoch >= a.patience:
                break
    ckpt = torch.load(out / 'best.pt', weights_only=True, map_location=a.device)
    model.load_state_dict(ckpt['state_dict'])
    result = {'experiment': experiment, 'seed': seed, 'best_epoch': best_epoch, 'epochs_run': epoch,
              'seconds': time.monotonic()-start, 'parameters': sum(p.numel() for p in model.parameters()), 'metrics': {}}
    with (out / 'predictions.tsv').open('w') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(['sample_id', 'split', 'observation_type', 'log2_lower', 'log2_upper', 'mu', 'sigma', 'nll'])
        for part, ids in parts.items():
            mu, sigma, nll = evaluate(ids)
            kind, lo, hi = targets_for(ids, targets, 'cpu')
            result['metrics'][part] = metrics(list(zip(kind.tolist(), lo.tolist(), hi.tolist())), mu, sigma, nll)
            for s, m, scale, loss in zip(ids, mu.tolist(), sigma.tolist(), nll.tolist()):
                r = targets[s]
                w.writerow([s, part, r['observation_type'], r['log2_lower'], r['log2_upper'], m, scale, loss])
    reloaded = ProteinModel(**ckpt['model_args']).to(a.device)
    reloaded.load_state_dict(ckpt['state_dict']); reloaded.eval(); model.eval()
    with torch.no_grad():
        batch = make_batch(parts['validation'][:2], graphs, variants, embeddings, a.device)
        for x, y in zip(model(batch), reloaded(batch)):
            torch.testing.assert_close(x, y)
    result['reload_prediction_check'] = True
    (out / 'results.json').write_text(json.dumps(result, indent=2)+'\n')
    print('Completed', experiment, seed, result['metrics']['validation'], flush=True)
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--inputs', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--device', default='cuda:0')
    p.add_argument('--experiments', nargs='+', choices=list(EXPERIMENTS), default=list(EXPERIMENTS))
    p.add_argument('--seeds', nargs='+', type=int, default=[42, 43, 44])
    p.add_argument('--epochs', type=int, default=120)
    p.add_argument('--patience', type=int, default=20)
    p.add_argument('--batch-size', type=int, default=16)
    p.add_argument('--width', type=int, default=64)
    p.add_argument('--lr', type=float, default=.001)
    a = p.parse_args(); torch.set_num_threads(2)
    a.output.mkdir(parents=True, exist_ok=True)
    # Hashes enforce resume safety across inputs, implementation, labels and configuration.
    input_files = [a.inputs / n for n in ('corpus.pt', 'protein_graphs.pt', 'variant_features.npy', 'variant_scaler.npz',
                                         'sequence_embeddings.npy', 'sequence_cnn.pt', 'features_complete.json', 'inventory_audit.json', 'family_assignment.json', 'input_audit.json')]
    input_files += [Path(__file__), ROOT / 'mic_gnn/shared_encoder/sequence.py', ROOT / 'mic_gnn/shared_encoder/features.py',
                    ROOT / 'mic_gnn/graph_model/mic_loss.py', ROOT / 'baselines/run_m6.py', ROOT / 'mic_gnn/data/targets/mic_targets.tsv']
    manifest = {'files': {str(p): digest(p) for p in input_files}, 'experiments': EXPERIMENTS,
                'training': {'epochs': a.epochs, 'patience': a.patience, 'batch_size': a.batch_size, 'width': a.width, 'lr': a.lr, 'seeds': a.seeds},
                'torch': torch.__version__, 'device': a.device, 'test_evaluated': False}
    path = a.output / 'inputs_manifest.json'
    if path.exists() and json.loads(path.read_text()) != manifest:
        raise ValueError('resume manifest mismatch; use a new output')
    path.write_text(json.dumps(manifest, indent=2)+'\n')
    if not json.loads((a.inputs / 'input_audit.json').read_text())['passed']:
        raise ValueError('input audit did not pass')
    c, all_graphs, variants, embeddings, targets, parts, scaler = load_inputs(a)
    (a.output / 'sequence_scaler.json').write_text(json.dumps(scaler)+'\n')
    (a.output / 'cohort.json').write_text(json.dumps(parts, indent=2)+'\n')
    results = {}
    for experiment in a.experiments:
        spec = EXPERIMENTS[experiment]
        graphs = {s: select_graph(g, spec['all_proteins']) for s, g in all_graphs.items()}
        results[experiment] = {}
        for seed in a.seeds:
            results[experiment][str(seed)] = train_one(a, experiment, seed, c, graphs, variants, embeddings, targets, parts)
            (a.output / 'results.json').write_text(json.dumps(results, indent=2)+'\n')
    summary = {e: {key: {'mean': statistics.mean(r['metrics']['validation'][key] for r in rs.values()),
                        'sd': statistics.stdev(r['metrics']['validation'][key] for r in rs.values()) if len(rs)>1 else None}
                   for key in ('nll', 'exact_mae_log2', 'exact_EA')} for e, rs in results.items()}
    (a.output / 'summary.json').write_text(json.dumps(summary, indent=2)+'\n')


if __name__ == '__main__':
    main()
