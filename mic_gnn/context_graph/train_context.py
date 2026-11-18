"""Train/validate the gene-context graph (G1) against the set-only, no-edge and shuffled controls."""
import argparse, csv, hashlib, json, math, random, statistics, sys, time
from pathlib import Path
import torch
from torch import nn

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'mic_gnn/shared_encoder'))
sys.path.insert(0, str(ROOT / 'mic_gnn/context_graph'))
sys.path.insert(0, str(ROOT / 'baselines'))
import dual_train as dt
from run_m6 import metrics
from mic_loss import normal_mic_nll
from context_model import ContextProteinModel, MODES


def make_batch(samples, graphs, ctxg, variants, embeddings, device):
    base = dt.make_batch(samples, graphs, variants, embeddings, device)
    edges, attrs, nodes, perms, offset = [], [], [], [], 0
    for sid in samples:
        c = ctxg[sid]; n = len(c['ctx'])
        edges.append(c['edge_index'].long()+offset); attrs.append(c['edge_attr']); nodes.append(c['ctx'])
        perms.append(torch.randperm(n)+offset)
        offset += n
    e = torch.cat(edges, 1).to(device); a = torch.cat(attrs)
    # GatedLayer expects 8 score channels with channel 0 = edge confidence (1 for observed adjacency).
    scores = torch.cat((torch.ones(len(a), 1), a, torch.zeros(len(a), 3)), 1).to(device)
    return base + (e, scores, torch.cat(nodes).to(device), torch.cat(perms).to(device))


def train_one(a, mode, seed, c, graphs, ctxg, variants, embeddings, targets, parts):
    out = a.output / mode / f'seed{seed}'
    if (out / 'results.json').exists():
        return json.loads((out / 'results.json').read_text())
    out.mkdir(parents=True, exist_ok=True)
    torch.manual_seed(seed); random.seed(seed)
    margs = {'families': len(c['family_names']), 'alleles': len(c['allele_names']), 'variant_dim': variants.shape[1],
             'quality_dim': next(iter(graphs.values()))['quality'].shape[1], 'width': a.width, 'mode': mode}
    model = ContextProteinModel(**margs).to(a.device)
    exact = [float(targets[s]['log2_lower']) for s in parts['train'] if targets[s]['observation_type'] == 'exact']
    with torch.no_grad():
        model.head[-1].bias.copy_(torch.tensor([statistics.mean(exact), 2.], device=a.device))
    opt = torch.optim.AdamW(model.parameters(), lr=a.lr, weight_decay=1e-4)

    def forward(samples):
        mu, sigma = model(make_batch(samples, graphs, ctxg, variants, embeddings, a.device))
        kind, lo, hi = dt.targets_for(samples, targets, a.device)
        return mu, sigma, normal_mic_nll(mu, sigma, kind, lo, hi)

    def evaluate(samples):
        model.eval(); vals = []
        with torch.no_grad():
            for j in range(0, len(samples), a.batch_size):
                vals.append(tuple(v.cpu() for v in forward(samples[j:j+a.batch_size])))
        return tuple(torch.cat([v[i] for v in vals]) for i in range(3))

    start, best, best_epoch = time.monotonic(), float('inf'), 0
    with (out / 'history.tsv').open('w') as f:
        f.write('epoch\ttrain_nll\tvalidation_nll\n')
        for epoch in range(1, a.epochs+1):
            model.train(); samples = parts['train'].copy(); random.shuffle(samples); total = 0
            for j in range(0, len(samples), a.batch_size):
                b = samples[j:j+a.batch_size]
                opt.zero_grad(); loss = forward(b)[2].mean()
                if not torch.isfinite(loss): raise ValueError('nonfinite loss')
                loss.backward(); nn.utils.clip_grad_norm_(model.parameters(), 5, error_if_nonfinite=True)
                opt.step(); total += float(loss.detach())*len(b)
            val = float(evaluate(parts['validation'])[2].mean())
            f.write(f'{epoch}\t{total/len(samples)}\t{val}\n'); f.flush()
            if val < best:
                best, best_epoch = val, epoch
                torch.save({'state_dict': model.state_dict(), 'model_args': margs, 'seed': seed, 'epoch': epoch}, out / 'best.pt')
            if epoch % 5 == 0 or epoch == 1:
                print(mode, seed, 'epoch', epoch, 'val', round(val, 4), 'seconds', round(time.monotonic()-start), flush=True)
            if epoch-best_epoch >= a.patience:
                break
    model.load_state_dict(torch.load(out / 'best.pt', weights_only=True, map_location=a.device)['state_dict'])
    result = {'mode': mode, 'seed': seed, 'best_epoch': best_epoch, 'epochs_run': epoch, 'seconds': time.monotonic()-start,
              'parameters': sum(p.numel() for p in model.parameters()), 'metrics': {}}
    torch.manual_seed(seed)   # shuffled-mode permutation at evaluation
    with (out / 'predictions.tsv').open('w') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(['sample_id', 'split', 'observation_type', 'log2_lower', 'log2_upper', 'mu', 'sigma', 'nll'])
        for part, ids in parts.items():
            mu, sigma, nll = evaluate(ids)
            kind, lo, hi = dt.targets_for(ids, targets, 'cpu')
            result['metrics'][part] = metrics(list(zip(kind.tolist(), lo.tolist(), hi.tolist())), mu, sigma, nll)
            for s, m, sc, l in zip(ids, mu.tolist(), sigma.tolist(), nll.tolist()):
                r = targets[s]; w.writerow([s, part, r['observation_type'], r['log2_lower'], r['log2_upper'], m, sc, l])
    (out / 'results.json').write_text(json.dumps(result, indent=2)+'\n')
    print('Completed', mode, seed, round(result['metrics']['validation']['nll'], 4), flush=True)
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--inputs', type=Path, default=ROOT / 'mic_gnn/shared_encoder/exploratory_seed42')
    p.add_argument('--context', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--device', default='cuda:0')
    p.add_argument('--modes', nargs='+', choices=list(MODES), default=list(MODES))
    p.add_argument('--seeds', nargs='+', type=int, default=[42, 43, 44])
    p.add_argument('--epochs', type=int, default=120)
    p.add_argument('--patience', type=int, default=20)
    p.add_argument('--batch-size', type=int, default=16)
    p.add_argument('--width', type=int, default=64)
    p.add_argument('--lr', type=float, default=.001)
    a = p.parse_args(); torch.set_num_threads(4)
    a.output.mkdir(parents=True, exist_ok=True)
    if not json.loads((a.inputs / 'input_audit.json').read_text())['passed']:
        raise ValueError('input audit did not pass')
    ns = argparse.Namespace(inputs=a.inputs, device=a.device)
    c, graphs, variants, embeddings, targets, parts, _ = dt.load_inputs(ns)
    ctxg = torch.load(a.context / 'context_graphs.pt', weights_only=True, map_location='cpu')['graphs']
    (a.output / 'config.json').write_text(json.dumps({'modes': MODES, 'args': {k: str(v) for k, v in vars(a).items()},
        'context_metadata_sha256': hashlib.sha256((a.context/'metadata.json').read_bytes()).hexdigest(), 'test_evaluated': False}, indent=2)+'\n')
    results = {}
    for mode in a.modes:
        results[mode] = {str(s): train_one(a, mode, s, c, graphs, ctxg, variants, embeddings, targets, parts) for s in a.seeds}
        (a.output / 'results.json').write_text(json.dumps(results, indent=2)+'\n')
    summary = {m: {k: {'mean': statistics.mean(r['metrics']['validation'][k] for r in rs.values()),
                       'sd': statistics.stdev(r['metrics']['validation'][k] for r in rs.values()) if len(rs) > 1 else None}
                   for k in ('nll', 'exact_mae_log2', 'exact_EA')} for m, rs in results.items()}
    (a.output / 'summary.json').write_text(json.dumps(summary, indent=2)+'\n')
    print(json.dumps(summary, indent=1))


if __name__ == '__main__':
    main()
