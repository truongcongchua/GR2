"""Train/validate multi-drug MIC models (20 drugs, one pass per isolate, masked censoring-aware NLL) on GPU.

Train and validation only (split exploratory_species_qc_seed42, near-duplicate-safe Mash groups); test is never read.
Checkpoint selection: macro validation NLL over drugs (mean per drug, then mean over drugs).
"""
import argparse, csv, hashlib, json, random, statistics, sys, time
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
import torch
from torch import nn

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(ROOT / 'mic_gnn/graph_model')); sys.path.insert(0, str(ROOT / 'baselines'))
from data import load_inputs, make_batch, drug_mean_from_train, load_point_mutations
from model import MultiDrugModel
from drug_graph import drug_adjacency, SHUFFLE_SEED
from mic_loss import normal_mic_nll
from run_m6 import metrics

# name -> (pooling, context, drug representation)
CONFIGS = {
    'meanmax_set':      ('meanmax', 'set_only', 'onehot'),
    'attn_set':         ('attn', 'set_only', 'onehot'),
    'attn_noedges':     ('attn', 'no_edges', 'onehot'),
    'attn_shuffled':    ('attn', 'shuffled', 'onehot'),
    'attn_real':        ('attn', 'real', 'onehot'),
    'meanmax_real':     ('meanmax', 'real', 'onehot'),
    'attn_real_group':  ('attn', 'real', 'group'),
    'attn_real_mol':    ('attn', 'real', 'mol'),
}
# extra model arguments (fusion / depth / initial residual); the three original context designs are 'replace', 2 layers
EXTRA = {}
for _mode in ('noedges', 'shuffled', 'real'):
    _ctx = {'noedges': 'no_edges', 'shuffled': 'shuffled', 'real': 'real'}[_mode]
    CONFIGS[f'gate1_{_mode}'] = ('attn', _ctx, 'onehot'); EXTRA[f'gate1_{_mode}'] = {'fusion': 'gated', 'ctx_layers': 1, 'ctx_alpha': 0.}
    CONFIGS[f'gate2ir_{_mode}'] = ('attn', _ctx, 'onehot'); EXTRA[f'gate2ir_{_mode}'] = {'fusion': 'gated', 'ctx_layers': 2, 'ctx_alpha': 0.2}
# ML-GCN over the 20 drugs (idea 5 of "Idea từ lĩnh vực khác.md"). Set-only genome branch, so the effect is the drug
# graph alone. Controls: same node features without a graph, and the same graph with drugs permuted.
# 'molid' = fingerprint + one-hot identity, so drugs of one class stay distinguishable.
CONFIGS['attn_set_mol'] = ('attn', 'set_only', 'mol')
CONFIGS['attn_set_molid'] = ('attn', 'set_only', 'molid')
for _name, _graph in (('mlgcn_class', 'class'), ('mlgcn_shuffled', 'class_shuffled'), ('mlgcn_learned', 'learned')):
    CONFIGS[_name] = ('attn', 'set_only', 'molid'); EXTRA[_name] = {'drug_graph_spec': _graph}
# '_pm' = same config plus the isolate-level AMRFinder point-mutation vector (gyrA/parC/ompK35/ompK36/ramR/...),
# so G1 / ML-GCN / set-only see the same mutation identities as the locus MLP of precheck_interactions.py.
# Added 2026-11-12; the original configs above are unchanged (point_dim=0 creates no extra parameters).
# G1 v1 (the design of context_graph/, meropenem only until 2026-11-12) re-run on all 20 drugs: full gene-context
# graph over ALL proteins (k=3, run with --context ctx_v1_k3_seed42), separate context branch pooled mean/max and
# concatenated with the set branch ('dual'). Its no-graph baseline is meanmax_set. Added 2026-11-12.
for _mode in ('noedges', 'shuffled', 'real'):
    _ctx = {'noedges': 'no_edges', 'shuffled': 'shuffled', 'real': 'real'}[_mode]
    CONFIGS[f'v1_{_mode}'] = ('meanmax', _ctx, 'onehot'); EXTRA[f'v1_{_mode}'] = {'fusion': 'dual', 'ctx_layers': 2, 'ctx_alpha': 0.}
POINT_BASES = ('attn_set', 'gate2ir_noedges', 'gate2ir_real', 'gate2ir_shuffled', 'attn_set_molid', 'mlgcn_class', 'mlgcn_shuffled')
for _base in POINT_BASES:
    CONFIGS[_base + '_pm'] = CONFIGS[_base]; EXTRA[_base + '_pm'] = {**EXTRA.get(_base, {}), 'point': True}


def model_extra(name, drugs, point_dim=0):
    x = dict(EXTRA.get(name, {}))
    if x.pop('point', False):
        if not point_dim:
            raise ValueError(name + ' needs point-mutation features (load_point_mutations)')
        x['point_dim'] = point_dim
    spec = x.pop('drug_graph_spec', None)
    if spec == 'learned':
        x['drug_graph'] = 'learned'
    elif spec:
        x['drug_graph'], x['drug_adjacency'] = 'fixed', drug_adjacency(spec, drugs)
    return x


MOSTLY_CENSORED = ('ampicillin', 'cefazolin', 'cefuroxime_sodium')   # almost all '>' labels (plan: report macro with and without)
AMR_COLS = None


def flat_nll(mu, sigma, labels):
    m = labels['mask']
    drug = torch.arange(m.shape[1], device=m.device).expand_as(m)[m]
    nll = normal_mic_nll(mu[m], sigma[m], labels['kind'][m], labels['lo'][m], labels['hi'][m])
    return nll, drug, m


def batch_loss(nll, drug, D):
    s = torch.zeros(D, device=nll.device).index_add_(0, drug, nll)
    n = torch.bincount(drug, minlength=D)
    return (s[n > 0] / n[n > 0]).mean()      # mean per drug present in the batch, then across drugs


def evaluate(model, data, samples, a, want_attention=False, seed=0):
    model.eval(); rows, att = [], []
    g = torch.Generator().manual_seed(seed)
    with torch.no_grad():
        for j in range(0, len(samples), a.batch_size):
            ids = samples[j:j+a.batch_size]
            base, ctx, labels = make_batch(ids, data, a.device, g)
            out = model(base, ctx, return_attention=want_attention)
            mu, sigma = out[0], out[1]
            nll, drug, m = flat_nll(mu, sigma, labels)
            sidx = torch.arange(len(ids), device=a.device)[:, None].expand_as(m)[m]
            rows.append(tuple(x.cpu() for x in (sidx+j, drug, mu[m], sigma[m], nll, labels['kind'][m], labels['lo'][m], labels['hi'][m])))
            if want_attention:
                att.extend(x.cpu() for x in out[2])
    cat = [torch.cat([r[i] for r in rows]) for i in range(8)]
    return cat, att


def summarize(cat, samples, drugs):
    sidx, drug, mu, sigma, nll, kind, lo, hi = cat
    per, rows = {}, []
    for d, name in enumerate(drugs):
        m = drug == d
        if not m.any():
            continue
        per[name] = metrics(list(zip(kind[m].tolist(), lo[m].tolist(), hi[m].tolist())), mu[m], sigma[m], nll[m])
    macro = statistics.mean(v['nll'] for v in per.values())
    keep = [v['nll'] for k, v in per.items() if k not in MOSTLY_CENSORED]
    exact_ok = [v for v in per.values() if v['exact_samples'] >= 20]
    return {'macro_nll': macro, 'macro_nll_excluding_mostly_censored': statistics.mean(keep), 'micro_nll': nll.mean().item(),
            'pairs': len(nll), 'macro_exact_mae_log2': statistics.mean(v['exact_mae_log2'] for v in exact_ok) if exact_ok else None,
            'macro_exact_EA': statistics.mean(v['exact_EA'] for v in exact_ok) if exact_ok else None, 'drugs_in_exact_macro': len(exact_ok), 'per_drug': per}


def attention_report(model, data, samples, a, out):
    """Where each drug's queries look: attention mass on G1 nodes, AMR-flagged nodes and MGE-flagged nodes."""
    nf = data['ctx_meta']['node_features']
    amr_cols = [i for i, n in enumerate(nf) if n.startswith('amr_') and n != 'amr_point_mutation'] + [nf.index('amr_point_mutation')]
    mge_cols = [i for i, n in enumerate(nf) if n.startswith('mge_')]
    cat, att = evaluate(model, data, samples, a, want_attention=True)
    D = len(data['drugs']); acc = {k: np.zeros(D) for k in ('mass_ctx', 'mass_amr', 'mass_mge', 'frac_ctx', 'frac_amr')}
    top1 = [Counter() for _ in range(D)]
    order_cache = {}
    with (out / 'attention_top.tsv').open('w') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n'); w.writerow(['sample_id', 'drug', 'rank', 'protein_index', 'weight', 'in_context', 'label'])
        for sid, A in zip(samples, att):
            c = data['ctx'][sid]; nodes = c['nodes'].long(); feat = c['node_feat'].float()
            is_ctx = torch.zeros(len(A), dtype=torch.bool); is_ctx[nodes] = True
            is_amr = torch.zeros(len(A), dtype=torch.bool); is_amr[nodes[feat[:, amr_cols].sum(1) > 0]] = True
            is_mge = torch.zeros(len(A), dtype=torch.bool); is_mge[nodes[feat[:, mge_cols].sum(1) > 0]] = True
            lab = dict(zip(nodes.tolist(), c['labels']))
            top = A.topk(3, dim=0)
            for d in range(D):
                acc['mass_ctx'][d] += A[is_ctx, d].sum().item(); acc['mass_amr'][d] += A[is_amr, d].sum().item(); acc['mass_mge'][d] += A[is_mge, d].sum().item()
                acc['frac_ctx'][d] += is_ctx.float().mean().item(); acc['frac_amr'][d] += is_amr.float().mean().item()
                for r in range(3):
                    p = int(top.indices[r, d]); l = lab.get(p, '')
                    w.writerow([sid, data['drugs'][d], r+1, p, round(float(top.values[r, d]), 5), int(p in lab), l])
                    if r == 0 and l:
                        top1[d][l] += 1
    n = len(samples)
    return {data['drugs'][d]: {'attention_mass_on_context_nodes': acc['mass_ctx'][d]/n, 'context_node_fraction': acc['frac_ctx'][d]/n,
                                'attention_mass_on_amr_nodes': acc['mass_amr'][d]/n, 'amr_node_fraction': acc['frac_amr'][d]/n,
                                'attention_mass_on_mge_nodes': acc['mass_mge'][d]/n, 'top1_labels_in_context': top1[d].most_common(5)} for d in range(D)}


def context_stats(model, data, ids, a):
    """Adjacent-node cosine on G1 edges before/after the context stream (oversmoothing monitor) and mean gate."""
    import torch.nn.functional as F
    if model.context == 'set_only':
        return {}
    model.eval(); before, after, gates = [], [], []
    g = torch.Generator().manual_seed(0)
    with torch.no_grad():
        for j in range(0, min(len(ids), 64), a.batch_size):
            base, ctx, _ = make_batch(ids[j:j+a.batch_size], data, a.device, g)
            variant, seq, quality, family, allele = base[:5]
            h = model.encoder(torch.cat((variant, seq, quality, model.family_embedding(family), model.allele_embedding(allele)), 1))
            st = {}; u = model.protein_vectors(base, ctx, st); n = ctx['nodes']; e = ctx['edge_index']
            if model.fusion == 'dual':        # the context branch is separate: monitor its own node vectors
                u = h.clone(); u[n] = model._context(h, ctx)
            before.append(F.cosine_similarity(h[n][e[0]], h[n][e[1]]).mean().item()); after.append(F.cosine_similarity(u[n][e[0]], u[n][e[1]]).mean().item())
            if 'gate' in st: gates.append(st['gate'])
    return {'adjacent_cosine_before': statistics.mean(before), 'adjacent_cosine_after': statistics.mean(after),
            'mean_gate': statistics.mean(gates) if gates else None}


def subset_drugs(data, drug_features, keep):
    """Single-drug / few-drug training (added 2026-11-12): keep only `keep` drugs (catalog order), slice labels and drug
    feature rows, and drop isolates with no label for them. Same encoder, G1, split and budget as the 20-drug runs."""
    unknown = set(keep) - set(data['drugs'])
    if unknown:
        raise ValueError(f'unknown drugs {sorted(unknown)}')
    idx = [i for i, d in enumerate(data['drugs']) if d in keep]
    t = torch.tensor(idx)
    labels = {}
    for sid, L in data['labels'].items():
        L2 = {k: v[t] for k, v in L.items()}
        if L2['mask'].any():
            labels[sid] = L2
    data['labels'], data['drugs'] = labels, [data['drugs'][i] for i in idx]
    data['parts'] = {p: [s for s in ids if s in labels] for p, ids in data['parts'].items()}
    data['pairs'] = int(sum(L['mask'].sum() for L in labels.values()))
    return {k: v[t] for k, v in drug_features.items()}


def train_one(a, name, seed, data, drug_features):
    pooling, context, drug_rep = CONFIGS[name]
    out = a.output / name / f'seed{seed}'
    if (out / 'results.json').exists():
        print('Resume completed', name, seed, flush=True); return json.loads((out / 'results.json').read_text())
    out.mkdir(parents=True, exist_ok=True)
    torch.manual_seed(seed); random.seed(seed); np.random.seed(seed)
    margs = {'families': len(data['corpus']['family_names']), 'alleles': len(data['corpus']['allele_names']),
             'variant_dim': data['variants'].shape[1], 'quality_dim': next(iter(data['graphs'].values()))['quality'].shape[1],
             'node_dim': len(data['ctx_meta']['node_features']), 'width': a.width, 'pooling': pooling, 'context': context, **model_extra(name, data['drugs'], len(data.get('point_names', [])))}
    model = MultiDrugModel(drug_feat=drug_features[drug_rep], drug_mean=drug_mean_from_train(data), **margs).to(a.device)
    opt = torch.optim.AdamW(model.parameters(), lr=a.lr, weight_decay=1e-4)
    D = len(data['drugs']); train_ids, val_ids = data['parts']['train'], data['parts']['validation']
    best, best_epoch, start = float('inf'), 0, time.monotonic()
    with (out / 'history.tsv').open('w') as f:
        f.write('epoch\ttrain_loss\tvalidation_macro_nll\tvalidation_micro_nll\n')
        for epoch in range(1, a.epochs+1):
            model.train(); order = train_ids.copy(); random.shuffle(order); total = 0
            for j in range(0, len(order), a.batch_size):
                ids = order[j:j+a.batch_size]
                base, ctx, labels = make_batch(ids, data, a.device)
                mu, sigma = model(base, ctx)
                nll, drug, _ = flat_nll(mu, sigma, labels); loss = batch_loss(nll, drug, D)
                opt.zero_grad(); loss.backward(); nn.utils.clip_grad_norm_(model.parameters(), 5, error_if_nonfinite=True); opt.step()
                total += float(loss.detach())*len(ids)
            cat, _ = evaluate(model, data, val_ids, a, seed=seed)
            s = summarize(cat, val_ids, data['drugs'])
            f.write(f"{epoch}\t{total/len(order)}\t{s['macro_nll']}\t{s['micro_nll']}\n"); f.flush()
            if not np.isfinite(s['macro_nll']):
                raise ValueError('nonfinite validation loss')
            if s['macro_nll'] < best:
                best, best_epoch = s['macro_nll'], epoch
                torch.save({'state_dict': model.state_dict(), 'model_args': margs, 'config': name, 'seed': seed, 'epoch': epoch}, out / 'best.pt')
            if epoch % 5 == 0 or epoch == 1:
                print(name, seed, 'epoch', epoch, 'val macro NLL', round(s['macro_nll'], 4), 'seconds', round(time.monotonic()-start), flush=True)
            if epoch-best_epoch >= a.patience:
                break
    model.load_state_dict(torch.load(out / 'best.pt', weights_only=True, map_location=a.device)['state_dict'])
    result = {'config': name, 'pooling': pooling, 'context': context, 'drug_representation': drug_rep, 'seed': seed, 'best_epoch': best_epoch,
              'epochs_run': epoch, 'seconds': time.monotonic()-start, 'parameters': sum(p.numel() for p in model.parameters()), 'metrics': {}}
    with (out / 'predictions.tsv').open('w') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n'); w.writerow(['sample_id', 'drug', 'split', 'kind', 'log2_lower', 'log2_upper', 'mu', 'sigma', 'nll'])
        for part, ids in (('train', train_ids), ('validation', val_ids)):
            cat, _ = evaluate(model, data, ids, a, seed=seed)
            result['metrics'][part] = summarize(cat, ids, data['drugs'])
            sidx, drug, mu, sigma, nll, kind, lo, hi = cat
            for k in range(len(nll)):
                w.writerow([ids[int(sidx[k])], data['drugs'][int(drug[k])], part, int(kind[k]), float(lo[k]), float(hi[k]), float(mu[k]), float(sigma[k]), float(nll[k])])
    result['context_stats'] = context_stats(model, data, val_ids, a)
    if pooling == 'attn':
        result['attention'] = attention_report(model, data, val_ids, a, out)
    (out / 'results.json').write_text(json.dumps(result, indent=2)+'\n')
    v = result['metrics']['validation']
    print('Completed', name, seed, 'macro', round(v['macro_nll'], 4), 'micro', round(v['micro_nll'], 4), flush=True)
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--inputs', type=Path, default=ROOT / 'mic_gnn/shared_encoder/exploratory_seed42')
    p.add_argument('--context', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--device', default='cuda:0')
    p.add_argument('--configs', nargs='+', choices=list(CONFIGS), default=list(CONFIGS))
    p.add_argument('--seeds', nargs='+', type=int, default=[42, 43, 44])
    p.add_argument('--drugs', nargs='+', default=None, help='train only these drugs (e.g. one carbapenem); default all 20')
    p.add_argument('--cv', type=Path, default=None, help='folds.tsv directory (make_mash_folds.py): run each --fold with validation = that fold')
    p.add_argument('--fold', nargs='+', type=int, default=None)
    p.add_argument('--epochs', type=int, default=120); p.add_argument('--patience', type=int, default=20)
    p.add_argument('--batch-size', type=int, default=16); p.add_argument('--width', type=int, default=64); p.add_argument('--lr', type=float, default=.001)
    a = p.parse_args(); torch.set_num_threads(2)
    if not a.device.startswith('cuda') or not torch.cuda.is_available():
        raise SystemExit('GPU requested for training; CUDA not available')
    a.output.mkdir(parents=True, exist_ok=True)
    if not json.loads((a.inputs / 'input_audit.json').read_text())['passed']:
        raise ValueError('input audit did not pass')
    data = load_inputs(a.inputs, a.context, a.device)
    if any(EXTRA.get(n, {}).get('point') for n in a.configs):
        load_point_mutations(data)
        print('point-mutation features:', len(data['point_names']), flush=True)
    npz = np.load(HERE / 'drug_features.npz')
    if list(npz['drugs']) != data['drugs']:
        raise ValueError('drug feature order differs from catalog')
    drug_features = {k: torch.from_numpy(npz[k]) for k in ('onehot', 'group', 'mol')}
    drug_features['molid'] = torch.cat((drug_features['mol'], drug_features['onehot']), 1)
    if a.drugs:
        if any(EXTRA.get(n, {}).get('drug_graph_spec') for n in a.configs):
            raise ValueError('ML-GCN configs need all 20 drugs')
        drug_features = subset_drugs(data, drug_features, a.drugs)
        print('drugs:', data['drugs'], '| train', len(data['parts']['train']), 'validation', len(data['parts']['validation']), 'pairs', data['pairs'], flush=True)
    cfg = a.output / 'config.json'
    if not cfg.exists():
        cfg.write_text(json.dumps({'drugs': data['drugs'], 'configs': CONFIGS, 'extra': EXTRA, 'drug_graph_shuffle_seed': SHUFFLE_SEED, 'args': {k: str(v) for k, v in vars(a).items()}, 'pairs': data['pairs'],
            'train_isolates': len(data['parts']['train']), 'validation_isolates': len(data['parts']['validation']),
            'context_metadata_sha256': hashlib.sha256((a.context/'metadata.json').read_bytes()).hexdigest(),
            'split': 'exploratory_species_qc_seed42 (Mash groups; near-duplicate safe)', 'cv': str(a.cv) if a.cv else None, 'test_evaluated': False,
            'point_mutation_features': data.get('point_names')}, indent=2)+'\n')
    if a.cv is None:
        for name in a.configs:
            for seed in a.seeds:
                train_one(a, name, seed, data, drug_features)
        return
    # group CV (added 2026-11-18): same isolates (train + validation of the split), validation = fold k; the per-drug
    # mean used as mu offset is recomputed from each fold's train part; sequence/variant normalisation stays as built.
    folds = {r['sample_id']: int(r['fold']) for r in csv.DictReader((a.cv / 'folds.tsv').open(), delimiter='\t')}
    root, ids = a.output, [s for s in data['labels'] if s in folds]
    for k in a.fold if a.fold is not None else sorted({f for f in folds.values() if f >= 0}):
        data['parts'] = {'train': sorted(s for s in ids if folds[s] != k), 'validation': sorted(s for s in ids if folds[s] == k)}
        a.output = root / f'fold{k}'
        for name in a.configs:
            for seed in a.seeds:
                train_one(a, name, seed, data, drug_features)
    a.output = root


if __name__ == '__main__':
    main()
