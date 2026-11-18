"""Why does the real-edge G1 branch hurt? Diagnostics on saved checkpoints (validation only).

D1 stratify per-drug NLL by carbapenemase / any beta-lactamase presence;
D2 inference-time ablation of a real-edge model (edges off, identities shuffled);
D3 attention weight on the carbapenemase node and on its G1 neighbours (meropenem/imipenem);
D4 smoothing: cosine similarity of adjacent G1 node vectors after the context layers;
D5 concentration: how much of the real-vs-no_edges gap comes from the few worst isolates.
"""
import argparse, csv, json, statistics, sys
from collections import defaultdict
from pathlib import Path
import numpy as np
import torch
import torch.nn.functional as F

HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(ROOT / 'mic_gnn/graph_model'))
from data import load_inputs, make_batch, drug_mean_from_train
from model import MultiDrugModel
from mic_loss import normal_mic_nll


def strata(data):
    nf = data['ctx_meta']['node_features']; carb = nf.index('sub_CARBAPENEM'); bl = nf.index('amr_BETA-LACTAM'); ceph = nf.index('sub_CEPHALOSPORIN')
    out = {}
    for s in data['parts']['validation']:
        f = data['ctx'][s]['node_feat'].float()
        out[s] = {'carbapenemase': bool((f[:, carb] > 0).any()), 'esbl_like': bool((f[:, ceph] > 0).any())}
    return out


def load_model(path, data, device):
    ck = torch.load(path, weights_only=True, map_location=device)
    npz = np.load(HERE / 'drug_features.npz')
    m = MultiDrugModel(drug_feat=torch.from_numpy(npz['onehot']), drug_mean=drug_mean_from_train(data), **ck['model_args']).to(device)
    m.load_state_dict(ck['state_dict']); return m.eval()


def run(model, data, ids, device, context=None, want=False, seed=0):
    keep = model.context
    if context: model.context = context
    g = torch.Generator().manual_seed(seed); res = []; att = []
    with torch.no_grad():
        for j in range(0, len(ids), 16):
            b = ids[j:j+16]; base, ctx, lab = make_batch(b, data, device, g)
            mu, sigma, a = model(base, ctx, return_attention=True)
            m = lab['mask']
            nll = torch.full(m.shape, float('nan'), device=device)
            nll[m] = normal_mic_nll(mu[m], sigma[m], lab['kind'][m], lab['lo'][m], lab['hi'][m])
            res.append(nll.cpu()); att += [x.cpu() for x in a] if want else []
    model.context = keep
    return torch.cat(res), att


def macro(nll):
    return float(torch.nanmean(nll, 0).mean())


def smoothing(model, data, ids, device):
    """Mean cosine of the two endpoints of each G1 edge, before (encoder h) and after context layers."""
    before, after = [], []
    with torch.no_grad():
        for j in range(0, len(ids), 16):
            base, ctx, _ = make_batch(ids[j:j+16], data, device)
            variant, seq, quality, family, allele = base[:5]
            h = model.encoder(torch.cat((variant, seq, quality, model.family_embedding(family), model.allele_embedding(allele)), 1))
            u = model.protein_vectors(base, ctx)
            e = ctx['edge_index']; n = ctx['nodes']
            before.append(F.cosine_similarity(h[n][e[0]], h[n][e[1]]).mean().item()); after.append(F.cosine_similarity(u[n][e[0]], u[n][e[1]]).mean().item())
    return statistics.mean(before), statistics.mean(after)


def main():
    p = argparse.ArgumentParser(); p.add_argument('--run', type=Path, required=True); p.add_argument('--context', type=Path, required=True)
    p.add_argument('--inputs', type=Path, default=ROOT / 'mic_gnn/shared_encoder/exploratory_seed42'); p.add_argument('--device', default='cuda:0')
    a = p.parse_args()
    data = load_inputs(a.inputs, a.context, a.device); drugs = data['drugs']; ids = data['parts']['validation']
    st = strata(data); nf = data['ctx_meta']['node_features']; carb_col = nf.index('sub_CARBAPENEM')
    report = {'n_validation': len(ids), 'carbapenemase_positive': sum(v['carbapenemase'] for v in st.values()),
              'esbl_like_positive': sum(v['esbl_like'] for v in st.values())}
    focus = ['meropenem', 'imipenem', 'cefoxitin', 'cefepime', 'ceftriaxone', 'ampicillin_sulbactam', 'amikacin']
    configs = ['attn_set', 'attn_noedges', 'attn_shuffled', 'attn_real']
    nlls = {}
    for c in configs:
        for seed in (42, 43, 44):
            m = load_model(a.run / c / f'seed{seed}' / 'best.pt', data, a.device)
            nll, att = run(m, data, ids, a.device, want=True, seed=seed)
            nlls[(c, seed)] = nll
            # D3 attention on carbapenemase node and its neighbours, carb+ isolates
            for drug in ('meropenem', 'imipenem'):
                d = drugs.index(drug); on, nb, rank1 = [], [], 0
                for s, A in zip(ids, att):
                    if not st[s]['carbapenemase']: continue
                    cg = data['ctx'][s]; nodes = cg['nodes'].long(); f = cg['node_feat'].float()
                    local = (f[:, carb_col] > 0).nonzero().flatten()
                    ei = cg['edge_index'].long(); neigh = set(ei[1][torch.isin(ei[0], local)].tolist()) - set(local.tolist())
                    on.append(A[nodes[local], d].sum().item()); nb.append(A[nodes[list(neigh)], d].sum().item() if neigh else 0.)
                    rank1 += int(int(A[:, d].argmax()) in set(nodes[local].tolist()))
                report.setdefault('D3_attention_carb_positive', {}).setdefault(drug, {}).setdefault(c, []).append(
                    {'seed': seed, 'mass_on_carbapenemase_node': statistics.mean(on), 'mass_on_its_G1_neighbours': statistics.mean(nb),
                     'carbapenemase_is_top1': rank1 / len(on), 'uniform_baseline': statistics.mean(1/data['graphs'][s]['family'].numel() for s in ids if st[s]['carbapenemase'])})
            if c == 'attn_real':
                # D2 inference-time ablation; D4 smoothing
                for alt in ('no_edges', 'shuffled'):
                    alt_nll, _ = run(m, data, ids, a.device, context=alt, seed=seed)
                    report.setdefault('D2_inference_ablation_attn_real', {}).setdefault(alt, []).append(
                        {'seed': seed, 'macro_trained_real': macro(nll), 'macro_when_switched': macro(alt_nll),
                         'per_drug_delta': {dr: float(torch.nanmean(alt_nll[:, drugs.index(dr)]) - torch.nanmean(nll[:, drugs.index(dr)])) for dr in focus}})
                report.setdefault('D4_adjacent_cosine', {}).setdefault('attn_real', []).append(dict(zip(('before', 'after'), smoothing(m, data, ids, a.device))))
            if c == 'attn_noedges':
                report.setdefault('D4_adjacent_cosine', {}).setdefault('attn_noedges', []).append(dict(zip(('before', 'after'), smoothing(m, data, ids, a.device))))
    # D1 stratified
    D1 = {}
    for dr in focus:
        d = drugs.index(dr); key = 'carbapenemase' if dr in ('meropenem', 'imipenem') else 'esbl_like'
        for flag in (True, False):
            sel = torch.tensor([st[s][key] == flag for s in ids])
            D1.setdefault(dr, {})[f'{key}={flag}'] = {'n': int((sel & ~torch.isnan(nlls[('attn_real', 42)][:, d])).sum()),
                **{c: statistics.mean(float(torch.nanmean(nlls[(c, s)][sel, d])) for s in (42, 43, 44)) for c in configs}}
    report['D1_stratified_nll'] = D1
    # D5 concentration: contribution of worst isolates to real - no_edges gap (meropenem, imipenem, cefoxitin)
    D5 = {}
    for dr in ('meropenem', 'imipenem', 'cefoxitin'):
        d = drugs.index(dr)
        diff = torch.stack([nlls[('attn_real', s)][:, d] - nlls[('attn_noedges', s)][:, d] for s in (42, 43, 44)]).mean(0)
        ok = ~torch.isnan(diff); v = diff[ok]; order = v.argsort(descending=True); sids = [s for s, k in zip(ids, ok.tolist()) if k]
        D5[dr] = {'mean_gap': float(v.mean()), 'n': int(ok.sum()), 'share_of_total_gap_from_top5': float(v[order[:5]].sum() / v.sum()),
                  'top5': [{'sample': sids[i], 'gap': float(v[i]), 'carbapenemase': st[sids[i]]['carbapenemase'],
                            'label': data['labels'][sids[i]]['kind'][d].item(), 'lo': data['labels'][sids[i]]['lo'][d].item(), 'hi': data['labels'][sids[i]]['hi'][d].item()} for i in order[:5].tolist()]}
    report['D5_gap_concentration'] = D5
    (a.run / 'diagnose_g1.json').write_text(json.dumps(report, indent=1) + '\n')
    print(json.dumps(report, indent=1))


if __name__ == '__main__':
    main()
