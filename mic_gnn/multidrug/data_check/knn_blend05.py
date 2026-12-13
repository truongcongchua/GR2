"""Idea 11, level 0.5 (2026-11-22): learned gate on out-of-fold predictions, no GNN training.
Same lookup as knn_blend0(_nested).py (profile keys, value = neighbour interval spread by the model's bin probabilities).
Two neighbour estimates per pair: identical profile (beta = inf) and soft (beta = 5). Blend:
  p = l0 * p_model + l1 * N_inf / W_inf + l2 * N_5 / W_5,  (l0, l1, l2) = softmax(0, t1.x + b1, t2.x + b2)
  (a component with W = 0 is switched off). x has no label information:
  gate_drug: drug one-hot + profile empty flag
  gate_full: gate_drug + log1p(W_inf), log1p(W_5), entropy of p_model, entropy of each neighbour distribution,
             total variation between p_model and each neighbour distribution
Fit for fold g on the validation pairs of the other folds h (store minus {g, h}), weight 1 / (pairs of the drug) so the
loss is the macro NLL, L2 1e-2, b init -2 (start near the model), L-BFGS. Applied to fold g with store minus {g}.
Writes pseudo-runs runs/knn_blend05/<gate>/.

  /media/data3/users/luongdth/anaconda3/envs/gr2/bin/python data_check/knn_blend05.py --run runs/cpu_idea10_e/T1_real_e1_disc
"""
import argparse, collections, csv, json, sys
from pathlib import Path
import numpy as np, torch
HERE = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(HERE)); sys.path.insert(0, str(Path(__file__).resolve().parent)); sys.path.insert(0, str(HERE / 'me_noenz_check'))
from error_budget import profile
from knn_blend0 import interval, bin_mask, FOLDS
BETAS = (np.inf, 5.)


def entropy(Q):
    Q = np.clip(Q, 1e-12, 1); return -(Q * np.log(Q)).sum(1) / np.log(Q.shape[1])


def main():
    p = argparse.ArgumentParser(); p.add_argument('--run', required=True); p.add_argument('--out', default='runs/knn_blend05')
    p.add_argument('--l2', type=float, default=1e-2); a = p.parse_args()
    torch.set_default_dtype(torch.float64)
    run = Path(a.run); fold_of = {r['sample_id']: int(r['fold']) for r in csv.DictReader(FOLDS.open(), delimiter='\t')}
    lab = {}
    for f in sorted(run.glob('fold*/seed42/predictions.tsv')):
        for r in csv.DictReader(f.open(), delimiter='\t'):
            lab[(r['sample_id'], r['drug'])] = interval(int(r['kind']), float(r['log2_lower']), float(r['log2_upper']))
    drugs = sorted({d for _, d in lab}); di = {d: j for j, d in enumerate(drugs)}; prof = {k: profile(*k) for k in lab}
    S = {}
    for d in drugs:
        items = [(fold_of[s], prof[(s, d)], iv) for (s, dd), iv in lab.items() if dd == d and s in fold_of]
        keys = sorted({k for _, k, _ in items}); ivs = sorted({iv for _, _, iv in items})
        ki = {k: j for j, k in enumerate(keys)}; ii = {v: j for j, v in enumerate(ivs)}
        C = {f: np.zeros((len(keys), len(ivs))) for f in (-1, 0, 1, 2, 3, 4)}
        for fo, k, iv in items: C[fo][ki[k], ii[iv]] += 1
        J = np.array([[1. if not (set(k1) | set(k2)) else len(set(k1) & set(k2)) / len(set(k1) | set(k2)) for k2 in keys] for k1 in keys])
        S[d] = dict(ki=ki, ivs=ivs, C=C, K={b: (J == 1.).astype(float) if b == np.inf else np.exp(b * (J - 1.)) for b in BETAS})
    blocks = []
    for f in sorted(run.glob('fold*/seed*/probs.tsv')):
        fo, seed = int(f.parts[-3][4:]), f.parts[-2]; cuts = json.loads((f.parent / 'bins.json').read_text())['cuts']
        by = collections.defaultdict(list)
        for x in csv.DictReader(f.open(), delimiter='\t'):
            by[x['drug']].append((x['sample_id'], np.array([float(v) for v in x['probs'].split(';')])))
        for d, rows in by.items():
            P = np.array([r[1] for r in rows]); Pp = P + 1e-6
            MT = np.array([bin_mask(cuts, *lab[(s, d)]) for s, _ in rows], float)
            M = np.array([bin_mask(cuts, *iv) for iv in S[d]['ivs']], float)
            blocks.append(dict(fold=fo, seed=seed, drug=d, samples=[s for s, _ in rows], P=P, Pp=Pp, M=M, MT=MT, den=Pp @ M.T,
                               kidx=np.array([S[d]['ki'][prof[(s, d)]] for s, _ in rows]), empty=np.array([len(prof[(s, d)]) == 0 for s, _ in rows], float)))
    folds = sorted({b['fold'] for b in blocks}); cache = {}

    def comps(bi, excl):
        """per block: model dist, neighbour dists (normalised), weights, features (without drug one-hot), true-bin masks."""
        ck = (bi, excl)
        if ck in cache: return cache[ck]
        b = blocks[bi]; st = S[b['drug']]; Cs = sum(st['C'][f] for f in st['C'] if f not in excl)
        dists, Ws = [], []
        for beta in BETAS:
            w = (st['K'][beta] @ Cs)[b['kidx']]; W = w.sum(1)
            N = b['Pp'] * ((w / b['den']) @ b['M']); Q = np.where(W[:, None] > 0, N / np.maximum(W, 1e-12)[:, None], b['P'])
            dists.append(Q); Ws.append(W)
        H0 = entropy(b['P'])
        feat = [b['empty'], np.log1p(Ws[0]), np.log1p(Ws[1]), H0, entropy(dists[0]), entropy(dists[1]),
                .5 * np.abs(b['P'] - dists[0]).sum(1), .5 * np.abs(b['P'] - dists[1]).sum(1)]
        out = dict(P=b['P'], Q=dists, W=Ws, F=np.stack(feat, 1), MT=b['MT']); cache[ck] = out
        return out

    def design(bi, excl, gate):
        c = comps(bi, excl); b = blocks[bi]; n = len(b['samples'])
        oh = np.zeros((n, len(drugs))); oh[:, di[b['drug']]] = 1
        X = np.concatenate([oh, c['F'][:, :1]] + ([c['F'][:, 1:]] if gate == 'gate_full' else []), 1)
        mass = np.stack([(c['P'] * c['MT']).sum(1), (c['Q'][0] * c['MT']).sum(1), (c['Q'][1] * c['MT']).sum(1)], 1)
        on = np.stack([np.ones(n), c['W'][0] > 0, c['W'][1] > 0], 1)
        return X, mass, on, c

    def forward(theta, bias, X, on):
        z = torch.cat([torch.zeros(len(X), 1), X @ theta + bias], 1)
        z = z.masked_fill(~on, -torch.inf); return torch.softmax(z, 1)

    for gate in ('gate_drug', 'gate_full'):
        od0 = Path(a.out) / gate; summary = {}
        for g in folds:
            Xs, Ms, Os, ws = [], [], [], []
            for bi, b in enumerate(blocks):
                if b['fold'] == g: continue
                X, mass, on, _ = design(bi, frozenset({g, b['fold']}), gate); Xs.append(X); Ms.append(mass); Os.append(on); ws.append([b['drug']] * len(X))
            X = np.concatenate(Xs); mass = np.concatenate(Ms); on = np.concatenate(Os).astype(bool); dl = np.concatenate(ws)
            cnt = collections.Counter(dl); wt = np.array([1. / cnt[d] for d in dl]); wt /= wt.sum()
            nd = len(drugs) + 1; mu = X[:, nd:].mean(0) if X.shape[1] > nd else None; sd = X[:, nd:].std(0) + 1e-9 if X.shape[1] > nd else None
            norm = (lambda Z: np.concatenate([Z[:, :nd], (Z[:, nd:] - mu) / sd], 1)) if mu is not None else (lambda Z: Z)
            Xt, Mt, Ot, Wt = torch.tensor(norm(X)), torch.tensor(mass), torch.tensor(on), torch.tensor(wt)
            theta = torch.zeros(X.shape[1], 2, requires_grad=True); bias = torch.full((2,), -2., requires_grad=True)
            opt = torch.optim.LBFGS([theta, bias], max_iter=500, line_search_fn='strong_wolfe')
            def closure():
                opt.zero_grad(); lam = forward(theta, bias, Xt, Ot)
                loss = -(Wt * torch.log((lam * Mt).sum(1).clamp_min(1e-12))).sum() + a.l2 * (theta ** 2).sum()
                loss.backward(); return loss
            for _ in range(3): opt.step(closure)
            # apply to fold g
            lam_mean = []
            for bi, b in enumerate(blocks):
                if b['fold'] != g: continue
                X, mass, on, c = design(bi, frozenset({g}), gate)
                with torch.no_grad(): lam = forward(theta, bias, torch.tensor(norm(X)), torch.tensor(on.astype(bool))).numpy()
                Q = lam[:, :1] * c['P'] + lam[:, 1:2] * c['Q'][0] + lam[:, 2:3] * c['Q'][1]
                v = -np.log(np.maximum((lam * mass).sum(1), 1e-12)); lam_mean.append((b['drug'], lam))
                od = od0 / f'fold{g}' / b['seed']; od.mkdir(parents=True, exist_ok=True)
                newp = not (od / 'predictions.tsv').exists()
                with (od / 'predictions.tsv').open('a') as fp, (od / 'probs.tsv').open('a') as fq:
                    wp = csv.writer(fp, delimiter='\t', lineterminator='\n'); wq = csv.writer(fq, delimiter='\t', lineterminator='\n')
                    if newp:
                        wp.writerow(['sample_id', 'drug', 'split', 'kind', 'log2_lower', 'log2_upper', 'mu', 'sigma', 'nll', 'nll_interval', 'lambda_model']); wq.writerow(['sample_id', 'drug', 'probs'])
                    for i, s in enumerate(b['samples']):
                        lo, hi = lab[(s, b['drug'])]; ex = np.isfinite(lo) and hi - lo == 1
                        wp.writerow([s, b['drug'], 'validation', 0 if ex else (1 if lo == -np.inf else 2), lo, hi, '', '', v[i], v[i], round(float(lam[i, 0]), 4)])
                        wq.writerow([s, b['drug'], ';'.join(f'{x:.5g}' for x in Q[i])])
                (od / 'bins.json').write_text((run / f'fold{g}' / b['seed'] / 'bins.json').read_text())
            per = collections.defaultdict(list)
            for d, lam in lam_mean: per[d].append(lam[:, 0])
            summary[g] = {d: round(float(np.concatenate(x).mean()), 2) for d, x in per.items()}
            print(gate, 'fold', g, 'mean model weight per drug:', summary[g], flush=True)
        (od0 / 'model_weight.json').write_text(json.dumps(summary, indent=1))


if __name__ == '__main__':
    main()
