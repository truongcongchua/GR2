"""Fold-aware paired bootstrap (plan step 2, 2026-11-22). Metric: mean over the 5 folds of the fold's macro NLL
(mean per drug, then mean over drugs) on the validation isolates of that fold, averaged over seeds.
Each resample draws, inside every fold, validation isolates with replacement (same isolates for A and B).
Negative = B better than A. Reports the mean difference, a 95% interval, P(B better), the number of folds with B lower
in the point estimate, and per drug group. Column: nll_interval (the interval-likelihood NLL, comparable across Normal and discrete heads).

  python me_noenz_check/paired_bootstrap_folds.py --a runs/cpu_idea10_e/T1_real_node_int --b runs/cpu_idea10_e/T1_real_e1_disc
"""
import argparse, csv, sys
from collections import defaultdict
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(HERE))
from build_drug_features import GROUPS
GROUP_OF = {d: g for g, ds in GROUPS.items() for d in ds}


def load(run, col):
    out = defaultdict(dict)            # fold -> seed -> {sample: {drug: nll}}
    for f in sorted(Path(run).glob('fold*/seed*/predictions.tsv')):
        nll = defaultdict(dict)
        for r in csv.DictReader(f.open(), delimiter='\t'):
            if r['split'] == 'validation':
                nll[r['sample_id']][r['drug']] = float(r[col])
        out[f.parts[-3]][f.parts[-2]] = nll
    return out


def fold_matrix(seeds, samples, drugs):
    M = np.full((len(seeds), len(samples), len(drugs)), np.nan)
    for k, nll in enumerate(seeds.values()):
        for i, s in enumerate(samples):
            for j, d in enumerate(drugs):
                M[k, i, j] = nll[s].get(d, np.nan)
    return M.mean(0)                    # seed mean, (isolates, drugs)


def macro(M, idx, cols=None):
    X = M[idx] if cols is None else M[idx][:, cols]
    return np.nanmean(np.nanmean(X, 0))


def main():
    p = argparse.ArgumentParser(); p.add_argument('--a', required=True); p.add_argument('--b', required=True)
    p.add_argument('--col', default='nll_interval'); p.add_argument('--n', type=int, default=2000); a = p.parse_args()
    A, B = load(a.a, a.col), load(a.b, a.col); folds = sorted(set(A) & set(B))
    drugs = sorted({d for f in folds for s in next(iter(A[f].values())).values() for d in s})
    groups = sorted({GROUP_OF.get(d, 'other') for d in drugs})
    gcols = {g: [j for j, d in enumerate(drugs) if GROUP_OF.get(d, 'other') == g] for g in groups}
    data = []
    for f in folds:
        samples = sorted(next(iter(A[f].values())))
        data.append((fold_matrix(A[f], samples, drugs), fold_matrix(B[f], samples, drugs)))
    pt = [macro(b, np.arange(len(b))) - macro(x, np.arange(len(x))) for x, b in data]
    rng = np.random.default_rng(0); res = np.zeros((a.n, 1 + len(groups)))
    for t in range(a.n):
        d_all, d_g = [], []
        for x, b in data:
            idx = rng.integers(0, len(x), len(x))
            d_all.append(macro(b, idx) - macro(x, idx)); d_g.append([macro(b, idx, gcols[g]) - macro(x, idx, gcols[g]) for g in groups])
        res[t, 0] = np.mean(d_all); res[t, 1:] = np.mean(d_g, 0)
    lo, hi = np.percentile(res, [2.5, 97.5], axis=0)
    print(f'A = {a.a}\nB = {a.b}   (metric {a.col}; negative = B better)')
    print('per fold (point):', ' '.join(f'{v:+.3f}' for v in pt), f'| B lower in {sum(v < 0 for v in pt)}/{len(pt)} folds')
    print(f'overall: mean diff {res[:, 0].mean():+.4f}  95% [{lo[0]:+.4f}, {hi[0]:+.4f}]  P(B better) {np.mean(res[:, 0] < 0):.3f}')
    for k, g in enumerate(groups, 1):
        print(f'  {g:16s} {res[:, k].mean():+.4f}  [{lo[k]:+.4f}, {hi[k]:+.4f}]  P(B better) {np.mean(res[:, k] < 0):.3f}')


if __name__ == '__main__':
    main()
