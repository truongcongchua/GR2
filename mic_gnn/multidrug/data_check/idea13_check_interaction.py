"""Idea 13 section 15 (2/12/2026): is there non-additive structure for a learned interaction graph to use?
Features: locus_all.npz presence columns with >= 5 fold-train isolates. Models: A logistic L2, B gradient boosting depth 1, C gradient boosting depth 3
(200 trees, lr .05, subsample .8, same seed). S/R labels, 5 Mash folds, binary log-loss, drugs with R share in [.08, .92]. interaction = C - B (negative = helps).
  python data_check/idea13_check_interaction.py
"""
import csv, sys, collections
from pathlib import Path
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import GradientBoostingClassifier
HERE = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE / 'me_noenz_check'))
import sir
labels, bp = sir.load()
fold_of = {r['sample_id']: int(r['fold']) for r in csv.DictReader((HERE.parent / 'data/splits/mash_cv5_seed42/folds.tsv').open(), delimiter='\t')}
z = np.load(HERE / 'locus_all.npz', allow_pickle=True); row = {s: i for i, s in enumerate(z['sample_ids'])}; X = z['X'].astype(np.float32)
drugs = sorted({d for (_, d) in labels})
ll = lambda y, p: float(-np.mean(y * np.log(np.clip(p, 1e-6, 1 - 1e-6)) + (1 - y) * np.log(np.clip(1 - p, 1e-6, 1 - 1e-6))))
res = {}
for d in drugs:
    pairs = [(s, labels[(s, d)] == 'R') for s in fold_of if labels.get((s, d)) in ('S', 'R') and s in row]
    if len(pairs) < 300: continue
    rs = np.mean([y for _, y in pairs])
    if not .08 <= rs <= .92: continue
    out = {}
    for g in range(5):
        tr = [(s, y) for s, y in pairs if fold_of[s] != g]; va = [(s, y) for s, y in pairs if fold_of[s] == g]
        cols = X[[row[s] for s, _ in tr]].sum(0) >= 5
        Xtr = X[[row[s] for s, _ in tr]][:, cols]; Xva = X[[row[s] for s, _ in va]][:, cols]
        ytr = np.array([y for _, y in tr], int); yva = np.array([y for _, y in va], float)
        if ytr.min() == ytr.max(): continue
        pa = LogisticRegression(C=1., max_iter=3000).fit(Xtr, ytr).predict_proba(Xva)[:, 1]
        pb = GradientBoostingClassifier(n_estimators=200, learning_rate=.05, max_depth=1, subsample=.8, random_state=0).fit(Xtr, ytr).predict_proba(Xva)[:, 1]
        pc = GradientBoostingClassifier(n_estimators=200, learning_rate=.05, max_depth=3, subsample=.8, random_state=0).fit(Xtr, ytr).predict_proba(Xva)[:, 1]
        out[g] = (ll(yva, pa), ll(yva, pb), ll(yva, pc))
    res[d] = (rs, out)
    inter = [out[g][2] - out[g][1] for g in sorted(out)]
    print(f'{d:30s} R={100*rs:3.0f}% n={len(pairs)}  logistic {np.mean([out[g][0] for g in out]):.3f}  depth1 {np.mean([out[g][1] for g in out]):.3f}  depth3 {np.mean([out[g][2] for g in out]):.3f}  '
          f'C-B per fold {np.round(inter, 3).tolist()}', flush=True)
folds = range(5)
CB = {g: np.mean([res[d][1][g][2] - res[d][1][g][1] for d in res if g in res[d][1]]) for g in folds}
BA = {g: np.mean([res[d][1][g][1] - res[d][1][g][0] for d in res if g in res[d][1]]) for g in folds}
print('\nmean over eligible drugs, C - B per fold:', {g: round(v, 4) for g, v in CB.items()}, ' folds <= -0.02:', sum(v <= -.02 for v in CB.values()), '/5  folds < 0:', sum(v < 0 for v in CB.values()), '/5')
print('mean over eligible drugs, B - A per fold:', {g: round(v, 4) for g, v in BA.items()})
strong = [d for d in res if sum((res[d][1][g][2] - res[d][1][g][1]) <= -.03 for g in res[d][1]) >= 4]
print('drugs with C - B <= -0.03 in >= 4/5 folds:', strong, ' (', len(strong), ')')
