"""Breakdown of a knn_blend0 variant vs the model: per drug, exact vs censored part, ST seen / unseen in fold-train,
P(true bin) on exact labels.  python data_check/knn_blend0_report.py runs/knn_blend0/none runs/knn_blend0/profile"""
import csv, sys, collections
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'me_noenz_check')); import f1_quantile as F
FOLDS = Path(__file__).resolve().parents[2] / 'data/splits/mash_cv5_seed42/folds.tsv'
fold_of = {r['sample_id']: int(r['fold']) for r in csv.DictReader(FOLDS.open(), delimiter='\t')}
def load(run):
    out = {}
    for f in Path(run).glob('fold*/seed*/predictions.tsv'):
        for r in csv.DictReader(f.open(), delimiter='\t'):
            out[(f.parts[-3], f.parts[-2], r['sample_id'], r['drug'])] = (float(r['nll_interval']), r['kind'] == '0')
    return out
A, B = load(sys.argv[1]), load(sys.argv[2])
seen = {}
for s, fo in fold_of.items():
    others = {F.st.get(t) for t, f2 in fold_of.items() if f2 != fo}
    seen[s] = F.st.get(s) in others
def macro(keys, X):
    by = collections.defaultdict(list)
    for k in keys: by[k[3]].append(X[k][0])
    return np.mean([np.mean(v) for v in by.values()]), len(keys)
keys = list(A)
def show(name, ks):
    a, n = macro(ks, A); b, _ = macro(ks, B); print(f'{name:34s} n={n:6d}  model {a:.3f}  blend {b:.3f}  diff {b-a:+.4f}')
show('all', keys)
show('exact labels', [k for k in keys if A[k][1]]); show('censored labels', [k for k in keys if not A[k][1]])
show('ST seen in fold-train', [k for k in keys if seen[k[2]]]); show('ST NOT seen in fold-train', [k for k in keys if not seen[k[2]]])
print('isolates with ST unseen:', sum(not seen[s] for s, f in fold_of.items() if f >= 0), 'of', sum(f >= 0 for f in fold_of.values()))
# exact-part contribution to macro (share of total as docs/03: sum over exact pairs / pairs per drug)
print('\nper drug (diff, mean nll per pair):')
for d in sorted({k[3] for k in keys}):
    ks = [k for k in keys if k[3] == d]; a = np.mean([A[k][0] for k in ks]); b = np.mean([B[k][0] for k in ks])
    print(f'  {d:30s} {a:.3f} -> {b:.3f}  {b-a:+.3f}')
