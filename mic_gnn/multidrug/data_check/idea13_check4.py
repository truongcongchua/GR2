"""Idea 13, check 4 (2/12/2026): gyrA x parC interaction feature for quinolones, simple logistic model (pre-registered in Idea 13).
Features (binary): each gyrA/parC point mutation symbol seen >= 5 times in the fold's train, acquired PMQR genes (qnr*, aac(6')-Ib-cr, oqx*, qep*),
plus point mutations of other quinolone-relevant genes (acrR, ramR, marR, soxR...) pooled into 'other_pm'. Variant B adds products
gyrA_any*parC_any, gyrA83*parC80, gyrA87*parC80 (and the variant with parC_any alone is already in A). L2 logistic, C = 1.
Labels: S/R of ciprofloxacin and levofloxacin (I excluded). 5 Mash folds, train = every other fold incl. pinned -1. Metric: binary log-loss.
  python data_check/idea13_check4.py
"""
import collections, csv, sys, re
from pathlib import Path
import numpy as np
from sklearn.linear_model import LogisticRegression
HERE = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE / 'me_noenz_check'))
from analyze_me_genes import amr
import sir
labels, bp = sir.load()
fold_of = {r['sample_id']: int(r['fold']) for r in csv.DictReader((HERE.parent / 'data/splits/mash_cv5_seed42/folds.tsv').open(), delimiter='\t')}
samples = sorted(fold_of)
pm = {}; pmqr = {}
for s in samples:
    P, Q = set(), set()
    for r in amr(s):
        sym, m = r['Element symbol'], r['Method']
        if m.startswith('POINT'): P.add(sym)
        elif r['Type'] == 'AMR' and re.match(r"^(qnr|aac\(6'\)-Ib-cr|oqx|qep)", sym): Q.add(re.sub(r'\d+$', '', sym) if sym.startswith('qnr') else sym)
    pm[s], pmqr[s] = P, Q
num = lambda sym, g: re.match(g + r'_[A-Z](\d+)', sym)
def feats(s, keep, inter):
    P = pm[s]; x = {k: float(k in P) for k in keep if k in keep}
    for q in ('qnr', 'oqxA', 'oqxB', "aac(6')-Ib-cr", 'qep'):
        x['pmqr:' + q] = float(any(g.startswith(q) for g in pmqr[s]))
    x['other_pm'] = float(any(not p.startswith(('gyrA', 'parC', 'gyrB', 'parE')) for p in P))
    ga = any(p.startswith('gyrA') for p in P); pc = any(p.startswith('parC') for p in P)
    x['gyrA_any'], x['parC_any'] = float(ga), float(pc)
    if inter:
        g83 = any(num(p, 'gyrA') and num(p, 'gyrA').group(1) == '83' for p in P); g87 = any(num(p, 'gyrA') and num(p, 'gyrA').group(1) == '87' for p in P)
        p80 = any(num(p, 'parC') and num(p, 'parC').group(1) == '80' for p in P)
        x['gyrA_any*parC_any'] = float(ga and pc); x['gyrA83*parC80'] = float(g83 and p80); x['gyrA87*parC80'] = float(g87 and p80)
    return x
res = collections.defaultdict(dict)
for drug in ('ciprofloxacin', 'levofloxacin'):
    pairs = [(s, 1 if labels[(s, drug)] == 'R' else 0) for s in samples if labels.get((s, drug)) in ('S', 'R')]
    print(drug, 'pairs', len(pairs), 'R share %.2f' % np.mean([y for _, y in pairs]))
    for g in range(5):
        tr = [(s, y) for s, y in pairs if fold_of[s] != g]; va = [(s, y) for s, y in pairs if fold_of[s] == g]
        cnt = collections.Counter(p for s, _ in tr for p in pm[s] if p.startswith(('gyrA', 'parC', 'gyrB', 'parE')))
        keep = sorted(p for p, c in cnt.items() if c >= 5)
        out = {}
        for name, inter in (('additive', False), ('interaction', True)):
            F0 = [feats(s, keep, inter) for s, _ in tr + va]; cols = sorted({k for f in F0 for k in f})
            X = np.array([[f.get(c, 0.) for c in cols] for f in F0]); ytr = np.array([y for _, y in tr]); yva = np.array([y for _, y in va])
            Xtr, Xva = X[:len(tr)], X[len(tr):]
            clf = LogisticRegression(C=1., max_iter=2000).fit(Xtr, ytr)
            p = np.clip(clf.predict_proba(Xva)[:, 1], 1e-6, 1 - 1e-6)
            out[name] = float(-np.mean(yva * np.log(p) + (1 - yva) * np.log(1 - p)))
        res[drug][g] = out
        print(f'  fold {g} n_val={len(va)} additive {out["additive"]:.4f}  interaction {out["interaction"]:.4f}  delta {out["interaction"]-out["additive"]:+.4f}')
d = np.array([[res[dr][g]['interaction'] - res[dr][g]['additive'] for g in range(5)] for dr in res]).mean(0)
print('mean over the two drugs, delta per fold:', np.round(d, 4), ' folds with delta < -0.01:', int((d < -.01).sum()), '/ 5')
