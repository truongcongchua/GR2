"""F1 simulation: per-drug threshold shift on the predicted median, chosen on the OTHER folds' validation (cross-fold), all 20 drugs."""
import sys, csv, collections
from pathlib import Path
import numpy as np
M = Path('/media/data3/users/luongdth/KLEBSIELLA/mic_gnn/multidrug'); sys.path.insert(0, str(M))
import sir
from analyze_me_genes import enzyme, BETA, ST
labels, bp = sir.load()
st = {r['sample_id']: r['group_id'] for r in csv.DictReader(ST.open(), delimiter='\t')}
root = M/'runs/cpu_idea10_e'/sys.argv[1]; shift = float(sys.argv[2]) if len(sys.argv) > 2 else 0
P = []
for f in sorted(root.glob('fold*/seed*/predictions.tsv')):
    fold = f.parts[-3]
    for x in csv.DictReader(f.open(), delimiter='\t'):
        t = labels.get((x['sample_id'], x['drug']))
        if x['split'] == 'validation' and t in ('S', 'R'):
            P.append((fold, x['sample_id'], x['drug'], t, float(x['mu']) + shift))
drugs = sorted({p[2] for p in P}); folds = sorted({p[0] for p in P})
D = list(np.arange(-3, 3.01, 1.))
def err(ps, d):  # returns (#R->S, #R, #S->R, #S) with R called if rounded mu >= r_bp + d, S if <= s_bp + d
    a = np.zeros(4)
    for _, s, dr, t, mu in ps:
        c = str(sir.predicted_class(mu - d, dr, bp))
        if t == 'R': a[0] += c == 'S'; a[1] += 1
        else: a[2] += c == 'R'; a[3] += 1
    return a
by = collections.defaultdict(list)
for p in P: by[(p[0], p[2])].append(p)
for rule in ['balanced', 'vme_cap']:
    tot0 = np.zeros(4); tot1 = np.zeros(4); sub0 = np.zeros(4); sub1 = np.zeros(4); chosen = collections.defaultdict(list)
    for fo in folds:
        for dr in drugs:
            other = [p for f2 in folds if f2 != fo for p in by[(f2, dr)]]
            E = {d: err(other, d) for d in D}
            v = lambda a: a[0]/max(a[1], 1); m = lambda a: a[2]/max(a[3], 1)
            if rule == 'balanced':
                best = min(D, key=lambda d: (v(E[d]) + m(E[d]), abs(d)))
            else:   # lowest ME with VME <= VME(0) + 1 pp
                ok = [d for d in D if v(E[d]) <= v(E[0.]) + .01]
                best = min(ok, key=lambda d: (m(E[d]), abs(d)))
            chosen[dr].append(best)
            held = by[(fo, dr)]
            tot0 += err(held, 0.); tot1 += err(held, best)
            if dr in BETA:
                sb = [p for p in held if not enzyme(p[1]) and st.get(p[1]) != 'ST258']
                sub0 += err(sb, 0.); sub1 += err(sb, best)
    f = lambda a: f'VME {100*a[0]/a[1]:.1f} / ME {100*a[2]/a[3]:.1f}'
    print(f'{sys.argv[1]} rule={rule}: all 20 drugs  {f(tot0)} -> {f(tot1)};  beta-lactam no-enzyme other-ST  {f(sub0)} -> {f(sub1)}')
    print('   shift per drug (5 folds):', {d: chosen[d] for d in drugs if any(chosen[d])})
