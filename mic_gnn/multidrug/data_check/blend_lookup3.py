"""Three-class version of blend_lookup.py, comparable to F1 (docs/03 section 5.11).
Model gives P(S), P(I), P(R) from the bins distribution; the lookup gives the S/I/R rates of the pair's drug-matching
AMRFinder profile on the OTHER folds (>= 3 isolates with any S/I/R label, else the model's values).
P_c = w * P_model_c + (1 - w) * P_look_c. Call R if P_R >= tau_d, else S if P_S >= 1 - tau_d, else I (one tau moves both boundaries, as the quantile of F1; P per bin class under the standard rounding) (w = 1, tau = 0.5 = median rule).
tau_d per drug on the other folds: lowest ME with VME <= VME(w = 1, tau = 0.5) + 1 pp (the F1 rule, now on the blend).
Reports all-drug VME/ME and the VME gate per drug group.

  python data_check/blend_lookup3.py --run runs/cpu_idea10_e/T1_real_e1_disc
"""
import argparse, collections, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent)); sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'me_noenz_check'))
import f1_quantile as F
from error_budget import profile
TAUS = [round(x, 2) for x in np.arange(.1, .91, .05)]


def main():
    p = argparse.ArgumentParser(); p.add_argument('--run', required=True); a = p.parse_args()
    rows = F.load(a.run); folds = sorted({r[0] for r in rows}); drugs = sorted({r[3] for r in rows})
    fold_of = {r[2]: r[0] for r in rows}; cnt = collections.defaultdict(collections.Counter); prof = {}
    for (s, d), l in F.labels.items():
        if s in fold_of and l in ('S', 'I', 'R'):
            pr = profile(s, d); prof[(s, d)] = pr; cnt[(fold_of[s], d, pr)][l] += 1
    recs = []
    for fo, seed, s, d, l, cdf, edges in rows:
        cls = np.array([str(c) for c in F.sir.predicted_class(edges, d, F.bp)])     # class of each bin under the standard rounding rule
        pb = np.diff(np.concatenate(([0.], cdf))); pR = pb[cls == 'R'].sum(); pS = pb[cls == 'S'].sum(); pm = np.array([pS, 1 - pS - pR, pR])
        c = collections.Counter()
        for f2 in folds:
            if f2 != fo: c.update(cnt[(f2, d, prof[(s, d)])])
        n = sum(c.values()); pl = np.array([c['S'], c['I'], c['R']]) / n if n >= 3 else pm
        recs.append((fo, d, l, pm, pl, F.st.get(s) == 'ST258'))
    by = collections.defaultdict(list)
    for r in recs: by[(r[0], r[1])].append(r)
    def calls(rs, w, tau):
        P = np.array([w*r[3] + (1-w)*r[4] for r in rs])
        return np.where(P[:, 2] >= tau, 'R', np.where(P[:, 0] >= 1 - tau, 'S', 'I'))   # consistent: same tau moves both boundaries (as F1)
    def vm(rs, c):
        y = np.array([r[2] for r in rs]); R = (y == 'R').sum(); S = (y == 'S').sum()
        return 100*((y == 'R') & (c == 'S')).sum()/max(R, 1), 100*((y == 'S') & (c == 'R')).sum()/max(S, 1)
    for w in (1., .75, .5, .25):
        allc = {}; base = {}
        for fo in folds:
            for d in drugs:
                other = [r for f2 in folds if f2 != fo for r in by[(f2, d)]]; held = by[(fo, d)]
                v0 = vm(other, calls(other, 1., .5))[0]
                ok = [t for t in TAUS if vm(other, calls(other, w, t))[0] <= v0 + 1.0] or [.5]
                t = min(ok, key=lambda t: (vm(other, calls(other, w, t))[1], abs(t - .5)))
                allc[(fo, d)] = calls(held, w, t); base[(fo, d)] = calls(held, w, .5)
        rs = [r for k in allc for r in by[k]]; c = np.concatenate([allc[k] for k in allc]); c5 = np.concatenate([base[k] for k in allc])
        v, m = vm(rs, c); v5, m5 = vm(rs, c5)
        gl = []
        for g, ds in F.GROUPS.items():
            idx = [i for i, r in enumerate(rs) if r[1] in ds]; sub = [rs[i] for i in idx]
            gl.append(f'{g}:{vm(sub, c[idx])[0]:.1f}')
        sub = [i for i, r in enumerate(rs) if r[5]]
        print(f'w={w:<5} tau 0.5: VME {v5:.1f} ME {m5:.1f} | tuned: VME {v:.1f} ME {m:.1f} | ST258 ME {vm([rs[i] for i in sub], c[sub])[1]:.1f} | group VME ' + ' '.join(gl))


if __name__ == '__main__':
    main()
