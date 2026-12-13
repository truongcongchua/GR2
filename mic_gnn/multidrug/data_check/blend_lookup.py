"""Follow-up of the error budget (2026-11-22): does blending the model's P(R) with a mechanism-profile lookup help?
P_look = R rate of the pair's drug-matching AMRFinder profile on the OTHER folds (>= 3 isolates, else the model's P(R)).
P = w * P_model + (1 - w) * P_look. Binary call R if P >= tau_d, else S (I calls ignored for every config alike).
tau_d is chosen per drug on the other folds: lowest ME with VME <= VME of the model alone at tau 0.5 + 1 pp.
w = 1 is the model alone under the same procedure (comparable to F1, not identical, because I is not used here).

  python data_check/blend_lookup.py --run runs/cpu_idea10_e/T1_real_e1_disc
"""
import argparse, collections, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent)); sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'me_noenz_check'))
import f1_quantile as F
from error_budget import profile
from sklearn.metrics import roc_auc_score
TAUS = [round(x, 2) for x in np.arange(.1, .91, .05)]


def main():
    p = argparse.ArgumentParser(); p.add_argument('--run', required=True); a = p.parse_args()
    rows = F.load(a.run); folds = sorted({r[0] for r in rows}); drugs = sorted({r[3] for r in rows})
    fold_of = {r[2]: r[0] for r in rows}; cnt = collections.defaultdict(lambda: [0, 0]); prof = {}
    for (s, d), l in F.labels.items():
        if l in ('S', 'R') and s in fold_of:
            pr = profile(s, d); prof[(s, d)] = pr; cnt[(fold_of[s], d, pr)][0] += l == 'R'; cnt[(fold_of[s], d, pr)][1] += 1
    recs = []
    for fo, seed, s, d, l, cdf, edges in rows:
        k = int(np.searchsorted(edges, F.bp[d][1] - 1e-9)); pm = 1 - (cdf[k - 1] if k > 0 else 0.)
        R = sum(cnt[(f2, d, prof[(s, d)])][0] for f2 in folds if f2 != fo); n = sum(cnt[(f2, d, prof[(s, d)])][1] for f2 in folds if f2 != fo)
        recs.append((fo, d, l == 'R', pm, R / n if n >= 3 else pm))
    def err(rs, w, tau):
        y = np.array([r[2] for r in rs]); P = np.array([w*r[3] + (1-w)*r[4] for r in rs]); c = P >= tau
        return 100*((~c) & y).sum()/max(y.sum(), 1), 100*(c & ~y).sum()/max((~y).sum(), 1)
    by = collections.defaultdict(list)
    for r in recs: by[(r[0], r[1])].append(r)
    print(f"{'w (model weight)':18s} {'AUC (mean drug)':>15s} {'VME/ME tau 0.5':>15s} {'VME/ME tuned':>14s}")
    for w in (1., .75, .5, .25, 0.):
        auc = np.mean([roc_auc_score([r[2] for r in recs if r[1] == d], [w*r[3] + (1-w)*r[4] for r in recs if r[1] == d]) for d in drugs if 0 < sum(r[2] for r in recs if r[1] == d) < sum(r[1] == d for r in recs)])
        tot = collections.Counter(); tot5 = collections.Counter()
        for fo in folds:
            for d in drugs:
                other = [r for f2 in folds if f2 != fo for r in by[(f2, d)]]; held = by[(fo, d)]
                v0 = err(other, 1., .5)[0]
                ok = [t for t in TAUS if err(other, w, t)[0] <= v0 + 1.0] or [.5]
                t = min(ok, key=lambda t: (err(other, w, t)[1], abs(t - .5)))
                for tag, tt in (('tuned', t), ('t5', .5)):
                    y = np.array([r[2] for r in held]); P = np.array([w*r[3] + (1-w)*r[4] for r in held]); c = P >= tt
                    C = tot if tag == 'tuned' else tot5
                    C['R'] += y.sum(); C['S'] += (~y).sum(); C['RS'] += ((~c) & y).sum(); C['SR'] += (c & ~y).sum()
        f = lambda C: f"{100*C['RS']/C['R']:.1f} / {100*C['SR']/C['S']:.1f}"
        print(f'{w:<18} {auc:15.3f} {f(tot5):>15s} {f(tot):>14s}')


if __name__ == '__main__':
    main()
