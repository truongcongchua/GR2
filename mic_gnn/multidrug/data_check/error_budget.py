"""Direction 3 of docs/03 section 5.11 (e) (2026-11-22): error budget of graph+dropnode+bins after F1.

Mechanism profile of an (isolate, drug) pair = sorted set of AMRFinder element symbols matching the drug (RULE of
analyze_me_genes; beta-lactams without a rule use every BETA-LACTAM call; nitrofurantoin: NITROFURAN class).
For a pair in fold f, the profile's R rate is computed on the isolates of the OTHER folds (no leakage). Each error left
after F1 is then put in a bucket:
  ME (S called R):  profile R rate >= 90% -> 'discordant: data cannot tell', 50-90% -> 'majority R: a lookup would also call R',
                    < 50% -> 'model error: profile is mostly S', profile not seen -> 'rare profile'.
  VME (R called S): profile R rate < 10% -> 'R without visible mechanism', 10-50% -> 'majority S', >= 50% -> 'model error', unseen.
Also reports the errors of the profile lookup itself (call R if profile R rate >= 50%), as a reference.

  python data_check/error_budget.py --run runs/cpu_idea10_e/T1_real_e1_disc
"""
import argparse, collections, csv, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(HERE / 'me_noenz_check'))
import f1_quantile as F
from analyze_me_genes import amr, RULE, BETA


def profile(s, d):
    if d in RULE: rule = RULE[d]
    elif d in BETA or d == 'ampicillin': rule = lambda c, sub, g: c == 'BETA-LACTAM'
    elif d == 'nitrofurantoin': rule = lambda c, sub, g: 'NITROFURAN' in c
    else: rule = lambda c, sub, g: False
    return tuple(sorted({r['Element symbol'] for r in amr(s) if rule(r['Class'], r['Subclass'], r['Element symbol'])}))


def main():
    p = argparse.ArgumentParser(); p.add_argument('--run', required=True); a = p.parse_args()
    rows = F.load(a.run); folds = sorted({r[0] for r in rows}); drugs = sorted({r[3] for r in rows})
    per = collections.defaultdict(dict)
    for q in F.QS:
        for fo in folds: per[fo][q] = F.counts([r for r in rows if r[0] == fo], lambda f, d: q)
    ch = {}
    for fo in folds:
        ch[fo] = {}
        for d in drugs:
            agg = {}
            for q in F.QS:
                c = collections.Counter()
                for f2 in folds:
                    if f2 != fo: c.update({k: v for k, v in per[f2][q].items() if k[0] == d})
                agg[q] = F.vme_me(c, {d})
            ok = [q for q in F.QS if agg[q][0] <= agg[.5][0] + 1.0]; ch[fo][d] = min(ok, key=lambda q: (agg[q][1], abs(q - .5)))
    fold_of = {r[2]: r[0] for r in rows}
    prof = {}; cnt = collections.defaultdict(lambda: [0, 0])          # (fold, drug, profile) -> [R, n]
    for (s, d), l in F.labels.items():
        if l in ('S', 'R') and s in fold_of:
            pr = profile(s, d); prof[(s, d)] = pr
            cnt[(fold_of[s], d, pr)][0] += l == 'R'; cnt[(fold_of[s], d, pr)][1] += 1
    def rate(fo, d, pr):
        R = sum(cnt[(f2, d, pr)][0] for f2 in folds if f2 != fo); n = sum(cnt[(f2, d, pr)][1] for f2 in folds if f2 != fo)
        return R / n if n >= 3 else None
    B = collections.Counter(); nS = nR = 0; look = collections.Counter(); st = collections.Counter()
    for fo, seed, s, d, l, cdf, edges in rows:
        cl = F.call(cdf, edges, d, ch[fo][d]); r_ = rate(fo, d, prof[(s, d)]); st258 = F.st.get(s) == 'ST258'
        if l == 'S':
            nS += 1
            if r_ is not None and r_ >= .5: look['ME'] += 1
            if cl == 'R':
                k = 'rare profile' if r_ is None else ('discordant: profile >=90% R' if r_ >= .9 else ('majority R: profile 50-90% R' if r_ >= .5 else 'model error: profile <50% R'))
                B[('ME', k)] += 1; st[('ME', k)] += st258
        else:
            nR += 1
            if r_ is not None and r_ < .5: look['VME'] += 1
            if cl == 'S':
                k = 'rare profile' if r_ is None else ('R without visible mechanism: profile <10% R' if r_ < .1 else ('majority S: profile 10-50% R' if r_ < .5 else 'model error: profile >=50% R'))
                B[('VME', k)] += 1; st[('VME', k)] += st258
    for e, n in (('ME', nS), ('VME', nR)):
        tot = sum(v for (ee, _), v in B.items() if ee == e)
        print(f'\n# {e} after F1: {100*tot/n:.1f}% ({tot} of {n} pairs, 3 seeds). Profile lookup alone: {100*look[e]/n:.1f}%')
        for (ee, k), v in sorted(B.items(), key=lambda x: -x[1]):
            if ee == e: print(f'  {k:46s} {v:5d} pairs = {100*v/tot:5.1f}% of {e} = {100*v/n:4.1f} points | ST258 {100*st[(ee,k)]/v:3.0f}%')
    # per drug group: share of ME that is 'model error'
    print('\n# per drug group: ME after F1, and the part in "model error" + "rare profile" (could in principle be fixed)')
    G = collections.defaultdict(lambda: [0, 0, 0])
    for fo, seed, s, d, l, cdf, edges in rows:
        if l != 'S': continue
        g = next((g for g, ds in F.GROUPS.items() if d in ds), '?'); G[g][0] += 1
        if F.call(cdf, edges, d, ch[fo][d]) == 'R':
            G[g][1] += 1; r_ = rate(fo, d, prof[(s, d)]); G[g][2] += r_ is None or r_ < .5
    for g, (n, me, fix) in G.items():
        print(f'  {g:16s} ME {100*me/n:5.1f}%  of which fixable-looking {100*fix/max(me,1):5.1f}%  ({fix} of {me} pairs)')


if __name__ == '__main__':
    main()
