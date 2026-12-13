import sys, collections, csv
import numpy as np
sys.argv = [sys.argv[0]]
exec(open('me_noenz.py').read().split("sel = sys.argv")[0])
from sklearn.metrics import roc_auc_score

def rows_val(name):
    return [r for r in load(name, RUNS[name]) if r[4] == 'validation' and labels.get((r[2], r[3])) in ('S','R')]

# narrow-spectrum / porin features for the subgroup
def feats(s):
    g = [r['Element symbol'] for r in amr(s)]
    return {'TEM': any(x.startswith('blaTEM') for x in g), 'OXA-1': any(x.startswith('blaOXA-1') for x in g),
            'SHV_prom': any(x.startswith('blaSHV') and r['Method'].startswith('POINT') for x, r in zip(g, amr(s))),
            'ompK35/36': any(x.startswith(('ompK35', 'ompK36')) for x in g),
            'nAMR_other': sum(1 for r in amr(s) if r['Type'] == 'AMR' and r['Class'] != 'BETA-LACTAM')}
for name in ['T1_base', 'node_int', 'e1_disc', 'attn_set', 'wide_only(1d)']:
    R = rows_val(name)
    sub = [r for r in R if not enzyme(r[2]) and grp(r[2]) == 'other']
    print(f'\n== {name}')
    print('drug           AUC(mu)  ME   VME  | ME pairs: median(mu - S_bp)  | all-pairs VME/ME')
    for d in BETA + ['ALL']:
        x = [r for r in sub if d == 'ALL' or r[3] == d]
        if d == 'ALL':  # AUC within drug, averaged
            aucs = [roc_auc_score([labels[(r[2], r[3])] == 'R' for r in sub if r[3] == dd], [r[5] for r in sub if r[3] == dd]) for dd in BETA]
            auc = np.mean(aucs)
        else:
            y = [labels[(r[2], d)] == 'R' for r in x]; auc = roc_auc_score(y, [r[5] for r in x])
        c = [(labels[(r[2], r[3])], str(sir.predicted_class(r[5], r[3], bp)), r[5] - bp[r[3]][0]) for r in x]
        nS = sum(t == 'S' for t, _, _ in c); nR = len(c) - nS
        me = [dd for t, p, dd in c if t == 'S' and p == 'R']
        y_all = [r for r in R if d == 'ALL' or r[3] == d]
        ca = [(labels[(r[2], r[3])], str(sir.predicted_class(r[5], r[3], bp))) for r in y_all]
        aS = sum(t == 'S' for t, _ in ca); aR = len(ca) - aS
        print(f'{d[:14]:14s} {auc:.3f}  {100*len(me)/nS:4.1f} {100*sum(t=="R" and p=="S" for t,p,_ in c)/nR:4.1f} | {np.median(me) if me else float("nan"):5.2f} | '
              f'{100*sum(t=="R" and p=="S" for t,p in ca)/aR:4.1f} / {100*sum(t=="S" and p=="R" for t,p in ca)/aS:4.1f}')

# within subgroup: what separates ME from correct S, and R from S (e1_disc)
R = rows_val('e1_disc'); sub = [r for r in R if not enzyme(r[2]) and grp(r[2]) == 'other']
# ST train rate: fraction R in train fold among same-ST isolates for the drug
trainST = collections.defaultdict(lambda: [0, 0]); seen=set()
for fold, seed, s, d, sp, mu in load('e1_disc', RUNS['e1_disc']):
    if sp == 'train' and (fold, s, d) not in seen and labels.get((s, d)) in ('S','R'):
        seen.add((fold, s, d)); k = (fold, d, st.get(s)); trainST[k][0] += labels[(s,d)] == 'R'; trainST[k][1] += 1
print('\n== e1_disc subgroup: share with feature among  ME-S | correct-S | R(no enz, other ST)')
tab = {'ME': [], 'okS': [], 'R': []}
for fold, seed, s, d, sp, mu in sub:
    t = labels[(s, d)]; p = str(sir.predicted_class(mu, d, bp))
    f = feats(s); k = trainST[(fold, d, st.get(s))]
    f['ST_in_train'] = k[1] > 0; f['ST_trainR'] = k[0]/k[1] if k[1] else np.nan
    tab['R' if t == 'R' else ('ME' if p == 'R' else 'okS')].append(f)
for key in ['TEM', 'OXA-1', 'SHV_prom', 'ompK35/36', 'ST_in_train']:
    print(f'{key:12s}', ' | '.join(f'{100*np.mean([f[key] for f in tab[g]]):5.1f}' for g in tab))
for key in ['nAMR_other', 'ST_trainR']:
    print(f'{key:12s}', ' | '.join(f'{np.nanmean([f[key] for f in tab[g]]):5.2f}' for g in tab))
print('n', {g: len(v) for g, v in tab.items()})
