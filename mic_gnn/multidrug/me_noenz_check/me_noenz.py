"""Test of the hypothesis: beta-lactam ME on S isolates without ESBL/carbapenemase (non-ST258) comes from softmax
attention that cannot represent 'no mechanism', so predictions fall back to the drug's marginal (R-heavy) distribution.
"""
import csv, collections, sys, math
from pathlib import Path
import numpy as np
M = Path('/media/data3/users/luongdth/KLEBSIELLA/mic_gnn/multidrug'); sys.path.insert(0, str(M))
import sir
from analyze_me_genes import amr, enzyme, BETA, ST

RUNS = {'e1_disc': M/'runs/cpu_idea10_e/T1_real_e1_disc', 'node_int': M/'runs/cpu_idea10_e/T1_real_node_int',
        'wide_only(1d)': M/'runs/kaggle_idea10_r1_3seeds/T1_real_wide_only', 'T1_base': M/'runs/kaggle_idea10_r1_3seeds/T1_real',
        'attn_set': M/'runs/baselines_mash_cv5', }
SHIFT = {'node_int': .5}
labels, bp = sir.load()
st = {r['sample_id']: r['group_id'] for r in csv.DictReader(ST.open(), delimiter='\t')}
grp = lambda s: 'ST258' if st.get(s) == 'ST258' else 'other'


def load(name, root):
    pat = 'fold*/attn_set/seed*/predictions.tsv' if name == 'attn_set' else 'fold*/seed*/predictions.tsv'
    rows = []
    for f in sorted(root.glob(pat)):
        fold = [p for p in f.parts if p.startswith('fold')][0]
        for x in csv.DictReader(f.open(), delimiter='\t'):
            if x['drug'] in BETA:
                rows.append((fold, f.parent.name, x['sample_id'], x['drug'], x['split'], float(x['mu']) + SHIFT.get(name, 0)))
    return rows


sel = sys.argv[1:] or list(RUNS)
for name in sel:
    rows = load(name, RUNS[name])
    if not rows:
        print(name, 'no rows'); continue
    # train-fold subgroup base rates: P(R | drug, no enzyme, other ST) and P(R | drug)
    base = collections.defaultdict(lambda: [0, 0])
    seen = set()
    for fold, seed, s, d, sp, mu in rows:
        if sp != 'train' or (fold, s, d) in seen: continue
        seen.add((fold, s, d)); t = labels.get((s, d))
        if t not in ('S', 'R'): continue
        for k in ((fold, d, 'all'), (fold, d, 'noenz_other') if not enzyme(s) and grp(s) == 'other' else None):
            if k: base[k][0] += t == 'R'; base[k][1] += 1
    out = collections.defaultdict(lambda: collections.Counter())
    for fold, seed, s, d, sp, mu in rows:
        t = labels.get((s, d))
        if t not in ('S', 'R'): continue
        c = str(sir.predicted_class(mu, d, bp))
        key = (sp, d, t, 'enz' if enzyme(s) else 'noenz', grp(s))
        out[key]['n'] += 1; out[key]['predR'] += c == 'R'
        if sp == 'validation' and key[3:] == ('noenz', 'other'):
            out[('val_sub', d)]['n'] += 1; out[('val_sub', d)]['predR'] += c == 'R'; out[('val_sub', d)]['R'] += t == 'R'
            b = base[(fold, d, 'noenz_other')]; a = base[(fold, d, 'all')]
            out[('val_sub', d)]['prior_sub'] += b[0]/max(b[1], 1); out[('val_sub', d)]['prior_all'] += a[0]/max(a[1], 1)
    print(f'\n===== {name}')
    print('drug | val S-noenz-other: n, ME | train S-noenz-other ME | val subgroup: true R% / pred R% / train prior subgroup R% / train prior drug R%')
    tot = collections.Counter()
    for d in BETA:
        v = out[('validation', d, 'S', 'noenz', 'other')]; tr = out[('train', d, 'S', 'noenz', 'other')]; q = out[('val_sub', d)]
        if not q['n']: continue
        n = q['n']
        print(f"{d:24s} {v['n']:5d} {100*v['predR']/max(v['n'],1):5.1f} | {100*tr['predR']/max(tr['n'],1):5.1f} | "
              f"{100*q['R']/n:5.1f} / {100*q['predR']/n:5.1f} / {100*q['prior_sub']/n:5.1f} / {100*q['prior_all']/n:5.1f}")
        for k in ('n', 'predR', 'R', 'prior_sub', 'prior_all'): tot[k] += q[k]
        tot['vS'] += v['n']; tot['vSR'] += v['predR']; tot['tS'] += tr['n']; tot['tSR'] += tr['predR']
    n = tot['n']
    print(f"{'ALL':24s} {tot['vS']:5d} {100*tot['vSR']/tot['vS']:5.1f} | {100*tot['tSR']/max(tot['tS'],1):5.1f} | "
          f"{100*tot['R']/n:5.1f} / {100*tot['predR']/n:5.1f} / {100*tot['prior_sub']/n:5.1f} / {100*tot['prior_all']/n:5.1f}")
