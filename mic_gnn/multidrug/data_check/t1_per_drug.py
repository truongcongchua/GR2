import csv, json, sys
from collections import defaultdict
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1])); import sir
labels, bp = sir.load()
def run(d):
    ps = defaultdict(list)
    for f in sorted(Path(d).glob('T1_real/fold*/seed*/results.json')):
        r = json.loads(f.read_text())
        for x in csv.DictReader((f.parent/'predictions.tsv').open(), delimiter='\t'):
            if x['split'] == 'validation': ps[r['seed']].append((x['sample_id'], x['drug'], float(x['mu'])))
    v = [sir.vme_me(p, labels, bp) for p in ps.values()]
    return {k: (np.mean([a[k]['vme'] for a in v]), np.mean([a[k]['me'] for a in v]), np.mean([a[k]['n_R'] for a in v]), np.mean([a[k]['n_S'] for a in v])) for k in v[0]}
o = run('runs/big_g1_step2'); n = run('runs/big_g1_fam0seed')
tot_R = o['All'][2]*o['All'][0]; tot_S = o['All'][3]*o['All'][1]
rows = sorted([k for k in o if k != 'All'], key=lambda k: -o[k][2]*o[k][0])
print('T1 real, step2 (old prior). VME/ME pooled over 5 folds, mean of 3 seeds. share = drug share of all VME / ME errors')
print(f'{"drug":16s} {"nR":>5s} {"VME":>6s} {"VMEshare":>8s} {"nS":>5s} {"ME":>6s} {"MEshare":>8s} | new VME / ME')
for k in rows:
    nr, ns = o[k][2], o[k][3]
    print(f'{k:16s} {nr:5.0f} {o[k][0]*100:5.1f}% {o[k][2]*o[k][0]/tot_R*100:7.1f}% {ns:5.0f} {o[k][1]*100:5.1f}% {o[k][3]*o[k][1]/tot_S*100:7.1f}% | {n[k][0]*100:5.1f}% / {n[k][1]*100:5.1f}%')
print('All', o['All'])
