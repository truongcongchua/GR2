"""Aggregate train_big runs: macro NLL (validation) and VME/ME per (nodeset, mode), over folds and seeds.

VME/ME are pooled over the validation pairs of all finished folds, computed per seed, then averaged over seeds.
"""
import argparse, csv, json
from collections import defaultdict
from pathlib import Path
import numpy as np
import sir

p = argparse.ArgumentParser(); p.add_argument('run', type=Path); a = p.parse_args()
labels, bp = sir.load()
res = defaultdict(list)          # (nodeset, mode) -> list of results.json
for f in sorted(a.run.glob('*/fold*/seed*/results.json')):
    r = json.loads(f.read_text()); r['dir'] = f.parent; res[(r['nodeset'], r['mode'])].append(r)

rows = []
for (ns, mode), rs in sorted(res.items()):
    per_seed = defaultdict(list)
    for r in rs:
        pairs = []
        with (r['dir'] / 'predictions.tsv').open() as fh:
            for x in csv.DictReader(fh, delimiter='\t'):
                if x['split'] == 'validation':
                    pairs.append((x['sample_id'], x['drug'], float(x['mu'])))
        per_seed[r['seed']].extend(pairs)
    vm = [sir.vme_me(pr, labels, bp)['All'] for pr in per_seed.values()]
    folds = sorted({r['fold'] for r in rs})
    rows.append({'nodeset': ns, 'mode': mode, 'runs': len(rs), 'folds': ','.join(map(str, folds)),
                 'node_set_size': int(np.mean([r['node_set_size'] for r in rs])),
                 'macro_nll': np.mean([r['metrics']['validation']['macro_nll'] for r in rs]),
                 'macro_nll_sd': np.std([r['metrics']['validation']['macro_nll'] for r in rs]),
                 'vme_pct': 100*np.mean([v['vme'] for v in vm]), 'me_pct': 100*np.mean([v['me'] for v in vm]),
                 'epochs': np.mean([r['epochs_run'] for r in rs]), 'seconds': np.mean([r['seconds'] for r in rs])})
out = a.run / 'summary.tsv'
with out.open('w') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(rows)
for r in rows:
    print(f"{r['nodeset']:4s} {r['mode']:8s} runs={r['runs']:2d} nodes={r['node_set_size']:5d} macroNLL={r['macro_nll']:.3f}±{r['macro_nll_sd']:.3f} "
          f"VME={r['vme_pct']:.1f}% ME={r['me_pct']:.1f}% ep={r['epochs']:.0f} s={r['seconds']:.0f}")
