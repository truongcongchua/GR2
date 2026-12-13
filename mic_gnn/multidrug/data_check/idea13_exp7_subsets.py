"""Idea 13 experiment 7: paired NLL difference (variant - base e1_disc) on validation subsets: isolates carrying an acquired AMRFinder allele (Element symbol,
Method not POINT*) absent from the fold's train, isolates whose ST group is absent from the fold's train, and the rest. Macro per drug then mean over folds.
  python data_check/idea13_exp7_subsets.py runs/cpu_idea13_prof/T1_real_prof_mlp
"""
import collections, csv, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE / 'me_noenz_check'))
from analyze_me_genes import amr, ST
fold_of = {r['sample_id']: int(r['fold']) for r in csv.DictReader((HERE.parent / 'data/splits/mash_cv5_seed42/folds.tsv').open(), delimiter='\t')}
st = {r['sample_id']: r['group_id'] for r in csv.DictReader(ST.open(), delimiter='\t')}
calls = {s: {r['Element symbol'] for r in amr(s) if r['Type'] == 'AMR' and r['Subtype'] == 'AMR' and not r['Method'].startswith('POINT')} for s in fold_of}
BASE = HERE / 'runs/cpu_idea10_e/T1_real_e1_disc'; VAR = Path(sys.argv[1])


def load(run, g):
    nl = collections.defaultdict(list)
    for sd in sorted((run / f'fold{g}').glob('seed*')):
        for r in csv.DictReader((sd / 'predictions.tsv').open(), delimiter='\t'):
            if r['split'] == 'validation': nl[(r['sample_id'], r['drug'])].append(float(r['nll_interval']))
    return {k: np.mean(v) for k, v in nl.items()}
res = collections.defaultdict(list); sizes = collections.defaultdict(list)
for g in range(5):
    tr = [s for s in fold_of if fold_of[s] != g]; seen = set().union(*(calls[s] for s in tr)); stseen = {st.get(s) for s in tr}
    A, B = load(BASE, g), load(VAR, g)
    for name, f in (('unseen allele', lambda s: bool(calls[s] - seen)), ('unseen ST', lambda s: st.get(s) not in stseen), ('seen allele only', lambda s: not (calls[s] - seen)), ('seen ST', lambda s: st.get(s) in stseen), ('all', lambda s: True)):
        per = collections.defaultdict(list); n = set()
        for (s, d), a in A.items():
            if f(s) and (s, d) in B: per[d].append(B[(s, d)] - a); n.add(s)
        if per: res[name].append(np.mean([np.mean(v) for v in per.values()])); sizes[name].append(len(n))
        else: res[name].append(np.nan); sizes[name].append(0)
for k in res: print(f'{k:18s} delta NLL per fold {np.round(res[k], 3).tolist()}  isolates {sizes[k]}  mean over folds with data {np.nanmean(res[k]):+.4f}')
