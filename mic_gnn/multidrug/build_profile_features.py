"""Idea 13 experiment 7 (2/12/2026): label-free mechanism-profile features for the profile_linear / profile_mlp branch.

For every labelled isolate: X[s, v] = 1 if AMRFinder element symbol v (Type AMR, any Method incl. POINT*) is called; REL[d, v] = 1 if v is part of
the drug-d profile (error_budget.profile rule) of at least one isolate. Uses no label. The per-fold column filter (>= 3 train isolates) is applied in train_big.py.
  python mic_gnn/multidrug/build_profile_features.py
"""
import csv, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / 'data_check')); sys.path.insert(0, str(HERE / 'me_noenz_check')); sys.path.insert(0, str(HERE))
from error_budget import profile
from analyze_me_genes import amr
drugs = [str(d) for d in np.load(HERE / 'drug_features.npz', allow_pickle=True)['drugs']]
ids = sorted(r['sample_id'] for r in csv.DictReader((HERE.parent / 'data/splits/mash_cv5_seed42/folds.tsv').open(), delimiter='\t'))
els = sorted({r['Element symbol'] for s in ids for r in amr(s) if r['Type'] == 'AMR'}); ix = {e: i for i, e in enumerate(els)}
X = np.zeros((len(ids), len(els)), np.uint8); REL = np.zeros((len(drugs), len(els)), np.uint8)
for i, s in enumerate(ids):
    for r in amr(s):
        if r['Type'] == 'AMR': X[i, ix[r['Element symbol']]] = 1
    for j, d in enumerate(drugs):
        for e in profile(s, d): REL[j, ix[e]] = 1
np.savez_compressed(HERE / 'profile_all.npz', X=X, REL=REL, sample_ids=np.array(ids), elements=np.array(els), drugs=np.array(drugs))
print('isolates', len(ids), 'elements', len(els), 'relevant elements per drug', dict(zip(drugs, REL.sum(1).tolist())))
