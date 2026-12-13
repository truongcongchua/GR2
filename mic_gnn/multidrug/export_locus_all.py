"""Locus matrix (Idea 1d features: AMRFinder gene presence + POINT/POINT_DISRUPT calls) for every isolate, no filtering.

Column selection (>= 1 fold-train isolate carries it) is done per fold inside train_big.py, so nothing here uses labels
or splits. Output: locus_all.npz {X uint8 (isolates, features), feature_names, sample_ids}.

  python mic_gnn/multidrug/export_locus_all.py
"""
import csv, sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
AMR = Path('/media/data3/users/huydd/amrfinder_result_rawdata/result-csv/result.csv')
AMR_TXT = Path('/media/data3/users/huydd/amrfinder_result_rawdata/result-txt')


def main():
    ids = sorted(r['sample_id'] for r in csv.DictReader((ROOT / 'mic_gnn/data/splits/mash_cv5_seed42/folds.tsv').open(), delimiter='\t'))
    rows = list(csv.DictReader(AMR.open(), delimiter=','))
    key = next(iter(rows[0])); by_id = {r[key]: r for r in rows}
    names = [n for n in rows[0] if n != key]
    X = np.array([[float(by_id[s][n]) for n in names] for s in ids])
    calls = {}
    for s in ids:
        with (AMR_TXT / f'{s}_amr.txt').open() as f:
            calls[s] = {r['Element symbol'] for r in csv.DictReader(f, delimiter='\t') if r['Subtype'].startswith('POINT')}
    pn = sorted(set().union(*calls.values()))
    X = np.concatenate([X, np.array([[float(n in calls[s]) for n in pn] for s in ids])], 1)
    names += ['POINT:' + n for n in pn]
    out = HERE / 'locus_all.npz'
    np.savez_compressed(out, X=(X > 0).astype(np.uint8), feature_names=np.array(names), sample_ids=np.array(ids))
    print(out, X.shape)


if __name__ == '__main__':
    main()
