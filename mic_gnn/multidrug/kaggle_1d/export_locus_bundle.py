"""Export the idea-1d locus data to one self-contained file for Kaggle (or any machine).

Same features as precheck_interactions.py: AMRFinder gene presence (result.csv) + POINT / POINT_DISRUPT calls,
columns kept if present in >= 1 train isolate. Only TRAIN and VALIDATION isolates and labels are written; test
isolates and test labels are never exported.

  python mic_gnn/multidrug/kaggle_1d/export_locus_bundle.py --output mic_gnn/multidrug/kaggle_1d/locus_bundle.npz
"""
import argparse, csv, hashlib, json, sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from precheck_interactions import load, ROOT
from build_drug_features import GROUPS


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--split', default='exploratory_species_qc_seed42')
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args()
    x, names, drugs, batches, ids = load(a.split, True)
    rows = list(csv.DictReader(open(ROOT / f'mic_gnn/data/splits/{a.split}/genome_splits.tsv'), delimiter='\t'))
    split = {r['sample_id']: r['split'] for r in rows}; group = {r['sample_id']: r['group_id'] for r in rows}
    keep = [i for i, s in enumerate(ids) if split[s] in ('train', 'validation')]
    remap = {old: new for new, old in enumerate(keep)}
    out = {'X': x.numpy()[keep].astype(np.uint8), 'feature_names': np.array(names), 'drugs': np.array(drugs),
           'sample_ids': np.array([ids[i] for i in keep]), 'split': np.array([split[ids[i]] for i in keep]),
           'group_ids': np.array([group[ids[i]] for i in keep]),
           'drug_group': np.array([next(g for g, ds in GROUPS.items() if d in ds) for d in drugs])}
    for part in ('train', 'validation'):
        si, di, k, lo, up = (t.numpy() for t in batches[part])
        out[f'{part}_sample'] = np.array([remap[int(s)] for s in si]); out[f'{part}_drug'] = di
        out[f'{part}_kind'] = k; out[f'{part}_lower'] = lo.astype(np.float32); out[f'{part}_upper'] = up.astype(np.float32)
    assert set(out['split']) == {'train', 'validation'}
    a.output.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(a.output, **out)
    meta = {'split': a.split, 'features': len(names), 'isolates': {p: int((out['split'] == p).sum()) for p in ('train', 'validation')},
            'pairs': {p: int(len(out[f'{p}_kind'])) for p in ('train', 'validation')}, 'test_exported': False,
            'sha256': hashlib.sha256(a.output.read_bytes()).hexdigest()}
    a.output.with_suffix('.json').write_text(json.dumps(meta, indent=1) + '\n')
    print(json.dumps(meta, indent=1))


if __name__ == '__main__':
    main()
