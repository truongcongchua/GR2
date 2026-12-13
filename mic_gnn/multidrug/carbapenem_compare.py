"""Single-carbapenem vs 20-drug models (2026-11-13): validation NLL, VME, ME per carbapenem, mean +- sd over seeds.
20-drug runs are filtered to the carbapenem in question, so every row is scored on the same (isolate, drug) pairs.

  python carbapenem_compare.py --root runs/carbapenem_single_species_qc_kaggle_download/carbapenem_single_species_qc \
      --server runs/g1v2_all20_species_qc --output runs/carbapenem_single_species_qc_kaggle_download/compare
"""
import argparse, csv, json, statistics
from pathlib import Path
import numpy as np
import sir

DRUGS = ('meropenem', 'imipenem')
SINGLE = ('attn_set', 'gate2ir_noedges', 'gate2ir_shuffled', 'gate2ir_real')
ALL20 = ('attn_set', 'gate2ir_real')


def score(run, drug, labels, bp):
    """-> list of per-seed dicts (nll, vme, me, counts) on validation pairs of `drug`."""
    out = []
    for f in sorted(Path(run).glob('seed*/predictions.tsv')):
        rows = [r for r in csv.DictReader(f.open(), delimiter='\t') if r['split'] == 'validation' and r['drug'] == drug]
        nR = nS = rs = sr = 0
        for r in rows:
            t = labels.get((r['sample_id'], drug))
            if t not in ('R', 'S'):
                continue
            c = str(sir.predicted_class(float(r['mu']), drug, bp))
            nR += t == 'R'; nS += t == 'S'; rs += t == 'R' and c == 'S'; sr += t == 'S' and c == 'R'
        out.append({'seed': f.parent.name, 'pairs': len(rows), 'nll': float(np.mean([float(r['nll']) for r in rows])),
                    'n_R': nR, 'n_S': nS, 'R_as_S': rs, 'S_as_R': sr, 'vme': rs / nR, 'me': sr / nS})
    if len(out) != 3:
        raise SystemExit(f'{run}: expected 3 seeds, found {len(out)}')
    if len({(s['pairs'], s['n_R'], s['n_S']) for s in out}) != 1:
        raise SystemExit(f'{run}: seeds scored on different pairs')
    return out


def ms(xs, pct=False):
    k = 100 if pct else 1
    return f'{statistics.mean(xs)*k:.{1 if pct else 3}f}±{statistics.stdev(xs)*k:.{1 if pct else 3}f}'


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root', type=Path, required=True); p.add_argument('--server', type=Path); p.add_argument('--output', type=Path, required=True)
    a = p.parse_args()
    labels, bp = sir.load()
    rows, res = [], {}
    for drug in DRUGS:
        runs = [(f'{c} (1 thuốc, Kaggle)', a.root / drug / c) for c in SINGLE] + [(f'{c} (20 thuốc, Kaggle)', a.root / 'all20' / c) for c in ALL20]
        if a.server:
            runs += [(f'{c} (20 thuốc, máy chủ)', a.server / c) for c in ALL20]
        ref = None
        for name, path in runs:
            s = score(path, drug, labels, bp)
            key = (s[0]['pairs'], s[0]['n_R'], s[0]['n_S'])
            if ref is None:
                ref = key
            elif key != ref:
                raise SystemExit(f'{drug} {name}: pairs {key} differ from {ref}')
            res.setdefault(drug, {})[name] = s
            rows.append([drug, name, ms([x['nll'] for x in s]), ms([x['vme'] for x in s], True), ms([x['me'] for x in s], True),
                         '/'.join(str(x['R_as_S']) for x in s), '/'.join(str(x['S_as_R']) for x in s), s[0]['n_R'], s[0]['n_S']])
    a.output.mkdir(parents=True, exist_ok=True)
    head = ['drug', 'config', 'nll', 'vme_pct', 'me_pct', 'R_as_S_per_seed', 'S_as_R_per_seed', 'n_R', 'n_S']
    with (a.output / 'carbapenem_compare.tsv').open('w') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n'); w.writerow(head); w.writerows(rows)
    (a.output / 'carbapenem_compare.json').write_text(json.dumps(res, indent=2) + '\n')
    for r in rows:
        print('\t'.join(map(str, r)))


if __name__ == '__main__':
    main()
