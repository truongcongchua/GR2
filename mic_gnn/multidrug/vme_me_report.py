"""VME / ME for any set of runs from their predictions.tsv (validation rows), averaged over seeds.

  python vme_me_report.py --out table.tsv RUN_DIR:CONFIG [RUN_DIR:CONFIG ...]

Definitions and breakpoints: sir.py (CLSI 2017 labels, Intermediate excluded, predicted I is neither error).
Per drug the table gives n_R, n_S (validation isolates) and "mean over seeds [min-max]" of VME and ME.
Drugs with fewer than 10 R or fewer than 10 S isolates are marked with '*' because the rates are very noisy.
"""
import argparse, csv, statistics, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sir


def per_seed(spec, labels, bp):
    run, config = spec.rsplit(':', 1); out = {}
    for f in sorted((Path(run) / config).glob('seed*/predictions.tsv')):
        pairs = [(r['sample_id'], r['drug'], float(r['mu'])) for r in csv.DictReader(f.open(), delimiter='\t') if r['split'] == 'validation']
        out[int(f.parent.name[4:])] = sir.vme_me(pairs, labels, bp)
    if not out:
        raise SystemExit(f'no predictions for {spec}')
    return config, out


def cell(seeds, key, metric):
    v = [s[key][metric] for s in seeds.values() if key in s and s[key][metric] == s[key][metric]]
    if not v:
        return 'NaN'
    return f'{100*statistics.mean(v):.1f} [{100*min(v):.0f}-{100*max(v):.0f}]'


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('runs', nargs='+'); p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    labels, bp = sir.load()
    runs = [per_seed(s, labels, bp) for s in a.runs]
    base = runs[0][1][min(runs[0][1])]
    drugs = sorted(k for k in base if k != 'All') + ['All']
    head = ['drug', 'n_R', 'n_S']
    for name, _ in runs:
        head += [f'{name} VME%', f'{name} ME%']
    rows = [head]
    for d in drugs:
        nR, nS = base[d]['n_R'], base[d]['n_S']
        mark = '*' if d != 'All' and (nR < 10 or nS < 10) else ''
        rows.append([d + mark, str(nR), str(nS)] + [c for _, seeds in runs for c in (cell(seeds, d, 'vme'), cell(seeds, d, 'me'))])
    a.out.write_text('\n'.join('\t'.join(r) for r in rows) + '\n')
    w = [max(len(r[i]) for r in rows) for i in range(len(head))]
    for r in rows:
        print('  '.join(c.ljust(w[i]) for i, c in enumerate(r)))


if __name__ == '__main__':
    main()
