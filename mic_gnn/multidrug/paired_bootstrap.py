"""Paired bootstrap of the validation macro NLL difference between two configurations (no retraining).

Reads <run>/<config>/seed*/predictions.tsv (validation rows). Each resample draws validation isolates with
replacement; for every seed common to both configs it computes macro NLL (mean per drug, then mean over drugs)
for A and B on the same resampled isolates, and averages B - A over seeds. Negative = B better.
Reports the mean difference, a 95% percentile interval and P(B better), overall and per drug class.

  python paired_bootstrap.py --a RUN_DIR:attn_set_molid --b RUN_DIR:mlgcn_class [--b ...]
"""
import argparse, csv, json, sys
from collections import defaultdict
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from build_drug_features import GROUPS

GROUP_OF = {d: g for g, ds in GROUPS.items() for d in ds}


def load(spec):
    run, config = spec.rsplit(':', 1)
    out = {}
    for f in sorted((Path(run) / config).glob('seed*/predictions.tsv')):
        nll = defaultdict(dict)
        for r in csv.DictReader(f.open(), delimiter='\t'):
            if r['split'] == 'validation':
                nll[r['sample_id']][r['drug']] = float(r['nll'])
        out[int(f.parent.name[4:])] = nll
    if not out:
        raise SystemExit(f'no predictions for {spec}')
    return config, out


def matrix(nll, samples, drugs):
    M = np.full((len(samples), len(drugs)), np.nan)
    for i, s in enumerate(samples):
        for j, d in enumerate(drugs):
            M[i, j] = nll[s].get(d, np.nan)
    return M


def macro(M, idx, cols):
    sub = M[idx][:, cols]
    return np.nanmean(np.nanmean(sub, 0))


def compare(A, B, n_boot, rng):
    seeds = sorted(set(A) & set(B))
    if not seeds:
        raise SystemExit('no common seeds')
    samples = sorted(set.intersection(*(set(A[s]) for s in seeds), *(set(B[s]) for s in seeds)))
    drugs = sorted({d for s in seeds for x in A[s].values() for d in x})
    MA = [matrix(A[s], samples, drugs) for s in seeds]; MB = [matrix(B[s], samples, drugs) for s in seeds]
    for a, b in zip(MA, MB):
        if not np.array_equal(np.isnan(a), np.isnan(b)):
            raise SystemExit('A and B were evaluated on different (isolate, drug) pairs')
    subsets = {'all_drugs': list(range(len(drugs)))}
    for g in GROUPS:
        cols = [j for j, d in enumerate(drugs) if GROUP_OF[d] == g]
        if cols:
            subsets[g] = cols
    n = len(samples); boots = rng.integers(0, n, size=(n_boot, n)); full = np.arange(n)
    res = {'seeds': seeds, 'validation_isolates': n}
    for name, cols in subsets.items():
        point = np.mean([macro(b, full, cols) - macro(a, full, cols) for a, b in zip(MA, MB)])
        diffs = np.array([np.mean([macro(b, idx, cols) - macro(a, idx, cols) for a, b in zip(MA, MB)]) for idx in boots])
        per_seed = [macro(b, full, cols) - macro(a, full, cols) for a, b in zip(MA, MB)]
        res[name] = {'diff_B_minus_A': round(float(point), 4), 'ci95': [round(float(x), 4) for x in np.percentile(diffs, [2.5, 97.5])],
                     'p_B_better': round(float((diffs < 0).mean()), 3), 'per_seed': [round(float(x), 4) for x in per_seed]}
    return res


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--a', required=True, help='RUN_DIR:CONFIG (reference)')
    p.add_argument('--b', required=True, action='append', help='RUN_DIR:CONFIG (candidate); repeatable')
    p.add_argument('--n-boot', type=int, default=2000); p.add_argument('--seed', type=int, default=0)
    p.add_argument('--json', type=Path)
    a = p.parse_args()
    name_a, A = load(a.a); report = {}
    for spec in a.b:
        name_b, B = load(spec)
        r = compare(A, B, a.n_boot, np.random.default_rng(a.seed))
        report[f'{name_b} - {name_a}'] = r
        print(f'\n{name_b} - {name_a}  (seeds {r["seeds"]}, {r["validation_isolates"]} validation isolates; negative = {name_b} better)')
        print(f'  {"subset":22s} {"diff":>8s} {"95% CI":>20s} {"P(better)":>10s}  per seed')
        for k, v in r.items():
            if isinstance(v, dict):
                print(f'  {k:22s} {v["diff_B_minus_A"]:8.4f} {str(v["ci95"]):>20s} {v["p_B_better"]:10.3f}  {v["per_seed"]}')
    if a.json:
        a.json.write_text(json.dumps(report, indent=2) + '\n')


if __name__ == '__main__':
    main()
