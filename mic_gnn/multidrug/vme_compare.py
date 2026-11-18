"""VME / ME comparison across runs (validation only), with an isolate-level paired bootstrap.

Same definitions as sir.py / report.py (Ryu et al. 2024, Table 2): truth = supplied S/I/R (I excluded), prediction =
mu rounded to the nearest dilution vs CLSI 2017 breakpoints; predicted I is neither error.
Reported per config (mean +- sd over seeds): macro NLL, pooled VME/ME (all pairs), macro VME/ME (mean over drugs that
have >= 1 R / >= 1 S), macro over "reliable" drugs (>= 10 R and >= 10 S in validation), per drug class, per drug.
Bootstrap: resample validation isolates with replacement, compute B - A on the same resample per common seed, average
over seeds (negative = B has fewer errors).

  python vme_compare.py --config NAME=RUN_DIR/CONFIG [...] --pair A_NAME:B_NAME [...] --output OUT_PREFIX
"""
import argparse, csv, json, sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sir
from build_drug_features import GROUPS

DRUGS = [d for ds in GROUPS.values() for d in ds]
GROUP_OF = {d: g for g, ds in GROUPS.items() for d in ds}


def load(path, labels, bp):
    """-> {seed: dict(nll, R, S, RS, SR)} with (isolate x drug) arrays; R/S = truth mask, RS = R predicted S, SR = S predicted R."""
    seeds = {}
    for f in sorted(Path(path).glob('seed*/predictions.tsv')):
        rows = [r for r in csv.DictReader(f.open(), delimiter='\t') if r['split'] == 'validation']
        seeds[int(f.parent.name[4:])] = rows
    if not seeds:
        raise SystemExit(f'no predictions in {path}')
    return seeds


def to_arrays(rows, samples, labels, bp):
    si = {s: i for i, s in enumerate(samples)}; dj = {d: j for j, d in enumerate(DRUGS)}
    shp = (len(samples), len(DRUGS))
    A = {k: np.zeros(shp) for k in ('R', 'S', 'RS', 'SR')}; nll = np.full(shp, np.nan)
    for r in rows:
        i, j = si[r['sample_id']], dj[r['drug']]
        nll[i, j] = float(r['nll'])
        t = labels.get((r['sample_id'], r['drug']))
        if t not in ('R', 'S'):
            continue
        c = str(sir.predicted_class(float(r['mu']), r['drug'], bp))
        A[t][i, j] = 1
        A['RS'][i, j] = t == 'R' and c == 'S'
        A['SR'][i, j] = t == 'S' and c == 'R'
    A['nll'] = nll
    return A


def metrics(A, w=None, reliable=None):
    """w: isolate weights (bootstrap counts)."""
    w = np.ones(A['R'].shape[0]) if w is None else w
    sR, sS = w @ A['R'], w @ A['S']; eRS, eSR = w @ A['RS'], w @ A['SR']
    with np.errstate(invalid='ignore', divide='ignore'):
        vme_d, me_d = eRS / sR, eSR / sS
        nll_d = np.array([np.nansum(w * A['nll'][:, j]) / (w * ~np.isnan(A['nll'][:, j])).sum() for j in range(len(DRUGS))])
    out = {'macro_nll': float(np.nanmean(nll_d)),
           'vme_pooled': float(eRS.sum() / sR.sum()), 'me_pooled': float(eSR.sum() / sS.sum()),
           'vme_macro': float(np.nanmean(vme_d)), 'me_macro': float(np.nanmean(me_d))}
    if reliable is not None:
        out['vme_macro_rel'] = float(np.mean(vme_d[reliable])); out['me_macro_rel'] = float(np.mean(me_d[reliable]))
    for g, ds in GROUPS.items():
        idx = [DRUGS.index(d) for d in ds]
        out[f'vme_{g}'] = float(eRS[idx].sum() / sR[idx].sum()) if sR[idx].sum() else float('nan')
        out[f'me_{g}'] = float(eSR[idx].sum() / sS[idx].sum()) if sS[idx].sum() else float('nan')
    for j, d in enumerate(DRUGS):
        out[f'vme:{d}'] = float(vme_d[j]); out[f'me:{d}'] = float(me_d[j])
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--config', action='append', required=True, help='NAME=PATH (PATH holds seed*/predictions.tsv)')
    p.add_argument('--pair', action='append', default=[], help='A:B, bootstrap B - A')
    p.add_argument('--n_boot', type=int, default=2000)
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args()
    labels, bp = sir.load()
    raw = {}
    for spec in a.config:
        name, path = spec.split('=', 1)
        raw[name] = load(path, labels, bp)
    samples = sorted({r['sample_id'] for cfg in raw.values() for rows in cfg.values() for r in rows})
    data = {n: {s: to_arrays(rows, samples, labels, bp) for s, rows in cfg.items()} for n, cfg in raw.items()}
    first = next(iter(next(iter(data.values())).values()))
    nR, nS = first['R'].sum(0), first['S'].sum(0)
    for n, cfg in data.items():          # all configs must see the same validation truth
        for A in cfg.values():
            assert (A['R'].sum(0) == nR).all() and (A['S'].sum(0) == nS).all(), n
    reliable = (nR >= 10) & (nS >= 10)

    res = {n: {s: metrics(A, reliable=reliable) for s, A in cfg.items()} for n, cfg in data.items()}
    keys = list(next(iter(next(iter(res.values())).values())))
    summ = {n: {k: (float(np.mean([r[k] for r in rs.values()])), float(np.std([r[k] for r in rs.values()])))
                for k in keys} for n, rs in ((n, res[n]) for n in res)}
    with a.output.with_suffix('.tsv').open('w') as f:
        f.write('metric\t' + '\t'.join(f'{n}\t{n}_sd' for n in summ) + '\n')
        for k in keys:
            f.write(k + '\t' + '\t'.join(f'{summ[n][k][0]:.4f}\t{summ[n][k][1]:.4f}' for n in summ) + '\n')

    rng = np.random.default_rng(0); n_iso = len(samples)
    W = np.stack([np.bincount(rng.integers(0, n_iso, n_iso), minlength=n_iso) for _ in range(a.n_boot)]).astype(float)
    bkeys = ['macro_nll', 'vme_pooled', 'me_pooled', 'vme_macro', 'me_macro', 'vme_macro_rel', 'me_macro_rel'] + \
            [f'{m}_{g}' for g in GROUPS for m in ('vme', 'me')]
    boot = {}
    for pair in a.pair:
        A_, B_ = pair.split(':')
        common = sorted(set(data[A_]) & set(data[B_])) or None
        if common is None:   # e.g. deterministic single-seed baseline: pair every B seed with every A seed
            common_pairs = [(sa, sb) for sa in data[A_] for sb in data[B_]]
        else:
            common_pairs = [(s, s) for s in common]
        diffs = {k: [] for k in bkeys}
        for w in W:
            acc = {k: [] for k in bkeys}
            for sa, sb in common_pairs:
                ma, mb = metrics(data[A_][sa], w, reliable), metrics(data[B_][sb], w, reliable)
                for k in bkeys:
                    acc[k].append(mb[k] - ma[k])
            for k in bkeys:
                diffs[k].append(np.nanmean(acc[k]))
        point = {k: float(np.mean([metrics(data[B_][sb], None, reliable)[k] - metrics(data[A_][sa], None, reliable)[k] for sa, sb in common_pairs])) for k in bkeys}
        boot[pair] = {k: {'diff': point[k], 'ci95': [float(np.nanpercentile(v, 2.5)), float(np.nanpercentile(v, 97.5))],
                          'p_B_lower': float(np.nanmean(np.array(v) < 0))} for k, v in diffs.items()}
    out = {'n_isolates': n_iso, 'n_R': int(nR.sum()), 'n_S': int(nS.sum()),
           'per_drug_counts': {d: [int(nR[j]), int(nS[j])] for j, d in enumerate(DRUGS)},
           'reliable_drugs': [d for j, d in enumerate(DRUGS) if reliable[j]], 'seeds': {n: sorted(c) for n, c in data.items()},
           'summary': {n: {k: v[0] for k, v in s.items()} for n, s in summ.items()}, 'bootstrap': boot}
    a.output.with_suffix('.json').write_text(json.dumps(out, indent=1) + '\n')
    print(f'{n_iso} isolates, R={int(nR.sum())} S={int(nS.sum())}, reliable drugs: {out["reliable_drugs"]}')
    hdr = ['macro_nll', 'vme_pooled', 'me_pooled', 'vme_macro', 'me_macro', 'vme_macro_rel', 'me_macro_rel']
    print(f'{"config":28s}' + ''.join(f'{h:>14s}' for h in hdr))
    for n in summ:
        print(f'{n:28s}' + ''.join(f'{summ[n][h][0]:8.3f}±{summ[n][h][1]:.3f}' for h in hdr))
    for pair, b in boot.items():
        print(f'\n{pair.split(":")[1]} - {pair.split(":")[0]} (negative = B fewer errors / lower NLL)')
        for k, v in b.items():
            print(f'  {k:28s}{v["diff"]:+8.4f}  [{v["ci95"][0]:+.4f}, {v["ci95"][1]:+.4f}]  P(B lower) {v["p_B_lower"]:.3f}')


if __name__ == '__main__':
    main()
