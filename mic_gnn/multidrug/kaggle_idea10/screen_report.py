"""Idea 10 round-1 screening report: every config against the base config of the same run, paired by fold.

  python mic_gnn/multidrug/kaggle_idea10/screen_report.py RUN_DIR [--out table.md]
RUN_DIR holds T1_real (base) and T1_real_<config>/fold*/seed*/ (results.json, predictions.tsv).
Per config: macro NLL per fold, difference to base, number of folds with a lower NLL, mean difference, pooled VME/ME,
worst drug-group change in VME and the gate verdict (total VME <= +1 pp, no drug group > +3 pp).
Extra columns (20/11/2026), recomputed from predictions.tsv: interval NLL (an exact label z is scored as the dilution
interval (z-1, z], so a discrete output head can be compared with the Normal head) and the split of the density macro
NLL into the part from exact labels and the part from censored labels (sum over the pairs of a drug / pairs of the drug).
--metric interval: the main NLL columns and the exact/censored split use interval NLL (column nll_interval of
predictions.tsv when present, i.e. group E runs whose head is not Normal; otherwise recomputed from mu, sigma).
--base CONFIG: the reference config (default the base run T1_real); e.g. --base node_int for group E.
Promotion rule used for screening: lower NLL in >= 4/5 folds, mean difference <= -0.01, gate passed.
"""
import argparse, csv, json, math, statistics, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import sir
from build_drug_features import GROUPS

GROUP_OF = {d: g for g, ds in GROUPS.items() for d in ds}


def _cdf(x):
    return 0.5*math.erfc(-x/math.sqrt(2))


def pair_nll(mu, s, lo, hi, kind):
    """Density NLL as in training (exact = Normal density) and interval NLL (exact z -> (z-1, z])."""
    def mass(a, b):
        pa = _cdf((a-mu)/s) if math.isfinite(a) else 0.; pb = _cdf((b-mu)/s) if math.isfinite(b) else 1.
        return -math.log(max(pb-pa, 1e-12))
    if kind == 0:
        return math.log(s) + 0.5*((lo-mu)/s)**2 + 0.5*math.log(2*math.pi), mass(lo-1, lo)
    v = mass(lo, hi)
    return v, v


def parts(rows):
    """rows: (drug, kind, density, interval) for one fold/seed -> macro interval NLL, macro exact part, macro censored part."""
    by = {}
    for d, k, dn, iv in rows:
        by.setdefault(d, []).append((k, dn, iv))
    iv = statistics.mean(statistics.mean(x[2] for x in v) for v in by.values())
    ex = statistics.mean(sum(x[1] for x in v if x[0] == 0)/len(v) for v in by.values())
    ce = statistics.mean(sum(x[1] for x in v if x[0] != 0)/len(v) for v in by.values())
    return iv, ex, ce


METRIC = 'density'


def load_config(d, labels, bp):
    nll, counts, extra = {}, {}, {}
    for f in sorted(d.glob('fold*/seed*/results.json')):
        r = json.loads(f.read_text()); fold = r['fold']
        nll.setdefault(fold, []).append(r['metrics']['validation']['macro_nll'])
        val = [x for x in csv.DictReader((f.parent / 'predictions.tsv').open(), delimiter='\t') if x['split'] == 'validation']
        pairs = [(x['sample_id'], x['drug'], float(x['mu'])) for x in val]
        rows = []
        for x in val:
            dn, iv = pair_nll(float(x['mu']), float(x['sigma']), float(x['log2_lower']), float(x['log2_upper']), int(x['kind']))
            if x.get('nll_interval'):
                iv = float(x['nll_interval'])
            rows.append((x['drug'], int(x['kind']), iv if METRIC == 'interval' else dn, iv))
        e = parts(rows); extra.setdefault(fold, []).append(e)
        if METRIC == 'interval':
            nll[fold][-1] = e[0]
        for k, v in sir.vme_me(pairs, labels, bp).items():
            if k == 'All':
                continue
            c = counts.setdefault(k, [0, 0, 0, 0]); c[0] += v['n_R']; c[1] += round(v['vme']*v['n_R']) if v['n_R'] else 0
            c[2] += v['n_S']; c[3] += round(v['me']*v['n_S']) if v['n_S'] else 0
    extra = {k: tuple(statistics.mean(x[i] for x in v) for i in range(3)) for k, v in extra.items()}
    return {k: statistics.mean(v) for k, v in nll.items()}, counts, extra


def rates(counts):
    def agg(drugs):
        c = [sum(counts[d][i] for d in drugs if d in counts) for i in range(4)]
        return (c[1]/c[0] if c[0] else float('nan')), (c[3]/c[2] if c[2] else float('nan'))
    out = {'All': agg(list(counts))}
    for g in set(GROUP_OF.values()):
        out[g] = agg([d for d in counts if GROUP_OF[d] == g])
    return out


def main():
    global METRIC
    p = argparse.ArgumentParser(); p.add_argument('run', type=Path); p.add_argument('--out', type=Path)
    p.add_argument('--metric', choices=('density', 'interval'), default='density'); p.add_argument('--base', default=None); a = p.parse_args()
    METRIC = a.metric
    labels, bp = sir.load()
    base_dir = a.run / ('T1_real' if a.base in (None, 'base') else f'T1_real_{a.base}')
    base_nll, base_counts, base_extra = load_config(base_dir, labels, bp); base_rate = rates(base_counts)
    lines = ['| config | NLL by fold | diff vs base by fold | folds lower | mean diff | VME % (base) | ME % | worst group dVME pp | gate | promote | interval NLL (diff) | exact part (diff) | censored part (diff) |', '|---|---|---|---|---|---|---|---|---|---|---|---|---|']
    def ext(e, ref=None):
        m = [statistics.mean(v[i] for v in e.values()) for i in range(3)]
        if ref is None:
            return ' | '.join(f'{x:.3f}' for x in m)
        r = [statistics.mean(v[i] for v in ref.values()) for i in range(3)]
        return ' | '.join(f'{x:.3f} ({x-y:+.3f})' for x, y in zip(m, r))
    folds = sorted(base_nll)
    lines.append(f"| {a.base or 'base'} | {' '.join(f'{base_nll[f]:.3f}' for f in folds)} | | | mean {statistics.mean(base_nll.values()):.3f} | {100*base_rate['All'][0]:.1f} | {100*base_rate['All'][1]:.1f} | | | | {ext(base_extra)} |")
    for d in sorted([a.run / 'T1_real'] * (a.base not in (None, 'base')) + list(a.run.glob('T1_real_*'))):
        if d == base_dir or not d.exists():
            continue
        nll, counts, extra = load_config(d, labels, bp); rate = rates(counts); fs = [f for f in folds if f in nll]
        diff = [nll[f]-base_nll[f] for f in fs]
        d_tot = 100*(rate['All'][0]-base_rate['All'][0])
        worst = max((100*(rate[g][0]-base_rate[g][0]), g) for g in rate if g != 'All' and rate[g][0] == rate[g][0] and base_rate[g][0] == base_rate[g][0])
        gate = d_tot <= 1 and worst[0] <= 3
        lower = sum(x < 0 for x in diff); md = statistics.mean(diff)
        promote = len(fs) == len(folds) and lower >= 4 and md <= -0.01 and gate
        lines.append(f"| {d.name[8:] or 'base'} | {' '.join(f'{nll[f]:.3f}' for f in fs)} | {' '.join(f'{x:+.3f}' for x in diff)} | {lower}/{len(fs)} | {md:+.3f} | "
                     f"{100*rate['All'][0]:.1f} ({d_tot:+.1f}) | {100*rate['All'][1]:.1f} | {worst[0]:+.1f} ({worst[1]}) | {'ok' if gate else 'FAIL'} | {'YES' if promote else 'no'} | {ext(extra, base_extra)} |")
    text = '\n'.join(lines) + '\n'
    print(text)
    if a.out:
        a.out.write_text(text)


if __name__ == '__main__':
    main()
