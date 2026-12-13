"""Idea 11, level 0 (2026-11-22): soft neighbour lookup on the drug's mechanism profile, blended with an existing E1 (bins) run.
No training. For a validation pair (s, d) of fold g:

  neighbours  = labelled isolates of drug d NOT in fold g (= fold-train of g, incl. the pinned fold -1). Mash folds are
                group splits, so a neighbour is never in s's Mash group.
  similarity  = Jaccard of the drug's AMRFinder profile (data_check/error_budget.profile, the profile of the lookup table
                blend in docs/03 5.11), kernel k = exp(beta * (J - 1)); beta = inf -> identical profile only.
  value       = the neighbour's MIC label interval spread over the bins of fold g, proportional to the model's own bin
                probabilities inside that interval (censored labels do not invent a shape).
  blend       = p = (a * p_model + sum_j k_j v_j) / (a + sum_j k_j)   (a = pseudo-count of the model; few or dissimilar
                neighbours -> p ~ p_model automatically). a = inf -> the model.

(beta, a) per drug group are chosen for fold g on the validation pairs of the other 4 folds (all seeds pooled), each of
those scored with a store that excludes BOTH g and itself, so no label of fold g enters any choice. Metric: macro
interval NLL (mean per drug, then over drugs), as paired_bootstrap_folds.py.

Variants: profile (main), shuffled (profiles permuted among isolates within drug: random neighbours), st (similarity =
same ST group: lineage lookup), none (model only, check). Writes pseudo-runs runs/knn_blend0/<variant>/fold*/seed*/ with
predictions.tsv (validation rows, nll_interval) + probs.tsv + bins.json, so paired_bootstrap_folds.py and f1_quantile.py run on them.

  python data_check/knn_blend0.py --run runs/cpu_idea10_e/T1_real_e1_disc
"""
import argparse, collections, csv, json, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(HERE)); sys.path.insert(0, str(Path(__file__).resolve().parent)); sys.path.insert(0, str(HERE / 'me_noenz_check'))
from error_budget import profile
import f1_quantile as F
FOLDS = HERE.parent / 'data/splits/mash_cv5_seed42/folds.tsv'
BETAS = [np.inf, 20., 10., 5., 2.]
AS = [.5, 1., 2., 4., 8., 16., 32., 64., 128., np.inf]
GROUP_OF = {d: g for g, ds in F.GROUPS.items() for d in ds}


def interval(kind, lo, hi):
    """label -> (lo, hi] as the bins head scores it (train_big.py line ~273)."""
    if kind == 0: return lo - 1, lo
    if kind == 1: return -np.inf, hi
    if kind == 2: return lo, np.inf
    return lo, hi


def bin_mask(cuts, lo, hi):
    """bins k (0..K-1, bin k = (cuts[k-1], cuts[k]]) inside (lo, hi], nearest-cut rule of big_model._dist_log_mass."""
    C = np.asarray(cuts); K = len(C) + 1
    pos = lambda v: -1 if v == -np.inf else (K - 1 if v == np.inf else int(np.abs(C - v).argmin()))
    first = pos(lo) + 1; last = K - 1 if hi == np.inf else pos(hi); last = max(last, first)
    m = np.zeros(K, bool); m[first:last + 1] = True
    return m


def main():
    p = argparse.ArgumentParser(); p.add_argument('--run', required=True); p.add_argument('--out', default='runs/knn_blend0')
    p.add_argument('--variants', default='profile,shuffled,st,none')
    p.add_argument('--split-empty', action='store_true', help='choose (beta, a) separately for pairs whose drug profile is empty / not empty')
    a = p.parse_args()
    run = Path(a.run); fold_of = {r['sample_id']: int(r['fold']) for r in csv.DictReader(FOLDS.open(), delimiter='\t')}
    st = {s: g for s, g in F.st.items()}
    # labels (interval) of every labelled pair, from any predictions.tsv (train + validation rows)
    lab = {}
    for f in sorted(run.glob('fold*/seed42/predictions.tsv')):
        for r in csv.DictReader(f.open(), delimiter='\t'):
            lab[(r['sample_id'], r['drug'])] = interval(int(r['kind']), float(r['log2_lower']), float(r['log2_upper']))
    drugs = sorted({d for _, d in lab})
    # model rows: validation pairs with bin probabilities
    runs = []                                   # (fold, seed, cuts, rows[(sample, drug, probs)])
    for f in sorted(run.glob('fold*/seed*/probs.tsv')):
        cuts = json.loads((f.parent / 'bins.json').read_text())['cuts']
        rows = [(x['sample_id'], x['drug'], np.array([float(v) for v in x['probs'].split(';')])) for x in csv.DictReader(f.open(), delimiter='\t')]
        runs.append((int(f.parts[-3][4:]), f.parts[-2], cuts, rows))
    folds = sorted({r[0] for r in runs})
    rng = np.random.default_rng(0)
    base_prof = {(s, d): profile(s, d) for (s, d) in lab}
    ck_of = (lambda s, d: (GROUP_OF[d], len(base_prof[(s, d)]) == 0)) if a.split_empty else (lambda s, d: GROUP_OF[d])

    for variant in a.variants.split(','):
        # key per pair: what similarity is computed on
        if variant == 'shuffled':
            key = {}
            for d in drugs:
                ss = [s for (s, dd) in lab if dd == d]; perm = rng.permutation(len(ss))
                for s, t in zip(ss, perm): key[(s, d)] = base_prof[(ss[t], d)]
        elif variant == 'st':
            key = {(s, d): (st.get(s, 'NA:' + s),) for (s, d) in lab}
        else:
            key = base_prof
        def sim(k1, k2, beta):
            if variant == 'st': J = float(k1 == k2)
            else:
                u = set(k1) | set(k2); J = 1. if not u else len(set(k1) & set(k2)) / len(u)
            if beta == np.inf: return float(J == 1.)
            return float(np.exp(beta * (J - 1.)))
        # store per drug: counter (fold, key, interval) -> n
        store = collections.defaultdict(collections.Counter)
        for (s, d), iv in lab.items():
            if s in fold_of: store[d][(fold_of[s], key[(s, d)], iv)] += 1
        simcache = {}; wcache = {}; mcache = {}
        ivs = {d: sorted({iv for (_, _, iv) in store[d]}) for d in drugs}
        def weights(d, ks, excl, beta):
            """weight per label interval of drug d (vector over ivs[d]) for a scored key ks, store minus folds excl."""
            ck = (d, ks, excl, beta)
            if ck not in wcache:
                w = np.zeros(len(ivs[d])); ix = {iv: j for j, iv in enumerate(ivs[d])}
                for (fo, kj, iv), n in store[d].items():
                    if fo in excl: continue
                    sk = (d, ks, kj, beta)
                    if sk not in simcache: simcache[sk] = sim(ks, kj, beta)
                    w[ix[iv]] += simcache[sk] * n
                wcache[ck] = w
            return wcache[ck]
        def masks(d, cuts):
            ck = (d, tuple(cuts))
            if ck not in mcache: mcache[ck] = np.array([bin_mask(cuts, *iv) for iv in ivs[d]], float)
            return mcache[ck]
        def get(fo, seed, i, s, d, probs, cuts, beta, excl):
            w = weights(d, key[(s, d)], excl, beta); W = w.sum()
            if W < 1e-8: return 0., None
            M = masks(d, cuts); pm = probs + 1e-6
            N = pm * ((w / (M @ pm)) @ M)
            return W, N
        def nll(probs, cuts, iv, W, N, A):
            q = probs if (A == np.inf or W == 0) else (A * probs + N) / (A + W)
            return -np.log(max(q[bin_mask(cuts, *iv)].sum(), 1e-12)), q
        if variant == 'none':
            choice = {g: collections.defaultdict(lambda: (np.inf, np.inf)) for g in folds}
        else:
            choice = {}
            for g in folds:
                choice[g] = collections.defaultdict(lambda: (np.inf, np.inf))
                # per group: macro NLL on the other folds for each (beta, A)
                score = collections.defaultdict(lambda: collections.defaultdict(list))   # grp -> (beta, A) -> per-drug means
                for beta in BETAS:
                    acc = collections.defaultdict(lambda: collections.defaultdict(list))  # (beta,A) -> drug -> nll list
                    for fo, seed, cuts, rows in runs:
                        if fo == g: continue
                        excl = frozenset((g, fo))
                        for i, (s, d, pr) in enumerate(rows):
                            W, N = get(fo, seed, i, s, d, pr, cuts, beta, excl)
                            for A in AS:
                                acc[A][(d, ck_of(s, d))].append(nll(pr, cuts, lab[(s, d)], W, N, A)[0])
                    for A in AS:
                        for (d, ck), v in acc[A].items(): score[ck][(beta, A)].append(np.mean(v))
                for grp, sc in score.items():
                    choice[g][grp] = min(sc, key=lambda k: (np.mean(sc[k]), -k[1]))
                print(variant, 'fold', g, dict(choice[g]), flush=True)
        # apply to fold g with the store minus fold g only, write pseudo-run
        out = Path(a.out) / (variant + ('_split' if a.split_empty else '')); summ = collections.defaultdict(list)
        for fo, seed, cuts, rows in runs:
            od = out / f'fold{fo}' / seed; od.mkdir(parents=True, exist_ok=True)
            with (od / 'predictions.tsv').open('w') as fp, (od / 'probs.tsv').open('w') as fq:
                wp = csv.writer(fp, delimiter='\t', lineterminator='\n'); wq = csv.writer(fq, delimiter='\t', lineterminator='\n')
                wp.writerow(['sample_id', 'drug', 'split', 'kind', 'log2_lower', 'log2_upper', 'mu', 'sigma', 'nll', 'nll_interval', 'nbr_weight'])
                wq.writerow(['sample_id', 'drug', 'probs'])
                for i, (s, d, pr) in enumerate(rows):
                    beta, A = choice[fo][ck_of(s, d)]
                    W, N = (0., None) if A == np.inf else get(fo, seed, i, s, d, pr, cuts, beta, frozenset((fo,)))
                    v, q = nll(pr, cuts, lab[(s, d)], W, N, A)
                    lo, hi = lab[(s, d)]; exact = hi - lo == 1 and np.isfinite(lo)
                    wp.writerow([s, d, 'validation', 0 if exact else (1 if lo == -np.inf else 2), lo, hi, '', '', v, v, round(W, 3)])
                    wq.writerow([s, d, ';'.join(f'{x:.5g}' for x in q)])
            (od / 'bins.json').write_text((run / f'fold{fo}' / seed / 'bins.json').read_text())
        print('wrote', out, flush=True)


if __name__ == '__main__':
    main()
