"""Idea 11, level 0, nested selection (2026-11-22). Same lookup and blend as knn_blend0.py (profile keys), vectorised, with
four candidate procedures and an outer cross-fold choice among them, so the design choice itself is out of sample.

Blend for a pair: p = (a * p_model + N) / (a + W), N = sum_j k_j v_j (see knn_blend0.py). Cells where (beta, a) is chosen:
  group        one (beta, a) per drug group (F.GROUPS)
  group_empty  per (drug group, drug profile empty?)
  drug_empty   per (drug, profile empty?)
  guard        group_empty, then per (drug, empty) fall back to the model if the chosen setting is worse than the model
               for that drug on the selection folds ("do no harm" check)
fit(variant, S, E): choose on folds S, each fold h in S scored with the store minus E + {h}.
Level 1 (per variant): fold g gets fit(v, folds - {g}, {g}), scored with store minus {g}.
Nested: for fold g, each variant is scored on every h != g with fit(v, folds - {g, h}, {g, h}) and store minus {g, h};
the variant with the lowest macro NLL over those h is used for g (its level-1 setting). No label of fold g enters.
Writes runs/knn_blend0/<variant>/ and runs/knn_blend0/nested/ (pseudo-runs for paired_bootstrap_folds.py, f1_quantile.py).

  python data_check/knn_blend0_nested.py --run runs/cpu_idea10_e/T1_real_e1_disc
"""
import argparse, collections, csv, json, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(HERE)); sys.path.insert(0, str(Path(__file__).resolve().parent)); sys.path.insert(0, str(HERE / 'me_noenz_check'))
from error_budget import profile
import f1_quantile as F
from knn_blend0 import interval, bin_mask, FOLDS, BETAS, AS, GROUP_OF
VARIANTS = ('group', 'group_empty', 'drug_empty', 'guard')


def main():
    p = argparse.ArgumentParser(); p.add_argument('--run', required=True); p.add_argument('--out', default='runs/knn_blend0'); a = p.parse_args()
    run = Path(a.run); fold_of = {r['sample_id']: int(r['fold']) for r in csv.DictReader(FOLDS.open(), delimiter='\t')}
    lab = {}
    for f in sorted(run.glob('fold*/seed42/predictions.tsv')):
        for r in csv.DictReader(f.open(), delimiter='\t'):
            lab[(r['sample_id'], r['drug'])] = interval(int(r['kind']), float(r['log2_lower']), float(r['log2_upper']))
    drugs = sorted({d for _, d in lab}); prof = {k: profile(*k) for k in lab}
    # store per drug: unique keys, intervals, counts C[fold] (V x I)
    S = {}
    for d in drugs:
        items = [(fold_of[s], prof[(s, d)], iv) for (s, dd), iv in lab.items() if dd == d and s in fold_of]
        keys = sorted({k for _, k, _ in items}); ivs = sorted({iv for _, _, iv in items})
        ki = {k: j for j, k in enumerate(keys)}; ii = {v: j for j, v in enumerate(ivs)}
        C = {f: np.zeros((len(keys), len(ivs))) for f in (-1, 0, 1, 2, 3, 4)}
        for fo, k, iv in items: C[fo][ki[k], ii[iv]] += 1
        J = np.ones((len(keys), len(keys)))
        for x, k1 in enumerate(keys):
            for y, k2 in enumerate(keys):
                u = set(k1) | set(k2); J[x, y] = 1. if not u else len(set(k1) & set(k2)) / len(u)
        K = {b: (J == 1.).astype(float) if b == np.inf else np.exp(b * (J - 1.)) for b in BETAS}
        S[d] = dict(keys=keys, ki=ki, ivs=ivs, C=C, K=K)
    # scored pairs, grouped by (fold, seed, drug)
    blocks = []
    for f in sorted(run.glob('fold*/seed*/probs.tsv')):
        fo, seed = int(f.parts[-3][4:]), f.parts[-2]; cuts = json.loads((f.parent / 'bins.json').read_text())['cuts']
        by = collections.defaultdict(list)
        for x in csv.DictReader(f.open(), delimiter='\t'):
            by[x['drug']].append((x['sample_id'], np.array([float(v) for v in x['probs'].split(';')])))
        for d, rows in by.items():
            P = np.array([r[1] for r in rows]); Pp = P + 1e-6
            MT = np.array([bin_mask(cuts, *lab[(s, d)]) for s, _ in rows], float)
            M = np.array([bin_mask(cuts, *iv) for iv in S[d]['ivs']], float)
            den = Pp @ M.T
            blocks.append(dict(fold=fo, seed=seed, drug=d, cuts=cuts, samples=[s for s, _ in rows], P=P, Pp=Pp, M=M, den=den,
                               ratio=((Pp * MT) @ M.T) / den, pt=(P * MT).sum(1), kidx=np.array([S[d]['ki'][prof[(s, d)]] for s, _ in rows]),
                               empty=np.array([len(prof[(s, d)]) == 0 for s, _ in rows]), exact=[np.isfinite(lab[(s, d)][0]) and lab[(s, d)][1] - lab[(s, d)][0] == 1 for s, _ in rows]))
    folds = sorted({b['fold'] for b in blocks}); wcache = {}

    def wpair(b, beta, excl):
        ck = (b['drug'], beta, excl)
        if ck not in wcache:
            st = S[b['drug']]; Cs = sum(st['C'][f] for f in st['C'] if f not in excl); wcache[ck] = st['K'][beta] @ Cs
        return wcache[ck][b['kidx']]
    scal = {}
    def WN(bi, beta, excl):                      # per pair: total weight W, neighbour mass on the true interval
        ck = (bi, beta, excl)
        if ck not in scal:
            b = blocks[bi]; w = wpair(b, beta, excl); scal[ck] = (w.sum(1), (w * b['ratio']).sum(1))
        return scal[ck]
    def nll(pt, W, Nt, A):
        if A == np.inf: return -np.log(np.maximum(pt, 1e-12))
        return -np.log(np.maximum(np.where(W > 0, (A * pt + Nt) / (A + W), pt), 1e-12))
    def cell(v, b, empty):
        if v == 'group': return np.array([GROUP_OF[b['drug']]] * len(empty), object)
        if v == 'drug_empty': return np.array([(b['drug'], e) for e in empty] if len(empty) else [], object)
        return np.array([(GROUP_OF[b['drug']], e) for e in empty] if len(empty) else [], object)
    def ckey(v, d, e):
        return GROUP_OF[d] if v == 'group' else ((d, e) if v == 'drug_empty' else (GROUP_OF[d], e))

    def fit(v, sel, E):
        # acc[(beta, A)][(cell, drug)] -> list of nll arrays
        acc = collections.defaultdict(lambda: collections.defaultdict(list)); base = collections.defaultdict(list)
        for bi, b in enumerate(blocks):
            if b['fold'] not in sel: continue
            ex = frozenset(E | {b['fold']})
            for e in (False, True):
                m = b['empty'] == e
                if not m.any(): continue
                c = ckey(v, b['drug'], e); base[(b['drug'], e)].append(-np.log(np.maximum(b['pt'][m], 1e-12)))
                for beta in BETAS:
                    W, Nt = WN(bi, beta, ex)
                    for A in AS: acc[(beta, A)][(c, b['drug'], e)].append(nll(b['pt'][m], W[m], Nt[m], A))
        cells = sorted({k[0] for k in acc[(BETAS[0], AS[0])]}, key=str); choice = {}
        for c in cells:
            def sc(k):          # macro over drugs in the cell: per drug pooled mean (empty / non-empty pooled within a drug)
                per = collections.defaultdict(list)
                for (cc, d, e), arrs in acc[k].items():
                    if cc == c: per[d].extend(arrs)
                return np.mean([np.concatenate(x).mean() for x in per.values()])
            choice[c] = min(acc, key=lambda k: (sc(k), -k[1]))
        guard = set()
        if v == 'guard':
            for (c, d, e) in acc[(BETAS[0], AS[0])]:
                k = choice[c]; mine = np.concatenate(acc[k][(c, d, e)]).mean(); mod = np.concatenate(base[(d, e)]).mean()
                if mine > mod: guard.add((d, e))
        return choice, guard

    def apply(v, choice, guard, bi, excl, full=False):
        b = blocks[bi]; out = np.empty(len(b['pt'])); Q = b['P'].copy() if full else None; Wout = np.zeros(len(out))
        for e in (False, True):
            m = b['empty'] == e
            if not m.any(): continue
            beta, A = choice.get(ckey(v, b['drug'], e), (np.inf, np.inf))
            if (b['drug'], e) in guard: A = np.inf
            if A == np.inf: out[m] = -np.log(np.maximum(b['pt'][m], 1e-12)); continue
            W, Nt = WN(bi, beta, excl); out[m] = nll(b['pt'][m], W[m], Nt[m], A); Wout[m] = W[m]
            if full:
                w = wpair(b, beta, excl)[m]; N = b['Pp'][m] * ((w / b['den'][m]) @ b['M'])
                Q[m] = np.where(W[m][:, None] > 0, (A * b['P'][m] + N) / (A + W[m][:, None]), b['P'][m])
        return out, Q, Wout

    def macro(vals):            # vals: list of (drug, nll array) -> mean over drugs of pooled mean
        per = collections.defaultdict(list)
        for d, x in vals: per[d].append(x)
        return np.mean([np.concatenate(x).mean() for x in per.values()])

    level1 = {}
    for v in VARIANTS:
        level1[v] = {g: fit(v, set(folds) - {g}, {g}) for g in folds}
        print('level-1', v, 'done', flush=True)
    nested_pick = {}
    for g in folds:
        sc = {}
        for v in VARIANTS:
            vals = []
            for h in folds:
                if h == g: continue
                ch, gu = fit(v, set(folds) - {g, h}, {g, h})
                for bi, b in enumerate(blocks):
                    if b['fold'] == h: vals.append((b['drug'], apply(v, ch, gu, bi, frozenset({g, h}))[0]))
            sc[v] = macro(vals)
        nested_pick[g] = min(sc, key=sc.get)
        print('fold', g, 'inner scores', {k: round(x, 4) for k, x in sc.items()}, '-> pick', nested_pick[g], flush=True)
    for name in (*VARIANTS, 'nested'):
        od0 = Path(a.out) / name
        for bi, b in enumerate(blocks):
            v = nested_pick[b['fold']] if name == 'nested' else name
            ch, gu = level1[v][b['fold']]; vals, Q, W = apply(v, ch, gu, bi, frozenset({b['fold']}), full=True)
            od = od0 / f"fold{b['fold']}" / b['seed']; od.mkdir(parents=True, exist_ok=True)
            newp, newq = not (od / 'predictions.tsv').exists(), not (od / 'probs.tsv').exists()
            with (od / 'predictions.tsv').open('a') as fp, (od / 'probs.tsv').open('a') as fq:
                wp = csv.writer(fp, delimiter='\t', lineterminator='\n'); wq = csv.writer(fq, delimiter='\t', lineterminator='\n')
                if newp: wp.writerow(['sample_id', 'drug', 'split', 'kind', 'log2_lower', 'log2_upper', 'mu', 'sigma', 'nll', 'nll_interval', 'nbr_weight'])
                if newq: wq.writerow(['sample_id', 'drug', 'probs'])
                for i, s in enumerate(b['samples']):
                    lo, hi = lab[(s, b['drug'])]
                    wp.writerow([s, b['drug'], 'validation', 0 if b['exact'][i] else (1 if lo == -np.inf else 2), lo, hi, '', '', vals[i], vals[i], round(W[i], 3)])
                    wq.writerow([s, b['drug'], ';'.join(f'{x:.5g}' for x in Q[i])])
            (od / 'bins.json').write_text((run / f"fold{b['fold']}" / b['seed'] / 'bins.json').read_text())
        print('wrote', od0, flush=True)
    for v in VARIANTS:
        print(v, 'guarded (drug, empty) per fold:', {g: sorted(level1[v][g][1]) for g in folds} if v == 'guard' else '')
    (Path(a.out) / 'nested_pick.json').write_text(json.dumps({str(g): v for g, v in nested_pick.items()}))


if __name__ == '__main__':
    main()
