"""Idea 11, step 1 upgrades of the level-0.5 gate (2026-11-22). No GNN training; input = probs.tsv of an E1 (bins) run.
Same store / fold rules as knn_blend05.py (store for fold g never contains g; when a gate is fitted on fold h, the store
also excludes h). Four upgrades, each a switch, all inside one learned softmax gate (features have no label info):

  T  Turnbull values: a neighbour estimate is the NPMLE (EM) of the bin distribution from the neighbours' censored
     intervals, with pseudo-count 1 toward the store's drug marginal (also NPMLE). Independent of the model, unlike the
     old "spread the interval by the model's own probabilities".
  B  back-off components (Katz / credibility idea): besides exact profile (beta=inf) and soft (beta=5), two coarser
     exact-match levels: gene family (allele stripped: blaCTX-M-15 -> blaCTX-M, gyrA_S83I -> gyrA) and AMRFinder
     Subclass set. The gate sees log1p(count) of each level, so it learns how much to trust each level.
  P  product of experts: extra component softmax(log p_model + sum_k gamma_k log Q_k) over the neighbour estimates,
     gamma_k = softplus(linear(x)) >= 0, so agreement sharpens instead of only averaging.
  W  learned gene weights (NCA): weighted Jaccard sum_{g in A&B} w_g / sum_{g in A|B} w_g, w_g = softplus(u_g) per drug,
     beta learned, fitted on the store only (query fold f, neighbours from the other non-excluded folds), values uniform
     inside each interval for the fit. Used as an extra soft component.

Variants: v0 = gate_full replica (spread values), T, T+B, T+P, T+W, all = T+B+P+W. Nested choice among variants as in
knn_blend0_nested.py (for fold g the variant with the best inner score on h != g is used; no label of g enters).
Writes pseudo-runs runs/knn_blend1/<variant>/ and runs/knn_blend1/nested/ + timing.json + gene_weights.json.

  /media/data3/users/luongdth/anaconda3/envs/gr2/bin/python data_check/knn_blend1.py --run runs/cpu_idea10_e/T1_real_e1_disc
"""
import argparse, collections, csv, json, re, sys, time
from pathlib import Path
import numpy as np, torch
HERE = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(HERE)); sys.path.insert(0, str(Path(__file__).resolve().parent)); sys.path.insert(0, str(HERE / 'me_noenz_check'))
from error_budget import profile
from analyze_me_genes import amr, RULE, BETA
from knn_blend0 import interval, bin_mask, FOLDS
VARIANTS = {'v0': dict(T=0, B=0, P=0, W=0), 'T': dict(T=1, B=0, P=0, W=0), 'TB': dict(T=1, B=1, P=0, W=0),
            'TP': dict(T=1, B=0, P=1, W=0), 'TW': dict(T=1, B=0, P=0, W=1), 'all': dict(T=1, B=1, P=1, W=1)}
STORE_FOLDS = (-1, 0, 1, 2, 3, 4)


def rule_of(d):
    if d in RULE: return RULE[d]
    if d in BETA or d == 'ampicillin': return lambda c, sub, g: c == 'BETA-LACTAM'
    if d == 'nitrofurantoin': return lambda c, sub, g: 'NITROFURAN' in c
    return lambda c, sub, g: False


def family(sym):
    if '_' in sym: return sym.split('_')[0]
    if sym.startswith('bla'): return re.sub(r'-?\d+$', '', sym)
    return re.sub(r'(-cr)?\d+$', '', sym)


def profile_sub(s, d):
    r = rule_of(d)
    return tuple(sorted({x['Subclass'] + ('|pm' if x.get('Subtype', '').startswith('POINT') else '')
                         for x in amr(s) if r(x['Class'], x['Subclass'], x['Element symbol'])}))


def entropy(Q):
    Q = np.clip(Q, 1e-12, 1); return -(Q * np.log(Q)).sum(1) / np.log(Q.shape[1])


def turnbull(Wk, M, prior, c0=1., iters=60):
    """Wk (n x I) weighted interval counts, M (I x K) interval->bin masks, prior (K,). Returns (n x K) NPMLE with pseudo-count c0."""
    W = Wk.sum(1, keepdims=True); p = np.tile(prior, (len(Wk), 1))
    for _ in range(iters):
        den = np.maximum(p @ M.T, 1e-12); p = (p * ((Wk / den) @ M) + c0 * prior) / (W + c0)
    return p


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--run', required=True); ap.add_argument('--out', default='runs/knn_blend1')
    ap.add_argument('--l2', type=float, default=1e-2); ap.add_argument('--variants', default=','.join(VARIANTS))
    ap.add_argument('--no-nested', action='store_true'); a = ap.parse_args()
    torch.set_default_dtype(torch.float64); torch.set_num_threads(4); T0 = time.time(); timing = {}
    run = Path(a.run); fold_of = {r['sample_id']: int(r['fold']) for r in csv.DictReader(FOLDS.open(), delimiter='\t')}
    lab = {}
    for f in sorted(run.glob('fold*/seed42/predictions.tsv')):
        for r in csv.DictReader(f.open(), delimiter='\t'):
            lab[(r['sample_id'], r['drug'])] = interval(int(r['kind']), float(r['log2_lower']), float(r['log2_upper']))
    drugs = sorted({d for _, d in lab}); di = {d: j for j, d in enumerate(drugs)}
    LEVELS = ('prof', 'fam', 'sub')
    keyf = {'prof': lambda s, d: profile(s, d), 'fam': lambda s, d: tuple(sorted({family(g) for g in profile(s, d)})), 'sub': profile_sub}
    key = {lv: {k: keyf[lv](*k) for k in lab} for lv in LEVELS}
    fold_cuts = {}
    for f in sorted(run.glob('fold*/seed42/bins.json')): fold_cuts[int(f.parts[-3][4:])] = json.loads(f.read_text())['cuts']
    # store per (drug, level): keys, intervals, counts per fold
    S = {}
    for d in drugs:
        for lv in LEVELS:
            items = [(fold_of[s], key[lv][(s, d)], iv) for (s, dd), iv in lab.items() if dd == d and s in fold_of]
            keys = sorted({k for _, k, _ in items}); ivs = sorted({iv for _, _, iv in items})
            ki = {k: j for j, k in enumerate(keys)}; ii = {v: j for j, v in enumerate(ivs)}
            C = {f: np.zeros((len(keys), len(ivs))) for f in STORE_FOLDS}
            for fo, k, iv in items: C[fo][ki[k], ii[iv]] += 1
            ent = dict(keys=keys, ki=ki, ivs=ivs, C=C)
            if lv == 'prof':
                J = np.array([[1. if not (set(k1) | set(k2)) else len(set(k1) & set(k2)) / len(set(k1) | set(k2)) for k2 in keys] for k1 in keys])
                ent['K'] = {np.inf: (J == 1.).astype(float), 5.: np.exp(5. * (J - 1.))}
                genes = sorted({g for k in keys for g in k}); gi = {g: j for j, g in enumerate(genes)}
                A = np.zeros((len(keys), len(genes)))
                for x, k in enumerate(keys):
                    for g in k: A[x, gi[g]] = 1
                ent.update(genes=genes, A=A)
            else:
                ent['K'] = {np.inf: np.eye(len(keys))}
            S[(d, lv)] = ent
    timing['load_s'] = round(time.time() - T0, 1); print('loaded', timing, flush=True)
    blocks = []
    for f in sorted(run.glob('fold*/seed*/probs.tsv')):
        fo, seed = int(f.parts[-3][4:]), f.parts[-2]; cuts = fold_cuts[fo]
        by = collections.defaultdict(list)
        for x in csv.DictReader(f.open(), delimiter='\t'):
            by[x['drug']].append((x['sample_id'], np.array([float(v) for v in x['probs'].split(';')])))
        for d, rows in by.items():
            P = np.array([r[1] for r in rows]); MT = np.array([bin_mask(cuts, *lab[(s, d)]) for s, _ in rows], float)
            Ms = {lv: np.array([bin_mask(cuts, *iv) for iv in S[(d, lv)]['ivs']], float) for lv in LEVELS}
            blocks.append(dict(fold=fo, seed=seed, drug=d, samples=[s for s, _ in rows], P=P, Pp=P + 1e-6, MT=MT, Ms=Ms,
                               kidx={lv: np.array([S[(d, lv)]['ki'][key[lv][(s, d)]] for s, _ in rows]) for lv in LEVELS},
                               empty=np.array([len(key['prof'][(s, d)]) == 0 for s, _ in rows], float)))
    folds = sorted({b['fold'] for b in blocks})

    # ---------- W: learned gene weights (NCA on the store) ----------
    wcache = {}
    def gene_kernel(d, excl):
        ck = (d, excl)
        if ck in wcache: return wcache[ck]
        st = S[(d, 'prof')]; A = torch.tensor(st['A']); G = A.shape[1]
        if G == 0:
            wcache[ck] = (st['K'][5.], {}); return wcache[ck]
        cuts = fold_cuts[min(set(folds) - set(excl)) if set(folds) - set(excl) else folds[0]]
        Mi = np.array([bin_mask(cuts, *iv) for iv in st['ivs']], float); U = torch.tensor(Mi / Mi.sum(1, keepdims=True)); Mt = torch.tensor(Mi)
        qf = [f for f in folds if f not in excl]
        marg = sum(st['C'][f] for f in STORE_FOLDS if f not in excl).sum(0); marg_bins = torch.tensor((marg @ (Mi / Mi.sum(1, keepdims=True))) / max(marg.sum(), 1))
        u = torch.full((G,), float(np.log(np.e - 1)), requires_grad=True); lb = torch.tensor(np.log(5.), requires_grad=True)
        Cq = {f: torch.tensor(st['C'][f]) for f in qf}
        Cs = {f: torch.tensor(sum(st['C'][f2] for f2 in STORE_FOLDS if f2 not in excl and f2 != f)) for f in qf}
        opt = torch.optim.LBFGS([u, lb], max_iter=60, line_search_fn='strong_wolfe')
        def kern():
            w = torch.nn.functional.softplus(u) + 1e-4; inter = (A * w) @ A.T; rs = A @ w; uni = rs[:, None] + rs[None, :] - inter
            J = torch.where(uni > 0, inter / uni.clamp_min(1e-12), torch.ones_like(uni)); return torch.exp(lb.exp() * (J - 1.))
        def closure():
            opt.zero_grad(); K = kern(); loss = 0.; n = 0.
            for f in qf:
                Wk = K @ Cs[f]; W = Wk.sum(1, keepdim=True); Q = (Wk @ U + marg_bins) / (W + 1.)
                mass = (Q @ Mt.T).clamp_min(1e-12); loss = loss - (Cq[f] * torch.log(mass)).sum(); n = n + Cq[f].sum()
            loss = loss / n + 1e-3 * ((u - float(np.log(np.e - 1))) ** 2).sum(); loss.backward(); return loss
        try: opt.step(closure)
        except Exception as e: print('W fit failed', d, excl, e, flush=True)
        with torch.no_grad():
            K = kern().numpy(); w = (torch.nn.functional.softplus(u) + 1e-4).numpy()
        wcache[ck] = (K, {g: round(float(x), 3) for g, x in zip(st['genes'], w)}, float(lb.exp()))
        return wcache[ck]

    # ---------- components per (block, excl, variant flags) ----------
    tcache = {}; ccache = {}
    def neighbour(bi, excl, lv, Kmat, tag, use_T):
        b = blocks[bi]; st = S[(b['drug'], lv)]; Cs = sum(st['C'][f] for f in STORE_FOLDS if f not in excl)
        Wkeys = Kmat @ Cs; M = b['Ms'][lv]; w = Wkeys[b['kidx'][lv]]; W = w.sum(1)
        if use_T:
            ck = (b['drug'], lv, tag, excl, b['fold'])
            if ck not in tcache:
                marg = Cs.sum(0, keepdims=True); prior = turnbull(marg, M, np.full(M.shape[1], 1. / M.shape[1]), c0=1.)[0]
                prior = .99 * prior + .01 / M.shape[1]; tcache[ck] = turnbull(Wkeys, M, prior)
            Q = tcache[ck][b['kidx'][lv]]
        else:
            den = b['Pp'] @ M.T; N = b['Pp'] * ((w / den) @ M); Q = np.where(W[:, None] > 0, N / np.maximum(W, 1e-12)[:, None], b['P'])
        return Q, W

    def comps(bi, excl, fl):
        ck = (bi, excl, tuple(sorted(fl.items())))
        if ck in ccache: return ccache[ck]
        b = blocks[bi]; d = b['drug']; st = S[(d, 'prof')]; Qs, Ws = [], []
        for beta in (np.inf, 5.):
            Q, W = neighbour(bi, excl, 'prof', st['K'][beta], beta, fl['T']); Qs.append(Q); Ws.append(W)
        if fl['B']:
            for lv in ('fam', 'sub'):
                Q, W = neighbour(bi, excl, lv, S[(d, lv)]['K'][np.inf], 'inf', 1); Qs.append(Q); Ws.append(W)
        if fl['W']:
            Q, W = neighbour(bi, excl, 'prof', gene_kernel(d, excl)[0], 'W', 1); Qs.append(Q); Ws.append(W)
        feat = [b['empty'], entropy(b['P'])]
        for Q, W in zip(Qs, Ws): feat += [np.log1p(W), entropy(Q), .5 * np.abs(b['P'] - Q).sum(1)]
        n = len(b['samples']); oh = np.zeros((n, len(drugs))); oh[:, di[d]] = 1
        X = np.concatenate([oh, np.stack(feat, 1)], 1)
        mass = np.stack([(b['P'] * b['MT']).sum(1)] + [(Q * b['MT']).sum(1) for Q in Qs], 1)
        on = np.stack([np.ones(n)] + [W > 0 for W in Ws], 1).astype(bool)
        out = dict(X=X, mass=mass, on=on, Qs=Qs, Ws=Ws); ccache[ck] = out
        return out

    def forward(params, X, on, P, MT, Qs, fl):
        th, bs = params['theta'], params['bias']
        z = torch.cat([torch.zeros(len(X), 1), X @ th + bs], 1)
        if fl['P']:
            g = torch.nn.functional.softplus(X @ params['tg'] + params['bg'])          # n x ncomp_nbr
            onn = on[:, 1:1 + len(Qs)].to(X.dtype)
            logit = torch.where(P > 0, torch.log(P.clamp_min(1e-9)), torch.full_like(P, -torch.inf)) + sum((g[:, k] * onn[:, k])[:, None] * torch.log(Qs[k].clamp_min(1e-9)) for k in range(len(Qs)))
            Qp = torch.softmax(logit, 1); mp = (Qp * MT).sum(1, keepdim=True)
        else: Qp = mp = None
        onz = torch.cat([on, torch.ones(len(X), 1, dtype=torch.bool)], 1) if fl['P'] else on
        lam = torch.softmax(z.masked_fill(~onz, -torch.inf), 1)
        return lam, Qp, mp

    def fit_gate(v, train_folds, store_excl, apply_fold, apply_excl):
        fl = VARIANTS[v]; Xs, Ms, Os, Ps, MTs, Qss, dl = [], [], [], [], [], [], []
        for bi, b in enumerate(blocks):
            if b['fold'] not in train_folds: continue
            c = comps(bi, frozenset(store_excl | {b['fold']}), fl)
            Xs.append(c['X']); Ms.append(c['mass']); Os.append(c['on']); Ps.append(b['P']); MTs.append(b['MT']); Qss.append(c['Qs']); dl += [b['drug']] * len(c['X'])
        X = np.concatenate(Xs); mass = np.concatenate(Ms); on = np.concatenate(Os); nq = len(Qss[0])
        cnt = collections.Counter(dl); wt = np.array([1. / cnt[d] for d in dl]); wt /= wt.sum()
        nd = len(drugs) + 1; mu = X[:, nd:].mean(0); sd = X[:, nd:].std(0) + 1e-9
        norm = lambda Z: np.concatenate([Z[:, :nd], (Z[:, nd:] - mu) / sd], 1)
        T = lambda z: torch.tensor(z)
        Xt, Mt, Ot, Wt = T(norm(X)), T(mass), T(on), T(wt)
        nout = mass.shape[1] - 1 + (1 if fl['P'] else 0)
        params = dict(theta=torch.zeros(X.shape[1], nout, requires_grad=True), bias=torch.full((nout,), -2., requires_grad=True))
        if fl['P']:
            params['tg'] = torch.zeros(X.shape[1], nq, requires_grad=True); params['bg'] = torch.full((nq,), float(np.log(np.e ** .5 - 1)), requires_grad=True)
            Kmax = max(p.shape[1] for p in Ps); pad = lambda Z, v: np.pad(Z, ((0, 0), (0, Kmax - Z.shape[1])), constant_values=v)
            Pt, MTt = T(np.concatenate([pad(p, 0.) for p in Ps])), T(np.concatenate([pad(m, 0.) for m in MTs]))
            Qt = [T(np.concatenate([pad(q[k], 1e-30) for q in Qss])) for k in range(nq)]
        opt = torch.optim.LBFGS(list(params.values()), max_iter=300, line_search_fn='strong_wolfe')
        def closure():
            opt.zero_grad()
            lam, Qp, mp = forward(params, Xt, Ot, Pt if fl['P'] else None, MTt if fl['P'] else None, Qt if fl['P'] else None, fl) if fl['P'] else forward(params, Xt, Ot, None, None, [None] * nq, fl)
            M_all = torch.cat([Mt, mp], 1) if fl['P'] else Mt
            loss = -(Wt * torch.log((lam * M_all).sum(1).clamp_min(1e-12))).sum() + a.l2 * sum((params[k] ** 2).sum() for k in ('theta', 'tg') if k in params)
            loss.backward(); return loss
        for _ in range(3): opt.step(closure)
        res = {}
        for bi, b in enumerate(blocks):
            if b['fold'] != apply_fold: continue
            c = comps(bi, frozenset(apply_excl), fl)
            with torch.no_grad():
                Qt_ = [T(q) for q in c['Qs']]
                lam, Qp, mp = forward(params, T(norm(c['X'])), T(c['on']), T(b['P']), T(b['MT']), Qt_, fl)
                lam = lam.numpy(); M_all = np.concatenate([c['mass'], mp.numpy()], 1) if fl['P'] else c['mass']
                comp = [b['P']] + c['Qs'] + ([Qp.numpy()] if fl['P'] else [])
            Q = sum(lam[:, k:k + 1] * comp[k] for k in range(len(comp)))
            res[bi] = (-np.log(np.maximum((lam * M_all).sum(1), 1e-12)), Q, lam[:, 0])
        return res

    def macro(vals):
        per = collections.defaultdict(list)
        for d, x in vals: per[d].append(x)
        return float(np.mean([np.concatenate(x).mean() for x in per.values()]))

    variants = a.variants.split(','); level1 = {}
    for v in variants:
        t = time.time(); level1[v] = {}
        for g in folds: level1[v].update(fit_gate(v, set(folds) - {g}, {g}, g, {g}))
        timing[f'level1_{v}_s'] = round(time.time() - t, 1)
        sc = {g: macro([(blocks[bi]['drug'], r[0]) for bi, r in level1[v].items() if blocks[bi]['fold'] == g]) for g in folds}
        print(f'level-1 {v}: per fold', {g: round(x, 4) for g, x in sc.items()}, 'mean', round(np.mean(list(sc.values())), 4), timing[f'level1_{v}_s'], 's', flush=True)
    nested_pick = {}
    if not a.no_nested:
        t = time.time()
        for g in folds:
            sc = {}
            for v in variants:
                vals = []
                for h in folds:
                    if h == g: continue
                    r = fit_gate(v, set(folds) - {g, h}, {g, h}, h, {g, h})
                    vals += [(blocks[bi]['drug'], x[0]) for bi, x in r.items()]
                sc[v] = macro(vals)
            nested_pick[g] = min(sc, key=sc.get)
            print('fold', g, 'inner', {k: round(x, 4) for k, x in sc.items()}, '-> pick', nested_pick[g], flush=True)
        timing['nested_s'] = round(time.time() - t, 1)
    names = variants + (['nested'] if nested_pick else [])
    for name in names:
        od0 = Path(a.out) / name
        for bi, b in enumerate(blocks):
            v = nested_pick[b['fold']] if name == 'nested' else name
            vals, Q, lam0 = level1[v][bi]
            od = od0 / f"fold{b['fold']}" / b['seed']; od.mkdir(parents=True, exist_ok=True)
            newp = not (od / 'predictions.tsv').exists()
            with (od / 'predictions.tsv').open('a') as fp, (od / 'probs.tsv').open('a') as fq:
                wp = csv.writer(fp, delimiter='\t', lineterminator='\n'); wq = csv.writer(fq, delimiter='\t', lineterminator='\n')
                if newp:
                    wp.writerow(['sample_id', 'drug', 'split', 'kind', 'log2_lower', 'log2_upper', 'mu', 'sigma', 'nll', 'nll_interval', 'lambda_model']); wq.writerow(['sample_id', 'drug', 'probs'])
                for i, s in enumerate(b['samples']):
                    lo, hi = lab[(s, b['drug'])]; ex = np.isfinite(lo) and hi - lo == 1
                    wp.writerow([s, b['drug'], 'validation', 0 if ex else (1 if lo == -np.inf else 2), lo, hi, '', '', vals[i], vals[i], round(float(lam0[i]), 4)])
                    wq.writerow([s, b['drug'], ';'.join(f'{x:.5g}' for x in Q[i])])
            (od / 'bins.json').write_text((run / f"fold{b['fold']}" / b['seed'] / 'bins.json').read_text())
    timing['total_s'] = round(time.time() - T0, 1)
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    (out / 'timing.json').write_text(json.dumps(timing, indent=1)); (out / 'nested_pick.json').write_text(json.dumps({str(g): v for g, v in nested_pick.items()}))
    gw = {f'{d}|excl={sorted(e)}': dict(beta=round(v[2], 2), w=dict(sorted(v[1].items(), key=lambda x: -x[1])[:15])) for (d, e), v in wcache.items() if len(e) == 1 and len(v) == 3}
    (out / 'gene_weights.json').write_text(json.dumps(gw, indent=1)); print('timing', timing, flush=True)


if __name__ == '__main__':
    main()
