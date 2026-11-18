"""L4 / M2 for idea 1d: XGBoost with the interval-censored AFT objective (survival:aft, normal), one model per drug,
on the same locus matrix as precheck_interactions.py (AMRFinder genes + POINT/POINT_DISRUPT calls, train-present).

AFT models ln(MIC) = f(x) + s*Z, Z ~ N(0,1). In log2 units: mu = f(x)/ln2, sigma = s/ln2, so the validation NLL is the
same censored Normal NLL (mic_loss.normal_mic_nll) as every neural model. max_depth=1 is an additive model of trees
(no interactions); depth >= 2 allows interactions. Per drug: early stopping and sigma chosen on validation (as the
neural models early-stop on validation), depth reported per value. Exploratory: validation only, test never read.
"""
import argparse, json, math, sys
from pathlib import Path
import numpy as np
import torch
import xgboost as xgb

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parents[1] / 'mic_gnn/graph_model'))
from precheck_interactions import load, save_predictions          # same features, split and labels
from mic_loss import normal_mic_nll

SIGMAS_LOG2 = (0.5, 0.75, 1.0, 1.5, 2.0)


def bounds(k, lo, up):
    """Bounds on the MIC scale (AFT needs 0 <= lower <= upper; inf allowed)."""
    lo2 = np.where(k == 1, 0., np.exp2(lo))
    up2 = np.where(k == 0, np.exp2(lo), np.where(k == 2, np.inf, np.exp2(up)))
    return lo2, up2


def fit_drug(X, tr, va, depth, sig_log2, seed, threads):
    dtr = xgb.DMatrix(X[tr[0]]); dva = xgb.DMatrix(X[va[0]])
    for d, (_, k, lo, up) in ((dtr, tr), (dva, va)):
        l, u = bounds(k, lo, up); d.set_float_info('label_lower_bound', l); d.set_float_info('label_upper_bound', u)
    params = {'objective': 'survival:aft', 'eval_metric': 'aft-nloglik', 'aft_loss_distribution': 'normal',
              'aft_loss_distribution_scale': sig_log2*math.log(2), 'tree_method': 'hist', 'learning_rate': .05,
              'max_depth': depth, 'subsample': .8, 'colsample_bynode': .8, 'min_child_weight': 1., 'seed': seed, 'nthread': threads}
    b = xgb.train(params, dtr, num_boost_round=2000, evals=[(dva, 'val')], early_stopping_rounds=50, verbose_eval=False)
    margin = b.predict(dva, output_margin=True, iteration_range=(0, b.best_iteration+1))
    mu = torch.tensor(margin/math.log(2), dtype=torch.float32); sg = torch.full_like(mu, sig_log2)
    nll = normal_mic_nll(mu, sg, torch.tensor(va[1]), torch.tensor(va[2], dtype=torch.float32), torch.tensor(va[3], dtype=torch.float32))
    return nll, mu, sg, b.best_iteration+1


def fit_drug_inner_cv(X, tr, va, depth, seed, threads, groups, k=5):
    """Fairer variant: sigma and number of trees chosen by grouped k-fold CV inside train (Mash groups never split
    across folds); validation is evaluated once with the chosen settings."""
    rng = np.random.default_rng(seed)
    ug = np.unique(groups[tr[0]]); rng.shuffle(ug); fold_of = {g: i % k for i, g in enumerate(ug)}
    f = np.array([fold_of[g] for g in groups[tr[0]]])
    folds = [(np.where(f != i)[0], np.where(f == i)[0]) for i in range(k)]
    dtr = xgb.DMatrix(X[tr[0]]); l, u = bounds(*tr[1:]); dtr.set_float_info('label_lower_bound', l); dtr.set_float_info('label_upper_bound', u)
    best = None
    for s in SIGMAS_LOG2:
        params = {'objective': 'survival:aft', 'eval_metric': 'aft-nloglik', 'aft_loss_distribution': 'normal',
                  'aft_loss_distribution_scale': s*math.log(2), 'tree_method': 'hist', 'learning_rate': .05,
                  'max_depth': depth, 'subsample': .8, 'colsample_bynode': .8, 'min_child_weight': 1., 'seed': seed, 'nthread': threads}
        cv = xgb.cv(params, dtr, num_boost_round=2000, folds=folds, early_stopping_rounds=50, verbose_eval=False, as_pandas=False)
        curve = cv['test-aft-nloglik-mean']
        score = curve[-1]
        if best is None or score < best[0]:
            best = (score, s, len(curve), params)
    _, s, n, params = best
    b = xgb.train(params, dtr, num_boost_round=n, verbose_eval=False)
    margin = b.predict(xgb.DMatrix(X[va[0]]), output_margin=True)
    mu = torch.tensor(margin/math.log(2), dtype=torch.float32); sg = torch.full_like(mu, s)
    nll = normal_mic_nll(mu, sg, torch.tensor(va[1]), torch.tensor(va[2], dtype=torch.float32), torch.tensor(va[3], dtype=torch.float32))
    return nll, mu, sg, n, s


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--split', default='exploratory_species_qc_seed42')
    p.add_argument('--depths', nargs='+', type=int, default=[1, 2, 3, 4])
    p.add_argument('--seeds', nargs='+', type=int, default=[42, 43, 44])
    p.add_argument('--threads', type=int, default=4)
    p.add_argument('--no-point', action='store_true', help='genes only')
    p.add_argument('--inner-cv', action='store_true', help='choose sigma/trees by grouped CV inside train (fairer)')
    p.add_argument('--save-predictions', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args()
    x, names, drugs, batches, ids = load(a.split, not a.no_point)
    X = x.numpy()
    import csv
    gid = {r['sample_id']: r['group_id'] for r in csv.DictReader(open(HERE.parents[1] / f'mic_gnn/data/splits/{a.split}/genome_splits.tsv'), delimiter='\t')}
    groups = np.array([gid[s] for s in ids])
    parts = {k: [t.numpy() for t in v] for k, v in batches.items()}   # si, di, kind, lo, up
    res = {'inner_cv': a.inner_cv, 'split': a.split, 'features': len(names), 'point': not a.no_point, 'sigmas_log2': SIGMAS_LOG2, 'runs': {}}
    for depth in a.depths:
        for seed in a.seeds:
            rows, per, chosen = [], {}, {}
            for d, drug in enumerate(drugs):
                sel = {}
                for part in ('train', 'validation'):
                    si, di, k, lo, up = parts[part]; m = di == d
                    sel[part] = (si[m], k[m], lo[m], up[m])
                if a.inner_cv:
                    nll, mu, sg, it, s = fit_drug_inner_cv(X, sel['train'], sel['validation'], depth, seed, a.threads, groups)
                else:
                    best = None
                    for s in SIGMAS_LOG2:
                        nll, mu, sg, it = fit_drug(X, sel['train'], sel['validation'], depth, s, seed, a.threads)
                        if best is None or nll.mean() < best[0].mean():
                            best = (nll, mu, sg, it, s)
                    nll, mu, sg, it, s = best
                per[drug] = nll.mean().item(); chosen[drug] = {'sigma_log2': s, 'trees': it}
                v = sel['validation']
                rows.append((torch.tensor(v[0]), torch.full((len(nll),), d), torch.tensor(v[1]), torch.tensor(v[2]), torch.tensor(v[3]), mu, sg, nll))
            pred = [torch.cat([r[i] for r in rows]) for i in range(8)]
            macro = float(np.mean(list(per.values())))
            res['runs'][f'd{depth}_s{seed}'] = {'macro': macro, 'per_drug': per, 'chosen': chosen}
            save_predictions(a.save_predictions / f"locus_xgb_d{depth}{'_gene' if a.no_point else '_point'}{'_innercv' if a.inner_cv else ''}" / f'seed{seed}', pred, ids, drugs)
            print('depth', depth, 'seed', seed, 'macro', round(macro, 4), flush=True)
            a.output.write_text(json.dumps(res, indent=1))


if __name__ == '__main__':
    main()
