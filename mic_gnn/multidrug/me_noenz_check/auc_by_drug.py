"""Step 1 of the 2026-11-22 plan (Idea 10 section 0.8): is the ME drop of a config real (better ranking) or only a moved cut point?
Per drug: AUC of the predicted median mu for R vs S (validation, I excluded), computed inside each fold on the seed-mean mu,
then averaged over folds; plus VME/ME at the standard cut. Compares a config with a base run of the same Kaggle launch.

  python me_noenz_check/auc_by_drug.py --runs runs/kaggle_gate2/merged --base T1_real --cfg T1_real_mask_bio
"""
import argparse, collections, csv, sys
from pathlib import Path
import numpy as np
from sklearn.metrics import roc_auc_score
HERE = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(HERE))
import sir
labels, bp = sir.load()


def load(root, shift=0.):
    acc = collections.defaultdict(list)
    for f in sorted(Path(root).glob('fold*/seed*/predictions.tsv')):
        fold = f.parts[-3]
        for x in csv.DictReader(f.open(), delimiter='\t'):
            if x['split'] == 'validation' and labels.get((x['sample_id'], x['drug'])) in ('S', 'R'):
                acc[(fold, x['drug'], x['sample_id'])].append(float(x['mu']) + shift)
    return {k: np.mean(v) for k, v in acc.items()}


def per_drug(pred):
    by = collections.defaultdict(list)
    for (fold, d, s), mu in pred.items():
        by[(d, fold)].append((labels[(s, d)] == 'R', mu))
    out = {}
    for d in sorted({k[0] for k in by}):
        aucs, vme, me = {}, [0, 0], [0, 0]
        for (dd, fold), v in by.items():
            if dd != d: continue
            y = np.array([a for a, _ in v]); m = np.array([b for _, b in v])
            if 0 < y.sum() < len(y): aucs[fold] = roc_auc_score(y, m)
            c = sir.predicted_class(m, d, bp)
            vme[0] += ((c == 'S') & y).sum(); vme[1] += y.sum(); me[0] += ((c == 'R') & ~y).sum(); me[1] += (~y).sum()
        out[d] = (aucs, vme, me)
    return out


def main():
    p = argparse.ArgumentParser(); p.add_argument('--runs', required=True); p.add_argument('--base', required=True)
    p.add_argument('--cfg', nargs='+', required=True); a = p.parse_args()
    base = per_drug(load(Path(a.runs)/a.base))
    for cfg in a.cfg:
        new = per_drug(load(Path(a.runs)/cfg)); print(f'\n== {cfg} vs {a.base}  (AUC = mean over folds with both classes; folds higher = folds where cfg AUC > base)')
        print(f"{'drug':30s} {'AUC base':>8s} {'AUC cfg':>8s} {'diff':>7s} {'folds+':>6s} | {'VME b/c %':>11s} | {'ME b/c %':>11s}")
        tot = []
        for d in base:
            fb, fc = base[d][0], new[d][0]; common = sorted(set(fb) & set(fc))
            if not common: continue
            ab, ac = np.mean([fb[f] for f in common]), np.mean([fc[f] for f in common]); tot.append(ac - ab)
            pc = lambda t: 100*t[0]/max(t[1], 1)
            print(f"{d:30s} {ab:8.3f} {ac:8.3f} {ac-ab:+7.3f} {sum(fc[f] > fb[f] for f in common):>3d}/{len(common)} | {pc(base[d][1]):5.1f}/{pc(new[d][1]):5.1f} | {pc(base[d][2]):5.1f}/{pc(new[d][2]):5.1f}")
        print(f"{'mean over drugs':30s} {'':8s} {'':8s} {np.mean(tot):+7.3f}")


if __name__ == '__main__':
    main()
