"""Idea 13, checks 6' and 7' (2/12/2026). Thresholds: Idea 13 section 12 (written before any run). No GNN training; no test isolates.
 6': fine mechanism types (AMRFinder Element symbol/Method/Subclass) vs coarse Subclass tokens, logistic S/R log-loss, 5 Mash folds, drugs
     cefepime, cefoxitin, imipenem, meropenem, piperacillin_tazobactam.
 7': pure profile lookup vs the model, NLL difference by Mash distance to the nearest labelled train isolate and by profile support.
  python data_check/idea13_check67.py --mash <mash_all.tsv>
"""
import argparse, collections, csv, json, re, sys
from pathlib import Path
import numpy as np
from sklearn.linear_model import LogisticRegression
HERE = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(HERE)); sys.path.insert(0, str(Path(__file__).resolve().parent)); sys.path.insert(0, str(HERE / 'me_noenz_check'))
from analyze_me_genes import amr, RULE, BETA
from error_budget import profile
from knn_blend0 import interval, bin_mask
import sir
labels, bp = sir.load()
fold_of = {r['sample_id']: int(r['fold']) for r in csv.DictReader((HERE.parent / 'data/splits/mash_cv5_seed42/folds.tsv').open(), delimiter='\t')}
samples = sorted(fold_of)
DRUGS6 = ['cefepime', 'cefoxitin', 'imipenem', 'meropenem', 'piperacillin_tazobactam']
rule_of = lambda d: RULE[d]
AMPC = ('blaCMY', 'blaDHA', 'blaFOX', 'blaACC', 'blaMOX', 'blaCFE', 'blaLAT', 'blaMIR')


def refined(s):
    out = set()
    for r in amr(s):
        sym, sub, tp = r['Element symbol'], r['Subclass'], r['Type']
        if tp != 'AMR': continue
        if sym.startswith(('ompK35', 'ompK36')): out.add('porin:' + sym[:6]); continue
        if not sym.startswith('bla'): continue
        if 'CARBAPENEM' in sub: out.add('carbapenemase:' + re.sub(r'-?\d.*$', '', sym)[:9])
        elif sym.startswith('blaCTX-M'): out.add('ESBL:CTX-M')
        elif sym.startswith(AMPC): out.add('AmpC_acquired')
        elif sym.startswith('blaSHV'): out.add('SHV_ESBL' if 'CEPHALOSPORIN' in sub else 'SHV_nonESBL')
        elif sym.startswith('blaTEM'): out.add('TEM_ESBL' if 'CEPHALOSPORIN' in sub else 'TEM_nonESBL')
        elif sym.startswith('blaOXA'): out.add('OXA_narrow')
        else: out.add('bla_other:' + sym[:6])
    return out


def coarse(s, d):
    return {(sub if sub not in ('', 'NA') else c) for sym, c, sub in ((r['Element symbol'], r['Class'], r['Subclass']) for r in amr(s) if r['Type'] == 'AMR') if rule_of(d)(c, sub, sym)}


REF = {s: refined(s) for s in samples}


def check6():
    print("== Check 6': fine vs coarse mechanism features (logistic S/R log-loss) ==")
    res = collections.defaultdict(dict)
    for d in DRUGS6:
        pairs = [(s, labels[(s, d)] == 'R') for s in samples if labels.get((s, d)) in ('S', 'R')]
        print(f'{d}: n={len(pairs)} R share {np.mean([y for _, y in pairs]):.2f}')
        for g in range(5):
            tr = [(s, y) for s, y in pairs if fold_of[s] != g]; va = [(s, y) for s, y in pairs if fold_of[s] == g]
            out = {}
            for name, fn in (('coarse', lambda s: {'c:' + x for x in coarse(s, d)}), ('fine_bla', lambda s: {x for x in REF[s] if not x.startswith('porin')}),
                             ('fine_plus_porin', lambda s: set(REF[s])), ('coarse_plus_fine', lambda s: {'c:' + x for x in coarse(s, d)} | REF[s])):
                feats = [fn(s) for s, _ in tr + va]; cols = sorted({k for f in feats[:len(tr)] for k in f})
                X = np.array([[float(c in f) for c in cols] for f in feats]); ytr = np.array([y for _, y in tr]); yva = np.array([y for _, y in va])
                clf = LogisticRegression(C=1., max_iter=2000).fit(X[:len(tr)], ytr)
                p = np.clip(clf.predict_proba(X[len(tr):])[:, 1], 1e-6, 1 - 1e-6)
                out[name] = float(-np.mean(yva * np.log(p) + (1 - yva) * np.log(1 - p)))
            res[d][g] = out
        print('   fold log-loss coarse / fine_bla / fine+porin / coarse+fine:', ' | '.join('%.3f %.3f %.3f %.3f' % tuple(res[d][g][k] for k in ('coarse', 'fine_bla', 'fine_plus_porin', 'coarse_plus_fine')) for g in range(5)))
    for name in ('fine_bla', 'fine_plus_porin', 'coarse_plus_fine'):
        dl = np.array([[res[d][g][name] - res[d][g]['coarse'] for g in range(5)] for d in DRUGS6]).mean(0)
        print(f'delta {name} - coarse, mean over 5 drugs, per fold: {np.round(dl, 4)}  folds <= -0.02: {int((dl <= -.02).sum())}/5  folds < 0: {int((dl < 0).sum())}/5')
    # secondary: R-rate gap of the fine types
    print('R-rate with minus without (points), fine types with >=10 carriers and >=10 non-carriers, all drugs above:')
    for d in DRUGS6:
        pairs = [(s, labels[(s, d)] == 'R') for s in samples if labels.get((s, d)) in ('S', 'R')]; y = np.array([r for _, r in pairs]); rows = []
        for tp in sorted({x for s, _ in pairs for x in REF[s]}):
            m = np.array([tp in REF[s] for s, _ in pairs])
            if m.sum() >= 10 and (~m).sum() >= 10: rows.append((tp, int(m.sum()), 100 * (y[m].mean() - y[~m].mean())))
        print('  ', d, '; '.join(f'{t}(n={n}) {df:+.0f}' for t, n, df in sorted(rows, key=lambda r: -abs(r[2]))[:6]))


def check7(mash):
    print("\n== Check 7': profile lookup minus model NLL by neighbour distance and support ==")
    RUN = HERE / 'runs/cpu_idea10_e/T1_real_e1_disc'
    ids = samples; ix = {s: i for i, s in enumerate(ids)}; D = np.full((len(ids), len(ids)), np.nan)
    for line in open(mash):
        q, r, d, *_ = line.split('\t'); q = Path(q).name[:-4]; r = Path(r).name[:-4]
        if q in ix and r in ix: D[ix[q], ix[r]] = float(d)
    lab = {}
    for f in sorted(RUN.glob('fold*/seed42/predictions.tsv')):
        for r in csv.DictReader(f.open(), delimiter='\t'): lab[(r['sample_id'], r['drug'])] = interval(int(r['kind']), float(r['log2_lower']), float(r['log2_upper']))
    prof = {k: profile(*k) for k in lab}
    from build_drug_features import GROUPS
    GROUP_OF = {d: g for g, ds in GROUPS.items() for d in ds}
    rows = []                                                  # (fold, drug, dist, support, nll_lookup, nll_model)
    for g in range(5):
        cuts = json.loads((RUN / f'fold{g}/seed42/bins.json').read_text())['cuts']
        vec = {}
        def v(k):
            if k not in vec: m = bin_mask(cuts, *lab[k]).astype(float); vec[k] = m / m.sum()
            return vec[k]
        tr_by = collections.defaultdict(list)
        for (s, d) in lab:
            if fold_of.get(s, 9) != g: tr_by[d].append(s)
        prior = {d: np.mean([v((s, d)) for s in ss], axis=0) for d, ss in tr_by.items()}
        model = collections.defaultdict(list)
        for sd in sorted((RUN / f'fold{g}').glob('seed*')):
            for r in csv.DictReader((sd / 'predictions.tsv').open(), delimiter='\t'):
                if r['split'] == 'validation': model[(r['sample_id'], r['drug'])].append(float(r['nll_interval']))
        for (s, d), nl in model.items():
            k = (s, d); m = bin_mask(cuts, *lab[k]); tr = tr_by[d]
            same = [t for t in tr if prof[(t, d)] == prof[k]]
            p = (sum(v((t, d)) for t in same) + prior[d]) / (len(same) + 1)
            dist = min(D[ix[s], ix[t]] for t in tr)
            rows.append((g, d, dist, len(same), -np.log(max(p[m].sum(), 1e-12)), float(np.mean(nl))))
    R = np.array([(r[0], r[2], r[3], r[4], r[5]) for r in rows]); drugs = np.array([r[1] for r in rows])
    # distance tertiles within fold
    print('lookup minus model NLL (per-drug mean, then over drugs) by distance tertile within each fold; + = lookup worse')
    gaps = []
    for g in range(5):
        sel = R[:, 0] == g; q1, q2 = np.quantile(R[sel, 1], [1/3, 2/3]); out = []
        for lo, hi in ((-1, q1), (q1, q2), (q2, 9)):
            m = sel & (R[:, 1] > lo) & (R[:, 1] <= hi)
            per = [np.mean(R[m & (drugs == d), 3] - R[m & (drugs == d), 4]) for d in sorted(set(drugs[m]))]
            out.append((np.mean(per), int(m.sum())))
        gaps.append(out[2][0] - out[0][0])
        print(f'  fold {g}: near {out[0][0]:+.3f} (n={out[0][1]}, d<={q1:.4f})  mid {out[1][0]:+.3f}  far {out[2][0]:+.3f} (n={out[2][1]}, d>{q2:.4f})  far-near {gaps[-1]:+.3f}')
    G = np.array(gaps); print(f'  far - near: mean {G.mean():+.3f}; folds >= 0.05: {int((G >= .05).sum())}/5; folds < 0.02: {int((G < .02).sum())}/5')
    print('by profile support (pooled folds), lookup - model, per-drug mean then over drugs:')
    for lo, hi, name in ((-1, 0, '0'), (0, 2, '1-2'), (2, 9, '3-9'), (9, 49, '10-49'), (49, 1e9, '>=50')):
        m = (R[:, 2] > lo) & (R[:, 2] <= hi)
        per = [np.mean(R[m & (drugs == d), 3] - R[m & (drugs == d), 4]) for d in sorted(set(drugs[m]))]
        print(f'   support {name:6s} n={int(m.sum()):5d}  gap {np.mean(per):+.3f}')
    print('by drug group (pooled folds): lookup - model')
    grp = collections.defaultdict(list)
    for r in rows: grp[GROUP_OF.get(r[1], 'other')].append(r[4] - r[5])
    for k, v_ in sorted(grp.items()): print(f'   {k:22s} n={len(v_):5d}  gap {np.mean(v_):+.3f}' + ('   <-- lookup worse by > 0.05' if np.mean(v_) > .05 else ''))


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--mash', required=True); a = ap.parse_args()
    check6(); check7(a.mash)
