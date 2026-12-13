"""Idea 13, check 3 (2/12/2026). Standalone neighbour baselines against the current model on the SAME validation pairs and bins.
Thresholds: 'Idea 13 - Kien truc do thi tong quat.md' (written before any run). No training, no test isolates.

  (i)  nearest Mash neighbour (k = 1) among the fold's train isolates that have a label for the drug: its label interval spread over the bins.
  (ii) isolates of the fold's train with the same drug mechanism profile (error_budget.profile): their label intervals spread over the bins.
  (iii) model: runs/cpu_idea10_e/T1_real_e1_disc (graph+dropnode+bins), nll_interval of its validation rows.
Baselines are smoothed with the drug's train marginal over bins (pseudo-count 1). Metric: interval NLL, mean per drug then over drugs, per fold
(model: mean over seeds). Train of fold g = every labelled isolate with fold != g (incl. the pinned fold -1), so the query's Mash group is never in it.

  python data_check/idea13_check3.py --mash <mash_all.tsv>
"""
import argparse, collections, csv, json, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(HERE)); sys.path.insert(0, str(Path(__file__).resolve().parent)); sys.path.insert(0, str(HERE / 'me_noenz_check'))
from error_budget import profile
from knn_blend0 import interval, bin_mask
RUN = HERE / 'runs/cpu_idea10_e/T1_real_e1_disc'
FOLDS = HERE.parent / 'data/splits/mash_cv5_seed42/folds.tsv'
fold_of = {r['sample_id']: int(r['fold']) for r in csv.DictReader(FOLDS.open(), delimiter='\t')}


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--mash', required=True); a = ap.parse_args()
    ids = sorted(fold_of); ix = {s: i for i, s in enumerate(ids)}
    D = np.full((len(ids), len(ids)), np.nan)
    for line in open(a.mash):
        q, r, d, *_ = line.split('\t'); q = Path(q).name[:-4]; r = Path(r).name[:-4]
        if q in ix and r in ix: D[ix[q], ix[r]] = float(d)
    assert not np.isnan(D).any(), 'incomplete Mash matrix'
    lab = {}
    for f in sorted(RUN.glob('fold*/seed42/predictions.tsv')):
        for r in csv.DictReader(f.open(), delimiter='\t'):
            lab[(r['sample_id'], r['drug'])] = interval(int(r['kind']), float(r['log2_lower']), float(r['log2_upper']))
    prof = {k: profile(*k) for k in lab}
    res = collections.defaultdict(lambda: collections.defaultdict(dict))           # fold -> method -> {seed...}
    per_drug = collections.defaultdict(lambda: collections.defaultdict(list))
    for fdir in sorted(RUN.glob('fold*')):
        g = int(fdir.name[4:])
        for sdir in sorted(fdir.glob('seed*')):
            cuts = json.loads((sdir / 'bins.json').read_text())['cuts']; K = len(cuts) + 1
            rows = [r for r in csv.DictReader((sdir / 'predictions.tsv').open(), delimiter='\t') if r['split'] == 'validation']
            vec = {}
            def v(k):
                if k not in vec: m = bin_mask(cuts, *lab[k]).astype(float); vec[k] = m / m.sum()
                return vec[k]
            tr_by_drug = collections.defaultdict(list)
            for (s, d) in lab:
                if fold_of.get(s, 9) != g: tr_by_drug[d].append(s)
            prior = {d: np.mean([v((s, d)) for s in ss], axis=0) for d, ss in tr_by_drug.items()}
            nlls = collections.defaultdict(lambda: collections.defaultdict(list))
            for r in rows:
                s, d = r['sample_id'], r['drug']; k = (s, d); m = bin_mask(cuts, *lab[k])
                nlls['model'][d].append(float(r['nll_interval']))
                tr = tr_by_drug[d]
                near = min(tr, key=lambda t: D[ix[s], ix[t]])
                p1 = (v((near, d)) + prior[d]) / 2
                same = [t for t in tr if prof[(t, d)] == prof[k]]
                p2 = (sum(v((t, d)) for t in same) + prior[d]) / (len(same) + 1)
                nlls['mash_nn1'][d].append(-np.log(max(p1[m].sum(), 1e-12)))
                nlls['profile'][d].append(-np.log(max(p2[m].sum(), 1e-12)))
                nlls['marginal'][d].append(-np.log(max(prior[d][m].sum(), 1e-12)))
            for meth, dd in nlls.items():
                res[g][meth][sdir.name] = float(np.mean([np.mean(x) for x in dd.values()]))
                for d, x in dd.items(): per_drug[meth][d].append(np.mean(x))
    print('macro interval NLL per fold (mean over seeds for model; baselines use each seed\'s bins)')
    print('fold  model   mash_nn1  profile  marginal | nn1-model  profile-model  nn1-profile')
    gaps = []
    for g in sorted(res):
        m = {k: np.mean(list(v.values())) for k, v in res[g].items()}
        gaps.append((m['mash_nn1'] - m['model'], m['profile'] - m['model'], m['mash_nn1'] - m['profile']))
        print(f"{g:4d}  {m['model']:.3f}   {m['mash_nn1']:.3f}    {m['profile']:.3f}    {m['marginal']:.3f}  |  {gaps[-1][0]:+.3f}     {gaps[-1][1]:+.3f}        {gaps[-1][2]:+.3f}")
    G = np.array(gaps)
    print('folds with nn1-profile >= 0.03 :', int((G[:, 2] >= .03).sum()), '/ 5;  |nn1-model| < 0.03 :', int((np.abs(G[:, 0]) < .03).sum()), '/ 5;  |nn1-profile| < 0.01 :', int((np.abs(G[:, 2]) < .01).sum()), '/ 5')
    print('pooled means: nn1-model %+.3f  profile-model %+.3f  nn1-profile %+.3f' % tuple(G.mean(0)))
    out = HERE / 'runs/idea13_checks'; out.mkdir(parents=True, exist_ok=True)
    json.dump({str(g): {k: dict(v) for k, v in res[g].items()} for g in res}, (out / 'check3.json').open('w'), indent=1)


if __name__ == '__main__':
    main()
