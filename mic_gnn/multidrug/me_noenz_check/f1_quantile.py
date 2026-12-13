"""F1 (plan step 5, 2026-11-22): per-drug decision quantile for an E1 (bins) model, chosen cross-fold.

The standard rule calls S/I/R from the MEDIAN of the predicted MIC distribution (q = 0.5). Here the predicted MIC is the
q-quantile of the distribution (bin right edge, as the E1 summary does) and q is chosen per drug. q > 0.5 = more R calls
(equivalent to threshold P(R) >= 1 - q), q < 0.5 = fewer. The S/I/R labels, the CLSI 2017 breakpoints and the I handling are untouched.
q for fold f is chosen on the validation pairs of the OTHER 4 folds (all seeds pooled), applied to fold f. Needs probs.tsv from
`train_big.py --predict-only`. Rules: vme_cap = lowest ME with VME <= VME(q=.5) + 1 pp; balanced = lowest VME + ME.

  python me_noenz_check/f1_quantile.py --run runs/cpu_idea10_e/T1_real_e1_disc
"""
import argparse, collections, csv, json, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(HERE)); sys.path.insert(0, str(Path(__file__).resolve().parent))
import sir
from analyze_me_genes import enzyme, ST, BETA
labels, bp = sir.load()
st = {r['sample_id']: r['group_id'] for r in csv.DictReader(ST.open(), delimiter='\t')}
QS = [round(x, 2) for x in np.arange(.1, .91, .05)]
GROUPS = {'aminoglycoside': ['amikacin', 'gentamicin', 'tobramycin'], 'tetracycline': ['tetracycline'], 'quinolone': ['ciprofloxacin', 'levofloxacin'],
          'carbapenem': ['imipenem', 'meropenem'], 'cephalosporin': ['cefazolin', 'cefepime', 'cefoxitin', 'ceftazidime', 'ceftriaxone', 'cefuroxime_sodium'],
          'penicillin_inh': ['ampicillin', 'ampicillin_sulbactam', 'piperacillin_tazobactam'], 'monobactam': ['aztreonam'], 'other': ['nitrofurantoin', 'trimethoprim_sulfamethoxazole']}


def load(run):
    rows = []                                              # (fold, seed, sample, drug, lab, cdf over bins, edges)
    for f in sorted(Path(run).glob('fold*/seed*/probs.tsv')):
        fold, seed = f.parts[-3], f.parts[-2]; edges = np.array(json.loads((f.parent / 'bins.json').read_text())['edges'])
        for x in csv.DictReader(f.open(), delimiter='\t'):
            lab = labels.get((x['sample_id'], x['drug']))
            if lab in ('S', 'R'):
                rows.append((fold, seed, x['sample_id'], x['drug'], lab, np.cumsum([float(v) for v in x['probs'].split(';')]), edges))
    return rows


def call(cdf, edges, drug, q):
    k = min(int((cdf < q - 1e-9).sum()), len(edges) - 1)
    return str(sir.predicted_class(edges[k], drug, bp))


def counts(rows, q_of):
    c = collections.Counter()
    for fold, seed, s, d, lab, cdf, edges in rows:
        cl = call(cdf, edges, d, q_of(fold, d)); c[(d, lab, cl)] += 1
    return c


def vme_me(c, drugs=None):
    R = sum(v for (d, l, _), v in c.items() if l == 'R' and (drugs is None or d in drugs)); S = sum(v for (d, l, _), v in c.items() if l == 'S' and (drugs is None or d in drugs))
    rs = sum(v for (d, l, k), v in c.items() if l == 'R' and k == 'S' and (drugs is None or d in drugs)); sr = sum(v for (d, l, k), v in c.items() if l == 'S' and k == 'R' and (drugs is None or d in drugs))
    return 100*rs/max(R, 1), 100*sr/max(S, 1), R, S


def main():
    p = argparse.ArgumentParser(); p.add_argument('--run', required=True); a = p.parse_args()
    rows = load(a.run); folds = sorted({r[0] for r in rows}); drugs = sorted({r[3] for r in rows})
    base = counts(rows, lambda f, d: .5)
    print(f'baseline q=0.5 (median rule): VME {vme_me(base)[0]:.1f}  ME {vme_me(base)[1]:.1f}   (docs: 3.8 / 12.6)')
    per = collections.defaultdict(lambda: collections.defaultdict(collections.Counter))   # fold -> q -> counts
    for q in QS:
        for fold in folds:
            per[fold][q] = counts([r for r in rows if r[0] == fold], lambda f, d: q)
    def choose(rule, fold):
        out = {}
        for d in drugs:
            agg = {}
            for q in QS:
                c = collections.Counter()
                for f2 in folds:
                    if f2 != fold: c.update({k: v for k, v in per[f2][q].items() if k[0] == d})
                agg[q] = vme_me(c, {d})
            v0, m0 = agg[.5][0], agg[.5][1]
            if rule == 'balanced': out[d] = min(QS, key=lambda q: (agg[q][0] + agg[q][1], abs(q - .5)))
            else:
                ok = [q for q in QS if agg[q][0] <= v0 + 1.0]; out[d] = min(ok, key=lambda q: (agg[q][1], abs(q - .5)))
        return out
    sub = lambda r: r[3] in BETA and not enzyme(r[2]) and st.get(r[2]) != 'ST258'
    for rule in ('vme_cap', 'balanced'):
        ch = {f: choose(rule, f) for f in folds}
        new = counts(rows, lambda f, d: ch[f][d])
        csub_b = counts([r for r in rows if sub(r)], lambda f, d: .5); csub_n = counts([r for r in rows if sub(r)], lambda f, d: ch[f][d])
        v0, m0, _, _ = vme_me(base); v1, m1, _, _ = vme_me(new)
        print(f'\n== rule {rule}: all 20 drugs  VME {v0:.1f} -> {v1:.1f}   ME {m0:.1f} -> {m1:.1f}')
        bs, ns = vme_me(csub_b), vme_me(csub_n); print(f'   beta-lactam, S/R without enzyme, not ST258:  VME {bs[0]:.1f} -> {ns[0]:.1f}   ME {bs[1]:.1f} -> {ns[1]:.1f}')
        print(f"   {'group':16s} {'VME before->after':>18s}  {'ME before->after':>18s}   gate(+3 pp VME): ")
        for g, ds in GROUPS.items():
            b, n = vme_me(base, set(ds)), vme_me(new, set(ds))
            print(f"   {g:16s} {b[0]:6.1f} -> {n[0]:5.1f}  (R={b[2]:4d})  {b[1]:6.1f} -> {n[1]:5.1f}  (S={b[3]:4d})   {'FAIL' if n[0] - b[0] > 3 else 'ok'}")
        print('   chosen q per drug over the 5 folds (0.5 = unchanged):')
        for d in drugs:
            qs = [ch[f][d] for f in folds]
            if any(abs(q - .5) > 1e-9 for q in qs): print(f'     {d:30s} {qs}')
        # per-fold sign: ME and VME of the new rule vs baseline
        print('   per fold (VME, ME) before -> after:', '; '.join(f"{f[-1]}: {vme_me(counts([r for r in rows if r[0]==f], lambda ff,d:.5))[0]:.1f},{vme_me(counts([r for r in rows if r[0]==f], lambda ff,d:.5))[1]:.1f} -> {vme_me(counts([r for r in rows if r[0]==f], lambda ff,d:ch[f][d]))[0]:.1f},{vme_me(counts([r for r in rows if r[0]==f], lambda ff,d:ch[f][d]))[1]:.1f}" for f in folds))


if __name__ == '__main__':
    main()
