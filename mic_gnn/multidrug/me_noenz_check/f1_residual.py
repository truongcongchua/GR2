"""Where do the errors left after F1 come from? (2026-11-22)
Applies the F1 rule (vme_cap, q chosen cross-fold) to graph+dropnode+bins, then breaks the remaining ME (S called R) and
VME (R called S) pairs down by drug group, resistance gene present or not, ST258, label type (how far below/above the
breakpoint the true MIC is) and model confidence P(R). Then, inside beta-lactam S/R isolates without ESBL/carbapenemase,
lists the AMRFinder calls whose presence differs most between R and S isolates (what could still separate them).

  python me_noenz_check/f1_residual.py --run runs/cpu_idea10_e/T1_real_e1_disc
"""
import argparse, collections, csv, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import f1_quantile as F
from analyze_me_genes import amr, enzyme, RULE, BETA
from scipy.stats import fisher_exact
GROUP_OF = {d: g for g, ds in F.GROUPS.items() for d in ds}


def main():
    p = argparse.ArgumentParser(); p.add_argument('--run', required=True); a = p.parse_args()
    rows = F.load(a.run); folds = sorted({r[0] for r in rows}); drugs = sorted({r[3] for r in rows})
    # labels (kind, lo, hi) from predictions.tsv
    lab = {}
    for f in Path(a.run).glob('fold*/seed*/predictions.tsv'):
        for x in csv.DictReader(f.open(), delimiter='\t'):
            if x['split'] == 'validation': lab[(x['sample_id'], x['drug'])] = (int(x['kind']), float(x['log2_lower']), float(x['log2_upper']))
    per = collections.defaultdict(dict)
    for q in F.QS:
        for fo in folds: per[fo][q] = F.counts([r for r in rows if r[0] == fo], lambda f, d: q)
    ch = {}
    for fo in folds:
        ch[fo] = {}
        for d in drugs:
            agg = {}
            for q in F.QS:
                c = collections.Counter()
                for f2 in folds:
                    if f2 != fo: c.update({k: v for k, v in per[f2][q].items() if k[0] == d})
                agg[q] = F.vme_me(c, {d})
            ok = [q for q in F.QS if agg[q][0] <= agg[.5][0] + 1.0]; ch[fo][d] = min(ok, key=lambda q: (agg[q][1], abs(q - .5)))
    gene = lambda s, d: (enzyme(s) if d in BETA else any(RULE[d](r['Class'], r['Subclass'], r['Element symbol']) for r in amr(s))) if (d in BETA or d in RULE) else None
    recs = []
    for fo, seed, s, d, l, cdf, edges in rows:
        q = ch[fo][d]; cl = F.call(cdf, edges, d, q)
        sbp, rbp = F.bp[d]; pR = 1 - cdf[np.searchsorted(edges, rbp - 1e-9) - 1] if (edges >= rbp - 1e-9).any() and np.searchsorted(edges, rbp - 1e-9) > 0 else float((edges >= rbp - 1e-9).all())
        k, lo, hi = lab[(s, d)]
        if l == 'S':  # how far below the S breakpoint the truth is: exact z -> sbp - z; '<= u' -> at least sbp - u
            dist = sbp - (lo if k == 0 else hi) if k in (0, 1) else None
        else:
            dist = (lo if k == 0 else lo) - rbp if k in (0, 2) else None
        recs.append(dict(fold=fo, s=s, d=d, lab=l, cl=cl, pR=pR, gene=gene(s, d), st258=F.st.get(s) == 'ST258', kind=k, dist=dist, group=GROUP_OF.get(d, '?')))
    S = [r for r in recs if r['lab'] == 'S']; R = [r for r in recs if r['lab'] == 'R']
    ME = [r for r in S if r['cl'] == 'R']; VME = [r for r in R if r['cl'] == 'S']
    print(f'after F1: ME {100*len(ME)/len(S):.1f}% ({len(ME)} of {len(S)} S pairs, 3 seeds), VME {100*len(VME)/len(R):.1f}% ({len(VME)} of {len(R)})')
    print('\n# ME pairs by drug group: share of all ME pairs | ME rate in group')
    for g in F.GROUPS:
        n = sum(r['group'] == g for r in ME); m = sum(r['group'] == g for r in S)
        print(f'  {g:16s} {100*n/len(ME):5.1f}% of ME | ME {100*n/max(m,1):5.1f}% of {m} S pairs')
    def split(lst, base, key, name):
        print(f'\n# {name}')
        for v in sorted({key(r) for r in base}, key=str):
            n = sum(key(r) == v for r in lst); m = sum(key(r) == v for r in base)
            print(f'  {str(v):28s} {100*n/max(len(lst),1):5.1f}% of errors | error rate {100*n/max(m,1):5.1f}% of {m}')
    split(ME, S, lambda r: 'gene/enzyme present' if r['gene'] else ('no gene' if r['gene'] is not None else 'no rule'), 'ME by matching resistance gene (beta-lactam: ESBL/carbapenemase)')
    split(ME, S, lambda r: 'ST258' if r['st258'] else 'other ST', 'ME by ST258')
    split(ME, S, lambda r: {0: 'exact', 1: '<= x', 2: '> x'}[r['kind']] + (' at S breakpoint' if r['dist'] is not None and r['dist'] <= 0 else (' 1 step below' if r['dist'] == 1 else ' >=2 steps below')), 'ME by true MIC: label type and distance below the S breakpoint')
    split(ME, S, lambda r: 'P(R) >= 0.9' if r['pR'] >= .9 else ('0.7-0.9' if r['pR'] >= .7 else '< 0.7'), 'ME by model confidence P(R)')
    split(VME, R, lambda r: 'gene/enzyme present' if r['gene'] else ('no gene' if r['gene'] is not None else 'no rule'), 'VME by matching resistance gene')
    split(VME, R, lambda r: r['group'], 'VME by drug group')
    # (a) exact-label ME pairs: is the predicted MIC within 1 dilution of the truth (an essential-agreement-level error)?
    def qval(r0):
        fo, seed, s_, d_, l_, cdf, edges = r0; k_ = min(int((cdf < ch[fo][d_] - 1e-9).sum()), len(edges) - 1); return edges[k_]
    key = {(r0[0], r0[1], r0[2], r0[3]): r0 for r0 in rows}
    ex = [r for r in ME if r['kind'] == 0]
    near = 0
    for fo, seed, s_, d_, l_, cdf, edges in rows:
        pass
    vals = []
    for r0 in rows:
        fo, seed, s_, d_, l_ = r0[:5]
        if l_ == 'S' and lab[(s_, d_)][0] == 0 and F.call(r0[5], r0[6], d_, ch[fo][d_]) == 'R':
            vals.append(qval(r0) - lab[(s_, d_)][1])
    vals = np.array(vals)
    print(f'\n# exact-label ME pairs ({len(vals)}): predicted MIC - true MIC in dilution steps: <=1: {100*np.mean(vals <= 1):.1f}%, 2: {100*np.mean(vals == 2):.1f}%, >=3: {100*np.mean(vals >= 3):.1f}%')
    # (b) beta-lactam R without ESBL/carbapenemase, not ST258: how far above the R breakpoint?
    rb = [r for r in R if r['d'] in BETA and not r['gene'] and not r['st258']]
    c = collections.Counter('> x (above panel)' if r['kind'] == 2 else ('exact at R bp' if r['dist'] == 0 else ('exact 1 step above' if r['dist'] == 1 else 'exact >=2 above')) for r in rb)
    print(f'# beta-lactam R without enzyme, not ST258 ({len(rb)} pairs, 3 seeds): ' + ', '.join(f'{k} {100*v/len(rb):.0f}%' for k, v in c.most_common()))
    # (c) ME pairs WITH a matching gene: which genes, per group
    print('# ME pairs with a matching gene: most common calls per drug group')
    for g in F.GROUPS:
        cc = collections.Counter()
        for r in ME:
            if r['group'] != g or not r['gene']: continue
            for x in amr(r['s']):
                ok = ('CEPHALOSPORIN' in x['Subclass'] or 'CARBAPENEM' in x['Subclass']) and not x['Method'].startswith('POINT') if r['d'] in BETA else RULE[r['d']](x['Class'], x['Subclass'], x['Element symbol'])
                if ok: cc[x['Element symbol']] += 1
        if cc: print(f'  {g:16s}', cc.most_common(5))
    # cheap check: inside beta-lactam no-enzyme non-ST258 isolates, which AMRFinder calls differ between R and S (isolate level, per drug, pooled)
    print('\n# beta-lactam S/R without ESBL/carbapenemase, not ST258: AMRFinder calls with largest R/S difference (one row per isolate x drug, seed 42 only)')
    sub = [r for r in recs if r['d'] in BETA and not r['gene'] and not r['st258']]
    seen = set(); tab = collections.defaultdict(lambda: [0, 0, 0, 0]); nR = nS = 0
    for r in sub:
        if (r['s'], r['d']) in seen: continue
        seen.add((r['s'], r['d'])); isR = r['lab'] == 'R'; nR += isR; nS += not isR
        for e in {x['Element symbol'] for x in amr(r['s'])}:
            tab[e][0 if isR else 1] += 1
    out = []
    for e, (a1, b1, _, _) in tab.items():
        if a1 + b1 < 15: continue
        orr, pv = fisher_exact([[a1, nR - a1], [b1, nS - b1]])
        out.append((pv, e, a1, b1, orr))
    print(f'  {nR} R and {nS} S isolate x drug pairs')
    for pv, e, a1, b1, orr in sorted(out)[:15]:
        print(f'  {e:28s} R {100*a1/nR:5.1f}%  S {100*b1/nS:5.1f}%  OR {orr:6.2f}  p {pv:.1e}')


if __name__ == '__main__':
    main()
