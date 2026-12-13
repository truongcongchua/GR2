"""Idea 13, checks 5 and 6 (2/12/2026). Thresholds: Idea 13 section 9 (written before any run). No training; no test isolates.

Check 5: as check 2 (hide 10% of beta-lactam/aminoglycoside allele symbols; 100 draws instead of 30, seeds 0..99) plus (d): the hidden allele takes the
         R-rate of the non-hidden allele of the SAME family with the fewest amino-acid differences (global alignment, AMRProt.fa sequence of the symbol);
         no such allele -> subclass rate. Scored on pairs whose hidden relevant gene is a BETA-LACTAM gene (registered criterion) and, for reference, all pairs.
Check 6: for every (AMRFinder Subclass token, drug) edge of the rule used so far, R-rate difference between isolates that carry the token and those that do not
         (all 1,306 labelled isolates; S/R only); and, per drug, the strongest out-of-rule element (carriers >= 10) by the same difference.
  python data_check/idea13_check56.py
"""
import collections, io, contextlib, runpy, sys, re, json
from pathlib import Path
import numpy as np
from Bio import Align
HERE = Path(__file__).resolve().parents[1]
with contextlib.redirect_stdout(io.StringIO()):
    g = runpy.run_path(str(HERE / 'data_check/idea13_check12.py'))
calls, rel, sr, alleles, family, LEVELS, samples, sub_of, cls_of = (g[k] for k in 'calls rel sr alleles family LEVELS samples sub_of cls_of'.split())
RULE, BETA, DR = g['RULE'], g['BETA'], g['DR']
# ---------- sequences
seq = {}; cur = None
for line in (HERE.parents[1] / 'mic_gnn/genome_processing/db/amrfinder/latest/AMRProt.fa').open():
    if line[0] == '>': cur = line[1:].split('|')[3]; seq[cur] = ''
    else: seq[cur] += line.strip().rstrip('*')
al = Align.PairwiseAligner(); al.mode = 'global'; al.match_score = 1; al.mismatch_score = 0; al.open_gap_score = -1; al.extend_gap_score = -1
dist_cache = {}
def dist(a, b):
    k = (a, b) if a < b else (b, a)
    if k not in dist_cache:
        sa, sb = seq.get(a), seq.get(b)
        dist_cache[k] = 1e9 if sa is None or sb is None else max(len(sa), len(sb)) - al.score(sa, sb)
    return dist_cache[k]
print('alleles without sequence in AMRProt.fa:', sum(a not in seq for a in alleles), 'of', len(alleles))
fam_of = {a: family(a) for a in alleles}
cnt_cols = ['allele_oracle', 'family', 'nearest', 'subclass']


def run(seed, frac=.10):
    rng = np.random.default_rng(seed)
    hidden = set(rng.choice(alleles, size=max(1, int(frac * len(alleles))), replace=False))
    stat = [s for s in samples if not any(sym in hidden for sym, *_ in calls[s])]
    cnt = {lv: collections.defaultdict(lambda: [0, 0]) for lv in ('allele', 'family', 'subclass')}
    for s in stat:
        for (ss, d), lab in ((k, v) for k, v in sr.items() if k[0] == s):
            for lv in cnt:
                for nd in {LEVELS[lv](sym) for sym, *_ in rel[(s, d)]}: cnt[lv][(d, nd)][0] += lab == 'R'; cnt[lv][(d, nd)][1] += 1
    visible = [a for a in alleles if a not in hidden]
    fam_vis = collections.defaultdict(list)
    for a in visible: fam_vis[fam_of[a]].append(a)
    cnt_all = collections.defaultdict(lambda: [0, 0])
    for (s, d), lab in sr.items():
        for nd in {sym for sym, *_ in rel[(s, d)]}: cnt_all[(d, nd)][0] += lab == 'R'; cnt_all[(d, nd)][1] += 1
    out = {sc: {k: [0, 0] for k in cnt_cols} for sc in ('beta', 'all')}
    for (s, d), lab in sr.items():
        genes = rel[(s, d)]; hid = [x for x in genes if x[0] in hidden]
        if not hid: continue
        scopes = ['all'] + (['beta'] if any(cls_of(c) == 'beta-lactam' for _, c, _ in hid) else [])
        preds = {}
        for key in ('family', 'nearest', 'subclass'):
            pr = False
            for sym, c, sub in genes:
                if sym not in hidden: use, node = 'allele', sym
                elif key == 'family': use, node = 'family', family(sym)
                elif key == 'subclass': use, node = 'subclass', sub
                else:
                    cands = [a for a in fam_vis.get(fam_of[sym], []) if cnt['allele'][(d, a)][1] > 0]
                    if cands: use, node = 'allele', min(cands, key=lambda a: dist(sym, a))
                    else: use, node = 'subclass', sub
                R, n = cnt[use][(d, node)]
                if n == 0: R, n = cnt['subclass'][(d, sub)]
                if n and R / n >= .5: pr = True
            preds[key] = pr
        pr = False
        for sym, c, sub in genes:
            R, n = cnt_all[(d, sym)]; R -= lab == 'R'; n -= 1
            if n > 0 and R / n >= .5: pr = True
        preds['allele_oracle'] = pr
        for sc in scopes:
            for k, p in preds.items(): out[sc][k][0] += p == (lab == 'R'); out[sc][k][1] += 1
    return out


per = [run(sd) for sd in range(100)]
print('\n== Check 5: nearest-allele back-off (100 draws) ==')
for sc in ('beta', 'all'):
    acc = {k: np.array([100 * p[sc][k][0] / p[sc][k][1] if p[sc][k][1] else np.nan for p in per]) for k in cnt_cols}
    n = np.mean([per[i][sc]['family'][1] for i in range(100)])
    print(f'scope {sc}: pairs per draw {n:.0f}')
    for k in cnt_cols: print(f'   {k:14s} mean accuracy {np.nanmean(acc[k]):.2f}%')
    for a_, b_ in [('nearest', 'family'), ('allele_oracle', 'nearest'), ('allele_oracle', 'family')]:
        d = acc[a_] - acc[b_]
        print(f'   {a_} - {b_}: mean {np.nanmean(d):+.2f}  median {np.nanmedian(d):+.2f}  p10 {np.nanpercentile(d, 10):+.2f}  p90 {np.nanpercentile(d, 90):+.2f}  draws better {int(np.nansum(d > 0))}/100 worse {int(np.nansum(d < 0))}/100')

# ---------- check 6
print('\n== Check 6: knowledge edges vs data ==')
def rule_of(d):
    if d in RULE: return RULE[d]
    if d in BETA or d == 'ampicillin' or d in DR: return DR.get(d, lambda c, sub, gsym: c == 'BETA-LACTAM')
    if d == 'nitrofurantoin': return lambda c, sub, gs: 'NITROFURAN' in c
    return lambda c, sub, gs: False
import sir
labels, bp = sir.load()
allcalls = {}
from analyze_me_genes import amr
for s in samples: allcalls[s] = [(r['Element symbol'], r['Class'], r['Subclass'], r['Type']) for r in amr(s) if r['Type'] == 'AMR']
drugs = sorted({d for (_, d) in labels if d in {x for (_, x) in sr} or True})
rows = []; weak_drugs = []
for d in sorted({x for (_, x) in sr} | {'ampicillin', 'nitrofurantoin', 'cefoxitin', 'imipenem', 'meropenem'}):
    pairs = [(s, labels[(s, d)] == 'R') for s in samples if labels.get((s, d)) in ('S', 'R')]
    if len(pairs) < 100: continue
    y = np.array([r for _, r in pairs]); rule = rule_of(d)
    toks = collections.defaultdict(set)
    for s, _ in pairs:
        for sym, c, sub, tp in allcalls[s]:
            if rule(c, sub, sym): toks[sub if sub not in ('', 'NA') else c].add(s)
    edges = []
    for tk, ss in toks.items():
        if len(ss) < 10: continue
        m = np.array([s in ss for s, _ in pairs])
        if (~m).sum() < 10: continue
        edges.append((tk, int(m.sum()), 100 * (y[m].mean() - y[~m].mean())))
    sym_car = collections.defaultdict(set)
    for s, _ in pairs:
        for sym, c, sub, tp in allcalls[s]:
            if not rule(c, sub, sym): sym_car[sym].add(s)
    best = None
    for sym, ss in sym_car.items():
        if len(ss) < 10: continue
        m = np.array([s in ss for s, _ in pairs])
        if (~m).sum() < 10: continue
        df = 100 * (y[m].mean() - y[~m].mean())
        if best is None or df > best[2]: best = (sym, int(m.sum()), df)
    rows.append((d, len(pairs), 100 * y.mean(), edges, best))
n_edges = sum(len(r[3]) for r in rows); strong = sum(e[2] >= 30 for r in rows for e in r[3]); weak_e = sum(e[2] < 15 for r in rows for e in r[3])
for d, n, rr, edges, best in rows:
    es = '; '.join(f'{t}(n={k}) {df:+.0f}' for t, k, df in sorted(edges, key=lambda e: -e[2])[:4]) or '-'
    print(f'{d:30s} n={n:4d} R={rr:4.0f}%  edges: {es}  | strongest out-of-rule: {best[0]+f"(n={best[1]}) {best[2]:+.0f}" if best else "-"}')
print(f'edges: {n_edges}; diff >=30: {strong} ({100*strong/max(n_edges,1):.0f}%); diff <15: {weak_e}')
weak_drugs = [r[0] for r in rows if r[3] and max(e[2] for e in r[3]) < 15 and r[4] and r[4][2] >= 30]
print('drugs whose best in-rule edge < 15 points but an out-of-rule element >= 30 points:', weak_drugs)
