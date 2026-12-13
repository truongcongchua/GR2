"""Idea 13, checks 1 and 2 (2/12/2026). Thresholds are in 'Idea 13 - Kien truc do thi tong quat.md' (written before any run).
No training; train + validation isolates only (the 1,306 isolates of folds.tsv), no test.

Check 1: per Mash fold, share of validation isolates carrying at least one acquired AMRFinder allele (Element symbol, Type AMR,
         Subtype AMR, Method not POINT*) that no train isolate of the fold carries; by class and by family.
Check 2: hide a random 10% of the acquired beta-lactam / aminoglycoside allele symbols; for isolates carrying a hidden allele, predict S/R of the
         drugs it is relevant to with (a) AMRFinder parent node, (b) family node, (c) Subclass; ceiling = allele known (leave-isolate-out rate).
         Prediction of an (isolate, drug) pair = R if any drug-relevant gene of the isolate has R-rate >= 0.5 at the chosen level
         (genes whose allele is not hidden always use allele level). Rates are from isolates that carry no hidden allele.

  python data_check/idea13_check12.py
"""
import collections, csv, re, sys, json
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE / 'me_noenz_check'))
from analyze_me_genes import amr, RULE, BETA
import sir
ROOT = HERE.parents[1]
FOLDS = HERE.parent / 'data/splits/mash_cv5_seed42/folds.tsv'
FAM = ROOT / 'mic_gnn/genome_processing/db/amrfinder/latest/fam.tsv'
OUT = HERE / 'runs/idea13_checks'; OUT.mkdir(parents=True, exist_ok=True)
labels, bp = sir.load()
fold_of = {r['sample_id']: int(r['fold']) for r in csv.DictReader(FOLDS.open(), delimiter='\t')}
samples = sorted(fold_of)

node = {}                                  # gene_symbol -> (node_id, parent)
for r in csv.DictReader((l for l in FAM.open() if not l.startswith('#') or l.startswith('#node_id')), delimiter='\t'):
    pass
with FAM.open() as f:
    hdr = f.readline().lstrip('#').rstrip('\n').split('\t')
    for line in f:
        c = line.rstrip('\n').split('\t'); r = dict(zip(hdr, c))
        if r['gene_symbol'] not in ('-', ''): node.setdefault(r['gene_symbol'], (r['node_id'], r['parent_node_id']))


def family(sym):
    """family node of an allele symbol: strip trailing allele pieces until a fam.tsv gene symbol is found; fallback = symbol itself."""
    s = sym
    while True:
        if s in node: return node[s][0]
        t = re.sub(r'(-[A-Za-z0-9]+|[0-9]+[a-z]?)$', '', s)
        if t == s or not t: return sym
        s = t


def parent(sym):
    fam = family(sym); p = node.get(fam, (fam, ''))[1]
    return p if p else fam


calls = {}                                 # sample -> list of (symbol, class, subclass, method)
for s in samples:
    calls[s] = [(r['Element symbol'], r['Class'], r['Subclass'], r['Method']) for r in amr(s)
                if r['Type'] == 'AMR' and r['Subtype'] == 'AMR' and not r['Method'].startswith('POINT')]
cls_of = lambda c: 'beta-lactam' if c == 'BETA-LACTAM' else ('aminoglycoside' if c == 'AMINOGLYCOSIDE' else 'other')

# ---------- check 1
print('== Check 1: unseen acquired alleles per fold ==')
res1 = {}
for g in range(5):
    tr = [s for s in samples if fold_of[s] != g]; va = [s for s in samples if fold_of[s] == g]
    seen = {a for s in tr for a, *_ in calls[s]}
    def share(pred):
        k = sum(any(pred(c) and c[0] not in seen for c in calls[s]) for s in va); return k, len(va)
    row = {'n_val': len(va)}
    row['any'] = share(lambda c: True)
    row['beta-lactam'] = share(lambda c: cls_of(c[1]) == 'beta-lactam')
    row['aminoglycoside'] = share(lambda c: cls_of(c[1]) == 'aminoglycoside')
    row['blast_or_partial_any'] = share(lambda c: c[3].startswith(('BLAST', 'PARTIAL')))
    fam_unseen = collections.Counter()
    for s in va:
        for fm in {family(c[0]) for c in calls[s] if c[0] not in seen and cls_of(c[1]) != 'other'}: fam_unseen[fm] += 1
    row['fam'] = {k: round(100 * v / len(va), 1) for k, v in fam_unseen.most_common(8)}
    res1[g] = row
    print(f"fold {g} n={len(va)}: any {row['any'][0]} ({100*row['any'][0]/len(va):.1f}%)  beta-lactam {row['beta-lactam'][0]} ({100*row['beta-lactam'][0]/len(va):.1f}%)  "
          f"aminoglycoside {row['aminoglycoside'][0]} ({100*row['aminoglycoside'][0]/len(va):.1f}%)  blast/partial {row['blast_or_partial_any'][0]} ({100*row['blast_or_partial_any'][0]/len(va):.1f}%)")
    print('   family % (top):', row['fam'])
tot_any = sum(res1[g]['any'][0] for g in res1); tot = sum(res1[g]['n_val'] for g in res1)
print(f'pooled any: {tot_any}/{tot} = {100*tot_any/tot:.1f}%; folds >=3%: {sum(res1[g]["any"][0]/res1[g]["n_val"]>=.03 for g in res1)}/5; folds >=5%: {sum(res1[g]["any"][0]/res1[g]["n_val"]>=.05 for g in res1)}/5')
max_fam = max((v for g in res1 for v in res1[g]['fam'].values()), default=0)
print('max single beta-lactam/aminoglycoside family share in any fold: %.1f%%' % max_fam)

# ---------- check 2
print('\n== Check 2: hide 10% of beta-lactam/aminoglycoside alleles ==')
DR = {d: RULE[d] for d in RULE}
for d in BETA + ['ampicillin']: DR.setdefault(d, lambda c, sub, g: c == 'BETA-LACTAM')
DR = {d: r for d, r in DR.items() if d in {x for (_, x) in labels}}
sr = {(s, d): labels[(s, d)] for (s, d) in labels if s in fold_of and labels[(s, d)] in ('S', 'R') and d in DR}
rel = collections.defaultdict(list)        # (s,d) -> genes relevant to the drug
for s in samples:
    for sym, c, sub, m in calls[s]:
        if cls_of(c) == 'other': continue
        for d, rule in DR.items():
            if rule(c, sub, sym) and (s, d) in sr: rel[(s, d)].append((sym, c, sub))
alleles = sorted({sym for s in samples for sym, c, sub, m in calls[s] if cls_of(c) != 'other'})
sub_of = {}
for s in samples:
    for sym, c, sub, m in calls[s]: sub_of[sym] = sub
LEVELS = {'allele': lambda a: a, 'parent': parent, 'family': family, 'subclass': lambda a: sub_of[a]}


def run(seed, frac=.10):
    rng = np.random.default_rng(seed)
    hidden = set(rng.choice(alleles, size=max(1, int(frac * len(alleles))), replace=False))
    stat = [s for s in samples if not any(sym in hidden for sym, *_ in calls[s])]
    out = {k: [0, 0] for k in ['allele_oracle', 'parent', 'family', 'subclass']}
    # R rate per (drug, level, node) from stat isolates
    cnt = {lv: collections.defaultdict(lambda: [0, 0]) for lv in LEVELS}
    for s in stat:
        for (ss, d), lab in ((k, v) for k, v in sr.items() if k[0] == s):
            for lv, fn in LEVELS.items():
                for nd in {fn(sym) for sym, *_ in rel[(s, d)]}:
                    cnt[lv][(d, nd)][0] += lab == 'R'; cnt[lv][(d, nd)][1] += 1
    # ceiling uses all isolates but the isolate itself
    cnt_all = collections.defaultdict(lambda: [0, 0])
    for (s, d), lab in sr.items():
        for nd in {sym for sym, *_ in rel[(s, d)]}: cnt_all[(d, nd)][0] += lab == 'R'; cnt_all[(d, nd)][1] += 1
    for (s, d), lab in sr.items():
        genes = rel[(s, d)]
        if not any(sym in hidden for sym, *_ in genes): continue
        for key, lv in [('parent', 'parent'), ('family', 'family'), ('subclass', 'subclass')]:
            pr = False
            for sym, c, sub in genes:
                use = lv if sym in hidden else 'allele'
                R, n = cnt[use][(d, LEVELS[use](sym))]
                if n == 0:                                           # fall back to subclass, then drug-level prior
                    R, n = cnt['subclass'][(d, sub)]
                if n and R / n >= .5: pr = True
            out[key][0] += pr == (lab == 'R'); out[key][1] += 1
        pr = False
        for sym, c, sub in genes:
            R, n = cnt_all[(d, sym)]
            R -= lab == 'R' and 1 or 0; n -= 1
            if n > 0 and R / n >= .5: pr = True
        out['allele_oracle'][0] += pr == (lab == 'R'); out['allele_oracle'][1] += 1
    return out


agg = {k: [0, 0] for k in ['allele_oracle', 'parent', 'family', 'subclass']}; per = []
for sd in range(30):
    o = run(sd); per.append({k: o[k][0] / max(o[k][1], 1) for k in o})
    for k in agg: agg[k][0] += o[k][0]; agg[k][1] += o[k][1]
print('pairs evaluated (sum over 30 draws): %d' % agg['parent'][1])
for k, (c, n) in agg.items(): print(f'  {k:14s} accuracy {100*c/n:.2f}%')
arr = {k: np.array([p[k] for p in per]) for k in agg}
for a_, b_ in [('allele_oracle', 'parent'), ('allele_oracle', 'family'), ('parent', 'subclass'), ('family', 'subclass')]:
    d = 100 * (arr[a_] - arr[b_]); print(f'  {a_} - {b_}: mean {d.mean():+.2f} points, sd across draws {d.std():.2f}')
print('parent == family nodes in fam.tsv:', sum(parent(a) != family(a) for a in alleles), 'of', len(alleles), 'alleles have a distinct parent')
json.dump({'check1': {str(g): {k: v for k, v in res1[g].items()} for g in res1},
           'check2': {k: 100 * agg[k][0] / agg[k][1] for k in agg}, 'check2_pairs': agg['parent'][1]}, (OUT / 'check12.json').open('w'), indent=1)
