"""How many acquired AMR genes does the seed rule (family freq <= 90% of train) drop, and how much does it change the T1/T2/T3 sets?
Variants: A = current rule; B = no threshold; C = A + family 0 always a seed; D = per-symbol (allele) frequency <= 90% instead of per-family.
No labels, no training. Output: data_check/out/seed_rule_family0.md"""
import sys, csv, json, argparse, collections
from pathlib import Path
import numpy as np, torch
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import rank_nodes_prior as R
ROOT = R.ROOT
a = argparse.Namespace(operon_gap=200, operon_hops=6, near1=5000, near2=15000)
inp = ROOT/'mic_gnn/shared_encoder/exploratory_seed42'
G = torch.load(inp/'protein_graphs.pt', weights_only=True, map_location='cpu')['graphs']
names = torch.load(inp/'corpus.pt', weights_only=True, map_location='cpu')['family_names']
sids = sorted(G); train = [s for s in sids if G[s]['split'] == 'train']
fam = {s: G[s]['family'].numpy().astype(np.int64) for s in sids}
F = len(names); freq = np.zeros(F+1)
for s in train: freq[np.unique(fam[s][fam[s] >= 0])] += 1
freq /= len(train)
links = {}
with (R.INV/'amrfinder_exact_links.tsv').open() as f:
    for r in csv.DictReader(f, delimiter='\t'):
        if r['type'] == 'AMR': links.setdefault(r['sample_id'], []).append((r['protein_id'], r['subtype'], r['element_symbol']))
sfreq = collections.Counter()
for s in train:
    for sym in {el for pid, sub, el in links.get(s, []) if not sub.startswith('POINT')}: sfreq[sym] += 1
sfreq = {k: v/len(train) for k, v in sfreq.items()}
pids = {s: torch.load(inp/'samples'/f'{s}.pt', weights_only=False, map_location='cpu')['protein_ids'] for s in sids}
cur = np.array([bool(R.fam_tokens(n) & R.CURATED) for n in names[:F]])

def work(s):
    order = pids[s]; coords = R.load_coords(s); f_ = fam[s]; pos = {p: i for i, p in enumerate(order)}
    L = [(p, sub, el) for p, sub, el in links.get(s, []) if p in coords and not sub.startswith('POINT')]
    amrset = {p for p, _, _ in L}; n = len(order)
    def mk(rule):
        ok = np.zeros(n, bool)
        for p, sub, el in L:
            i = pos[p]; ok[i] = rule(f_[i], el)
        return ok
    rules = {'A': lambda f, el: f >= 0 and freq[f] <= .9, 'B': lambda f, el: True,
             'C': lambda f, el: f == 0 or (f > 0 and freq[f] <= .9), 'D': lambda f, el: sfreq.get(el, 0) <= .9}
    res = {}
    for k, rl in rules.items():
        t = R.tiers(coords, order, amrset, mk(rl), cur[np.clip(f_, 0, None)] & (f_ >= 0), a)
        res[k] = {tk: set(np.unique(f_[(m) & (f_ >= 0)]).tolist()) for tk, m in t.items() if tk in ('T1', 'T2', 'T3')}
    rows = [(el, int(f_[pos[p]]), freq[f_[pos[p]]] if f_[pos[p]] >= 0 else -1, int(rules['A'](f_[pos[p]], el))) for p, sub, el in L]
    return s, rows, res

import multiprocessing as mp
with mp.get_context('fork').Pool(8) as pool: out = pool.map(work, sids, chunksize=4)

# --- gene-call level
call = collections.Counter(); dropped = collections.Counter(); famdrop = collections.Counter(); iso_drop = collections.defaultdict(set); iso_acq_any = set(); iso_all_dropped = set()
for s, rows, _ in out:
    nd = 0
    for el, f, fr, ok in rows:
        call[el] += 1
        if not ok: dropped[el] += 1; famdrop[(el, f)] += 1; iso_drop[el].add(s); nd += 1
    if rows: iso_acq_any.add(s)
    if rows and nd == len(rows): iso_all_dropped.add(s)
tot = sum(call.values()); td = sum(dropped.values())
L = []
L += [f'# Seed rule vs family 0 (acquired genes dropped as seeds)', '', f'{len(sids)} isolates (train {len(train)}). Seed rule A: AMRFinder non-point protein is a seed only if its family is in <= 90% of train isolates; family 0 is in 100% so it never seeds.', '']
L += [f'- Non-point AMR gene calls: {tot}; dropped as seeds: {td} ({td/tot:.1%}).',
      f'- Isolates with >=1 non-point call: {len(iso_acq_any)}; with >=1 dropped call: {len(set().union(*iso_drop.values()))}; with ALL calls dropped (no seed at all): {len(iso_all_dropped)}.', '']
L += ['## Dropped calls by symbol (top 30)', '', '| symbol | calls | dropped | family of dropped | isolates affected | in family 0 |', '|---|---:|---:|---|---:|---:|']
for el, d in dropped.most_common(30):
    fs = ', '.join(f'{names[f] if f>0 else "0"} ({c})' for (e, f), c in famdrop.items() if e == el and False) 
    fs = ', '.join(f'{"family 0" if f==0 else names[f]} ({c})' for (e, f), c in famdrop.items() if e == el)
    L.append(f'| {el} | {call[el]} | {d} | {fs} | {len(iso_drop[el])} | {famdrop.get((el,0),0)} |')
# acquired vs intrinsic: dropped calls in family 0
f0 = sum(c for (e, f), c in famdrop.items() if f == 0); L += ['', f'- Dropped calls that are family 0: {f0} ({f0/td:.1%} of dropped); the rest are high-frequency families (blaSHV, fosA, oqxAB, emrD...).']
f0iso = {s for s, rows, _ in out if any(f == 0 for _, f, _, _ in rows)}
L += [f'- Isolates with >=1 AMR call in family 0: {len(f0iso)} ({len(f0iso)/len(sids):.1%}).', '']
# --- impact on sets
L += ['## Effect on node sets (median size / isolates whose set changes / median nodes added vs A)', '', '| variant | tier | median size | isolates changed | median added (changed only) | mean added |', '|---|---|---:|---:|---:|---:|']
for k in 'ABCD':
    for tk in ('T1', 'T2', 'T3'):
        sz = [len(r[k][tk]) for _, _, r in out]; add = [len(r[k][tk] - r['A'][tk]) for _, _, r in out]; ch = [x for x in add if x > 0]
        L.append(f'| {k} | {tk} | {int(np.median(sz))} | {len(ch)} | {int(np.median(ch)) if ch else 0} | {np.mean(add):.1f} |')
# in family-0 isolates vs others
for k in 'CD':
    for tk in ('T1', 'T2'):
        a0 = [len(r[k][tk] - r['A'][tk]) for s, _, r in out if s in f0iso]; a1 = [len(r[k][tk] - r['A'][tk]) for s, _, r in out if s not in f0iso]
        L.append(f'| {k} | {tk} (fam-0 isolates vs other) | median added {int(np.median(a0))} vs {int(np.median(a1))} | | | |')
# do the added nodes carry anything new: Jaccard C vs A in family-0 isolates, and genes among added
Path('data_check/out/seed_rule_family0.md').write_text('\n'.join(L) + '\n'); print('\n'.join(L))
