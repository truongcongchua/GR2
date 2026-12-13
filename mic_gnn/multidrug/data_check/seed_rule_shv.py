"""blaSHV alleles: intrinsic vs acquired (AMRFinder Subclass CEPHALOSPORIN/CARBAPENEM) and effect of seeding the acquired ones."""
import csv, glob, collections, sys
from pathlib import Path
import numpy as np
sys.argv = ['x']
exec(open('data_check/seed_rule_family0.py').read().split("import multiprocessing")[0])   # reuse setup
D = Path('/media/data3/users/huydd/amrfinder_result_rawdata/result-txt'); sub = {}; cnt = collections.Counter()
for s in sids:
    for r in csv.DictReader(open(D/f'{s}_amr.txt'), delimiter='\t'):
        if r['Element symbol'].startswith('blaSHV') and not r['Method'].startswith('POINT'):
            sub[r['Element symbol']] = r['Subclass']; cnt[r['Element symbol']] += 1
esbl = {k for k, v in sub.items() if 'CEPHALOSPORIN' in v or 'CARBAPENEM' in v}
def work2(s):
    order = pids[s]; coords = R.load_coords(s); f_ = fam[s]; pos = {p: i for i, p in enumerate(order)}
    Lc = [(p, el) for p, sb, el in links.get(s, []) if p in coords and not sb.startswith('POINT')]; amrset = {p for p, _ in Lc}; n = len(order)
    base = lambda f, el: f == 0 or (f > 0 and freq[f] <= .9)                       # rule C
    res = {}
    for k, rl in {'C': base, 'E': lambda f, el: base(f, el) or el in esbl}.items():
        ok = np.zeros(n, bool)
        for p, el in Lc: ok[pos[p]] = rl(f_[pos[p]], el)
        t = R.tiers(coords, order, amrset, ok, cur[np.clip(f_, 0, None)] & (f_ >= 0), a)
        res[k] = {tk: set(np.unique(f_[m & (f_ >= 0)]).tolist()) for tk, m in t.items() if tk in ('T1', 'T2', 'T3')}
    return s, any(el in esbl for _, el in Lc), res
import multiprocessing as mp
with mp.get_context('fork').Pool(8) as pool: out = pool.map(work2, sids, chunksize=4)
L = ['# blaSHV alleles: intrinsic vs acquired', '', '| allele | isolates | AMRFinder subclass | class |', '|---|---:|---|---|']
for k, c in cnt.most_common(): L.append(f'| {k} | {c} | {sub[k]} | {"acquired (ESBL)" if k in esbl else "intrinsic/other"} |')
ci = {s for s, h, _ in out if h}
L += ['', f'Isolates with an ESBL-subclass SHV allele: {len(ci)} ({len(ci)/len(sids):.1%}); acquired SHV calls: {sum(cnt[k] for k in esbl)}; intrinsic SHV calls: {sum(cnt[k] for k in cnt if k not in esbl)}.', '',
      '## Rule E = C + ESBL SHV alleles as seeds (vs C)', '', '| tier | isolates changed | of them ESBL-SHV carriers | median size C | median size E | median added (changed) |', '|---|---:|---:|---:|---:|---:|']
for tk in ('T1', 'T2', 'T3'):
    add = [(s, len(r['E'][tk] - r['C'][tk])) for s, _, r in out]; ch = [(s, x) for s, x in add if x > 0]
    L.append(f'| {tk} | {len(ch)} | {sum(s in ci for s, _ in ch)} | {int(np.median([len(r["C"][tk]) for *_, r in out]))} | {int(np.median([len(r["E"][tk]) for *_, r in out]))} | {int(np.median([x for _, x in ch])) if ch else 0} |')
Path('data_check/out/seed_rule_shv.md').write_text('\n'.join(L)+'\n'); print('\n'.join(L))
