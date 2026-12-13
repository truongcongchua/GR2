"""Idea 9 / measure F: rank each isolate's nodes by a biological prior (known AMR list, same operon, nearby locus). No label, no training.

Prior = what the isolate's own genome says about known resistance genes:
  T0   protein called by AMRFinder with type AMR (acquired genes, intrinsic AMR genes, point-mutation nodes pm:*)         [list: AMRFinder/NCBI]
  T0c  T0 + families whose gene symbol is in a small curated list of resistance regulators/porins/efflux (marR, acrR, ramR, ompK35...)
  T1   T0c + genes in the same operon as an AMR seed: same contig, same strand, chain of consecutive genes with gap <= --operon-gap bp, <= --operon-hops hops
  T2   T1 + any gene within --near1 bp of a seed (either strand)
  T3   T1 + any gene within --near2 bp of a seed
Seeds that expand the neighbourhood are only AMR proteins whose family is in <= --expand-max-freq of TRAIN isolates (population frequency, no labels):
intrinsic chromosomal genes (blaSHV, fosA, oqxAB...) would otherwise drag the same core-genome neighbours into every isolate.
Output: selected_{T0,T0c,T1,T2,T3}.pt ({sample_id: LongTensor of node ids}, same id space as rank_mi: families 0..F-1 then pm: nodes), report.md, per_isolate.tsv.
CARD is not used: no local copy and no RGI; AMRFinder is the list. The curated list is hand-written (see CURATED) and is a labelled assumption.
"""
import argparse, csv, gzip, json, sys
from pathlib import Path
import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[2]
csv.field_size_limit(sys.maxsize)
INV = ROOT/'mic_gnn/protein_inventory/inventory_v1'
CURATED = {'acrA', 'acrB', 'acrR', 'tolC', 'ramA', 'ramR', 'marA', 'marB', 'marR', 'soxS', 'soxR', 'rob', 'oqxA', 'oqxB', 'oqxR',
           'ompK35', 'ompK36', 'ompK37', 'ompC', 'ompF', 'ompR', 'envZ', 'phoP', 'phoQ', 'pmrA', 'pmrB', 'mgrB', 'crrA', 'crrB', 'emrA', 'emrB',
           'mdtK', 'kpnE', 'kpnF', 'baeR', 'baeS', 'ftsI', 'gyrA', 'gyrB', 'parC', 'parE', 'nfsA', 'nfsB', 'ribE'}


def fam_tokens(n): return {t for t in n.replace('~~~', '~').split('~') if t}


def load_coords(sid):
    out = {}
    with gzip.open(INV/'samples'/(sid+'.tsv.gz'), 'rt', newline='') as f:
        for r in csv.DictReader(f, delimiter='\t'): out[r['protein_id']] = (r['contig'], int(r['start_1based']), int(r['end_1based']), r['strand'])
    return out


def tiers(coords, order, amr, seed_ok, curated, a):
    """Return tier index per protein (0..), 9 = not selected. Tiers: 0=T0, 1=T0c only, then ladder by neighbourhood."""
    n = len(order); pos = {p: i for i, p in enumerate(order)}
    t0 = np.zeros(n, bool); tc = np.zeros(n, bool); seed = np.zeros(n, bool)
    for p in amr: t0[pos[p]] = True
    for p in amr:
        if seed_ok[pos[p]]: seed[pos[p]] = True
    tc |= curated
    by_contig = {}
    for p, (c, s, e, st) in coords.items(): by_contig.setdefault(c, []).append((s, e, st, pos[p]))
    operon = np.zeros(n, bool); d1 = np.zeros(n, bool); d2 = np.zeros(n, bool)
    for genes in by_contig.values():
        genes.sort(); m = len(genes)
        for i, (s, e, st, nd) in enumerate(genes):
            if not seed[nd]: continue
            for step in (1, -1):                                       # operon chain in both directions
                j, hops, last = i+step, 0, i
                while 0 <= j < m and hops < a.operon_hops:
                    s2, e2, st2, nd2 = genes[j]; sl, el = genes[last][0], genes[last][1]
                    gap = (s2-el-1) if step == 1 else (sl-e2-1)
                    if st2 != st or gap > a.operon_gap: break
                    operon[nd2] = True; last = j; j += step; hops += 1
            for j in range(m):                                         # locus window (contigs are short; O(m) is fine)
                s2, e2, st2, nd2 = genes[j]; dist = max(s2-e-1, s-e2-1, 0)
                if dist <= a.near1: d1[nd2] = True
                if dist <= a.near2: d2[nd2] = True
    T0 = t0; T0c = t0 | tc; T1 = T0c | operon; T2 = T1 | d1; T3 = T1 | d2
    return {'T0': T0, 'T0c': T0c, 'T1': T1, 'T2': T2, 'T3': T3}


CTX = {}
AMR_TXT = Path('/media/data3/users/huydd/amrfinder_result_rawdata/result-txt')
def point_calls(sid):                                   # raw AMRFinder output: the exact-link table misses most POINT calls
    with open(AMR_TXT/f'{sid}_amr.txt') as fh:
        return {r['Element symbol'] for r in csv.DictReader(fh, delimiter='\t') if r['Subtype'].startswith('POINT')}

def work(s):
    pids, fam, links, pidx, freq, cur_fam, a = (CTX[k] for k in ('pids', 'fam', 'links', 'pidx', 'freq', 'cur_fam', 'a'))
    order = pids[s]; coords = load_coords(s); f_ = fam[s]
    L = links.get(s, []); amr = {pid for pid, sub, el in L if pid in coords}
    pos = {pid: i for i, pid in enumerate(order)}
    point_nodes = {pidx[el] for el in point_calls(s) if el in pidx}          # pm: node ids (>= F)
    seed_ok = np.array([f_[i] >= 0 and (freq[f_[i]] <= a.expand_max_freq or (a.family0_seed and f_[i] == 0)) for i in range(len(order))])   # family 0 = unassigned genes (CTX-M-15, TEM-1, sul1...), not core genes
    amr_nonpoint = {pid for pid, sub, el in L if pid in coords and not sub.startswith('POINT')}
    res = tiers(coords, order, amr_nonpoint, seed_ok, cur_fam[np.clip(f_, 0, None)] & (f_ >= 0), a)
    t0_pt = np.zeros(len(order), bool)
    for pid in amr: t0_pt[pos[pid]] = True
    out = {}
    for k, m in res.items():
        ids = np.unique(f_[(m | t0_pt) & (f_ >= 0)])
        out[k] = torch.from_numpy(np.unique(np.concatenate([ids, np.array(sorted(point_nodes), dtype=np.int64)])))
    nseed = int((seed_ok & np.isin(np.arange(len(order)), [pos[x] for x in amr_nonpoint])).sum())
    return s, out, (len(order), len(amr), len(amr_nonpoint), nseed), point_nodes



def main():
    p = argparse.ArgumentParser()
    p.add_argument('--inputs', type=Path, default=ROOT/'mic_gnn/shared_encoder/exploratory_seed42')
    p.add_argument('--rank-mi', type=Path, default=ROOT/'mic_gnn/multidrug/runs/rank_mi', help='node id space (pm: nodes) and MI scores used only for the overlap check')
    p.add_argument('--output', type=Path, default=ROOT/'mic_gnn/multidrug/runs/rank_prior')
    p.add_argument('--operon-gap', type=int, default=200); p.add_argument('--operon-hops', type=int, default=6)
    p.add_argument('--near1', type=int, default=5000); p.add_argument('--near2', type=int, default=15000)
    p.add_argument('--expand-max-freq', type=float, default=0.9); p.add_argument('--family0-seed', action='store_true', help='AMR proteins in family 0 (100%% frequency, but unassigned acquired genes) may expand as seeds'); p.add_argument('--workers', type=int, default=8)
    a = p.parse_args(); a.output.mkdir(parents=True, exist_ok=True)

    G = torch.load(a.inputs/'protein_graphs.pt', weights_only=True, map_location='cpu')['graphs']
    names = torch.load(a.inputs/'corpus.pt', weights_only=True, map_location='cpu')['family_names']
    nn = json.loads((a.rank_mi/'node_names.json').read_text()); F = nn['n_families']; pidx = {n[3:]: i for i, n in enumerate(nn['names']) if n.startswith('pm:')}  # value = node id
    sids = sorted(G); train = [s for s in sids if G[s]['split'] == 'train']; val = [s for s in sids if G[s]['split'] == 'validation']
    fam = {s: G[s]['family'].numpy().astype(np.int64) for s in sids}
    freq = np.zeros(F)
    for s in train: freq[np.unique(fam[s][fam[s] >= 0])] += 1
    freq /= len(train)
    cur_fam = np.array([bool(fam_tokens(n) & CURATED) for n in names[:F]])

    links = {}
    with (INV/'amrfinder_exact_links.tsv').open() as f:
        for r in csv.DictReader(f, delimiter='\t'):
            if r['type'] == 'AMR': links.setdefault(r['sample_id'], []).append((r['protein_id'], r['subtype'], r['element_symbol']))
    pids = {s: torch.load(a.inputs/'samples'/f'{s}.pt', weights_only=False, map_location='cpu')['protein_ids'] for s in sids}

    global CTX
    CTX = dict(pids=pids, fam=fam, links=links, pidx=pidx, freq=freq, cur_fam=cur_fam, a=a)
    import multiprocessing as mp
    sel = {k: {} for k in ('T0', 'T0c', 'T1', 'T2', 'T3')}; rows = []; ptn = {}
    with mp.get_context('fork').Pool(a.workers) as pool:
        for i, (s, out, st, pn) in enumerate(pool.imap(work, sids, chunksize=4)):
            for k in sel: sel[k][s] = out[k]
            ptn[s] = pn; rows.append((s, G[s]['split'], *st, *[len(out[k]) for k in sel]))
            if i % 100 == 0: print(f'{i}/{len(sids)}', flush=True)
    for k, v in sel.items(): torch.save(v, a.output/f'selected_{k}.pt')
    with (a.output/'per_isolate.tsv').open('w') as f:
        f.write('sample_id\tsplit\tn_proteins\tn_amr_proteins\tn_amr_nonpoint\tn_expanding_seeds\t' + '\t'.join(f'n_{k}' for k in sel) + '\n')
        for r in rows: f.write('\t'.join(map(str, r)) + '\n')

    # ---- report
    rng = np.random.default_rng(0)
    tp = [tuple(rng.choice(train, 2, replace=False)) for _ in range(500)]; vp = [(rng.choice(val), rng.choice(train)) for _ in range(500)]
    def jac(S, pairs): return float(np.mean([len(S[x] & S[y])/max(1, len(S[x] | S[y])) for x, y in pairs]))
    rep = ['# Xếp hạng node theo prior sinh học (độ đo F) — không nhãn, không huấn luyện\n',
           f'Nguồn danh sách AMR: AMRFinder (bảng nối `amrfinder_exact_links.tsv`, type AMR). CARD **không** dùng (không có bản local, không có RGI). Danh sách curated tay: {len(CURATED)} gene điều hòa/porin/efflux/đích thuốc; khớp {int(cur_fam.sum())} family.',
           f'Operon: cùng contig, cùng strand, chuỗi gen liên tiếp khoảng cách ≤ {a.operon_gap} bp, tối đa {a.operon_hops} bước mỗi phía. Vùng gần: ≤ {a.near1} bp (T2), ≤ {a.near2} bp (T3). '
           f'Seed mở rộng: protein AMR (không phải đột biến điểm) có family xuất hiện ≤ {a.expand_max_freq:.0%} isolate train. Train {len(train)}, validation {len(val)}.\n',
           '## Kích thước tập node mỗi isolate\n', '| tập | trung vị | p10–p90 | isolate rỗng | Jaccard 2 isolate train | Jaccard val-train |', '|---|---|---|---|---|---|']
    for k, v in sel.items():
        size = np.array([len(x) for x in v.values()]); S = {s: set(x.tolist()) for s, x in v.items()}
        rep.append(f'| {k} | {int(np.median(size))} | {int(np.percentile(size, 10))}–{int(np.percentile(size, 90))} | {int((size == 0).sum())} | {jac(S, tp):.3f} | {jac(S, vp):.3f} |')
    r_ = np.array([x[3:6] for x in rows]); rep += ['', f'Protein AMR/isolate (trung vị): tất cả {int(np.median(r_[:, 0]))}; không tính đột biến điểm {int(np.median(r_[:, 1]))}; seed mở rộng được {int(np.median(r_[:, 2]))}.',
                                                   f'Isolate không có seed mở rộng (chỉ gen nội tại): {int((r_[:, 2] == 0).sum())}/{len(rows)}.\n']

    # overlap with MI ranking: do the label-based top nodes fall inside the prior sets?
    mi = np.load(a.rank_mi/'mi.npz', allow_pickle=True); nmi, drugs, keep = mi['nmi'], list(mi['drugs']), mi['keep']
    present = {s: set(np.unique(fam[s][fam[s] >= 0]).tolist()) for s in sids}
    for s in sids:
        present[s] |= ptn[s]
    inS = {k: {s: set(v[s].tolist()) for s in sids} for k, v in sel.items()}
    rep += ['## Trùng với top-10 node theo MI (Idea 9) từng thuốc\n',
            'Với mỗi thuốc: lấy 10 node NMI cao nhất (train), rồi tính tỉ lệ isolate **mang node đó** mà node nằm trong tập prior. Cột cuối: tỉ lệ nền = % node mang bởi isolate nằm trong tập (mọi node).\n',
            '| thuốc | dùng MI? | T0 | T0c | T1 | T2 | T3 | node top-1 | top-1 trong T3 |', '|---|---|---|---|---|---|---|---|---|']
    base = {k: float(np.mean([len(inS[k][s])/max(1, len(present[s])) for s in train])) for k in sel}
    for j, d in enumerate(drugs):
        top = np.argsort(-nmi[:, j])[:10]; top = [t for t in top if nmi[t, j] > 0]
        if not top: rep.append(f'| {d} | không | - | - | - | - | - | - | - |'); continue
        cells = []
        for k in sel:
            hits = [np.mean([t in inS[k][s] for s in train if t in present[s]]) for t in top if any(t in present[s] for s in train)]
            cells.append(f'{100*np.mean(hits):.0f}%')
        t = top[0]; car = [s for s in train if t in present[s]]
        rep.append(f'| {d} | {"có" if keep[j] else "loại"} | ' + ' | '.join(cells) + f' | {nn["names"][t]} ({nmi[t, j]:.2f}) | {100*np.mean([t in inS["T3"][s] for s in car]):.0f}% |')
    rep += ['', 'Tỉ lệ nền (node bất kỳ của isolate nằm trong tập): ' + '; '.join(f'{k} {100*v:.1f}%' for k, v in base.items()) + '.']

    # recall of the MI union sets
    U = torch.load(a.rank_mi/'selected_union_kd25.pt', weights_only=True); US = {s: set(U[s].tolist()) for s in sids}
    rep += ['', '## Hai danh sách so với nhau (MI union kd=25 và prior)\n', '| tập prior | % node MI nằm trong prior | % node prior nằm trong MI |', '|---|---|---|']
    for k in sel:
        r1 = np.mean([len(US[s] & inS[k][s])/max(1, len(US[s])) for s in train]); r2 = np.mean([len(US[s] & inS[k][s])/max(1, len(inS[k][s])) for s in train])
        rep.append(f'| {k} | {100*r1:.1f}% | {100*r2:.1f}% |')
    (a.output/'report.md').write_text('\n'.join(rep)+'\n'); print('\n'.join(rep))


if __name__ == '__main__':
    main()
