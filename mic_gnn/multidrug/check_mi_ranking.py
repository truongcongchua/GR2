"""Checks on the MI ranking (rank_nodes_mi.py), no model training.
(2) Enrichment: do top-k families coincide with AMRFinder-flagged / mobile-element families, vs. the isolate's base rate?
(3) Blind spot: point mutations in core genes (gyrA, parC, ompK36...) have presence ~100%, so family-presence MI ~ 0.
    Compare family-presence MI with allele MI (graph['allele']) for the quinolone drugs.
"""
import argparse, csv, json
from pathlib import Path
import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[2]
INP = ROOT/'mic_gnn/shared_encoder/exploratory_seed42'


def mi_binary(x, y):
    N = len(y); out = 0.
    for xv in (0, 1):
        for yv in (0, 1):
            n = np.sum((x == xv) & (y == yv)); nx = np.sum(x == xv); ny = np.sum(y == yv)
            if n: out += n/N*np.log(n*N/(nx*ny))
    p = y.mean(); return out, -(p*np.log(p)+(1-p)*np.log(1-p))


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--rank', type=Path, default=ROOT/'mic_gnn/multidrug/runs/rank_mi')
    p.add_argument('--context', type=Path, default=ROOT/'mic_gnn/multidrug/ctx_r5_seed42')
    p.add_argument('--files', nargs='+', default=['max_k100', 'max_k250', 'max_k500', 'union_kd10', 'union_kd25', 'union_kd50'], help='selected_<name>.pt in --rank')
    a = p.parse_args()
    G = torch.load(INP/'protein_graphs.pt', weights_only=True, map_location='cpu')['graphs']
    names = torch.load(INP/'corpus.pt', weights_only=True, map_location='cpu')['family_names']
    ctx = torch.load(a.context/'context_graphs.pt', weights_only=True, map_location='cpu'); feats = ctx['node_features']; C = ctx['graphs']
    amr_cols = [i for i, n in enumerate(feats) if n.startswith('amr_') and n != 'amr_point_mutation']
    mge_cols = [i for i, n in enumerate(feats) if n.startswith('mge_')]
    out = ['# Kiểm tra xếp hạng MI\n']

    # ---- (2) enrichment
    out += ['## 2. Top-k có trùng gene AMR / phần tử di động không?\n',
            'AMR = family có protein mang cờ AMRFinder (không tính đột biến điểm); MGE = cờ transposase/integrase/recombinase/tiếp hợp (regex Bakta). "Nền" = tỉ lệ AMR (MGE) trong **tất cả** family mà isolate mang; "Thu hồi" = % family AMR của isolate nằm trong top-k.\n',
            '| split | tập chọn | % top-k là AMR | nền AMR | thu hồi AMR | % top-k là MGE | nền MGE |', '|---|---|---|---|---|---|---|']
    F = len(names); sel = {k: {s: v[v < F] for s, v in torch.load(a.rank/f'selected_{k}.pt', weights_only=True).items()} for k in a.files}   # families only (point-mutation ids >= F are excluded here)
    for split in ('train', 'validation'):
        ids = [s for s in G if G[s]['split'] == split]
        for k in a.files:
            fa, ba, ra, fm, bm = [], [], [], [], []
            for s in ids:
                c = C[s]; node = c['nodes'].long(); fam = G[s]['family'][node].long(); nf = c['node_feat'].float()
                A = set(fam[nf[:, amr_cols].sum(1) > 0].tolist()); M = set(fam[nf[:, mge_cols].sum(1) > 0].tolist())
                allf = set(G[s]['family'].long().tolist()) - {-1}; top = set(sel[k][s].tolist())
                if not top or not allf: continue
                fa.append(len(top & A)/len(top)); ba.append(len(A & allf)/len(allf)); fm.append(len(top & M)/len(top)); bm.append(len(M & allf)/len(allf))
                if A: ra.append(len(top & A)/len(A))
            out.append(f'| {split} | {k} | {100*np.mean(fa):.1f}% | {100*np.mean(ba):.1f}% | {100*np.mean(ra):.1f}% | {100*np.mean(fm):.1f}% | {100*np.mean(bm):.1f}% |')

    # ---- (3) core-gene point mutations
    out += ['\n## 3. Điểm mù: đột biến điểm trong gene lõi\n']
    train = [s for s in G if G[s]['split'] == 'train']
    lab = {}
    with (ROOT/'mic_gnn/data/targets/sir_labels.tsv').open() as f:
        for r in csv.DictReader(f, delimiter='\t'):
            if r['phenotype'] in ('S', 'R'): lab.setdefault(r['antibiotic_id'], {})[r['sample_id']] = r['phenotype'] == 'R'
    fid = {n: i for i, n in enumerate(names)}
    targets = {'gyrA': 'ciprofloxacin', 'parC': 'ciprofloxacin', 'ompK36': 'meropenem', 'ompK35': 'ceftazidime'}
    out += ['| family | thuốc | % isolate train mang family | số allele khác nhau | NMI(có/không family) | NMI(allele) | allele phổ biến nhất (n, %R) |', '|---|---|---|---|---|---|---|']
    for gene, drug in targets.items():
        cand = [n for n in names if n == gene or n.startswith(gene+'~') or n.endswith('~'+gene)]
        for n in cand[:2]:
            f = fid[n]; ss = [s for s in train if s in lab[drug]]; y = np.array([lab[drug][s] for s in ss])
            pres, allele = np.zeros(len(ss), bool), np.full(len(ss), -1)
            for i, s in enumerate(ss):
                m = (G[s]['family'] == f)
                if m.any(): pres[i] = True; allele[i] = int(G[s]['allele'][m][0])
            h = mi_binary(pres.astype(int), y)
            ua = sorted(set(allele[pres].tolist()))
            # allele MI: one-vs-rest for the best allele (max), a lower bound of the multi-allele information
            best = max(((mi_binary((allele == u).astype(int), y)[0]/h[1], u) for u in ua), default=(0, None))
            top_u = max(ua, key=lambda u: (allele == u).sum()) if ua else None
            tu = f'{top_u}: n={(allele == top_u).sum()}, R={100*y[allele == top_u].mean():.0f}%' if ua else '-'
            out.append(f'| {n} | {drug} | {100*pres.mean():.0f}% | {len(ua)} | {h[0]/h[1]:.3f} | {best[0]:.3f} (allele {best[1]}) | {tu} |')
    (a.rank/'check.md').write_text('\n'.join(out)+'\n'); print('\n'.join(out))


if __name__ == '__main__':
    main()
