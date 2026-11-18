"""Idea 9: rank each isolate's candidate nodes by supervised mutual information (measure B), keep top-k. No model is trained here.

Candidate nodes (ids 0..F-1 = gene families from graph['family']; ids F.. = AMRFinder point-mutation nodes, e.g. gyrA_S83I).
Point mutations are added because core genes (gyrA, parC, ompK36...) are carried by ~100% of isolates, so family-presence MI is 0 for them.

Score: for each drug d, NMI = MI(node present ; R vs S) / H(label_d), computed on TRAIN isolates only (I excluded; same labels as VME/ME).
Drugs whose rarer class has < --min-minority TRAIN isolates are excluded from selection (their NMI is unstable); the model still predicts all 20.

Two selection modes, both per isolate (an isolate only ever keeps nodes it carries):
  max    : pooled score = max_d NMI ; keep top-k.                       (files selected_max_k{K}.pt)
  union  : for every kept drug take that drug's top-kd carried nodes, union them.  (files selected_union_kd{K}.pt)
           A drug with skewed labels can use at most kd slots, so it cannot crowd out the others. --min-nmi drops noise slots.
Output: mi.npz, node_names.json, selected_*.pt ({sample_id: LongTensor of node ids}), report.md
"""
import argparse, csv, json
from pathlib import Path
import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[2]
AMR_TXT = Path('/media/data3/users/huydd/amrfinder_result_rawdata/result-txt')


def mutual_info(X, y):
    """X: [N,F] bool presence, y: [N] bool (R=1). Returns MI in nats [F] and H(y)."""
    N = len(y); n1 = X.sum(0).astype(np.float64); n11 = X[y].sum(0).astype(np.float64); ny = float(y.sum())
    n10 = n1-n11; n01 = ny-n11; n00 = N-n1-n01
    mi = np.zeros_like(n1)
    for nxy, nx, nyy in ((n11, n1, ny), (n10, n1, N-ny), (n01, N-n1, ny), (n00, N-n1, N-ny)):
        with np.errstate(divide='ignore', invalid='ignore'):
            t = (nxy/N)*np.log(nxy*N/(nx*nyy))
        mi += np.where(nxy > 0, t, 0.)
    py = ny/N; h = -(py*np.log(py)+(1-py)*np.log(1-py)) if 0 < py < 1 else 0.
    return mi, h


def point_calls(sid):
    with open(AMR_TXT/f'{sid}_amr.txt') as f:
        return {r['Element symbol'] for r in csv.DictReader(f, delimiter='\t') if r['Subtype'].startswith('POINT')}


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--inputs', type=Path, default=ROOT/'mic_gnn/shared_encoder/exploratory_seed42')
    p.add_argument('--output', type=Path, default=ROOT/'mic_gnn/multidrug/runs/rank_mi')
    p.add_argument('--ks', nargs='+', type=int, default=[100, 250, 500], help='k for mode max')
    p.add_argument('--kds', nargs='+', type=int, default=[10, 25, 50], help='per-drug quota for mode union')
    p.add_argument('--min-minority', type=int, default=30)
    p.add_argument('--min-support', type=int, default=5, help='node must be present in >=5 and absent in >=5 of the drug\'s train isolates')
    p.add_argument('--min-nmi', type=float, default=0.02, help='mode union: a drug contributes only nodes with NMI above this')
    p.add_argument('--no-point', action='store_true', help='families only (reproduces v1 ids)')
    a = p.parse_args(); a.output.mkdir(parents=True, exist_ok=True)

    G = torch.load(a.inputs/'protein_graphs.pt', weights_only=True, map_location='cpu')['graphs']
    fam_names = torch.load(a.inputs/'corpus.pt', weights_only=True, map_location='cpu')['family_names']
    sids = sorted(G); train = [s for s in sids if G[s]['split'] == 'train']; val = [s for s in sids if G[s]['split'] == 'validation']
    F = max(int(g['family'].max()) for g in G.values())+1
    fam = {s: np.unique(G[s]['family'].numpy()) for s in sids}; fam = {s: v[v >= 0].astype(np.int64) for s, v in fam.items()}

    pm = {s: set() for s in sids} if a.no_point else {s: point_calls(s) for s in sids}
    pm_names = sorted({n for s in train for n in pm[s]})            # vocabulary from TRAIN only
    pidx = {n: F+i for i, n in enumerate(pm_names)}
    names = list(fam_names)[:F] + ['pm:'+n for n in pm_names]; T = len(names)
    present = {s: np.unique(np.concatenate([fam[s], np.array([pidx[n] for n in pm[s] if n in pidx], dtype=np.int64)])) for s in sids}
    X = np.zeros((len(train), T), dtype=bool)
    for i, s in enumerate(train): X[i, present[s]] = True
    tidx = {s: i for i, s in enumerate(train)}

    lab = {}
    with (ROOT/'mic_gnn/data/targets/sir_labels.tsv').open() as f:
        for r in csv.DictReader(f, delimiter='\t'):
            if r['phenotype'] in ('S', 'R') and r['sample_id'] in tidx: lab.setdefault(r['antibiotic_id'], {})[r['sample_id']] = r['phenotype'] == 'R'
    drugs = [r['antibiotic_id'] for r in csv.DictReader((ROOT/'mic_gnn/data/targets/antibiotic_catalog.tsv').open(), delimiter='\t')]

    nmi = np.zeros((T, len(drugs)), dtype=np.float32); keep = np.zeros(len(drugs), dtype=bool); lines = []
    for j, d in enumerate(drugs):
        L = lab.get(d, {}); ss = list(L)
        if len(ss) < 30 or len(set(L.values())) < 2: lines.append(f'| {d} | {len(ss)} | LOẠI | (quá ít isolate hoặc một lớp) |'); continue
        rows = np.array([tidx[s] for s in ss]); y = np.array([L[s] for s in ss]); Xd = X[rows]
        mi, h = mutual_info(Xd, y); sup = Xd.sum(0)
        nmi[:, j] = np.where((sup >= a.min_support) & (len(y)-sup >= a.min_support), mi/h, 0.)
        minority = int(min(y.sum(), len(y)-y.sum())); keep[j] = minority >= a.min_minority
        top = np.argsort(-nmi[:, j])[:5]
        lines.append(f'| {d} | {len(ss)} (R {y.mean():.2f}, thiểu số {minority}) | {"dùng" if keep[j] else "LOẠI"} | ' + '; '.join(f'{names[t]}({nmi[t, j]:.2f})' for t in top) + ' |')
    kj = np.flatnonzero(keep); pooled = nmi[:, keep].max(1)
    np.savez(a.output/'mi.npz', nmi=nmi, drugs=np.array(drugs), keep=keep, pooled=pooled, n_families=F)
    (a.output/'node_names.json').write_text(json.dumps({'n_families': F, 'names': names}, ensure_ascii=False))

    rng = np.random.default_rng(0)
    def jac(sets, pairs): return float(np.mean([len(sets[x] & sets[y])/max(1, len(sets[x] | sets[y])) for x, y in pairs]))
    tp = [tuple(rng.choice(train, 2, replace=False)) for _ in range(500)]; vp = [(rng.choice(val), rng.choice(train)) for _ in range(500)]
    def stats(out):
        sets = {s: set(v.tolist()) for s, v in out.items()}; size = np.array([len(v) for v in out.values()])
        pmshare = 100*np.mean([np.mean([t >= F for t in v.tolist()]) if len(v) else 0 for v in out.values()])
        return size, jac(sets, tp), jac(sets, vp), pmshare
    rep = ['# Xếp hạng node theo MI (độ đo B) — v2: ghép top-k từng thuốc + node đột biến điểm\n',
           f'Node: {F} family + {len(pm_names)} đột biến điểm (từ vựng lấy trên train). Train {len(train)} isolate, validation {len(val)}. min-support {a.min_support}, min-minority {a.min_minority}, min-nmi {a.min_nmi}.\n',
           '## Top-5 node theo thuốc (NMI)\n', '| Thuốc | n train | Chọn lọc | top node (NMI) |', '|---|---|---|---|', *lines, '']
    rep += ['## Chế độ max (điểm gộp = max NMI)\n', '| k | trung vị kích thước | Jaccard 2 isolate train | Jaccard val-train | % node là đột biến điểm |', '|---|---|---|---|---|']
    for k in a.ks:
        out = {}
        for s in sids:
            c = present[s]; c = c[pooled[c] > 0]; out[s] = torch.from_numpy(c[np.argsort(-pooled[c], kind='stable')][:k])
        torch.save(out, a.output/f'selected_max_k{k}.pt'); size, jt, jv, ps = stats(out)
        rep.append(f'| {k} | {int(np.median(size))} | {jt:.3f} | {jv:.3f} | {ps:.1f}% |')
    rep += ['\n## Chế độ union (top-kd từng thuốc rồi hợp)\n', f'Số thuốc tham gia: {len(kj)} ({", ".join(drugs[j] for j in kj)}).\n',
            '| kd | trung vị kích thước | p10–p90 | Jaccard 2 isolate train | Jaccard val-train | % node là đột biến điểm |', '|---|---|---|---|---|---|']
    for kd in a.kds:
        out = {}
        for s in sids:
            c = present[s]; chosen = set()
            for j in kj:
                sc = nmi[c, j]; m = sc > a.min_nmi
                if m.any(): cj = c[m]; chosen.update(cj[np.argsort(-sc[m], kind='stable')][:kd].tolist())
            out[s] = torch.tensor(sorted(chosen), dtype=torch.long)
        torch.save(out, a.output/f'selected_union_kd{kd}.pt'); size, jt, jv, ps = stats(out)
        rep.append(f'| {kd} | {int(np.median(size))} | {int(np.percentile(size, 10))}–{int(np.percentile(size, 90))} | {jt:.3f} | {jv:.3f} | {ps:.1f}% |')
        if kd == a.kds[-1]: last = out

    # point-mutation retention: isolates carrying a mutation keep it?
    rep += ['\n## Đột biến điểm có được giữ không?\n', 'Với mỗi đột biến, % isolate (train+validation) **mang nó** mà vẫn **giữ nó** sau khi chọn.\n',
            '| đột biến | số isolate mang | max k=100 | max k=500 | union kd=' + str(a.kds[0]) + ' | union kd=' + str(a.kds[-1]) + ' | NMI cao nhất (thuốc) |', '|---|---|---|---|---|---|---|']
    first = torch.load(a.output/f'selected_union_kd{a.kds[0]}.pt', weights_only=True)
    m100 = torch.load(a.output/'selected_max_k100.pt', weights_only=True) if 100 in a.ks else None
    m500 = torch.load(a.output/'selected_max_k500.pt', weights_only=True) if 500 in a.ks else None
    for n in ('gyrA_S83I', 'gyrA_D87N', 'parC_S80I', 'gyrA_S83F', 'parC_E84K', 'ompK35_E42RfsTer47'):
        if n not in pidx: rep.append(f'| {n} | 0 | - | - | - | - | không có trong từ vựng train |'); continue
        t = pidx[n]; carry = [s for s in sids if t in set(present[s].tolist())]
        def kept(out): return '-' if out is None else f'{100*np.mean([t in set(out[s].tolist()) for s in carry]):.0f}%'
        b = int(np.argmax(nmi[:, :][t])); rep.append(f'| {n} | {len(carry)} | {kept(m100)} | {kept(m500)} | {kept(first)} | {kept(last)} | {nmi[t, b]:.2f} ({drugs[b]}) |')
    (a.output/'report.md').write_text('\n'.join(rep)+'\n'); print('\n'.join(rep))


if __name__ == '__main__':
    main()
