"""Why does G1 on T1 not beat set-only A? CPU diagnosis on the 5 Mash folds x 3 seeds (validation only, test never read).

1. Attention of set-only A (attention_top.tsv, top-ranked proteins per isolate x drug): which share of it falls on
   proteins whose family is OUTSIDE the T1 node set of that fold, per drug group; which outside families get most.
2. Per isolate x drug NLL difference (T1_real - attn_set, mean over 3 seeds) for each drug group, split by fold, by
   carrying CTX-M / KPC / an SHV node, and by ST (largest STs).
3. Families over-represented in the isolates where T1 loses most on cephalosporins, and whether they are in T1.

  python mic_gnn/multidrug/diagnose_set_vs_t1.py --output mic_gnn/multidrug/runs/diagnose_set_vs_t1
"""
import argparse, csv, json, sys
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
import torch

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
from train_big import load_folds, node_set

GROUPS = {'aminoglycoside/tet/SXT': ['gentamicin', 'tobramycin', 'tetracycline', 'trimethoprim_sulfamethoxazole'],
          'cephalosporin/aztreonam': ['cefazolin', 'cefuroxime_sodium', 'ceftriaxone', 'ceftazidime', 'cefepime', 'cefoxitin', 'aztreonam'],
          'carbapenem': ['meropenem', 'imipenem'], 'penicillin(+inhibitor)': ['ampicillin', 'ampicillin_sulbactam', 'piperacillin_tazobactam'],
          'quinolone': ['ciprofloxacin', 'levofloxacin'], 'amikacin': ['amikacin'], 'nitrofurantoin': ['nitrofurantoin']}
GROUP_OF = {d: g for g, ds in GROUPS.items() for d in ds}


def read_pred(pattern_dir):
    """mean NLL over seeds per (fold, sample, drug), validation rows only."""
    acc = defaultdict(list)
    for f in sorted(pattern_dir.glob('fold*/seed*/predictions.tsv')):
        fold = int(next(p for p in f.parts if p.startswith('fold'))[4:])
        for r in csv.DictReader(f.open(), delimiter='\t'):
            if r['split'] == 'validation':
                acc[(fold, r['sample_id'], r['drug'])].append(float(r['nll']))
    return {k: float(np.mean(v)) for k, v in acc.items()}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--runs', type=Path, default=HERE / 'runs')
    p.add_argument('--big-graph', type=Path, default=HERE / 'big_graph_k3')
    p.add_argument('--prior', type=Path, default=HERE / 'runs/rank_prior_v2')
    p.add_argument('--cv', type=Path, default=ROOT / 'mic_gnn/data/splits/mash_cv5_seed42')
    p.add_argument('--st', type=Path, default=ROOT / 'mic_gnn/genome_processing/lineage_mlst/st_groups_for_split.tsv')
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args(); a.output.mkdir(parents=True, exist_ok=True)
    big = torch.load(a.big_graph / 'big_graph.pt', weights_only=True, map_location='cpu')
    G, names = big['graphs'], big['node_names']
    folds = load_folds(a.cv)
    st = {r['sample_id']: r['group_id'] for r in csv.DictReader(a.st.open(), delimiter='\t')}
    t1 = {}
    for k in range(5):
        train = sorted(s for s in folds if folds[s] != k and s in G)
        t1[k] = node_set('T1', train, big, a.prior)
    report = {}

    # 1. set-only attention outside T1
    out_mass = defaultdict(lambda: [0., 0.]); out_fam = defaultdict(Counter)
    for f in sorted((a.runs / 'baselines_mash_cv5').glob('fold*/attn_set/seed*/attention_top.tsv')):
        k = int(f.parts[-4][4:])
        for r in csv.DictReader(f.open(), delimiter='\t'):
            s = r['sample_id']; g = G[s]; pi = int(r['protein_index'])
            node = int(g['protein_node'][pi]) if pi < len(g['protein_node']) else -1
            fam = int(g['node_family'][node]) if node >= 0 else 0
            w = float(r['weight']); grp = GROUP_OF[r['drug']]
            out_mass[grp][1] += w
            if fam == 0 or fam not in t1[k]:
                out_mass[grp][0] += w; out_fam[grp][names[fam] if fam else 'family0 (unassigned)'] += w
    report['set_attention_outside_T1'] = {g: {'share_of_top_attention_outside_T1': round(m[0]/m[1], 3),
                                              'top_outside_families': [(n, round(w/m[1], 4)) for n, w in out_fam[g].most_common(12)]}
                                          for g, m in out_mass.items()}

    # 2. per isolate x drug NLL difference
    A = read_pred(a.runs / 'big_g1_step2/T1_real')
    B = {}   # baselines_mash_cv5 also holds gate2ir_noedges: read attn_set only
    for f in sorted((a.runs / 'baselines_mash_cv5').glob('fold*/attn_set/seed*/predictions.tsv')):
        k = int(f.parts[-4][4:])
        for r in csv.DictReader(f.open(), delimiter='\t'):
            if r['split'] == 'validation':
                B.setdefault((k, r['sample_id'], r['drug']), []).append(float(r['nll']))
    B = {k: float(np.mean(v)) for k, v in B.items()}
    keys = sorted(set(A) & set(B))
    fam_of = lambda s: set(G[s]['node_family'].tolist())
    marker = {'CTX-M': {323, 324}, 'KPC': {328}}
    shv = {i for i, n in enumerate(names) if 'blaSHV' in n}
    rows = []
    for k, s, d in keys:
        fs = fam_of(s)
        rows.append({'fold': k, 'sample': s, 'drug': d, 'group': GROUP_OF[d], 'diff': A[(k, s, d)] - B[(k, s, d)],
                     'ctxm': bool(fs & marker['CTX-M']), 'kpc': bool(fs & marker['KPC']), 'shv': bool(fs & shv), 'st': st.get(s, 'NA')})
    def summ(sel):
        x = [r['diff'] for r in sel]; return {'n': len(x), 'mean_diff': round(float(np.mean(x)), 4) if x else None}
    by = {}
    for g in GROUPS:
        R = [r for r in rows if r['group'] == g]
        by[g] = {'all': summ(R),
                 'by_fold': {k: summ([r for r in R if r['fold'] == k]) for k in range(5)},
                 'CTX-M+': summ([r for r in R if r['ctxm']]), 'CTX-M-': summ([r for r in R if not r['ctxm']]),
                 'KPC+': summ([r for r in R if r['kpc']]), 'KPC-': summ([r for r in R if not r['kpc']]),
                 'by_ST_top': {t: summ([r for r in R if r['st'] == t]) for t, _ in Counter(r['st'] for r in R).most_common(8)},
                 'share_of_total_loss_from_worst_10pct_pairs': None}
        d = np.sort([r['diff'] for r in R])[::-1]
        if len(d):
            pos = d[d > 0].sum(); by[g]['share_of_total_loss_from_worst_10pct_pairs'] = round(float(d[:max(1, len(d)//10)].sum()/pos), 3) if pos else None
    report['nll_diff_T1_minus_set'] = by

    # 3. families enriched in the worst cephalosporin isolates
    ceph = [r for r in rows if r['group'] == 'cephalosporin/aztreonam']
    per_iso = defaultdict(list)
    for r in ceph:
        per_iso[(r['fold'], r['sample'])].append(r['diff'])
    iso = sorted(per_iso, key=lambda x: -np.mean(per_iso[x]))
    n = max(10, len(iso)//10); worst, rest = iso[:n], iso[n:]
    cw = Counter(); cr = Counter()
    for k, s in worst: cw.update(fam_of(s))
    for k, s in rest: cr.update(fam_of(s))
    enr = []
    for f, c in cw.items():
        pw, pr = c/len(worst), cr[f]/max(1, len(rest))
        if pw >= .3 and f:
            enr.append((pw - pr, names[f], round(pw, 2), round(pr, 2), all(f in t1[k] for k in range(5))))
    enr.sort(reverse=True)
    report['ceph_worst_isolates'] = {'n_worst': n, 'n_rest': len(rest),
                                     'mean_diff_worst': round(float(np.mean([np.mean(per_iso[x]) for x in worst])), 3),
                                     'ST_of_worst': Counter(st.get(s, 'NA') for _, s in worst).most_common(8),
                                     'fold_of_worst': Counter(k for k, _ in worst).most_common(),
                                     'enriched_families(diff,name,share_worst,share_rest,in_T1_all_folds)': enr[:25]}
    (a.output / 'diagnosis.json').write_text(json.dumps(report, indent=1, default=str) + '\n')
    with (a.output / 'pairs.tsv').open('w') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t'); w.writeheader(); w.writerows(rows)
    print(json.dumps(report, indent=1, default=str))


if __name__ == '__main__':
    main()
