"""5-fold group cross-validation on the train + validation isolates of the current split (Mash groups).

Pool = isolates of `--split` with split train/validation that are present in protein_graphs.pt (test is never read).
Groups = the Mash group_id of genome_splits.tsv. A group never crosses folds. Groups larger than `--pin-size`
isolates (the 557-isolate Mash group) are pinned: they are in TRAIN for every fold (fold = -1), because one such
group alone is about twice a fold. Remaining groups are assigned to `--folds` folds by random search, scoring the
squared deviation of each fold's share of isolates and of labelled (isolate, drug) pairs from 1/folds. Only counts are
used, never MIC values or model scores.

Output (new directory): folds.tsv (sample_id, group_id, fold), fold_summary.tsv, metadata.json.
  python mic_gnn/multidrug/make_mash_folds.py --output mic_gnn/data/splits/mash_cv5_seed42
"""
import argparse, csv, hashlib, json
from collections import Counter
from pathlib import Path
import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[2]


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--split', default='exploratory_locked_cohort_seed42')
    p.add_argument('--inputs', type=Path, default=ROOT / 'mic_gnn/shared_encoder/exploratory_seed42')
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--folds', type=int, default=5)
    p.add_argument('--pin-size', type=int, default=300, help='groups with more isolates than this stay in train for every fold')
    p.add_argument('--candidates', type=int, default=200000)
    p.add_argument('--seed', type=int, default=42)
    a = p.parse_args()
    if a.output.exists():
        raise SystemExit('output exists; use a new directory')
    split_file = ROOT / f'mic_gnn/data/splits/{a.split}/genome_splits.tsv'
    rows = [r for r in csv.DictReader(split_file.open(), delimiter='\t') if r['split'] in ('train', 'validation')]
    graphs = torch.load(a.inputs / 'protein_graphs.pt', weights_only=True, map_location='cpu')['graphs']
    rows = [r for r in rows if r['sample_id'] in graphs]
    ids = {r['sample_id'] for r in rows}
    pairs = Counter()
    targets = ROOT / 'mic_gnn/data/targets/mic_targets.tsv'
    with targets.open() as f:
        for r in csv.DictReader(f, delimiter='\t'):
            if r['sample_id'] in ids and r['eligible_mic'] == 'true' and r['pre_qc_target_eligible'] == 'true':
                pairs[r['sample_id']] += 1
    group = {r['sample_id']: r['group_id'] for r in rows}
    members = {}
    for s, g in group.items():
        members.setdefault(g, []).append(s)
    pinned = sorted(g for g, m in members.items() if len(m) > a.pin_size)
    free = sorted(g for g in members if g not in pinned)
    n_iso = np.array([len(members[g]) for g in free], dtype=np.float64)
    n_pair = np.array([sum(pairs[s] for s in members[g]) for g in free], dtype=np.float64)
    K = a.folds
    rng = torch.Generator().manual_seed(a.seed)
    best, best_score = None, float('inf')
    iso_t, pair_t = torch.tensor(n_iso), torch.tensor(n_pair)
    for start in range(0, a.candidates, 4096):
        b = min(4096, a.candidates-start)
        assign = torch.randint(0, K, (b, len(free)), generator=rng)
        onehot = torch.nn.functional.one_hot(assign, K).double()                   # (b, groups, K)
        si = torch.einsum('bgk,g->bk', onehot, iso_t) / iso_t.sum()
        sp = torch.einsum('bgk,g->bk', onehot, pair_t) / pair_t.sum()
        score = ((si-1/K)**2).sum(1) + ((sp-1/K)**2).sum(1)
        j = int(score.argmin())
        if float(score[j]) < best_score:
            best_score, best = float(score[j]), assign[j].tolist()
    # local search: move single groups between folds while the score decreases (random search alone balances poorly
    # when one free group, e.g. the 264-isolate ST258 cluster, is close to a fold's target size)
    def score_of(assign):
        si = np.bincount(assign, weights=n_iso, minlength=K)/n_iso.sum(); sp = np.bincount(assign, weights=n_pair, minlength=K)/n_pair.sum()
        return float(((si-1/K)**2).sum() + ((sp-1/K)**2).sum())
    cur = np.array(best); cur_score = score_of(cur); improved = True
    while improved:
        improved = False
        for gi in range(len(free)):
            for k in range(K):
                if k == cur[gi]:
                    continue
                old = cur[gi]; cur[gi] = k; s = score_of(cur)
                if s < cur_score - 1e-12:
                    cur_score, improved = s, True
                else:
                    cur[gi] = old
    best, best_score = cur.tolist(), cur_score
    fold_of = {g: -1 for g in pinned}
    fold_of.update({g: f for g, f in zip(free, best)})
    a.output.mkdir(parents=True)
    with (a.output / 'folds.tsv').open('w') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n'); w.writerow(['sample_id', 'group_id', 'fold'])
        for s in sorted(group):
            w.writerow([s, group[s], fold_of[group[s]]])
    summary = []
    for k in [-1] + list(range(K)):
        gs = [g for g, f in fold_of.items() if f == k]; ss = [s for g in gs for s in members[g]]
        summary.append({'fold': k, 'groups': len(gs), 'isolates': len(ss), 'pairs': sum(pairs[s] for s in ss),
                        'original_validation_isolates': sum(1 for s in ss if next(r for r in rows if r['sample_id'] == s)['split'] == 'validation')})
    with (a.output / 'fold_summary.tsv').open('w') as f:
        w = csv.DictWriter(f, fieldnames=list(summary[0]), delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(summary)
    # a group never crosses folds (by construction, verified)
    seen = {}
    for s in group:
        seen.setdefault(group[s], set()).add(fold_of[group[s]])
    assert all(len(v) == 1 for v in seen.values())
    meta = {'split': a.split, 'folds': K, 'pin_size': a.pin_size, 'pinned_groups': {g: len(members[g]) for g in pinned},
            'candidates': a.candidates, 'seed': a.seed, 'score': best_score, 'isolates': len(group), 'groups': len(members),
            'test_read': False, 'sha256': {'genome_splits.tsv': sha(split_file), 'mic_targets.tsv': sha(targets)},
            'note': 'fold -1 = pinned group, train in every fold. For fold k: validation = fold k, train = all other isolates.'}
    (a.output / 'metadata.json').write_text(json.dumps(meta, indent=2)+'\n')
    for r in summary:
        print(r)


if __name__ == '__main__':
    main()
