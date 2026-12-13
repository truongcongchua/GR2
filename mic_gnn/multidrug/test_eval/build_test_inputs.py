"""Test inputs for the frozen graph+dropnode+bins model (step 'freeze + test once', 2026-12-02). Reads NO labels.

Per test isolate this builds exactly what train_big.py reads for a train/validation isolate, with the same functions:
  protein features  shared_encoder/holdout_exploratory_seed42 (built 2026-11-06 with train-only family references,
                    sequence CNN and variant scaler; parity audited there on 4 validation isolates)
  k3 gene context   context_graph/build_context_graph.build_sample (k = 3)
  AMR / MGE flags   multidrug/build_amr_context.build_sample (radius 5, edge_k 3), as ctx_r5_seed42
  big-graph entry   multidrug/build_big_graph.isolate_graph (node names = runs/rank_mi/node_names.json)
  locus row         same columns as locus_all.npz (AMRFinder result.csv + POINT calls)
Parity check: the 4 audit validation isolates in the holdout folder are rebuilt the same way and must match the existing
big_graph_k3 / locus_all.npz entries and the normalised protein features exactly.

  python mic_gnn/multidrug/test_eval/build_test_inputs.py --output mic_gnn/multidrug/test_eval/inputs
"""
import argparse, csv, hashlib, json, sys
from pathlib import Path
import numpy as np
import torch

HERE = Path(__file__).resolve().parent; MD = HERE.parent; ROOT = MD.parents[1]
sys.path.insert(0, str(MD)); sys.path.insert(0, str(ROOT / 'mic_gnn/context_graph'))
import build_context_graph as bcg
import build_amr_context as bac
import build_big_graph as bbg

SPLIT = ROOT / 'mic_gnn/data/splits/exploratory_locked_cohort_seed42/genome_splits.tsv'
HOLD = ROOT / 'mic_gnn/shared_encoder/holdout_exploratory_seed42'
TRAIN_IN = ROOT / 'mic_gnn/shared_encoder/exploratory_seed42'
INV = ROOT / 'mic_gnn/protein_inventory/inventory_v1'
AMR_DIR = Path('/media/data3/users/huydd/API-1k6/datalocal/all_amrfinder')
AMR_CSV = Path('/media/data3/users/huydd/amrfinder_result_rawdata/result-csv/result.csv')


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def train_embedding_scaler():
    """mean/std of sequence embeddings weighted by train protein counts (identical to data.load_inputs)."""
    g = torch.load(TRAIN_IN / 'protein_graphs.pt', weights_only=True, map_location='cpu')['graphs']
    emb = np.asarray(np.load(TRAIN_IN / 'sequence_embeddings.npy', mmap_mode='r'), dtype=np.float32)
    w = np.zeros(len(emb), dtype=np.float64)
    for graph in g.values():
        if graph['split'] == 'train':
            w += np.bincount(graph['seq'].numpy(), minlength=len(emb))
    mean = (emb*w[:, None]).sum(0)/w.sum(); second = (emb*emb*w[:, None]).sum(0)/w.sum()
    std = np.sqrt(np.maximum(second-mean*mean, 0)).clip(.05)
    return g, emb, mean, std


def locus_rows(sids, names):
    rows = list(csv.DictReader(AMR_CSV.open(), delimiter=','))
    key = next(iter(rows[0])); by_id = {r[key]: r for r in rows}
    X = np.zeros((len(sids), len(names)), dtype=np.uint8); unknown = {}
    col = {n: j for j, n in enumerate(names)}
    for i, s in enumerate(sids):
        for n, v in by_id[s].items():
            if n == key:
                continue
            if n not in col:
                raise ValueError(f'result.csv column {n} not in locus_all')
            X[i, col[n]] = float(v) > 0
        for n in bbg.point_calls(s):
            j = col.get('POINT:' + n)
            if j is None:
                unknown[n] = unknown.get(n, 0) + 1          # POINT call never seen in 1306 isolates: no column, no information
            else:
                X[i, j] = 1
    return X, unknown


def main():
    p = argparse.ArgumentParser(description=__doc__); p.add_argument('--output', type=Path, required=True); a = p.parse_args()
    if a.output.exists():
        raise SystemExit('output exists; use a new directory')
    split = {r['sample_id']: r['split'] for r in csv.DictReader(SPLIT.open(), delimiter='\t')}
    H = torch.load(HOLD / 'graphs.pt', weights_only=True, map_location='cpu')
    test_ids = sorted(H['test_ids']); audit_ids = sorted(H['audit_ids'])
    if test_ids != sorted(s for s, v in split.items() if v == 'test'):
        raise ValueError('holdout test ids differ from the locked-cohort test split')
    if any(split[s] == 'test' for s in audit_ids):
        raise ValueError('audit isolates must be validation isolates')

    # protein features: normalise holdout arrays with the TRAIN scalers
    Gtr, emb_tr, mean, std = train_embedding_scaler()
    sc = np.load(TRAIN_IN / 'variant_scaler.npz')
    v_h = (np.asarray(np.load(HOLD / 'variant_features.npy', mmap_mode='r')) - sc['mean'])/sc['std']
    e_h = ((np.asarray(np.load(HOLD / 'sequence_embeddings.npy', mmap_mode='r'), dtype=np.float32) - mean)/std).astype(np.float32)
    v_tr = np.load(TRAIN_IN / 'variant_features.npy', mmap_mode='r')
    audit = {}
    for s in audit_ids:                                  # protein-feature parity on validation isolates
        h, t = H['graphs'][s], Gtr[s]
        same = all(torch.equal(h[k], t[k]) for k in ('family', 'allele', 'quality'))
        ve = float(np.abs(v_h[h['variant'].numpy()] - (np.asarray(v_tr[t['variant'].numpy()]) - sc['mean'])/sc['std']).max())
        ee = float(np.abs(e_h[h['seq'].numpy()] - ((emb_tr[t['seq'].numpy()] - mean)/std)).max())
        audit[s] = {'family_allele_quality_equal': same, 'variant_max_abs_diff': ve, 'embedding_max_abs_diff': ee}

    # graphs: k3 context, AMR/MGE flags, big-graph entry (same functions as the train/validation build)
    links = {}
    with (INV / 'amrfinder_exact_links.tsv').open(newline='') as f:
        for r in csv.DictReader(f, delimiter='\t'):
            if r['sample_id'] in set(test_ids) | set(audit_ids):
                links.setdefault(r['sample_id'], []).append(r)
    V2meta = torch.load(MD / 'ctx_r5_seed42/context_graphs.pt', weights_only=True, map_location='cpu')
    nf = V2meta['node_features']; flag_cols = [i for i, n in enumerate(nf) if not n.startswith(('left_context', 'right_context'))]
    names = json.loads((MD / 'runs/rank_mi/node_names.json').read_text())
    pidx = {n[3:]: i for i, n in enumerate(names['names']) if n.startswith('pm:')}
    big_tr = torch.load(MD / 'big_graph_k3/big_graph.pt', weights_only=True, map_location='cpu')
    if big_tr['flag_names'] != [nf[i] for i in flag_cols] or big_tr['node_names'] != names['names']:
        raise ValueError('node names / flags differ from the training big graph')
    out = {}
    for i, s in enumerate(test_ids + audit_ids):
        order = torch.load(HOLD / 'samples' / f'{s}.pt', weights_only=True, map_location='cpu')['protein_ids']
        fam = H['graphs'][s]['family'].numpy()
        if len(order) != len(fam):
            raise ValueError(f'{s}: protein count differs')
        _, k3 = bcg.build_sample((s, INV, order, 3))
        _, v2, _ = bac.build_sample((s, INV, links, AMR_DIR, order, 5, 3))
        out[s] = bbg.isolate_graph(fam, k3, v2, flag_cols, pidx, s)
        if i % 50 == 0:
            print('graph', i, len(test_ids) + len(audit_ids), flush=True)
    for s in audit_ids:
        ref = big_tr['graphs'][s]
        audit[s]['big_graph_equal'] = all(torch.equal(out[s][k], ref[k]) for k in ref)

    lz = np.load(MD / 'locus_all.npz'); lnames = [str(x) for x in lz['feature_names']]
    LX, unknown_pm = locus_rows(test_ids + audit_ids, lnames)
    lrow = {s: i for i, s in enumerate(lz['sample_ids'])}
    for j, s in enumerate(audit_ids):
        audit[s]['locus_equal'] = bool(np.array_equal(LX[len(test_ids) + j], lz['X'][lrow[s]]))
    ok = all(v['family_allele_quality_equal'] and v['big_graph_equal'] and v['locus_equal'] and v['variant_max_abs_diff'] < 1e-5
             and v['embedding_max_abs_diff'] < 1e-4 for v in audit.values())
    print(json.dumps(audit, indent=1))
    if not ok:
        raise SystemExit('PARITY FAILED: test inputs would not match the training pipeline')

    a.output.mkdir(parents=True)
    pg = {s: {k: H['graphs'][s][k] for k in ('family', 'allele', 'seq', 'variant', 'quality')} for s in test_ids}
    torch.save({'protein_graphs': pg, 'big_graphs': {s: out[s] for s in test_ids}, 'test_ids': test_ids,
                'locus_X': LX[:len(test_ids)], 'locus_names': lnames}, a.output / 'test_inputs.pt')
    np.save(a.output / 'variants_norm.npy', v_h.astype(np.float32)); np.save(a.output / 'embeddings_norm.npy', e_h)
    meta = {'test_isolates': len(test_ids), 'audit_isolates': audit_ids, 'parity': audit, 'labels_read': False,
            'point_calls_without_column': unknown_pm,
            'median_test': {'family_nodes': float(np.median([len(out[s]['node_family']) for s in test_ids])),
                            'directed_edges': float(np.median([out[s]['edge_index'].shape[1] for s in test_ids])),
                            'pm_nodes': float(np.median([len(out[s]['pm']) for s in test_ids]))},
            'median_train_big_graph': json.loads((MD / 'big_graph_k3/metadata.json').read_text())['median_train'],
            'sha256': {'holdout_graphs.pt': sha(HOLD / 'graphs.pt'), 'family_references.faa': sha(TRAIN_IN / 'family_references.faa'),
                       'big_graph.pt': sha(MD / 'big_graph_k3/big_graph.pt'), 'locus_all.npz': sha(MD / 'locus_all.npz'),
                       'code': sha(__file__)}}
    (a.output / 'metadata.json').write_text(json.dumps(meta, indent=2)+'\n')
    print(json.dumps({k: meta[k] for k in ('test_isolates', 'median_test', 'median_train_big_graph')}, indent=1))


if __name__ == '__main__':
    main()
