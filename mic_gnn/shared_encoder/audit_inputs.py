"""Validate real per-protein caches before training the four controlled experiments."""
import argparse
import json
from pathlib import Path

import numpy as np
import torch

from features import QUALITY_NAMES, VARIANT_DIM


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--inputs', type=Path, required=True)
    a = p.parse_args(); out = a.inputs
    torch.set_num_threads(2)
    c = torch.load(out / 'corpus.pt', weights_only=True, map_location='cpu')
    bundle = torch.load(out / 'protein_graphs.pt', weights_only=True, map_location='cpu')
    pairs, graphs = bundle['pairs'].long(), bundle['graphs']
    v = np.load(out / 'variant_features.npy', mmap_mode='r')
    assert v.shape == (len(pairs), VARIANT_DIM)
    assert set(graphs) == set(c['splits'])
    assert set(c['splits'].values()) == {'train', 'validation'}
    train_pairs, totals, n_edges = set(), {'train': 0, 'validation': 0}, 0
    for sid, g in graphs.items():
        source = torch.load(out / 'samples' / (sid+'.pt'), weights_only=True, map_location='cpu')
        n = len(g['family'])
        assert n == len(source['protein_ids']) == len(set(source['protein_ids']))
        for k in ('seq', 'allele', 'mapping'):
            assert torch.equal(g[k], source[k]), (sid, k)
        assert g['quality'].shape == (n, len(QUALITY_NAMES))
        obs = pairs[g['variant'].long()]
        assert torch.equal(obs[:, 0], g['family'].long())
        assert torch.equal(obs[:, 1], source['cds'].long())
        assert torch.equal(c['cds_seq'][obs[:, 1]].long(), g['seq'].long())
        assert torch.equal(g['quality'][:, 10].bool(), c['cds_valid'][obs[:, 1]])
        assert bool((g['family'] >= 0).all()) and int(g['family'].max()) < len(c['family_names'])
        assert bool((g['allele'] >= 0).all()) and int(g['allele'].max()) < len(c['allele_names'])
        edge = g['edge_index'].long()
        if edge.numel():
            assert int(edge.min()) >= 0 and int(edge.max()) < n
            assert bool(g['mapping'][edge].eq(0).all())
        assert edge.shape[1] == len(g['scores'])
        x = np.asarray(v[g['variant'].numpy()])
        assert np.isfinite(x).all()
        np.testing.assert_array_equal(g['quality'][:, 11].numpy(), x[:, 3] == 0)
        totals[g['split']] += n; n_edges += edge.shape[1]
        if g['split'] == 'train':
            train_pairs.update(map(tuple, obs.tolist()))
    for fam, cid in c['references'].items():
        assert (int(fam), int(cid)) in train_pairs, 'non-train family reference'
    for start in range(0, len(v), 10000):
        x = np.asarray(v[start:start+10000])
        assert np.isfinite(x).all() and np.all(x[:, 0] == 1)
        assert np.all(x[x[:, 1] == 0, 3] == 0)
        assert np.all(x[x[:, 3] == 0, 18:] == 0), 'unknown alignment must not emit events'
    cnn = torch.load(out / 'sequence_cnn.pt', weights_only=True, map_location='cpu')
    assert set(cnn['train_sequence_ids']).issubset(c['train_sequences'])
    emb = np.load(out / 'sequence_embeddings.npy', mmap_mode='r')
    assert emb.shape == (len(c['sequences']), 128) and np.isfinite(emb).all()
    result = {'passed': True, 'scope': 'train/validation only', 'protein_counts': totals,
              'physical_records_preserved': True, 'no_test_inventory': True,
              'references_observed_in_train': len(c['references']), 'unique_family_cds_pairs': len(pairs),
              'all_graph_edges_have_mapped_physical_endpoints': True, 'directed_edges': n_edges,
              'unknown_alignment_emits_no_events': True, 'cnn_pretraining_train_only': True,
              'sequence_embedding_shape': list(emb.shape), 'quality_names': QUALITY_NAMES}
    (out / 'input_audit.json').write_text(json.dumps(result, indent=2)+'\n')
    # Semantic label for the existing mask includes both unseen and ambiguous allele IDs.
    meta = json.loads((out / 'features_complete.json').read_text())
    meta['quality_names'] = QUALITY_NAMES
    (out / 'features_complete.json').write_text(json.dumps(meta, indent=2)+'\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
