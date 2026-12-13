import unittest

import numpy as np
import torch

from features import event_features, variant_features, project_edges, VARIANT_DIM
from sequence import SequenceCNN, encode_sequence, tokenize
from train import ProteinModel, select_graph, make_batch


class SharedEncoderTests(unittest.TestCase):
    def setUp(self):
        torch.manual_seed(12)
        torch.set_num_threads(2)

    def test_synonymous_event_and_unknown_reference(self):
        known, events = variant_features(1, 'MAF', 'ATGGCCTTT', 'MAF', 'ATGGCTTTT')
        self.assertIn(('NT_SNV', 6, 0, 'T', 'C'), events)
        identical, no_events = variant_features(1, 'MAF', 'ATGGCTTTT', 'MAF', 'ATGGCTTTT')
        self.assertEqual(no_events, ())
        self.assertFalse(np.array_equal(known, identical))
        unknown, events = variant_features(0, 'MAF', 'ATGGCCTTT')
        self.assertEqual(unknown[1], 0)
        self.assertEqual(unknown[3], 0)
        self.assertEqual(events, ())
        self.assertEqual(known.shape, (VARIANT_DIM,))

    def test_hash_has_family_and_position_and_weak_alignment_is_unknown(self):
        a = event_features(1, [('AA_SUB', 2, 0, 'A', 'C')], 10)
        b = event_features(1, [('AA_SUB', 8, 0, 'A', 'C')], 10)
        c = event_features(2, [('AA_SUB', 2, 0, 'A', 'C')], 10)
        self.assertFalse(np.array_equal(a, b))
        self.assertFalse(np.array_equal(a, c))
        weak, events = variant_features(1, 'WWWWWW', '', 'MACDEF', '')
        self.assertEqual(weak[1], 1)
        self.assertEqual(weak[3], 0)
        self.assertEqual(events, ())

    def test_projection_preserves_copies_without_adding_unmapped_edges(self):
        scores = {k: '800' for k in ['combined_score', 'experimental', 'database', 'textmining',
                                    'coexpression', 'neighborhood', 'fusion', 'cooccurence']}
        edges, values = project_edges([['A'], ['A'], ['B'], []], [{**scores, 'protein1': 'A', 'protein2': 'B'}])
        self.assertEqual(set(map(tuple, edges.T.tolist())), {(0, 2), (2, 0), (1, 2), (2, 1)})
        self.assertEqual(values.shape, (4, 8))

    def test_cnn_reads_order_and_chunk_covers_all_residues(self):
        model = SequenceCNN().eval()
        seq = 'MACDEFGHIKLMNPQRSTVWYACDEFGHIK'
        full = encode_sequence(model, seq, 'cpu', chunk=1000)
        chunked = encode_sequence(model, seq, 'cpu', chunk=5)
        torch.testing.assert_close(full, chunked, atol=1e-6, rtol=1e-5)
        self.assertFalse(torch.allclose(full, encode_sequence(model, ''.join(reversed(seq)), 'cpu')))
        # Padding batch companions must not alter a short protein embedding.
        tok = tokenize(seq)
        padded = torch.zeros(2, len(tok)+20, dtype=torch.long)
        padded[0, :len(tok)] = tok
        padded[1] = 1
        with torch.no_grad():
            torch.testing.assert_close(model.residues(tok[None])[0], model.residues(padded)[0, :, :len(tok)])

    def graph(self, n=3):
        return {'variant': torch.arange(n, dtype=torch.int32), 'seq': torch.arange(n, dtype=torch.int32),
                'quality': torch.zeros(n, 12), 'family': torch.ones(n, dtype=torch.int32),
                'allele': torch.zeros(n, dtype=torch.int32), 'mapping': torch.tensor([0, 0, 2][:n]),
                'edge_index': torch.tensor([[0, 1], [1, 0]]) if n else torch.empty(2, 0, dtype=torch.long),
                'scores': torch.ones(2, 8)*.8 if n else torch.empty(0, 8), 'split': 'train'}

    def test_batch_empty_and_topology_ablation(self):
        graphs = {'a': self.graph(), 'empty': self.graph(0)}
        variants, seq = torch.randn(3, VARIANT_DIM), torch.randn(3, 128)
        model = ProteinModel(2, 2, VARIANT_DIM, 12, width=8).eval()
        batch = make_batch(['a', 'empty'], graphs, variants, seq, 'cpu')
        result = model(batch)
        single = model(make_batch(['a'], graphs, variants, seq, 'cpu'))
        for a, b in zip(result, single):
            torch.testing.assert_close(a[0], b[0])
        changed = list(batch); changed[7] = changed[7][:, :0]; changed[8] = changed[8][:0]
        for a, b in zip(result, model(tuple(changed))):
            torch.testing.assert_close(a, b)
        # GNN uses edges and has a nonzero gradient through the gate.
        gnn = ProteinModel(2, 2, VARIANT_DIM, 12, width=8, gnn=True).eval()
        gnn.load_state_dict(model.state_dict())
        self.assertFalse(torch.allclose(gnn(batch)[0], gnn(tuple(changed))[0]))
        sum(t.sum() for t in gnn(batch)).backward()
        self.assertGreater(sum(p.grad.abs().sum().item() for p in gnn.layers[0].gate.parameters()), 0)
        selected = select_graph(graphs['a'], False)
        self.assertEqual(len(selected['family']), 2)
        self.assertEqual(selected['edge_index'].shape, (2, 2))

    def test_sequence_channel_ablation_and_unknown_protein_retained(self):
        graphs = {'a': self.graph()}
        variants, seq = torch.randn(3, VARIANT_DIM), torch.randn(3, 128)
        model = ProteinModel(2, 2, VARIANT_DIM, 12, width=8, sequence=False).eval()
        batch = make_batch(['a'], graphs, variants, seq, 'cpu')
        changed = list(batch); changed[1] = changed[1]+10
        for a, b in zip(model(batch), model(tuple(changed))):
            torch.testing.assert_close(a, b)
        model.use_sequence = True
        self.assertFalse(torch.allclose(model(batch)[0], model(tuple(changed))[0]))


if __name__ == '__main__':
    unittest.main()
