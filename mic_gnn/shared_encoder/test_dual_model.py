import unittest
import torch
from dual_model import DualProteinModel
from train import make_batch
import test_shared_encoder
from features import VARIANT_DIM


class DualModelTests(unittest.TestCase):
    def setUp(self):
        torch.manual_seed(42)
        torch.set_num_threads(2)
        helper = test_shared_encoder.SharedEncoderTests()
        self.graphs = {'a': helper.graph(), 'empty': helper.graph(0)}
        self.batch = make_batch(['a', 'empty'], self.graphs, torch.randn(3, VARIANT_DIM), torch.randn(3, 128), 'cpu')

    def model(self, mode):
        return DualProteinModel(2, 2, VARIANT_DIM, 12, width=8, mode=mode).eval()

    def test_empty_graph_and_batch_independence(self):
        for mode in 'ABCD':
            model = self.model(mode)
            output = model(self.batch)
            self.assertTrue(all(torch.isfinite(x).all() for x in output))
            single = make_batch(['a'], self.graphs, torch.randn(3, VARIANT_DIM), torch.randn(3, 128), 'cpu')
            # The same feature rows as the original batch.
            single = (self.batch[0][:3], self.batch[1][:3], *single[2:])
            for x, y in zip(output, model(single)):
                torch.testing.assert_close(x[0], y[0])

    def test_mapping_does_not_change_set_only(self):
        model = self.model('A')
        modified = list(self.batch)
        modified[5] = torch.full_like(modified[5], 2)
        for x, y in zip(model(self.batch), model(tuple(modified))):
            torch.testing.assert_close(x, y)

    def test_edges_affect_only_enabled_graph_branch(self):
        c, d = self.model('C'), self.model('D')
        d.load_state_dict(c.state_dict())
        no_edges = list(self.batch)
        no_edges[7], no_edges[8] = no_edges[7][:, :0], no_edges[8][:0]
        for x, y in zip(c(self.batch), d(tuple(no_edges))):
            torch.testing.assert_close(x, y)
        self.assertFalse(torch.allclose(d(self.batch)[0], d(tuple(no_edges))[0]))
        sum(x.sum() for x in d(self.batch)).backward()
        self.assertGreater(sum(p.grad.abs().sum().item() for p in d.layers[0].gate.parameters()), 0)

    def test_unmapped_only_goes_through_set(self):
        batch = list(self.batch)
        changed = list(batch)
        changed[1] = changed[1].clone()
        changed[1][2] += 50
        b = self.model('B')
        for x, y in zip(b(tuple(batch)), b(tuple(changed))):
            torch.testing.assert_close(x, y)
        a = self.model('A')
        self.assertFalse(torch.allclose(a(tuple(batch))[0], a(tuple(changed))[0]))


if __name__ == '__main__':
    unittest.main()
