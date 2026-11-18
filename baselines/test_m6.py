import math
import unittest

import torch

from run_m6 import GatedLayer, M6, pack, normal_mic_nll, sequence_features, read_faa
import tempfile
from pathlib import Path


class M6Tests(unittest.TestCase):
    def setUp(self):
        torch.manual_seed(7)
        torch.set_num_threads(2)

    def graph(self,n):
        return {'x':torch.randn(n,320),'ids':torch.ones(n,dtype=torch.long),
                'edge_index':torch.tensor([[0,1],[1,0]]) if n>1 else torch.empty(2,0,dtype=torch.long),
                'scores':torch.ones(2,8)*.8 if n>1 else torch.empty(0,8),
                'vector':torch.tensor([1.,0.,1.])}

    def test_sequence_composition_and_fasta(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/'proteins.faa'
            path.write_text('>p1 description\nAC\nAX*\n>p2\nGG\n')
            sequences = read_faa(path)
        self.assertEqual(sequences,{'p1':'ACAX','p2':'GG'})
        values = sequence_features(sequences['p1'])
        self.assertEqual(len(values),22)
        self.assertAlmostEqual(values[0].item(),.5)
        self.assertAlmostEqual(values[1].item(),.25)
        self.assertAlmostEqual(values[-1].item(),.25)
        self.assertAlmostEqual(values[-2].item(),math.log(5),places=6)
        self.assertAlmostEqual(values[:20].sum().item()+values[-1].item(),1.)
        with self.assertRaises(ValueError): sequence_features('')
        g = self.graph(2); g['x'] = values.repeat(2,1)
        model = M6(2,3,width=8,node_dim=22)
        mu,sigma = model(pack([g],'cpu'))
        self.assertTrue(torch.isfinite(mu).all() and (sigma>.1).all())
        (mu.sum()+sigma.sum()).backward()

    def test_symmetric_state_dependent_gate_and_gradient(self):
        layer = GatedLayer(8)
        h = torch.randn(2,8,requires_grad=True)
        edges = torch.tensor([[0,1],[1,0]])
        scores = torch.ones(2,8)*.8
        weights = layer.weights(h,edges,scores)
        torch.testing.assert_close(weights[0],weights[1])
        self.assertTrue((weights>0).all() and (weights<.8).all())
        changed = layer.weights(h+torch.randn_like(h),edges,scores)
        self.assertFalse(torch.allclose(weights,changed))
        layer(h,edges,scores).square().sum().backward()
        self.assertTrue(torch.isfinite(h.grad).all())
        self.assertGreater(sum(p.grad.abs().sum().item() for p in layer.gate.parameters()),0)

    def test_no_edges_ignores_topology_and_preserves_node_features(self):
        model = M6(2,3,width=8,graph_mode='no_edges').eval()
        graph = self.graph(2)
        without = dict(graph, edge_index=graph['edge_index'][:, :0], scores=graph['scores'][:0])
        changed = dict(graph, x=graph['x']+2)
        with torch.no_grad():
            original = model(pack([graph],'cpu'))
            for a,b in zip(original,model(pack([without],'cpu'))):
                torch.testing.assert_close(a,b)
            self.assertFalse(torch.allclose(original[0],model(pack([changed],'cpu'))[0]))

    def test_batching_empty_isolated_and_node_permutation(self):
        model = M6(2,3,width=8).eval()
        graphs = [self.graph(2),self.graph(1),self.graph(0)]
        with torch.no_grad():
            together = model(pack(graphs,'cpu'))
            for i,g in enumerate(graphs):
                alone = model(pack([g],'cpu'))
                for a,b in zip(together,alone):
                    torch.testing.assert_close(a[i],b[0])
            g = graphs[0]; permuted = dict(g)
            permuted['x'] = g['x'].flip(0); permuted['ids'] = g['ids'].flip(0)
            permuted['edge_index'] = 1-g['edge_index']
            for a,b in zip(model(pack([g],'cpu')),model(pack([permuted],'cpu'))):
                torch.testing.assert_close(a,b)

    def test_censoring_likelihood_and_gradients(self):
        mu = torch.zeros(4,requires_grad=True)
        sigma = torch.ones(4,requires_grad=True)
        loss = normal_mic_nll(mu,sigma,torch.arange(4),
                              torch.tensor([0.,-torch.inf,0.,-1.]),
                              torch.tensor([0.,0.,torch.inf,1.]))
        expected = torch.tensor([.5*math.log(2*math.pi),math.log(2),math.log(2),
                                 -math.log(math.erf(1/math.sqrt(2)))])
        torch.testing.assert_close(loss,expected)
        loss.sum().backward()
        self.assertTrue(torch.isfinite(mu.grad).all() and torch.isfinite(sigma.grad).all())


if __name__=='__main__':
    unittest.main()
