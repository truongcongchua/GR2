"""Shape and behaviour checks on synthetic data (CPU): python -m pytest or python test_multidrug.py"""
import sys, torch
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from model import MultiDrugModel


def synthetic(device='cpu'):
    counts = [30, 20]; n = sum(counts); torch.manual_seed(0)
    base = (torch.randn(n, 5), torch.randn(n, 128), torch.randn(n, 3), torch.randint(0, 10, (n,)), torch.randint(0, 5, (n,)), torch.zeros(n, dtype=torch.long),
            torch.cat([torch.full((c,), i) for i, c in enumerate(counts)]), None, None, 2)
    nodes = torch.tensor([1, 2, 3, 31, 32]); edge = torch.tensor([[0, 1, 1, 2, 3, 4], [1, 0, 2, 1, 4, 3]])
    ctx = {'nodes': nodes, 'node_feat': torch.rand(5, 4), 'edge_index': edge, 'edge_attr': torch.cat((torch.ones(6, 1), torch.rand(6, 4), torch.zeros(6, 3)), 1), 'perm': torch.tensor([2, 0, 1, 4, 3])}
    return base, ctx


def make(pooling, context):
    return MultiDrugModel(10, 5, 5, 3, 4, torch.eye(6), torch.arange(6.), width=16, pooling=pooling, context=context, heads=4)


def test_shapes_and_positive_sigma():
    base, ctx = synthetic()
    for pooling in ('meanmax', 'attn'):
        for context in ('set_only', 'no_edges', 'shuffled', 'real'):
            mu, sigma = make(pooling, context).eval()(base, ctx)
            assert mu.shape == sigma.shape == (2, 6) and (sigma > 0).all() and torch.isfinite(mu).all()


def test_attention_sums_to_one_per_sample_and_drug():
    base, ctx = synthetic()
    _, _, att = make('attn', 'real').eval()(base, ctx, return_attention=True)
    assert [a.shape for a in att] == [(30, 6), (20, 6)]
    for a in att:
        torch.testing.assert_close(a.sum(0), torch.ones(6))


def test_context_changes_output_but_set_only_ignores_it():
    base, ctx = synthetic()
    m = make('attn', 'real').eval(); s = make('attn', 'set_only').eval(); s.load_state_dict(m.state_dict())
    other = dict(ctx, node_feat=ctx['node_feat']+1)
    assert not torch.allclose(m(base, ctx)[0], m(base, other)[0])
    torch.testing.assert_close(s(base, ctx)[0], s(base, other)[0])


def test_drug_mean_is_offset_origin():
    base, ctx = synthetic()
    m = make('meanmax', 'real').eval()
    mu, _ = m(base, ctx)
    assert ((mu - torch.arange(6.)).abs() < 5).all()


def make_gated(context, layers=1, alpha=0.):
    return MultiDrugModel(10, 5, 5, 3, 4, torch.eye(6), torch.arange(6.), width=16, pooling='attn', context=context, heads=4,
                          fusion='gated', ctx_layers=layers, ctx_alpha=alpha)


def test_gated_fusion_keeps_own_vector_and_closed_gate_equals_set_only():
    base, ctx = synthetic()
    for layers, alpha in ((1, 0.), (2, 0.2)):
        m = make_gated('real', layers, alpha).eval(); s = make('attn', 'set_only').eval()
        s.load_state_dict({k: v for k, v in m.state_dict().items() if k in s.state_dict()}, strict=False)
        with torch.no_grad():
            m.ctx_gate.bias.fill_(-60.)        # gate closed -> u == h, identical to set_only with the same weights
        torch.testing.assert_close(m(base, ctx)[0], s(base, ctx)[0])
        with torch.no_grad():
            m.ctx_gate.bias.fill_(+60.)
        assert not torch.allclose(m(base, ctx)[0], s(base, ctx)[0])


def test_gated_modes_run_and_depth_is_respected():
    base, ctx = synthetic()
    for context in ('no_edges', 'shuffled', 'real'):
        m = make_gated(context, 1).eval(); mu, sigma = m(base, ctx)
        assert mu.shape == (2, 6) and len(m.layers) == 1 and (sigma > 0).all()


def test_drug_gcn_runs_keeps_identity_and_changes_output():
    base, ctx = synthetic()
    A = torch.eye(6); A[0, 1] = A[1, 0] = 1.
    for mode, adj in (('fixed', A), ('learned', None)):
        m = MultiDrugModel(10, 5, 5, 3, 4, torch.eye(6), torch.arange(6.), width=16, pooling='attn', context='set_only', heads=4,
                           drug_graph=mode, drug_adjacency=adj).eval()
        s = MultiDrugModel(10, 5, 5, 3, 4, torch.eye(6), torch.arange(6.), width=16, pooling='attn', context='set_only', heads=4).eval()
        s.load_state_dict({k: v for k, v in m.state_dict().items() if not k.startswith('drug_gcn')})
        mu, sigma = m(base, ctx)
        assert mu.shape == (2, 6) and (sigma > 0).all()
        assert not torch.allclose(mu, s(base, ctx)[0])
        with torch.no_grad():
            for layer in m.drug_gcn.layers:
                layer.weight.zero_(); layer.bias.zero_()
        torch.testing.assert_close(m(base, ctx)[0], s(base, ctx)[0])   # residual: zero GCN == no drug graph


def test_drug_graph_argument_checks():
    try:
        MultiDrugModel(10, 5, 5, 3, 4, torch.eye(6), torch.arange(6.), width=16, drug_graph='fixed')
    except ValueError:
        return
    raise AssertionError('fixed drug graph without adjacency must fail')


def test_expert_drug_graph_and_shuffled_control():
    import csv
    from drug_graph import drug_adjacency
    ROOT = Path(__file__).resolve().parents[2]
    drugs = [r['antibiotic_id'] for r in csv.DictReader((ROOT / 'mic_gnn/data/targets/antibiotic_catalog.tsv').open(), delimiter='\t')]
    A = drug_adjacency('class', drugs); S = drug_adjacency('class_shuffled', drugs)
    i = {d: k for k, d in enumerate(drugs)}
    assert torch.equal(A, A.T) and (A.diag() == 1).all()
    assert A[i['meropenem'], i['imipenem']] == 1 and A[i['meropenem'], i['ceftriaxone']] == .5
    assert A[i['meropenem'], i['amikacin']] == 0 and A[i['tetracycline'], i['nitrofurantoin']] == 0
    assert torch.equal(torch.sort(A.flatten()).values, torch.sort(S.flatten()).values) and not torch.equal(A, S)


if __name__ == '__main__':
    for k, v in list(globals().items()):
        if k.startswith('test_'): v(); print('ok', k)
