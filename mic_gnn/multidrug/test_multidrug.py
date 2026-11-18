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


SNAPSHOT = Path(__file__).resolve().parent / 'code_snapshots/2026-11-12_before_point_mutations'


def _snapshot_model_class():
    import importlib.util
    spec = importlib.util.spec_from_file_location('model_before_point', SNAPSHOT / 'model.py')
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    return mod.MultiDrugModel


def test_point_dim_zero_matches_code_before_option():
    """Reproducibility of old runs: with point_dim=0 the new code builds bit-identical initial weights and outputs."""
    Old = _snapshot_model_class(); base, ctx = synthetic()
    for kw in ({'pooling': 'attn', 'context': 'set_only'}, {'pooling': 'attn', 'context': 'real', 'fusion': 'gated', 'ctx_alpha': .2},
               {'pooling': 'meanmax', 'context': 'real'}, {'pooling': 'attn', 'context': 'set_only', 'drug_graph': 'learned'}):
        torch.manual_seed(7); old = Old(10, 5, 5, 3, 4, torch.eye(6), torch.arange(6.), width=16, heads=4, **kw).eval()
        torch.manual_seed(7); new = MultiDrugModel(10, 5, 5, 3, 4, torch.eye(6), torch.arange(6.), width=16, heads=4, **kw).eval()
        so, sn = old.state_dict(), new.state_dict()
        assert list(so) == list(sn) and all(torch.equal(so[k], sn[k]) for k in so)
        torch.testing.assert_close(new(base, dict(ctx, point=torch.ones(2, 3)))[0], old(base, ctx)[0], rtol=0, atol=0)


def test_point_proj_created_last_and_used():
    base, ctx = synthetic()
    torch.manual_seed(7); off = MultiDrugModel(10, 5, 5, 3, 4, torch.eye(6), torch.arange(6.), width=16, context='set_only').eval()
    torch.manual_seed(7); on = MultiDrugModel(10, 5, 5, 3, 4, torch.eye(6), torch.arange(6.), width=16, context='set_only', point_dim=3).eval()
    so, sn = off.state_dict(), on.state_dict()
    assert all(torch.equal(so[k], sn[k]) for k in so) and set(sn) - set(so) == {'point_proj.0.weight', 'point_proj.0.bias'}
    a = on(base, dict(ctx, point=torch.tensor([[1., 0, 0], [0, 1, 1]])))[0]
    b = on(base, dict(ctx, point=torch.tensor([[0., 1, 1], [1, 0, 0]])))[0]
    assert not torch.allclose(a, b)



def test_dual_fusion_v1_design():
    """fusion='dual' (G1 v1): set branch untouched, separate context branch; set_only gives a zero graph vector;
    real edges change the output; existing configs are unaffected (checked by test_point_dim_zero_matches_code_before_option)."""
    base, ctx = synthetic(); D = 6
    outs = {}
    for context in ('set_only', 'no_edges', 'shuffled', 'real'):
        m = MultiDrugModel(10, 5, 5, 3, 4, torch.eye(D), torch.arange(float(D)), width=16, pooling='meanmax', context=context,
                           fusion='dual').eval()
        mu, sigma = m(base, ctx)
        assert mu.shape == sigma.shape and (sigma > 0).all()
        u = m.protein_vectors(base, ctx)
        variant, seq, quality, family, allele = base[:5]
        h = m.encoder(torch.cat((variant, seq, quality, m.family_embedding(family), m.allele_embedding(allele)), 1))
        assert torch.allclose(u, h)
        torch.manual_seed(1); outs[context] = m
    g = outs['real'].graph_branch(h, base, ctx); assert g.shape == (2, 16) and g.abs().sum() > 0
    assert outs['set_only'].graph_branch(h, base, ctx).abs().sum() == 0
    r = outs['real']; ne = MultiDrugModel(10, 5, 5, 3, 4, torch.eye(D), torch.arange(float(D)), width=16, pooling='meanmax', context='no_edges', fusion='dual').eval()
    ne.load_state_dict(r.state_dict())
    assert not torch.allclose(r(base, ctx)[0], ne(base, ctx)[0])       # message passing matters
    try:
        MultiDrugModel(10, 5, 5, 3, 4, torch.eye(D), torch.arange(float(D)), width=16, pooling='attn', context='real', fusion='dual')
        raise AssertionError('attn + dual should be rejected')
    except ValueError:
        pass


if __name__ == '__main__':
    for k, v in list(globals().items()):
        if k.startswith('test_'): v(); print('ok', k)
