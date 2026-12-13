"""Checks for the shared-graph G1 (CPU, synthetic): python mic_gnn/multidrug/test_big_graph.py"""
import sys, torch
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from big_model import BigGraphModel
from train_big import compact, make_batch, pm_hosts
from build_big_graph import isolate_graph
import numpy as np

F = 10   # families 0..9 (0 = not assigned), point-mutation ids 10..12


def synthetic():
    torch.manual_seed(0)
    # isolate A: 6 proteins, families [3,3,5,0,7,9]; isolate B: 4 proteins, families [5,7,7,2]
    fams = {'A': [3, 3, 5, 0, 7, 9], 'B': [5, 7, 7, 2]}
    graphs, data_graphs = {}, {}
    for s, f in fams.items():
        n = len(f); pn = torch.tensor(f)
        nodes = torch.unique(pn[pn > 0]); inv = {int(x): i for i, x in enumerate(nodes)}
        protein_node = torch.tensor([inv.get(int(x), -1) for x in f])
        copies = torch.bincount(protein_node[protein_node >= 0], minlength=len(nodes)).float()
        # chain edges between consecutive distinct nodes (both directions)
        e = [(i, i+1) for i in range(len(nodes)-1)]; ei = torch.tensor(e + [(j, i) for i, j in e]).T
        graphs[s] = {'node_family': nodes, 'protein_node': protein_node, 'copies': copies, 'flags': torch.rand(len(nodes), 3),
                     'edge_index': ei, 'edge_attr': torch.rand(ei.shape[1], 5), 'pm': torch.tensor([10, 12] if s == 'A' else [11])}
        data_graphs[s] = {'variant': torch.arange(n), 'seq': torch.arange(n), 'quality': torch.rand(n, 2),
                          'family': pn, 'allele': torch.zeros(n, dtype=torch.long)}
    data = {'graphs': data_graphs, 'variants': torch.randn(6, 5), 'embeddings': torch.randn(6, 128),
            'labels': {s: {'kind': torch.zeros(4, dtype=torch.long), 'lo': torch.zeros(4), 'hi': torch.zeros(4), 'mask': torch.ones(4, dtype=torch.bool)} for s in fams}}
    big = {'graphs': graphs, 'n_families': F, 'node_names': [str(i) for i in range(13)], 'flag_names': ['a', 'b', 'c']}
    return data, big


def model(mode):
    return BigGraphModel(F, 2, 5, 2, 3, 3, torch.eye(4), torch.zeros(4), width=16, context=mode, heads=4).eval()


def test_mask_keeps_only_vocab_nodes_edges_and_proteins():
    data, big = synthetic()
    comp = compact(big, data, ['A', 'B'], {3, 7, 11, 12})
    A = comp['A']
    assert A['copies'].tolist() == [2., 1.]                       # families 3 (2 copies) and 7
    assert A['prot'].tolist() == [0, 1, 4]                         # proteins of families 3, 3, 7
    assert A['pm'].tolist() == [12 - F]                            # pm 10 not in vocab
    assert (A['edge_pairs'] != 5).all() and (A['edge_pairs'] != 9).all()
    B = comp['B']; assert B['copies'].tolist() == [2.] and B['edge_index'].shape[1] == 0 and B['pm'].tolist() == [11 - F]


def test_merge_is_mean_of_copies():
    data, big = synthetic(); comp = compact(big, data, ['A', 'B'], set(range(1, 13)))
    m = model('real'); b, _ = make_batch(['A'], data, comp, 'cpu')
    h = m.encoder(torch.cat((b['variant'], b['seq'], b['quality'], m.family_embedding(b['family']), m.allele_embedding(b['allele'])), 1))
    x = m.node_vectors(b)
    want = h[[0, 1]].mean(0) + m.copies_proj(torch.log1p(torch.tensor([2.])))
    torch.testing.assert_close(x[0], want)


def test_shuffle_is_permutation_within_isolate_and_keeps_pm():
    data, big = synthetic(); comp = compact(big, data, ['A', 'B'], set(range(1, 13)))
    b, _ = make_batch(['A', 'B'], data, comp, 'cpu', torch.Generator().manual_seed(1))
    nfam = len(b['fam_copies']); perm = b['perm']
    assert sorted(perm.tolist()) == list(range(len(perm)))
    assert perm[nfam:].tolist() == list(range(nfam, len(perm)))     # pm nodes fixed
    ns = b['node_sample']; assert (ns[perm] == ns).all()             # never across isolates


def test_noedges_ignores_edges_real_uses_them():
    data, big = synthetic(); comp = compact(big, data, ['A', 'B'], set(range(1, 13)))
    b, _ = make_batch(['A', 'B'], data, comp, 'cpu')
    other = dict(b, edge_attr=b['edge_attr'] + 1)
    real, noe = model('real'), model('no_edges'); noe.load_state_dict(real.state_dict())
    torch.testing.assert_close(noe(b)[0], noe(other)[0])
    with torch.no_grad():
        real.ctx_gate.bias.fill_(3.)                                    # open the gate so the context matters
    assert not torch.allclose(real(b)[0], real(other)[0])


def test_attention_sums_to_one_and_shapes():
    data, big = synthetic(); comp = compact(big, data, ['A', 'B'], set(range(1, 13)))
    b, _ = make_batch(['A', 'B'], data, comp, 'cpu')
    mu, sigma, a = model('real')(b, return_attention=True)
    assert mu.shape == sigma.shape == (2, 4) and (sigma > 0).all()
    s = torch.zeros(2, 4).index_add_(0, b['node_sample'], a)
    torch.testing.assert_close(s, torch.ones(2, 4))


def test_builder_merges_copies_and_drops_family0():
    fam = np.array([3, 3, 0, 5])
    k3 = {'edge_index': torch.tensor([[0, 1, 1, 2, 2, 3, 0, 3], [1, 0, 2, 1, 3, 2, 3, 0]]), 'edge_attr': torch.rand(8, 4)}
    v2 = {'nodes': torch.tensor([0, 3]), 'node_feat': torch.tensor([[0, 0, 1., 0], [0, 0, 0, 1.]])}
    import build_big_graph
    build_big_graph.point_calls = lambda sid: set()
    g = isolate_graph(fam, k3, v2, [2, 3], {}, 'x')
    assert g['node_family'].tolist() == [3, 5] and g['copies'].tolist() == [2., 1.]
    assert g['protein_node'].tolist() == [0, 0, -1, 1]
    assert g['edge_index'].shape[1] == 2                               # 3-3 copy edge and family-0 edges dropped; 3<->5 kept
    assert g['flags'].tolist() == [[1., 0.], [0., 1.]]


def synthetic_pm():
    """A1: pm 10 = gyrA_a, 11 = parC_b, 12 = parC_c. Hosts: A 10 -> protein 0 (family 3), 12 -> protein 4 (family 7);
    B 11 -> protein 0 (family 5)."""
    data, big = synthetic()
    big['node_names'] = [str(i) for i in range(10)] + ['pm:gyrA_a', 'pm:parC_b', 'pm:parC_c']
    pmh = {'graphs': {'A': {'pm': torch.tensor([10, 12]), 'host_protein': torch.tensor([0, 4])},
                      'B': {'pm': torch.tensor([11]), 'host_protein': torch.tensor([0])}}}
    canon, perm = pm_hosts(big, pmh, ['A', 'B'])
    comp = compact(big, data, ['A', 'B'], set(range(1, 13)), 'cpu', pmh, canon, perm)
    for c in comp.values():
        c['edge_unseen'] = torch.zeros(c['edge_index'].shape[1], dtype=torch.bool)
    return data, big, comp, canon, perm


def test_pm_hosts_from_train_and_permutation_moves_every_gene():
    _, _, _, canon, perm = synthetic_pm()
    assert canon == {'gyrA': 3, 'parC': 7} and perm == {'gyrA': 'parC', 'parC': 'gyrA'}


def test_pm_edges_index_after_batching():
    data, big, comp, _, _ = synthetic_pm()
    b, _ = make_batch(['A', 'B'], data, comp, 'cpu', pm_mode='host')
    # family nodes: A [3,5,7,9] -> 0..3, B [2,5,7] -> 4..6; pm nodes: A 10, 12 -> 7, 8; B 11 -> 9
    e = b['pm_edges']; n = e.shape[1] // 2
    assert sorted(zip(e[0, :n].tolist(), e[1, :n].tolist())) == [(7, 0), (8, 2), (9, 5)]
    assert torch.equal(e[:, n:], e[:, :n].flip(0))                       # reverse direction, own type
    assert b['pm_types'][:n].eq(6).all() and b['pm_types'][n:].eq(7).all()
    assert b['pm_id'].tolist() == [0, 2, 1]
    p, _ = make_batch(['A', 'B'], data, comp, 'cpu', pm_mode='permuted')
    q = p['pm_edges']; m = q.shape[1] // 2
    assert sorted(zip(q[0, :m].tolist(), q[1, :m].tolist())) == [(7, 2), (8, 0)]   # B has no family 3: unlinked
    nb, _ = make_batch(['A', 'B'], data, comp, 'cpu', pm_mode='none')
    assert nb['pm_edges'].shape[1] == 0 and nb['pm_host'].tolist() == [0, 2, 5]


def test_edge_types_from_rank_and_strand():
    data, big, comp, _, _ = synthetic_pm()
    b, _ = make_batch(['A'], data, comp, 'cpu')
    a = torch.cat([comp['A']['edge_attr']])
    want = (torch.round(a[:, 0]*3).long().clamp(1, 3)-1)*2 + (a[:, 2] > .5).long()
    assert torch.equal(b['edge_type'], want) and b['edge_type'].max() < 6


def a1_model(mode='real', **kw):
    return BigGraphModel(F, 2, 5, 2, 3, 3, torch.eye(4), torch.zeros(4), width=16, context=mode, heads=4, **kw).eval()


def test_pm_edges_change_output_and_noedges_ignores_them():
    data, big, comp, _, _ = synthetic_pm()
    host, _ = make_batch(['A', 'B'], data, comp, 'cpu', pm_mode='host')
    none, _ = make_batch(['A', 'B'], data, comp, 'cpu', pm_mode='none')
    m = a1_model(edge_types=True, pm_edges='host')
    with torch.no_grad():
        m.ctx_gate.bias.fill_(3.)
    assert not torch.allclose(m(host)[0], m(none)[0])
    n = a1_model('no_edges', edge_types=True, pm_edges='host'); n.load_state_dict(m.state_dict())
    torch.testing.assert_close(n(host)[0], n(none)[0])


def test_pm_flag_adds_to_host_node_only():
    data, big, comp, _, _ = synthetic_pm()
    b, _ = make_batch(['A', 'B'], data, comp, 'cpu')
    m = a1_model(pm_flag=True)
    x0 = m.node_vectors(b)
    with torch.no_grad():
        m.pm_flag_embedding.weight.fill_(1.)
    d = (m.node_vectors(b) - x0).abs().sum(1)
    assert torch.nonzero(d > 0).squeeze(1).tolist() == [0, 2, 5]


def test_all_new_options_off_is_old_model():
    m = a1_model(); assert not m.typed and type(m.layers[0]).__name__ == 'GatedLayer'
    assert sum(p.numel() for p in m.parameters()) == sum(p.numel() for p in model('real').parameters())


def gate_model(init, penalty=0., seed=0):
    torch.manual_seed(seed)
    return a1_model(node_gate='prior', gate_init=init, gate_group=torch.tensor([0, 0, 1, 1]), gate_penalty=penalty)


def test_node_gid_is_global_id_in_node_order():
    data, big = synthetic(); comp = compact(big, data, ['A', 'B'], set(range(1, 13)))
    b, _ = make_batch(['A', 'B'], data, comp, 'cpu')
    assert b['node_gid'].tolist() == [3, 5, 7, 9, 2, 5, 7, 10, 12, 11]


def test_open_gate_is_old_model_closed_gate_drops_node_per_group():
    data, big = synthetic(); comp = compact(big, data, ['A', 'B'], set(range(1, 13)))
    b, _ = make_batch(['A', 'B'], data, comp, 'cpu')
    torch.manual_seed(0); old = a1_model()
    m = gate_model(torch.full((14, 2), 30.))
    torch.testing.assert_close(m(b)[0], old(b)[0])
    init = torch.full((14, 2), 30.); init[7, 1] = -30.                          # close family 7 for drug group 1 only
    _, _, a = gate_model(init)(b, return_attention=True)
    n7 = b['node_gid'] == 7
    assert (a[n7][:, 2:] < 1e-9).all() and (a[n7][:, :2] > 1e-6).all()


def test_gate_penalty_is_mean_opening_in_training_only():
    data, big = synthetic(); comp = compact(big, data, ['A', 'B'], set(range(1, 13)))
    b, _ = make_batch(['A', 'B'], data, comp, 'cpu')
    m = gate_model(torch.zeros(14, 2), penalty=.1)
    m.eval(); m(b); assert m.aux_loss is None
    m.train(); m(b); torch.testing.assert_close(m.aux_loss, torch.tensor(.05))


def test_gate_inits_tiers_and_permutation_inside_vocab():
    from train_big import gate_inits
    tier = np.array([0, 2, 2, 1, 0, 0, 0]); vocab = {1, 2, 3, 4}
    g = gate_inits(tier, vocab, 0)
    torch.testing.assert_close(torch.sigmoid(g['prior']), torch.tensor([.05, .95, .95, .3, .05, .05, .05]))
    ids = sorted(vocab)
    assert sorted(g['perm'][ids].tolist()) == sorted(g['prior'][ids].tolist())
    assert torch.equal(g['perm'][[0, 5, 6]], g['prior'][[0, 5, 6]])


def test_fixed_gate_is_buffer_and_masked_drug_ignores_closed_nodes():
    data, big = synthetic(); comp = compact(big, data, ['A', 'B'], set(range(1, 13)))
    b, _ = make_batch(['A', 'B'], data, comp, 'cpu')
    init = torch.full((14, 4), 30.); init[[3, 9, 2], 0] = -30.          # drug 0 sees only families 5, 7 and pm nodes
    torch.manual_seed(0)
    m = a1_model(node_gate='mask_bio', gate_init=init, gate_group=torch.arange(4), gate_fixed=True)
    assert 'gate_logit' not in dict(m.named_parameters()) and 'gate_logit' in dict(m.named_buffers())
    _, _, a = m(b, return_attention=True)
    closed = torch.isin(b['node_gid'], torch.tensor([3, 9, 2]))
    assert (a[closed][:, 0] < 1e-9).all() and (a[closed][:, 1:] > 1e-6).all()


def test_per_drug_gate_starts_as_group_gate_and_l2_penalty():
    data, big = synthetic(); comp = compact(big, data, ['A', 'B'], set(range(1, 13)))
    b, _ = make_batch(['A', 'B'], data, comp, 'cpu')
    init = torch.randn(14, 2); grp = torch.tensor([0, 0, 1, 1])
    g = gate_model(init); torch.manual_seed(0)
    h = a1_model(node_gate='prior', gate_init=init, gate_group=grp, gate_drug=True, gate_l2=1.)
    h.load_state_dict({**g.state_dict(), 'gate_delta': torch.zeros(14, 4)})
    torch.testing.assert_close(h(b)[0], g(b)[0])
    with torch.no_grad():
        h.gate_delta.fill_(2.)
    h.train(); h(b); torch.testing.assert_close(h.aux_loss, torch.tensor(4.))
    assert not torch.allclose(h.eval()(b)[0], g(b)[0])


def test_mask_drugs_bio_and_random_split_sizes():
    from train_big import mask_drugs, MASK_T1_DRUGS
    drugs = [f'd{i}' for i in range(14)] + list(MASK_T1_DRUGS)
    assert mask_drugs('mask_bio', drugs) == set(MASK_T1_DRUGS)
    rs = [mask_drugs(f'mask_r{r}', drugs) for r in range(3)]
    assert all(len(x) == 6 and x <= set(drugs) for x in rs) and len({frozenset(x) for x in rs}) == 3
    assert mask_drugs('mask_r1', drugs) == rs[1]


def test_neighbour_bag_uses_neighbour_identity_not_edge_values_and_perm_changes_it():
    data, big = synthetic(); comp = compact(big, data, ['A', 'B'], set(range(1, 13)))
    b, _ = make_batch(['A', 'B'], data, comp, 'cpu')
    kw = dict(width=16, context='no_edges', heads=4)
    m = BigGraphModel(F, 2, 5, 2, 3, 3, torch.eye(4), torch.zeros(4), nbr_bag='real', **kw).eval()
    # bag = mean of the neighbours' [family embedding, flags]; node 0 of isolate A has the single neighbour node 1
    nf = len(b['fam_copies']); x = m.node_vectors(b)
    fam = b['family'].new_zeros(nf).index_copy_(0, b['protein_node'], b['family'])
    feat = torch.cat((m.family_embedding(fam), b['node_flags'][:nf]), 1)
    u = m.bag_vectors(x, b)
    torch.testing.assert_close(u[0], x[0] + m.bag_proj(feat[1]))
    pm = nf                                                                   # first pm node: no edges, bag 0
    torch.testing.assert_close(u[pm], x[pm] + m.bag_proj(torch.zeros(feat.shape[1])))
    torch.testing.assert_close(m(dict(b, edge_attr=b['edge_attr'] + 1))[0], m(b)[0])      # edge values are ignored
    mp = BigGraphModel(F, 2, 5, 2, 3, 3, torch.eye(4), torch.zeros(4), nbr_bag='perm', **kw).eval(); mp.load_state_dict(m.state_dict())
    assert not torch.allclose(mp(b)[0], m(b)[0])                              # wrong neighbours change the output
    off = BigGraphModel(F, 2, 5, 2, 3, 3, torch.eye(4), torch.zeros(4), **kw).eval()
    assert 'bag_proj.weight' not in off.state_dict()


if __name__ == '__main__':
    for name, f in list(globals().items()):
        if name.startswith('test_'):
            f(); print('ok', name)
