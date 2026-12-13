"""Train G1 on the shared ("big") graph with 5-fold Mash-group CV (20 drugs, censoring-aware NLL, macro over drugs).

Node sets (chosen on the TRAIN isolates of each fold, no labels):
  all       every family carried by >= 1 fold-train isolate (family 0 excluded) + point-mutation nodes seen in fold-train
  T1/T2/T3  union over fold-train isolates of the prior-F selections (runs/rank_prior_v2/selected_T*.pt)
  rand_T*   same point-mutation nodes as T*, plus the same NUMBER of families drawn at random from 'all' (seed fixed)
An isolate switches on the nodes of the set that it carries; edges are on when both genes are adjacent in its genome.
Edges unseen in the fold-train edge list are kept (G1 has no per-edge parameters); their share is reported.
Validation = fold k (early stopping and scoring); test is never read.

  python mic_gnn/multidrug/train_big.py --output mic_gnn/multidrug/runs/big_g1_cv5 --nodesets all --modes real --folds 0 --seeds 42
  python mic_gnn/multidrug/train_big.py --output ... --stats-only          # node/edge statistics per fold, no training
"""
import argparse, copy, csv, json, random, statistics, sys, time
from pathlib import Path
import numpy as np
import torch
from torch import nn

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(ROOT / 'mic_gnn/graph_model'))
from data import load_inputs, drug_mean_from_train
from big_model import BigGraphModel, log_normal_mass
from mic_loss import normal_mic_nll
import importlib.util
_spec = importlib.util.spec_from_file_location('multidrug_train', HERE / 'train.py')   # 'train' alone resolves to shared_encoder/train.py
_mt = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(_mt)
flat_nll, batch_loss, summarize = _mt.flat_nll, _mt.batch_loss, _mt.summarize

# Idea 10 round 1 (Kaggle screening): name -> BigGraphModel options. 'base' = the G1 grid model.
CONFIGS = {'base': {},
           'd1_lin': {'wide': 'linear'}, 'd1_mlp': {'wide': 'mlp'}, 'wide_only': {'wide': 'only'},
           'b1': {'hier': 'real'}, 'b1_perm': {'hier': 'perm'},
           'b3': {'class_bias': 'real'}, 'b1b3': {'hier': 'real', 'class_bias': 'real'},
           'd3': {'fam_drop': .3, 'drop_node': .2}, 'd3_fam': {'fam_drop': .3}, 'd3_node': {'drop_node': .2},
           'c3': {'din': True},
           # A1 (run with --pm-host-nodes so every node set holds the host-gene families; 'base' is then the A1 baseline)
           'a1_types': {'edge_types': True}, 'a1_pm': {'pm_edges': 'host'}, 'a1_full': {'edge_types': True, 'pm_edges': 'host'},
           'a1_full_permhost': {'edge_types': True, 'pm_edges': 'permuted'}, 'a1_pmflag': {'edge_types': True, 'pm_flag': True},
           # why-G1 analysis (Tai sao G1 khong tot hon.md), direction 1: set-only-A branch over all proteins + graph residual
           'hyb': {'set_branch': 'joint'}, 'setonly': {'set_branch': 'only'},
           # Idea 10 round 2 screening: combine winners, is the graph still needed next to the locus branch, merge rule,
           # training noise (EMA of weights), gated attention. 'context' overrides --modes, 'ema' is a training option.
           'd1_b1b3': {'wide': 'linear', 'hier': 'real', 'class_bias': 'real'}, 'd1_lin_noedges': {'wide': 'linear', 'context': 'no_edges'},
           'd1_poe': {'wide': 'poe'}, 'ema': {'ema': .995}, 'd1_ema': {'wide': 'linear', 'ema': .995}, 'c4': {'gated_attn': True},
           # round 3 (3 seeds): DropNode rate and DropNode combined with the D1 locus branch.
           'node1': {'drop_node': .1}, 'node3': {'drop_node': .3}, 'd1_node': {'wide': 'linear', 'drop_node': .2},
           'd1_b1b3_node': {'wide': 'linear', 'hier': 'real', 'class_bias': 'real', 'drop_node': .2},
           # Idea 9 section 7, soft prior gate (run on node set 'all'; its baseline is T1 + d3_node): gate opening starts at
           # the prior tier (T1 0.95, T3 0.3, rest 0.05), per drug group, sparsity penalty, DropNode 0.2.
           'gate': {'node_gate': 'prior', 'gate_penalty': .05, 'drop_node': .2},
           'gate_perm': {'node_gate': 'perm', 'gate_penalty': .05, 'drop_node': .2},
           'gate_nopen': {'node_gate': 'prior', 'gate_penalty': 0., 'drop_node': .2},
           'gate_hi': {'node_gate': 'prior', 'gate_penalty': .2, 'drop_node': .2},
           # Idea 9 7.3c (1): fixed per-drug mask in one model. MASK_T1_DRUGS pool over T1 only, the other 14 drugs over all
           # nodes with the fixed prior weights of 'gate'. Control: random 14/6 splits (seed 100 + r).
           'mask_bio': {'node_gate': 'mask_bio', 'gate_fixed': True, 'drop_node': .2},
           'mask_r0': {'node_gate': 'mask_r0', 'gate_fixed': True, 'drop_node': .2},
           'mask_r1': {'node_gate': 'mask_r1', 'gate_fixed': True, 'drop_node': .2},
           'mask_r2': {'node_gate': 'mask_r2', 'gate_fixed': True, 'drop_node': .2},
           # Idea 9 7.3c (2): learnable hierarchical per-(node, drug) gate, own learning rate (no weight decay) for the gate
           'gl': {'node_gate': 'prior', 'gate_drug': True, 'gate_penalty': .05, 'gate_l2': .1, 'gate_lr': .05, 'drop_node': .2},
           'gl_perm': {'node_gate': 'perm', 'gate_drug': True, 'gate_penalty': .05, 'gate_l2': .1, 'gate_lr': .05, 'drop_node': .2},
           # Idea 10 group E (20/11/2026): output distribution on G1 T1 + DropNode 0.2. 'interval' (training option) scores an
           # exact label z as the dilution interval (z-1, z] in the loss and in checkpoint selection; E1/E2 always do.
           # Compare on interval NLL (screen_report.py --metric interval --base node_int).
           'node_int': {'drop_node': .2, 'interval': True},
           'e1_disc': {'drop_node': .2, 'dist': 'disc'}, 'e2_mix': {'drop_node': .2, 'dist': 'mix2'},
           'e1_nodrop': {'dist': 'disc'},
           # V1 (Idea 10 section 0.9): absolute amino acid at AMRFinder-catalog positions (needs catalog_aa/catalog_aa.pt, built by
           # build_catalog_aa.py). abs_aa = the G1 T1 base + V1; e1_abs = e1_disc + V1 (control: e1_disc).
           'abs_aa': {'abs_aa': True}, 'e1_abs': {'drop_node': .2, 'dist': 'disc', 'abs_aa': True},
           # Idea 10 section 0.8 step 3 (F4): DropNode that never hides mechanism nodes (AMRFinder class/subclass flags, point mutations).
           # Base for comparison: e1_disc (same drop rate on all nodes). f4 keeps rate .2 on background nodes only; f4_hi .4.
           # Idea 10 A5 (22/11/2026): neighbour-bag features instead of message passing, on the e1_disc backbone (DropNode .2 + bins).
           # Controls in the same run: e1_disc (real G1 message passing), noctx (no context at all), nbr_bag_perm (wrong neighbours).
           'noctx': {'drop_node': .2, 'dist': 'disc', 'context': 'no_edges'},
           'nbr_bag': {'drop_node': .2, 'dist': 'disc', 'context': 'no_edges', 'nbr_bag': 'real'},
           'nbr_bag_perm': {'drop_node': .2, 'dist': 'disc', 'context': 'no_edges', 'nbr_bag': 'perm'},
           'f4': {'drop_node': .2, 'dist': 'disc', 'drop_protect': 'amr'}, 'f4_hi': {'drop_node': .4, 'dist': 'disc', 'drop_protect': 'amr'},
           # Idea 13 experiment 7 (2/12/2026): label-free mechanism profile as explicit input on the e1_disc backbone; needs profile_all.npz
           # (build_profile_features.py). *_perm = profiles permuted among isolates (control).
           'prof_lin': {'drop_node': .2, 'dist': 'disc', 'prof': 'lin'}, 'prof_mlp': {'drop_node': .2, 'dist': 'disc', 'prof': 'mlp'},
           'prof_lin_perm': {'drop_node': .2, 'dist': 'disc', 'prof': 'lin', 'prof_perm': True},
           'prof_mlp_perm': {'drop_node': .2, 'dist': 'disc', 'prof': 'mlp', 'prof_perm': True}}
# English names (22/11/2026): backbone + modifiers joined by '+', see docs/TU_DIEN_THUAT_NGU.md section 13. Each name is an alias of an
# old key above (same options). Old keys keep working; output folders use the name you pass, so existing run folders are untouched.
# The node set (T1, all, ...) is not part of the name: it is the folder prefix (T1_real_<name>).
NAMES = {
    'graph': 'base', 'graph+locus_linear': 'd1_lin', 'graph+locus_mlp': 'd1_mlp', 'locus_only': 'wide_only',
    'graph+drug_hier': 'b1', 'graph+drug_hier_shuffled': 'b1_perm', 'graph+class_bias': 'b3', 'graph+drug_hier+class_bias': 'b1b3',
    'graph+dropnode+famdrop': 'd3', 'graph+famdrop': 'd3_fam', 'graph+dropnode': 'd3_node', 'graph+din_attn': 'c3',
    'graph+typed_edges': 'a1_types', 'graph+pm_edges': 'a1_pm', 'graph+typed_edges+pm_edges': 'a1_full',
    'graph+typed_edges+pm_edges_shuffled': 'a1_full_permhost', 'graph+typed_edges+pm_flag': 'a1_pmflag',
    'set+graph': 'hyb', 'set': 'setonly',
    'graph+locus_linear+drug_hier+class_bias': 'd1_b1b3', 'graph_noedges+locus_linear': 'd1_lin_noedges', 'graph+locus_poe': 'd1_poe',
    'graph+ema': 'ema', 'graph+locus_linear+ema': 'd1_ema', 'graph+gated_attn': 'c4',
    'graph+dropnode_0.1': 'node1', 'graph+dropnode_0.3': 'node3', 'graph+dropnode+locus_linear': 'd1_node',
    'graph+dropnode+locus_linear+drug_hier+class_bias': 'd1_b1b3_node',
    'graph+dropnode+soft_gate': 'gate', 'graph+dropnode+soft_gate_shuffled': 'gate_perm', 'graph+dropnode+soft_gate_nopen': 'gate_nopen',
    'graph+dropnode+soft_gate_strong': 'gate_hi',
    'graph+dropnode+drug_mask_bio': 'mask_bio', 'graph+dropnode+drug_mask_rand0': 'mask_r0', 'graph+dropnode+drug_mask_rand1': 'mask_r1',
    'graph+dropnode+drug_mask_rand2': 'mask_r2',
    'graph+dropnode+drug_gate_learned': 'gl', 'graph+dropnode+drug_gate_learned_shuffled': 'gl_perm',
    'graph+dropnode+interval': 'node_int', 'graph+dropnode+bins': 'e1_disc', 'graph+catalogaa': 'abs_aa', 'graph+dropnode+bins+catalogaa': 'e1_abs', 'graph+dropnode+mix2': 'e2_mix', 'graph+bins': 'e1_nodrop',
    'graph_noctx+dropnode+bins': 'noctx', 'neighbour_bag+dropnode+bins': 'nbr_bag', 'neighbour_bag_shuffled+dropnode+bins': 'nbr_bag_perm',
    'graph+dropnode_bg': 'f4', 'graph+dropnode_bg_0.4': 'f4_hi',
    'graph+dropnode+bins+profile_linear': 'prof_lin', 'graph+dropnode+bins+profile_mlp': 'prof_mlp',
    'graph+dropnode+bins+profile_linear_shuffled': 'prof_lin_perm', 'graph+dropnode+bins+profile_mlp_shuffled': 'prof_mlp_perm'}
assert all(old in CONFIGS for old in NAMES.values()) and len(set(NAMES.values())) == len(NAMES)
for _new, _old in NAMES.items():
    CONFIGS[_new] = CONFIGS[_old]
MASK_T1_DRUGS = ('gentamicin', 'tobramycin', 'tetracycline', 'trimethoprim_sulfamethoxazole', 'ciprofloxacin', 'levofloxacin')
GATE_P = {2: .95, 1: .3, 0: .05}          # tier -> initial gate opening (2 = T1, 1 = T3 minus T1, 0 = the rest)
K_POS = 3
NODESETS = ('all', 'T1', 'T2', 'T3', 'rand_T1', 'rand_T2', 'rand_T3', 'T1mge')
MGE_FLAGS = ('mge_integrase', 'mge_transposase_IS', 'mge_recombinase', 'mge_conjugation')
MODES = {'real': 'real', 'noedges': 'no_edges', 'shuffled': 'shuffled'}
RANDOM_SEED = 0


def load_folds(path):
    return {r['sample_id']: int(r['fold']) for r in csv.DictReader((path / 'folds.tsv').open(), delimiter='\t')}


def fold_parts(data, folds, k):
    ids = [s for s in data['labels'] if s in folds]
    return {'train': sorted(s for s in ids if folds[s] != k), 'validation': sorted(s for s in ids if folds[s] == k)}


def node_set(name, train_ids, big, prior_dir):
    """Global node ids (families < F, point mutations >= F) of a node set, chosen on fold-train isolates only."""
    F = big['n_families']; Gs = big['graphs']
    fams = set(); pms = set()
    for s in train_ids:
        fams.update(Gs[s]['node_family'].tolist()); pms.update(Gs[s]['pm'].tolist())
    if name == 'all':
        return fams | pms
    if name == 'T1mge':
        # direction 3: T1 + MGE-flagged families (IS/transposase/integrase/recombinase/conjugation) adjacent (<= 3 genes,
        # same contig) to a T1 family in some fold-train isolate
        base = node_set('T1', train_ids, big, prior_dir)
        fi = [big['flag_names'].index(f) for f in MGE_FLAGS]; add = set()
        for s in train_ids:
            g = Gs[s]; fam = g['node_family'].numpy(); mge = g['flags'].numpy()[:, fi].max(1) > 0
            u, v = g['edge_index'].numpy()
            inb = np.isin(fam[u], np.fromiter(base, dtype=np.int64))
            sel = inb & mge[v]
            add.update(int(x) for x in fam[v[sel]] if x > 0)
        return base | add
    tier = name.split('_')[-1]
    sel = torch.load(prior_dir / f'selected_{tier}.pt', weights_only=True)
    chosen = set()
    for s in train_ids:
        chosen.update(sel[s].tolist())
    chosen_f = {x for x in chosen if 0 < x < F and x in fams}; chosen_pm = {x for x in chosen if x >= F and x in pms}
    if name.startswith('rand_'):
        rng = random.Random(f'{RANDOM_SEED}-{tier}-{len(train_ids)}')
        chosen_f = set(rng.sample(sorted(fams), len(chosen_f)))
    return chosen_f | chosen_pm


def gene_of(pm_name):
    return pm_name[3:].split('_')[0].split('-')[0]


def pm_hosts(big, pmh, train_ids):
    """A1 host genes, from fold-train isolates only: gene -> most frequent family of its host proteins; a fixed
    permutation of the genes (rotation by one, no gene keeps its own host) for the permuted-host control."""
    F = big['n_families']; names = big['node_names']; cnt = {}
    for s in train_ids:
        g, h = big['graphs'][s], pmh['graphs'][s]
        for pm, hp in zip(h['pm'].tolist(), h['host_protein'].tolist()):
            n = int(g['protein_node'][hp]) if hp >= 0 else -1
            if n >= 0:
                c = cnt.setdefault(gene_of(names[pm]), {}); f = int(g['node_family'][n]); c[f] = c.get(f, 0) + 1
    canon = {gene: max(c, key=c.get) for gene, c in cnt.items()}
    genes = sorted(canon); perm = {g: genes[(i+1) % len(genes)] for i, g in enumerate(genes)}
    return canon, perm


def compact(big, data, sids, vocab, device='cpu', pmh=None, canon=None, perm=None, bg=False):
    """Per-isolate tensors restricted to the active node set, precomputed once per fold and node set (NumPy: the
    shared server is CPU-overloaded and small torch CPU ops are ~15x slower), then moved to `device` once, so that
    make_batch only concatenates device tensors."""
    F = big['n_families']; out = {}
    lookup = np.zeros(len(big['node_names']) + 1, dtype=bool); lookup[np.array(sorted(vocab), dtype=np.int64)] = True
    to = lambda x, dt=None: torch.from_numpy(np.ascontiguousarray(x if dt is None else x.astype(dt))).to(device)
    for s in sids:
        g = big['graphs'][s]
        fam = g['node_family'].numpy(); active = lookup[fam]
        new_index = np.full(len(fam), -1, dtype=np.int64); new_index[active] = np.arange(int(active.sum()))
        pnode = g['protein_node'].numpy()
        keep = (pnode >= 0) & active[np.maximum(pnode, 0)]
        prot = np.flatnonzero(keep)
        ei = g['edge_index'].numpy(); em = active[ei[0]] & active[ei[1]]
        pm_all = g['pm'].numpy(); pm_keep = lookup[pm_all]; pm = pm_all[pm_keep] - F
        c = {'protein_node': to(new_index[pnode[prot]]), 'copies': to(g['copies'].numpy()[active]), 'flags': to(g['flags'].numpy()[active]),
             'edge_index': to(new_index[ei[:, em]]), 'edge_attr': to(g['edge_attr'].numpy()[em]), 'pm': to(pm, np.int64),
             'edge_pairs': fam[ei[:, em]], 'prot': prot, 'gid_f': to(fam[active], np.int64), 'gid_pm': to(pm_all[pm_keep], np.int64)}
        if pmh is not None:
            hp = pmh['graphs'][s]['host_protein'].numpy()
            if not np.array_equal(pmh['graphs'][s]['pm'].numpy(), pm_all):
                raise ValueError(f'{s}: pm order differs between big graph and pm_host')
            hn = np.where(hp >= 0, pnode[np.maximum(hp, 0)], -1)                 # original node index of the host protein
            host = np.where(hn >= 0, new_index[np.maximum(hn, 0)], -1)           # -1: host family not in the node set
            node_of_fam = {int(f): int(new_index[i]) for i, f in enumerate(fam) if active[i]}
            names = big['node_names']
            permuted = [node_of_fam.get(canon.get(perm.get(gene_of(names[x]), ''), -1), -1) for x in pm_all]
            c['pm_host'] = to(host[pm_keep], np.int64); c['pm_permuted'] = to(np.array(permuted, dtype=np.int64)[pm_keep], np.int64)
        if data is not None:
            pg = data['graphs'][s]
            for k in ('variant', 'seq', 'family', 'allele'):
                c[k] = to(pg[k].numpy()[prot], np.int64)
            c['quality'] = to(pg['quality'].numpy()[prot], np.float32)
            if bg:                                  # every protein of the isolate, for the set branch
                for k in ('variant', 'seq', 'family', 'allele'):
                    c['bg_' + k] = to(pg[k].numpy(), np.int64)
                c['bg_quality'] = to(pg['quality'].numpy(), np.float32)
        out[s] = c
    return out


def make_batch(samples, data, comp, device, perm_generator=None, pm_mode='none'):
    cs = [comp[s] for s in samples]
    nf = [len(c['copies']) for c in cs]; npm = [len(c['pm']) for c in cs]
    fam_off = np.cumsum([0] + nf)[:-1].tolist(); nfam = int(sum(nf)); npm_all = int(sum(npm))
    cat = lambda k: torch.cat([c[k] for c in cs]).to(device)
    pnode = torch.cat([c['protein_node'] + o for c, o in zip(cs, fam_off)]).to(device)
    edges = torch.cat([c['edge_index'] + o for c, o in zip(cs, fam_off)], 1).to(device)
    rng = np.random.default_rng(None if perm_generator is None else int(torch.randint(0, 2**31, (1,), generator=perm_generator)))
    perm = np.concatenate([rng.permutation(n) + o for n, o in zip(nf, fam_off)] + [np.arange(nfam, nfam + npm_all)])  # pm nodes never shuffled
    sample_of = np.concatenate((np.repeat(np.arange(len(cs)), nf), np.repeat(np.arange(len(cs)), npm)))
    flags = cat('flags'); fd = flags.shape[1]
    z = lambda *s: torch.zeros(*s, device=device)
    node_flags = torch.cat((torch.cat((flags, z(nfam, 1)), 1), torch.cat((z(npm_all, fd), torch.ones(npm_all, 1, device=device)), 1)))
    a = cat('edge_attr')
    scores = torch.cat((torch.ones(len(a), 1, device=device), a, z(len(a), 2)), 1)    # GatedLayer: 8 channels, ch0 = confidence
    pk = data.get('prof_key', 'prof')
    b = {'prof': torch.stack([c[pk] for c in cs]) if pk in cs[0] else None, 'locus': torch.stack([c['locus'] for c in cs]) if 'locus' in cs[0] else None, 'variant': data['variants'][cat('variant')], 'seq': data['embeddings'][cat('seq')],
         'quality': cat('quality'), 'family': cat('family'), 'allele': cat('allele'),
         'protein_node': pnode, 'fam_copies': cat('copies'), 'pm_id': cat('pm'),
         'node_flags': node_flags, 'node_sample': torch.from_numpy(sample_of).to(device),
         'edge_index': edges, 'edge_attr': scores, 'perm': torch.from_numpy(perm).to(device), 'nsamples': len(samples),
         'node_gid': torch.cat((cat('gid_f'), cat('gid_pm')))}               # global node id, same order as node_flags
    if 'abs_tokens' in data:                                  # V1: absolute amino acid at catalog positions, indexed by sequence id
        b['abs_tok'] = data['abs_tokens'][cat('seq')]
    if 'bg_variant' in cs[0]:
        b.update({'bg_variant': data['variants'][cat('bg_variant')], 'bg_seq': data['embeddings'][cat('bg_seq')],
                  'bg_quality': cat('bg_quality'), 'bg_family': cat('bg_family'), 'bg_allele': cat('bg_allele'),
                  'bg_sample': torch.cat([torch.full((len(c['bg_family']),), i, dtype=torch.long, device=device) for i, c in enumerate(cs)])})
    if 'pm_host' in cs[0]:
        pm_off = np.cumsum([0] + npm)[:-1].tolist()
        b['pm_host'] = torch.cat([torch.where(c['pm_host'] >= 0, c['pm_host'] + o, -1) for c, o in zip(cs, fam_off)]).to(device)
        b['edge_type'] = (torch.round(a[:, 0]*K_POS).long().clamp(1, K_POS) - 1)*2 + (a[:, 2] > .5).long()
        b['edge_unseen'] = cat('edge_unseen')
        src = []; dst = []
        if pm_mode != 'none':
            key = 'pm_host' if pm_mode == 'host' else 'pm_permuted'
            for c, fo, po in zip(cs, fam_off, pm_off):
                t = c[key]; ok = torch.nonzero(t >= 0).squeeze(1)
                src.append(nfam + po + ok); dst.append(t[ok] + fo)
        pm_node = torch.cat(src).to(device) if src else torch.zeros(0, dtype=torch.long, device=device)
        host = torch.cat(dst).to(device) if dst else pm_node
        b['pm_edges'] = torch.stack((torch.cat((pm_node, host)), torch.cat((host, pm_node))))
        n = len(pm_node)
        b['pm_types'] = torch.cat((torch.full((n,), 6, device=device), torch.full((n,), 7, device=device))).long()
        b['pm_scores'] = torch.cat((torch.ones(2*n, 1, device=device), torch.zeros(2*n, 7, device=device)), 1)
    labels = {k: torch.stack([data['labels'][s][k] for s in samples]).to(device) for k in ('kind', 'lo', 'hi', 'mask')}
    return b, labels


def pair_nll(model, mu, sigma, labels, interval=False):
    """NLL per scored pair. Normal head + interval=False: the training loss of the G1 grid (exact = density).
    Otherwise every label is an interval: exact z -> (z-1, z], z <= u -> (-inf, u], z > l -> (l, inf)."""
    dist = getattr(model, 'dist', 'normal')
    if dist == 'normal' and not interval:
        return flat_nll(mu, sigma, labels)
    m = labels['mask']
    drug = torch.arange(m.shape[1], device=m.device).expand_as(m)[m]
    kind, lo, hi = labels['kind'][m], labels['lo'][m], labels['hi'][m]
    ex = kind == 0
    if dist == 'normal':
        return normal_mic_nll(mu[m], sigma[m], torch.where(ex, 3, kind), torch.where(ex, lo - 1, lo), torch.where(ex, lo, hi)), drug, m
    lo2 = torch.where(ex, lo - 1, torch.where(kind == 1, -torch.inf, lo)); hi2 = torch.where(ex, lo, torch.where(kind == 2, torch.inf, hi))
    return -model.log_mass(model.dist_out[m], drug, lo2, hi2), drug, m


def evaluate(model, data, comp, samples, a, seed=0):
    """rows of the scored pairs: (sample index, drug, mu, sigma, nll [training objective], kind, lo, hi, interval nll)."""
    model.eval(); rows = []; g = torch.Generator().manual_seed(seed)
    with torch.no_grad():
        for j in range(0, len(samples), a.batch_size):
            ids = samples[j:j+a.batch_size]
            b, labels = make_batch(ids, data, comp, a.device, g, getattr(a, 'pm_mode', 'none'))
            mu, sigma = model(b)
            nll, drug, m = pair_nll(model, mu, sigma, labels, getattr(a, 'interval', False))
            iv, _, _ = pair_nll(model, mu, sigma, labels, True)
            sidx = torch.arange(len(ids), device=a.device)[:, None].expand_as(m)[m]
            rows.append(tuple(x.cpu() for x in (sidx+j, drug, mu[m], sigma[m], nll, labels['kind'][m], labels['lo'][m], labels['hi'][m], iv)))
    return [torch.cat([r[i] for r in rows]) for i in range(9)]


def fold_abs_tokens(path, data, train_ids, device):
    """V1: token table (n_sequences, K) in which every (gene, position, residue) token that no fold-train protein carries is set to 0
    (unknown), so a residue seen only in validation has no learned embedding and no information, as for every other train-only item."""
    cat = torch.load(path, weights_only=False)
    tok = cat['seq_tokens'].clone(); n = len(cat['vocab'])
    seen = torch.zeros(n + 1, dtype=torch.bool)
    for s in train_ids:
        seen[tok[data['graphs'][s]['seq'].long()].reshape(-1)] = True
    seen[0] = False
    tok = torch.where(seen[tok], tok, torch.zeros_like(tok))
    return tok.to(device), n


def fold_stats(comp, parts):
    def keys(s):
        p = comp[s]['edge_pairs']; return p.min(0)*100000 + p.max(0)
    train_pairs = np.unique(np.concatenate([keys(s) for s in parts['train']]))
    unseen = [float((~np.isin(keys(s), train_pairs)).mean()) for s in parts['validation'] if comp[s]['edge_pairs'].shape[1]]
    train_pairs = train_pairs.tolist()
    med = lambda ids, f: float(np.median([f(comp[s]) for s in ids]))
    return {'train_isolates': len(parts['train']), 'validation_isolates': len(parts['validation']),
            'train_edge_list_undirected': len(train_pairs), 'validation_unseen_edge_share': float(np.mean(unseen)) if unseen else 0.,
            'median_family_nodes_train': med(parts['train'], lambda c: len(c['copies'])), 'median_pm_nodes_train': med(parts['train'], lambda c: len(c['pm'])),
            'median_directed_edges_train': med(parts['train'], lambda c: c['edge_index'].shape[1])}


def train_one(a, data, comp, parts, nodeset, mode, fold, seed, big, n_vocab, stats, config='base', wide_dim=0):
    out = a.output / (f'{nodeset}_{mode}' + ('' if config == 'base' else f'_{config}')) / f'fold{fold}' / f'seed{seed}'
    if getattr(a, 'predict_only', False) and not (out / 'best.pt').exists():
        print('predict-only: no best.pt in', out, flush=True); return None
    if not getattr(a, 'predict_only', False) and (out / 'results.json').exists():
        print('Resume completed', out, flush=True); return json.loads((out / 'results.json').read_text())
    out.mkdir(parents=True, exist_ok=True)
    torch.manual_seed(seed); random.seed(seed); np.random.seed(seed)
    data['parts'] = parts
    margs = {'families': len(data['corpus']['family_names']), 'alleles': len(data['corpus']['allele_names']),
             'variant_dim': data['variants'].shape[1], 'quality_dim': next(iter(data['graphs'].values()))['quality'].shape[1],
             'flag_dim': len(big['flag_names']), 'n_pm': len(big['node_names']) - big['n_families'], 'width': a.width, 'context': MODES[mode]}
    extra = dict(CONFIGS[config]); a.pm_mode = extra.get('pm_edges', 'none')
    if any(k in extra for k in ('edge_types', 'pm_edges', 'pm_flag')) and 'pm_host' not in next(iter(comp.values())):
        raise SystemExit(f'{config} needs --pm-host-nodes')
    if 'wide' in extra:
        extra['wide_dim'] = wide_dim
    data['prof_key'] = 'prof_perm' if extra.pop('prof_perm', False) else 'prof'
    if 'prof' in extra:
        extra['prof_rel'] = a.prof_rel
    if 'hier' in extra:
        extra['drug_group'] = a.drug_group
    gate_lr = extra.pop('gate_lr', None)
    if 'node_gate' in extra:
        G = a.drug_group.shape[1]
        if extra['node_gate'].startswith('mask_'):
            t1_drugs = mask_drugs(extra['node_gate'], data['drugs'])
            init = a.gate_init['prior'][:, None].repeat(1, len(data['drugs']))
            for j, d in enumerate(data['drugs']):
                if d in t1_drugs:
                    init[:, j] = torch.where(torch.from_numpy(a.gate_tier) == 2, init[:, j], torch.tensor(-30.))
            extra['gate_init'] = init; extra['gate_group'] = torch.arange(len(data['drugs'])); a.mask_t1_drugs = sorted(t1_drugs)
        else:
            extra['gate_init'] = a.gate_init[extra['node_gate']][:, None].repeat(1, G); extra['gate_group'] = a.drug_group.argmax(1)
    if extra.get('drop_protect') == 'amr':
        names_ = big['flag_names']
        extra['drop_protect'] = [i for i, n_ in enumerate(names_) if n_.startswith(('amr_', 'sub_'))] + [len(names_)]   # last column = point-mutation node
    if extra.pop('abs_aa', False):
        margs['abs_vocab'] = data['abs_n']
    ema_decay = extra.pop('ema', None)
    a.interval = extra.pop('interval', False) or extra.get('dist', 'normal') != 'normal'
    if extra.get('dist') == 'disc':
        extra['cuts'] = label_cuts(data, parts['train'])
    if 'gate_init' in extra:
        a.gate_init_used = extra['gate_init'].clone()
    margs.update(extra)
    model = BigGraphModel(drug_feat=a.drug_feat, drug_mean=drug_mean_from_train(data), **margs).to(a.device)
    em = model                                   # model that is validated and checkpointed
    if getattr(a, 'predict_only', False):        # F1: load the checkpoint of an earlier run, write probs.tsv, no training
        model.load_state_dict(torch.load(out / 'best.pt', weights_only=True, map_location=a.device)['state_dict'])
        dump_probs(model, data, comp, parts['validation'], a, out); print('probs written', out, flush=True); return None
    if ema_decay:
        em = copy.deepcopy(model); [p.requires_grad_(False) for p in em.parameters()]
    if gate_lr:
        gp = [p_ for n_, p_ in model.named_parameters() if n_ in ('gate_logit', 'gate_delta')]
        rest = [p_ for n_, p_ in model.named_parameters() if n_ not in ('gate_logit', 'gate_delta')]
        opt = torch.optim.AdamW([{'params': rest}, {'params': gp, 'lr': gate_lr, 'weight_decay': 0.}], lr=a.lr, weight_decay=1e-4)
    else:
        opt = torch.optim.AdamW(model.parameters(), lr=a.lr, weight_decay=1e-4)
    D = len(data['drugs']); train_ids, val_ids = parts['train'], parts['validation']
    best, best_epoch, start = float('inf'), 0, time.monotonic()
    with (out / 'history.tsv').open('w') as f:
        f.write('epoch\ttrain_loss\tvalidation_macro_nll\tvalidation_micro_nll\tseconds\n')
        for epoch in range(1, a.epochs+1):
            model.train(); order = train_ids.copy(); random.shuffle(order); total = 0
            for j in range(0, len(order), a.batch_size):
                ids = order[j:j+a.batch_size]
                b, labels = make_batch(ids, data, comp, a.device, pm_mode=a.pm_mode)
                mu, sigma = model(b)
                nll, drug, _ = pair_nll(model, mu, sigma, labels, a.interval); loss = batch_loss(nll, drug, D)
                if model.aux_loss is not None:
                    loss = loss + model.aux_loss
                opt.zero_grad(); loss.backward(); nn.utils.clip_grad_norm_(model.parameters(), 5, error_if_nonfinite=True); opt.step()
                if ema_decay:
                    with torch.no_grad():
                        for pe, p_ in zip(em.parameters(), model.parameters()):
                            pe.mul_(ema_decay).add_(p_, alpha=1-ema_decay)
                total += float(loss.detach())*len(ids)
            s = summarize(evaluate(em, data, comp, val_ids, a, seed)[:8], val_ids, data['drugs'])
            f.write(f"{epoch}\t{total/len(order)}\t{s['macro_nll']}\t{s['micro_nll']}\t{time.monotonic()-start:.1f}\n"); f.flush()
            if not np.isfinite(s['macro_nll']):
                raise ValueError('nonfinite validation loss')
            if s['macro_nll'] < best:
                best, best_epoch = s['macro_nll'], epoch
                torch.save({'state_dict': em.state_dict(), 'model_args': margs, 'seed': seed, 'epoch': epoch}, out / 'best.pt')
            if epoch % 5 == 0 or epoch == 1:
                print(nodeset, mode, 'fold', fold, 'seed', seed, 'epoch', epoch, 'val macro', round(s['macro_nll'], 4), 'seconds', round(time.monotonic()-start), flush=True)
            if epoch-best_epoch >= a.patience:
                break
    model.load_state_dict(torch.load(out / 'best.pt', weights_only=True, map_location=a.device)['state_dict'])
    result = {'nodeset': nodeset, 'mode': mode, 'fold': fold, 'seed': seed, 'best_epoch': best_epoch, 'epochs_run': epoch,
              'seconds': time.monotonic()-start, 'parameters': sum(p.numel() for p in model.parameters()), 'node_set_size': n_vocab,
              'config': config, 'ema_decay': ema_decay, 'interval_objective': a.interval, 'dist': margs.get('dist', 'normal'), 'fold_stats': stats, 'peak_gpu_memory_mb': torch.cuda.max_memory_allocated()/2**20 if a.device.startswith('cuda') else None, 'metrics': {}}
    with (out / 'predictions.tsv').open('w') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n'); w.writerow(['sample_id', 'drug', 'split', 'kind', 'log2_lower', 'log2_upper', 'mu', 'sigma', 'nll', 'nll_interval'])
        for part, ids in (('train', train_ids), ('validation', val_ids)):
            cat = evaluate(model, data, comp, ids, a, seed)
            result['metrics'][part] = summarize(cat[:8], ids, data['drugs'])
            result['metrics'][part]['macro_nll_interval'] = summarize([*cat[:4], cat[8], *cat[5:8]], ids, data['drugs'])['macro_nll']
            sidx, drug, mu, sigma, nll, kind, lo, hi, iv = cat
            for k in range(len(nll)):
                w.writerow([ids[int(sidx[k])], data['drugs'][int(drug[k])], part, int(kind[k]), float(lo[k]), float(hi[k]), float(mu[k]), float(sigma[k]), float(nll[k]), float(iv[k])])
    st = {}
    model.eval()
    with torch.no_grad():
        b, _ = make_batch(val_ids[:a.batch_size], data, comp, a.device, torch.Generator().manual_seed(0), a.pm_mode); model(b, stats=st)
    result['mean_gate'] = st.get('gate')
    if getattr(model, 'node_gate', None):
        result['node_gate'] = gate_report(model, a, big, data['drugs'])
        if str(model.node_gate).startswith('mask_'):
            result['mask_t1_drugs'] = a.mask_t1_drugs
    (out / 'results.json').write_text(json.dumps(result, indent=2)+'\n')
    print('Completed', nodeset, mode, 'fold', fold, 'seed', seed, 'macro', round(result['metrics']['validation']['macro_nll'], 4),
          'seconds', round(result['seconds']), flush=True)
    return result


def dump_probs(model, data, comp, samples, a, out):
    """E1 (dist 'disc') only: probability of every dilution bin for each labelled validation pair -> out/probs.tsv, out/bins.json.
    Bin k has MIC value edges[k] (its right edge; top bin: last cut + 1), edges = cuts + [cuts[-1] + 1]."""
    if getattr(model, 'dist', 'normal') != 'disc':
        raise SystemExit('--predict-only needs a discrete (bins) model')
    model.eval(); g = torch.Generator().manual_seed(0)
    cuts = model.cuts.cpu().tolist()
    with torch.no_grad(), (out / 'probs.tsv').open('w') as f:
        f.write('sample_id\tdrug\tprobs\n')
        for j in range(0, len(samples), a.batch_size):
            ids = samples[j:j+a.batch_size]
            b, labels = make_batch(ids, data, comp, a.device, g, getattr(a, 'pm_mode', 'none'))
            model(b)
            p = torch.softmax(model.dist_out + model.disc_bias[None], -1).cpu()       # (S, D, K)
            m = labels['mask'].cpu()
            for i in range(len(ids)):
                for d in range(m.shape[1]):
                    if m[i, d]:
                        f.write(f"{ids[i]}\t{data['drugs'][d]}\t{';'.join(f'{x:.5g}' for x in p[i, d].tolist())}\n")
    (out / 'bins.json').write_text(json.dumps({'cuts': cuts, 'edges': cuts + [cuts[-1] + 1]}))


def label_cuts(data, train_ids):
    """E1 bin edges: sorted distinct finite label bounds of fold-train (exact z contributes z-1 and z)."""
    v = set()
    for sid in train_ids:
        L = data['labels'][sid]; m = L['mask'].bool()
        for k, lo, hi in zip(L['kind'][m].tolist(), L['lo'][m].tolist(), L['hi'][m].tolist()):
            if k == 0:
                v.update((lo - 1, lo))
            else:
                v.update(x for x in (lo, hi) if np.isfinite(x))
    return sorted(round(x, 4) for x in v)


def gate_tiers(train_ids, big, prior_dir):
    """tier per global node id (2 = T1, 1 = T3 minus T1, 0 = rest), prior sets chosen on fold-train only."""
    t = np.zeros(len(big['node_names']) + 1, dtype=np.int64)
    t[sorted(node_set('T3', train_ids, big, prior_dir))] = 1; t[sorted(node_set('T1', train_ids, big, prior_dir))] = 2
    return t


def gate_inits(tier, vocab, fold):
    """initial gate logits: 'prior' from the tiers; 'perm' = the same values permuted over the node set (control)."""
    p = np.vectorize(GATE_P.get)(tier).astype(np.float64); logit = np.log(p/(1-p))
    ids = np.array(sorted(vocab), dtype=np.int64); perm = logit.copy()
    perm[ids] = logit[ids][np.random.default_rng(1000 + fold).permutation(len(ids))]
    return {'prior': torch.from_numpy(logit).float(), 'perm': torch.from_numpy(perm).float()}


def mask_drugs(name, drugs):
    """drugs that pool over T1 only: the biological split, or a random split of the same size (seed 100 + r)."""
    if name == 'mask_bio':
        return set(MASK_T1_DRUGS)
    r = int(name.split('_r')[1])
    return set(np.random.default_rng(100 + r).choice(sorted(drugs), len(MASK_T1_DRUGS), replace=False).tolist())


def gate_report(model, a, big, drugs, top=25):
    """after training, per drug (effective gate = theta[:, group(d)] + delta[:, d]): mean gate per prior tier over the
    node set, nodes outside T1 with gate > 0.5, closed T1 nodes, the most open nodes outside T1, and |delta| stats."""
    th = model.gate_logit.detach()[:, model.gate_group]
    if getattr(model, 'gate_drug', False):
        th = th + model.gate_delta.detach()
    g = torch.sigmoid(th).cpu().numpy(); ids = np.array(sorted(a.gate_vocab), dtype=np.int64)
    names = list(big['node_names']) + ['']; tier = a.gate_tier; rep = {}
    t = tier[ids]; out_t1 = ids[t < 2]
    for j, dname in enumerate(drugs):
        col = g[ids, j]
        order = out_t1[np.argsort(-g[out_t1, j])][:top]
        rep[dname] = {'mean_by_tier': {k: float(col[t == v].mean()) for k, v in (('T1', 2), ('T3_only', 1), ('rest', 0))},
                      'open_gt_0.5_outside_T1': int((g[out_t1, j] > .5).sum()), 'T1_closed_lt_0.5': int((g[ids[t == 2], j] < .5).sum()),
                      'top_outside_T1': [[names[i], int(tier[i]), round(float(g[i, j]), 3)] for i in order]}
        if getattr(model, 'gate_drug', False):
            dl = model.gate_delta.detach()[ids, j].abs().cpu().numpy()
            rep[dname]['delta_abs_mean'] = float(dl.mean()); rep[dname]['delta_abs_gt_1'] = int((dl > 1).sum())
    if model.gate_logit.requires_grad:
        moved = (model.gate_logit.detach().cpu() - a.gate_init_used).abs()[ids]
        rep['_theta_moved'] = {'mean_abs': float(moved.mean()), 'gt_1': int((moved > 1).sum())}
    return rep

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--inputs', type=Path, default=ROOT / 'mic_gnn/shared_encoder/exploratory_seed42')
    p.add_argument('--context', type=Path, default=HERE / 'ctx_r5_seed42', help='only used by load_inputs (labels, features)')
    p.add_argument('--big-graph', type=Path, default=HERE / 'big_graph_k3')
    p.add_argument('--prior', type=Path, default=HERE / 'runs/rank_prior_v2')
    p.add_argument('--cv', type=Path, default=ROOT / 'mic_gnn/data/splits/mash_cv5_seed42')
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--nodesets', nargs='+', choices=NODESETS, default=['all'])
    p.add_argument('--modes', nargs='+', choices=list(MODES), default=['real', 'noedges'])
    p.add_argument('--folds', nargs='+', type=int, default=[0, 1, 2, 3, 4])
    p.add_argument('--seeds', nargs='+', type=int, default=[42, 43, 44])
    p.add_argument('--device', default='cuda:0')
    p.add_argument('--epochs', type=int, default=120); p.add_argument('--patience', type=int, default=20)
    p.add_argument('--batch-size', type=int, default=16); p.add_argument('--width', type=int, default=64); p.add_argument('--lr', type=float, default=.001)
    p.add_argument('--stats-only', action='store_true')
    p.add_argument('--predict-only', action='store_true', help='F1: no training; load best.pt of an existing run folder (same --output, config, fold, seed) and write probs.tsv')
    p.add_argument('--configs', nargs='+', choices=list(CONFIGS), default=['base'])
    p.add_argument('--catalog-aa', type=Path, default=HERE / 'catalog_aa/catalog_aa.pt', help='V1: token table from build_catalog_aa.py')
    p.add_argument('--locus', type=Path, default=HERE / 'locus_all.npz')
    p.add_argument('--prof', type=Path, default=HERE / 'profile_all.npz', help='Idea 13 exp. 7: label-free AMRFinder element profiles (build_profile_features.py)')
    p.add_argument('--pm-host', type=Path, default=HERE / 'big_graph_k3_pm', help='pm_host.pt from build_pm_host.py')
    p.add_argument('--pm-host-nodes', action='store_true', help='A1: add the host-gene families (chosen on fold-train) to every node set and build pm edges')
    p.add_argument('--shard', default='0/1', help='i/n: this process runs jobs j with j %% n == i over (fold, config, mode, seed)')
    p.add_argument('--allow-cpu', action='store_true', help='train on --device cpu (the model is small: a CPU thread is about as fast as a T4)')
    p.add_argument('--threads', type=int, default=2, help='torch CPU threads per process')
    a = p.parse_args(); torch.set_num_threads(a.threads)
    if not a.stats_only and not (a.allow_cpu and a.device == 'cpu') and (not a.device.startswith('cuda') or not torch.cuda.is_available()):
        raise SystemExit('GPU requested for training; CUDA not available')
    dev = a.device if not a.stats_only else 'cpu'
    a.output.mkdir(parents=True, exist_ok=True)
    data = load_inputs(a.inputs, a.context, dev)
    big = torch.load(a.big_graph / 'big_graph.pt', weights_only=True, map_location='cpu')
    folds = load_folds(a.cv)
    npz = np.load(HERE / 'drug_features.npz')
    if list(npz['drugs']) != data['drugs']:
        raise ValueError('drug feature order differs from catalog')
    a.drug_feat = torch.from_numpy(npz['onehot']); a.drug_group = torch.from_numpy(npz['group']); a.group_names = [str(x) for x in npz['group_names']]
    lz = np.load(a.locus); lrow = {sid: i for i, sid in enumerate(lz['sample_ids'])}; LX = torch.from_numpy(lz['X'].astype(np.float32))
    pz = np.load(a.prof); prow = {sid: i for i, sid in enumerate(pz['sample_ids'])}; PX = pz['X'].astype(np.float32); PREL = pz['REL'].astype(np.float32)
    assert [str(d) for d in pz['drugs']] == [str(d) for d in data['drugs']], 'profile drug order differs'
    si, sn = (int(x) for x in a.shard.split('/')); job = -1
    report = {}
    pmh = torch.load(a.pm_host / 'pm_host.pt', weights_only=True) if a.pm_host_nodes else None
    for fold in a.folds:
        parts = fold_parts(data, folds, fold)
        canon = perm = None
        if any(CONFIGS[x].get('abs_aa') for x in a.configs):
            data['abs_tokens'], data['abs_n'] = fold_abs_tokens(a.catalog_aa, data, parts['train'], dev)
        if pmh is not None:
            canon, perm = pm_hosts(big, pmh, parts['train'])
        for nodeset in a.nodesets:
            vocab = node_set(nodeset, parts['train'], big, a.prior)
            added = 0
            if pmh is not None:
                added = len(set(canon.values()) - vocab); vocab = vocab | set(canon.values())
            comp = compact(big, data, parts['train'] + parts['validation'], vocab, dev, pmh, canon, perm,
                           bg=any('set_branch' in CONFIGS[c] for c in a.configs))
            stats = fold_stats(comp, parts); stats['node_set_size'] = len(vocab)
            if pmh is not None:
                def kk(x):
                    p_ = comp[x]['edge_pairs']; return p_.min(0)*100000 + p_.max(0)
                tp = np.unique(np.concatenate([kk(x) for x in parts['train']]))
                for x in comp:
                    comp[x]['edge_unseen'] = torch.from_numpy(~np.isin(kk(x), tp)).to(dev)
                hl = [comp[x]['pm_host'] for x in parts['train']]; hl = torch.cat(hl).cpu() if hl else torch.zeros(0)
                stats.update({'pm_host_families': {g: int(f) for g, f in canon.items()}, 'pm_host_families_added': added,
                              'pm_permutation': perm, 'train_pm_nodes_with_host_share': float((hl >= 0).float().mean()) if len(hl) else 0.,
                              'median_pm_edges_per_isolate_train': float(np.median([int((comp[x]['pm_host'] >= 0).sum()) for x in parts['train']]))})
            if any('node_gate' in CONFIGS[c] for c in a.configs):
                a.gate_tier = gate_tiers(parts['train'], big, a.prior); a.gate_vocab = vocab
                a.gate_init = gate_inits(a.gate_tier, vocab, fold)
                stats['gate_tier_counts'] = {k: int((a.gate_tier[sorted(vocab)] == v).sum()) for k, v in (('T1', 2), ('T3_only', 1), ('rest', 0))}
            report[f'fold{fold}/{nodeset}'] = stats
            print('fold', fold, nodeset, json.dumps(stats), flush=True)
            if a.stats_only:
                continue
            cols = (LX[[lrow[x] for x in parts['train']]].sum(0) > 0)            # locus columns present in >= 1 fold-train isolate
            for x in parts['train'] + parts['validation']:
                comp[x]['locus'] = LX[lrow[x]][cols].to(dev)
            stats['locus_columns'] = int(cols.sum())
            pc = PX[[prow[x] for x in parts['train']]].sum(0) >= 3                    # profile elements present in >= 3 fold-train isolates
            a.prof_rel = torch.from_numpy(PREL[:, pc]); stats['profile_elements'] = int(pc.sum())
            allp = parts['train'] + parts['validation']; pp = np.random.default_rng(1000 + fold).permutation(len(allp))
            for i_, x in enumerate(allp):
                comp[x]['prof'] = torch.from_numpy(PX[prow[x]][pc]).to(dev); comp[x]['prof_perm'] = torch.from_numpy(PX[prow[allp[pp[i_]]]][pc]).to(dev)
            for config in a.configs:
                for mode in a.modes:
                    for seed in a.seeds:
                        job += 1
                        if job % sn == si:
                            train_one(a, data, comp, parts, nodeset, mode, fold, seed, big, len(vocab), stats, config, int(cols.sum()))
    name = 'node_edge_stats.json' if a.stats_only else 'last_run_stats.json'
    (a.output / name).write_text(json.dumps(report, indent=2)+'\n')
    cfg = a.output / 'config.json'
    if not cfg.exists():
        cfg.write_text(json.dumps({'args': {k: str(v) for k, v in vars(a).items() if k != 'drug_feat'}, 'drug_representation': 'onehot',
                                   'fusion': 'gate2ir (gated, 2 layers, ctx_alpha 0.2)', 'pm_host_nodes': a.pm_host_nodes, 'random_node_seed': RANDOM_SEED,
                                   'test_evaluated': False}, indent=2)+'\n')


if __name__ == '__main__':
    main()
