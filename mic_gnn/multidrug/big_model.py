"""G1 on the shared ("big") graph: nodes are gene families (+ point-mutation nodes), one fixed id per node for all isolates.

Per isolate: encoder vector h_p of each protein (same encoder as MultiDrugModel) -> family node vector
x_n = mean of its copies + Linear(log1p(copies)); point-mutation node vector = learned embedding of the mutation.
Context stream over the isolate's active family-family edges (GatedLayer, 2 layers, initial residual alpha), merged with
the gate of `gate2ir`: u = x + sigmoid(W[x|c]) * proj(c), so x is never replaced. Point-mutation nodes have no edges.
Per-drug attention pooling (4 heads) over the isolate's active nodes, shared head, mu = train mean of the drug + offset.
Context modes (same nodes, same node features, same parameters): no_edges (no message passing), shuffled (node
vectors permuted among the isolate's family nodes before message passing, structure kept), real.
"""
import sys
from pathlib import Path
import torch
from torch import nn
import torch.nn.functional as F

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'baselines'))
from run_m6 import GatedLayer

MODES = ('no_edges', 'shuffled', 'real')
N_POS_TYPES = 6          # same / opposite strand x rank distance 1, 2, 3
PM_TO_GENE, GENE_TO_PM = 6, 7


class TypedGatedLayer(nn.Module):
    """Idea 10 A1 (Q5b). Like run_m6.GatedLayer, plus: an 8-d edge-type embedding enters the gate (if use_types:
    6 positional types, + 'unseen in fold-train edge list' added on top, + pm->gene, gene->pm), and the mutation edges
    have their own message matrix and degree normalisation, so their message is not averaged with the 2-6 positional
    neighbours. update sees [h, positional aggregate, mutation aggregate]."""
    def __init__(self, width, use_types):
        super().__init__()
        self.use_types = use_types
        t = 8 if use_types else 0
        self.gate = nn.Sequential(nn.Linear(width*2+8+t, 32), nn.ReLU(), nn.Linear(32, 1))
        if use_types:
            self.type_embedding = nn.Embedding(8, 8); self.unseen_embedding = nn.Parameter(torch.zeros(8))
        self.message = nn.Linear(width, width, bias=False); self.pm_message = nn.Linear(width, width, bias=False)
        self.update = nn.Linear(width*3, width)
        self.norm = nn.LayerNorm(width)

    def aggregate(self, h, edges, scores, types, unseen, message):
        u, v = edges
        parts = [h[u]+h[v], (h[u]-h[v]).abs(), scores]
        if self.use_types:
            t = self.type_embedding(types)
            if unseen is not None:
                t = t + unseen[:, None].float()*self.unseen_embedding
            parts.append(t)
        w = scores[:, 0]*self.gate(torch.cat(parts, 1)).squeeze(1).sigmoid()
        agg = torch.zeros_like(h).index_add_(0, v, message(h[u])*w[:, None])
        deg = h.new_zeros(len(h)).index_add_(0, v, scores[:, 0])
        return agg/deg.clamp_min(1)[:, None]

    def forward(self, h, e):
        a = self.aggregate(h, e['edges'], e['scores'], e['types'], e['unseen'], self.message)
        b = self.aggregate(h, e['pm_edges'], e['pm_scores'], e['pm_types'], None, self.pm_message)
        return self.norm(h+torch.relu(self.update(torch.cat((h, a, b), 1))))


class BigGraphModel(nn.Module):
    def __init__(self, families, alleles, variant_dim, quality_dim, flag_dim, n_pm, drug_feat, drug_mean,
                 width=64, context='real', heads=4, ctx_layers=2, ctx_alpha=0.2,
                 drug_group=None, hier=None, class_bias=None, din=False, fam_drop=0., drop_node=0., drop_protect=None, wide=None, wide_dim=0,
                 edge_types=False, pm_edges='none', pm_flag=False, set_branch=None, gated_attn=False,
                 node_gate=None, gate_init=None, gate_group=None, gate_penalty=0., gate_fixed=False, gate_drug=False, gate_l2=0., dist='normal', cuts=None, nbr_bag=None, abs_vocab=0, prof=None, prof_rel=None):
        """Idea 10 options (all off = the model of the G1 big-graph grid, bit for bit):
          hier       None | 'real' | 'perm'  B1: drug vector = E_group[group(d)] + E_drug[d] (+ onehot MLP); 'perm' permutes the groups
          class_bias None | 'real'  B3: attention logit += node_flags @ B (B: flag x drug, zero init; its control is the base model, B = 0)
          din        C3: attention logit = dot product + MLP([k, q, k*q]) (last layer zero init)
          fam_drop   D3: during training a protein's family embedding is replaced by the padding vector with this probability
          drop_node  D3: during training each node is hidden from the attention pooling with this probability (>= 1 node kept)
          drop_protect  F4 (Idea 10 section 0.8): list of node_flags columns; a node with any of these flags set is never hidden by
                     DropNode (mechanism nodes: AMRFinder class/subclass flags and point mutations), only background nodes are.
          wide       None | 'linear' | 'mlp' | 'only' | 'poe'  D1: locus branch (input b['locus'], wide_dim columns); 'only' = idea 1d
                     alone; 'poe' (I5) = linear branch with its own (mu, sigma), merged with the deep (mu, sigma) by precision weighting
          gated_attn C4: attention key = tanh(W_k h) * sigmoid(W_u h) (gated attention MIL, Ilse 2018)
          edge_types A1a: typed positional edges (TypedGatedLayer)
          pm_edges   'none' | 'host' | 'permuted'  A1b: two-way edges pm node <-> host gene node (b['pm_edges'], built by
                     train_big.make_batch; 'permuted' = host of another gene, the control)
          pm_flag    A1b control: host gene node gets + Embedding(pm) of the mutations it carries, no mutation edges
          set_branch None | 'joint' | 'only'  hybrid (why-G1 analysis, direction 1): a set-only-A branch (own encoder,
                     per-drug attention over ALL proteins of the isolate, b['bg_*'] from train_big.make_batch, same
                     architecture as multidrug/model.py attn set_only). 'joint': out = out_set + out_graph, the graph
                     head starts at zero so training starts from set-only and the graph learns what the set misses;
                     'only': the set branch alone (matched baseline inside this pipeline).
          node_gate  None | 'prior' | 'perm'  soft prior gate (Idea 9 section 7): one learned gate sigmoid(theta[node, group])
                     per global node id and drug group; the attention logit gets + log sigmoid(theta), so a closed gate removes
                     the node from that drug's pooling and an open gate leaves it unchanged. theta starts at gate_init
                     (n_global x groups, built by train_big from the prior tiers; 'perm' = tiers permuted, the control).
                     gate_group: drug -> group index. gate_penalty: lambda x mean gate over the batch's nodes and drugs,
                     exposed as self.aux_loss during training (0 = the no-penalty control).
          gate_fixed Idea 9 7.3c (1): theta is a buffer, not learned (fixed per-drug mask: gate_init has one column per
                     drug and gate_group = arange(D)).
          gate_drug  Idea 9 7.3c (2): hierarchical per-(node, drug) gate, theta[n, group(d)] + delta[n, d]; delta starts at 0
                     and is penalised by gate_l2 x mean delta^2 over the batch's nodes and drugs (added to aux_loss).
          nbr_bag    None | 'real' | 'perm'  A5 (Idea 10): neighbour-bag features instead of message passing. Each family node gets
                     u = x + Linear(mean over its positional neighbours of [family embedding, node flags]); identities only, no
                     message passing, x is never replaced. Use with context 'no_edges' (context_vectors is then skipped anyway).
                     'perm' = the neighbour identities are permuted among the isolate's family nodes (same degree structure,
                     wrong neighbours), the control.
          abs_vocab  V1 (Idea 10 section 0.9): > 0 adds an embedding of the ABSOLUTE amino acid at every AMRFinder-catalog position of the
                     protein (b['abs_tok'], tokens (gene, position, residue) from build_catalog_aa.py; 0 = pad / unseen in fold-train).
                     h = encoder(...) + sum of the token embeddings (width), the same direct route the pm nodes use. 0 = off, bit for bit.
          dist       'normal' | 'disc' | 'mix2'  output distribution (Idea 10 group E, 20/11/2026).
                     'disc' (E1): softmax over the dilution bins of `cuts` (sorted label bounds of fold-train; bin k is
                     (cuts[k-1], cuts[k]]), head logits + a learned per-drug bin bias (zero init).
                     'mix2' (E2): two Normals, pi N(mu1, s1) + (1-pi) N(mu2, s2) (mu1/mu2 start 2 log2 below/above the
                     drug mean). Both are scored by interval likelihood (log_mass); forward still returns (mu, sigma) =
                     (median, spread) for the metrics, and keeps the raw head output in self.dist_out."""
        super().__init__()
        if context not in MODES or width % heads:
            raise ValueError('invalid configuration')
        self.context, self.heads, self.width, self.ctx_alpha = context, heads, width, ctx_alpha
        self.hier, self.class_bias, self.din, self.fam_drop, self.drop_node, self.wide_kind = hier, class_bias, din, fam_drop, drop_node, wide
        self.register_buffer('drop_protect', torch.as_tensor(drop_protect if drop_protect else [], dtype=torch.long), persistent=False)
        D = drug_feat.shape[0]
        self.family_embedding = nn.Embedding(families, 16, padding_idx=0)
        self.allele_embedding = nn.Embedding(alleles, 8, padding_idx=0)
        self.encoder = nn.Sequential(nn.Linear(variant_dim+quality_dim+128+24, width), nn.ReLU())
        self.copies_proj = nn.Linear(1, width)
        self.abs_vocab = abs_vocab
        if abs_vocab:
            self.abs_embedding = nn.Embedding(abs_vocab + 1, width, padding_idx=0)
            g = torch.Generator().manual_seed(0)      # own generator: every other weight keeps the control model's initialisation
            with torch.no_grad():
                self.abs_embedding.weight.copy_(torch.randn(abs_vocab + 1, width, generator=g) * .3); self.abs_embedding.weight[0].zero_()
        self.pm_embedding = nn.Embedding(max(n_pm, 1), width)
        self.context_in = nn.Linear(flag_dim+1, width)          # +1: "is a point-mutation node"
        self.typed = edge_types or pm_edges != 'none'
        self.pm_flag = pm_flag
        if self.typed:
            self.layers = nn.ModuleList([TypedGatedLayer(width, edge_types) for _ in range(ctx_layers)])
        else:
            self.layers = nn.ModuleList([GatedLayer(width) for _ in range(ctx_layers)])
        if pm_flag:
            self.pm_flag_embedding = nn.Embedding(max(n_pm, 1), width); nn.init.zeros_(self.pm_flag_embedding.weight)
        self.ctx_proj, self.ctx_gate = nn.Linear(width, width), nn.Linear(2*width, width)
        with torch.no_grad():
            self.ctx_gate.bias.fill_(-2.)                      # starts almost closed, like the set model
        self.dropout = nn.Dropout(.2)
        self.register_buffer('drug_feat', drug_feat.float()); self.register_buffer('drug_mean', drug_mean.float())
        self.drug_embed = nn.Sequential(nn.Linear(drug_feat.shape[1], width), nn.ReLU())
        if hier:
            g = torch.as_tensor(drug_group).float()
            if hier == 'perm':
                g = g[torch.randperm(D, generator=torch.Generator().manual_seed(0))]
            self.register_buffer('drug_group', g)
            self.group_embed = nn.Linear(g.shape[1], width, bias=False)
            nn.init.zeros_(self.group_embed.weight); self.group_embed.weight.data.normal_(0, .1)
        if class_bias:
            self.class_B = nn.Parameter(torch.zeros(flag_dim+1, D))
        if din:
            hd = width // heads
            self.din_mlp = nn.Sequential(nn.Linear(3*hd, 16), nn.ReLU(), nn.Linear(16, 1))
            nn.init.zeros_(self.din_mlp[-1].weight); nn.init.zeros_(self.din_mlp[-1].bias)
        if wide:
            if wide in ('linear', 'poe'):
                self.wide_net = nn.Linear(wide_dim, 2*D); nn.init.zeros_(self.wide_net.weight); nn.init.zeros_(self.wide_net.bias)
            else:
                self.wide_net = nn.Sequential(nn.Linear(wide_dim, 64), nn.ReLU(), nn.Dropout(.2), nn.Linear(64, 2*D))
                nn.init.zeros_(self.wide_net[-1].weight); nn.init.zeros_(self.wide_net[-1].bias)
            if wide == 'only':
                with torch.no_grad():
                    self.wide_net[-1].bias.copy_(torch.tensor([0., 2.]).repeat(D))
            if wide == 'poe':
                with torch.no_grad():
                    self.wide_net.bias.copy_(torch.tensor([0., 2.]).repeat(D))
        self.norm = nn.LayerNorm(width)
        self.key, self.value, self.query = nn.Linear(width, width), nn.Linear(width, width), nn.Linear(width, width)
        self.dist = dist
        if dist != 'normal' and (wide or set_branch):
            raise ValueError('dist heads are implemented for the graph head only')
        n_out = {'normal': 2, 'mix2': 5, 'disc': 0 if cuts is None else len(cuts) + 1}[dist]
        self.head = nn.Sequential(nn.Linear(2*width, 64), nn.ReLU(), nn.Dropout(.2), nn.Linear(64, n_out))
        with torch.no_grad():
            if dist == 'normal':
                self.head[-1].bias.copy_(torch.tensor([0., 2.]))
            elif dist == 'mix2':
                self.head[-1].bias.copy_(torch.tensor([-2., 2., 1.5, 1.5, 0.]))
            else:
                self.head[-1].weight.mul_(.1); self.head[-1].bias.zero_()
        if dist == 'disc':
            self.register_buffer('cuts', torch.as_tensor(cuts).float())
            self.disc_bias = nn.Parameter(torch.zeros(D, n_out))
        # Idea 13 experiment 7: label-free mechanism-profile branch added to the bin logits ('lin' additive per (drug, element, bin); 'mlp' hidden 32 shared)
        self.prof_kind = prof
        if prof:
            if dist != 'disc':
                raise ValueError('the profile branch needs dist=disc')
            self.register_buffer('prof_rel', torch.as_tensor(prof_rel).float())          # (D, V): element v belongs to the drug's profile
            D_, V_ = self.prof_rel.shape
            if prof == 'lin':
                self.prof_W = nn.Parameter(torch.zeros(D_, V_, n_out))
            else:
                self.prof_1 = nn.Linear(V_, 32); self.prof_W2 = nn.Parameter(torch.zeros(D_, 32, n_out))
        # set branch: created last, so that with set_branch=None parameter creation (and initialisation) is unchanged
        self.set_branch = set_branch
        if set_branch:
            self.s_family_embedding = nn.Embedding(families, 16, padding_idx=0)
            self.s_allele_embedding = nn.Embedding(alleles, 8, padding_idx=0)
            self.s_encoder = nn.Sequential(nn.Linear(variant_dim+quality_dim+128+24, width), nn.ReLU())
            self.s_drug_embed = nn.Sequential(nn.Linear(drug_feat.shape[1], width), nn.ReLU())
            self.s_norm = nn.LayerNorm(width)
            self.s_key, self.s_value, self.s_query = nn.Linear(width, width), nn.Linear(width, width), nn.Linear(width, width)
            self.s_head = nn.Sequential(nn.Linear(2*width, 64), nn.ReLU(), nn.Dropout(.2), nn.Linear(64, 2))
            with torch.no_grad():
                self.s_head[-1].bias.copy_(torch.tensor([0., 2.]))
                if set_branch == 'joint':          # graph branch starts at exactly zero offset
                    self.head[-1].weight.zero_(); self.head[-1].bias.zero_()

        self.gated_attn = gated_attn             # created after the set branch: options off = unchanged initialisation
        if gated_attn:
            self.key_gate = nn.Linear(width, width)
        self.node_gate, self.gate_penalty, self.aux_loss = node_gate, gate_penalty, None   # created last: options off = unchanged
        self.gate_drug, self.gate_l2 = gate_drug, gate_l2
        self.nbr_bag = nbr_bag                    # created after everything else: option off = unchanged initialisation
        if nbr_bag:
            self.bag_proj = nn.Linear(16 + flag_dim + 1, width)
        if node_gate:
            if gate_fixed:
                self.register_buffer('gate_logit', torch.as_tensor(gate_init).float().clone())
            else:
                self.gate_logit = nn.Parameter(torch.as_tensor(gate_init).float().clone())
            self.register_buffer('gate_group', torch.as_tensor(gate_group).long())
            if gate_drug:
                self.gate_delta = nn.Parameter(torch.zeros(len(gate_init), len(gate_group)))

    @staticmethod
    def _pool(k, v, q, m, S):
        """per-drug multi-head attention pooling, softmax over the nodes (or proteins) of each isolate."""
        D = q.shape[0]; H = k.shape[1]
        logits = torch.einsum('nhd,Dhd->nDh', k, q) / k.shape[-1]**.5
        mx = logits.new_full((S, D, H), -torch.inf).scatter_reduce(0, m[:, None, None].expand_as(logits), logits, 'amax')
        w = torch.exp(logits - mx[m])
        den = w.new_zeros(S, D, H).index_add_(0, m, w)
        a = w / den[m]
        return w.new_zeros(S, D, H, k.shape[-1]).index_add_(0, m, torch.einsum('nDh,nhd->nDhd', a, v)).reshape(S, D, -1)

    def set_out(self, b):
        h = self.s_encoder(torch.cat((b['bg_variant'], b['bg_seq'], b['bg_quality'], self.s_family_embedding(b['bg_family']),
                                      self.s_allele_embedding(b['bg_allele'])), 1))
        e = self.s_drug_embed(self.drug_feat); D = e.shape[0]; S = b['nsamples']
        un = self.s_norm(h)
        k = self.s_key(un).view(len(h), self.heads, -1); v = self.s_value(un).view(len(h), self.heads, -1)
        q = self.s_query(e).view(D, self.heads, -1)
        # one isolate at a time (as multidrug/model.py): the batched (proteins x drugs x heads x dim) tensor of ~80k
        # proteins needs ~0.4 GB per copy and ran out of memory on the shared GPU
        counts = torch.bincount(b['bg_sample'], minlength=S).tolist()
        zs = []
        for ks, vs in zip(k.split(counts), v.split(counts)):
            a = torch.softmax(torch.einsum('nhd,Dhd->nDh', ks, q) / ks.shape[-1]**.5, dim=0)
            zs.append(torch.einsum('nDh,nhd->Dhd', a, vs).reshape(D, self.width))
        z = torch.stack(zs)
        return self.s_head(torch.cat((z, e[None].expand(S, -1, -1)), 2))

    def node_vectors(self, b):
        """b: batch dict from train_big.make_batch. Returns node vectors x (family nodes first, then pm nodes)."""
        fam = b['family']
        if self.training and self.fam_drop:
            fam = fam.masked_fill(torch.rand(len(fam), device=fam.device) < self.fam_drop, 0)
        h = self.encoder(torch.cat((b['variant'], b['seq'], b['quality'], self.family_embedding(fam),
                                    self.allele_embedding(b['allele'])), 1))
        if self.abs_vocab:
            h = h + self.abs_embedding(b['abs_tok']).sum(1)
        nf = len(b['fam_copies'])
        x = h.new_zeros(nf, self.width).index_add_(0, b['protein_node'], h) / b['fam_copies'][:, None]
        x = x + self.copies_proj(torch.log1p(b['fam_copies'])[:, None])
        if self.pm_flag and len(b['pm_id']):
            h = b['pm_host']; ok = h >= 0
            x = x.index_add(0, h[ok], self.pm_flag_embedding(b['pm_id'][ok]))
        if len(b['pm_id']):
            x = torch.cat((x, self.pm_embedding(b['pm_id'])))
        return x

    def bag_vectors(self, x, b):
        """A5: u = x + Linear(mean of [family embedding, flags] over each family node's neighbours). Point-mutation nodes
        (no edges) and isolated nodes get a zero bag."""
        nf = len(b['fam_copies']); n = len(x)
        node_fam = b['family'].new_zeros(nf).index_copy_(0, b['protein_node'], b['family'])
        feat = torch.cat((self.family_embedding(node_fam), b['node_flags'][:nf]), 1)           # (nf, 16 + flags)
        if self.nbr_bag == 'perm':
            feat = feat[b['perm'][:nf]]
        u, v = b['edge_index']
        both_u, both_v = torch.cat((u, v)), torch.cat((v, u))                                   # neighbours in both directions
        s = feat.new_zeros(nf, feat.shape[1]).index_add_(0, both_v, feat[both_u])
        deg = feat.new_zeros(nf).index_add_(0, both_v, torch.ones(len(both_v), device=feat.device))
        bag = s / deg.clamp_min(1)[:, None]
        bag = torch.cat((bag, bag.new_zeros(n - nf, bag.shape[1])))
        return x + self.bag_proj(bag)

    def context_vectors(self, x, b, stats=None):
        c0 = x + self.context_in(b['node_flags'])
        if self.context == 'shuffled':
            c0 = c0[b['perm']]
        e, s = (b['edge_index'][:, :0], b['edge_attr'][:0]) if self.context == 'no_edges' else (b['edge_index'], b['edge_attr'])
        c = c0
        if self.typed:
            if self.context == 'no_edges':
                z = b['edge_index'][:, :0]
                e = {'edges': z, 'scores': b['edge_attr'][:0], 'types': b['edge_type'][:0], 'unseen': b['edge_unseen'][:0],
                     'pm_edges': z, 'pm_scores': b['pm_scores'][:0], 'pm_types': b['pm_types'][:0]}
            else:
                e = {'edges': b['edge_index'], 'scores': b['edge_attr'], 'types': b['edge_type'], 'unseen': b['edge_unseen'],
                     'pm_edges': b['pm_edges'], 'pm_scores': b['pm_scores'], 'pm_types': b['pm_types']}
            for layer in self.layers:
                c = self.dropout(layer(c, e))
                if self.ctx_alpha:
                    c = (1-self.ctx_alpha)*c + self.ctx_alpha*c0
            layers = ()
        else:
            layers = self.layers
        for layer in layers:
            c = self.dropout(layer(c, e, s))
            if self.ctx_alpha:
                c = (1-self.ctx_alpha)*c + self.ctx_alpha*c0
        gate = torch.sigmoid(self.ctx_gate(torch.cat((x, c), 1)))
        if stats is not None:
            stats['gate'] = gate.mean().item()
        return x + gate*self.ctx_proj(c)

    def forward(self, b, return_attention=False, stats=None):
        D = self.drug_feat.shape[0]
        if self.wide_kind == 'only':
            out = self.wide_net(b['locus']).view(-1, D, 2)
            mu = self.drug_mean[None] + out[..., 0]
            return mu, F.softplus(out[..., 1]) + .1
        if self.set_branch == 'only':
            out = self.set_out(b)
            return self.drug_mean[None] + out[..., 0], F.softplus(out[..., 1]) + .1
        x = self.node_vectors(b)
        u = self.bag_vectors(x, b) if self.nbr_bag else self.context_vectors(x, b, stats)
        e = self.drug_embed(self.drug_feat)
        if self.hier:
            e = e + self.group_embed(self.drug_group)
        un = self.norm(u)
        k = self.key(un)
        if self.gated_attn:
            k = torch.tanh(k) * torch.sigmoid(self.key_gate(un))
        k = k.view(len(u), self.heads, -1); v = self.value(un).view(len(u), self.heads, -1)
        q = self.query(e).view(D, self.heads, -1)
        S = b['nsamples']; m = b['node_sample']
        logits = torch.einsum('nhd,Dhd->nDh', k, q) / k.shape[-1]**.5            # (N, D, H)
        if self.din:
            N = len(k)
            f = torch.cat((k[:, None].expand(N, D, -1, -1), q[None].expand(N, -1, -1, -1), k[:, None]*q[None]), -1)
            logits = logits + self.din_mlp(f).squeeze(-1)
        if self.class_bias:
            logits = logits + (b['node_flags'] @ self.class_B)[:, :, None]
        self.aux_loss = None
        if self.node_gate:
            th = self.gate_logit[b['node_gid']][:, self.gate_group]                 # (N, D)
            if self.gate_drug:
                dl = self.gate_delta[b['node_gid']]; th = th + dl
            logits = logits + F.logsigmoid(th)[:, :, None]
            if self.training and self.gate_penalty:
                self.aux_loss = self.gate_penalty * torch.sigmoid(th).mean()
            if self.training and self.gate_drug and self.gate_l2:
                r = self.gate_l2 * dl.pow(2).mean()
                self.aux_loss = r if self.aux_loss is None else self.aux_loss + r
        if self.training and self.drop_node:
            drop = torch.rand(N_ := len(k), device=k.device) < self.drop_node
            if len(self.drop_protect):
                protected = b['node_flags'][:, self.drop_protect].amax(1) > 0
                drop = drop & ~protected
                if stats is not None:
                    stats['protected_share'] = protected.float().mean().item()
            kept = torch.zeros(S := b['nsamples'], device=k.device).index_add_(0, b['node_sample'], (~drop).float())
            drop = drop & (kept[b['node_sample']] > 0)      # never hide every node of an isolate
            logits = logits.masked_fill(drop[:, None, None], -torch.inf)
        mx = logits.new_full((S, D, self.heads), -torch.inf).scatter_reduce(0, m[:, None, None].expand_as(logits), logits, 'amax')
        w = torch.exp(logits - mx[m])
        den = w.new_zeros(S, D, self.heads).index_add_(0, m, w)
        a = w / den[m]                                                             # softmax over each isolate's nodes
        z = w.new_zeros(S, D, self.heads, k.shape[-1]).index_add_(0, m, torch.einsum('nDh,nhd->nDhd', a, v)).reshape(S, D, self.width)
        out = self.head(torch.cat((z, e[None].expand(S, -1, -1)), 2))
        if self.wide_kind == 'poe':
            ow = self.wide_net(b['locus']).view(S, D, 2)
            pd = (F.softplus(out[..., 1]) + .1).pow(-2); pw = (F.softplus(ow[..., 1]) + .1).pow(-2)
            mu = self.drug_mean[None] + (out[..., 0]*pd + ow[..., 0]*pw)/(pd + pw)
            sigma = (pd + pw).rsqrt()
            return (mu, sigma, a.mean(2).detach()) if return_attention else (mu, sigma)
        if self.wide_kind:
            out = out + self.wide_net(b['locus']).view(S, D, 2)
        if self.set_branch == 'joint':
            out = out + self.set_out(b)
        if self.prof_kind:
            P = b['prof']                                                              # (S, V) multi-hot of AMRFinder elements
            if self.prof_kind == 'lin':
                out = out + torch.einsum('sv,dv,dvk->sdk', P, self.prof_rel, self.prof_W)
            else:
                h = F.relu(torch.einsum('sv,dv,hv->sdh', P, self.prof_rel, self.prof_1.weight) + self.prof_1.bias)
                out = out + torch.einsum('sdh,dhk->sdk', h, self.prof_W2)
        if self.dist != 'normal':
            self.dist_out = out
            mu, sigma = self.dist_summary(out)
            return (mu, sigma, a.mean(2).detach()) if return_attention else (mu, sigma)
        mu = self.drug_mean[None] + out[..., 0]
        sigma = F.softplus(out[..., 1]) + .1
        if return_attention:
            return mu, sigma, a.mean(2).detach()
        return mu, sigma


LOG_BOUND = 60.      # infinite label bounds are replaced by +-60 log2 (finite gradients)


def log_normal_mass(mu, sigma, lo, hi):
    """log P(lo < Z <= hi) for Z ~ N(mu, sigma); lo/hi may be +-inf. Works in the nearer tail (as mic_loss)."""
    a = (lo.clamp(-LOG_BOUND, LOG_BOUND) - mu) / sigma; b = (hi.clamp(-LOG_BOUND, LOG_BOUND) - mu) / sigma
    up = a > 0
    hi_ = torch.special.log_ndtr(torch.where(up, -a, b)); lo_ = torch.special.log_ndtr(torch.where(up, -b, a))
    return hi_ + torch.log(-torch.expm1((lo_ - hi_).clamp(max=-1e-7)))


def _dist_log_mass(self, out, drug, lo, hi):
    """out: raw head rows (P, n_out) of the scored pairs, drug: (P,), interval (lo, hi]. Returns log P(lo < Z <= hi)."""
    if self.dist == 'mix2':
        m = self.drug_mean[drug]
        mu1, mu2 = m + out[:, 0], m + out[:, 1]; s1, s2 = F.softplus(out[:, 2]) + .1, F.softplus(out[:, 3]) + .1
        lp = F.logsigmoid(out[:, 4]); lq = F.logsigmoid(-out[:, 4])
        return torch.logaddexp(lp + log_normal_mass(mu1, s1, lo, hi), lq + log_normal_mass(mu2, s2, lo, hi))
    logp = F.log_softmax(out + self.disc_bias[drug], -1)                     # (P, K)
    C = self.cuts; K = logp.shape[1]
    def pos(v):                                                              # index of the nearest cut, -1 = -inf, K-1 = +inf
        i = (v[:, None] - C[None]).abs().argmin(1)
        return torch.where(torch.isinf(v), torch.where(v > 0, K - 1, -1), i)
    first = pos(lo) + 1; last = torch.where(torch.isinf(hi), K - 1, pos(hi))
    last = torch.maximum(last, first)
    k = torch.arange(K, device=out.device)[None]
    keep = (k >= first[:, None]) & (k <= last[:, None])
    return torch.logsumexp(logp.masked_fill(~keep, -torch.inf), 1)


def _dist_summary(self, out):
    """(median, spread) per isolate x drug, for metrics and S/I/R calls (no gradient)."""
    with torch.no_grad():
        if self.dist == 'mix2':
            m = self.drug_mean[None]
            mu = torch.stack((m + out[..., 0], m + out[..., 1]), -1); s = torch.stack((F.softplus(out[..., 2]) + .1, F.softplus(out[..., 3]) + .1), -1)
            p = torch.sigmoid(out[..., 4]); w = torch.stack((p, 1 - p), -1)
            lo = (mu - 6*s).min(-1).values; hi = (mu + 6*s).max(-1).values
            for _ in range(40):                                              # bisection for the mixture median
                mid = (lo + hi) / 2
                c = (w * torch.special.ndtr((mid[..., None] - mu) / s)).sum(-1)
                lo = torch.where(c < .5, mid, lo); hi = torch.where(c < .5, hi, mid)
            mean = (w*mu).sum(-1); var = (w*(s**2 + mu**2)).sum(-1) - mean**2
            return (lo + hi) / 2, var.clamp(min=.01).sqrt()
        p = torch.softmax(out + self.disc_bias[None], -1); cdf = p.cumsum(-1)
        C = self.cuts; edge = torch.cat((C, C[-1:] + 1))                       # right edge of each bin (top bin: last cut + 1)
        q = lambda t: edge[(cdf < t).sum(-1).clamp(max=len(edge) - 1)]
        return q(.5), ((q(.75) - q(.25)) / 1.349).clamp(min=.1)


BigGraphModel.log_mass = _dist_log_mass
BigGraphModel.dist_summary = _dist_summary
