"""Multi-drug MIC model: shared encoder -> (optional) G1 context -> per-drug pooling -> shared head.

One pass per isolate gives protein vectors u. Pooling is either drug-independent mean/max ('meanmax') or
per-drug multi-head attention ('attn': one learned query per drug, derived from the drug representation).
Context modes (same graph, same budget): set_only (no context branch), no_edges (same node features, no message
passing), shuffled (gene identities permuted inside the subgraph), real.
Drug representation = any fixed feature matrix (one-hot, class one-hot, molecular fingerprint) -> MLP.
"""
import sys
from pathlib import Path
import torch
from torch import nn
import torch.nn.functional as F

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'baselines'))
from run_m6 import GatedLayer

CONTEXT_MODES = ('set_only', 'no_edges', 'shuffled', 'real')
POOLING = ('meanmax', 'attn')
FUSIONS = ('replace', 'gated', 'dual')
DRUG_GRAPHS = ('none', 'fixed', 'learned')


class DrugGCN(nn.Module):
    """ML-GCN-style label graph over the D drugs (Chen et al., CVPR 2019), with a residual so that each drug keeps
    its own identity: e_out = e + GCN(e). 'fixed' uses a given normalised adjacency (drug class / beta-lactam
    family, or a permuted copy as control); 'learned' builds a row-softmax adjacency from the drug vectors
    themselves (A-GCN-style adaptive label graph)."""

    def __init__(self, width, mode, adjacency=None, layers=2):
        super().__init__()
        self.mode = mode
        if mode == 'fixed':
            A = adjacency.float()
            d = A.sum(1).rsqrt()
            self.register_buffer('adjacency', d[:, None]*A*d[None])
        else:
            self.att_q, self.att_k = nn.Linear(width, width), nn.Linear(width, width)
        self.layers = nn.ModuleList([nn.Linear(width, width) for _ in range(layers)])

    def adj(self, e):
        if self.mode == 'fixed':
            return self.adjacency
        return torch.softmax(self.att_q(e) @ self.att_k(e).T / e.shape[1]**.5, dim=1)

    def forward(self, e):
        A, h = self.adj(e), e
        for i, layer in enumerate(self.layers):
            h = A @ layer(h)
            if i < len(self.layers)-1:
                h = F.relu(h)
        return e + h


class MultiDrugModel(nn.Module):
    def __init__(self, families, alleles, variant_dim, quality_dim, node_dim, drug_feat, drug_mean,
                 width=64, pooling='attn', context='real', heads=4, fusion='replace', ctx_layers=2, ctx_alpha=0.,
                 drug_graph='none', drug_adjacency=None, point_dim=0):
        super().__init__()
        if pooling not in POOLING or context not in CONTEXT_MODES or width % heads or fusion not in FUSIONS or drug_graph not in DRUG_GRAPHS:
            raise ValueError('invalid configuration')
        if fusion == 'dual' and pooling != 'meanmax':
            raise ValueError("fusion='dual' (G1 v1 design) is defined for meanmax pooling only")
        if (drug_graph == 'fixed') != (drug_adjacency is not None):
            raise ValueError('drug_adjacency is required for, and only for, drug_graph=fixed')
        self.drug_gcn = None if drug_graph == 'none' else DrugGCN(width, drug_graph, drug_adjacency)
        self.fusion, self.ctx_alpha = fusion, ctx_alpha
        self.pooling, self.context, self.heads, self.width = pooling, context, heads, width
        self.family_embedding = nn.Embedding(families, 16, padding_idx=0)
        self.allele_embedding = nn.Embedding(alleles, 8, padding_idx=0)
        self.encoder = nn.Sequential(nn.Linear(variant_dim+quality_dim+128+24, width), nn.ReLU())
        self.context_in = nn.Linear(node_dim, width)
        self.layers = nn.ModuleList([GatedLayer(width) for _ in range(ctx_layers)])
        if fusion == 'gated':
            # u = h + gate * proj(context): the protein's own vector h is never replaced.
            self.ctx_proj = nn.Linear(width, width)
            self.ctx_gate = nn.Linear(2*width, width)
            with torch.no_grad():
                self.ctx_gate.bias.fill_(-2.)   # start almost closed: behaves like set_only until context proves useful
        self.dropout = nn.Dropout(.2)
        self.register_buffer('drug_feat', drug_feat.float()); self.register_buffer('drug_mean', drug_mean.float())
        self.drug_embed = nn.Sequential(nn.Linear(drug_feat.shape[1], width), nn.ReLU())
        if pooling == 'attn':
            self.norm = nn.LayerNorm(width)
            self.key, self.value = nn.Linear(width, width), nn.Linear(width, width)
            self.query = nn.Linear(width, width)
        else:
            self.pool_project = nn.Sequential(nn.Linear(2*width+1, width), nn.ReLU(), nn.LayerNorm(width))
        self.head = nn.Sequential(nn.Linear((3 if fusion == 'dual' else 2)*width, 64), nn.ReLU(), nn.Dropout(.2), nn.Linear(64, 2))
        with torch.no_grad():
            self.head[-1].bias.copy_(torch.tensor([0., 2.]))   # mu is an offset from the train mean of each drug
        # Optional isolate-level vector of AMRFinder point-mutation calls (gyrA_S83I, ompK36_D135DGD, ...), added to the
        # pooled isolate vector z before the head. Created LAST so that, with point_dim=0, parameter creation order and
        # hence random initialisation are identical to the code before this option existed (old runs stay reproducible).
        self.point_dim = point_dim
        if point_dim:
            self.point_proj = nn.Sequential(nn.Linear(point_dim, width), nn.ReLU())
        # fusion='dual' = G1 v1 design (context_graph/context_model.py): the context stream is a SEPARATE branch whose
        # node vectors are mean/max pooled on their own and concatenated with the set branch before the head; the
        # protein vectors of the set branch are untouched. Created after everything else (old configs unchanged).
        if fusion == 'dual':
            self.graph_pool_project = nn.Sequential(nn.Linear(2*width+1, width), nn.ReLU(), nn.LayerNorm(width))

    def _context(self, h, ctx):
        """Context stream over the G1 subgraph. Returns c_L (neighbour-aware vectors of the subgraph nodes)."""
        c0 = h[ctx['nodes']] + self.context_in(ctx['node_feat'])
        if self.context == 'shuffled':
            c0 = c0[ctx['perm']]
        e, s = (ctx['edge_index'][:, :0], ctx['edge_attr'][:0]) if self.context == 'no_edges' else (ctx['edge_index'], ctx['edge_attr'])
        c = c0
        for layer in self.layers:
            c = self.dropout(layer(c, e, s))
            if self.ctx_alpha:
                c = (1-self.ctx_alpha)*c + self.ctx_alpha*c0     # initial residual (GCNII-style)
        return c

    def protein_vectors(self, base, ctx, stats=None):
        variant, seq, quality, family, allele = base[:5]
        h = self.encoder(torch.cat((variant, seq, quality, self.family_embedding(family), self.allele_embedding(allele)), 1))
        if self.context == 'set_only' or len(ctx['nodes']) == 0:
            return h
        if self.fusion == 'dual':
            return h                       # set branch keeps h; the context branch is pooled separately in forward
        c = self._context(h, ctx)
        u = h.clone()
        if self.fusion == 'replace':
            u[ctx['nodes']] = c            # original design: the gene's own vector is replaced
        else:
            hs = h[ctx['nodes']]
            gate = torch.sigmoid(self.ctx_gate(torch.cat((hs, c), 1)))
            u[ctx['nodes']] = hs + gate * self.ctx_proj(c)
            if stats is not None:
                stats['gate'] = gate.mean().item()
        return u

    @staticmethod
    def _meanmax(u, membership, nsamples):
        count = torch.bincount(membership, minlength=nsamples)
        sums = u.new_zeros(nsamples, u.shape[1]).index_add_(0, membership, u)
        mx = u.new_full((nsamples, u.shape[1]), -torch.inf).scatter_reduce(
            0, membership[:, None].expand(-1, u.shape[1]), u, reduce='amax', include_self=True)
        mx = torch.where(count[:, None] > 0, mx, torch.zeros_like(mx))
        return torch.cat((sums/count.clamp_min(1)[:, None], mx, torch.log1p(count.float())[:, None]), 1)

    def graph_branch(self, h, base, ctx):
        """fusion='dual': pooled context-branch vector per isolate (zeros for set_only, as in G1 v1)."""
        nsamples = base[9]
        if self.context == 'set_only':
            return h.new_zeros(nsamples, self.width)
        c = self._context(h, ctx)
        return self.graph_pool_project(self._meanmax(c, base[6][ctx['nodes']], nsamples))

    def forward(self, base, ctx, return_attention=False):
        membership, nsamples = base[6], base[9]
        u = self.protein_vectors(base, ctx)
        e = self.drug_embed(self.drug_feat)                     # (D, W)
        if self.drug_gcn is not None:
            e = self.drug_gcn(e)
        D = e.shape[0]
        counts = torch.bincount(membership, minlength=nsamples).tolist()
        attention = []
        if self.pooling == 'attn':
            un = self.norm(u)
            k = self.key(un).view(len(u), self.heads, -1); v = self.value(un).view(len(u), self.heads, -1)
            q = self.query(e).view(D, self.heads, -1)
            zs = []
            for ks, vs in zip(k.split(counts), v.split(counts)):
                a = torch.softmax(torch.einsum('nhd,Dhd->nDh', ks, q) / ks.shape[-1]**.5, dim=0)   # over proteins
                zs.append(torch.einsum('nDh,nhd->Dhd', a, vs).reshape(D, self.width))
                if return_attention:
                    attention.append(a.mean(2).detach())
            z = torch.stack(zs)                                  # (S, D, W)
        else:
            count = torch.tensor(counts, device=u.device)
            sums = u.new_zeros(nsamples, self.width).index_add_(0, membership, u)
            mx = u.new_full((nsamples, self.width), -torch.inf).scatter_reduce(
                0, membership[:, None].expand(-1, self.width), u, reduce='amax', include_self=True)
            pooled = torch.cat((sums/count.clamp_min(1)[:, None], mx, torch.log1p(count.float())[:, None]), 1)
            z = self.pool_project(pooled)[:, None, :].expand(-1, D, -1)
        if self.point_dim:
            z = z + self.point_proj(ctx['point'])[:, None, :]
        if self.fusion == 'dual':
            z = torch.cat((z, self.graph_branch(u, base, ctx)[:, None, :].expand(-1, D, -1)), 2)
        out = self.head(torch.cat((z, e[None].expand(nsamples, -1, -1)), 2))
        mu = self.drug_mean[None] + out[..., 0]
        sigma = F.softplus(out[..., 1]) + .1
        return (mu, sigma, attention) if return_attention else (mu, sigma)
