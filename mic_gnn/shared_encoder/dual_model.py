"""Parallel set and STRING branches for physical protein records."""
import torch
from torch import nn
from train import GatedLayer


class DualProteinModel(nn.Module):
    def __init__(self, families, alleles, variant_dim, quality_dim, width=64,
                 sequence=True, gnn=False, mode='D'):
        super().__init__()
        if mode not in ('A', 'B', 'C', 'D'):
            raise ValueError('unknown branch configuration')
        self.mode = mode
        self.family_embedding = nn.Embedding(families, 16, padding_idx=0)
        self.allele_embedding = nn.Embedding(alleles, 8, padding_idx=0)
        self.encoder = nn.Sequential(nn.Linear(variant_dim+quality_dim+128+24, width), nn.ReLU())
        self.layers = nn.ModuleList([GatedLayer(width) for _ in range(2)])
        self.dropout = nn.Dropout(.2)
        self.empty = nn.Parameter(torch.zeros(2, 2*width+1))
        self.set_project = nn.Sequential(nn.Linear(2*width+1, width), nn.ReLU(), nn.LayerNorm(width))
        self.graph_project = nn.Sequential(nn.Linear(2*width+1, width), nn.ReLU(), nn.LayerNorm(width))
        self.head = nn.Sequential(nn.Linear(2*width+1, 64), nn.ReLU(), nn.Dropout(.2), nn.Linear(64, 2))

    def pool(self, h, membership, nsamples, branch):
        width = h.shape[1]
        count = torch.bincount(membership, minlength=nsamples)
        sums = h.new_zeros(nsamples, width)
        sums.index_add_(0, membership, h)
        mean = sums / count.clamp_min(1)[:, None]
        maximum = h.new_full((nsamples, width), -torch.inf)
        maximum = maximum.scatter_reduce(0, membership[:, None].expand(-1, width), h,
                                         reduce='amax', include_self=True)
        maximum = torch.where(count[:, None] > 0, maximum, torch.zeros_like(maximum))
        pooled = torch.cat((mean, maximum, torch.log1p(count.float())[:, None]), 1)
        return torch.where(count[:, None] > 0, pooled, self.empty[branch].expand(nsamples, -1)), count

    def forward(self, batch):
        variant, seq, quality, family, allele, group, membership, edges, scores, nsamples = batch
        h = self.encoder(torch.cat((variant, seq, quality, self.family_embedding(family), self.allele_embedding(allele)), 1))
        all_pool, _ = self.pool(h, membership, nsamples, 0)
        z_all = self.set_project(all_pool)
        mapped = group.eq(0)
        # Mapping status changes membership only in the STRING branch.
        g = h[mapped]
        remap = torch.full((len(h),), -1, dtype=torch.long, device=h.device)
        remap[mapped] = torch.arange(len(g), device=h.device)
        valid = mapped[edges].all(0)
        e, s = remap[edges[:, valid]], scores[valid]
        if self.mode not in ('B', 'D'):
            e, s = e[:, :0], s[:0]
        for layer in self.layers:
            g = self.dropout(layer(g, e, s))
        graph_pool, count = self.pool(g, membership[mapped], nsamples, 1)
        z_graph = self.graph_project(graph_pool)
        if self.mode == 'A':
            z_graph = torch.zeros_like(z_graph)
        if self.mode == 'B':
            z_all = torch.zeros_like(z_all)
        # A excludes even the mapped-missing signal.
        missing = (count == 0).float()[:, None] if self.mode != 'A' else count.new_zeros((nsamples, 1), dtype=torch.float)
        pred = self.head(torch.cat((z_all, z_graph, missing), 1))
        return pred[:, 0], torch.nn.functional.softplus(pred[:, 1])+.1
