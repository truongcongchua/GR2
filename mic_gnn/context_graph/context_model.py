"""Set branch + gene-context graph branch (G1). Same encoder, pooling and head as dual_model."""
import sys
from pathlib import Path

import torch
from torch import nn

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'baselines'))
sys.path.insert(0, str(ROOT / 'mic_gnn/shared_encoder'))
from run_m6 import GatedLayer
from dual_model import DualProteinModel

MODES = {'set_only': 'set branch only (no context branch)',
         'no_edges': 'set + context branch, edges removed (each gene processed alone)',
         'shuffled': 'set + context branch, gene identities permuted per isolate (same graph structure, wrong genes)',
         'real': 'set + context branch with real gene-context edges'}


class ContextProteinModel(DualProteinModel):
    """Reuses DualProteinModel.pool/encoder/head; the second branch runs over ALL proteins of the isolate."""

    def __init__(self, families, alleles, variant_dim, quality_dim, width=64, mode='real'):
        if mode not in MODES:
            raise ValueError('unknown mode')
        super().__init__(families, alleles, variant_dim, quality_dim, width, mode='A')  # parent 'A': no STRING branch; unused here
        self.mode = mode
        self.context_in = nn.Linear(2, width)   # how much neighbourhood exists on each side of the contig

    def forward(self, batch):
        variant, seq, quality, family, allele, group, membership, _, _, nsamples, ctx_edges, ctx_attr, ctx_node, perm = batch
        h = self.encoder(torch.cat((variant, seq, quality, self.family_embedding(family), self.allele_embedding(allele)), 1))
        z_all = self.set_project(self.pool(h, membership, nsamples, 0)[0])
        if self.mode == 'set_only':
            z_graph = torch.zeros_like(z_all)
            missing = z_all.new_zeros(nsamples, 1)
        else:
            g = h + self.context_in(ctx_node)
            if self.mode == 'shuffled':
                g = g[perm]     # same graph, shuffled gene identities
            if self.mode == 'no_edges':
                e, s = ctx_edges[:, :0], ctx_attr[:0]
            else:
                e, s = ctx_edges, ctx_attr
            for layer in self.layers:
                g = self.dropout(layer(g, e, s))
            z_graph = self.graph_project(self.pool(g, membership, nsamples, 1)[0])
            missing = z_all.new_zeros(nsamples, 1)
        pred = self.head(torch.cat((z_all, z_graph, missing), 1))
        return pred[:, 0], torch.nn.functional.softplus(pred[:, 1])+.1
