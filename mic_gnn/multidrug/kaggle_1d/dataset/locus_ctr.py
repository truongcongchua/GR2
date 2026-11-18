"""Idea 1d: CTR-style feature-interaction models on the locus set (AMRFinder genes + point mutations), 20 drugs.

Self-contained (numpy + torch only), runs on CPU or GPU (Kaggle included). Input: locus_bundle.npz from
export_locus_bundle.py (train + validation only; no test data). Loss: censored Normal NLL on log2 MIC, macro over
drugs (same as mic_gnn/graph_model/mic_loss.py). Checkpoint = best validation macro NLL (as the other runs).

Models (design table of "Idea 1d - Tuong tac dac trung tren tap locus.md"):
  additive        L1  mu_d = b_d + w_d . x                               (no interaction)
  mlp             L3  one hidden layer                                    (implicit interactions)
  dcnv2           L5  DCN-V2 cross layers x0 * (W x_l + b) + x_l, parallel with an MLP
  gdcn            L5  gated cross (GDCN): x0 * (W x_l + b) * sigmoid(Wg x_l + bg) + x_l
  autoint         L6  self-attention over the isolate's present loci (tokens) + CLS token
  autoint_uniform L6 control: same, attention weights fixed to uniform (no learned interaction structure)
  fignn           L6  Fi-GNN: GAT-style edge attention between present loci, GRU node update, attentive readout
  fignn_uniform   L6 control: same, edge weights fixed to uniform

  python locus_ctr.py --bundle locus_bundle.npz --output out_1d            # all models, wd 1e-4 1e-3, seeds 42-44
  python locus_ctr.py --bundle locus_bundle.npz --output out_1d --models mlp fignn --seeds 42
Outputs: <output>/locus_<model>_wd<wd>/seed<s>/predictions.tsv (validation rows, same layout as train.py, so
paired_bootstrap.py reads it), results.json, summary.tsv, interactions.tsv (attention models).
"""
import argparse, csv, json, math, time
from pathlib import Path
import numpy as np
import torch
from torch import nn
import torch.nn.functional as F


def normal_mic_nll(mu, sigma, kind, lower, upper):
    """Copy of mic_gnn/graph_model/mic_loss.normal_mic_nll. kind: 0 exact, 1 left, 2 right, 3 interval censored."""
    out = torch.empty_like(mu)
    e, l, r, i = kind == 0, kind == 1, kind == 2, kind == 3
    z = (lower[e] - mu[e]) / sigma[e]
    out[e] = sigma[e].log() + 0.5 * z.square() + 0.5 * math.log(2 * math.pi)
    out[l] = -torch.special.log_ndtr((upper[l] - mu[l]) / sigma[l])
    out[r] = -torch.special.log_ndtr((mu[r] - lower[r]) / sigma[r])
    a = (lower[i] - mu[i]) / sigma[i]; b = (upper[i] - mu[i]) / sigma[i]
    hi = torch.special.log_ndtr(torch.where(a > 0, -a, b)); lo = torch.special.log_ndtr(torch.where(a > 0, -b, a))
    out[i] = -(hi + torch.log(-torch.expm1(lo - hi)))
    return out


def macro(nll, drug, D):
    s = torch.zeros(D, device=nll.device).index_add_(0, drug, nll); n = torch.bincount(drug, minlength=D)
    return (s[n > 0] / n[n > 0]).mean()


# ---------------------------------------------------------------- models: all map X (N, p) -> mu, sigma (N, D)
DRUG_MEAN = None   # (D,) train mean of exact log2 MIC per drug; set by load_bundle. mu is an offset from it,
                   # as in MultiDrugModel (drug_mean_from_train), so every model starts at the per-drug mean.


class Head(nn.Module):
    def __init__(self, h, D):
        super().__init__(); self.D = D; self.lin = nn.Linear(h, 2 * D)
        self.register_buffer('drug_mean', DRUG_MEAN.clone())

    def forward(self, z):
        out = self.lin(z).view(len(z), self.D, 2)
        return self.drug_mean + out[..., 0], F.softplus(out[..., 1]) + .1


class Additive(nn.Module):
    def __init__(self, p, D, **_):
        super().__init__(); self.head = Head(p, D)

    def forward(self, x, tok=None):
        return self.head(x)


class MLP(nn.Module):
    def __init__(self, p, D, hidden=64, **_):
        super().__init__(); self.net = nn.Sequential(nn.Linear(p, hidden), nn.ReLU(), nn.Dropout(.2)); self.head = Head(hidden, D)

    def forward(self, x, tok=None):
        return self.head(self.net(x))


class Cross(nn.Module):
    """DCN-V2 (Wang et al., WWW 2021) cross network on the raw binary vector; gated=True gives GDCN (CIKM 2023)."""
    def __init__(self, p, D, layers=2, hidden=64, gated=False, **_):
        super().__init__()
        self.W = nn.ModuleList([nn.Linear(p, p) for _ in range(layers)])
        self.G = nn.ModuleList([nn.Linear(p, p) for _ in range(layers)]) if gated else None
        self.deep = nn.Sequential(nn.Linear(p, hidden), nn.ReLU(), nn.Dropout(.2))
        self.drop = nn.Dropout(.2); self.head = Head(p + hidden, D)

    def forward(self, x, tok=None):
        c = x
        for k, W in enumerate(self.W):
            inter = W(c)
            if self.G is not None:
                inter = inter * torch.sigmoid(self.G[k](c))
            c = x * inter + c
        return self.head(torch.cat((self.drop(c), self.deep(x)), 1))


class Tokens(nn.Module):
    """Present loci of each isolate as tokens (feature embedding), padded; index 0 = padding."""
    def __init__(self, p, d):
        super().__init__(); self.emb = nn.Embedding(p + 1, d, padding_idx=0)

    def forward(self, tok):
        ids, mask = tok
        return self.emb(ids), mask


class AttnLayer(nn.Module):
    def __init__(self, d, heads, uniform):
        super().__init__(); self.h, self.uniform = heads, uniform
        self.q, self.k, self.v, self.res = nn.Linear(d, d), nn.Linear(d, d), nn.Linear(d, d), nn.Linear(d, d)

    def forward(self, h, mask):
        N, L, d = h.shape; dh = d // self.h
        v = self.v(h).view(N, L, self.h, dh).transpose(1, 2)
        if self.uniform:
            s = h.new_zeros(N, self.h, L, L)
        else:
            q = self.q(h).view(N, L, self.h, dh).transpose(1, 2); k = self.k(h).view(N, L, self.h, dh).transpose(1, 2)
            s = q @ k.transpose(-1, -2) / dh ** .5
        s = s.masked_fill(~mask[:, None, None, :], -1e9)
        a = torch.softmax(s, -1)
        out = (a @ v).transpose(1, 2).reshape(N, L, d)
        return F.relu(out + self.res(h)), a.mean(1)          # AutoInt: residual projection, ReLU


class AutoInt(nn.Module):
    """AutoInt (Song et al., CIKM 2019) on present-locus tokens plus a learned CLS token read out to the head."""
    def __init__(self, p, D, d=32, layers=2, heads=4, uniform=False, **_):
        super().__init__(); self.tok = Tokens(p, d); self.cls = nn.Parameter(torch.zeros(1, 1, d))
        self.layers = nn.ModuleList([AttnLayer(d, heads, uniform) for _ in range(layers)])
        self.drop = nn.Dropout(.2); self.head = Head(d, D); self.last_attention = None

    def forward(self, x, tok):
        h, mask = self.tok(tok)
        h = torch.cat((self.cls.expand(len(h), -1, -1), h), 1); mask = torch.cat((mask.new_ones(len(h), 1), mask), 1)
        for layer in self.layers:
            h, a = layer(h, mask)
        self.last_attention = a[:, 1:, 1:]                   # token-token attention of the last layer (CLS removed)
        return self.head(self.drop(h[:, 0]))


class FiGNN(nn.Module):
    """Fi-GNN (Li et al., CIKM 2019): fully connected graph over the isolate's present loci, GAT-style edge
    attention, GRU state update with residual to the initial embedding, attentive readout of per-node outputs."""
    def __init__(self, p, D, d=32, steps=2, uniform=False, **_):
        super().__init__(); self.tok = Tokens(p, d); self.steps, self.uniform, self.D = steps, uniform, D
        self.register_buffer('drug_mean', DRUG_MEAN.clone())
        self.a_src, self.a_dst = nn.Linear(d, 1, bias=False), nn.Linear(d, 1, bias=False)
        self.msg = nn.Linear(d, d); self.gru = nn.GRUCell(d, d)
        self.node_w = nn.Sequential(nn.Linear(d, d), nn.ReLU(), nn.Linear(d, 1))
        self.node_out = nn.Sequential(nn.Dropout(.2), nn.Linear(d, 2 * D)); self.last_attention = None; self.last_node_weight = None

    def forward(self, x, tok):
        h0, mask = self.tok(tok); N, L, d = h0.shape
        pair = mask[:, :, None] & mask[:, None, :] & ~torch.eye(L, dtype=torch.bool, device=h0.device)[None]
        h = h0
        for _ in range(self.steps):
            s = h.new_zeros(N, L, L) if self.uniform else F.leaky_relu(self.a_src(h) + self.a_dst(h).transpose(1, 2), .2)
            A = torch.softmax(s.masked_fill(~pair, -1e9), -1) * pair.any(-1, keepdim=True)   # isolated node: no message
            m = A @ self.msg(h)
            h = self.gru(m.reshape(N * L, d), h.reshape(N * L, d)).view(N, L, d) + h0
        w = torch.softmax(self.node_w(h).squeeze(-1).masked_fill(~mask, -1e9), -1)       # node importance
        out = (w[..., None] * self.node_out(h)).sum(1).view(N, self.D, 2)
        self.last_attention, self.last_node_weight = A, w
        return self.drug_mean + out[..., 0], F.softplus(out[..., 1]) + .1


MODELS = {'additive': (Additive, {}, 3e-3), 'mlp': (MLP, {}, 3e-3),
          'dcnv2': (Cross, {}, 3e-3), 'gdcn': (Cross, {'gated': True}, 3e-3),
          'autoint': (AutoInt, {}, 1e-3), 'autoint_uniform': (AutoInt, {'uniform': True}, 1e-3),
          'fignn': (FiGNN, {}, 1e-3), 'fignn_uniform': (FiGNN, {'uniform': True}, 1e-3)}


# ---------------------------------------------------------------- data, training, outputs
def load_bundle(path, device):
    z = np.load(path, allow_pickle=False)
    X = torch.tensor(z['X'], dtype=torch.float32)
    Lmax = int(X.sum(1).max())
    ids = torch.zeros(len(X), Lmax, dtype=torch.long); mask = torch.zeros(len(X), Lmax, dtype=torch.bool)
    for i, row in enumerate(X):
        f = torch.nonzero(row).flatten(); ids[i, :len(f)] = f + 1; mask[i, :len(f)] = True
    parts = {p: tuple(torch.tensor(z[f'{p}_{k}']).to(device) for k in ('sample', 'drug', 'kind', 'lower', 'upper'))
             for p in ('train', 'validation')}
    meta = {k: [str(v) for v in z[k]] for k in ('feature_names', 'drugs', 'sample_ids', 'drug_group')}
    global DRUG_MEAN
    k, lo, d = z['train_kind'], z['train_lower'], z['train_drug']; D = len(meta['drugs'])
    DRUG_MEAN = torch.tensor([float(lo[(d == j) & (k == 0)].mean()) if ((d == j) & (k == 0)).any() else 0. for j in range(D)])
    return X.to(device), (ids.to(device), mask.to(device)), parts, meta


def evaluate(model, X, tok, part, D):
    si, di, k, lo, up = part
    mu, sigma = model(X, tok)
    nll = normal_mic_nll(mu[si, di], sigma[si, di], k, lo, up)
    return macro(nll, di, D), nll, mu[si, di], sigma[si, di]


def interactions(model, tok, sample_rows, names, out, top=40):
    """Mean attention between pairs of present loci over validation isolates (and Fi-GNN node weights)."""
    if getattr(model, 'last_attention', None) is None:
        return
    ids, mask = tok; A = model.last_attention.detach()
    acc, cnt = {}, {}
    for i in sample_rows.tolist():
        f = ids[i][mask[i]].tolist(); n = len(f); a = A[i, :n, :n].cpu().numpy()
        for x in range(n):
            for y in range(n):
                if x != y:
                    key = (f[x] - 1, f[y] - 1); acc[key] = acc.get(key, 0.) + a[x, y]; cnt[key] = cnt.get(key, 0) + 1
    rows = sorted(((acc[k] / cnt[k], cnt[k], k) for k in acc if cnt[k] >= 5), reverse=True)[:top]
    with (out / 'interactions.tsv').open('w') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n'); w.writerow(['from_locus', 'to_locus', 'mean_attention', 'isolates'])
        for v, c, (x, y) in rows:
            w.writerow([names[x], names[y], round(float(v), 4), c])
    if getattr(model, 'last_node_weight', None) is not None:
        W = model.last_node_weight.detach(); nw, nc = {}, {}
        for i in sample_rows.tolist():
            f = ids[i][mask[i]].tolist()
            for x, fid in enumerate(f):
                nw[fid - 1] = nw.get(fid - 1, 0.) + float(W[i, x]); nc[fid - 1] = nc.get(fid - 1, 0) + 1
        with (out / 'node_weights.tsv').open('w') as f:
            w = csv.writer(f, delimiter='\t', lineterminator='\n'); w.writerow(['locus', 'mean_node_weight', 'isolates'])
            for fid in sorted(nw, key=lambda k: -nw[k] / nc[k]):
                w.writerow([names[fid], round(nw[fid] / nc[fid], 4), nc[fid]])


def run(name, wd, seed, X, tok, parts, meta, a, out):
    cls, kw, lr = MODELS[name]
    D = len(meta['drugs']); torch.manual_seed(seed); np.random.seed(seed)
    model = cls(X.shape[1], D, **kw).to(a.device)
    opt = torch.optim.Adam(model.parameters(), lr=a.lr or lr, weight_decay=wd)
    best, best_ep, state, t0 = float('inf'), 0, None, time.time()
    for ep in range(1, a.epochs + 1):
        model.train(); opt.zero_grad()
        loss, *_ = evaluate(model, X, tok, parts['train'], D)
        loss.backward(); nn.utils.clip_grad_norm_(model.parameters(), 5.); opt.step()
        model.eval()
        with torch.no_grad():
            val, *_ = evaluate(model, X, tok, parts['validation'], D)
        if not torch.isfinite(val):
            raise ValueError('nonfinite validation loss')
        if val.item() < best:
            best, best_ep, state = val.item(), ep, {k: v.detach().clone() for k, v in model.state_dict().items()}
        elif ep - best_ep >= a.patience:
            break
    model.load_state_dict(state); model.eval()
    with torch.no_grad():
        val, nll, mu, sigma = evaluate(model, X, tok, parts['validation'], D)
        tr, *_ = evaluate(model, X, tok, parts['train'], D)
    si, di, k, lo, up = parts['validation']
    out.mkdir(parents=True, exist_ok=True)
    with (out / 'predictions.tsv').open('w') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(['sample_id', 'drug', 'split', 'kind', 'log2_lower', 'log2_upper', 'mu', 'sigma', 'nll'])
        for row in zip(si.tolist(), di.tolist(), k.tolist(), lo.tolist(), up.tolist(), mu.tolist(), sigma.tolist(), nll.tolist()):
            w.writerow([meta['sample_ids'][row[0]], meta['drugs'][row[1]], 'validation', *row[2:]])
    with torch.no_grad():
        interactions(model, tok, torch.unique(si), meta['feature_names'], out)
    per = {meta['drugs'][d]: nll[di == d].mean().item() for d in range(D)}
    res = {'model': name, 'wd': wd, 'seed': seed, 'lr': a.lr or lr, 'best_epoch': best_ep, 'epochs_run': ep,
           'seconds': round(time.time() - t0, 1), 'parameters': sum(p.numel() for p in model.parameters()),
           'train_macro_nll': tr.item(), 'validation_macro_nll': val.item(), 'validation_per_drug': per}
    (out / 'results.json').write_text(json.dumps(res, indent=1) + '\n')
    return res


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--bundle', type=Path, required=True); p.add_argument('--output', type=Path, required=True)
    p.add_argument('--models', nargs='+', default=list(MODELS), choices=list(MODELS))
    p.add_argument('--wds', nargs='+', type=float, default=[1e-4, 1e-3])
    p.add_argument('--seeds', nargs='+', type=int, default=[42, 43, 44])
    p.add_argument('--epochs', type=int, default=4000); p.add_argument('--patience', type=int, default=300)
    p.add_argument('--lr', type=float, default=0., help='override the per-model default learning rate')
    p.add_argument('--device', default='cuda' if torch.cuda.is_available() else 'cpu')
    a = p.parse_args()
    X, tok, parts, meta = load_bundle(a.bundle, a.device)
    print('device', a.device, '| isolates', len(X), '| loci', X.shape[1], '| max present loci', tok[0].shape[1], flush=True)
    a.output.mkdir(parents=True, exist_ok=True)
    summary = a.output / 'summary.tsv'
    done = set()
    if summary.exists():
        done = {(r['model'], float(r['wd']), int(r['seed'])) for r in csv.DictReader(summary.open(), delimiter='\t')}
    else:
        summary.write_text('model\twd\tseed\tvalidation_macro_nll\ttrain_macro_nll\tbest_epoch\tseconds\tparameters\n')
    for name in a.models:
        for wd in a.wds:
            for seed in a.seeds:
                if (name, wd, seed) in done:
                    continue
                r = run(name, wd, seed, X, tok, parts, meta, a, a.output / f'locus_{name}_wd{wd:g}' / f'seed{seed}')
                with summary.open('a') as f:
                    f.write(f"{name}\t{wd:g}\t{seed}\t{r['validation_macro_nll']:.5f}\t{r['train_macro_nll']:.5f}\t{r['best_epoch']}\t{r['seconds']}\t{r['parameters']}\n")
                print(f"{name:16s} wd {wd:g} seed {seed}: val macro NLL {r['validation_macro_nll']:.4f} (epoch {r['best_epoch']}, {r['seconds']} s)", flush=True)


if __name__ == '__main__':
    main()
