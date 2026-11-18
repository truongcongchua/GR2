"""Precheck for idea 1d (feature interactions): does a pairwise or nonlinear model
on AMRFinder gene presence beat a purely additive one, on all 20 drugs?

Models (same input, same censored Normal NLL, macro over drugs, full batch):
  additive : mu_d = b_d + w_d . x                (no interaction)
  fm       : additive + per-drug factorization machine term (rank k)
  mlp      : one hidden layer, shared across drugs, 2*D outputs
Exploratory only: validation of exploratory_species_qc_seed42, test never read.
"""
import argparse
import csv
import json
import sys
from pathlib import Path

import torch
from torch import nn

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'mic_gnn/graph_model'))
from mic_loss import normal_mic_nll, macro_drug_nll  # noqa: E402

AMR = Path('/media/data3/users/huydd/amrfinder_result_rawdata/result-csv/result.csv')
AMR_TXT = Path('/media/data3/users/huydd/amrfinder_result_rawdata/result-txt')
KINDS = {'exact': 0, 'left_censored': 1, 'right_censored': 2, 'interval_censored': 3}


def read(path, sep='\t'):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter=sep))


def load(split_name, point=False):
    eligible = {r['sample_id'] for r in read(ROOT / 'mic_gnn/data/manifests/sample_manifest.tsv')
                if r['genome_eligible'] == 'true'}
    splits = {r['sample_id']: r['split'] for r in
              read(ROOT / f'mic_gnn/data/splits/{split_name}/genome_splits.tsv') if r['sample_id'] in eligible}
    ids = sorted(splits)
    sid = {s: i for i, s in enumerate(ids)}
    rows = read(AMR, ',')
    key = next(iter(rows[0]))
    by_id = {r[key]: r for r in rows}
    names = [n for n in rows[0] if n != key]
    x = torch.tensor([[float(by_id[s][n]) for n in names] for s in ids])
    if point:  # AMRFinder POINT / POINT_DISRUPT calls, absent from result.csv
        calls = {}
        for s in ids:
            with open(AMR_TXT / f'{s}_amr.txt') as f:
                calls[s] = {r['Element symbol'] for r in csv.DictReader(f, delimiter='\t')
                            if r['Subtype'].startswith('POINT')}
        pnames = sorted(set().union(*calls.values()))
        x = torch.cat([x, torch.tensor([[float(n in calls[s]) for n in pnames] for s in ids])], 1)
        names = names + ['POINT:' + n for n in pnames]
    tr = torch.tensor([splits[s] == 'train' for s in ids])
    keep = x[tr].sum(0) > 0  # features chosen on train only
    x, names = x[:, keep], [n for n, k in zip(names, keep) if k]
    targets = [r for r in read(ROOT / 'mic_gnn/data/targets/mic_targets.tsv') if r['sample_id'] in splits
               and r['pre_qc_target_eligible'] == 'true' and r['eligible_mic'] == 'true']
    drugs = sorted({r['antibiotic_id'] for r in targets})
    did = {d: i for i, d in enumerate(drugs)}
    batches = {}
    for part in ('train', 'validation'):
        rr = [r for r in targets if splits[r['sample_id']] == part]
        batches[part] = tuple(torch.tensor(v) for v in (
            [sid[r['sample_id']] for r in rr], [did[r['antibiotic_id']] for r in rr],
            [KINDS[r['observation_type']] for r in rr],
            [float(r['log2_lower']) for r in rr], [float(r['log2_upper']) for r in rr]))
    return x, names, drugs, batches, ids


class Model(nn.Module):
    def __init__(self, kind, p, d, rank=4, hidden=64):
        super().__init__()
        self.kind, self.d = kind, d
        if kind == 'mlp':
            self.net = nn.Sequential(nn.Linear(p, hidden), nn.ReLU(), nn.Dropout(.2), nn.Linear(hidden, 2 * d))
        else:
            self.lin = nn.Linear(p, 2 * d)
        if kind == 'fm':
            self.v = nn.Parameter(0.01 * torch.randn(d, p, rank))

    def forward(self, x):
        out = (self.net(x) if self.kind == 'mlp' else self.lin(x)).reshape(len(x), self.d, 2)
        mu, s = out[..., 0], out[..., 1]
        if self.kind == 'fm':
            xv = torch.einsum('np,dpk->ndk', x, self.v)
            x2v2 = torch.einsum('np,dpk->ndk', x * x, self.v * self.v)
            mu = mu + 0.5 * (xv.square() - x2v2).sum(-1)
        return mu, nn.functional.softplus(s) + .1


def nll_of(model, x, batch):
    si, di, k, lo, up = batch
    mu, sigma = model(x)
    nll = normal_mic_nll(mu[si, di], sigma[si, di], k, lo, up)
    return macro_drug_nll(nll, di), nll, di


def run(kind, seed, x, drugs, batches, epochs, patience, wd, device):
    torch.manual_seed(seed)
    m = Model(kind, x.shape[1], len(drugs)).to(device)
    opt = torch.optim.Adam(m.parameters(), lr=.003, weight_decay=wd)
    best, best_ep, state = float('inf'), 0, None
    for ep in range(1, epochs + 1):
        m.train(); opt.zero_grad()
        loss, *_ = nll_of(m, x, batches['train'])
        loss.backward(); opt.step(); m.eval()
        with torch.no_grad():
            val, *_ = nll_of(m, x, batches['validation'])
        if val.item() < best:
            best, best_ep, state = val.item(), ep, {k: v.clone() for k, v in m.state_dict().items()}
        elif ep - best_ep >= patience:
            break
    m.load_state_dict(state); m.eval()
    with torch.no_grad():
        val, nll, di = nll_of(m, x, batches['validation'])
        mu, sigma = m(x)
    si, _, k, lo, up = batches['validation']
    per = {drugs[d]: nll[di == d].mean().item() for d in range(len(drugs))}
    pred = [t.cpu() for t in (si, di, k, lo, up, mu[si, di], sigma[si, di], nll)]
    return {'macro': val.item(), 'best_epoch': best_ep, 'per_drug': per}, pred


def save_predictions(path, pred, ids, drugs):
    """Same layout as train.py predictions.tsv (validation rows), so paired_bootstrap.py / report.py can read it."""
    path.mkdir(parents=True, exist_ok=True)
    with (path / 'predictions.tsv').open('w') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(['sample_id', 'drug', 'split', 'kind', 'log2_lower', 'log2_upper', 'mu', 'sigma', 'nll'])
        for si, di, k, lo, up, mu, sg, nl in zip(*(t.tolist() for t in pred)):
            w.writerow([ids[si], drugs[di], 'validation', k, lo, up, mu, sg, nl])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--split', default='exploratory_species_qc_seed42')
    ap.add_argument('--epochs', type=int, default=4000)
    ap.add_argument('--patience', type=int, default=300)
    ap.add_argument('--wd', type=float, default=1e-4)
    ap.add_argument('--point', action='store_true')
    ap.add_argument('--device', default='cuda:0')
    ap.add_argument('--kinds', nargs='+', default=['additive', 'fm', 'mlp'])
    ap.add_argument('--output', type=Path, required=True)
    ap.add_argument('--save-predictions', type=Path, help='run dir: writes <dir>/<name>/seed<s>/predictions.tsv')
    ap.add_argument('--name-suffix', default='')
    ap.add_argument('--threads', type=int, default=0)
    a = ap.parse_args()
    if a.threads:
        torch.set_num_threads(a.threads)
    x, names, drugs, batches, ids = load(a.split, a.point)
    x = x.to(a.device)
    batches = {k: tuple(t.to(a.device) for t in v) for k, v in batches.items()}
    res = {'feature_names': names, 'device': a.device, 'split': a.split, 'point': a.point, 'wd': a.wd, 'features': len(names), 'drugs': drugs, 'runs': {}}
    for kind in a.kinds:
        for seed in (42, 43, 44):
            r, pred = run(kind, seed, x, drugs, batches, a.epochs, a.patience, a.wd, a.device)
            res['runs'][f'{kind}_s{seed}'] = r
            if a.save_predictions:
                save_predictions(a.save_predictions / f'locus_{kind}{a.name_suffix}' / f'seed{seed}', pred, ids, drugs)
            print(kind, seed, round(r['macro'], 4), 'epoch', r['best_epoch'], flush=True)
    a.output.write_text(json.dumps(res, indent=1))


if __name__ == '__main__':
    main()
