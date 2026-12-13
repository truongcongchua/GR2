"""Summarise G1 runs: overall validation metrics and NLL stratified by carbapenemase presence."""
import argparse, csv, json, statistics, sys
from pathlib import Path
import torch
ROOT = Path(__file__).resolve().parents[2]
NAMES = {'set_only': 'Chỉ nhánh tập', 'no_edges': 'Không cạnh', 'shuffled': 'Cạnh xáo trộn', 'real': 'Cạnh thật'}
CARB_ALLELES = torch.tensor([16, 22, 23, 40, 59, 75]); CARB_FAMILIES = torch.tensor([328, 330])


def main():
    p = argparse.ArgumentParser(); p.add_argument('--run', type=Path, required=True)
    p.add_argument('--inputs', type=Path, default=ROOT / 'mic_gnn/shared_encoder/exploratory_seed42')
    a = p.parse_args()
    pg = torch.load(a.inputs / 'protein_graphs.pt', weights_only=True, map_location='cpu')['graphs']
    carb = {s: bool(torch.isin(g['allele'], CARB_ALLELES).any() or torch.isin(g['family'], CARB_FAMILIES).any()) for s, g in pg.items()}
    lines = ['| Mode | NLL (3 seeds) | NLL carbapenemase+ | NLL carbapenemase− | MAE exact log₂ | EA exact | best epochs |', '|---|---|---|---|---|---|---|']
    summary = {}
    for mode in NAMES:
        if not (a.run / mode).exists(): continue
        per = {'all': [], 'pos': [], 'neg': [], 'mae': [], 'ea': [], 'ep': []}
        for sd in sorted((a.run / mode).glob('seed*')):
            if not (sd / 'results.json').exists(): continue
            res = json.loads((sd / 'results.json').read_text())
            rows = [r for r in csv.DictReader((sd / 'predictions.tsv').open(), delimiter='\t') if r['split'] == 'validation']
            per['all'].append(res['metrics']['validation']['nll'])
            per['pos'].append(statistics.mean(float(r['nll']) for r in rows if carb[r['sample_id']]))
            per['neg'].append(statistics.mean(float(r['nll']) for r in rows if not carb[r['sample_id']]))
            per['mae'].append(res['metrics']['validation']['exact_mae_log2']); per['ea'].append(res['metrics']['validation']['exact_EA'])
            per['ep'].append(res['best_epoch'])
        if not per['all']: continue
        f = lambda v: f'{statistics.mean(v):.3f} ± {statistics.stdev(v):.3f}' if len(v) > 1 else f'{v[0]:.3f}'
        lines.append(f"| {NAMES[mode]} (`{mode}`) | {f(per['all'])} | {f(per['pos'])} | {f(per['neg'])} | {f(per['mae'])} | {f(per['ea'])} | {per['ep']} |")
        summary[mode] = {k: v for k, v in per.items()}
    (a.run / 'analysis.md').write_text('\n'.join(lines)+'\n'); (a.run / 'analysis.json').write_text(json.dumps(summary, indent=1)+'\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    main()
