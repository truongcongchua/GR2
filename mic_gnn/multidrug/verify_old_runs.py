"""Check that existing runs still reproduce with the current code: load each saved best.pt, recompute the validation
macro NLL and compare with the stored results.json. Inference only (no training); test is never read.

  python verify_old_runs.py --run runs/g1v2_all20_species_qc:attn_set:42 --run runs/mlgcn_species_qc:mlgcn_class:42
"""
import argparse, importlib.util, json, sys
from pathlib import Path
import numpy as np
import torch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from data import load_inputs, drug_mean_from_train      # imports the shared_encoder 'train' module first
from model import MultiDrugModel
_spec = importlib.util.spec_from_file_location('multidrug_train', HERE / 'train.py')   # avoid the 'train' name clash
T = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(T)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--run', action='append', required=True, help='run_dir:config:seed')
    p.add_argument('--inputs', type=Path, default=T.ROOT / 'mic_gnn/shared_encoder/exploratory_seed42')
    p.add_argument('--context', type=Path, default=HERE / 'ctx_r5_seed42')
    p.add_argument('--device', default='cuda:0')
    p.add_argument('--batch-size', type=int, default=16)
    a = p.parse_args()
    data = load_inputs(a.inputs, a.context, a.device)
    npz = np.load(HERE / 'drug_features.npz')
    feats = {k: torch.from_numpy(npz[k]) for k in ('onehot', 'group', 'mol')}
    feats['molid'] = torch.cat((feats['mol'], feats['onehot']), 1)
    worst = 0.
    for spec in a.run:
        run, name, seed = spec.split(':'); out = HERE / run / name / f'seed{seed}'
        ck = torch.load(out / 'best.pt', weights_only=True, map_location=a.device)
        model = MultiDrugModel(drug_feat=feats[T.CONFIGS[name][2]], drug_mean=drug_mean_from_train(data), **ck['model_args']).to(a.device)
        model.load_state_dict(ck['state_dict'])
        cat, _ = T.evaluate(model, data, data['parts']['validation'], a, seed=int(seed))
        now = T.summarize(cat, data['parts']['validation'], data['drugs'])['macro_nll']
        stored = json.loads((out / 'results.json').read_text())['metrics']['validation']['macro_nll']
        worst = max(worst, abs(now - stored))
        print(f'{run} {name} seed{seed}: stored {stored:.6f} recomputed {now:.6f} diff {now-stored:+.2e}', flush=True)
    print('max abs diff', f'{worst:.2e}', 'OK' if worst < 1e-4 else 'MISMATCH')


if __name__ == '__main__':
    main()
