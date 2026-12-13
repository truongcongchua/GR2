"""Does the E1 base model (graph+dropnode+bins = e1_disc) USE the within-gene information it is given? (2026-12-02)

Inference-time ablation, no training: load each best.pt of runs/cpu_idea10_e/T1_real_e1_disc (5 Mash folds x 3 seeds), perturb the
validation inputs, write probs.tsv + per-pair interval NLL. A large loss increase = the model relies on that input.

Variants (all shuffles are over the validation isolates of the fold, fixed rng per fold/seed):
  base          unchanged (must reproduce predictions.tsv nll_interval)
  allele_shuf   AMRFinder allele id permuted among proteins of the SAME family (family presence and copy number kept)
  variant_shuf  variant-vs-reference vector id permuted within family
  seq_shuf      CNN sequence embedding id permuted within family
  protein_shuf  allele + variant + seq + quality permuted jointly within family = only "which family, how many copies" remains
  pm_shuf       point-mutation node lists permuted across isolates
  pm_none       all point-mutation nodes removed
  presence_only protein_shuf + pm_shuf
  variant_pm    variant_shuf + pm_none (are the two paths substitutes for the same information, or complementary?)

  python data_check/ablate_inputs.py --folds 0 --out runs/ablate_e1_inputs        (one process per fold)
"""
import argparse, copy, csv, sys
from pathlib import Path
import numpy as np
import torch

HERE = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(HERE))
import train_big as tb
from big_model import BigGraphModel

RUN = HERE / 'runs/cpu_idea10_e/T1_real_e1_disc'
VARIANTS = ['base', 'allele_shuf', 'variant_shuf', 'seq_shuf', 'protein_shuf', 'pm_shuf', 'pm_none', 'presence_only', 'variant_pm']
PROT_KEYS = {'allele_shuf': ('allele',), 'variant_shuf': ('variant',), 'seq_shuf': ('seq',), 'variant_pm': ('variant',),
             'protein_shuf': ('allele', 'variant', 'seq', 'quality'), 'presence_only': ('allele', 'variant', 'seq', 'quality')}


def perturb(comp, val, variant, rng):
    comp = {s: dict(comp[s]) for s in val}
    keys = PROT_KEYS.get(variant, ())
    if keys:
        fam = np.concatenate([comp[s]['family'].numpy() for s in val])
        owner = np.concatenate([[i] * len(comp[s]['family']) for i, s in enumerate(val)]).astype(int)
        local = np.concatenate([np.arange(len(comp[s]['family'])) for s in val])
        src = np.arange(len(fam))
        for f in np.unique(fam):
            idx = np.flatnonzero(fam == f); src[idx] = idx[rng.permutation(len(idx))]
        for k in keys:
            allv = torch.cat([comp[s][k] for s in val])[torch.from_numpy(src)]
            for i, s in enumerate(val):
                comp[s][k] = allv[torch.from_numpy(np.flatnonzero(owner == i))]
        assert (local >= 0).all()
    if variant in ('pm_shuf', 'presence_only'):
        order = rng.permutation(len(val))
        pms = [(comp[val[j]]['pm'], comp[val[j]]['gid_pm']) for j in order]
        for s, (p, g) in zip(val, pms):
            comp[s]['pm'], comp[s]['gid_pm'] = p, g
    if variant in ('pm_none', 'variant_pm'):
        for s in val:
            comp[s]['pm'] = comp[s]['pm'][:0]; comp[s]['gid_pm'] = comp[s]['gid_pm'][:0]
    return comp


def run(model, data, comp, val, drugs, path, bs=16):
    with torch.no_grad(), (path / 'probs.tsv').open('w') as fp, (path / 'predictions.tsv').open('w') as fn:
        fp.write('sample_id\tdrug\tprobs\n')
        fn.write('sample_id\tdrug\tsplit\tnll_interval\n')   # same columns paired_bootstrap_folds.py reads
        for j in range(0, len(val), bs):
            ids = val[j:j+bs]
            b, labels = tb.make_batch(ids, data, comp, 'cpu', torch.Generator().manual_seed(0))
            mu, sigma = model(b)
            p = torch.softmax(model.dist_out + model.disc_bias[None], -1)
            iv, drug, m = tb.pair_nll(model, mu, sigma, labels, True)
            sidx = torch.arange(len(ids))[:, None].expand_as(m)[m]
            for k in range(len(iv)):
                fn.write(f'{ids[int(sidx[k])]}\t{drugs[int(drug[k])]}\tvalidation\t{float(iv[k]):.6g}\n')
            for i in range(len(ids)):
                for d in range(m.shape[1]):
                    if m[i, d]:
                        fp.write(f"{ids[i]}\t{drugs[d]}\t{';'.join(f'{x:.5g}' for x in p[i, d].tolist())}\n")


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--folds', nargs='+', type=int, default=[0, 1, 2, 3, 4])
    ap.add_argument('--seeds', nargs='+', type=int, default=[42, 43, 44]); ap.add_argument('--out', type=Path, required=True)
    ap.add_argument('--threads', type=int, default=2); ap.add_argument('--variants', nargs='+', default=VARIANTS)
    a = ap.parse_args(); torch.set_num_threads(a.threads)
    data = tb.load_inputs(HERE.parents[1] / 'mic_gnn/shared_encoder/exploratory_seed42', HERE / 'ctx_r5_seed42', 'cpu')
    big = torch.load(HERE / 'big_graph_k3/big_graph.pt', weights_only=True, map_location='cpu')
    folds = tb.load_folds(HERE.parents[1] / 'mic_gnn/data/splits/mash_cv5_seed42')
    npz = np.load(HERE / 'drug_features.npz'); drug_feat = torch.from_numpy(npz['onehot'])
    for fold in a.folds:
        parts = tb.fold_parts(data, folds, fold); data['parts'] = parts; val = parts['validation']
        vocab = tb.node_set('T1', parts['train'], big, HERE / 'runs/rank_prior_v2')
        comp0 = tb.compact(big, data, val, vocab, 'cpu')
        for seed in a.seeds:
            ck = torch.load(RUN / f'fold{fold}/seed{seed}/best.pt', weights_only=False, map_location='cpu')
            model = BigGraphModel(drug_feat=drug_feat, drug_mean=tb.drug_mean_from_train(data), **ck['model_args'])
            model.load_state_dict(ck['state_dict']); model.eval()
            for v in a.variants:
                out = a.out / v / f'fold{fold}' / f'seed{seed}'; out.mkdir(parents=True, exist_ok=True)
                (out / 'bins.json').write_text((RUN / f'fold{fold}/seed{seed}/bins.json').read_text())
                rng = np.random.default_rng(1000 * fold + seed)
                run(model, data, perturb(comp0, val, v, rng), val, data['drugs'], out)
                print('done', v, fold, seed, flush=True)


if __name__ == '__main__':
    main()
