"""Which BLOCK of the 242-dim variant vector does the E1 base model actually use? (2026-12-02)

Follow-up to data_check/ablate_inputs.py, which showed the whole variant vector is worth +0.048 interval NLL.
The vector (shared_encoder/features.py) is four blocks:
    0:18    scalars      identity, coverage, length ratio, truncation, internal stop, ...  (gene-level quality)
   18:146   event hash   signed BLAKE2b(family|type|exact position|ref|alt) % 128           (exact mutation identity)
  146:194   type x pos   6 event types x 8 relative-position bins                           (coarse position)
  194:242   ref/alt      pooled one-hots of the reference and alternate residues
The hash block is the only one that can name a specific residue change such as gyrA S83I, but 899,818 distinct
(family, event) keys share 128 bins (~7,030 per bin), so each bin is a sum over thousands of unrelated events.
If the hash block turns out to carry little, a collision-free encoding of the AMRFinder catalog positions is worth trying;
if it carries a lot, the model is already reading mutations out of it.

Same protocol as ablate_inputs.py: no training, shuffle the variant id among proteins of the SAME family on the
validation isolates, but write back only the chosen column block, so every other block keeps its true value.

  python data_check/ablate_variant_blocks.py --folds 0 --out runs/ablate_e1_vblocks
"""
import argparse, sys
from pathlib import Path
import numpy as np
import torch

HERE = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(HERE)); sys.path.insert(0, str(Path(__file__).resolve().parent))
import train_big as tb
from big_model import BigGraphModel
from ablate_inputs import RUN, run as write_run

BLOCKS = {'vscalars': (0, 18), 'vhash': (18, 146), 'vtypepos': (146, 194), 'vrefalt': (194, 242),
          'vall': (0, 242), 'vnohash': None}        # vnohash = everything except the hash block


def shuffled_ids(comp, val, rng):
    """variant id permuted among proteins of the same family, pooled over the validation isolates."""
    fam = np.concatenate([comp[s]['family'].numpy() for s in val])
    owner = np.concatenate([[i] * len(comp[s]['family']) for i, s in enumerate(val)]).astype(int)
    src = np.arange(len(fam))
    for f in np.unique(fam):
        idx = np.flatnonzero(fam == f); src[idx] = idx[rng.permutation(len(idx))]
    allv = torch.cat([comp[s]['variant'] for s in val])[torch.from_numpy(src)]
    return {s: allv[torch.from_numpy(np.flatnonzero(owner == i))] for i, s in enumerate(val)}


def patched(comp, val, shuf, block):
    """comp with an extra 'variant_alt' per isolate; the model batch mixes the two by column block."""
    out = {s: dict(comp[s]) for s in val}
    for s in val:
        out[s]['variant_alt'] = shuf[s]
    return out


def run_block(model, data, comp, val, drugs, path, block, bs=16):
    """like ablate_inputs.run, but b['variant'] = true vector with `block` columns taken from the shuffled id."""
    cols = BLOCKS[block]
    with torch.no_grad(), (path / 'probs.tsv').open('w') as fp, (path / 'predictions.tsv').open('w') as fn:
        fp.write('sample_id\tdrug\tprobs\n')
        fn.write('sample_id\tdrug\tsplit\tnll_interval\n')   # same columns paired_bootstrap_folds.py reads
        for j in range(0, len(val), bs):
            ids = val[j:j+bs]
            b, labels = tb.make_batch(ids, data, comp, 'cpu', torch.Generator().manual_seed(0))
            alt = data['variants'][torch.cat([comp[s]['variant_alt'] for s in ids])]
            if cols is None:                                   # keep the hash, shuffle everything else
                v = alt.clone(); v[:, 18:146] = b['variant'][:, 18:146]
            else:
                v = b['variant'].clone(); v[:, cols[0]:cols[1]] = alt[:, cols[0]:cols[1]]
            b['variant'] = v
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
    ap.add_argument('--blocks', nargs='+', default=list(BLOCKS)); ap.add_argument('--threads', type=int, default=2)
    a = ap.parse_args(); torch.set_num_threads(a.threads)
    data = tb.load_inputs(HERE.parents[1] / 'mic_gnn/shared_encoder/exploratory_seed42', HERE / 'ctx_r5_seed42', 'cpu')
    big = torch.load(HERE / 'big_graph_k3/big_graph.pt', weights_only=True, map_location='cpu')
    folds = tb.load_folds(HERE.parents[1] / 'mic_gnn/data/splits/mash_cv5_seed42')
    drug_feat = torch.from_numpy(np.load(HERE / 'drug_features.npz')['onehot'])
    for fold in a.folds:
        parts = tb.fold_parts(data, folds, fold); data['parts'] = parts; val = parts['validation']
        vocab = tb.node_set('T1', parts['train'], big, HERE / 'runs/rank_prior_v2')
        comp0 = tb.compact(big, data, val, vocab, 'cpu')
        for seed in a.seeds:
            ck = torch.load(RUN / f'fold{fold}/seed{seed}/best.pt', weights_only=False, map_location='cpu')
            model = BigGraphModel(drug_feat=drug_feat, drug_mean=tb.drug_mean_from_train(data), **ck['model_args'])
            model.load_state_dict(ck['state_dict']); model.eval()
            shuf = shuffled_ids(comp0, val, np.random.default_rng(1000 * fold + seed))   # same rng as ablate_inputs
            comp = patched(comp0, val, shuf, None)
            for blk in a.blocks:
                out = a.out / blk / f'fold{fold}' / f'seed{seed}'; out.mkdir(parents=True, exist_ok=True)
                (out / 'bins.json').write_text((RUN / f'fold{fold}/seed{seed}/bins.json').read_text())
                run_block(model, data, comp, val, data['drugs'], out, blk)
                print('done', blk, fold, seed, flush=True)


if __name__ == '__main__':
    main()
