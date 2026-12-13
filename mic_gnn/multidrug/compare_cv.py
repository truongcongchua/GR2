"""Compare configurations on the 5 Mash folds x seeds with the decision rules of Idea 10 section 2.1 (validation only).

For each config B against a reference A:
  * macro NLL per fold (mean over seeds), B - A per fold, number of folds where B is better (rule: >= 4/5);
  * paired bootstrap: validation isolates resampled within each fold (same draw for A and B, every common seed),
    mean over folds of the fold difference -> 95% interval and P(B better);
  * B - A per drug group (mean of per-drug NLL differences over folds);
  * VME / ME (sir.py), pooled over folds per seed, mean over seeds; gate: total VME not +1 pp worse, no drug group
    +3 pp worse than A.

A config is NAME=GLOB, the glob matching its predictions.tsv files; fold and seed are read from the path
(".../fold3/.../seed43/predictions.tsv").

  python mic_gnn/multidrug/compare_cv.py --ref set=runs/baselines_mash_cv5/fold*/attn_set/seed*/predictions.tsv \
      --cfg T1=runs/big_g1_step2/T1_real/fold*/seed*/predictions.tsv --out runs/why_g1/compare.md
"""
import argparse, csv, glob, re, sys
from collections import defaultdict
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sir

GROUPS = {'aminoglycoside/tet/SXT': ['gentamicin', 'tobramycin', 'tetracycline', 'trimethoprim_sulfamethoxazole'],
          'cephalosporin/aztreonam': ['cefazolin', 'cefuroxime_sodium', 'ceftriaxone', 'ceftazidime', 'cefepime', 'cefoxitin', 'aztreonam'],
          'carbapenem': ['meropenem', 'imipenem'], 'penicillin(+inhibitor)': ['ampicillin', 'ampicillin_sulbactam', 'piperacillin_tazobactam'],
          'quinolone': ['ciprofloxacin', 'levofloxacin'], 'amikacin': ['amikacin'], 'nitrofurantoin': ['nitrofurantoin']}
GROUP_OF = {d: g for g, ds in GROUPS.items() for d in ds}


def load(pattern, base):
    """-> {(fold, seed): {(sid, drug): (nll, mu)}}"""
    out = defaultdict(dict)
    files = sorted(glob.glob(str(base / pattern)))
    if not files:
        raise SystemExit(f'no files match {pattern}')
    for f in files:
        fold = int(re.search(r'/fold(\d+)/', f).group(1)); seed = int(re.search(r'/seed(\d+)/', f).group(1))
        for r in csv.DictReader(open(f), delimiter='\t'):
            if r['split'] == 'validation':
                out[(fold, seed)][(r['sample_id'], r['drug'])] = (float(r['nll']), float(r['mu']))
    return out


def matrices(run, fold, seeds, sids, drugs):
    """NLL tensor (seed, isolate, drug), NaN where the pair has no label."""
    M = np.full((len(seeds), len(sids), len(drugs)), np.nan)
    si = {s: i for i, s in enumerate(sids)}; di = {d: j for j, d in enumerate(drugs)}
    for k, seed in enumerate(seeds):
        for (s, d), (nll, _) in run[(fold, seed)].items():
            M[k, si[s], di[d]] = nll
    return M


def macro(M, w=None):
    """macro NLL per seed; w: (B, n) isolate weights -> (B, seed)."""
    mask = ~np.isnan(M); X = np.nan_to_num(M)
    if w is None:
        per_drug = X.sum(1) / mask.sum(1)                    # (seed, drug)
        return np.nanmean(per_drug, 1)
    num = np.einsum('bn,knd->bkd', w, X); den = np.einsum('bn,knd->bkd', w, mask.astype(float))
    with np.errstate(invalid='ignore', divide='ignore'):
        return np.nanmean(num / den, 2)


def vme_me(run, labels, bp):
    seeds = sorted({s for _, s in run})
    res = []
    for seed in seeds:
        pairs = [(sid, d, mu) for (f, s), rows in run.items() if s == seed for (sid, d), (_, mu) in rows.items()]
        v = sir.vme_me(pairs, labels, bp)
        g = {}
        for grp, ds in GROUPS.items():
            nR = sum(v[d]['n_R'] for d in ds if d in v); nS = sum(v[d]['n_S'] for d in ds if d in v)
            rs = sum(v[d]['vme']*v[d]['n_R'] for d in ds if d in v and v[d]['n_R']); sr = sum(v[d]['me']*v[d]['n_S'] for d in ds if d in v and v[d]['n_S'])
            g[grp] = (rs/nR if nR else np.nan, sr/nS if nS else np.nan)
        res.append((v['All']['vme'], v['All']['me'], g))
    return (100*np.mean([r[0] for r in res]), 100*np.mean([r[1] for r in res]),
            {grp: (100*np.nanmean([r[2][grp][0] for r in res]), 100*np.nanmean([r[2][grp][1] for r in res])) for grp in GROUPS})


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--ref', required=True); p.add_argument('--cfg', nargs='+', required=True)
    p.add_argument('--base', type=Path, default=HERE)
    p.add_argument('--out', type=Path); p.add_argument('--boot', type=int, default=1000)
    a = p.parse_args()
    labels, bp = sir.load()
    named = [x.split('=', 1) for x in [a.ref] + a.cfg]
    runs = {n: load(g, a.base) for n, g in named}
    ref = named[0][0]; R = runs[ref]
    rng = np.random.default_rng(0)
    lines = [f'Reference **{ref}**. Negative difference = config better. Folds = Mash folds; seeds averaged inside a fold.', '']
    vm = {n: vme_me(r, labels, bp) for n, r in runs.items()}
    head = '| Config | Runs | macro NLL | fold 0 | fold 1 | fold 2 | fold 3 | fold 4 | − ref | Folds better | 95% bootstrap | P(better) | VME | ME |'
    lines += [head, '|' + '---|'*14]
    group_rows = []
    for n, run in runs.items():
        folds = sorted({f for f, _ in run})
        fm = {f: float(np.mean(macro(matrices(run, f, sorted(s for ff, s in run if ff == f), sorted({x[0] for k in run if k[0] == f for x in run[k]}), sorted(GROUP_OF))))) for f in folds}
        cells = [f'{fm[f]:.3f}' if f in fm else '' for f in range(5)]
        diff_s = better = ci = pb = ''
        gd = {}
        if n != ref:
            common = [f for f in folds if any(k[0] == f for k in R)]
            fd, boots = {}, []
            for f in common:
                seeds = sorted({s for ff, s in run if ff == f} & {s for ff, s in R if ff == f})
                sids = sorted({x[0] for s in seeds for x in run[(f, s)]} & {x[0] for s in seeds for x in R[(f, s)]})
                drugs = sorted(GROUP_OF)
                A = matrices(R, f, seeds, sids, drugs); B = matrices(run, f, seeds, sids, drugs)
                fd[f] = float(np.mean(macro(B) - macro(A)))
                w = rng.multinomial(len(sids), np.full(len(sids), 1/len(sids)), size=a.boot).astype(float)
                boots.append((macro(B, w) - macro(A, w)).mean(1))
                with np.errstate(invalid='ignore'):
                    pdd = np.nanmean(np.nanmean(B, 1) - np.nanmean(A, 1), 0)    # per drug, mean over seeds
                for d, x in zip(drugs, pdd):
                    gd.setdefault(GROUP_OF[d], []).append(x)
            tot = np.mean(list(fd.values())); bt = np.mean(boots, 0)
            diff_s = f'{tot:+.3f}'; better = f'{sum(x < 0 for x in fd.values())}/{len(fd)}'
            ci = f'[{np.percentile(bt, 2.5):+.3f}, {np.percentile(bt, 97.5):+.3f}]'; pb = f'{(bt < 0).mean():.2f}'
            gv = vm[n][2]; gr = vm[ref][2]
            gate = [grp for grp in GROUPS if gv[grp][0] - gr[grp][0] > 3]
            group_rows.append((n, {g: np.nanmean(x) for g, x in gd.items()}, vm[n][0] - vm[ref][0], gate))
        lines.append(f'| {n} | {len(run)} | {np.mean(list(fm.values())):.3f} | ' + ' | '.join(cells) +
                     f' | {diff_s} | {better} | {ci} | {pb} | {vm[n][0]:.1f}% | {vm[n][1]:.1f}% |')
    lines += ['', '**Per drug group** (config − ref, mean per-drug NLL difference over folds) and VME gate (total ≤ +1 pp, group ≤ +3 pp):', '',
              '| Config | ' + ' | '.join(GROUPS) + ' | ΔVME total (pp) | Groups VME > +3 pp |', '|' + '---|'*(len(GROUPS)+3)]
    for n, gd, dv, gate in group_rows:
        lines.append(f'| {n} | ' + ' | '.join(f'{gd.get(g, np.nan):+.3f}' for g in GROUPS) + f' | {dv:+.1f} | {", ".join(gate) or "none"} |')
    lines += ['', '**VME / ME by drug group (%):**', '', '| Config | ' + ' | '.join(GROUPS) + ' |', '|' + '---|'*(len(GROUPS)+1)]
    for n in runs:
        lines.append(f'| {n} | ' + ' | '.join(f'{vm[n][2][g][0]:.1f} / {vm[n][2][g][1]:.1f}' for g in GROUPS) + ' |')
    text = '\n'.join(lines) + '\n'
    print(text)
    if a.out:
        a.out.parent.mkdir(parents=True, exist_ok=True); a.out.write_text(text)


if __name__ == '__main__':
    main()
