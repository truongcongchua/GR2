"""Cheap way (2026-11-22): blend model and mechanism-profile lookup with the weight w chosen CROSS-FOLD (no peeking).
For each held-out fold f:
  - lookup for rows of fold f: profile S/I/R rates on the other 4 folds;
  - to choose w (and, for F1, tau per drug) only folds != f are used, and the lookup of a row in fold g there is built
    from folds != g AND != f, so the labels of fold f never enter any choice.
w is chosen from {0, 0.125, ..., 1}: lowest ME at tau 0.5 with VME <= VME of the model alone (w = 1) on those folds
(blend must not cost VME). 'global' = one w for all drugs; 'group' = one w per drug group.
Then F1 (tau per drug, VME <= +1 pp) is applied on top, also chosen on folds != f.

  python data_check/blend_cv.py --run runs/cpu_idea10_e/T1_real_e1_disc
"""
import argparse, collections, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent)); sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'me_noenz_check'))
import f1_quantile as F
from error_budget import profile
WS = [i / 8 for i in range(9)]; TAUS = [round(x, 2) for x in np.arange(.1, .91, .05)]


def main():
    p = argparse.ArgumentParser(); p.add_argument('--run', required=True); p.add_argument('--dump', type=Path, help='write per-pair calls (tsv)'); a = p.parse_args()
    dump = []
    rows = F.load(a.run); folds = sorted({r[0] for r in rows}); drugs = sorted({r[3] for r in rows})
    group = {d: next(g for g, ds in F.GROUPS.items() if d in ds) for d in drugs}
    fold_of = {r[2]: r[0] for r in rows}; cnt = collections.defaultdict(collections.Counter); prof = {}
    for (s, d), l in F.labels.items():
        if s in fold_of and l in ('S', 'I', 'R'):
            pr = profile(s, d); prof[(s, d)] = pr; cnt[(fold_of[s], d, pr)][l] += 1
    base = []
    for fo, seed, s, d, l, cdf, edges in rows:
        cls = np.array([str(c) for c in F.sir.predicted_class(edges, d, F.bp)]); pb = np.diff(np.concatenate(([0.], cdf)))
        pR, pS = pb[cls == 'R'].sum(), pb[cls == 'S'].sum(); base.append((fo, s, d, l, np.array([pS, 1 - pS - pR, pR])))
    def look(s, d, exclude, pm):
        c = collections.Counter()
        for f2 in folds:
            if f2 not in exclude: c.update(cnt[(f2, d, prof[(s, d)])])
        n = sum(c.values()); return np.array([c['S'], c['I'], c['R']]) / n if n >= 3 else pm
    def calls(P, tau): return np.where(P[:, 2] >= tau, 'R', np.where(P[:, 0] >= 1 - tau, 'S', 'I'))
    def vm(y, c):
        R = (y == 'R').sum(); S = (y == 'S').sum()
        return 100*((y == 'R') & (c == 'S')).sum()/max(R, 1), 100*((y == 'S') & (c == 'R')).sum()/max(S, 1)
    for mode in ('global', 'group'):
        out = {'blend': [], 'blend+F1': [], 'model': [], 'model+F1': []}; ws = collections.defaultdict(list)
        for f in folds:
            inner = [(r, look(r[1], r[2], {r[0], f}, r[4])) for r in base if r[0] != f]          # never uses fold f
            held = [(r, look(r[1], r[2], {f}, r[4])) for r in base if r[0] == f]
            keys = [None] if mode == 'global' else list(F.GROUPS)
            wsel = {}
            for k in keys:
                sel = [x for x in inner if k is None or group[x[0][2]] == k]
                if not sel: continue
                y = np.array([x[0][3] for x in sel]); Pm = np.array([x[0][4] for x in sel]); Pl = np.array([x[1] for x in sel])
                v1 = vm(y, calls(Pm, .5))[0]
                ok = [w for w in WS if vm(y, calls(w*Pm + (1-w)*Pl, .5))[0] <= v1 + 1e-9] or [1.]
                wsel[k] = min(ok, key=lambda w: (vm(y, calls(w*Pm + (1-w)*Pl, .5))[1], -w)); ws[k].append(wsel[k])
            W = lambda d: wsel[None] if mode == 'global' else wsel.get(group[d], 1.)
            # F1 tau per drug on the inner folds, for the blend and for the model alone
            def tau_for(d, w):
                sel = [x for x in inner if x[0][2] == d]; y = np.array([x[0][3] for x in sel])
                P = np.array([w*x[0][4] + (1-w)*x[1] for x in sel]); v0 = vm(y, calls(np.array([x[0][4] for x in sel]), .5))[0]
                ok = [t for t in TAUS if vm(y, calls(P, t))[0] <= v0 + 1.0] or [.5]
                return min(ok, key=lambda t: (vm(y, calls(P, t))[1], abs(t - .5)))
            for d in drugs:
                sel = [x for x in held if x[0][2] == d]
                if not sel: continue
                y = np.array([x[0][3] for x in sel]); Pm = np.array([x[0][4] for x in sel]); Pl = np.array([x[1] for x in sel]); w = W(d)
                Pb = w*Pm + (1-w)*Pl
                for tag, P, t in (('blend', Pb, .5), ('blend+F1', Pb, tau_for(d, w)), ('model', Pm, .5), ('model+F1', Pm, tau_for(d, 1.))):
                    c_ = calls(P, t); out[tag].append((f, d, y, c_))
                    if a.dump: dump += [(mode, tag, f, x[0][1], d, yy, cc) for x, yy, cc in zip(sel, y, c_)]
        print(f'\n== w per {mode}: chosen w per held-out fold: ' + '; '.join(f'{k or "all"} {v}' for k, v in ws.items()))
        for tag, lst in out.items():
            y = np.concatenate([x[2] for x in lst]); c = np.concatenate([x[3] for x in lst]); v, m = vm(y, c)
            pf = []
            for f in folds:
                yy = np.concatenate([x[2] for x in lst if x[0] == f]); cc = np.concatenate([x[3] for x in lst if x[0] == f]); pf.append(vm(yy, cc))
            gv = []
            for g, ds in F.GROUPS.items():
                yy = np.concatenate([x[2] for x in lst if x[1] in ds]); cc = np.concatenate([x[3] for x in lst if x[1] in ds]); gv.append(f'{g[:6]} {vm(yy, cc)[0]:.1f}')
            print(f'  {tag:9s} VME {v:4.1f} ME {m:4.1f} | per fold ME ' + ' '.join(f'{x[1]:.1f}' for x in pf) + ' | per fold VME ' + ' '.join(f'{x[0]:.1f}' for x in pf) + ' | group VME ' + ', '.join(gv))

    if a.dump:
        with a.dump.open('w') as fh:
            fh.write('mode\ttag\tfold\tsample_id\tdrug\tlabel\tcall\n'); fh.writelines('\t'.join(map(str, r)) + '\n' for r in dump)


if __name__ == '__main__':
    main()
