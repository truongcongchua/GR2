"""S/R categories for VME / ME (definitions of Ryu et al., Sci Rep 2024, Table 2).

VME = resistant isolates predicted susceptible / all resistant isolates (1 - sensitivity).
ME  = susceptible isolates predicted resistant / all susceptible isolates (1 - specificity).
Truth: the supplied S/I/R label (Intermediate pairs excluded). Prediction: the model's point MIC mu (log2) rounded to the
nearest dilution, then S if <= S breakpoint, R if >= R breakpoint, otherwise I. A predicted I is neither error.
"""
import csv, math
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
TARGETS = ROOT / 'mic_gnn/data/targets'


def load():
    labels = {(r['sample_id'], r['antibiotic_id']): r['phenotype'] for r in csv.DictReader((TARGETS / 'sir_labels.tsv').open(), delimiter='\t')}
    bp = {r['antibiotic_id']: (math.log2(float(r['s_max_mg_l'])), math.log2(float(r['r_min_mg_l'])))
          for r in csv.DictReader((TARGETS / 'sir_breakpoints.tsv').open(), delimiter='\t')}
    return labels, bp


def predicted_class(mu, drug, bp):
    s, r = bp[drug]
    d = np.floor(np.asarray(mu, dtype=float) + .5)
    return np.where(d <= s, 'S', np.where(d >= r, 'R', 'I'))


def vme_me(pairs, labels, bp):
    """pairs: iterable of (sample_id, drug, mu). Returns {drug or 'All': dict(n_R, n_S, vme, me, pred_I_rate)}."""
    per = {}
    for sid, drug, mu in pairs:
        t = labels.get((sid, drug))
        if t is None or t == 'I':
            continue
        c = str(predicted_class(mu, drug, bp))
        for key in (drug, 'All'):
            a = per.setdefault(key, {'nR': 0, 'nS': 0, 'R_as_S': 0, 'S_as_R': 0, 'I_pred': 0})
            a['nR' if t == 'R' else 'nS'] += 1
            a['R_as_S'] += t == 'R' and c == 'S'
            a['S_as_R'] += t == 'S' and c == 'R'
            a['I_pred'] += c == 'I'
    return {k: {'n_R': a['nR'], 'n_S': a['nS'], 'vme': a['R_as_S']/a['nR'] if a['nR'] else float('nan'),
                'me': a['S_as_R']/a['nS'] if a['nS'] else float('nan'), 'pred_I_rate': a['I_pred']/max(a['nR']+a['nS'], 1)} for k, a in per.items()}
