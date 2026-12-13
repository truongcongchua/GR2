"""VME/ME diagnosis of a run (docs/03 section 5.10): susceptible isolates that carry resistance genes, and beta-lactam
errors by ESBL/carbapenemase presence and ST.

Gene per drug = AMRFinder calls whose Subclass (or Class for quinolones) matches the drug (RULE below), read from the
per-isolate AMRFinder tables with their Method (EXACTX, ALLELEX, BLASTX, PARTIALX, PARTIAL_CONTIG_ENDX, POINTX, POINTN).
This differs from a hand-picked gene list: it also counts porin and promoter mutations, intrinsic efflux (oqxAB) and one
half of a combination (sul without dfrA), which are often not enough for resistance on their own.
Validation predictions only; S/R from sir_labels.tsv (CLSI 2017, I excluded). No test isolates.

  python mic_gnn/multidrug/analyze_me_genes.py --run mic_gnn/multidrug/runs/cpu_idea10_e/T1_real_e1_disc
"""
import argparse, collections, csv, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sir

AMR = Path('/media/data3/users/huydd/amrfinder_result_rawdata/result-txt')
ST = HERE.parent / 'genome_processing/lineage_mlst/st_groups_for_split.tsv'
sub = lambda *k: (lambda c, s, g: any(x in s for x in k))
RULE = {'aztreonam': sub('CEPHALOSPORIN', 'CARBAPENEM'), 'cefepime': sub('CEPHALOSPORIN', 'CARBAPENEM'),
        'ceftazidime': sub('CEPHALOSPORIN', 'CARBAPENEM'), 'ceftriaxone': sub('CEPHALOSPORIN', 'CARBAPENEM'),
        'cefuroxime_sodium': sub('CEPHALOSPORIN', 'CARBAPENEM'), 'cefazolin': sub('CEPHALOSPORIN', 'CARBAPENEM'),
        'cefoxitin': sub('CEPHAMYCIN', 'CARBAPENEM'), 'imipenem': sub('CARBAPENEM'), 'meropenem': sub('CARBAPENEM'),
        'piperacillin_tazobactam': lambda c, s, g: 'CARBAPENEM' in s or g.startswith('blaOXA-1'),
        'gentamicin': sub('GENTAMICIN'), 'tobramycin': sub('TOBRAMYCIN'), 'amikacin': sub('AMIKACIN'),
        'ciprofloxacin': lambda c, s, g: 'QUINOLONE' in c, 'levofloxacin': lambda c, s, g: 'QUINOLONE' in c,
        'tetracycline': sub('TETRACYCLINE'), 'trimethoprim_sulfamethoxazole': sub('TRIMETHOPRIM', 'SULFONAMIDE')}
BETA = ['aztreonam', 'cefepime', 'ceftazidime', 'ceftriaxone', 'cefuroxime_sodium', 'cefazolin', 'piperacillin_tazobactam', 'ampicillin_sulbactam']
_cache = {}


def amr(sid):
    if sid not in _cache:
        with (AMR / f'{sid}_amr.txt').open() as f:
            _cache[sid] = list(csv.DictReader(f, delimiter='\t'))
    return _cache[sid]


def enzyme(sid):
    """ESBL / carbapenemase / AmpC call (not a point mutation) with a CEPHALOSPORIN or CARBAPENEM subclass."""
    return any(not r['Method'].startswith('POINT') and ('CARBAPENEM' in r['Subclass'] or 'CEPHALOSPORIN' in r['Subclass']) for r in amr(sid))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--run', type=Path, required=True, help='config dir with fold*/seed*/predictions.tsv'); a = p.parse_args()
    labels, bp = sir.load()
    st = {r['sample_id']: r['group_id'] for r in csv.DictReader(ST.open(), delimiter='\t')}
    pred = collections.defaultdict(list)
    for f in sorted(a.run.glob('fold*/seed*/predictions.tsv')):
        for x in csv.DictReader(f.open(), delimiter='\t'):
            if x['split'] == 'validation' and labels.get((x['sample_id'], x['drug'])) in ('S', 'R'):
                pred[(x['sample_id'], x['drug'])].append(x)
    cls = lambda x: str(sir.predicted_class(float(x['mu']), x['drug'], bp))
    print('# Susceptible isolates carrying a matching AMRFinder call (each isolate once; ME = share of its seeds called R)')
    for d, rule in RULE.items():
        S = [s for (s, dd) in pred if dd == d and labels[(s, d)] == 'S']; R = [s for (s, dd) in pred if dd == d and labels[(s, d)] == 'R']
        hit = lambda s: [r for r in amr(s) if rule(r['Class'], r['Subclass'], r['Element symbol'])]
        sg = [s for s in S if hit(s)]
        genes = collections.Counter(r['Element symbol'] for s in sg for r in hit(s)); meth = collections.Counter(r['Method'] for s in sg for r in hit(s))
        me = sum(sum(cls(x) == 'R' for x in pred[(s, d)]) / len(pred[(s, d)]) for s in sg)
        print(f'\n{d}: S {len(S)}, S with call {len(sg)}, mean ME among them {100*me/max(len(sg), 1):.0f}%; R with call {sum(1 for s in R if hit(s))}/{len(R)}')
        print('  calls:', genes.most_common(6)); print('  method:', dict(meth))
    print('\n# Beta-lactams: (label, enzyme, ST) -> pairs, error (ME for S, VME for R)')
    t = collections.defaultdict(lambda: [0, 0])
    for (s, d), xs in pred.items():
        if d not in BETA:
            continue
        lab = labels[(s, d)]; g = st.get(s) if st.get(s) in ('ST258', 'ST307') else 'other ST'
        for x in xs:
            k = (lab, 'enzyme' if enzyme(s) else 'no enzyme', g); t[k][0] += 1
            t[k][1] += (lab == 'S' and cls(x) == 'R') or (lab == 'R' and cls(x) == 'S')
    for k in sorted(t):
        print(k, t[k][0], f'{100*t[k][1]/t[k][0]:.0f}%')


if __name__ == '__main__':
    main()
