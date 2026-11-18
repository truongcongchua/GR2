"""Precheck for idea 8 (lineage = environment, domain generalization), all 20 drugs.

Prints, without training anything and without reading test labels for model choice:
  1. ST composition of each split (exploratory_lineage_st_seed42, exploratory_species_qc_seed42)
  2. % resistant (S/I/R, I excluded) per drug and environment
  3. P(R | mechanism +/-) per environment for a few drug/mechanism pairs (is gene -> phenotype stable?)
  4. AMRFinder elements enriched in ST258 isolates that are R without the listed mechanism
  5. Spearman(gene contig coverage / chromosome coverage, log2 MIC lower bound) per lineage
Environments: ST307, ST258, other STs split by the lineage split's set (train/validation/test).
Test rows are only counted descriptively (label prevalence), never used to choose anything.
"""
import csv
import collections
import re
import statistics as S
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2] / 'mic_gnn'
TXT = Path('/media/data3/users/huydd/amrfinder_result_rawdata/result-txt')
FNA = Path('/media/data/biodataset/KlebsiellaPneumoniae/raw_data')
ENVS = ['ST307', 'ST258', 'other_train', 'other_validation', 'other_test']


def read(p):
    with open(p) as f:
        return list(csv.DictReader(f, delimiter='\t'))


st = {r['sample_id']: r['group_id'] for r in read(ROOT / 'genome_processing/lineage_mlst/st_groups_for_split.tsv')}
splits = {n: {r['sample_id']: r['split'] for r in read(ROOT / f'data/splits/{n}/genome_splits.tsv')}
          for n in ('exploratory_lineage_st_seed42', 'exploratory_species_qc_seed42')}
sp = splits['exploratory_lineage_st_seed42']


def env(s):
    return st[s] if st.get(s) in ('ST307', 'ST258') else 'other_' + sp[s]


def section(t):
    print(f'\n## {t}')


section('1. ST composition')
for name, m in splits.items():
    by = collections.defaultdict(collections.Counter)
    for s, part in m.items():
        by[part][st.get(s, 'NA')] += 1
    for part in ('train', 'validation', 'test'):
        c = by[part]
        seen = sum(v for k, v in c.items() if k in by['train']) if part != 'train' else None
        print(name, part, sum(c.values()), 'n_ST', len(c), 'top', c.most_common(5),
              '' if seen is None else f'ST also in train: {seen}')

lab = [r for r in read(ROOT / 'data/targets/sir_labels.tsv') if r['sample_id'] in sp and r['phenotype'] in ('R', 'S')]
section('2. % R per drug x environment')
c = collections.defaultdict(lambda: [0, 0])
for r in lab:
    k = (r['antibiotic_id'], env(r['sample_id']))
    c[k][0] += r['phenotype'] == 'R'; c[k][1] += 1
print('drug', *ENVS, sep='\t')
for d in sorted({r['antibiotic_id'] for r in lab}):
    print(d, *[f'{100 * c[(d, e)][0] / max(1, c[(d, e)][1]):.0f}%' for e in ENVS], sep='\t')

feat = {}
for s in sp:
    rows = read(TXT / f'{s}_amr.txt')
    feat[s] = ({r['Element symbol'] for r in rows}, {(r['Subclass'], r['Subtype']) for r in rows})
MECH = {  # crude, AMRFinder-based; see the idea-8 doc for caveats
    'meropenem': lambda e, u: ('CARBAPENEM', 'AMR') in u,
    'ceftazidime': lambda e, u: ('CEPHALOSPORIN', 'AMR') in u or ('CARBAPENEM', 'AMR') in u,
    'ciprofloxacin': lambda e, u: any(x.startswith('gyrA_S83') for x in e),
    'tobramycin': lambda e, u: any(re.match(r"aac\(6'\)-Ib|aac\(3\)-II|ant\(2''\)|armA|rmt", x) for x in e),
    'gentamicin': lambda e, u: any(re.match(r"aac\(3\)-II|aac\(3\)-IV|ant\(2''\)|armA|rmt", x) for x in e),
    'amikacin': lambda e, u: any(re.match(r"armA|rmt|aac\(6'\)-Ib", x) for x in e),
    'tetracycline': lambda e, u: any(x.startswith('tet(') for x in e),
    'trimethoprim_sulfamethoxazole': lambda e, u: any(x.startswith('dfrA') for x in e) and any(x.startswith('sul') for x in e),
}
section('3. P(R | mechanism) per environment')
c = collections.defaultdict(lambda: [0, 0])
for r in lab:
    d, s = r['antibiotic_id'], r['sample_id']
    if d in MECH:
        k = (d, env(s), MECH[d](*feat[s]))
        c[k][0] += r['phenotype'] == 'R'; c[k][1] += 1
print('drug', 'mech', *ENVS, sep='\t')
for d in MECH:
    for m in (True, False):
        print(d, '+' if m else '-', *[f'{100 * c[(d, e, m)][0] / c[(d, e, m)][1]:.0f}% (n={c[(d, e, m)][1]})'
                                       if c[(d, e, m)][1] else '-' for e in ENVS], sep='\t')

section('4. Elements enriched in ST258 & R & mechanism-negative (vs non-ST258 S)')
pheno = {(r['sample_id'], r['antibiotic_id']): r['phenotype'] for r in lab}
for d in ('tobramycin', 'ceftazidime', 'amikacin'):
    grp = [s for s in sp if st.get(s) == 'ST258' and pheno.get((s, d)) == 'R' and not MECH[d](*feat[s])]
    ref = [s for s in sp if st.get(s) != 'ST258' and pheno.get((s, d)) == 'S']
    cg = collections.Counter(x for s in grp for x in feat[s][0])
    cr = collections.Counter(x for s in ref for x in feat[s][0])
    top = sorted(cg, key=lambda x: -(cg[x] / len(grp) - cr[x] / len(ref)))[:6]
    print(d, len(grp), [(x, round(cg[x] / len(grp), 2), round(cr[x] / len(ref), 2)) for x in top])

section('5. Coverage ratio (copy-number proxy) vs log2 MIC lower bound, train of species_qc split')
mic = {(r['sample_id'], r['antibiotic_id']): r for r in read(ROOT / 'data/targets/mic_targets.tsv') if r['eligible_mic'] == 'true'}
RULES = {'carbapenemase': (lambda r: r['Subclass'] == 'CARBAPENEM', ['meropenem', 'imipenem']),
         'blaCTX-M': (lambda r: r['Element symbol'].startswith('blaCTX-M'), ['ceftazidime', 'cefepime']),
         "aac(6')-Ib*": (lambda r: r['Element symbol'].startswith("aac(6')-Ib"), ['tobramycin', 'amikacin'])}
ratio = {k: {} for k in RULES}
for s, part in splits['exploratory_species_qc_seed42'].items():
    if part != 'train':
        continue
    info = {}
    out = subprocess.run(['grep', '>', str(FNA / f'{s}.fna')], capture_output=True, text=True).stdout
    for line in out.splitlines():
        m = re.match(r'>(\S+)\s+NODE_\d+_length_(\d+)_cov_([\d.]+)', line)
        if m:
            info[m.group(1)] = (int(m.group(2)), float(m.group(3)))
    big = sorted([(L, cv) for L, cv in info.values() if L >= 50000], key=lambda x: x[1])
    tot, acc, chrom = sum(L for L, _ in big), 0, None
    for L, cv in big:  # length-weighted median coverage of contigs >= 50 kb
        acc += L
        if acc >= tot / 2:
            chrom = cv; break
    if not chrom:
        continue
    for r in read(TXT / f'{s}_amr.txt'):
        if r['Subtype'] != 'AMR' or r['Contig id'] not in info:
            continue
        for k, (f, _) in RULES.items():
            if f(r):
                ratio[k][s] = ratio[k].get(s, 0) + info[r['Contig id']][1] / chrom


def spearman(a, b):
    def rank(v):
        o = sorted(range(len(v)), key=lambda i: v[i]); rk = [0] * len(v)
        for i, j in enumerate(o):
            rk[j] = i
        return rk
    ra, rb = rank(a), rank(b); ma, mb = S.mean(ra), S.mean(rb)
    num = sum((x - ma) * (y - mb) for x, y in zip(ra, rb))
    den = (sum((x - ma) ** 2 for x in ra) * sum((y - mb) ** 2 for y in rb)) ** .5
    return num / den if den else float('nan')


for k, (_, drugs) in RULES.items():
    for g, keep in [('all', lambda s: True), ('ST258', lambda s: st.get(s) == 'ST258'),
                    ('ST307', lambda s: st.get(s) == 'ST307'), ('otherST', lambda s: st.get(s) not in ('ST258', 'ST307'))]:
        for d in drugs:
            pts = [(v, float(mic[(s, d)]['log2_lower']) if mic[(s, d)]['log2_lower'] not in ('', 'NA') else -20)
                   for s, v in ratio[k].items() if keep(s) and (s, d) in mic]
            if len(pts) >= 30:
                print(k, d, g, 'n', len(pts), 'median ratio', round(S.median(p[0] for p in pts), 2),
                      'rho', round(spearman([p[0] for p in pts], [p[1] for p in pts]), 2))
