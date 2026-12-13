"""Directions 1 + 2 of docs/03 section 5.11 (e) (2026-11-22). Genome-only checks, no training.

1. Beta-lactam R isolates WITHOUT an ESBL/carbapenemase/AmpC call (not ST258): is the assembly worse, and is a beta-lactamase
   present but missed by AMRFinder? References = one sequence per beta-lactamase symbol called anywhere in the cohort
   (cut from the assemblies at the AMRFinder coordinates). blastn against the target isolates; a hit counts as "missed" when
   it covers >= 30% of the reference at >= 80% identity and does not overlap any AMRFinder call of that isolate.
   Controls: S isolates without enzyme (same drugs, not ST258) and R isolates with an enzyme.
2. Copy number of the resistance gene inside gene carriers: contig coverage (SPAdes header cov_) / chromosome coverage
   (length-weighted median coverage of contigs >= 10 kb), compared between S and R carriers, also within ST258 / other.

  python data_check/assembly_check.py --out data_check/out
"""
import argparse, collections, csv, subprocess, sys, re
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE / 'me_noenz_check'))
import sir
from analyze_me_genes import amr, enzyme, BETA, ST
from sklearn.metrics import roc_auc_score
FNA = Path('/media/data/biodataset/KlebsiellaPneumoniae/raw_data')
labels, bp = sir.load()
st = {r['sample_id']: r['group_id'] for r in csv.DictReader(ST.open(), delimiter='\t')}
cohort = sorted({s for (s, d) in labels})
COV = re.compile(r'cov_([0-9.]+)')


def fasta(sid):
    seqs, name, buf, cov = {}, None, [], {}
    for line in (FNA / f'{sid}.fna').open():
        if line.startswith('>'):
            if name: seqs[name] = ''.join(buf)
            parts = line[1:].split(); name = parts[0]; buf = []
            m = COV.search(line); cov[name] = float(m.group(1)) if m else np.nan
        else: buf.append(line.strip())
    if name: seqs[name] = ''.join(buf)
    return seqs, cov


def asm_stats(seqs):
    L = np.array(sorted((len(v) for v in seqs.values()), reverse=True)); c = np.cumsum(L)
    return {'contigs': len(L), 'n50': int(L[np.searchsorted(c, c[-1] / 2)]), 'total_mb': c[-1] / 1e6}


def chrom_cov(seqs, cov):
    x = [(cov[k], len(v)) for k, v in seqs.items() if len(v) >= 10000 and np.isfinite(cov[k])]
    if not x: return np.nan
    x.sort(); w = np.cumsum([l for _, l in x]); return x[np.searchsorted(w, w[-1] / 2)][0]


def rc(s):
    return s[::-1].translate(str.maketrans('ACGTacgtNn', 'TGCAtgcaNn'))


def main():
    p = argparse.ArgumentParser(); p.add_argument('--out', type=Path, required=True); p.add_argument('--threads', type=int, default=6); a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    # groups of isolates (any beta-lactam drug with S/R label)
    def lab_any(s, want):
        return any(labels.get((s, d)) == want for d in BETA)
    noenz = [s for s in cohort if not enzyme(s) and st.get(s) != 'ST258']
    G = {'R_noenz': [s for s in noenz if lab_any(s, 'R')], 'S_noenz': [s for s in noenz if lab_any(s, 'S') and not lab_any(s, 'R')],
         'R_enz': sorted(np.random.default_rng(0).choice([s for s in cohort if enzyme(s) and st.get(s) != 'ST258' and lab_any(s, 'R')], 100, replace=False).tolist())}   # random 100 (BLAST cost)
    print({k: len(v) for k, v in G.items()}, flush=True)
    # 1a assembly quality
    stats = {}
    for s in sorted(set().union(*G.values())):
        seqs, cov = fasta(s); stats[s] = asm_stats(seqs)
    print('\n# 1a assembly quality (median [IQR])')
    for g, ss in G.items():
        for k in ('contigs', 'n50', 'total_mb'):
            v = np.array([stats[s][k] for s in ss]); print(f'  {g:8s} {k:9s} {np.median(v):10.1f} [{np.percentile(v,25):.1f}, {np.percentile(v,75):.1f}]')
    # 1b references: one sequence per beta-lactamase symbol (prefer full-length ALLELEX/EXACTX)
    refs = {}
    for s in cohort:
        rows = [r for r in amr(s) if r['Class'] == 'BETA-LACTAM' and not r['Method'].startswith('POINT')]
        if not rows: continue
        need = [r for r in rows if r['Element symbol'] not in refs and r['Method'] in ('ALLELEX', 'EXACTX', 'BLASTX')]
        if not need: continue
        seqs, _ = fasta(s)
        for r in need:
            if r['Element symbol'] in refs: continue
            q = seqs[r['Contig id']][int(r['Start']) - 1:int(r['Stop'])]; refs[r['Element symbol']] = q if r['Strand'] == '+' else rc(q)
    (a.out / 'bla_refs.fna').write_text(''.join(f'>{k}\n{v}\n' for k, v in refs.items()))
    print(f'\n# 1b {len(refs)} beta-lactamase reference sequences from the cohort', flush=True)
    targets = sorted(set().union(*G.values()))
    with (a.out / 'targets.fna').open('w') as f:
        for s in targets:
            for line in (FNA / f'{s}.fna').open():
                f.write(line.replace('>', f'>{s}|', 1).split()[0] + '\n' if line.startswith('>') else line)
    subprocess.run(['makeblastdb', '-in', str(a.out / 'targets.fna'), '-dbtype', 'nucl', '-out', str(a.out / 'targets')], check=True, capture_output=True)
    subprocess.run(['blastn', '-query', str(a.out / 'bla_refs.fna'), '-db', str(a.out / 'targets'), '-outfmt', '6 qseqid sseqid pident length qlen sstart send', '-evalue', '1e-10',
                    '-perc_identity', '80', '-max_target_seqs', '100000', '-num_threads', str(a.threads), '-out', str(a.out / 'hits.tsv')], check=True)
    called = collections.defaultdict(list)
    for s in targets:
        for r in amr(s):
            called[(s, r['Contig id'])].append((min(int(r['Start']), int(r['Stop'])), max(int(r['Start']), int(r['Stop']))))
    missed = collections.defaultdict(set)
    for line in (a.out / 'hits.tsv').open():
        q, sub, pid, ln, ql, s1, s2 = line.split('\t'); s, contig = sub.split('|')
        if int(ln) / int(ql) < .3: continue
        lo, hi = min(int(s1), int(s2)), max(int(s1), int(s2))
        if any(not (hi < a_ or lo > b_) for a_, b_ in called[(s, contig)]): continue
        missed[s].add(q)
    print('# 1b isolates with a beta-lactamase hit (>=80% identity, >=30% of reference) NOT overlapping any AMRFinder call')
    for g, ss in G.items():
        n = sum(1 for s in ss if missed[s]); c = collections.Counter(q for s in ss for q in missed[s])
        print(f'  {g:8s} {n}/{len(ss)} isolates; top hits {c.most_common(6)}')
    # 2 copy number in carriers
    print('\n# 2 copy number of the drug-matching gene in carriers (contig cov / chromosome cov); AUC = copy number ranks R above S')
    TESTS = {'cephalosporins+aztreonam, ESBL carriers': (['cefepime', 'ceftazidime', 'ceftriaxone', 'aztreonam', 'cefazolin', 'cefuroxime_sodium'],
                                                         lambda e: e.startswith(('blaCTX-M', 'blaSHV-12', 'blaSHV-2', 'blaSHV-5'))),
             'carbapenems, KPC carriers': (['imipenem', 'meropenem'], lambda e: e.startswith('blaKPC')),
             'TMP/SMX, sul carriers': (['trimethoprim_sulfamethoxazole'], lambda e: e.startswith('sul')),
             'TMP/SMX, dfrA carriers': (['trimethoprim_sulfamethoxazole'], lambda e: e.startswith('dfrA')),
             'gentamicin, aac(3)/ant(2") carriers': (['gentamicin'], lambda e: e.startswith(('aac(3)', "ant(2'')")))}
    cn_cache = {}
    def copy_number(s, rule):
        if s not in cn_cache:
            seqs, cov = fasta(s); cn_cache[s] = (cov, chrom_cov(seqs, cov))
        cov, cc = cn_cache[s]
        v = [cov[r['Contig id']] for r in amr(s) if rule(r['Element symbol']) and r['Contig id'] in cov]
        return max(v) / cc if v and cc and np.isfinite(cc) else np.nan
    for name, (drugs, rule) in TESTS.items():
        recs = []
        for s in cohort:
            if not any(rule(r['Element symbol']) for r in amr(s)): continue
            for d in drugs:
                l = labels.get((s, d))
                if l in ('S', 'R'): recs.append((s, d, l == 'R', copy_number(s, rule), st.get(s) == 'ST258'))
        recs = [r for r in recs if np.isfinite(r[3])]
        def auc(rs):
            y = [r[2] for r in rs]; return roc_auc_score(y, [r[3] for r in rs]) if 0 < sum(y) < len(y) else float('nan')
        nS = sum(not r[2] for r in recs); nR = len(recs) - nS
        mS = np.median([r[3] for r in recs if not r[2]]) if nS else np.nan; mR = np.median([r[3] for r in recs if r[2]]) if nR else np.nan
        print(f'  {name:40s} S {nS:4d} R {nR:5d} | median copies S {mS:5.2f} R {mR:5.2f} | AUC all {auc(recs):.3f}, ST258 {auc([r for r in recs if r[4]]):.3f}, other ST {auc([r for r in recs if not r[4]]):.3f}')


if __name__ == '__main__':
    main()
