#!/usr/bin/env python3
"""Attach S/I/R phenotype labels (BV-BRC export, BD Phoenix, CLSI 2017) to the MIC target pairs.

Outputs in mic_gnn/data/targets/:
  sir_labels.tsv       one row per eligible (sample, antibiotic) pair: phenotype S/I/R and the BV-BRC provenance
  sir_breakpoints.tsv  CLSI 2017 MIC breakpoints (first component, mg/L) used to classify *predicted* MICs, with the
                       agreement of the rule against the supplied labels (determinable MIC only)
  sir_labels_metadata.json  source SHA-256, counts, checks
The S/I/R label is taken from the supplied file, never recomputed from MIC. The breakpoints are only used to turn a
predicted MIC into a category; the script stops if the rule disagrees with more than 0.5% of the supplied labels.
"""
import csv, glob, hashlib, json, math, sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LABELS = Path('/media/data/biodataset/KlebsiellaPneumoniae/Labels')
OUT = ROOT / 'mic_gnn/data/targets'
NAME = {'amikacin': 'amikacin', 'ampicillin': 'ampicillin', 'ampicillin/sulbactam': 'ampicillin_sulbactam', 'aztreonam': 'aztreonam',
        'cefazolin': 'cefazolin', 'cefepime': 'cefepime', 'cefoxitin': 'cefoxitin', 'ceftazidime': 'ceftazidime', 'ceftriaxone': 'ceftriaxone',
        'cefuroxime': 'cefuroxime_sodium', 'ciprofloxacin': 'ciprofloxacin', 'gentamicin': 'gentamicin', 'imipenem': 'imipenem',
        'levofloxacin': 'levofloxacin', 'meropenem': 'meropenem', 'nitrofurantoin': 'nitrofurantoin', 'piperacillin/tazobactam': 'piperacillin_tazobactam',
        'tetracycline': 'tetracycline', 'tobramycin': 'tobramycin', 'trimethoprim/sulfamethoxazole': 'trimethoprim_sulfamethoxazole'}
PHENOTYPE = {'Resistant': 'R', 'Susceptible': 'S', 'Intermediate': 'I'}
# CLSI M100-S27 (2017) Enterobacteriaceae MIC breakpoints on the first component, mg/L: (S <=, R >=).
# Cefazolin: the supplied labels follow the urinary-tract breakpoint (MIC 4-16 labelled S, >=32 labelled R), not the
# systemic one (S<=2, R>=8); the data decide, see the agreement column.
BREAKPOINTS = {'amikacin': (16, 64), 'ampicillin': (8, 32), 'ampicillin_sulbactam': (8, 32), 'aztreonam': (4, 16), 'cefazolin': (16, 32),
               'cefepime': (2, 16), 'cefoxitin': (8, 32), 'ceftazidime': (4, 16), 'ceftriaxone': (1, 4), 'cefuroxime_sodium': (8, 32),
               'ciprofloxacin': (1, 4), 'gentamicin': (4, 16), 'imipenem': (1, 4), 'levofloxacin': (2, 8), 'meropenem': (1, 4),
               'nitrofurantoin': (32, 128), 'piperacillin_tazobactam': (16, 128), 'tetracycline': (4, 16), 'tobramycin': (4, 16),
               'trimethoprim_sulfamethoxazole': (2, 4)}


def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(4 << 20), b''):
            h.update(b)
    return h.hexdigest()


def main():
    files = sorted(glob.glob(str(LABELS / '*.csv')))
    if len(files) != 19:
        raise SystemExit(f'expected 19 label files, found {len(files)}')
    rows = {}
    for f in files:
        for r in csv.DictReader(open(f, newline='')):
            d = NAME.get(r['Antibiotic'].lower())
            if d is not None:
                rows.setdefault((r['Genome ID'], d), []).append(r)
    targets = [r for r in csv.DictReader((OUT / 'mic_targets.tsv').open(), delimiter='\t')
               if r['eligible_mic'] == 'true' and r['pre_qc_target_eligible'] == 'true']
    counts, agree, out = Counter(), {d: Counter() for d in BREAKPOINTS}, []
    for t in targets:
        d = t['antibiotic_id']; cands = rows.get((t['sample_id'], d), [])
        if len(cands) != 1:
            raise SystemExit(f"expected exactly one label row for {t['sample_id']} {d}, found {len(cands)}")
        l = cands[0]
        if not l['Resistant Phenotype']:
            raise SystemExit(f"empty S/I/R label for {t['sample_id']} {d}")
        if l['Measurement'].replace(' ', '') != t['actual_mic_raw'].replace(' ', ''):
            raise SystemExit(f"MIC string differs for {t['sample_id']} {d}: {l['Measurement']} vs {t['actual_mic_raw']}")
        p = PHENOTYPE[l['Resistant Phenotype']]; counts[(d, p)] += 1
        sb, rb = BREAKPOINTS[d]; ls, lr = math.log2(sb), math.log2(rb)
        lo, hi, kind = float(t['log2_lower']), float(t['log2_upper']), t['observation_type']
        if kind == 'exact': pred = 'S' if lo <= ls else ('R' if lo >= lr else 'I')
        elif kind == 'left_censored': pred = 'S' if hi <= ls else None
        else: pred = 'R' if lo + 1 >= lr else None            # '>x' means MIC >= next dilution
        agree[d]['undetermined' if pred is None else ('match' if pred == p else 'mismatch')] += 1
        out.append([t['sample_id'], d, p, l['Measurement'], l['Testing Standard'], l['Testing Standard Year'], l['Laboratory Typing Platform'] or l['Vendor'], l['Genome ID']])
    tot_m = sum(a['match'] for a in agree.values()); tot_x = sum(a['mismatch'] for a in agree.values())
    if tot_x / (tot_m + tot_x) > .005:
        raise SystemExit(f'breakpoints disagree with supplied labels: {tot_x}/{tot_m+tot_x}')
    with (OUT / 'sir_labels.tsv').open('w') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(['sample_id', 'antibiotic_id', 'phenotype', 'measurement', 'testing_standard', 'testing_standard_year', 'platform', 'bvbrc_genome_id'])
        w.writerows(out)
    with (OUT / 'sir_breakpoints.tsv').open('w') as f:
        f.write('antibiotic_id\ts_max_mg_l\tr_min_mg_l\tsource\tlabels_R\tlabels_S\tlabels_I\tdeterminable_agree\tdeterminable_disagree\tundetermined\n')
        for d, (sb, rb) in BREAKPOINTS.items():
            a = agree[d]
            f.write(f"{d}\t{sb}\t{rb}\tCLSI M100-S27 2017{' (urinary breakpoint inferred from labels)' if d == 'cefazolin' else ''}\t"
                    f"{counts[(d,'R')]}\t{counts[(d,'S')]}\t{counts[(d,'I')]}\t{a['match']}\t{a['mismatch']}\t{a['undetermined']}\n")
    meta = {'pairs': len(out), 'phenotype_counts': dict(Counter(r[2] for r in out)), 'rule_vs_label': {'agree': tot_m, 'disagree': tot_x},
            'sources': {Path(p).name: sha(p) for p in files}, 'mic_targets_sha256': sha(OUT / 'mic_targets.tsv'),
            'note': 'label taken from the supplied file; breakpoints only classify predicted MICs; Intermediate pairs are kept in the table and excluded from VME/ME'}
    (OUT / 'sir_labels_metadata.json').write_text(json.dumps(meta, indent=2) + '\n')
    print(json.dumps(meta['phenotype_counts']), 'rule vs label', tot_m, tot_x)


if __name__ == '__main__':
    main()
