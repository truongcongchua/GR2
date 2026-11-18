#!/usr/bin/env python3
"""Validate target data against source and censoring invariants."""
import collections
import csv
import json
import math
from pathlib import Path
import re
from build_mic_targets import parse_mic, sha256

ROOT = Path(__file__).resolve().parents[1]


def read(path, delimiter='\t', encoding='utf-8'):
    with path.open(encoding=encoding, newline='') as f:
        return list(csv.DictReader(f, delimiter=delimiter))


def require(test, message):
    if not test:
        raise AssertionError(message)


def check_parser():
    cases = [
        ('1', 'Meropenem', ('exact', '0', '0', 'true', 'true')),
        ('<=1', 'Meropenem', ('left_censored', '-inf', '0', '', 'true')),
        ('<1', 'Meropenem', ('left_censored', '-inf', '0', '', 'false')),
        ('>8', 'Meropenem', ('right_censored', '3', 'inf', 'false', '')),
        ('>=8', 'Meropenem', ('right_censored', '3', 'inf', 'true', '')),
        ('16/8', 'Ampicillin/Sulbactam', ('exact', '4', '4', 'true', 'true')),
    ]
    for value, drug, expected in cases:
        p = parse_mic(value, drug)
        got = tuple(p[k] for k in ('observation_type','log2_lower','log2_upper','lower_inclusive','upper_inclusive'))
        require(got == expected, f'boundary case {value}: {got} != {expected}')
    for value, drug in [('', 'Meropenem'), ('0', 'Meropenem'), ('-1', 'Meropenem'),
                        ('16/8', 'Meropenem'), ('4', 'Ampicillin/Sulbactam'), ('<=0/9', 'Trimethoprim/Sulfamethoxazole')]:
        try:
            parse_mic(value, drug)
        except ValueError:
            continue
        raise AssertionError(f'Invalid MIC accepted: {value!r} {drug}')


def main():
    check_parser()
    m = read(ROOT/'data/manifests/sample_manifest.tsv')
    t = read(ROOT/'data/targets/mic_targets.tsv')
    cat = read(ROOT/'data/targets/antibiotic_catalog.tsv')
    rules = json.loads((ROOT/'data/targets/mic_target_rules.json').read_text())
    src_path = Path(rules['source_csv'])
    source = read(src_path, ',', 'utf-8-sig')
    require(sha256(src_path) == rules['source_csv_sha256'], 'CSV hash changed')
    require(sha256(Path(rules['source_s3'])) == rules['source_s3_sha256'], 'S3 hash changed')
    require(len(m) == 1667 and len({x['sample_id'] for x in m}) == len(m), 'manifest ID count/uniqueness')
    require(len(cat) == 20 and len({x['antibiotic_id'] for x in cat}) == 20, 'catalog uniqueness/count')
    require(len(t) == len(source) == 32313, 'source/target row count')
    require(len({(x['sample_id'], x['antibiotic_id']) for x in t}) == len(t), 'duplicate target key')
    lookup = {x['sample_id']: x for x in m}
    catalog = {x['antibiotic_id']: x for x in cat}
    species = {x['strain']: x for x in read(ROOT/'genome_processing/species_all/species_and_qc.tsv')}
    require(set(species) == set(lookup), 'species IDs differ from manifest')
    for x in m:
        require(x['genome_count'] == '1' and Path(x['genome_path']).is_file(), f'genome missing: {x["sample_id"]}')
        require(re.fullmatch(r'[0-9a-f]{64}', x['genome_sha256']) is not None, 'invalid genome hash')
        call = species[x['sample_id']]
        name, match = call['enterobacterales__species__species'], call['enterobacterales__species__species_match']
        reason = ('species_unknown' if name in ('', 'unknown') else
                  'species_match_weak' if match == 'weak' else
                  'species_outside_k_pneumoniae' if name != 'Klebsiella pneumoniae' else '')
        if reason:
            require((x['qc_status'], x['genome_eligible'], x['exclusion_reasons']) ==
                    ('excluded_species', 'false', reason), f'incorrect species exclusion {x["sample_id"]}')
        else:
            require(match == 'strong' and x['qc_status'] == 'pending' and x['genome_eligible'] == 'pending',
                    f'assembly QC prematurely decided {x["sample_id"]}')
    for x in t:
        sample, drug = x['sample_id'], x['antibiotic_id']
        require(sample in lookup and drug in catalog and x['antibiotic'] == catalog[drug]['antibiotic'], 'foreign key mismatch')
        n = int(x['source_row'])
        origin = source[n-2]
        require(origin['PATRIC ID'] == sample and origin['Antibiotic'] == x['antibiotic'] and origin['Actual MIC'] == x['actual_mic_raw'], f'source mismatch at {n}')
        require(int(x['source_s3_row']) == n + 1, 'S3 line mapping')
        require(x['source_csv_sha256'] == rules['source_csv_sha256'] and x['source_s3_sha256'] == rules['source_s3_sha256'], 'provenance hash')
        require(x['source_unit'] == 'ug/mL' and x['normalized_unit'] == 'mg/L', 'unit')
        require(x['pre_qc_target_eligible'] == 'true', 'incorrect pre-QC eligibility')
        expected = ('false', 'genome_species_excluded') if lookup[sample]['genome_eligible'] == 'false' else ('pending', '')
        require((x['eligible_mic'], x['exclusion_reasons']) == expected, f'incorrect MIC eligibility {sample}/{drug}')
        p = parse_mic(x['actual_mic_raw'], x['antibiotic'])
        for field,value in p.items():
            require(x[field] == value, f'parse mismatch {sample}/{drug} {field}')
        anchor = math.log2(float(x['primary_component_raw']))
        typ, op = x['observation_type'], x['comparison']
        require(typ in ('exact','left_censored','right_censored'), 'unexpected observation')
        if typ == 'exact':
            require(op == '=' and math.isclose(float(x['log2_mic']),anchor,abs_tol=1e-13), 'exact target')
        elif typ == 'left_censored':
            require(op in ('<','<=') and not x['log2_mic'] and x['log2_lower']=='-inf' and math.isclose(float(x['log2_upper']),anchor,abs_tol=1e-13), 'left bound')
        else:
            require(op in ('>','>=') and not x['log2_mic'] and x['log2_upper']=='inf' and math.isclose(float(x['log2_lower']),anchor,abs_tol=1e-13), 'right bound')
    counts = collections.Counter(x['observation_type'] for x in t)
    require(counts == {'exact':4738,'left_censored':6985,'right_censored':20590}, f'observation counts {counts}')
    flagged = [x for x in t if x['review_flags']]
    require(len(flagged)==211 and all(x['actual_mic_raw']=='<=0.5/9' for x in flagged), 'combination review flag')
    require(not read(ROOT/'data/targets/mic_target_conflicts.tsv'), 'unresolved duplicate source pairs')
    old = read(ROOT/'data/sources/previous_meropenem_I.tsv')
    old_i = {x['sample_id'] for x in old}
    new_meropenem = {x['sample_id'] for x in t if x['antibiotic'] == 'Meropenem' and x['pre_qc_target_eligible'] == 'true'}
    require(len(old_i)==115 and old_i <= new_meropenem and len(new_meropenem)==1660, 'I samples absent from MIC')
    require(not any('Predicted MIC' in x for x in t), 'Predicted MIC leaked into output')
    print('PASS: 1,667 genome IDs; 32,313 source-linked unique targets; 20 drugs; species exclusions consistent; assembly QC pending.')
    print('PASS: all observation bounds; 211 retained/flagged drug-combination rows; 115 former I samples retained.')
    print('PASS: input SHA-256; no duplicate target keys or Predicted MIC output columns.')


if __name__ == '__main__':
    main()
