#!/usr/bin/env python3
"""Apply species exclusions and the approved exclusion of six ambiguous MLST samples."""
import csv
import json
import os
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REVIEW = ROOT / 'genome_processing/species_assembly_review.tsv'
MANIFEST = ROOT / 'data/manifests/sample_manifest.tsv'
TARGETS = ROOT / 'data/targets/mic_targets.tsv'
SUMMARY = ROOT / 'genome_processing/species_qc_summary.json'
LINEAGE_EXCLUDED = {'573.13072', '573.13273', '573.13325',
                    '573.13804', '573.13835', '573.13916'}
LINEAGE_REASON = 'user_excluded_mlst_2lv_3lv'


def read(path):
    with path.open(newline='', encoding='utf-8') as f:
        reader = csv.DictReader(f, delimiter='\t')
        return reader.fieldnames, list(reader)


def write(path, fields, rows):
    tmp = path.with_name(path.name + '.finalize.tmp')
    with tmp.open('x', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    os.replace(tmp, path)


def main():
    rf, review = read(REVIEW)
    mf, manifest = read(MANIFEST)
    tf, targets = read(TARGETS)
    by_id = {r['sample_id']: r for r in review}
    if len(by_id) != len(review) or len({r['sample_id'] for r in manifest}) != len(manifest):
        raise ValueError('Duplicate sample IDs')
    if set(by_id) != {r['sample_id'] for r in manifest}:
        raise ValueError('Review and manifest sample IDs differ')
    species_excluded = {sid for sid, r in by_id.items() if r['species_decision'] == 'excluded'}
    if not LINEAGE_EXCLUDED <= set(by_id) or LINEAGE_EXCLUDED & species_excluded:
        raise ValueError('Invalid MLST exclusion IDs')
    excluded = species_excluded | LINEAGE_EXCLUDED
    included = set(by_id) - excluded
    if len(species_excluded) != 31 or len(included) != 1630:
        raise ValueError('Unexpected cohort size')
    if any(by_id[s]['species'] != 'Klebsiella pneumoniae' or by_id[s]['species_match'] != 'strong' or by_id[s]['species_decision'] != 'in_scope' for s in included):
        raise ValueError('Included sample is not strong K. pneumoniae')
    reasons = Counter(by_id[s]['species_reason'] for s in species_excluded)
    if reasons != {'species_outside_k_pneumoniae': 27, 'species_unknown': 2, 'species_match_weak': 2}:
        raise ValueError(f'Unexpected species exclusions: {reasons}')
    for row in manifest:
        sid = row['sample_id']
        expected = (('excluded_species', 'false', by_id[sid]['species_reason']) if sid in species_excluded else
                    ('excluded_lineage', 'false', LINEAGE_REASON) if sid in LINEAGE_EXCLUDED else
                    ('included', 'true', ''))
        current = (row['qc_status'], row['genome_eligible'], row['exclusion_reasons'])
        old = ('excluded_species', 'false', by_id[sid]['species_reason']) if sid in species_excluded else ('pending', 'pending', '')
        if current not in (old, expected, ('included', 'true', '') if sid in LINEAGE_EXCLUDED else expected):
            raise ValueError(f'Conflicting manifest decision: {sid}: {current}')
        row['qc_status'], row['genome_eligible'], row['exclusion_reasons'] = expected
    for row in review:
        sid = row['sample_id']
        new = 'not_assessed_species_excluded' if sid in species_excluded else 'included_with_flags'
        if row['assembly_decision'] not in ('pending_user_consultation', new):
            raise ValueError(f'Conflicting assembly decision: {sid}')
        row['assembly_decision'] = new
        row['genome_eligible'] = 'false' if sid in excluded else 'true'
        row['cohort_exclusion_reason'] = (by_id[sid]['species_reason'] if sid in species_excluded else
                                          LINEAGE_REASON if sid in LINEAGE_EXCLUDED else '')
    if 'cohort_exclusion_reason' not in rf:
        rf.append('cohort_exclusion_reason')
    seen = set()
    counts = Counter()
    observations = Counter()
    for row in targets:
        sid = row['sample_id']
        key = (sid, row['antibiotic_id'])
        if sid not in by_id or key in seen:
            raise ValueError(f'Invalid MIC key: {key}')
        seen.add(key)
        expected = (('false', 'genome_species_excluded') if sid in species_excluded else
                    ('false', LINEAGE_REASON) if sid in LINEAGE_EXCLUDED else ('true', ''))
        old = expected if sid in species_excluded else ('pending', '')
        if (row['eligible_mic'], row['exclusion_reasons']) not in (old, expected, ('true', '') if sid in LINEAGE_EXCLUDED else expected):
            raise ValueError(f'Conflicting MIC decision: {key}')
        if sid in included and row['pre_qc_target_eligible'] != 'true':
            raise ValueError(f'Unexpected pre-QC MIC status: {key}')
        row['eligible_mic'], row['exclusion_reasons'] = expected
        if row['target_status'] not in ('ready_pending_genome_qc', 'ready', 'excluded_genome_species', 'excluded_lineage'):
            raise ValueError(f'Unexpected target status: {key}')
        row['target_status'] = ('excluded_genome_species' if sid in species_excluded else
                                'excluded_lineage' if sid in LINEAGE_EXCLUDED else 'ready')
        counts['excluded' if sid in excluded else 'included'] += 1
        if sid in included and row['antibiotic_id'] == 'meropenem':
            observations[row['observation_type']] += 1
    summary = json.loads(SUMMARY.read_text(encoding='utf-8'))
    summary.update(remaining_genome_decision='retain strong K. pneumoniae except six 2LV/3LV samples excluded by user',
                   remaining_genomes=len(included), species_in_scope_genomes=len(by_id) - len(species_excluded),
                   included_genomes=len(included), included_mic_pairs=counts['included'],
                   total_excluded_genomes=len(excluded), total_excluded_mic_pairs=counts['excluded'],
                   lineage_excluded_genomes=len(LINEAGE_EXCLUDED), lineage_excluded_sample_ids=sorted(LINEAGE_EXCLUDED),
                   lineage_excluded_mic_pairs=sum(row['sample_id'] in LINEAGE_EXCLUDED for row in targets),
                   meropenem_observation_types=dict(observations),
                   assembly_review_flags_are_exclusion=False)
    write(REVIEW, rf, review)
    write(MANIFEST, mf, manifest)
    write(TARGETS, tf, targets)
    SUMMARY.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + '\n', encoding='utf-8')
    print(json.dumps({'included_genomes': len(included), 'excluded_genomes': len(excluded),
                      'included_mic_pairs': counts['included'], 'excluded_mic_pairs': counts['excluded'],
                      'meropenem_observation_types': dict(observations)}, indent=2))


if __name__ == '__main__':
    main()
