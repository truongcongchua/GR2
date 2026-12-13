#!/usr/bin/env python3
"""Apply the agreed MLST grouping policy without changing genome eligibility."""
import csv
import json
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / 'genome_processing/lineage_mlst'
MLST = BASE / 'lineage_assignments.tsv'
MASH = ROOT / 'genome_processing/mash_provisional_groups.tsv'
QC = ROOT / 'genome_processing/species_assembly_review.tsv'
MANIFEST = ROOT / 'data/manifests/sample_manifest.tsv'
OUTPUT = BASE / 'lineage_grouping_policy.tsv'
SUMMARY = BASE / 'lineage_grouping_summary.json'


def read(path):
    with path.open(newline='', encoding='utf-8') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def keyed(rows, name):
    result = {r['sample_id']: r for r in rows}
    if len(result) != len(rows):
        raise ValueError(f'Duplicate sample ID in {name}')
    return result


def main():
    mlst = keyed(read(MLST), 'MLST')
    mash = keyed(read(MASH), 'Mash')
    qc = keyed(read(QC), 'QC')
    kept = {r['sample_id'] for r in read(MANIFEST) if r['genome_eligible'] == 'true'}
    if not kept <= set(mlst) or not kept <= set(mash) or not kept <= set(qc):
        raise ValueError('MLST, Mash, QC and eligible manifest sample IDs differ')
    fields = ['sample_id', 'raw_st', 'call_status', 'lineage_group_id',
              'primary_unseen_st_eligible', 'policy_reason', 'mash_group_id',
              'assembly_review_flags']
    rows = []
    for sid in sorted(kept):
        record = mlst[sid]
        st = record['st']
        status = record['call_status']
        if status == 'exact_st' and re.fullmatch(r'ST\d+', st):
            group, eligible, reason = st, 'true', 'exact_st'
        elif status == 'closest_profile' and re.fullmatch(r'ST\d+-1LV', st):
            group, eligible, reason = st.split('-')[0], 'true', 'one_locus_variant_grouped_with_nearest_st'
        elif status == 'no_call' and st == 'NA':
            group, eligible, reason = '', 'false', 'no_st_call_needs_assembly_review'
        else:
            raise ValueError(f'Unexpected MLST result for {sid}: {st}, {status}')
        rows.append(dict(sample_id=sid, raw_st=st, call_status=status,
                         lineage_group_id=group, primary_unseen_st_eligible=eligible,
                         policy_reason=reason, mash_group_id=mash[sid]['group_id'],
                         assembly_review_flags=qc[sid]['assembly_review_flags']))
    counts = Counter(r['policy_reason'] for r in rows)
    if counts != {'exact_st': 1577, 'one_locus_variant_grouped_with_nearest_st': 52,
                  'no_st_call_needs_assembly_review': 1}:
        raise ValueError(f'Unexpected grouping counts: {counts}')
    with OUTPUT.open('w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fields, delimiter='\t', lineterminator='\n')
        writer.writeheader(); writer.writerows(rows)
    summary = {'eligible_genomes': len(kept), 'primary_unseen_st_eligible': 1629,
               'outside_primary_unseen_st_analysis': 1, 'policy_counts': dict(counts),
               'no_call_sample': '573.14412',
               'no_call_assembly_metrics': {'total_bp': qc['573.14412']['total_bp'],
                                            'contigs': qc['573.14412']['contigs'],
                                            'n50': qc['573.14412']['n50'],
                                            'review_flags': qc['573.14412']['assembly_review_flags']},
               'note': 'Grouping policy is not a final train/validation/test split; Mash groups remain provisional.'}
    SUMMARY.write_text(json.dumps(summary, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == '__main__':
    main()
