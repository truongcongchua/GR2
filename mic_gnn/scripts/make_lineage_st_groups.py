#!/usr/bin/env python3
"""Make the group table for the lineage-held-out (ST) split from lineage_grouping_policy.tsv.

Each manifest sample gets group_id = lineage_group_id (ST; -1LV merged into nearest ST).
Samples without a group (no ST call, or outside the locked cohort) form their own group.
Never overwrites an existing output.
"""
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'genome_processing/lineage_mlst/st_groups_for_split.tsv'


def read(path):
    with path.open(newline='', encoding='utf-8') as f:
        return list(csv.DictReader(f, delimiter='\t'))


manifest = [r['sample_id'] for r in read(ROOT / 'data/manifests/sample_manifest.tsv')]
lineage = {r['sample_id']: r['lineage_group_id'] for r in read(ROOT / 'genome_processing/lineage_mlst/lineage_grouping_policy.tsv')}
with OUT.open('x', newline='', encoding='utf-8') as f:
    w = csv.writer(f, delimiter='\t', lineterminator='\n')
    w.writerow(['sample_id', 'group_id'])
    for sid in manifest:
        w.writerow([sid, lineage.get(sid) or sid])
print(f'Wrote {OUT} ({len(manifest)} samples)')
