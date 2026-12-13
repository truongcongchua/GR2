"""Select the cohort from the current genome split, with validation."""
import csv
from pathlib import Path

SPLIT = Path(__file__).resolve().parents[1] / 'data/splits/exploratory_species_qc_seed42/genome_splits.tsv'

def selected_ids():
    with SPLIT.open(newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        if not {'sample_id', 'split'} <= set(reader.fieldnames or []):
            raise ValueError(f'{SPLIT}: missing sample_id or split')
        rows = list(reader)
    ids = [r['sample_id'] for r in rows]
    if not ids or any(not x for x in ids) or len(ids) != len(set(ids)):
        raise ValueError('split contains no samples, empty IDs, or duplicate IDs')
    if any(r['split'] not in ('train', 'validation', 'test') for r in rows):
        raise ValueError('invalid split assignment')
    return set(ids)

def select_rows(rows):
    ids = selected_ids()
    samples = [r for r in rows if r['sample_id'] in ids]
    if len(samples) != len(ids) or {r['sample_id'] for r in samples} != ids:
        raise ValueError('selected genome IDs are missing or duplicated in assembly metrics')
    return samples
