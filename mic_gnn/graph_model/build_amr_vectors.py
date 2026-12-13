#!/usr/bin/env python3
"""Encode successful AMRFinder calls with a train-only vocabulary."""
import argparse
import csv
import json
from pathlib import Path


def read(path):
    with path.open(newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        return reader.fieldnames or [], list(reader)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--graphs', type=Path, required=True, help='Output directory of build_graphs_gpu.py')
    p.add_argument('--splits', type=Path, required=True, help='TSV containing sample_id and split')
    p.add_argument('--output', type=Path, required=True, help='New output directory')
    a = p.parse_args()
    fields, summary = read(a.graphs / 'graph_summary.tsv')
    if 'sample_id' not in fields or not summary:
        p.error('graph summary is empty or lacks sample_id')
    samples = [r['sample_id'] for r in summary]
    if len(samples) != len(set(samples)):
        p.error('duplicate sample in graph summary')
    fields, splits = read(a.splits)
    if not {'sample_id', 'split'} <= set(fields):
        p.error('split file must contain sample_id and split')
    assignments = {}
    for r in splits:
        sid = r['sample_id']
        if sid in assignments:
            p.error(f'duplicate sample in splits: {sid}')
        if r['split'] not in {'train', 'validation', 'test'}:
            p.error(f'invalid split for {sid}: {r["split"]}')
        assignments[sid] = r['split']
    missing = set(samples) - assignments.keys()
    if missing:
        p.error(f'{len(missing)} graph samples missing from split file: {sorted(missing)[:5]}')
    fields, rows = read(a.graphs / 'amr_calls.tsv')
    if not {'sample_id', 'element_symbol'} <= set(fields):
        p.error('AMR calls file missing required columns')
    calls = {sid: set() for sid in samples}
    for r in rows:
        if r['sample_id'] not in calls or not r['element_symbol']:
            p.error('AMR calls contain an unknown sample or empty symbol')
        calls[r['sample_id']].add(r['element_symbol'])
    train = [sid for sid in samples if assignments[sid] == 'train']
    if not train:
        p.error('no training samples in graph output')
    vocabulary = sorted(set().union(*(calls[sid] for sid in train)))
    known = set(vocabulary)
    a.output.mkdir(parents=True, exist_ok=False)
    with (a.output / 'amr_vectors.tsv').open('w', newline='') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(['sample_id', *vocabulary])
        for sid in samples:
            w.writerow([sid, *(int(symbol in calls[sid]) for symbol in vocabulary)])
    with (a.output / 'unseen_symbols.tsv').open('w', newline='') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(['sample_id', 'split', 'element_symbol'])
        for sid in samples:
            for symbol in sorted(calls[sid] - known):
                w.writerow([sid, assignments[sid], symbol])
    (a.output / 'feature_dictionary.json').write_text(json.dumps({'features': vocabulary, 'training_samples': len(train), 'samples': len(samples), 'splits_file': str(a.splits.resolve()), 'source': str(a.graphs.resolve()), 'encoding': '1 if AMRFinder Type AMR reports Element symbol, else 0; vocabulary from train only'}, indent=2) + '\n')
    print(f'Wrote {len(samples)} vectors with {len(vocabulary)} train features to {a.output}')


if __name__ == '__main__':
    main()
