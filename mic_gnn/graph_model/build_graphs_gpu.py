#!/usr/bin/env python3
"""Build exploratory STRING graphs and AMR calls from completed analyses."""
import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

import torch

ROOT = Path(__file__).resolve().parents[2]
BASE = Path('/media/data3/biodataset/Kp_MCG78578')

def read_tsv(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--mapping', type=Path, required=True)
    p.add_argument('--source', type=Path, required=True, help='Directory containing per-sample analysis directories')
    p.add_argument('--output', type=Path, required=True, help='New output directory')
    p.add_argument('--info', type=Path, default=BASE / 'AccessoryData/272620.protein.info.v12.0.txt')
    p.add_argument('--links', type=Path, default=BASE / 'InteractionData/272620.protein.links.v12.0.txt')
    p.add_argument('--min-score', type=int, default=0, help='Minimum STRING combined score (0–1000)')
    p.add_argument('--device', default='cuda:0')
    a = p.parse_args()
    if not 0 <= a.min_score <= 1000:
        p.error('--min-score must be between 0 and 1000')
    device = torch.device(a.device)
    if device.type != 'cuda' or not torch.cuda.is_available():
        p.error('A working CUDA device is required')
    torch.empty(1, device=device)  # Fail before creating output if the selected GPU is invalid.
    mapping = read_tsv(a.mapping)
    needed = {'sample_id', 'protein_id', 'status', 'string_id'}
    if mapping and not needed <= mapping[0].keys():
        p.error('mapping is empty or missing required columns')
    nodes = defaultdict(set)
    counts = defaultdict(Counter)
    for row in mapping:
        sid = row['sample_id']
        counts[sid][row['status']] += 1
        if row['status'] == 'unique_top':
            if not row['string_id']:
                raise ValueError(f'{sid}: unique_top without STRING ID')
            nodes[sid].add(row['string_id'])
    inventory = a.mapping.parent / 'samples.tsv'
    if not inventory.is_file():
        p.error('mapping directory must contain samples.tsv from pilot_mapping.py')
    inventory_rows = read_tsv(inventory)
    sample_ids = [r['sample_id'] for r in inventory_rows]
    if not sample_ids or len(set(sample_ids)) != len(sample_ids):
        p.error('samples.tsv is empty or contains duplicate IDs')
    if set(counts) - set(sample_ids):
        p.error('mapping contains samples absent from samples.tsv')
    for sid in sample_ids:
        counts[sid]  # Include successfully processed samples with no selected proteins.
    wanted = set().union(*nodes.values()) if nodes else set()
    sizes = {r['#string_protein_id']: int(r['protein_size']) for r in read_tsv(a.info) if r['#string_protein_id'] in wanted}
    if wanted - sizes.keys():
        raise ValueError('STRING info is missing mapped IDs')
    edges = {}
    with a.links.open() as f:
        next(f)
        for line in f:
            x, y, score = line.split()
            score = int(score)
            if x in wanted and y in wanted and x != y and score >= a.min_score:
                key = tuple(sorted((x, y)))
                if key in edges and edges[key] != score:
                    raise ValueError(f'Conflicting scores for {key}')
                edges[key] = score
    calls = {}
    for sid in sorted(counts):
        folder = a.source / sid
        status = json.loads((folder / 'status.json').read_text())
        amr_status = folder / 'amr_status.json'
        amr_ok = json.loads(amr_status.read_text()).get('status') == 'success' if amr_status.exists() else status.get('amrfinder') == 'success'
        if status.get('annotation') != 'success' or not amr_ok:
            raise ValueError(f'{sid}: annotation or AMRFinder did not succeed')
        rows = read_tsv(folder / 'amrfinder.tsv')
        calls[sid] = sorted({r['Element symbol'] for r in rows if r['Type'].upper() == 'AMR' and r['Element symbol'] not in ('', 'NA')})
    a.output.mkdir(parents=True, exist_ok=False)
    graphs = {}
    with (a.output / 'graph_summary.tsv').open('w', newline='') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(['sample_id', 'mapped_nodes', 'edges', 'isolated_nodes', 'unique_top', 'tied_top', 'unmapped', 'graph_empty'])
        for sid in sorted(counts):
            ids = sorted(nodes[sid]); index = {v: i for i, v in enumerate(ids)}
            sub = [(index[x], index[y], score) for (x, y), score in edges.items() if x in index and y in index]
            n = len(ids)
            adjacency = torch.zeros((n, n), device=device)
            scores = torch.zeros((n, n), device=device)
            if sub:
                i = torch.tensor([x[0] for x in sub], device=device)
                j = torch.tensor([x[1] for x in sub], device=device)
                v = torch.tensor([x[2] for x in sub], dtype=torch.float32, device=device)
                adjacency[i, j] = adjacency[j, i] = 1
                scores[i, j] = scores[j, i] = v
            degree = adjacency.sum(1)
            average = scores.sum(1) / degree.clamp_min(1)
            features = torch.stack((degree, average, torch.tensor([sizes[x] for x in ids], device=device, dtype=torch.float32)), dim=1)
            with_loops = adjacency + torch.eye(n, device=device)
            inv = with_loops.sum(1).rsqrt()
            normalized = inv[:, None] * with_loops * inv[None, :]
            graphs[sid] = {'node_ids': ids, 'x': features.cpu(), 'adj': normalized.cpu(), 'edges': sub}
            c = counts[sid]
            w.writerow([sid, n, len(sub), int((degree == 0).sum().item()), c['unique_top'], c['tied_top'], c['unmapped'], int(n == 0)])
    torch.save(graphs, a.output / 'graphs.pt')
    with (a.output / 'amr_calls.tsv').open('w', newline='') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n'); w.writerow(['sample_id', 'element_symbol'])
        for sid, symbols in calls.items():
            for symbol in symbols: w.writerow([sid, symbol])
    (a.output / 'metadata.json').write_text(json.dumps({'samples_in_mapping': len(counts), 'device': str(device), 'gpu': torch.cuda.get_device_name(device), 'mapping': str(a.mapping.resolve()), 'source': str(a.source.resolve()), 'string_info': str(a.info.resolve()), 'string_links': str(a.links.resolve()), 'min_combined_score': a.min_score, 'nodes': 'unique_top only; tied mappings excluded', 'features': ['degree', 'mean_combined_score', 'string_protein_size'], 'adjacency': 'unweighted symmetric normalized with self loops', 'warning': 'Samples are taken from samples.tsv; AMR vocabulary must be fitted on train only. QC and mapping are exploratory.'}, indent=2) + '\n')
    print(f'Wrote {len(counts)} graphs to {a.output}')

if __name__ == '__main__':
    main()
