#!/usr/bin/env python3
"""Run mapping, CUDA graph construction and AMR encoding after an existing run."""
import argparse
import csv
import fcntl
import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GRAPH = ROOT / 'mic_gnn/graph_model'
FULL = ROOT / 'mic_gnn/genome_processing/full'
SPLIT = ROOT / 'mic_gnn/data/splits/exploratory_species_qc_seed42/genome_splits.tsv'


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def active(pid):
    try:
        cmd = (Path('/proc') / str(pid) / 'cmdline').read_bytes()
    except FileNotFoundError:
        return False
    return b'genome_continue.py' in cmd


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--annotation-pid', type=int, required=True)
    p.add_argument('--device', default='cuda:0')
    args = p.parse_args()
    if not active(args.annotation_pid):
        p.error('annotation supervisor PID is not running genome_continue.py')
    lockpath = GRAPH / '.run_after_annotation.lock'
    with lockpath.open('w') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            p.error('another continuation is already running')
        destinations = [GRAPH / 'mapping_full', GRAPH / 'graphs_full', GRAPH / 'amr_vectors_full']
        if any(x.exists() for x in destinations):
            p.error('an output directory already exists; inspect it before running')
        split_hash = digest(SPLIT)
        print(f'Waiting for genome_continue.py PID {args.annotation_pid}; split SHA256 {split_hash}', flush=True)
        while active(args.annotation_pid):
            time.sleep(30)
        if digest(SPLIT) != split_hash:
            raise RuntimeError('split changed during annotation; review cohort before proceeding')
        summary, qc = FULL / 'summary.tsv', FULL / 'qc_summary.json'
        if not summary.is_file() or not qc.is_file():
            raise RuntimeError('annotation ended without summary or QC; inspect selected_cohort_run.log')
        with SPLIT.open(newline='') as f:
            expected = [r['sample_id'] for r in csv.DictReader(f, delimiter='\t')]
        with summary.open(newline='') as f:
            results = list(csv.DictReader(f, delimiter='\t'))
        if len(expected) != len(set(expected)) or len(results) != len(expected) or {r['sample_id'] for r in results} != set(expected):
            raise RuntimeError('summary does not match the selected split')
        failed = [r['sample_id'] for r in results if r.get('annotation') != 'success' or r.get('amrfinder') != 'success']
        if failed:
            raise RuntimeError(f'{len(failed)} samples failed; review before mapping: {failed[:10]}')
        qc_data = json.loads(qc.read_text())
        if qc_data.get('genomes') != len(expected):
            raise RuntimeError('QC genome count does not match selected split')
        import torch
        if not args.device.startswith('cuda') or not torch.cuda.is_available():
            raise RuntimeError('CUDA device unavailable')
        torch.empty(1, device=args.device)
        print(f'All {len(expected)} selected samples processed; using {torch.cuda.get_device_name(torch.device(args.device))} for graph construction.', flush=True)
        commands = [
            [sys.executable, str(GRAPH / 'pilot_mapping.py'), '--source', 'full', '--output', str(destinations[0])],
            [sys.executable, str(GRAPH / 'build_graphs_gpu.py'), '--mapping', str(destinations[0] / 'mapping.tsv'), '--source', str(FULL), '--output', str(destinations[1]), '--device', args.device],
            [sys.executable, str(GRAPH / 'build_amr_vectors.py'), '--graphs', str(destinations[1]), '--splits', str(SPLIT), '--output', str(destinations[2])],
        ]
        for command in commands:
            if digest(SPLIT) != split_hash:
                raise RuntimeError('split changed during pipeline; stopping')
            print('Starting:', ' '.join(command), flush=True)
            subprocess.run(command, cwd=ROOT, check=True)
        print('Completed mapping, CUDA graphs and AMR vectors.', flush=True)


if __name__ == '__main__':
    main()
