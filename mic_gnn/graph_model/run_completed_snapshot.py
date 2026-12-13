#!/usr/bin/env python3
"""Process a snapshot of completed samples while annotation continues."""
import subprocess
import sys
from pathlib import Path

root = Path(__file__).resolve().parents[2]
graph = root / 'mic_gnn/graph_model'
output = graph / 'completed_snapshot'
output.mkdir(exist_ok=False)
commands = [
    [sys.executable, str(graph / 'pilot_mapping.py'), '--completed-snapshot', '--output', str(output / 'mapping')],
    [sys.executable, str(graph / 'build_graphs_gpu.py'), '--mapping', str(output / 'mapping/mapping.tsv'), '--source', str(root / 'mic_gnn/genome_processing/full'), '--output', str(output / 'graphs'), '--device', 'cuda:0'],
]
for cmd in commands:
    print('Starting:', ' '.join(cmd), flush=True)
    subprocess.run(cmd, cwd=root, check=True)
print('Snapshot complete; full-cohort job will create the final exploratory AMR vocabulary.', flush=True)
