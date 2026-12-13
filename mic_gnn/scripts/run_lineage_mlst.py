#!/usr/bin/env python3
"""Reproduce the original MLST run, including six samples later excluded by policy."""
import argparse
import csv
import hashlib
import json
import os
import re
import subprocess
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ENV = ROOT / 'genome_processing/env_kleborate'
OUT = ROOT / 'genome_processing/lineage_mlst'
MANIFEST = ROOT / 'data/manifests/sample_manifest.tsv'
MODULE = 'klebsiella_pneumo_complex__mlst'
GENES = ('gapA', 'infB', 'mdh', 'pgi', 'phoE', 'rpoB', 'tonB')


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def read(path):
    with path.open(newline='', encoding='utf-8') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=4)
    parser.add_argument('--batch-size', type=int, default=50)
    args = parser.parse_args()
    if args.workers < 1 or args.batch_size < 1:
        raise ValueError('workers and batch-size must be positive')
    manifest = read(MANIFEST)
    samples = sorted((r for r in manifest if r['genome_eligible'] == 'true' or
                      r['exclusion_reasons'] == 'user_excluded_mlst_2lv_3lv'), key=lambda r: r['sample_id'])
    if len(samples) != 1636 or len({r['sample_id'] for r in samples}) != len(samples):
        raise ValueError('Unexpected original MLST cohort')
    if any(not Path(r['genome_path']).is_file() for r in samples):
        raise ValueError('Missing genome file')
    data = ENV / 'lib/python3.15/site-packages/kleborate/modules' / MODULE / 'data'
    db_hashes = {p.name: sha(p) for p in [data / 'profiles.tsv', *(data / (g + '.fasta') for g in GENES)]}
    env = os.environ.copy()
    env['PATH'] = str(ENV / 'bin') + os.pathsep + env['PATH']
    version = subprocess.check_output([str(ENV / 'bin/kleborate'), '--version'], env=env, text=True).strip()
    batches = [samples[i:i + args.batch_size] for i in range(0, len(samples), args.batch_size)]
    OUT.mkdir(parents=True, exist_ok=True)
    def run(item):
        idx, batch = item
        folder = OUT / 'batches' / f'batch_{idx:03d}'
        folder.parent.mkdir(exist_ok=True)
        expected = {r['sample_id'] for r in batch}
        output = folder / (MODULE + '_output.txt')
        if output.exists():
            found = read(output)
            if len(found) == len(expected) and {r['strain'] for r in found} == expected:
                return idx, 'reused', found
            raise ValueError(f'Incomplete existing batch {idx}; inspect {folder}')
        if folder.exists() and any(folder.iterdir()):
            raise ValueError(f'Existing unfinished batch {idx}; inspect {folder}')
        folder.mkdir(exist_ok=True)
        command = [str(ENV / 'bin/kleborate'), '-a', *(r['genome_path'] for r in batch), '-o', str(folder), '-m', MODULE]
        with (folder / 'run.log').open('w') as log:
            process = subprocess.run(command, env=env, stdout=log, stderr=subprocess.STDOUT)
        if process.returncode != 0 or not output.exists():
            raise RuntimeError(f'Batch {idx} failed; see {folder / "run.log"}')
        found = read(output)
        if len(found) != len(expected) or {r['strain'] for r in found} != expected:
            raise ValueError(f'Batch {idx} produced unexpected sample IDs')
        return idx, 'computed', found
    results = []
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for result in pool.map(run, enumerate(batches)):
            results.append(result)
            print(f'batch {result[0]:03d}: {result[1]} ({len(result[2])} samples)', flush=True)
    raw = {r['strain']: r for _, _, rows in results for r in rows}
    if set(raw) != {r['sample_id'] for r in samples}:
        raise ValueError('Collected MLST IDs do not match eligible cohort')
    fields = ['sample_id', 'st', 'call_status', 'unknown_alleles', *GENES]
    rows = []
    for sid in sorted(raw):
        item = raw[sid]
        st = item[f'{MODULE}__ST']
        alleles = {g: item[f'{MODULE}__{g}'] for g in GENES}
        unknown = [g for g, value in alleles.items() if not value.isdigit()]
        status = ('exact_st' if re.fullmatch(r'ST\d+', st) else
                  'closest_profile' if re.fullmatch(r'ST\d+-\d+LV', st) else
                  'no_call')
        rows.append({'sample_id': sid, 'st': st, 'call_status': status,
                     'unknown_alleles': ';'.join(unknown), **alleles})
    with (OUT / 'lineage_assignments.tsv').open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fields, delimiter='\t', lineterminator='\n')
        w.writeheader(); w.writerows(rows)
    with (OUT / 'lineage_review.tsv').open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fields, delimiter='\t', lineterminator='\n')
        w.writeheader(); w.writerows(r for r in rows if r['call_status'] != 'exact_st')
    metadata = {'tool': version, 'module': MODULE, 'execution': 'CPU, parallel batches',
                'workers': args.workers, 'batch_size': args.batch_size,
                'manifest_sha256': sha(MANIFEST), 'database_sha256': db_hashes,
                'samples': len(rows), 'call_status_counts': dict(Counter(r['call_status'] for r in rows)),
                'distinct_called_st': len({r['st'] for r in rows if r['call_status'] == 'exact_st'}),
                'samples_with_unknown_alleles': sum(bool(r['unknown_alleles']) for r in rows),
                'lineage_assignments_sha256': sha(OUT / 'lineage_assignments.tsv')}
    (OUT / 'run_metadata.json').write_text(json.dumps(metadata, ensure_ascii=False, indent=2) + '\n')
    print(json.dumps({k: metadata[k] for k in ('samples', 'call_status_counts', 'distinct_called_st', 'samples_with_unknown_alleles')}, indent=2))


if __name__ == '__main__':
    main()
