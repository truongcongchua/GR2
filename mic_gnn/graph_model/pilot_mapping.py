#!/usr/bin/env python3
"""Exploratory mapping of AMRFinder AMR/virulence protein hits to STRING.

Not an eligibility decision or a final mapping policy. Run only into a new directory.
"""
import argparse
import csv
import hashlib
import json
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
STRING = Path('/media/data3/biodataset/Kp_MCG78578/AccessoryData/272620.protein.sequences.v12.0.fa')
BLAST = ROOT / 'mic_gnn/genome_processing/env_amr/bin'


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1048576), b''):
            h.update(block)
    return h.hexdigest()


def fasta(path):
    name = None
    parts = []
    with path.open() as f:
        for line in f:
            if line.startswith('>'):
                if name is not None:
                    yield name, ''.join(parts)
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
        if name is not None:
            yield name, ''.join(parts)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--identity', type=float, default=90)
    p.add_argument('--coverage', type=float, default=80)
    p.add_argument('--source', choices=['full'], default='full')
    p.add_argument('--completed-snapshot', action='store_true', help='Process currently successful selected samples without waiting for full cohort')
    a = p.parse_args()
    if not 0 < a.identity <= 100 or not 0 < a.coverage <= 100:
        p.error('thresholds must be in (0, 100]')
    a.output.mkdir(parents=True, exist_ok=False)
    source = ROOT / 'mic_gnn/genome_processing' / a.source
    if a.completed_snapshot:
        with (ROOT / 'mic_gnn/data/splits/exploratory_species_qc_seed42/genome_splits.tsv').open() as f:
            expected = {r['sample_id'] for r in csv.DictReader(f, delimiter='\t')}
        samples = []
        for sid in sorted(expected):
            folder = source / sid
            status_file = folder / 'status.json'
            if not status_file.is_file():
                continue
            status = json.loads(status_file.read_text())
            if status.get('annotation') == 'success' and status.get('amrfinder') == 'success':
                samples.append(folder)
        if not samples:
            raise ValueError('no successfully completed samples')
        print(f'Processing snapshot of {len(samples)} completed samples from {len(expected)} selected', flush=True)
    elif a.source == 'full':
        summary = source / 'summary.tsv'
        qc_summary = source / 'qc_summary.json'
        if not summary.is_file() or not qc_summary.is_file():
            raise ValueError('full analysis and QC summary must be complete')
        with summary.open() as f:
            cohort = list(csv.DictReader(f, delimiter='\t'))
        with (ROOT / 'mic_gnn/data/splits/exploratory_species_qc_seed42/genome_splits.tsv').open() as f:
            expected = {r['sample_id'] for r in csv.DictReader(f, delimiter='\t')}
        if len(cohort) != len(expected) or {r['sample_id'] for r in cohort} != expected:
            raise ValueError('full cohort inventory incomplete or duplicate')
        if any(r.get('annotation') != 'success' or r.get('amrfinder') != 'success' for r in cohort):
            raise ValueError('full analysis includes failed samples; review before mapping')
        samples = sorted(source / sid for sid in expected)
    else:
        samples = sorted(d for d in source.iterdir() if d.is_dir() and (d / 'amrfinder.tsv').exists() and (d / 'prokka/annotation.faa').exists())
    for folder in samples:
        annotation = json.loads((folder / 'status.json').read_text())
        amr = json.loads((folder / 'amr_status.json').read_text()) if a.source == 'pilot' else annotation
        if annotation.get('annotation') != 'success' or (amr.get('status') if a.source == 'pilot' else amr.get('amrfinder')) != 'success':
            raise ValueError(f'{folder.name}: pilot analysis not successful')
    with (a.output / 'samples.tsv').open('w', newline='') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(['sample_id'])
        w.writerows([folder.name] for folder in samples)
    query = a.output / 'queries.faa'
    selected = []
    with query.open('w') as out:
        for folder in samples:
            with (folder / 'amrfinder.tsv').open() as f:
                rows = list(csv.DictReader(f, delimiter='\t'))
            proteins = {r['Protein id'] for r in rows if r['Type'].upper() in {'AMR', 'VIRULENCE'} and r['Protein id'] not in ('', 'NA')}
            seqs = dict(fasta(folder / 'prokka/annotation.faa'))
            missing = proteins - seqs.keys()
            if missing:
                raise ValueError(f'{folder.name}: missing protein IDs {sorted(missing)}')
            for idx, protein in enumerate(sorted(proteins)):
                qid = f'q{len(selected):07d}'
                selected.append((qid, folder.name, protein))
                out.write(f'>{qid}\n{seqs[protein]}\n')
    if not selected:
        raise ValueError('no AMR/virulence proteins found')
    db = a.output / 'string_db'
    subprocess.run([str(BLAST / 'makeblastdb'), '-in', str(STRING), '-dbtype', 'prot', '-out', str(db)], check=True, stdout=subprocess.DEVNULL)
    hits = a.output / 'blast.tsv'
    subprocess.run([str(BLAST / 'blastp'), '-query', str(query), '-db', str(db), '-evalue', '1e-10', '-max_target_seqs', '10000', '-num_threads', '2', '-outfmt', '6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore', '-out', str(hits)], check=True)
    candidates = {q: [] for q, _, _ in selected}
    with hits.open() as f:
        for row in csv.reader(f, delimiter='\t'):
            q, s, ident, length, qlen, slen, qs, qe, ss, se, ev, bits = row
            qc = 100 * (abs(int(qe)-int(qs))+1) / int(qlen)
            sc = 100 * (abs(int(se)-int(ss))+1) / int(slen)
            if float(ident) >= a.identity and qc >= a.coverage and sc >= a.coverage:
                candidates[q].append((float(bits), s, float(ident), qc, sc, ev))
    with (a.output / 'mapping.tsv').open('w') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(['sample_id', 'protein_id', 'status', 'string_id', 'bitscore', 'identity_pct', 'query_coverage_pct', 'subject_coverage_pct', 'evalue', 'passing_hits', 'tied_top_hits'])
        for q, sample, protein in selected:
            # BLAST can report multiple HSPs for a subject; keep its best passing HSP.
            by_subject = {}
            for hit in candidates[q]:
                if hit[1] not in by_subject or hit > by_subject[hit[1]]:
                    by_subject[hit[1]] = hit
            c = sorted(by_subject.values(), reverse=True)
            if not c:
                w.writerow([sample, protein, 'unmapped', '', '', '', '', '', '', 0, 0])
                continue
            top = [x for x in c if x[0] == c[0][0]]
            for bits, s, ident, qc, sc, ev in top:
                w.writerow([sample, protein, 'unique_top' if len(top) == 1 else 'tied_top', s, bits, ident, qc, sc, ev, len(c), len(top)])
    info = {'purpose': 'exploratory only; not final QC or mapping', 'source': a.source, 'completed_snapshot': a.completed_snapshot, 'samples': len(samples), 'selected_proteins': len(selected), 'selected_types': ['AMR', 'VIRULENCE'], 'identity_pct_min': a.identity, 'query_and_subject_coverage_pct_min': a.coverage, 'evalue_max': 1e-10, 'selection': 'highest BLAST bit score among passing single HSPs; exact-score ties retained', 'string_fasta': str(STRING), 'string_fasta_sha256': sha(STRING), 'blast_version': subprocess.check_output([str(BLAST / 'blastp'), '-version'], text=True).splitlines()[0], 'caveats': 'No paralog resolution; unreported nucleotide-only hits; multiple proteins per STRING ID retained; final eligibility remains pending.'}
    (a.output / 'metadata.json').write_text(json.dumps(info, indent=2) + '\n')

if __name__ == '__main__':
    main()
