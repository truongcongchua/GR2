#!/usr/bin/env python3
"""Build conservative gene-family states from completed AMRFinderPlus reports."""
import argparse
import csv
import hashlib
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FAMILIES = ('blaKPC', 'blaNDM', 'blaVIM', 'blaIMP', 'blaOXA-48')
COLUMNS = ['sample_id', 'gene_id', 'state', 'quality_mask', 'reason', 'hit_count', 'symbols', 'protein_ids', 'methods', 'reference_accessions', 'source_file']


def read_tsv(path):
    with path.open(newline='') as stream:
        return list(csv.DictReader(stream, delimiter='\t'))


def write_tsv(path, columns, rows):
    with path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def sha256(path):
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def panel_from_database(path):
    # Exact symbols from the external database, not a vocabulary fitted on cohort.
    panel = {family: {} for family in FAMILIES}
    with path.open() as stream:
        for line in stream:
            if not line.startswith('>'):
                continue
            parts = line[1:].strip().split('|')
            if len(parts) < 5:
                continue
            accession, symbol = parts[0], parts[3]
            for family in FAMILIES:
                if re.fullmatch(re.escape(family) + r'(?:-\d+[A-Za-z0-9.]*)?', symbol, re.I):
                    panel[family].setdefault(symbol, set()).add(accession)
    if any(not symbols for symbols in panel.values()):
        raise ValueError('Reference database is missing one of the configured families')
    return panel


def contig_lengths(path):
    result = {}
    name = None
    with path.open() as stream:
        for line in stream:
            if line.startswith('>'):
                name = line[1:].split()[0]
                if name in result:
                    raise ValueError('Duplicate contig identifier')
                result[name] = 0
            elif name is not None:
                result[name] += len(line.strip())
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--samples', type=Path, default=ROOT / 'mic_gnn/genome_processing/species_assembly_review.tsv')
    parser.add_argument('--source', type=Path, default=ROOT / 'mic_gnn/genome_processing/annotation_amr')
    parser.add_argument('--database', type=Path, default=ROOT / 'mic_gnn/genome_processing/db/amrfinder/2026-08-07.1/AMRProt.fa')
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--device', choices=['cpu', 'cuda'], default='cpu')
    parser.add_argument('--edge-bp', type=int, default=100, help='Mark hits within this many bases of a contig end as uncertain')
    args = parser.parse_args()
    if args.edge_bp < 0:
        parser.error('--edge-bp must be non-negative')
    samples = read_tsv(args.samples)
    if not samples or 'sample_id' not in samples[0]:
        parser.error('samples must contain sample_id')
    if len({r['sample_id'] for r in samples}) != len(samples):
        parser.error('duplicate sample IDs')
    panel = panel_from_database(args.database)
    symbol_to_gene = {symbol: family for family, symbols in panel.items() for symbol in symbols}
    args.output.mkdir(parents=True, exist_ok=False)
    panel_rows = [{'gene_id': gene, 'symbol': symbol, 'reference_accessions': ';'.join(sorted(ids))} for gene, symbols in panel.items() for symbol, ids in sorted(symbols.items())]
    write_tsv(args.output / 'panel.tsv', ['gene_id', 'symbol', 'reference_accessions'], panel_rows)
    rows, evidence = [], []
    required = {'Element symbol', 'Protein id', 'Method', 'Contig id', 'Start', 'Stop', 'Closest reference accession'}
    for sample in samples:
        sid = sample['sample_id']
        folder = args.source / sid
        path = folder / 'amrfinder.tsv'
        hits = defaultdict(list)
        failure = ''
        try:
            status = json.loads((folder / 'status.json').read_text())
            if status.get('sample_id') != sid or status.get('annotation') != 'success' or status.get('amrfinder') != 'success':
                raise ValueError('analysis_not_successful')
            log = (folder / 'amrfinder.log').read_text()
            if f'Database version: {args.database.parent.name}' not in log:
                raise ValueError('database_version_mismatch')
            if 'Software version:' not in log or 'AMRFinder combined translated and protein' not in log:
                raise ValueError('unverified_search_configuration')
            if sample.get('genome_eligible', 'true').lower() != 'true':
                raise ValueError('genome_not_eligible')
            if sample.get('assembly_review_flags', '').strip() not in ('', '-', 'NA'):
                raise ValueError('assembly_review_flags')
            lengths = contig_lengths(folder / 'prokka/annotation.fna')
            if not lengths:
                raise ValueError('empty_assembly')
            with path.open(newline='') as stream:
                reader = csv.DictReader(stream, delimiter='\t')
                if not reader.fieldnames or not required.issubset(reader.fieldnames):
                    raise ValueError('invalid_amrfinder_columns')
                for hit in reader:
                    gene = symbol_to_gene.get(hit['Element symbol'])
                    if not gene:
                        continue
                    method = hit['Method'].upper()
                    try:
                        start, stop = int(hit['Start']), int(hit['Stop'])
                        length = lengths[hit['Contig id']]
                        if min(start, stop) < 1 or max(start, stop) > length:
                            raise ValueError('invalid coordinates')
                        edge = min(start, stop) - 1 < args.edge_bp or length - max(start, stop) < args.edge_bp
                    except (KeyError, ValueError):
                        edge = True
                    uncertain = edge or 'PARTIAL' in method or 'INTERNAL' in method or 'POINT' in method or 'TRUNC' in method
                    hit['uncertain_reason'] = 'edge_or_invalid_coordinates' if edge else ('partial_or_mutation_call' if uncertain else '')
                    hits[gene].append(hit)
                    evidence.append({'sample_id': sid, 'gene_id': gene, 'symbol': hit['Element symbol'], 'protein_id': hit['Protein id'], 'method': method, 'contig_id': hit['Contig id'], 'start': hit['Start'], 'stop': hit['Stop'], 'reference_accession': hit['Closest reference accession'], 'uncertain_reason': hit['uncertain_reason'], 'source_file': str(path)})
        except (OSError, ValueError, json.JSONDecodeError) as exc:
            failure = str(exc) if isinstance(exc, ValueError) and not isinstance(exc, json.JSONDecodeError) else 'missing_or_invalid_input'
            hits.clear()
        for gene in FAMILIES:
            found = hits[gene]
            if failure:
                state, reason = 'unknown', failure
            elif any(not h['uncertain_reason'] for h in found):
                state, reason = 'present', 'amrfinder_complete_hit'
            elif found:
                state, reason = 'unknown', 'only_uncertain_hits'
            else:
                state, reason = 'not_detected', 'successful_search_no_matching_reported_symbol'
            def values(key):
                return ';'.join(sorted({h[key] for h in found if h[key] not in ('', 'NA')}))
            rows.append({'sample_id': sid, 'gene_id': gene, 'state': state, 'quality_mask': int(state != 'unknown'), 'reason': reason, 'hit_count': len(found), 'symbols': values('Element symbol'), 'protein_ids': values('Protein id'), 'methods': values('Method'), 'reference_accessions': values('Closest reference accession'), 'source_file': str(path) if path.exists() else ''})
    write_tsv(args.output / 'gene_states.tsv', COLUMNS, rows)
    write_tsv(args.output / 'evidence.tsv', ['sample_id', 'gene_id', 'symbol', 'protein_id', 'method', 'contig_id', 'start', 'stop', 'reference_accession', 'uncertain_reason', 'source_file'], evidence)
    # GPU is used for aggregation; I/O and AMRFinder are CPU operations.
    codes = {'unknown': 0, 'not_detected': 1, 'present': 2}
    if args.device == 'cuda':
        import torch
        if not torch.cuda.is_available():
            raise RuntimeError('CUDA requested but not available')
        matrix = torch.tensor([codes[r['state']] for r in rows], device='cuda').reshape(len(samples), len(FAMILIES))
        totals = torch.stack([(matrix == n).sum(dim=1) for n in (2, 1, 0)], dim=1).cpu().tolist()
    else:
        totals = [[sum(r['state'] == state for r in rows[i * len(FAMILIES):(i + 1) * len(FAMILIES)]) for state in ('present', 'not_detected', 'unknown')] for i in range(len(samples))]
    write_tsv(args.output / 'sample_summary.tsv', ['sample_id', 'present', 'not_detected', 'unknown'], [dict(zip(['sample_id', 'present', 'not_detected', 'unknown'], [s['sample_id']] + v)) for s, v in zip(samples, totals)])
    counts = Counter(r['state'] for r in rows)
    meta = {'samples': len(samples), 'panel_families': list(FAMILIES), 'states': dict(counts), 'database': str(args.database.resolve()), 'database_sha256': sha256(args.database), 'samples_file': str(args.samples.resolve()), 'samples_sha256': sha256(args.samples), 'source': str(args.source.resolve()), 'device_for_summary': args.device, 'edge_bp': args.edge_bp, 'limitations': 'not_detected means no exact database symbol reported by the completed AMRFinder run, not proof of biological absence; this pilot panel excludes porins and other families; review QC and tool configuration.'}
    (args.output / 'metadata.json').write_text(json.dumps(meta, indent=2, ensure_ascii=False) + '\n')
    print(json.dumps(meta, ensure_ascii=False))

if __name__ == '__main__':
    main()
