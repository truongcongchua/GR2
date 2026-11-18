#!/usr/bin/env python3
"""Freeze train family references and assign individual inventory proteins with BLASTp."""
import argparse
import csv
import gzip
import hashlib
import json
import subprocess
from collections import defaultdict
from pathlib import Path

AA = 'ACDEFGHIKLMNPQRSTVWY'


def rows(path):
    with open(path, newline='') as f:
        yield from csv.DictReader(f, delimiter='\t')


def proteins(path):
    with gzip.open(path, 'rt', newline='') as f:
        yield from csv.DictReader(f, delimiter='\t')


def composition(seq):
    """Sequence-specific fixed encoder; last component is unknown residue fraction."""
    seq = seq.upper().rstrip('*')
    if not seq:
        raise ValueError('Empty protein sequence')
    return [seq.count(c) / len(seq) for c in AA] + [sum(c not in AA for c in seq) / len(seq)]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--splits', type=Path, required=True)
    p.add_argument('--inventory', type=Path, required=True, help='Directory containing samples/<sample_id>.tsv.gz')
    p.add_argument('--train-membership', type=Path, required=True, help='TSV sample_id, protein_id, family_id from train-only pangenome')
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--identity', type=float, default=90)
    p.add_argument('--coverage', type=float, default=80)
    p.add_argument('--threads', type=int, default=4)
    a = p.parse_args()
    if not 0 <= a.identity <= 100 or not 0 <= a.coverage <= 100 or a.threads < 1:
        p.error('invalid thresholds or threads')
    splits = {}
    for row in rows(a.splits):
        sid, split = row['sample_id'], row['split']
        if sid in splits or split not in ('train', 'validation', 'test'):
            raise ValueError(f'Invalid or duplicate split: {sid} {split}')
        splits[sid] = split
    members = {}
    for row in rows(a.train_membership):
        key = row['sample_id'], row['protein_id']
        fam = row['family_id'].strip()
        if splits.get(key[0]) != 'train' or not fam or key in members:
            raise ValueError(f'Invalid, duplicate, or non-train family member: {key}')
        members[key] = fam
    if not members:
        raise ValueError('Empty train membership')
    a.output.mkdir(parents=True, exist_ok=False)
    refs = a.output / 'references.faa'
    refmap = {}
    seen = set()
    with refs.open('w') as f:
        for sid in sorted(splits):
            if splits[sid] != 'train':
                continue
            for row in proteins(a.inventory / 'samples' / (sid + '.tsv.gz')):
                key = sid, row['protein_id']
                if key not in members:
                    continue
                seq = row['aa_sequence'].upper().rstrip('*')
                composition(seq)
                # Identical sequences in different families must remain distinct candidates.
                pair = members[key], seq
                seen.add(key)
                if pair not in refmap:
                    rid = 'r' + str(len(refmap))
                    refmap[pair] = rid
                    f.write(f'>{rid}\n{seq}\n')
    missing = members.keys() - seen
    if missing:
        raise ValueError(f'{len(missing)} family members absent from train inventory; example: {next(iter(missing))}')
    idfamily = {rid: fam for (fam, seq), rid in refmap.items()}
    (a.output / 'reference_families.json').write_text(json.dumps(idfamily, sort_keys=True) + '\n')
    subprocess.run(['makeblastdb', '-in', str(refs), '-dbtype', 'prot'], check=True, stdout=subprocess.DEVNULL)
    fields = ['sample_id', 'protein_id', 'split', 'family_id', 'family_status', 'string_ids', 'aa_sequence', 'sequence_features']
    with gzip.open(a.output / 'protein_families.tsv.gz', 'wt', newline='') as out:
        writer = csv.DictWriter(out, fieldnames=fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for sid in sorted(splits):
            sample = list(proteins(a.inventory / 'samples' / (sid + '.tsv.gz')))
            ids = [r['protein_id'] for r in sample]
            if len(set(ids)) != len(ids) or any(r['sample_id'] != sid for r in sample):
                raise ValueError(f'Duplicate protein or incorrect sample in {sid}')
            query = a.output / '_query.faa'
            with query.open('w') as f:
                for i, row in enumerate(sample):
                    seq = row['aa_sequence'].upper().rstrip('*')
                    composition(seq)
                    f.write(f'>q{i}\n{seq}\n')
            hits = defaultdict(dict)
            # Ask for every reference: a small max_target_seqs can hide ties.
            result = subprocess.run(['blastp', '-query', str(query), '-db', str(refs), '-outfmt', '6 qseqid sseqid pident length qlen slen evalue bitscore', '-evalue', '1e-10', '-max_target_seqs', str(len(refmap)), '-num_threads', str(a.threads)], check=True, capture_output=True, text=True)
            for line in result.stdout.splitlines():
                q, ref, ident, length, qlen, slen, evalue, score = line.split('\t')
                if float(ident) < a.identity or 100 * int(length) / int(qlen) < a.coverage or 100 * int(length) / int(slen) < a.coverage:
                    continue
                fam = idfamily[ref]
                hits[int(q[1:])][fam] = max(float(score), hits[int(q[1:])].get(fam, float('-inf')))
            for i, row in enumerate(sample):
                key = sid, row['protein_id']
                fam = members.get(key, '')
                status = 'train_pangenome' if fam else 'unknown'
                if not fam and hits[i]:
                    best = max(hits[i].values())
                    winners = [f for f, score in hits[i].items() if score == best]
                    if len(winners) == 1:
                        fam, status = winners[0], 'sequence_match'
                    else:
                        status = 'ambiguous'
                writer.writerow(dict(sample_id=sid, protein_id=row['protein_id'], split=splits[sid], family_id=fam, family_status=status, string_ids=row['string_ids'], aa_sequence=row['aa_sequence'], sequence_features=json.dumps(composition(row['aa_sequence']), separators=(',', ':'))))
            query.unlink()
    def digest(path):
        return hashlib.sha256(path.read_bytes()).hexdigest()
    (a.output / 'metadata.json').write_text(json.dumps({'split_sha256': digest(a.splits), 'membership_sha256': digest(a.train_membership), 'reference_sha256': digest(refs), 'identity_pct': a.identity, 'coverage_pct_both': a.coverage, 'evalue_max': 1e-10, 'blast_version': subprocess.check_output(['blastp', '-version'], text=True).splitlines()[0], 'encoder': '20 amino acid fractions plus other fraction', 'warning': 'Family membership must originate from a pangenome built only on this split train set; provenance cannot be inferred from membership alone.'}, indent=2) + '\n')

if __name__ == '__main__':
    main()
