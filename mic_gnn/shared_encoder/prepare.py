"""Prepare train-only family references and per-protein train/validation records.

Existing STRING selection is retained as provenance, not asserted to be all-proteome mapping.
No test inventory or test phenotype is read.
"""
import argparse
import collections
import csv
import gzip
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'baselines'))
from build_variant_inputs import cds_body


def rows(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt', newline='') as f:
        yield from csv.DictReader(f, delimiter='\t')


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(4 << 20), b''):
            h.update(block)
    return h.hexdigest()


def save_json(path, obj):
    path.write_text(json.dumps(obj, indent=2) + '\n')


def build_corpus(a):
    splits = {r['sample_id']: r['split'] for r in rows(a.splits)}
    active = {s: p for s, p in splits.items() if p in ('train', 'validation')}
    membership = collections.defaultdict(dict)
    for r in rows(a.membership):
        if splits.get(r['sample_id']) != 'train':
            raise ValueError('non-train membership')
        if r['protein_id'] in membership[r['sample_id']]:
            raise ValueError('duplicate membership')
        membership[r['sample_id']][r['protein_id']] = r['family_id']
    family_names = [''] + sorted({f for d in membership.values() for f in d.values()})
    family_ids = {f: i for i, f in enumerate(family_names)}
    # Only a complete exact allele match is treated as a verified allele label.
    calls = collections.defaultdict(lambda: collections.defaultdict(set))
    for r in rows(a.inventory / 'amrfinder_exact_links.tsv'):
        if r['sample_id'] not in active:
            continue
        if r['method'] == 'ALLELEX' and float(r['reference_coverage_pct']) == 100 and float(r['reference_identity_pct']) == 100:
            calls[r['sample_id']][r['protein_id']].add(r['reference_accession'] + ':' + r['element_symbol'])
    allele_names = [''] + sorted({v for s in active if active[s] == 'train' for vs in calls[s].values() for v in vs})
    allele_ids = {v: i for i, v in enumerate(allele_names)}
    seqs, seq_lookup, dna, dna_lookup, dna_seq, valid_dna = [], {}, [], {}, [], []
    train_seqs, exact_families, votes = set(), collections.defaultdict(set), collections.defaultdict(collections.Counter)
    audit, totals = [], collections.Counter()
    out = a.output
    (out / 'samples').mkdir(parents=True, exist_ok=True)
    for j, sid in enumerate(sorted(active, key=lambda s: (active[s] != 'train', s))):
        is_train = active[sid] == 'train'
        arrays = collections.defaultdict(list)
        pids, string_ids, sample_votes = [], [], set()
        source = a.inventory / 'samples' / (sid + '.tsv.gz')
        for r in rows(source):
            pid, aa, nt = r['protein_id'], r['aa_sequence'].upper().rstrip('*'), r['cds_sequence'].upper()
            if r['sample_id'] != sid or not aa:
                raise ValueError('invalid protein')
            seqid = seq_lookup.get(aa)
            if seqid is None:
                seqid = len(seqs); seqs.append(aa); seq_lookup[aa] = seqid
            key = (seqid, nt)
            cid = dna_lookup.get(key)
            if cid is None:
                cid = len(dna); dna_lookup[key] = cid
                body = cds_body(nt, aa)
                dna.append(body); dna_seq.append(seqid); valid_dna.append(bool(body))
            fam = family_ids.get(membership[sid].get(pid, ''), 0)
            als = sorted(calls[sid].get(pid, set()))
            aid = allele_ids.get(als[0], 0) if len(als) == 1 else 0
            mapping = {'mapped_existing': 0, 'selected_unmapped': 1,
                       'not_submitted_existing_selection': 2, 'selected_no_mapping_record': 3}[r['mapping_status']]
            strings = [s for s in r['string_ids'].split(';') if s and s not in ('NA', '-')]
            if bool(strings) != (mapping == 0):
                raise ValueError('mapping status/STRING mismatch')
            q = r['quality_mask'].split(';')
            arrays['seq'].append(seqid); arrays['cds'].append(cid); arrays['family'].append(fam)
            arrays['allele'].append(aid); arrays['mapping'].append(mapping)
            arrays['quality'].append([float(len(als) == 1), float(bool(als) and aid == 0), float(len(als) > 1),
                float('near_contig_edge_30bp' in q), float(bool(r['assembly_review_flags'])),
                float('*' in aa), sum(c not in 'ACDEFGHIKLMNPQRSTVWY' for c in aa)/len(aa)])
            pids.append(pid); string_ids.append(strings)
            if is_train:
                train_seqs.add(seqid)
                if fam:
                    exact_families[seqid].add(fam)
                    sample_votes.add((fam, cid))
            totals[r['mapping_status']] += 1
        if len(pids) != len(set(pids)):
            raise ValueError('duplicate protein ID')
        if is_train:
            if len(membership[sid]) != sum(f > 0 for f in arrays['family']):
                raise ValueError('membership missing from inventory')
            for f, c in sample_votes:
                votes[f][c] += 1
        torch.save({**{k: torch.tensor(v, dtype=torch.float32 if k == 'quality' else torch.int32) for k, v in arrays.items()},
                    'protein_ids': pids, 'string_ids': string_ids, 'split': active[sid]}, out / 'samples' / (sid + '.pt'))
        audit.append({'sample_id': sid, 'split': active[sid], 'proteins': len(pids), 'sha256': sha(source)})
        if (j + 1) % 50 == 0:
            print('inventory', j + 1, '/', len(active), 'unique AA', len(seqs), 'unique CDS', len(dna), flush=True)
    references = {}
    for f, counts in votes.items():
        valid = [c for c in counts if valid_dna[c]]
        candidates = valid or list(counts)
        cid = min(candidates, key=lambda c: (-counts[c], hashlib.sha256((seqs[dna_seq[c]] + dna[c]).encode()).hexdigest()))
        references[f] = cid
    corpus = {'sequences': seqs, 'cds': dna, 'cds_seq': torch.tensor(dna_seq, dtype=torch.int32),
              'cds_valid': torch.tensor(valid_dna), 'train_sequences': sorted(train_seqs),
              'family_names': family_names, 'allele_names': allele_names, 'references': {str(f): c for f, c in references.items()},
              'exact_families': {str(s): sorted(fs) for s, fs in exact_families.items()}, 'splits': active}
    torch.save(corpus, out / 'corpus.pt')
    save_json(out / 'inventory_audit.json', {'samples': audit, 'mapping_counts': dict(totals),
        'unique_sequences': len(seqs), 'unique_cds': len(dna), 'families': len(family_names)-1,
        'reference_policy': 'modal translation-verified CDS, one vote per distinct isolate/CDS; train only; SHA256 tie break',
        'sources': {str(p): sha(p) for p in (a.splits, a.membership, a.inventory / 'amrfinder_exact_links.tsv')},
        'scope': 'train and validation inventory only; no test inventory read; exploratory split, not lineage held out',
        'family_policy': 'train Panaroo membership; held-out exact sequence match or BLASTp to frozen modal family reference',
        'allele_policy': 'AMRFinder ALLELEX plus 100% reference coverage and identity; train vocabulary; multiple distinct calls masked ambiguous'})
    print('Corpus complete', len(seqs), 'sequences', len(dna), 'CDS', flush=True)


def assign_families(a):
    out = a.output
    c = torch.load(out / 'corpus.pt', weights_only=True, map_location='cpu')
    seqs = c['sequences']
    family = torch.zeros(len(seqs), dtype=torch.int32)
    status = torch.zeros(len(seqs), dtype=torch.int8)  # 0 unknown, 1 exact, 2 BLAST, 3 ambiguous
    for s, fs in c['exact_families'].items():
        if len(fs) == 1:
            family[int(s)] = fs[0]; status[int(s)] = 1
        else:
            status[int(s)] = 3
    refs = out / 'family_references.faa'
    with refs.open('w') as f:
        for fam, cid in c['references'].items():
            f.write('>f' + fam + '\n' + seqs[int(c['cds_seq'][cid])] + '\n')
    query = out / 'family_queries.faa'
    with query.open('w') as f:
        for s, seq in enumerate(seqs):
            if status[s] == 0:
                f.write(f'>q{s}\n{seq}\n')
    hitpath = out / 'family_hits.tsv'
    if query.stat().st_size:
        subprocess.run(['makeblastdb', '-in', str(refs), '-dbtype', 'prot'], check=True, stdout=subprocess.DEVNULL)
        if not (out / 'blast_complete.json').exists():
            cmd = ['blastp', '-query', str(query), '-db', str(refs), '-out', str(hitpath),
                   '-outfmt', '6 qseqid sseqid pident length qlen slen evalue bitscore',
                   '-evalue', '1e-10', '-max_target_seqs', str(len(c['references'])), '-num_threads', str(a.threads)]
            print('BLAST queries', int((status == 0).sum()), 'references', len(c['references']), flush=True)
            subprocess.run(cmd, check=True)
            save_json(out / 'blast_complete.json', {'command': cmd, 'version': subprocess.check_output(['blastp', '-version'], text=True).splitlines()[0]})
        best, winners = {}, {}
        with hitpath.open() as f:
            for line in f:
                q, ref, ident, length, qlen, slen, ev, score = line.split()
                if float(ident) < 90 or 100*int(length)/int(qlen) < 80 or 100*int(length)/int(slen) < 80:
                    continue
                s, fam, score = int(q[1:]), int(ref[1:]), float(score)
                if score > best.get(s, -float('inf')):
                    best[s] = score; winners[s] = {fam}
                elif score == best[s]:
                    winners[s].add(fam)
        for s, fs in winners.items():
            if len(fs) == 1:
                family[s] = next(iter(fs)); status[s] = 2
            else:
                status[s] = 3
    torch.save({'family': family, 'status': status}, out / 'sequence_families.pt')
    save_json(out / 'family_assignment.json', {'counts_unique_sequences': {str(k): int((status == k).sum()) for k in range(4)},
        'reference_sha256': sha(refs), 'identity_pct': 90, 'coverage_pct_both': 80,
        'ties': 'equal best bit score between families is ambiguous; no arbitrary assignment',
        'warning': 'family similarity assignment is not proof of orthology or functional equivalence; unknown retained'})


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--inventory', type=Path, default=ROOT / 'mic_gnn/protein_inventory/inventory_v1')
    p.add_argument('--splits', type=Path, default=ROOT / 'mic_gnn/data/splits/exploratory_locked_cohort_seed42/genome_splits.tsv')
    p.add_argument('--membership', type=Path, default=ROOT / 'mic_gnn/gene_family/panaroo_exploratory_train_seed42/membership/train_membership.tsv')
    p.add_argument('--threads', type=int, default=4)
    p.add_argument('--stage', choices=['corpus', 'families'], required=True)
    a = p.parse_args()
    torch.set_num_threads(2)
    a.output.mkdir(parents=True, exist_ok=True)
    if a.stage == 'corpus':
        if (a.output / 'corpus.pt').exists():
            raise FileExistsError('corpus already complete; use a new output')
        build_corpus(a)
    else:
        assign_families(a)


if __name__ == '__main__':
    main()
