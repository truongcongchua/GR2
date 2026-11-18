"""Evaluate frozen E1--E4 checkpoints on the exploratory split's held-out test.

Preprocessing reuses train-only family references, sequence CNN and scalers. A few
validation samples are independently reconstructed to audit feature and prediction parity.
No model fitting, model selection, or threshold fitting is performed on test.
"""
import argparse
import collections
import csv
import json
import random
import subprocess
from pathlib import Path

import numpy as np
import torch

from prepare import ROOT, rows, sha
from features import project_edges, variant_features
from sequence import SequenceCNN, encode_sequence, pad, tokenize
from train import ProteinModel, EXPERIMENTS, make_batch, select_graph, targets_for
from run_m6 import SOURCE, read, metrics
from build_variant_inputs import cds_body
from mic_loss import normal_mic_nll


def save_json(p, data):
    p.write_text(json.dumps(data, indent=2)+'\n')


def context(a):
    manifest_path = a.run / 'inputs_manifest.json'
    manifest = json.loads(manifest_path.read_text())
    for path, expected in manifest['files'].items():
        if sha(path) != expected:
            raise ValueError('training input or implementation differs from frozen manifest: '+path)
    c = torch.load(a.inputs / 'corpus.pt', weights_only=True, map_location='cpu')
    if sha(a.inputs / 'family_references.faa') != json.loads((a.inputs / 'family_assignment.json').read_text())['reference_sha256']:
        raise ValueError('family reference has changed')
    source_audit = json.loads((a.inputs / 'inventory_audit.json').read_text())
    for path, expected in source_audit['sources'].items():
        if sha(path) != expected:
            raise ValueError('original preparation source has changed: '+path)
    # sequence_families.pt and the sequence scaler were not in the training manifest.
    # Reconstruct and verify both using the frozen validation graphs and train data.
    sf = torch.load(a.inputs / 'sequence_families.pt', weights_only=True, map_location='cpu')
    expected_family = torch.zeros(len(c['sequences']), dtype=torch.int32)
    expected_status = torch.zeros(len(c['sequences']), dtype=torch.int8)
    for seq, families in c['exact_families'].items():
        i = int(seq)
        if len(families) == 1:
            expected_family[i] = families[0]; expected_status[i] = 1
        else:
            expected_status[i] = 3
    best, winners = {}, {}
    hits = a.inputs / 'family_hits.tsv'
    if hits.exists():
        with hits.open() as f:
            for line in f:
                q, ref, ident, length, qlen, slen, ev, score = line.split()
                if float(ident) < 90 or 100*int(length)/int(qlen) < 80 or 100*int(length)/int(slen) < 80:
                    continue
                seq, family, score = int(q[1:]), int(ref[1:]), float(score)
                if score > best.get(seq, -float('inf')):
                    best[seq] = score; winners[seq] = {family}
                elif score == best[seq]:
                    winners[seq].add(family)
        for seq, fs in winners.items():
            if expected_status[seq] != 0:
                raise ValueError('BLAST output overlaps exact training sequence')
            if len(fs) == 1:
                expected_family[seq] = next(iter(fs)); expected_status[seq] = 2
            else:
                expected_status[seq] = 3
    if not (torch.equal(expected_family, sf['family']) and torch.equal(expected_status, sf['status'])):
        raise ValueError('family assignments do not match frozen exact-train and BLAST evidence')
    graphs = torch.load(a.inputs / 'protein_graphs.pt', weights_only=True, map_location='cpu')['graphs']
    emb = np.asarray(np.load(a.inputs / 'sequence_embeddings.npy', mmap_mode='r'), dtype=np.float32)
    weight = np.zeros(len(emb), dtype=np.float64)
    for sid, g in graphs.items():
        if g['split'] == 'train':
            weight += np.bincount(g['seq'].numpy(), minlength=len(emb))
        else:
            seq = g['seq'].long(); status = sf['status'][seq]
            if not (torch.equal(g['family'], sf['family'][seq]) and
                    torch.equal(g['quality'][:, 8].bool(), status.eq(3)) and
                    torch.equal(g['quality'][:, 9].bool(), status.eq(2))):
                raise ValueError('stored family assignments do not match validation graph: '+sid)
    mean = (emb*weight[:, None]).sum(0)/weight.sum()
    second = (emb*emb*weight[:, None]).sum(0)/weight.sum()
    std = np.sqrt(np.maximum(second-mean*mean, 0)).clip(.05)
    saved = json.loads((a.run/'sequence_scaler.json').read_text())
    np.testing.assert_array_equal(mean, np.asarray(saved['mean']))
    np.testing.assert_array_equal(std, np.asarray(saved['std']))
    return manifest, c, sf, graphs, mean, std


def collect(a):
    manifest, c, sf, graphs, mean, std = context(a)
    original = json.loads((a.inputs/'inventory_audit.json').read_text())['sources']
    split_hash = next(v for k, v in original.items() if k.endswith('/genome_splits.tsv'))
    calls_hash = next(v for k, v in original.items() if k.endswith('/amrfinder_exact_links.tsv'))
    if sha(a.splits) != split_hash or sha(a.inventory/'amrfinder_exact_links.tsv') != calls_hash:
        raise ValueError('test split or allele evidence differs from training preprocessing')
    protocol = {'experiments':['E1','E2','E3','E4'],'seeds':[42,43,44],'primary_metric':'mean_nll',
                'selection':'lowest mean test NLL only describes this exploratory test and consumes it for ranking',
                'secondary_metrics':['exact_mae_log2','exact_EA'], 'checkpoint_selection':'previously fixed by validation NLL',
                'test_fit':False,'evaluation_scope':'all eligible meropenem-labeled samples in exploratory test split'}
    protocol_path = a.output/'evaluation_protocol.json'
    if protocol_path.exists() and json.loads(protocol_path.read_text()) != protocol:
        raise ValueError('existing evaluation protocol differs')
    if not protocol_path.exists():
        save_json(protocol_path, protocol)
    splits = {r['sample_id']: r['split'] for r in rows(a.splits)}
    if {s:p for s,p in splits.items() if p in ('train','validation')} != c['splits']:
        raise ValueError('train/validation split differs from the frozen training corpus')
    test_ids = sorted(s for s, p in splits.items() if p == 'test')
    val_ids = sorted(s for s, p in splits.items() if p == 'validation')
    if not test_ids or not val_ids or set(test_ids) & set(c['splits']):
        raise ValueError('test split missing or overlaps training corpus')
    # Audit a deterministic spread of validation isolates, never use their labels to fit features.
    audit_ids = [val_ids[i] for i in sorted(set([0, len(val_ids)//3, 2*len(val_ids)//3, len(val_ids)-1]))]
    active = test_ids + audit_ids
    valid_sources = {r['sample_id']: r['sha256'] for r in json.loads((a.inputs/'inventory_audit.json').read_text())['samples']}
    gene_calls = collections.defaultdict(lambda: collections.defaultdict(set))
    for r in rows(a.inventory/'amrfinder_exact_links.tsv'):
        if r['sample_id'] in active and r['method'] == 'ALLELEX' and float(r['reference_coverage_pct']) == 100 and float(r['reference_identity_pct']) == 100:
            gene_calls[r['sample_id']][r['protein_id']].add(r['reference_accession']+':'+r['element_symbol'])
    allele_ids = {v: i for i, v in enumerate(c['allele_names'])}
    old_seq = {seq: i for i, seq in enumerate(c['sequences'])}
    seqs, seq_ids, old_ids, dna, dna_ids, dna_seq, valid = [], {}, [], [], {}, [], []
    inventory_manifest = {r['sample_id']: r for r in rows(a.inventory/'manifest.tsv')}
    graph_manifest = {r['sample_id']: r for r in rows(ROOT/'baselines/m6_composition_seed42_44/graph_provenance.tsv')}
    audit = []
    (a.output/'samples').mkdir(parents=True, exist_ok=True)
    for index, sid in enumerate(active):
        source = a.inventory/'samples'/(sid+'.tsv.gz')
        source_sha = sha(source)
        if sid in valid_sources and source_sha != valid_sources[sid]:
            raise ValueError('validation inventory was modified: '+sid)
        if sid not in inventory_manifest:
            raise ValueError('sample missing inventory manifest: '+sid)
        arrays = collections.defaultdict(list); pids = []; strings = []
        for r in rows(source):
            pid, aa, nt = r['protein_id'], r['aa_sequence'].upper().rstrip('*'), r['cds_sequence'].upper()
            if r['sample_id'] != sid or not aa:
                raise ValueError('invalid sample inventory')
            seqid = seq_ids.get(aa)
            if seqid is None:
                seqid = len(seqs); seqs.append(aa); seq_ids[aa] = seqid; old_ids.append(old_seq.get(aa, -1))
            key = (seqid, nt); cid = dna_ids.get(key)
            if cid is None:
                cid = len(dna); dna_ids[key] = cid; body = cds_body(nt, aa)
                dna.append(body); dna_seq.append(seqid); valid.append(bool(body))
            als = sorted(gene_calls[sid].get(pid, set()))
            aid = allele_ids.get(als[0], 0) if len(als) == 1 else 0
            status = {'mapped_existing': 0, 'selected_unmapped': 1, 'not_submitted_existing_selection': 2,
                      'selected_no_mapping_record': 3}[r['mapping_status']]
            string_ids = [s for s in r['string_ids'].split(';') if s and s not in ('NA', '-')]
            if bool(string_ids) != (status == 0):
                raise ValueError('invalid mapping status')
            masks = r['quality_mask'].split(';')
            arrays['seq'].append(seqid); arrays['cds'].append(cid); arrays['allele'].append(aid); arrays['mapping'].append(status)
            arrays['quality'].append([float(len(als) == 1), float(bool(als) and aid == 0), float(len(als) > 1),
                float('near_contig_edge_30bp' in masks), float(bool(r['assembly_review_flags'])),
                float('*' in aa), sum(x not in 'ACDEFGHIKLMNPQRSTVWY' for x in aa)/len(aa)])
            pids.append(pid); strings.append(string_ids)
        if len(set(pids)) != len(pids) or len(pids) != int(inventory_manifest[sid]['proteins']):
            raise ValueError('missing or duplicate physical protein')
        network = SOURCE/'all_networkstringproteinid_amr_virulence'/sid/(sid+'_network.tsv')
        network_sha = sha(network)
        if sid in graph_manifest and network_sha != graph_manifest[sid]['network_sha256']:
            raise ValueError('network differs from baseline provenance: '+sid)
        edge, scores = project_edges(strings, read(network))
        sample = {k: torch.tensor(v, dtype=torch.float32 if k == 'quality' else torch.int32) for k, v in arrays.items()}
        sample.update(protein_ids=pids, edge_index=edge, scores=scores, split=splits[sid])
        torch.save(sample, a.output/'samples'/(sid+'.pt'))
        audit.append({'sample_id': sid, 'split': splits[sid], 'proteins': len(pids), 'inventory_sha256': source_sha,
                      'network_sha256': network_sha, 'network_hash_in_baseline': sid in graph_manifest})
        if (index+1) % 50 == 0:
            print('collect', index+1, '/', len(active), 'unique sequences', len(seqs), flush=True)
    torch.save({'sequences': seqs, 'old_seq_ids': torch.tensor(old_ids, dtype=torch.int32), 'cds': dna,
                'cds_seq': torch.tensor(dna_seq, dtype=torch.int32), 'cds_valid': torch.tensor(valid),
                'test_ids': test_ids, 'audit_ids': audit_ids}, a.output/'collected.pt')
    save_json(a.output/'collection_audit.json', {'samples': audit, 'test_samples': len(test_ids),
              'validation_parity_samples': audit_ids, 'training_manifest_sha256': sha(a.run/'inputs_manifest.json'),
              'corpus_sha256': sha(a.inputs/'corpus.pt'), 'sequence_family_sha256': sha(a.inputs/'sequence_families.pt'),
              'sequence_scaler_sha256': sha(a.run/'sequence_scaler.json'), 'test_labels_read': False,
              'frozen_transform': 'no fit or update on test; all references and normalization from train'})
    print('collect complete', len(seqs), 'unique sequences', len(dna), 'unique CDS', flush=True)


def families(a):
    x = torch.load(a.output/'collected.pt', weights_only=True, map_location='cpu')
    sf = torch.load(a.inputs/'sequence_families.pt', weights_only=True, map_location='cpu')
    old = x['old_seq_ids'].long(); fam = torch.zeros(len(old), dtype=torch.int32); status = torch.zeros(len(old), dtype=torch.int8)
    known = old.ge(0)
    fam[known] = sf['family'][old[known]]; status[known] = sf['status'][old[known]]
    query = a.output/'queries.faa'
    with query.open('w') as f:
        for i in (~known).nonzero().flatten().tolist():
            f.write(f'>q{i}\n{x["sequences"][i]}\n')
    refs = a.output/'references.faa'
    refs.write_bytes((a.inputs/'family_references.faa').read_bytes())
    if query.stat().st_size:
        subprocess.run(['makeblastdb', '-in', str(refs), '-dbtype', 'prot'], check=True, stdout=subprocess.DEVNULL)
        refcount = sum(1 for line in refs.open() if line.startswith('>'))
        cmd = ['blastp', '-query', str(query), '-db', str(refs), '-out', str(a.output/'hits.tsv'),
               '-outfmt', '6 qseqid sseqid pident length qlen slen evalue bitscore', '-evalue', '1e-10',
               '-max_target_seqs', str(refcount), '-num_threads', str(a.threads)]
        print('BLAST novel sequences', int((~known).sum()), 'train-only references', refcount, flush=True)
        subprocess.run(cmd, check=True)
        best, winners = {}, {}
        with (a.output/'hits.tsv').open() as f:
            for line in f:
                q, ref, ident, length, qlen, slen, ev, score = line.split()
                if float(ident)<90 or 100*int(length)/int(qlen)<80 or 100*int(length)/int(slen)<80:
                    continue
                i, family, score = int(q[1:]), int(ref[1:]), float(score)
                if score > best.get(i, -float('inf')):
                    best[i] = score; winners[i] = {family}
                elif score == best[i]:
                    winners[i].add(family)
        for i, fs in winners.items():
            if len(fs) == 1:
                fam[i] = next(iter(fs)); status[i] = 2
            else:
                status[i] = 3
    torch.save({'family': fam, 'status': status}, a.output/'families.pt')
    save_json(a.output/'family_audit.json', {'reused_sequence_count': int(known.sum()), 'novel_sequence_count': int((~known).sum()),
        'counts_unique_sequences': {str(i): int(status.eq(i).sum()) for i in range(4)},
        'reference_sha256': sha(refs), 'blast_version': subprocess.check_output(['blastp','-version'], text=True).splitlines()[0],
        'policy': 'exact train match or frozen reference BLASTp >=90% identity, >=80% query/subject coverage; tied families ambiguous'})


def features(a):
    c = torch.load(a.inputs/'corpus.pt', weights_only=True, map_location='cpu')
    x = torch.load(a.output/'collected.pt', weights_only=True, map_location='cpu')
    sf = torch.load(a.output/'families.pt', weights_only=True, map_location='cpu')
    old_emb = np.load(a.inputs/'sequence_embeddings.npy', mmap_mode='r')
    old_ids = x['old_seq_ids'].numpy()
    emb = np.lib.format.open_memmap(a.output/'sequence_embeddings.npy', mode='w+', dtype=np.float16, shape=(len(old_ids), 128))
    already = np.nonzero(old_ids >= 0)[0]
    emb[already] = old_emb[old_ids[already]]
    cnn = SequenceCNN().to(a.device).eval()
    cnn.load_state_dict(torch.load(a.inputs/'sequence_cnn.pt', weights_only=True, map_location=a.device)['state_dict'])
    novel = sorted(np.nonzero(old_ids < 0)[0].tolist(), key=lambda i: len(x['sequences'][i]))
    with torch.no_grad():
        for start in range(0, len(novel), 128):
            ids = novel[start:start+128]
            short = [i for i in ids if len(x['sequences'][i]) <= 1024]
            long = [i for i in ids if len(x['sequences'][i]) > 1024]
            if short:
                tokens = pad([tokenize(x['sequences'][i]) for i in short], a.device)
                h = cnn.residues(tokens)
                lengths = torch.tensor([len(x['sequences'][i]) for i in short], device=a.device)
                mean = h.sum(2)/lengths[:, None]
                maximum = h.masked_fill(tokens.eq(0)[:, None, :], -torch.inf).amax(2)
                emb[short] = torch.cat((mean, maximum), 1).cpu().numpy().astype(np.float16)
            for i in long:
                emb[i] = encode_sequence(cnn, x['sequences'][i], a.device, 1024).numpy().astype(np.float16)
            if start % (128*100) == 0:
                print('encode novel sequences', start, '/', len(novel), flush=True)
    emb.flush()
    # Check that new sequences follow the same single-sequence CNN path as training,
    # including the longest sequence's chunk handling.
    probe = sorted({novel[i] for i in (0, len(novel)//4, len(novel)//2, 3*len(novel)//4, len(novel)-1)}) if novel else []
    for i in probe:
        expected = encode_sequence(cnn, x['sequences'][i], a.device, 1024).numpy()
        np.testing.assert_allclose(emb[i].astype(np.float32), expected, rtol=.002, atol=.002)
    pairs, lookup, graphs, coverage, parity_pairs = [], {}, {}, [], set()
    for sid in x['test_ids']+x['audit_ids']:
        sample = torch.load(a.output/'samples'/(sid+'.pt'), weights_only=True, map_location='cpu')
        family = sf['family'][sample['seq'].long()]
        status = sf['status'][sample['seq'].long()]
        vids = []
        for f, cid in zip(family.tolist(), sample['cds'].tolist()):
            key = f, cid; vid = lookup.get(key)
            if vid is None:
                vid = len(pairs); lookup[key] = vid; pairs.append(key)
            vids.append(vid)
            if sid in x['audit_ids']:
                parity_pairs.add(vid)
        q = torch.cat((sample['quality'], family.gt(0)[:, None].float(), status.eq(3)[:, None].float(),
                       status.eq(2)[:, None].float(), x['cds_valid'][sample['cds'].long()][:, None].float()), 1)
        graphs[sid] = {'family': family, 'allele': sample['allele'], 'seq': sample['seq'],
                       'variant': torch.tensor(vids, dtype=torch.int32), 'quality': q, 'mapping': sample['mapping'],
                       'edge_index': sample['edge_index'], 'scores': sample['scores'], 'split': sample['split']}
        coverage.append({'sample_id': sid, 'split': sample['split'], 'proteins': len(family),
                         'mapped': int(sample['mapping'].eq(0).sum()), 'family_known': int(family.gt(0).sum()),
                         'family_ambiguous': int(status.eq(3).sum()), 'verified_allele': int(q[:, 0].sum())})
    values = np.lib.format.open_memmap(a.output/'variant_features.npy', mode='w+', dtype=np.float32, shape=(len(pairs), 242))
    refs = {int(f): int(cid) for f, cid in c['references'].items()}
    old_bundle = torch.load(a.inputs/'protein_graphs.pt', weights_only=True, map_location='cpu')
    old_v = np.load(a.inputs/'variant_features.npy', mmap_mode='r')
    old_lookup = {}
    for i, (f, cid) in enumerate(old_bundle['pairs'].tolist()):
        key = (f, int(c['cds_seq'][cid]), c['cds'][cid])
        prev = old_lookup.get(key)
        if prev is not None and not np.array_equal(old_v[prev], old_v[i]):
            raise ValueError('same frozen family/sequence/CDS has inconsistent cached variants')
        old_lookup[key] = i
    reused = 0
    for i, (f, cid) in enumerate(pairs):
        seqid = int(x['cds_seq'][cid]); old_seqid = int(x['old_seq_ids'][seqid])
        old_vid = old_lookup.get((f, old_seqid, x['cds'][cid])) if old_seqid >= 0 else None
        if old_vid is not None and i not in parity_pairs:
            values[i] = old_v[old_vid]; reused += 1
        else:
            refid = refs.get(f); ref = c['sequences'][int(c['cds_seq'][refid])] if refid is not None else None
            refnt = c['cds'][refid] if refid is not None else ''
            values[i], _ = variant_features(f, x['sequences'][seqid], x['cds'][cid], ref, refnt)
        if i % 10000 == 0:
            print('test variants', i, '/', len(pairs), flush=True)
    values.flush()
    for g in graphs.values():
        unknown = torch.from_numpy(np.asarray(values[g['variant'].long().numpy(), 3]).copy()).eq(0)
        g['quality'] = torch.cat((g['quality'], unknown[:, None].float()), 1)
    torch.save({'pairs': torch.tensor(pairs, dtype=torch.int32)}, a.output/'variant_pairs.pt')
    # Compare physical records, features and graph against independently prepared validation data.
    old_g = old_bundle['graphs']
    for sid in x['audit_ids']:
        g, orig = graphs[sid], old_g[sid]
        source = torch.load(a.inputs/'samples'/(sid+'.pt'), weights_only=True, map_location='cpu')
        recreated = torch.load(a.output/'samples'/(sid+'.pt'), weights_only=True, map_location='cpu')
        assert source['protein_ids'] == recreated['protein_ids']
        for k in ('family', 'allele', 'quality', 'mapping', 'edge_index', 'scores'):
            torch.testing.assert_close(g[k], orig[k], msg=lambda msg: sid+' '+k+' '+msg)
        assert torch.equal(x['old_seq_ids'][g['seq'].long()], orig['seq'])
        np.testing.assert_array_equal(emb[g['seq'].numpy()], old_emb[orig['seq'].numpy()])
        np.testing.assert_allclose(values[g['variant'].numpy()], old_v[orig['variant'].numpy()], rtol=1e-6, atol=1e-6)
    torch.save({'graphs': graphs, 'test_ids': x['test_ids'], 'audit_ids': x['audit_ids']}, a.output/'graphs.pt')
    with (a.output/'coverage.tsv').open('w') as f:
        writer = csv.DictWriter(f, fieldnames=list(coverage[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader(); writer.writerows(coverage)
    save_json(a.output/'features_audit.json', {'physical_validation_records_match': True, 'families_quality_edges_match': True,
        'sequence_embeddings_exact_match': True, 'variant_features_match': True, 'audit_samples': x['audit_ids'],
        'preprocessing_script_sha256': sha(__file__),
        'novel_sequence_cnn_probe_count': len(probe),
        'test_sequences': len(x['sequences']), 'novel_sequences': len(novel), 'family_cds_pairs': len(pairs),
        'variant_pairs_reused_from_frozen_cache': reused, 'validation_pairs_recomputed': len(parity_pairs),
        'variant_pairs_with_known_alignment': int(np.count_nonzero(values[:, 3])),
        'train_scalers_refit': False, 'test_labels_read': False})
    print('feature parity passed', flush=True)


def evaluate(a):
    manifest, c, sf, orig_graphs, mean, std = context(a)
    protocol = json.loads((a.output/'evaluation_protocol.json').read_text())
    if (protocol['primary_metric'] != 'mean_nll' or protocol['experiments'] != ['E1','E2','E3','E4']
        or protocol['seeds'] != manifest['training']['seeds']):
        raise ValueError('evaluation protocol mismatch')
    collection = json.loads((a.output/'collection_audit.json').read_text())
    if (collection['training_manifest_sha256'] != sha(a.run/'inputs_manifest.json') or
        collection['corpus_sha256'] != sha(a.inputs/'corpus.pt') or
        collection['sequence_family_sha256'] != sha(a.inputs/'sequence_families.pt') or
        collection['sequence_scaler_sha256'] != sha(a.run/'sequence_scaler.json')):
        raise ValueError('frozen preprocessing sources changed after collection')
    if json.loads((a.output/'family_audit.json').read_text())['reference_sha256'] != sha(a.inputs/'family_references.faa'):
        raise ValueError('test family references differ from training')
    x = torch.load(a.output/'graphs.pt', weights_only=True, map_location='cpu')
    audit = json.loads((a.output/'features_audit.json').read_text())
    if not all(audit[k] for k in ('physical_validation_records_match', 'families_quality_edges_match',
                                   'sequence_embeddings_exact_match', 'variant_features_match')):
        raise ValueError('feature parity failed')
    if audit['preprocessing_script_sha256'] != sha(__file__):
        raise ValueError('preprocessing implementation changed after feature preparation')
    sc = np.load(a.inputs/'variant_scaler.npz')
    v = np.load(a.output/'variant_features.npy', mmap_mode='r')
    variants = torch.from_numpy((np.asarray(v)-sc['mean'])/sc['std']).to(a.device)
    em = np.asarray(np.load(a.output/'sequence_embeddings.npy', mmap_mode='r'), dtype=np.float32)
    embeddings = torch.from_numpy(((em-mean)/std).astype(np.float32)).to(a.device)
    ids = x['test_ids']; val_ids = x['audit_ids']; raw, checks, hashes = {}, [], {}
    checkpoint_manifest_sha = sha(a.run/'inputs_manifest.json')
    # Generate predictions first. Labels are not read until all models pass validation parity.
    for exp in ('E1', 'E2', 'E3', 'E4'):
        spec = EXPERIMENTS[exp]
        graphs = {s: select_graph(g, spec['all_proteins']) for s, g in x['graphs'].items()}
        for seed in manifest['training']['seeds']:
            path = a.run/exp/f'seed{seed}'/'best.pt'
            hashes[f'{exp}:{seed}'] = sha(path)
            ck = torch.load(path, weights_only=True, map_location=a.device)
            if ck['input_manifest_sha256'] != checkpoint_manifest_sha or ck['experiment'] != exp or ck['spec'] != spec:
                raise ValueError('checkpoint and experiment manifest mismatch')
            model = ProteinModel(**ck['model_args']).to(a.device)
            model.load_state_dict(ck['state_dict']); model.eval()
            def predict(samples):
                output = []
                with torch.no_grad():
                    for i in range(0, len(samples), 2):
                        output.append(tuple(v.cpu() for v in model(make_batch(samples[i:i+2], graphs, variants, embeddings, a.device))))
                return tuple(torch.cat([p[j] for p in output]) for j in range(2))
            val_mu, val_sigma = predict(val_ids)
            saved = {r['sample_id']: r for r in read(a.run/exp/f'seed{seed}'/'predictions.tsv') if r['split'] == 'validation'}
            for sid, mu, sigma in zip(val_ids, val_mu.tolist(), val_sigma.tolist()):
                diff = max(abs(mu-float(saved[sid]['mu'])), abs(sigma-float(saved[sid]['sigma'])))
                if diff > 1e-4:
                    raise ValueError(f'validation checkpoint prediction mismatch: {exp} {seed} {sid} {diff}')
                checks.append({'experiment': exp, 'seed': seed, 'sample_id': sid, 'max_abs_difference': diff})
            mu, sigma = predict(ids)
            if not torch.isfinite(mu).all() or not torch.isfinite(sigma).all() or not bool((sigma>0).all()):
                raise ValueError('nonfinite test prediction')
            raw[f'{exp}:{seed}'] = {'mu': mu.tolist(), 'sigma': sigma.tolist()}
            print('predicted', exp, seed, len(ids), 'test genomes; validation parity passed', flush=True)
    save_json(a.output/'raw_predictions.json', {'test_ids': ids, 'predictions': raw, 'validation_parity': checks})
    target_path = ROOT/'mic_gnn/data/targets/mic_targets.tsv'
    if sha(target_path) != manifest['files'].get(str(target_path)):
        raise ValueError('target file changed after training; refusing to score test')
    save_json(a.output/'frozen_evaluation_manifest.json', {'inputs_sha256': checkpoint_manifest_sha,
        'protocol_sha256': sha(a.output/'evaluation_protocol.json'),
        'target_source_sha256': sha(target_path),
        'checkpoint_sha256': hashes, 'test_features_sha256': {n: sha(a.output/n) for n in ('graphs.pt','variant_pairs.pt','variant_features.npy','sequence_embeddings.npy','families.pt')},
        'validation_prediction_max_abs_difference': max(r['max_abs_difference'] for r in checks),
        'test_model_selection': 'all 12 checkpoints fixed by validation NLL before test predictions',
        'scope': 'exploratory holdout, NOT lineage held out; labels read only after predictions fixed'})
    # Read labels once, after input and checkpoint inference audit has passed.
    test_set = set(ids)
    target_rows = [r for r in rows(target_path) if r['sample_id'] in test_set and r['antibiotic_id'] == 'meropenem'
                   and r['eligible_mic'] == 'true' and r['pre_qc_target_eligible'] == 'true']
    targets = {r['sample_id']: r for r in target_rows}
    if len(targets) != len(target_rows):
        raise ValueError('duplicate test MIC target')
    labeled = [s for s in ids if s in targets]
    if not labeled:
        raise ValueError('no test MIC targets')
    indices = [ids.index(s) for s in labeled]
    results = {}; table = []; per_sample_nll = {}
    with (a.output/'predictions.tsv').open('w') as f:
        writer = csv.writer(f, delimiter='\t', lineterminator='\n')
        writer.writerow(['experiment','seed','sample_id','observation_type','log2_lower','log2_upper','mu','sigma','nll'])
        for exp in ('E1','E2','E3','E4'):
            results[exp] = {}
            for seed in manifest['training']['seeds']:
                pred = raw[f'{exp}:{seed}']; mu = torch.tensor([pred['mu'][i] for i in indices]); sigma = torch.tensor([pred['sigma'][i] for i in indices])
                kind, lower, upper = targets_for(labeled, targets, 'cpu')
                nll = normal_mic_nll(mu, sigma, kind, lower, upper)
                if not torch.isfinite(nll).all():
                    raise ValueError('nonfinite test likelihood')
                per_sample_nll[exp, seed] = nll.numpy().astype(np.float64)
                m = metrics(list(zip(kind.tolist(), lower.tolist(), upper.tolist())), mu, sigma, nll)
                results[exp][str(seed)] = m
                table.append({'experiment': exp, 'seed': seed, **{k:m[k] for k in ('samples','exact_samples','nll','exact_mae_log2','exact_EA')}})
                for sid, mval, scale, loss in zip(labeled, mu.tolist(), sigma.tolist(), nll.tolist()):
                    r = targets[sid]
                    writer.writerow([exp, seed, sid, r['observation_type'], r['log2_lower'], r['log2_upper'], mval, scale, loss])
    with (a.output/'results.tsv').open('w') as f:
        w = csv.DictWriter(f, fieldnames=list(table[0]), delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(table)
    summary = {}
    for exp, models in results.items():
        summary[exp] = {}
        for k in ('nll','exact_mae_log2','exact_EA'):
            vals = [m[k] for m in models.values() if m[k] is not None]
            summary[exp][k] = {'mean': sum(vals)/len(vals) if vals else None,
                               'sd': float(np.std(vals, ddof=1)) if len(vals)>1 else None}
    lineage = {r['sample_id']: r['lineage_group_id'] for r in rows(ROOT/'mic_gnn/genome_processing/lineage_mlst/lineage_grouping_policy.tsv')}
    prior_ids = set(c['splits'])
    prior_lineages = {lineage[s] for s in prior_ids if lineage.get(s)}
    seen = sum(bool(lineage.get(s)) and lineage[s] in prior_lineages for s in labeled)
    unseen = sum(bool(lineage.get(s)) and lineage[s] not in prior_lineages for s in labeled)
    observations = dict(collections.Counter(targets[s]['observation_type'] for s in labeled))
    clusters = collections.defaultdict(list)
    for i, sid in enumerate(labeled):
        clusters[lineage.get(sid) or 'UNRESOLVED'].append(i)
    cluster_indices = list(clusters.values()); rng = np.random.default_rng(42)
    comparisons = []
    for first, second in [('E1','E2'), ('E2','E3'), ('E3','E4')]:
        diffs = np.mean([per_sample_nll[second, seed]-per_sample_nll[first, seed]
                         for seed in manifest['training']['seeds']], axis=0)
        boot = []
        for _ in range(3000):
            chosen = rng.integers(0, len(cluster_indices), len(cluster_indices))
            idx = [i for cluster in chosen for i in cluster_indices[cluster]]
            boot.append(float(diffs[idx].mean()))
        lo, hi = np.quantile(boot, [.025, .975])
        comparisons.append({'before': first, 'after': second, 'mean_delta_nll': float(diffs.mean()),
                            'cluster_bootstrap_95_low': float(lo), 'cluster_bootstrap_95_high': float(hi),
                            'lineage_clusters': len(cluster_indices), 'repetitions': 3000})
    collection = json.loads((a.output/'collection_audit.json').read_text())
    provenance_missing = [r['sample_id'] for r in collection['samples']
                          if r['sample_id'] in targets and not r['network_hash_in_baseline']]
    output = {'cohort': {'test_genomes': len(ids), 'eligible_labeled': len(labeled),
                          'missing_eligible_target': sorted(set(ids)-set(labeled)), 'observation_counts': observations,
                          'lineage_overlaps_train_or_validation': seen, 'lineage_not_seen_train_or_validation': unseen,
                          'labeled_network_hash_not_in_older_baseline': provenance_missing},
              'metric_definition': 'NLL mean across all exact/censored labels; MAE and essential agreement exact labels only',
              'primary_best': min(summary, key=lambda e: summary[e]['nll']['mean']),
              'summary': summary, 'seeds': results, 'paired_contrasts': comparisons,
              'limitations': ['exploratory split; lineage may overlap train/validation',
                  'ranking four models on test consumes this holdout for selection; further independent evaluation is needed',
                  'bootstrap intervals are descriptive, not corrected for model selection or multiple comparisons',
                  'test was not used to fit preprocessing or choose checkpoints']}
    save_json(a.output/'results.json', output)
    print(json.dumps(output, indent=2), flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--stage', choices=['collect','families','features','evaluate'], required=True)
    p.add_argument('--inputs', type=Path, default=ROOT/'mic_gnn/shared_encoder/exploratory_seed42')
    p.add_argument('--run', type=Path, default=ROOT/'mic_gnn/shared_encoder/runs/exploratory_seed42')
    p.add_argument('--inventory', type=Path, default=ROOT/'mic_gnn/protein_inventory/inventory_v1')
    p.add_argument('--splits', type=Path, default=ROOT/'mic_gnn/data/splits/exploratory_locked_cohort_seed42/genome_splits.tsv')
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--device', default='cuda:0')
    p.add_argument('--threads', type=int, default=4)
    a = p.parse_args(); torch.set_num_threads(2)
    a.output.mkdir(parents=True, exist_ok=True)
    if a.stage == 'collect': collect(a)
    elif a.stage == 'families': families(a)
    elif a.stage == 'features': features(a)
    else: evaluate(a)
