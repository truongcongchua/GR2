"""Family-relative AA/CDS variants, train-only scalers and protein-level STRING edges."""
import argparse
import collections
import csv
import gzip
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'baselines'))
from build_variant_inputs import compare, descriptor, SCALARS, TYPES
from run_m6 import CHANNELS, SOURCE, read

HASH_DIM = 128
POSITION_BINS = 8
VARIANT_DIM = len(SCALARS) + HASH_DIM + len(TYPES)*POSITION_BINS + 48
QUALITY_NAMES = ['allele_verified', 'allele_id_unknown_with_call', 'allele_ambiguous', 'near_contig_edge_30bp',
                 'assembly_flagged', 'internal_stop', 'unknown_aa_fraction', 'family_known',
                 'family_ambiguous', 'family_sequence_match', 'cds_translation_verified', 'variant_alignment_unknown']


def event_features(family, events, reflen):
    """Exact event positions retained in stable signed hash; side features reduce collisions."""
    vec = np.zeros(VARIANT_DIM-len(SCALARS), dtype=np.float32)
    for event in events:
        kind, pos, offset, ref, alt = event
        digest = hashlib.blake2b((str(family)+'|'+'|'.join(map(str, event))).encode(), digest_size=8).digest()
        h = int.from_bytes(digest, 'little')
        vec[h % HASH_DIM] += 1 if (h >> 32) & 1 else -1
        length = reflen*(3 if kind.startswith('NT_') else 1)
        b = min(POSITION_BINS-1, int(pos/max(1, length)*POSITION_BINS))
        vec[HASH_DIM + TYPES.index(kind)*POSITION_BINS+b] += 1
        d = descriptor(event, length)
        # Ref/alt amino acid and nucleotide one-hots, pooled separately.
        vec[HASH_DIM+len(TYPES)*POSITION_BINS:] += np.asarray(d[9:], dtype=np.float32)
    return vec / math.sqrt(max(1, len(events)))


def variant_features(family, query, nt, reference=None, reference_nt='', max_length=4000):
    if reference and max(len(query), len(reference)) <= max_length:
        values, events = compare(reference, query, reference_nt, nt)
        values = list(values)
        # Do not emit precise events for weak/full-length-incompatible alignments.
        confident = bool(values[3] and values[6] >= .8 and values[5] >= .8 and values[5]*len(reference)/len(query) >= .8)
        if not confident:
            values[3] = 0.; values[-2:] = [0., 0.]; events = ()
    else:
        values = [0.]*len(SCALARS)
        values[0] = 1.; values[1] = float(bool(reference))
        values[2] = float(bool(nt and reference_nt))
        values[12] = sum(c not in 'ACDEFGHIKLMNPQRSTVWY' for c in query)/len(query)
        values[13] = math.log1p(len(query)); values[15] = float('*' in query)
        events = ()
    values[14] = math.log(2)  # One physical annotation record, never aggregate copies.
    return np.concatenate((np.asarray(values, dtype=np.float32), event_features(family, events, len(reference or query)))), events


def project_edges(strings, network):
    by_string = collections.defaultdict(set)
    for i, ids in enumerate(strings):
        for s in ids:
            by_string[s].add(i)
    pairs = {}
    for r in network:
        if r['protein1'] not in by_string or r['protein2'] not in by_string:
            raise ValueError('STRING edge endpoint missing from physical inventory mapping')
        scores = np.array([float(r[k])/1000 for k in CHANNELS], dtype=np.float32)
        if not np.isfinite(scores).all() or (scores < 0).any() or (scores > 1).any():
            raise ValueError('invalid STRING score')
        for i in by_string.get(r['protein1'], ()):
            for j in by_string.get(r['protein2'], ()):
                if i == j:
                    continue
                key = tuple(sorted((i, j)))
                pairs[key] = np.maximum(pairs.get(key, np.zeros(8)), scores)
    edge, score = [], []
    for (i, j), s in sorted(pairs.items()):
        edge.extend(((i, j), (j, i))); score.extend((s, s))
    return torch.tensor(edge, dtype=torch.int32).reshape(-1, 2).T.contiguous(), torch.tensor(np.asarray(score), dtype=torch.float32).reshape(-1, 8)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args(); out = a.output
    torch.set_num_threads(2)
    c = torch.load(out / 'corpus.pt', weights_only=True, map_location='cpu')
    sf = torch.load(out / 'sequence_families.pt', weights_only=True, map_location='cpu')
    pairs, lookup, graphs, counts, coverage = [], {}, {}, collections.Counter(), []
    train_weights = collections.Counter()
    for sid, split in c['splits'].items():
        g = torch.load(out / 'samples' / (sid+'.pt'), weights_only=True, map_location='cpu')
        family = g['family'].clone()
        unresolved = family.eq(0)
        family[unresolved] = sf['family'][g['seq'][unresolved].long()]
        status = torch.ones(len(family), dtype=torch.int8)
        status[unresolved] = sf['status'][g['seq'][unresolved].long()]
        vids = []
        for f, cid in zip(family.tolist(), g['cds'].tolist()):
            key = f, cid
            v = lookup.get(key)
            if v is None:
                v = len(pairs); lookup[key] = v; pairs.append(key)
            vids.append(v)
        if split == 'train':
            train_weights.update(vids)
        network_path = SOURCE / 'all_networkstringproteinid_amr_virulence' / sid / (sid+'_network.tsv')
        edge, scores = project_edges(g['string_ids'], read(network_path))
        # No outside edges are synthesized for proteins without an accepted existing mapping.
        mapped = g['mapping'].eq(0)
        if edge.numel() and not bool(mapped[edge.long()].all()):
            raise ValueError('edge attached to unmapped protein')
        q = torch.cat((g['quality'], family.gt(0)[:, None].float(), status.eq(3)[:, None].float(),
                       status.eq(2)[:, None].float(), c['cds_valid'][g['cds'].long()][:, None].float()), 1)
        graphs[sid] = {'family': family, 'allele': g['allele'], 'seq': g['seq'],
                       'variant': torch.tensor(vids, dtype=torch.int32), 'quality': q,
                       'mapping': g['mapping'], 'edge_index': edge, 'scores': scores, 'split': split}
        counts[split] += len(family)
        coverage.append({'sample_id': sid, 'split': split, 'proteins': len(family), 'mapped': int(mapped.sum()),
                         'selected_unmapped': int(g['mapping'].eq(1).sum()), 'not_submitted': int(g['mapping'].eq(2).sum()),
                         'family_known': int(family.gt(0).sum()), 'family_ambiguous': int(status.eq(3).sum()),
                         'verified_allele': int(q[:, 0].sum()), 'directed_edges': edge.shape[1]})
    torch.save({'pairs': torch.tensor(pairs, dtype=torch.int32), 'graphs': graphs}, out / 'protein_graphs.pt')
    dest = out / 'variant_features.npy'
    values = np.lib.format.open_memmap(dest, mode='w+', dtype=np.float32, shape=(len(pairs), VARIANT_DIM))
    references = {int(f): int(cid) for f, cid in c['references'].items()}
    event_counts, states = collections.Counter(), collections.Counter()
    with gzip.open(out / 'family_variant_events.tsv.gz', 'wt', newline='') as fh:
        writer = csv.writer(fh, delimiter='\t', lineterminator='\n')
        writer.writerow(['variant_id', 'family_id', 'event_type', 'ref_position_1based', 'insertion_offset', 'ref', 'alt'])
        for i, (f, cid) in enumerate(pairs):
            seqid = int(c['cds_seq'][cid]); refcid = references.get(f)
            reference = c['sequences'][int(c['cds_seq'][refcid])] if refcid is not None else None
            refnt = c['cds'][refcid] if refcid is not None else ''
            v, events = variant_features(f, c['sequences'][seqid], c['cds'][cid], reference, refnt)
            values[i] = v
            states['reference_available'] += int(v[1] > 0)
            states['alignment_known'] += int(v[3] > 0)
            for event in events:
                writer.writerow([i, f, *event]); event_counts[event[0]] += 1
            if i % 10000 == 0:
                print('family variants', i, '/', len(pairs), 'events', sum(event_counts.values()), flush=True)
                values.flush()
    values.flush()
    # Counts weight every physical train protein; no held-out observations fit scalers.
    weights = np.zeros(len(pairs), dtype=np.float64)
    for v, w in train_weights.items():
        weights[v] = w
    mean = np.zeros(VARIANT_DIM, dtype=np.float64); second = mean.copy()
    for i in range(0, len(pairs), 10000):
        x = np.asarray(values[i:i+10000], dtype=np.float64); w = weights[i:i+10000, None]
        mean += (x*w).sum(0); second += (x*x*w).sum(0)
    mean /= weights.sum(); second /= weights.sum()
    std = np.sqrt(np.maximum(second-mean*mean, 0)).clip(.05)
    for j in (0, 1, 2, 3, 15, 16, 17):
        mean[j] = 0; std[j] = 1
    for g in graphs.values():
        align_unknown = torch.from_numpy(np.asarray(values[g['variant'].long().numpy(), 3]).copy()).eq(0)
        g['quality'] = torch.cat((g['quality'], align_unknown[:, None].float()), 1)
    torch.save({'pairs': torch.tensor(pairs, dtype=torch.int32), 'graphs': graphs}, out / 'protein_graphs.pt')
    np.savez(out / 'variant_scaler.npz', mean=mean.astype(np.float32), std=std.astype(np.float32))
    with (out / 'coverage.tsv').open('w') as f:
        writer = csv.DictWriter(f, fieldnames=list(coverage[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader(); writer.writerows(coverage)
    meta = {'variant_dim': VARIANT_DIM, 'quality_names': QUALITY_NAMES, 'scalar_names': SCALARS,
            'event_hash_bins': HASH_DIM, 'event_hash': 'signed BLAKE2b(family,type,exact_position,offset,ref,alt); collisions possible',
            'position_summary': '6 event types x 8 relative-position bins; ref/alt AA/NT summaries; sqrt event-count normalization',
            'reference_alignment_call_policy': 'unique global optimum, identity >=80%, reference and query coverage >=80%; length <=4000 AA; otherwise events unknown',
            'counts': dict(counts), 'unique_family_cds_pairs': len(pairs), 'event_counts': dict(event_counts), 'states': dict(states),
            'scaler': 'fit all physical train protein observations only',
            'edge_policy': 'existing STRING edge projected to Cartesian product of physical endpoint copies; self loops omitted; duplicate pair channels combined by maximum',
            'limits': ['train Panaroo families are similarity groups, not universally validated orthology',
                       'AA/CDS events relative to modal train family reference, not biological wild type',
                       'codon indels only; no frameshift or regulatory events inferred',
                       'not-submitted proteins are not claimed to have failed STRING mapping',
                       'frozen CNN quality is an experimental choice; no guarantee of MIC sensitivity']}
    (out / 'features_complete.json').write_text(json.dumps(meta, indent=2)+'\n')
    print('Family feature preparation complete', json.dumps(meta), flush=True)


if __name__ == '__main__':
    main()
