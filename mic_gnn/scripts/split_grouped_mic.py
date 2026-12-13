#!/usr/bin/env python3
"""Search reproducible grouped genome/MIC splits without using model performance."""
import argparse
import collections
import csv
import hashlib
import json
import math
import platform
from pathlib import Path
import sys

import torch

ROOT = Path(__file__).resolve().parents[1]
SPLITS = ('train', 'validation', 'test')


def read_tsv(path, required):
    with path.open(newline='', encoding='utf-8') as f:
        reader = csv.DictReader(f, delimiter='\t')
        missing = set(required) - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f'{path}: missing columns {sorted(missing)}')
        return list(reader)


def unique(rows, key, name):
    result = {}
    for row in rows:
        value = row[key].strip()
        if not value or value in result:
            raise ValueError(f'{name}: empty or duplicate {key}: {value!r}')
        result[value] = row
    return result


def hash_file(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def write_tsv(path, fields, rows):
    with path.open('x', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--manifest', type=Path, default=ROOT/'data/manifests/sample_manifest.tsv')
    p.add_argument('--targets', type=Path, default=ROOT/'data/targets/mic_targets.tsv')
    p.add_argument('--groups', type=Path, default=ROOT/'genome_processing/mash_provisional_groups.tsv')
    p.add_argument('--pilot', type=Path, default=ROOT/'genome_processing/pilot_selection.tsv')
    p.add_argument('--output', type=Path, required=True, help='New output directory; never overwrites')
    p.add_argument('--candidates', type=int, default=100000)
    p.add_argument('--batch-size', type=int, default=2048)
    p.add_argument('--seed', type=int, default=42)
    p.add_argument('--device', default='cpu', help='cpu, cuda or cuda:N')
    p.add_argument('--exploratory', action='store_true', help='Allow pending QC and provisional groups; results are NOT final')
    p.add_argument('--groups-finalized', action='store_true', help='Confirm group definition and file were reviewed and finalized')
    return p.parse_args()


def main():
    args = parse_args()
    if args.candidates < 1 or args.batch_size < 1:
        raise ValueError('candidates and batch-size must be positive')
    if args.output.exists():
        raise ValueError(f'Output already exists: {args.output}')
    if not args.exploratory and not args.groups_finalized:
        raise ValueError('Final split requires --groups-finalized after group review; use --exploratory only for a draft')
    device = torch.device(args.device)
    if device.type not in ('cpu', 'cuda'):
        raise ValueError('device must be cpu, cuda or cuda:N')
    if device.type == 'cuda' and not torch.cuda.is_available():
        raise ValueError('CUDA is unavailable in this Python environment')
    if device.type == 'cpu':
        torch.set_num_threads(min(torch.get_num_threads(), 4))

    manifest = unique(read_tsv(args.manifest, ['sample_id', 'genome_eligible', 'pre_qc_genome_match']), 'sample_id', 'manifest')
    groups = unique(read_tsv(args.groups, ['sample_id', 'group_id']), 'sample_id', 'groups')
    pilots = unique(read_tsv(args.pilot, ['sample_id']), 'sample_id', 'pilot')
    if set(groups) != set(manifest):
        raise ValueError(f'Group IDs must match manifest: missing={len(set(manifest)-set(groups))}, extra={len(set(groups)-set(manifest))}')
    if set(pilots) - set(manifest):
        raise ValueError('Pilot contains IDs absent from manifest')
    if not pilots or any(not r['group_id'].strip() for r in groups.values()):
        raise ValueError('Pilot list and all group IDs must be nonempty')
    pilot_groups = {groups[s]['group_id'] for s in pilots}
    valid_states = {'true', 'false', 'pending'}
    genome_ids = set()
    for sid, row in manifest.items():
        status = row['genome_eligible'].strip().lower()
        if status not in valid_states:
            raise ValueError(f'Invalid genome_eligible for {sid}: {status!r}')
        if status == 'pending' and not args.exploratory:
            raise ValueError(f'Genome eligibility is pending ({sid}); finish QC first')
        if status == 'true' or (status == 'pending' and args.exploratory and row['pre_qc_genome_match'].lower() == 'true'):
            genome_ids.add(sid)

    targets = read_tsv(args.targets, ['sample_id', 'antibiotic_id', 'eligible_mic', 'pre_qc_target_eligible', 'observation_type'])
    pairs, seen = [], set()
    for row in targets:
        sid, drug = row['sample_id'].strip(), row['antibiotic_id'].strip()
        if not sid or not drug or sid not in manifest or (sid, drug) in seen:
            raise ValueError(f'Invalid, unknown, or duplicate MIC key: {(sid, drug)}')
        seen.add((sid, drug))
        status = row['eligible_mic'].strip().lower()
        if status not in valid_states:
            raise ValueError(f'Invalid eligible_mic for {(sid, drug)}: {status!r}')
        if sid not in genome_ids:
            continue
        if status == 'pending' and not args.exploratory:
            raise ValueError(f'MIC eligibility is pending ({sid}/{drug}); finish QC first')
        if status == 'true' or (status == 'pending' and args.exploratory and row['pre_qc_target_eligible'].lower() == 'true'):
            pairs.append(row)
    pair_counts = collections.Counter(row['sample_id'] for row in pairs)
    no_pairs = sorted(genome_ids - set(pair_counts))
    sample_ids = sorted(set(pair_counts))
    if not sample_ids:
        raise ValueError('No eligible genome–drug pairs')
    group_members = collections.defaultdict(list)
    for sid in sample_ids:
        group_members[groups[sid]['group_id']].append(sid)
    group_ids = sorted(group_members)
    if len(group_ids) < 3:
        raise ValueError('At least three nonempty groups are needed')
    sizes = [[len(group_members[g]), sum(pair_counts[s] for s in group_members[g])] for g in group_ids]
    weights = torch.tensor(sizes, dtype=torch.float64, device=device)
    totals = weights.sum(dim=0)
    target = torch.tensor([.7, .1, .2], dtype=torch.float64, device=device)
    pinned = torch.tensor([g in pilot_groups for g in group_ids], dtype=torch.bool, device=device)
    # Compensate for pilot groups that cannot enter test. Use genome counts only
    # to construct sampling probabilities; the final score still weights both totals.
    pinned_genomes = float(weights[pinned, 0].sum().item())
    free_genomes = float(totals[0].item()) - pinned_genomes
    if free_genomes <= 0:
        raise ValueError('All eligible genomes belong to pilot groups; test cannot be formed')
    expected_pilot = [0.875 * pinned_genomes, 0.125 * pinned_genomes, 0.0]
    desired_free = [max(0.0, float(target[i].item() * totals[0].item()) - expected_pilot[i]) for i in range(3)]
    # A small floor preserves a chance to search all valid group assignments.
    free_prob = [max(0.02, x / free_genomes) for x in desired_free]
    free_prob = [x / sum(free_prob) for x in free_prob]
    generator = torch.Generator(device=device).manual_seed(args.seed)
    best_score, best_assign, best_index, valid_count = math.inf, None, None, 0
    searched = 0
    while searched < args.candidates:
        count = min(args.batch_size, args.candidates-searched)
        u = torch.rand((count, len(group_ids)), generator=generator, device=device)
        # Adapt free-group probabilities to compensate for pilot-group constraints.
        assign = torch.where(u < free_prob[0], 0, torch.where(u < free_prob[0] + free_prob[1], 1, 2))
        assign[:, pinned] = torch.where(u[:, pinned] < .875, 0, 1)
        counts = torch.stack([(assign == i).to(torch.float64) @ weights for i in range(3)], dim=1)
        # Equal weight for genome and MIC-pair fractions; labels and model outputs never enter.
        score = ((counts / totals - target[None, :, None]) ** 2).sum(dim=(1, 2))
        valid = (counts[:, :, 0] > 0).all(dim=1)
        valid_count += int(valid.sum().item())
        score = score.masked_fill(~valid, float('inf'))
        value, index = torch.min(score, dim=0)
        value, index = value.item(), index.item()
        if value < best_score:
            best_score, best_assign, best_index = value, assign[index].cpu().tolist(), searched + index
        searched += count
    if best_assign is None:
        raise ValueError('No candidate has nonempty train, validation and test; check groups/pilot constraints')
    group_split = dict(zip(group_ids, (SPLITS[x] for x in best_assign)))
    sample_split = {sid: group_split[groups[sid]['group_id']] for sid in sample_ids}
    assert not any(group_split[g] == 'test' for g in group_ids if g in pilot_groups)
    counts = collections.Counter(sample_split.values())
    drug_counts = collections.Counter((r['antibiotic_id'], sample_split[r['sample_id']]) for r in pairs)
    obs_counts = collections.Counter((r['observation_type'], sample_split[r['sample_id']]) for r in pairs)
    pair_by_split = collections.Counter(sample_split[r['sample_id']] for r in pairs)
    drugs = sorted({r['antibiotic_id'] for r in pairs})
    summary = []
    for split in SPLITS:
        n, p = counts[split], pair_by_split[split]
        summary.append({'split':split, 'genomes':n, 'genome_fraction':n/len(sample_ids),
                        'pairs':p, 'pair_fraction':p/len(pairs),
                        'groups':sum(group_split[g] == split for g in group_ids),
                        'drugs_with_pairs':sum(drug_counts[(d, split)] > 0 for d in drugs)})
    metadata = {'status':'exploratory_not_final' if args.exploratory else 'final_candidate',
                'groups_finalized_asserted':args.groups_finalized, 'seed':args.seed, 'device':str(device),
                'torch_version':torch.__version__, 'python_version':platform.python_version(),
                'candidates':args.candidates, 'batch_size':args.batch_size, 'valid_candidates':valid_count,
                'selected_candidate_index_zero_based':best_index, 'score':best_score,
                'score_definition':'sum over splits of ((genome fraction - target)^2 + (pair fraction - target)^2); lower is better',
                'sampling':{'free_group_probabilities':dict(zip(SPLITS, free_prob)), 'pilot_group_probabilities':{'train':0.875,'validation':0.125,'test':0.0}, 'basis':'genome counts, adjusted for pilot groups; each probability has a floor before normalization'},
                'ratios':dict(zip(SPLITS, [.7,.1,.2])), 'pilot_groups_included':sum(g in pilot_groups for g in group_ids),
                'genomes_without_eligible_pairs':no_pairs, 'input_sha256':{str(p.resolve()):hash_file(p) for p in [args.manifest,args.targets,args.groups,args.pilot]},
                'notes':['A random search is not guaranteed globally optimal.', 'Group quality and QC depend on supplied inputs.', 'Fractions use genomes with at least one eligible pair.', 'No MIC values or model results are used for candidate selection.', 'CPU and GPU or different batch sizes may produce different random candidates.']}
    args.output.mkdir(parents=True, exist_ok=False)
    write_tsv(args.output/'genome_splits.tsv', ['sample_id','group_id','split'],
              ({'sample_id':s,'group_id':groups[s]['group_id'],'split':sample_split[s]} for s in sample_ids))
    write_tsv(args.output/'group_splits.tsv', ['group_id','split','genomes','pairs','contains_pilot_group'],
              ({'group_id':g,'split':group_split[g],'genomes':sizes[i][0],'pairs':sizes[i][1], 'contains_pilot_group':str(g in pilot_groups).lower()} for i,g in enumerate(group_ids)))
    write_tsv(args.output/'mic_splits.tsv', ['sample_id','antibiotic_id','split'],
              ({'sample_id':r['sample_id'],'antibiotic_id':r['antibiotic_id'],'split':sample_split[r['sample_id']]} for r in pairs))
    write_tsv(args.output/'split_summary.tsv', ['split','genomes','genome_fraction','pairs','pair_fraction','groups','drugs_with_pairs'], summary)
    write_tsv(args.output/'drug_summary.tsv', ['antibiotic_id','split','pairs'],
              ({'antibiotic_id':d,'split':s,'pairs':drug_counts[(d,s)]} for d in drugs for s in SPLITS))
    write_tsv(args.output/'observation_summary.tsv', ['observation_type','split','pairs'],
              ({'observation_type':o,'split':s,'pairs':obs_counts[(o,s)]} for o in sorted({r['observation_type'] for r in pairs}) for s in SPLITS))
    (args.output/'run_metadata.json').write_text(json.dumps(metadata, indent=2, ensure_ascii=False)+'\n')
    print(json.dumps({'status':metadata['status'],'score':best_score,'summary':summary,'output':str(args.output)},indent=2))


if __name__ == '__main__':
    try:
        main()
    except (ValueError, OSError, RuntimeError) as e:
        print(f'ERROR: {e}', file=sys.stderr)
        sys.exit(1)
