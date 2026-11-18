#!/usr/bin/env python3
"""Apply the user's species-only exclusion; keep other QC decisions pending."""
import csv
import json
import os
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT/'data/manifests/sample_manifest.tsv'
TARGETS = ROOT/'data/targets/mic_targets.tsv'
SPECIES = ROOT/'genome_processing/species_all/species_and_qc.tsv'
ASSEMBLY = ROOT/'genome_processing/assembly_metrics.tsv'
REVIEW = ROOT/'genome_processing/species_assembly_review.tsv'
SUMMARY = ROOT/'genome_processing/species_qc_summary.json'


def read(path):
    with path.open(newline='', encoding='utf-8') as f:
        reader = csv.DictReader(f, delimiter='\t')
        return reader.fieldnames, list(reader)


def index(rows, key, name):
    d = {}
    for row in rows:
        value = row[key]
        if not value or value in d:
            raise ValueError(f'{name}: duplicate or empty ID {value!r}')
        d[value] = row
    return d


def atomic_tsv(path, fields, rows):
    tmp = path.with_name(path.name + '.tmp')
    try:
        with tmp.open('x', newline='', encoding='utf-8') as f:
            w = csv.DictWriter(f, fields, delimiter='\t', lineterminator='\n')
            w.writeheader(); w.writerows(rows)
        os.replace(tmp, path)
    finally:
        tmp.unlink(missing_ok=True)


def reason(row):
    species = row['enterobacterales__species__species']
    match = row['enterobacterales__species__species_match']
    if species == 'unknown' or not species:
        return 'species_unknown'
    if match == 'weak':
        return 'species_match_weak'
    if species != 'Klebsiella pneumoniae':
        return 'species_outside_k_pneumoniae'
    if match != 'strong':
        raise ValueError(f'Unexpected species match for {row["strain"]}: {match!r}')
    return ''


def main():
    mf, manifest = read(MANIFEST); tf, targets = read(TARGETS)
    _, species = read(SPECIES); _, assembly = read(ASSEMBLY)
    m = index(manifest, 'sample_id', 'manifest')
    s = index(species, 'strain', 'species'); a = index(assembly, 'sample_id', 'assembly')
    if set(m) != set(s) or set(m) != set(a):
        raise ValueError('Manifest, species and assembly IDs differ')
    reasons = {sid: reason(s[sid]) for sid in m}
    exclusions = {sid for sid in m if reasons[sid]}
    for sid, row in m.items():
        expected = ('excluded_species', 'false', reasons[sid]) if sid in exclusions else ('pending', 'pending', '')
        current = (row['qc_status'], row['genome_eligible'], row['exclusion_reasons'])
        if current not in [('pending', 'pending', ''), expected]:
            raise ValueError(f'Existing QC decision cannot be overwritten: {sid}: {current}')
        if sid in exclusions:
            row.update(qc_status='excluded_species', genome_eligible='false', exclusion_reasons=reasons[sid])
    seen = set(); pair_counts = Counter()
    for row in targets:
        sid = row['sample_id']; key = (sid, row['antibiotic_id'])
        if sid not in m or key in seen:
            raise ValueError(f'Unknown sample or duplicate MIC pair {key}')
        seen.add(key)
        if sid in exclusions:
            if (row['eligible_mic'], row['exclusion_reasons']) not in [('pending', ''), ('false', 'genome_species_excluded')]:
                raise ValueError(f'Existing MIC decision cannot be overwritten: {key}')
            row['eligible_mic'] = 'false'; row['exclusion_reasons'] = 'genome_species_excluded'
            pair_counts[reasons[sid]] += 1
        elif row['eligible_mic'] != 'pending' or row['exclusion_reasons']:
            raise ValueError(f'Existing MIC decision cannot be overwritten: {key}')
    review=[]
    for sid in sorted(m):
        q=s[sid]; v=a[sid]; flags=[]
        if v['status'] != 'measured': flags.append('assembly_read_error')
        if v['hash_match'] != 'true': flags.append('hash_mismatch')
        if q['general__contig_stats__QC_warnings'] != '-':
            flags.extend('kleborate_'+x for x in q['general__contig_stats__QC_warnings'].split(','))
        if int(v['contigs']) > 1000: flags.append('contigs_gt_1000_review_only')
        review.append({'sample_id':sid, 'species':q['enterobacterales__species__species'],
                       'species_match':q['enterobacterales__species__species_match'],
                       'species_decision':'excluded' if sid in exclusions else 'in_scope',
                       'species_reason':reasons[sid], 'assembly_decision':'pending_user_consultation',
                       'assembly_review_flags':';'.join(flags), 'total_bp':v['total_bp'],
                       'contigs':v['contigs'], 'n50':v['n50'], 'n_bases':v['n_bases'],
                       'genome_eligible':m[sid]['genome_eligible']})
    atomic_tsv(MANIFEST, mf, manifest); atomic_tsv(TARGETS, tf, targets)
    atomic_tsv(REVIEW, list(review[0]), review)
    summary={'species_scope':'Klebsiella pneumoniae with strong match',
             'excluded_genomes':len(exclusions), 'excluded_genomes_by_reason':dict(Counter(reasons[s] for s in exclusions)),
             'excluded_mic_pairs':sum(pair_counts.values()), 'excluded_mic_pairs_by_reason':dict(pair_counts),
             'remaining_genome_decision':'pending: assembly QC not finalized',
             'remaining_genomes':len(m)-len(exclusions),
             'assembly_review_flags_genomes':sum(bool(x['assembly_review_flags']) for x in review),
             'assembly_review_flags_in_scope':sum(bool(x['assembly_review_flags']) and x['species_decision']=='in_scope' for x in review),
             'contigs_gt_1000_is_review_marker_not_exclusion':True}
    SUMMARY.write_text(json.dumps(summary,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    print(json.dumps(summary,indent=2,ensure_ascii=False))


if __name__ == '__main__':
    main()
