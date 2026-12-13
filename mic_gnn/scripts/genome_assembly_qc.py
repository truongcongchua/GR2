#!/usr/bin/env python3
"""Inventory assemblies and choose a reproducible, diverse 30-genome pilot.

Metrics are descriptive; no species, contamination or eligibility inference is made.
"""
import csv, hashlib, json, math, os, sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'genome_processing'
OUT.mkdir(exist_ok=True)

def read(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))

def write(path, rows, fields):
    with path.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter='\t', lineterminator='\n')
        w.writeheader(); w.writerows(rows)

def measure(row):
    path = Path(row['genome_path']); h = hashlib.sha256(); lengths = []; counts = Counter(); n = 0; contig = False; error = ''
    try:
        data = path.read_bytes()
        h.update(data)
        parts = data.split(b'>')
        if parts[0].strip(): raise ValueError('sequence before first FASTA header')
        for part in parts[1:]:
            header, sep, body = part.partition(b'\n')
            if not sep or not header.strip(): raise ValueError('invalid FASTA header')
            seq = body.translate(None, b' \t\r\n\v\f').upper()
            lengths.append(len(seq))
            canonical = sum(seq.count(base) for base in b'ACGTN')
            counts[ord('N')] += seq.count(b'N')
            counts[-1] += len(seq) - canonical
        if not lengths or not sum(lengths): raise ValueError('empty assembly')
    except (OSError, ValueError) as exc: error = str(exc)
    size = sum(lengths); cumulative = 0; n50 = 0
    for length in sorted(lengths, reverse=True):
        cumulative += length
        if cumulative >= size / 2: n50 = length; break
    return dict(sample_id=row['sample_id'], genome_path=str(path), expected_sha256=row['genome_sha256'], observed_sha256=h.hexdigest() if not error else '', hash_match=str(not error and h.hexdigest() == row['genome_sha256']).lower(), total_bp=size, contigs=len(lengths), n50=n50, n_bases=counts[ord('N')], n_fraction=round(counts[ord('N')]/size, 8) if size else '', other_ambiguous_bases=counts[-1], status='error' if error else 'measured', error=error)

manifest = read(ROOT / 'data/manifests/genome_metadata.tsv')
if len({r['sample_id'] for r in manifest}) != len(manifest): sys.exit('Duplicate sample_id in manifest')
qc = [measure(r) for r in manifest]
write(OUT/'assembly_metrics.tsv', qc, list(qc[0]))
usable = {r['sample_id']:r for r in qc if r['status']=='measured' and r['hash_match']=='true'}
targets = read(ROOT/'data/targets/mic_targets.tsv')
by = defaultdict(list)
for t in targets:
    if t['sample_id'] in usable and t['pre_qc_target_eligible']=='true': by[t['sample_id']].append(t)
# Categories are based on full-cohort quartiles within drug and contig count.
vals = defaultdict(list)
for ts in by.values():
    for t in ts:
        v = t['log2_mic'] if t['observation_type']=='exact' else t['log2_upper'] if t['observation_type']=='left_censored' else t['log2_lower']
        try:
            x=float(v)
            if math.isfinite(x): vals[t['antibiotic_id']].append(x)
        except ValueError: pass
quart = {k:(sorted(v)[int((len(v)-1)*.25)], sorted(v)[int((len(v)-1)*.75)]) for k,v in vals.items() if v}
frag=sorted(int(r['contigs']) for r in usable.values()); lo=frag[int((len(frag)-1)*.25)]; hi=frag[int((len(frag)-1)*.75)]
categories={}
for sid, q in usable.items():
    c={f"fragmentation:{'low' if int(q['contigs']) <= lo else 'high' if int(q['contigs']) >= hi else 'middle'}"}
    for t in by[sid]:
        drug=t['antibiotic_id']; obs=t['observation_type']; c.add('drug:'+drug); c.add('observation:'+obs); c.add('drug_observation:'+drug+':'+obs)
        v=t['log2_mic'] if obs=='exact' else t['log2_upper'] if obs=='left_censored' else t['log2_lower']
        try:
            x=float(v); a,b=quart[drug]
            if math.isfinite(x):
                if x<=a: c.add('drug_low_bound_or_exact:'+drug)
                if x>=b: c.add('drug_high_bound_or_exact:'+drug)
        except (ValueError, KeyError): pass
    categories[sid]=c
# Greedy maximum coverage, deterministic tie-break. Do not use labels for modeling.
selected=[]; covered=set(); remaining=set(categories)
for _ in range(min(30,len(remaining))):
    sid=min(remaining, key=lambda x:(-len(categories[x]-covered), x))
    new=categories[sid]-covered; selected.append(dict(selection_order=len(selected)+1, sample_id=sid, genome_path=usable[sid]['genome_path'], contigs=usable[sid]['contigs'], n50=usable[sid]['n50'], new_categories=';'.join(sorted(new)), all_categories=';'.join(sorted(categories[sid])))); covered |= categories[sid]; remaining.remove(sid)
write(OUT/'pilot_selection.tsv', selected, list(selected[0]))
summary=dict(manifest_count=len(manifest), measured=sum(r['status']=='measured' for r in qc), errors=sum(r['status']!='measured' for r in qc), hash_mismatches=sum(r['status']=='measured' and r['hash_match']!='true' for r in qc), pilot_count=len(selected), fragmentation_quartiles_contigs=[lo,hi], covered_categories=len(covered), total_categories=len(set().union(*categories.values())), identical_file_sha256_groups=[])
groups=defaultdict(list)
for r in qc:
    if r['status']=='measured': groups[r['observed_sha256']].append(r['sample_id'])
summary['identical_file_sha256_groups']=[v for v in groups.values() if len(v)>1]
(OUT/'assembly_summary.json').write_text(json.dumps(summary, ensure_ascii=False, indent=2)+'\n')
print(json.dumps(summary, ensure_ascii=False, indent=2))
