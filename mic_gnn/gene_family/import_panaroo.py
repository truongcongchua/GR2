#!/usr/bin/env python3
"""Import Panaroo Roary-format gene membership, retaining exact inventory IDs."""
import argparse
import csv
import gzip
import json
from collections import Counter
from pathlib import Path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--presence', type=Path, required=True, help='gene_presence_absence_roary.csv')
    p.add_argument('--splits', type=Path, required=True)
    p.add_argument('--inventory', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args()
    with a.splits.open(newline='') as f:
        splitrows = list(csv.DictReader(f, delimiter='\t'))
    split = {r['sample_id']: r['split'] for r in splitrows}
    if len(split) != len(splitrows):
        raise ValueError('Duplicate sample IDs in split')
    train = {sid for sid in split if split[sid] == 'train'}
    inventory = {}
    for sid in train:
        with gzip.open(a.inventory / 'samples' / (sid + '.tsv.gz'), 'rt', newline='') as f:
            inventory[sid] = {r['protein_id'] for r in csv.DictReader(f, delimiter='\t')}
    members = {}; counters = Counter(); unknown = []
    with a.presence.open(newline='') as f:
        reader = csv.DictReader(f)
        expected = ['Gene','Non-unique Gene name','Annotation','No. isolates','No. sequences','Avg sequences per isolate','Genome Fragment','Order within Fragment','Accessory Fragment','Accessory Order with Fragment','QC','Min group size nuc','Max group size nuc','Avg group size nuc']
        if reader.fieldnames is None or reader.fieldnames[:14] != expected:
            raise ValueError('Expected gene_presence_absence_roary.csv with standard header')
        columns = reader.fieldnames[14:]
        if len(columns) != len(set(columns)) or set(columns) != train:
            raise ValueError('Panaroo samples must exactly match train sample IDs')
        families = set()
        for row in reader:
            fam = row['Gene']
            if not fam or fam in families: raise ValueError('Empty or duplicate family ID')
            families.add(fam)
            for sid in columns:
                for pid in filter(None, row[sid].split(';')):
                    key = (sid, pid)
                    if pid not in inventory[sid]:
                        counters['unmatched'] += 1
                        unknown.append((sid, pid, fam))
                        continue
                    if key in members: raise ValueError(f'Protein appears more than once: {key}')
                    members[key] = fam
                    counters['matched'] += 1
    if not members: raise ValueError('No proteins matched inventory')
    a.output.mkdir(parents=True, exist_ok=False)
    with (a.output / 'train_membership.tsv').open('w', newline='') as f:
        w=csv.writer(f, delimiter='\t', lineterminator='\n'); w.writerow(['sample_id','protein_id','family_id'])
        for (sid,pid), fam in sorted(members.items()): w.writerow([sid,pid,fam])
    with (a.output / 'unmatched.tsv').open('w', newline='') as f:
        w=csv.writer(f, delimiter='\t', lineterminator='\n'); w.writerow(['sample_id','panaroo_id','family_id']); w.writerows(unknown)
    (a.output / 'summary.json').write_text(json.dumps({'train_samples':len(train),'families':len(families),**counters,'inventory_train_proteins':sum(map(len,inventory.values())), 'warning':'Sample columns do not prove source GFF provenance: retain Panaroo input manifest and hashes.'},indent=2)+'\n')

if __name__ == '__main__': main()
