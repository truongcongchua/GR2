"""Descriptive check of G1: what sits next to carbapenemase and porin genes."""
import argparse, csv, collections, gzip, json, re, sys
from pathlib import Path
import torch
ROOT = Path(__file__).resolve().parents[2]
csv.field_size_limit(sys.maxsize)
MOBILE = re.compile(r'transposase|\bIS\d|IS[0-9]+ family|integrase|recombinase|resolvase|transposon|Tn\d|insertion sequence|mobile', re.I)
CARB_ALLELES = {16, 22, 23, 40, 59, 75}   # KPC-3, KPC-2, NDM-1, OXA-48, KPC-8, KPC-166 (shared-encoder vocabulary)
CARB_FAMILIES = {328, 330}                 # blaKPC, blaNDM1
PORIN_FAMILIES = {14169: 'ompK35~~~ompC', 14167: 'ompC~~~nmpC~~~ompK36'}


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--graphs', type=Path, required=True)
    p.add_argument('--inputs', type=Path, default=ROOT / 'mic_gnn/shared_encoder/exploratory_seed42')
    p.add_argument('--inventory', type=Path, default=ROOT / 'mic_gnn/protein_inventory/inventory_v1')
    a = p.parse_args()
    ctxg = torch.load(a.graphs / 'context_graphs.pt', weights_only=True, map_location='cpu')
    k = ctxg['k']; cg = ctxg['graphs']
    pg = torch.load(a.inputs / 'protein_graphs.pt', weights_only=True, map_location='cpu')['graphs']
    groups = {'carbapenemase': collections.defaultdict(list), 'ompK35 family': collections.defaultdict(list), 'ompK36 family': collections.defaultdict(list)}
    for sid, g in pg.items():
        fam, al = g['family'], g['allele']
        for i in torch.nonzero(torch.isin(al, torch.tensor(sorted(CARB_ALLELES))) | torch.isin(fam, torch.tensor(sorted(CARB_FAMILIES)))).flatten().tolist():
            groups['carbapenemase'][sid].append(i)
        for i in torch.nonzero(fam == 14169).flatten().tolist(): groups['ompK35 family'][sid].append(i)
        for i in torch.nonzero(fam == 14167).flatten().tolist(): groups['ompK36 family'][sid].append(i)
    report = {}
    for name, bysample in groups.items():
        rec = []; neigh = collections.Counter(); sigs = collections.Counter(); mobile_hit = 0; full = 0; nrec = 0
        for sid, idx in bysample.items():
            order = torch.load(a.inputs / 'samples' / (sid + '.pt'), weights_only=True, map_location='cpu')['protein_ids']
            rows = {}
            with gzip.open(a.inventory / 'samples' / (sid + '.tsv.gz'), 'rt', newline='') as f:
                for r in csv.DictReader(f, delimiter='\t'):
                    rows[r['protein_id']] = r
            ei = cg[sid]['edge_index'].long(); ctx = cg[sid]['ctx']
            for i in idx:
                nrec += 1
                nb = ei[0][ei[1] == i].tolist()   # directed edges neighbour -> i
                full += int(ctx[i].min() >= 1.0)
                labels = []
                for j in sorted(nb, key=lambda j: (int(rows[order[j]]['start_1based']))):
                    r = rows[order[j]]
                    lab = (r['gene_annotation'] or r['product'])[:40]
                    labels.append(lab); neigh[lab] += 1
                mobile_hit += int(any(MOBILE.search(rows[order[j]]['product'] + ' ' + rows[order[j]]['gene_annotation']) for j in nb))
                sigs[' | '.join(labels)] += 1
        report[name] = {'records': nrec, 'isolates': len(bysample),
                        'frac_full_context_both_sides': round(full/max(nrec,1), 3),
                        'frac_with_mobile_element_neighbour': round(mobile_hit/max(nrec,1), 3),
                        'distinct_neighbourhood_signatures': len(sigs),
                        'top_signatures': sigs.most_common(3),
                        'top_neighbour_genes': neigh.most_common(12)}
    print(json.dumps(report, indent=1, ensure_ascii=False))
    (a.graphs / 'neighbourhood_description.json').write_text(json.dumps(report, indent=1, ensure_ascii=False)+'\n')


if __name__ == '__main__':
    main()
