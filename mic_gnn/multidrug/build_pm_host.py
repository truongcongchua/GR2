"""Idea 10 A1 (Q1c): link each point-mutation node `pm:` of an isolate to the protein that carries it.

AMRFinder ran in nucleotide mode (Protein id = NA), so the link is by position: the raw contig id is mapped to the Bakta
contig with the identical sequence (as link_amrfinder.py), then the Bakta CDS with the largest base overlap with the
AMRFinder interval on that contig is the host. Only CDS on the same strand as the call count (else mgrB, which Bakta does not call, links to its overlapping
neighbour yebO on the other strand). A call with no overlapping CDS (e.g. the blaSHV promoter POINTN) falls
back to the nearest CDS on the same strand that starts downstream within NEAREST_BP; otherwise it stays unlinked (-1).
Ties in overlap are counted and resolved by the first CDS in file order. No labels, no splits, no test read
(inputs are the isolates of big_graph_k3, which has no test isolates).

Output (new folder, big_graph_k3 is not touched): pm_host.pt = {'graphs': {sid: {'pm': LongTensor (same order as
big_graph['graphs'][sid]['pm']), 'host_protein': LongTensor (protein index in protein_graphs order, -1 = unlinked)}}}
and metadata.json (per-gene link rates, method counts, ties, name check "gene symbol appears in the family name").

  python mic_gnn/multidrug/build_pm_host.py --output mic_gnn/multidrug/big_graph_k3_pm --workers 6
"""
import argparse, collections, csv, hashlib, json, sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np
import torch

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / 'mic_gnn/protein_inventory'))
from build_inventory import BAKTA, fasta, gff  # noqa: E402

RAW = Path('/media/data3/users/nguyendp/raw_data')
AMR_TXT = Path('/media/data3/users/huydd/amrfinder_result_rawdata/result-txt')
SAMPLES = ROOT / 'mic_gnn/shared_encoder/exploratory_seed42/samples'
NEAREST_BP = 300
_PIDX = None


def gene_of(symbol):
    return symbol.split('_')[0].split('-')[0]


def link(sid):
    calls = [r for r in csv.DictReader((AMR_TXT / f'{sid}_amr.txt').open(), delimiter='\t') if r['Subtype'].startswith('POINT')]
    proteins = torch.load(SAMPLES / f'{sid}.pt', weights_only=False, map_location='cpu')['protein_ids']
    pindex = {p: i for i, p in enumerate(proteins)}
    raw = fasta(RAW / f'{sid}.fna'); bakta = fasta(BAKTA / sid / f'{sid}.fna')
    byseq = collections.defaultdict(list)
    for k, s in bakta.items():
        byseq[hashlib.sha256(s.encode()).digest()].append(k)
    contig = {k: byseq[hashlib.sha256(s.encode()).digest()] for k, s in raw.items()}
    feats, _ = gff(BAKTA / sid / f'{sid}.gff3')
    by_contig = collections.defaultdict(list)
    for pid, (a, _) in feats.items():
        by_contig[a[0]].append((int(a[3]), int(a[4]), a[6], pid))
    out = {}
    for r in calls:
        sym = r['Element symbol']
        if sym not in _PIDX:
            continue
        rec = {'symbol': sym, 'host': -1, 'method': 'unlinked', 'tie': False, 'pid': None}
        names = contig.get(r['Contig id'], [])
        if len(names) != 1:
            rec['method'] = 'contig_not_unique'
        else:
            s, e, strand = int(r['Start']), int(r['Stop']), r['Strand']
            cds = by_contig[names[0]]
            ov = [(min(e, b) - max(s, a) + 1, pid) for a, b, st, pid in cds if st == strand]   # same strand only
            best = max((o for o, _ in ov), default=0)
            if best > 0:
                hits = [pid for o, pid in ov if o == best]
                rec.update(pid=hits[0], method='overlap', tie=len(hits) > 1)
            else:   # promoter: nearest CDS starting downstream on the same strand
                down = [((a - e) if strand == '+' else (s - b), pid) for a, b, st, pid in cds if st == strand]
                down = [(d, pid) for d, pid in down if 0 < d <= NEAREST_BP]
                if down:
                    rec.update(pid=min(down)[1], method='nearest_downstream')
            if rec['pid'] is not None:
                if rec['pid'] in pindex:
                    rec['host'] = pindex[rec['pid']]
                else:
                    rec['method'] += '_cds_not_in_inventory'
        prev = out.get(_PIDX[sym])
        if prev is None or (prev['host'] < 0 <= rec['host']):
            out[_PIDX[sym]] = rec
    return sid, out


def init(pidx):
    global _PIDX
    _PIDX = pidx


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--big-graph', type=Path, default=HERE / 'big_graph_k3')
    p.add_argument('--inputs', type=Path, default=ROOT / 'mic_gnn/shared_encoder/exploratory_seed42')
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--workers', type=int, default=6)
    p.add_argument('--limit', type=int, help='first N isolates only (smoke test)')
    a = p.parse_args()
    if a.output.exists():
        raise SystemExit('output exists; use a new directory')
    big = torch.load(a.big_graph / 'big_graph.pt', weights_only=True, map_location='cpu')
    F = big['n_families']; names = big['node_names']
    pidx = {n[3:]: i for i, n in enumerate(names) if n.startswith('pm:')}
    G = torch.load(a.inputs / 'protein_graphs.pt', weights_only=True, map_location='cpu')['graphs']
    fam_names = torch.load(a.inputs / 'corpus.pt', weights_only=True, map_location='cpu')['family_names']
    sids = sorted(big['graphs'])[:a.limit]
    for sid in sids[::100]:     # protein order of samples/*.pt (protein ids) must be the order of protein_graphs.pt
        if not torch.equal(torch.load(SAMPLES / f'{sid}.pt', weights_only=False, map_location='cpu')['seq'], G[sid]['seq']):
            raise ValueError(f'{sid}: protein order differs')
    with Pool(a.workers, initializer=init, initargs=(pidx,)) as pool:
        res = dict(pool.imap_unordered(link, sids, chunksize=8))
    graphs = {}; per_gene = collections.defaultdict(collections.Counter); methods = collections.Counter()
    name_check = collections.Counter(); host_families = collections.Counter(); missing_pm = 0
    for sid in sids:
        pm = big['graphs'][sid]['pm'].tolist(); recs = res[sid]
        host = []
        for x in pm:
            r = recs.get(x)
            if r is None:
                missing_pm += 1; host.append(-1); continue
            h = r['host']; host.append(h); g = gene_of(r['symbol'])
            methods[r['method']] += 1; per_gene[g]['calls'] += 1; per_gene[g]['linked'] += h >= 0; per_gene[g]['ties'] += r['tie']
            if h >= 0:
                fam = int(G[sid]['family'][h]); fname = fam_names[fam] if fam > 0 else 'family0'
                per_gene[g]['family0'] += fam == 0; host_families[(g, fname)] += 1
                name_check['gene_in_family_name' if g.lower() in fname.lower() else 'gene_not_in_family_name'] += 1
        graphs[sid] = {'pm': torch.tensor(pm, dtype=torch.long), 'host_protein': torch.tensor(host, dtype=torch.long)}
    a.output.mkdir(parents=True)
    torch.save({'graphs': graphs, 'n_families': F}, a.output / 'pm_host.pt')
    meta = {'isolates': len(sids), 'pm_vocabulary': len(pidx), 'nearest_bp': NEAREST_BP, 'host_rule': 'max overlap, same strand; else nearest downstream same strand', 'methods': dict(methods),
            'pm_nodes_without_amr_row': missing_pm,
            'per_gene': {g: dict(c, link_rate=c['linked']/c['calls']) for g, c in sorted(per_gene.items())},
            'top_host_families': [[g, f, n] for (g, f), n in host_families.most_common(40)], 'name_check': dict(name_check),
            'labels_read': False, 'test_read': False}
    (a.output / 'metadata.json').write_text(json.dumps(meta, indent=1) + '\n')
    print(json.dumps({k: meta[k] for k in ('methods', 'name_check')}, indent=1))
    for g, c in meta['per_gene'].items():
        print(g, c)


if __name__ == '__main__':
    main()
