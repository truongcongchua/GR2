"""G1 v2: gene-context subgraph around AMR genes and mobile elements, with AMR-class / MGE node flags.

Differences from context_graph/build_context_graph.py:
  * only genes within `--radius` ranks (same contig) of a seed are kept; seeds are AMRFinder-linked AMR genes and
    mobile-element genes (integrase, transposase/IS, recombinase, conjugation/mobilisation);
  * node features add AMRFinder Class/Subclass flags and MGE flags (computed from the genome alone: no label,
    family, STRING or split information);
  * edges join kept genes whose rank distance on the contig is <= `--edge-k`.
AMRFinder calls without a unique exact CDS link are not seeds (link policy of protein_inventory); this is a
known undercount (about 19% of calls), not a negative.
"""
import argparse, csv, gzip, hashlib, json, math, re, sys
from collections import defaultdict
from multiprocessing import Pool
from pathlib import Path
import torch

ROOT = Path(__file__).resolve().parents[2]
csv.field_size_limit(sys.maxsize)
AMR_CLASSES = ['BETA-LACTAM', 'AMINOGLYCOSIDE', 'QUINOLONE', 'TETRACYCLINE', 'SULFONAMIDE', 'TRIMETHOPRIM', 'FOSFOMYCIN',
               'PHENICOL', 'MACROLIDE', 'EFFLUX_MULTIDRUG']        # other classes (colistin, rifamycin, ...) -> AMR_OTHER
SUBCLASSES = ['CARBAPENEM', 'CEPHALOSPORIN']
MGE = {'integrase': re.compile(r'integrase|\bint[IA]\d?\b', re.I),
       'transposase_IS': re.compile(r'transposase|\bIS\d|\bIS[0-9]+ family|insertion sequence|\btnp|\bist[AB]\b|Tn\d+', re.I),
       'recombinase': re.compile(r'recombinase|resolvase|invertase|site-specific', re.I),
       'conjugation': re.compile(r'relaxase|conjugal|conjugative|mobiliz|\bmob[A-Z]\b|\btra[A-Z]\b|type IV secretion|\bpil[A-Z]\b.*plasmid', re.I)}
FLAGS = (['amr_' + c for c in AMR_CLASSES] + ['amr_OTHER', 'sub_CARBAPENEM', 'sub_CEPHALOSPORIN', 'amr_point_mutation',
         'stress', 'virulence'] + ['mge_' + m for m in MGE])
NODE_FEATURES = ['left_context/R', 'right_context/R'] + FLAGS
EDGE_FEATURES = ['rank_distance/edge_k', 'log1p(gap_bp)/log(1e4)', 'same_strand', 'source_upstream_of_destination']


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(4 << 20), b''):
            h.update(block)
    return h.hexdigest()


def raw_amr_classes(path):
    """(contig, start, stop, strand, symbol) -> (type, class, subclass) from the raw AMRFinder table."""
    out = {}
    with path.open(newline='') as f:
        for r in csv.DictReader(f, delimiter='\t'):
            out[(r['Contig id'], r['Start'], r['Stop'], r['Strand'], r['Element symbol'])] = (r['Type'], r['Class'], r['Subclass'])
    return out


def flag_vector(typ, cls, sub, subtype, text):
    v = [0.] * len(FLAGS)
    if typ == 'AMR':
        parts = set(re.split(r'[/]', cls))
        hit = False
        for i, c in enumerate(AMR_CLASSES):
            names = {c} if c != 'EFFLUX_MULTIDRUG' else {'EFFLUX', 'MULTIDRUG'}
            if parts & names:
                v[i] = 1.; hit = True
        if not hit or parts - {x for c in AMR_CLASSES for x in ({c} if c != 'EFFLUX_MULTIDRUG' else {'EFFLUX', 'MULTIDRUG'})}:
            v[len(AMR_CLASSES)] = 1.   # AMR_OTHER: a class outside the named list
        for j, s in enumerate(SUBCLASSES):
            v[len(AMR_CLASSES)+1+j] = float(s in sub.split('/'))
        v[len(AMR_CLASSES)+3] = float(subtype.startswith('POINT'))
    elif typ == 'STRESS':
        v[len(AMR_CLASSES)+4] = 1.
    elif typ == 'VIRULENCE':
        v[len(AMR_CLASSES)+5] = 1.
    base = len(AMR_CLASSES)+6
    for j, rx in enumerate(MGE.values()):
        v[base+j] = float(bool(rx.search(text)))
    return v


def build_sample(args):
    sid, inventory, links, amr_dir, order, radius, edge_k = args
    rows = {}
    with gzip.open(inventory / 'samples' / (sid + '.tsv.gz'), 'rt', newline='') as f:
        for r in csv.DictReader(f, delimiter='\t'):
            rows[r['protein_id']] = r
    if set(rows) != set(order) or len(rows) != len(order):
        raise ValueError(f'{sid}: inventory and shared-encoder protein IDs differ')
    classes = raw_amr_classes(amr_dir / f'{sid}_amr.txt')
    flags, labels, missing_class = {}, {}, 0
    for l in links.get(sid, []):
        key = (l['raw_contig'], l['start_1based'], l['end_1based'], l['strand'], l['element_symbol'])
        if key not in classes:
            missing_class += 1; continue
        typ, cls, sub = classes[key]
        flags[l['protein_id']] = (typ, cls, sub, l['subtype'])
        labels[l['protein_id']] = l['element_symbol']
    position = {pid: i for i, pid in enumerate(order)}
    by_contig = defaultdict(list)
    fvec = {}
    for pid, r in rows.items():
        by_contig[r['contig']].append((int(r['start_1based']), int(r['end_1based']), r['strand'], position[pid], pid))
        typ, cls, sub, subtype = flags.get(pid, ('', '', '', ''))
        fvec[pid] = flag_vector(typ, cls, sub, subtype, (r['gene_annotation'] + ' ' + r['product']))
    n_seed_amr = n_seed_mge = 0
    keep_nodes, local, feats, node_labels, src, dst, attr = [], {}, [], [], [], [], []
    amr_idx = [i for i, c in enumerate(AMR_CLASSES)] + [len(AMR_CLASSES)]
    mge_base = len(AMR_CLASSES)+6
    for genes in by_contig.values():
        genes.sort()
        n = len(genes)
        is_seed = []
        for (_, _, _, _, pid) in genes:
            v = fvec[pid]
            amr = pid in flags and flags[pid][0] == 'AMR'
            mge = any(v[mge_base:])
            n_seed_amr += amr; n_seed_mge += mge and not amr
            is_seed.append(amr or mge)
        if not any(is_seed):
            continue
        near = [False]*n
        for i, s in enumerate(is_seed):
            if s:
                for j in range(max(0, i-radius), min(n, i+radius+1)):
                    near[j] = True
        rank_to_local = {}
        for i, (start, end, strand, node, pid) in enumerate(genes):
            if near[i]:
                rank_to_local[i] = len(keep_nodes); keep_nodes.append(node)
                feats.append([min(i, radius)/radius, min(n-1-i, radius)/radius] + fvec[pid])
                node_labels.append(labels.get(pid) or (rows[pid]['gene_annotation'] or rows[pid]['product'])[:32])
        for i in rank_to_local:
            start, end, strand = genes[i][:3]
            for j in range(i+1, min(n, i+edge_k+1)):
                if j not in rank_to_local:
                    continue
                s2, e2, strand2, _, _ = genes[j]
                f = [(j-i)/edge_k, math.log1p(max(s2-end-1, 0))/math.log(1e4), float(strand == strand2)]
                a, b = rank_to_local[i], rank_to_local[j]
                src += [a, b]; dst += [b, a]; attr += [f+[1.], f+[0.]]
    t = lambda x, dt, shape: torch.tensor(x, dtype=dt).reshape(*shape)
    return sid, {'nodes': t(keep_nodes, torch.int32, (-1,)), 'node_feat': t(feats, torch.float16, (-1, len(NODE_FEATURES))),
                 'edge_index': t([src, dst], torch.int32, (2, -1)), 'edge_attr': t(attr, torch.float32, (-1, 4)),
                 'labels': node_labels, 'n_proteins': len(order)}, {'seed_amr': n_seed_amr, 'seed_mge': n_seed_mge, 'amr_calls_without_class': missing_class}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--inputs', type=Path, default=ROOT / 'mic_gnn/shared_encoder/exploratory_seed42')
    p.add_argument('--inventory', type=Path, default=ROOT / 'mic_gnn/protein_inventory/inventory_v1')
    p.add_argument('--amrfinder-dir', type=Path, default=Path('/media/data3/users/huydd/API-1k6/datalocal/all_amrfinder'))
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--radius', type=int, default=5, help='keep genes within this many ranks of a seed')
    p.add_argument('--edge-k', type=int, default=3)
    p.add_argument('--workers', type=int, default=10)
    a = p.parse_args()
    if a.output.exists():
        raise SystemExit('output exists; use a new directory')
    graphs = torch.load(a.inputs / 'protein_graphs.pt', weights_only=True, map_location='cpu')['graphs']
    splits = {s: g['split'] for s, g in graphs.items()}
    if 'test' in splits.values():
        raise SystemExit('test samples present in inputs')
    links = defaultdict(list)
    with (a.inventory / 'amrfinder_exact_links.tsv').open(newline='') as f:
        for r in csv.DictReader(f, delimiter='\t'):
            if r['sample_id'] in graphs:
                links[r['sample_id']].append(r)
    jobs = []
    for sid in sorted(graphs):
        order = torch.load(a.inputs / 'samples' / (sid + '.pt'), weights_only=True, map_location='cpu')['protein_ids']
        if len(order) != len(graphs[sid]['family']):
            raise ValueError(f'{sid}: protein count differs from protein_graphs.pt')
        jobs.append((sid, a.inventory, links, a.amrfinder_dir, order, a.radius, a.edge_k))
    out, stats = {}, defaultdict(int)
    with Pool(a.workers) as pool:
        for i, (sid, g, s) in enumerate(pool.imap_unordered(build_sample, jobs, chunksize=4)):
            out[sid] = g
            for k, v in s.items(): stats[k] += v
            if (i+1) % 100 == 0:
                print('built', i+1, '/', len(jobs), flush=True)
    a.output.mkdir(parents=True)
    torch.save({'graphs': out, 'radius': a.radius, 'edge_k': a.edge_k, 'edge_features': EDGE_FEATURES,
                'node_features': NODE_FEATURES, 'splits': splits}, a.output / 'context_graphs.pt')
    nodes = sorted(len(g['nodes']) for g in out.values()); edges = sorted(g['edge_index'].shape[1] for g in out.values())
    mean_flags = torch.stack([g['node_feat'].float().mean(0) if len(g['node_feat']) else torch.zeros(len(NODE_FEATURES)) for g in out.values()]).mean(0)
    meta = {'samples': len(out), 'radius': a.radius, 'edge_k': a.edge_k, 'node_features': NODE_FEATURES, 'edge_features': EDGE_FEATURES,
            'kept_nodes_per_sample': {'min': nodes[0], 'median': nodes[len(nodes)//2], 'max': nodes[-1]},
            'directed_edges_per_sample': {'min': edges[0], 'median': edges[len(edges)//2], 'max': edges[-1]},
            'proteins_per_sample_median': sorted(g['n_proteins'] for g in out.values())[len(out)//2],
            'seeds_total': dict(stats), 'samples_with_empty_subgraph': sum(1 for g in out.values() if len(g['nodes']) == 0),
            'mean_flag_rate_over_kept_nodes': dict(zip(NODE_FEATURES, [round(float(x), 4) for x in mean_flags])),
            'scope': 'train and validation only; genome-derived flags; no label, family, STRING or split information',
            'sources': {'protein_graphs.pt': digest(a.inputs / 'protein_graphs.pt'), 'amrfinder_exact_links.tsv': digest(a.inventory / 'amrfinder_exact_links.tsv'),
                        'builder': digest(Path(__file__))}}
    (a.output / 'metadata.json').write_text(json.dumps(meta, indent=2)+'\n')
    print(json.dumps(meta, indent=2))


if __name__ == '__main__':
    main()
