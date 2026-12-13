"""V1 (Idea 10 §0.9): absolute amino acid at every AMRFinder-catalog position, for the K. pneumoniae point-mutation genes.

The 242-dim variant vector stores DIFFERENCES to the family reference (a train-most-common CDS) in a 128-bin hash, so (i) ~7,030
(family, event) keys share a bin and (ii) for gyrA / parC the reference is the RESISTANT allele, i.e. carriers have no event at
the catalog position. Here each protein of a catalog gene gets, for each catalog position, a token = (gene, position, residue
actually present). No reference is involved and no two tokens share a slot.

Numbering: positions of AMRProt-mutation.tsv refer to the AMRFinder reference protein (accession in column 2), so every protein
is globally aligned to that reference and the residue is read at the aligned index. The numbering is then CHECKED against the
AMRFinder POINT calls themselves (big_graph pm nodes): for a substitution `pm:gene_XnnY`, carriers must show Y at nn and
non-carriers must not (written to catalog_aa/numbering_check.tsv). Labels are never used.

Output multidrug/catalog_aa/catalog_aa.pt:
  seq_tokens  LongTensor (n_sequences, K)  token ids (0 = pad / not a catalog protein), indexed by the same `seq` id as
              data['embeddings'] / graph['seq']
  vocab       list of (gene, position, residue), token id = index + 1
  positions   list of (gene, position)

  python multidrug/build_catalog_aa.py
"""
import collections, json, sys
from pathlib import Path
import numpy as np
import torch
from Bio import Align

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(ROOT / 'mic_gnn/graph_model'))
import train_big as tb

DB = ROOT / 'mic_gnn/genome_processing/db/amrfinder/2026-08-07.1'
OUT = HERE / 'catalog_aa'
KMER = 6


def read_catalog():
    acc = {}; rows = []
    for l in (DB / 'AMRProt-mutation.tsv').open():
        f = l.rstrip('\n').split('\t')
        if f[0] == 'Klebsiella_pneumoniae':
            gene = f[3].split('_')[0]; acc[f[1]] = gene; rows.append((gene, f[1], int(f[2]), f[3]))
    seqs = {}; cur = None
    for l in (DB / 'AMRProt.fa').open():
        if l.startswith('>'):
            h = l[1:].split()[0]; cur = next((a for a in acc if a in h), None)
            if cur: seqs[cur] = ''
        elif cur:
            seqs[cur] += l.strip()
    return acc, rows, seqs


def main():
    OUT.mkdir(exist_ok=True)
    acc, rows, ref = read_catalog()
    data = tb.load_inputs(ROOT / 'mic_gnn/shared_encoder/exploratory_seed42', HERE / 'ctx_r5_seed42', 'cpu')
    c = data['corpus']; G = data['graphs']; seqs = c['sequences']
    # family -> catalog accession, by shared 6-mers between the family reference and the AMRFinder reference
    kmers = {a: {s[i:i+KMER] for i in range(len(s) - KMER + 1)} for a, s in ref.items()}
    fam_acc = {}
    for fid, sid in c['references'].items():
        s = seqs[int(c['cds_seq'][sid])]   # references: family -> cds id; cds_seq: cds id -> protein sequence id
        km = {s[i:i+KMER] for i in range(len(s) - KMER + 1)}
        if not km:
            continue
        for a, K in kmers.items():
            sh = len(km & K) / max(len(K), 1)
            if sh >= .6 and abs(len(s) - len(ref[a])) <= .25 * len(ref[a]):
                if int(fid) not in fam_acc or sh > fam_acc[int(fid)][1]:
                    fam_acc[int(fid)] = (a, sh)
    print('families matched to a catalog protein:', len(fam_acc), flush=True)
    # sequences of those families
    seq_fam = {}
    for s in G:
        g = G[s]; f = g['family'].numpy(); q = g['seq'].numpy()
        for fi, qi in zip(f, q):
            if int(fi) in fam_acc:
                seq_fam[int(qi)] = int(fi)
    print('distinct sequences in catalog families:', len(seq_fam), flush=True)
    ali = Align.PairwiseAligner(); ali.mode = 'global'; ali.match_score = 2; ali.mismatch_score = -1
    ali.open_gap_score = -5; ali.extend_gap_score = -.5; ali.end_gap_score = 0
    pos_of = collections.defaultdict(set)
    for gene, a, p, sym in rows:
        pos_of[a].add(p)
    residues = {}                                   # seq id -> {(gene, pos): residue}
    ident = {}
    for qi, fi in seq_fam.items():
        a = fam_acc[fi][0]; r = ref[a]; q = seqs[qi]
        al = ali.align(r, q)[0]
        mp = {}                                     # reference index (0-based) -> query index
        for (rs, re), (qs, qe) in zip(*al.aligned):
            for k in range(re - rs):
                mp[rs + k] = qs + k
        out = {}
        for p in pos_of[a]:
            j = mp.get(p - 1)
            out[(acc[a], p)] = q[j] if j is not None else '-'
        residues[qi] = out
        ident[qi] = sum(r[i] == q[j] for i, j in mp.items()) / max(len(r), 1)
    print('median identity to the AMRFinder reference: %.3f (min %.3f)' % (np.median(list(ident.values())), min(ident.values())))
    # vocabulary = every (gene, pos, residue) observed (no labels, no fold: defined by sequence content only)
    seen = collections.Counter()
    for o in residues.values():
        for k, v in o.items():
            seen[(k[0], k[1], v)] += 1
    vocab = sorted(seen)
    tid = {v: i + 1 for i, v in enumerate(vocab)}
    positions = sorted({(g, p) for (g, p, _) in vocab})
    maxk = max(collections.Counter(g for g, _ in positions).values())
    tok = torch.zeros(len(seqs), maxk, dtype=torch.long)
    gene_pos = collections.defaultdict(list)
    for g, p in positions:
        gene_pos[g].append(p)
    for qi, o in residues.items():
        genes = {k[0] for k in o}; g = next(iter(genes))
        for j, p in enumerate(sorted(gene_pos[g])):
            tok[qi, j] = tid[(g, p, o[(g, p)])]
    torch.save({'seq_tokens': tok, 'vocab': vocab, 'positions': positions, 'family_accession': {k: v[0] for k, v in fam_acc.items()}}, OUT / 'catalog_aa.pt')
    print('tokens: vocab %d over %d positions in %d genes; K=%d; proteins with tokens %d' % (len(vocab), len(positions), len(gene_pos), maxk, len(residues)))
    # ---- numbering check against AMRFinder POINT calls (pm nodes) ----
    big = torch.load(HERE / 'big_graph_k3/big_graph.pt', weights_only=True, map_location='cpu')
    names = big['node_names']; F = big['n_families']
    import re
    pm_sub = {}
    for i in range(F, len(names)):
        m = re.fullmatch(r'pm:(\w+?)_([A-Z])(\d+)([A-Z])', names[i])
        if m:
            pm_sub[i] = (m.group(1), m.group(2), int(m.group(3)), m.group(4))
    stat = collections.defaultdict(lambda: [0, 0, 0, 0])            # carriers_ok, carriers, noncarriers_alt, noncarriers
    fam_of_gene = collections.defaultdict(set)
    for fi, (a, _) in fam_acc.items():
        fam_of_gene[acc[a]].add(fi)
    for s in G:
        g = G[s]; f = g['family'].numpy(); q = g['seq'].numpy()
        have = {int(x) for x in big['graphs'][s]['pm'].tolist()}
        for i, (gene, ref_aa, p, alt) in pm_sub.items():
            if (gene, p) not in positions and not any(k[0] == gene and k[1] == p for k in positions):
                continue
            res = [residues[int(qi)].get((gene, p)) for fi, qi in zip(f, q) if int(fi) in fam_of_gene[gene] and int(qi) in residues]
            if not res:
                continue
            st = stat[names[i]]
            if i in have:
                st[1] += 1; st[0] += any(r == alt for r in res)
            else:
                st[3] += 1; st[2] += any(r == alt for r in res)
    with (OUT / 'numbering_check.tsv').open('w') as fh:
        fh.write('pm_node\tcarriers\tcarriers_with_alt_residue\tnoncarriers\tnoncarriers_with_alt_residue\n')
        for k, (ok, n, wrong, m) in sorted(stat.items(), key=lambda x: -x[1][1]):
            fh.write(f'{k}\t{n}\t{ok}\t{m}\t{wrong}\n')
    tot_n = sum(v[1] for v in stat.values()); tot_ok = sum(v[0] for v in stat.values()); tot_w = sum(v[2] for v in stat.values())
    print('numbering check on %d substitution pm nodes: carriers showing the alt residue %d / %d; non-carriers showing it %d' % (len(stat), tot_ok, tot_n, tot_w))
    for k, (ok, n, wrong, m) in sorted(stat.items(), key=lambda x: -x[1][1])[:10]:
        print('   %-22s carriers %4d -> alt residue %4d | non-carriers %4d -> alt residue %3d' % (k, n, ok, m, wrong))


if __name__ == '__main__':
    main()
