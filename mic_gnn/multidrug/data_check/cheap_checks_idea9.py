"""Idea 9 section 7.4 item 1, two cheap checks (no training, labelled train+validation isolates only, no test):

(a) amikacin: which AMRFinder calls do amikacin-R vs amikacin-S isolates carry (rmtB/armA/rmtC 16S methylases, aac(6')-Ib,
    aac(6')-Ib-cr...)? If most R isolates carry none, the amikacin VME gate is a data limit, not a model problem.
(b) beta-lactam: does one node family hold both ESBL/carbapenemase alleles and non-ESBL alleles (blaSHV-1/-11 vs blaSHV-12,
    blaTEM-1 vs blaTEM-52, blaOXA-1 vs blaOXA-48...)? Families are the graph nodes, so a mixed family cannot tell them apart
    except through the variant features. Families come from protein_graphs.pt; AMR calls are joined by (sample, contig, start).

  /media/data3/users/luongdth/anaconda3/envs/gr2/bin/python mic_gnn/multidrug/data_check/cheap_checks_idea9.py
"""
import collections, csv, sys
from pathlib import Path
import torch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import sir

ROOT = Path(__file__).resolve().parents[3]
INP = ROOT / 'mic_gnn/shared_encoder/exploratory_seed42'
LINKS = ROOT / 'mic_gnn/protein_inventory/inventory_v1/amrfinder_exact_links.tsv'
AMR = Path('/media/data3/users/huydd/amrfinder_result_rawdata/result-txt')
OUT = HERE / 'out'; OUT.mkdir(exist_ok=True)


def amr(sid):
    with (AMR / f'{sid}_amr.txt').open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def main():
    labels, _ = sir.load()
    G = torch.load(INP / 'protein_graphs.pt', weights_only=True, map_location='cpu')['graphs']
    names = torch.load(INP / 'corpus.pt', weights_only=True, map_location='cpu')['family_names']
    sids = sorted(G)
    out = ['# Idea 9 7.4 item 1: cheap checks (train+validation isolates, no test)\n']

    # ---- (a) amikacin
    R = [s for s in sids if labels.get((s, 'amikacin')) == 'R']; S = [s for s in sids if labels.get((s, 'amikacin')) == 'S']
    calls = lambda s: {r['Element symbol'] for r in amr(s) if 'AMIKACIN' in r['Subclass'] and not r['Method'].startswith('POINT')}
    cr = {s: calls(s) for s in R}; cs = {s: calls(s) for s in S}
    gr = collections.Counter(g for v in cr.values() for g in v); gs = collections.Counter(g for v in cs.values() for g in v)
    meth = lambda g: any(x in g for x in ('rmt', 'arm', 'npmA'))
    out += ['## (a) Amikacin\n', f'R isolates {len(R)}, S isolates {len(S)}.\n',
            f'- R carrying any AMIKACIN-subclass call: {sum(bool(v) for v in cr.values())}/{len(R)} ({100*sum(bool(v) for v in cr.values())/len(R):.0f}%); S: {sum(bool(v) for v in cs.values())}/{len(S)} ({100*sum(bool(v) for v in cs.values())/len(S):.0f}%).',
            f'- R carrying a 16S methylase (rmt*/arm*/npmA): {sum(any(meth(g) for g in v) for v in cr.values())}/{len(R)}; S: {sum(any(meth(g) for g in v) for v in cs.values())}/{len(S)}.',
            f'- R with no call at all: {sum(not v for v in cr.values())} (a call-based rule cannot flag them).\n',
            '| gene | in R | in S | share R among carriers |', '|---|---:|---:|---:|']
    for g, n in sorted(((g, gr[g]) for g in set(gr) | set(gs)), key=lambda x: -(x[1] + gs[x[0]]))[:12]:
        out.append(f'| {g} | {n} | {gs[g]} | {100*n/(n+gs[g]):.0f}% |')
    out.append('')

    # ---- (b) mixed bla families
    sub = {}
    for s in sids:
        for r in amr(s):
            sub[(s, r['Contig id'], r['Start'], r['Stop'])] = (r['Subclass'], r['Method'])
    pids = {s: torch.load(INP / 'samples' / f'{s}.pt', weights_only=False, map_location='cpu')['protein_ids'] for s in sids}
    pos = {s: {p: i for i, p in enumerate(pids[s])} for s in sids}
    fam = {s: G[s]['family'].numpy() for s in sids}
    members = collections.defaultdict(lambda: collections.defaultdict(set))  # family -> symbol -> isolates
    kind = {}
    with LINKS.open() as f:
        for r in csv.DictReader(f, delimiter='\t'):
            s = r['sample_id']
            if r['type'] != 'AMR' or s not in pos or not r['element_symbol'].startswith('bla') or r['protein_id'] not in pos[s]:
                continue
            sc, me = sub.get((s, r['raw_contig'], r['start_1based'], r['end_1based']), ('?', '?'))
            fid = int(fam[s][pos[s][r['protein_id']]])
            members[fid][r['element_symbol']].add(s)
            kind[r['element_symbol']] = 'ESBL/carbapenem' if ('CEPHALOSPORIN' in sc or 'CARBAPENEM' in sc) else 'other bla'
    out += ['## (b) bla families that mix ESBL/carbapenemase and other alleles\n',
            'Family = graph node. A family is "mixed" if its members include a symbol with CEPHALOSPORIN/CARBAPENEM subclass and one without.\n',
            '| family | #isolates | ESBL/carbapenem symbols (isolates) | other symbols (isolates) |', '|---|---:|---|---|']
    n_mixed = n_all = 0; mixed_iso = set(); esbl_iso = set()
    for fid, d in sorted(members.items(), key=lambda x: -sum(len(v) for v in x[1].values())):
        e = {g: len(v) for g, v in d.items() if kind[g] != 'other bla'}; o = {g: len(v) for g, v in d.items() if kind[g] == 'other bla'}
        n_all += 1
        for g, v in d.items():
            if kind[g] != 'other bla': esbl_iso |= v
        if e and o:
            n_mixed += 1
            for g in e: mixed_iso |= d[g]
            out.append(f'| {names[fid] or fid} | {len(set().union(*d.values()))} | {", ".join(f"{g} ({n})" for g, n in sorted(e.items(), key=lambda x: -x[1])[:5])} | {", ".join(f"{g} ({n})" for g, n in sorted(o.items(), key=lambda x: -x[1])[:5])} |')
    out += ['', f'- bla families with an AMR call: {n_all}; mixed: {n_mixed}.',
            f'- ESBL/carbapenem carriers: {len(esbl_iso)} isolates; of them in a mixed family: {len(mixed_iso)} ({100*len(mixed_iso)/max(len(esbl_iso),1):.0f}%).']
    # per-symbol table: classification used, isolates, where the family node lands (family 0 = dropped from the graph)
    out += ['', '### Per allele (AMRFinder symbol): classification used and family placement\n',
            '| symbol | class used | isolates | families (isolates) | in family 0 (dropped) |', '|---|---|---:|---|---:|']
    per = collections.defaultdict(lambda: collections.defaultdict(set))
    for fid, d in members.items():
        for g, v in d.items(): per[g][fid] |= v
    for g in sorted(per, key=lambda g: -len(set().union(*per[g].values())))[:25]:
        iso = set().union(*per[g].values())
        out.append(f'| {g} | {kind[g]} | {len(iso)} | {", ".join(f"{names[f] or 0} ({len(v)})" for f, v in sorted(per[g].items(), key=lambda x: -len(x[1]))[:3])} | {len(per[g].get(0, set()))} |')
    (OUT / 'cheap_checks_idea9.md').write_text('\n'.join(out) + '\n'); print('\n'.join(out))


if __name__ == '__main__':
    main()
