"""Build position-aware CDS/protein events from existing Bakta files, without ESM."""
import argparse
import collections
import csv
import functools
import hashlib
import json
import math
from pathlib import Path

import Bio
from Bio.Align import PairwiseAligner
from Bio.Seq import Seq
import torch

from run_m6 import ROOT, SOURCE, read, read_faa, sha

AA = 'ACDEFGHIKLMNPQRSTVWY'
NT = 'ACGT'
TYPES = ('AA_SUB','AA_INS','AA_DEL','NT_SNV','NT_INS','NT_DEL')
SCALARS = ['observed','reference_available','cds_translation_verified','alignment_unambiguous',
           'length_ratio','reference_coverage','aligned_identity','substitution_fraction',
           'inserted_fraction','deleted_fraction','n_terminal_gap_fraction','c_terminal_gap_fraction',
           'unknown_aa_fraction','log1p_protein_length','log1p_protein_count','internal_stop_observed',
           'n_terminal_missing_observed','c_terminal_missing_observed']
DESCRIPTORS = [f'type_{t}' for t in TYPES]+['relative_reference_position','relative_insertion_offset','relative_event_length']+[
    f'ref_aa_{a}' for a in AA]+[f'alt_aa_{a}' for a in AA]+[f'ref_nt_{a}' for a in NT]+[f'alt_nt_{a}' for a in NT]
ALIGNER = PairwiseAligner(mode='global',match_score=2,mismatch_score=-1,open_gap_score=-5,extend_gap_score=-.5)


def cds_body(dna,protein):
    """Only admit in-frame CDS whose bacterial-code translation reproduces FAA."""
    if not dna or len(dna)%3 or set(dna)-set(NT):return ''
    translated=str(Seq(dna).translate(table=11))
    if translated.endswith('*'):translated=translated[:-1];dna=dna[:-3]
    if translated and protein and protein[0]=='M' and dna[:3] in ('ATG','GTG','TTG','CTG','ATT','ATC','ATA'):
        translated='M'+translated[1:]
    return dna if translated==protein and '*' not in translated else ''


def descriptor(event,reference_length):
    t,pos,offset,ref,alt=event
    nucleotide=t.startswith('NT_')
    return [float(t==k) for k in TYPES]+[pos/max(1,reference_length),offset/max(1,reference_length),
        max(len(ref),len(alt))/max(1,reference_length)]+[
        float(not nucleotide and ref==a) for a in AA]+[float(not nucleotide and alt==a) for a in AA]+[
        float(nucleotide and ref==a) for a in NT]+[float(nucleotide and alt==a) for a in NT]


def event_token(node,event):
    return node+'|'+'|'.join(map(str,event))


@functools.lru_cache(maxsize=30000)
def compare(ref,query,ref_dna='',query_dna=''):
    if not ref or not query:raise ValueError('empty alignment input')
    if ref==query:
        a,b=ref,query;unambiguous=True
    else:
        alignments=ALIGNER.align(ref,query);first=alignments[0];a,b=first[0],first[1]
        try:alignments[1];unambiguous=False
        except IndexError:unambiguous=True
    events=[];rp=qp=0;matches=paired=inserted=deleted=substitutions=0
    non_gap=[i for i,c in enumerate(b) if c!='-']
    first,last=non_gap[0],non_gap[-1]
    nterm=sum(c!='-' for c in a[:first]);cterm=sum(c!='-' for c in a[last+1:])
    offset=0
    dna_ok=bool(ref_dna and query_dna)
    for ra,qa in zip(a,b):
        if ra!='-' and qa!='-':
            rp+=1;qp+=1;offset=0;paired+=1
            if ra==qa:matches+=1
            elif ra in AA and qa in AA:
                substitutions+=1;events.append(('AA_SUB',rp,0,ra,qa))
            if dna_ok:
                for j,(rn,qn) in enumerate(zip(ref_dna[3*(rp-1):3*rp],query_dna[3*(qp-1):3*qp])):
                    if rn!=qn:events.append(('NT_SNV',3*(rp-1)+j+1,0,rn,qn))
        elif ra=='-':
            qp+=1;offset+=1;inserted+=1
            if qa in AA:events.append(('AA_INS',rp,offset,'-',qa))
            if dna_ok:
                for j,base in enumerate(query_dna[3*(qp-1):3*qp],1):
                    events.append(('NT_INS',3*rp,3*(offset-1)+j,'-',base))
        else:
            rp+=1;offset=0;deleted+=1
            if ra in AA:events.append(('AA_DEL',rp,0,ra,'-'))
            if dna_ok:
                for j,base in enumerate(ref_dna[3*(rp-1):3*rp],1):
                    events.append(('NT_DEL',3*(rp-1)+j,0,base,'-'))
    # Tied alignments have unresolved coordinates: do not invent a unique variant position.
    if not unambiguous:events=[]
    values=[1.,1.,float(dna_ok),float(unambiguous),len(query)/len(ref),paired/len(ref),
        matches/max(1,paired),substitutions/len(ref),inserted/len(ref),deleted/len(ref),
        nterm/len(ref),cterm/len(ref),sum(c not in AA for c in query)/len(query),math.log1p(len(query)),0.,float('*' in query),
        float(unambiguous and nterm>0),float(unambiguous and cterm>0)]
    return values,tuple(events)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--base',type=Path,default=ROOT/'baselines/m6_composition_seed42_44/inputs.pt')
    p.add_argument('--bakta',type=Path,default=Path('/media/data3/users/nguyendp/raw_data/results_bakta'))
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args();args.output.mkdir(parents=True,exist_ok=False)
    data=torch.load(args.base,map_location='cpu',weights_only=True)
    graphs=data['graphs'];splits=data['splits'];sources=[];records={};pool=collections.defaultdict(list)
    for i,s in enumerate(sorted(graphs)):
        node_path=SOURCE/'all_networkstringproteinid_amr_virulence'/s/f'{s}_nodes.tsv'
        selected_path=SOURCE/'all_faa_merge_amr+abricate'/s/f'{s}_amr_virulence_for_string.faa'
        full_path=args.bakta/s/f'{s}.faa';dna_path=args.bakta/s/f'{s}.ffn'
        selected=read_faa(selected_path);full=read_faa(full_path) if full_path.exists() else {}
        dna=read_faa(dna_path) if dna_path.exists() else {}
        groups={r['stringId']:r['bakta_protein_ids'].split(';') for r in read(node_path)}
        porin_ids={'BAKTA:OmpK35':[],'BAKTA:OmpK36':[]}
        if full_path.exists():
            with full_path.open() as f:
                for line in f:
                    if line.startswith('>'):
                        for name in ('OmpK35','OmpK36'):
                            if ('porin '+name).lower() in line.lower():porin_ids['BAKTA:'+name].append(line[1:].split()[0])
        groups.update(porin_ids);by_node={}
        for node,ids in groups.items():
            items=[]
            for pid in ids:
                aa=selected.get(pid,full.get(pid,''))
                if not aa:raise ValueError('missing FAA '+s+' '+pid)
                nt=cds_body(dna.get(pid,''),aa)
                item={'sample_id':s,'protein_id':pid,'aa':aa,'dna':nt}
                items.append(item)
                if splits[s]=='train':pool[node].append(item)
            by_node[node]=items
        records[s]=by_node
        sources.append({'sample_id':s,'selected_faa_sha256':sha(selected_path),
            'bakta_faa_sha256':sha(full_path) if full_path.exists() else '',
            'bakta_ffn_sha256':sha(dna_path) if dna_path.exists() else '',
            'node_table_sha256':sha(node_path),'bakta_faa_path':str(full_path),'bakta_ffn_path':str(dna_path)})
        if (i+1)%300==0:print('Read existing FAA/FFN',i+1,flush=True)
    references={}
    for node,items in pool.items():
        # Modal valid CDS on TRAIN, one vote per distinct isolate and sequence.
        valid=[r for r in items if r['dna']]
        candidates=valid or items
        count=collections.Counter((r['aa'],r['dna']) for r in { (r['sample_id'],r['aa'],r['dna']):r for r in candidates}.values())
        key=sorted(count,key=lambda k:(-count[k],hashlib.sha256((k[0]+k[1]).encode()).hexdigest()))[0]
        representative=next(r for r in candidates if (r['aa'],r['dna'])==key)
        references[node]={**representative,'train_isolates_supporting_reference':count[key]}
    ref_path=args.output/'references.json';ref_path.write_text(json.dumps(references,indent=2)+'\n')
    events_by_node={};stats_by_node={};train_tokens=set();provenance=[];event_rows=[]
    for i,(s,nodes) in enumerate(records.items()):
        events_by_node[s]={};stats_by_node[s]={}
        for node,items in nodes.items():
            vectors=[];event_details={}
            for item in items:
                if node in references:
                    reference=references[node]
                    vals,events=compare(reference['aa'],item['aa'],reference['dna'],item['dna'])
                else:
                    vals=[0.]*len(SCALARS);vals[0]=1.;vals[13]=math.log1p(len(item['aa']));events=()
                vectors.append(torch.tensor(vals))
                for event in events:
                    token=event_token(node,event)
                    # NT coordinates normalized by CDS length; AA coordinates by protein length.
                    length=len(references[node]['aa'])*(3 if event[0].startswith('NT_') else 1)
                    event_details[token]=descriptor(event,length)
                    event_rows.append({'sample_id':s,'split':splits[s],'node':node,'protein_id':item['protein_id'],
                        'event_type':event[0],'ref_position_1based':event[1],'insertion_offset':event[2],
                        'ref':event[3],'alt':event[4],'token':token})
                provenance.append({'sample_id':s,'split':splits[s],'node':node,'protein_id':item['protein_id'],
                    'reference_sample':references[node]['sample_id'] if node in references else '',
                    'reference_protein':references[node]['protein_id'] if node in references else '',
                    'aa_sha256':hashlib.sha256(item['aa'].encode()).hexdigest(),
                    'cds_translation_verified':bool(item['dna']),'alignment_unambiguous':bool(vals[3]),
                    'query_length':len(item['aa']),'reference_length':len(references[node]['aa']) if node in references else 0,
                    'events':len(events)})
            scalar=torch.stack(vectors).mean(0) if vectors else torch.zeros(len(SCALARS))
            scalar[14]=math.log1p(len(items));stats_by_node[s][node]=scalar
            events_by_node[s][node]=event_details
            if splits[s]=='train':train_tokens.update(event_details)
        if (i+1)%300==0:print('Align and encode',i+1,'cache',compare.cache_info(),flush=True)
    vocabulary={token:i+1 for i,token in enumerate(sorted(train_tokens))}
    all_nodes=sorted({n for s in graphs if splits[s]=='train' for n in records[s]})
    node_vocabulary={n:i+1 for i,n in enumerate(all_nodes)}
    # Keep original edges and node order, append two isolated annotation-supported porin nodes.
    for s,g in graphs.items():
        names=g['names']+['BAKTA:OmpK35','BAKTA:OmpK36']
        g['names']=names;g['x']=torch.stack([stats_by_node[s][n] for n in names])
        g['ids']=torch.tensor([node_vocabulary.get(n,0) for n in names],dtype=torch.long)
        event_ids=[];event_nodes=[];event_desc=[]
        for j,n in enumerate(names):
            for token,desc in sorted(events_by_node[s][n].items()):
                event_ids.append(vocabulary.get(token,0));event_nodes.append(j);event_desc.append(desc)
        g['event_ids']=torch.tensor(event_ids,dtype=torch.long)
        g['event_nodes']=torch.tensor(event_nodes,dtype=torch.long)
        g['event_desc']=torch.tensor(event_desc,dtype=torch.float32).reshape(-1,len(DESCRIPTORS))
    train_x=torch.cat([g['x'] for s,g in graphs.items() if splits[s]=='train'])
    mean=train_x.mean(0);std=train_x.std(0,unbiased=False).clamp_min(.05)
    # Binary masks remain in their native units, not amplified when uncommon.
    for j in (0,1,2,3,15,16,17):mean[j]=0;std[j]=1
    for g in graphs.values():g['x']=(g['x']-mean)/std
    data['mean']=mean;data['std']=std
    audit=data['audit'];audit.update(node_feature_type='variants',node_dim=len(SCALARS),node_feature_names=SCALARS,
        node_vocabulary=node_vocabulary,event_vocabulary=vocabulary,event_descriptor_names=DESCRIPTORS,
        event_descriptor_dim=len(DESCRIPTORS),reference_sha256=sha(ref_path),
        status='CDS_SNV_codon_indel_and_protein_events_relative_to_frozen_train_references_not_genomewide_variants')
    data['variant_references']=references
    torch.save(data,args.output/'inputs.pt')
    for name,rows in [('sequence_provenance.tsv',provenance),('variant_events.tsv',event_rows),('source_hashes.tsv',sources)]:
        with (args.output/name).open('w') as f:
            writer=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
            writer.writeheader();writer.writerows(rows)
    summary={'biopython_version':Bio.__version__,'source_inputs_sha256':sha(args.base),'reference_sha256':sha(ref_path),
        'alignment':str(ALIGNER),'reference_policy':'modal translation-verified CDS on TRAIN only; deterministic SHA tie break',
        'train_event_vocabulary':len(vocabulary),'event_descriptor_dim':len(DESCRIPTORS),
        'reference_nodes':len(references),'total_sequence_records':len(provenance),
        'translation_verified':sum(r['cds_translation_verified'] for r in provenance),
        'alignment_unambiguous':sum(r['alignment_unambiguous'] for r in provenance),
        'event_occurrences':len(event_rows),'alignment_cache':str(compare.cache_info()),
        'porin_annotation_hits':{part:{n:sum(bool(records[s][n]) for s in graphs if splits[s]==part)
            for n in ['BAKTA:OmpK35','BAKTA:OmpK36']} for part in ('train','validation','test')},
        'limits':['SNVs and codon indels use verified in-frame CDS and correspondence from protein alignment; not raw-read variant calling',
            'alternative optimal alignments suppress positional calls; summary descriptors remain',
            'shorter proteins are not automatically biological truncations; no frameshift/loss-of-function claims',
            'missing annotated porin is unknown; porin nodes are isolated until an independently verified STRING mapping exists',
            'no regulatory/intergenic variants or acquired genes missing from existing calls are added']}
    (args.output/'metadata.json').write_text(json.dumps(summary,indent=2)+'\n')
    (args.output/'data_audit.json').write_text(json.dumps(audit,indent=2)+'\n')
    print(json.dumps(summary,indent=2),flush=True)


if __name__=='__main__':main()
