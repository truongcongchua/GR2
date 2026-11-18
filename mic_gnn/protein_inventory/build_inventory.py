#!/usr/bin/env python3
"""Materialize one row per Bakta FAA record for the current provisional QC cohort."""
import argparse, collections, csv, gzip, hashlib, json, sys
from pathlib import Path
from urllib.parse import unquote

ROOT=Path(__file__).resolve().parents[2]
BAKTA=Path('/media/data3/users/nguyendp/raw_data/results_bakta')
HUY=Path('/media/data3/users/huydd/API-1k6/datalocal')
QC=ROOT/'mic_gnn/genome_processing/species_assembly_review.tsv'
VAR=ROOT/'baselines/m6_variant_features_v2'

def rows(path):
    with path.open(newline='') as f: yield from csv.DictReader(f,delimiter='\t')
def fasta(path):
    d={}; key=None; seq=[]
    with path.open() as f:
        for line in f:
            if line.startswith('>'):
                if key is not None: d[key]=''.join(seq).upper()
                key=line[1:].split()[0]; seq=[]
                if key in d: raise ValueError(f'duplicate FASTA ID {path} {key}')
            else: seq.append(line.strip())
    if key is not None:
        if key in d: raise ValueError(f'duplicate FASTA ID {path} {key}')
        d[key]=''.join(seq).upper()
    return d
def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()
def gff(path):
    result={}; lengths={}
    with path.open() as f:
        for line in f:
            if line.startswith('##sequence-region '):
                a=line.split(); lengths[a[1]]=int(a[3])
            if line.startswith('##FASTA'): break
            if line.startswith('#'): continue
            a=line.rstrip('\n').split('\t')
            if len(a)!=9 or a[2]!='CDS': continue
            attrs={unquote(k):unquote(v) for k,v in (x.split('=',1) for x in a[8].split(';') if '=' in x)}
            pid=attrs.get('ID','')
            if not pid or pid in result: raise ValueError(f'missing/duplicate CDS ID {path} {pid}')
            result[pid]=(a,attrs)
    return result,lengths

def main():
    p=argparse.ArgumentParser(); p.add_argument('--output',type=Path,required=True); p.add_argument('--limit',type=int); p.add_argument('--offset',type=int,default=0); args=p.parse_args()
    args.output.mkdir(parents=True,exist_ok=False); (args.output/'samples').mkdir()
    cohort=[r for r in rows(QC) if r['genome_eligible']=='true']
    cohort=cohort[args.offset:args.offset+args.limit if args.limit else None]
    variant_sources={r['sample_id']:r for r in rows(VAR/'source_hashes.tsv')}
    variants=collections.defaultdict(list)
    for r in rows(VAR/'sequence_provenance.tsv'): variants[(r['sample_id'],r['protein_id'])].append(r)
    fields=['sample_id','protein_id','aa_sequence','cds_sequence','contig','start_1based','end_1based','strand','phase','gene_annotation','product','dbxref','gene_family','family_status','known_allele','allele_status','mapping_status','string_ids','mapping_details','variant_status','variant_nodes','reference_proteins','variant_event_counts','cds_translation_verified','alignment_unambiguous','quality_mask','assembly_decision','assembly_review_flags']
    totals=collections.Counter(); manifest=[]
    for idx,q in enumerate(cohort,1):
        sid=q['sample_id']; base=BAKTA/sid; paths={k:base/f'{sid}.{k}' for k in ('faa','ffn','gff3')}
        selected=HUY/'all_faa_merge_amr+abricate'/sid/f'{sid}_amr_virulence_for_string.faa'
        mapping=HUY/'all_mapping_stringproteinid_amr_virulence'/sid/f'{sid}_string_mapping_local.tsv'
        for path in [*paths.values(),selected,mapping]:
            if not path.is_file(): raise FileNotFoundError(path)
        hashes={k:sha(v) for k,v in paths.items()}
        old=variant_sources.get(sid)
        if old and (old['bakta_faa_sha256'] != hashes['faa'] or old['bakta_ffn_sha256'] != hashes['ffn']):
            raise ValueError(f'{sid}: Bakta files differ from variant source hashes')
        aa=fasta(paths['faa']); dna=fasta(paths['ffn']); features,lengths=gff(paths['gff3']); chosen=fasta(selected)
        missing=set(aa)-set(features); extra=set(features)-set(aa)
        if missing: raise ValueError(f'{sid}: FAA IDs absent from GFF CDS: {list(missing)[:5]}')
        if set(chosen)-set(aa): raise ValueError(f'{sid}: selected IDs absent from FAA')
        hits=collections.defaultdict(list)
        for x in rows(mapping):
            pid=x['queryItem']; hits[pid].append(x)
        if set(hits)-set(chosen): raise ValueError(f'{sid}: mapped IDs absent from selected FASTA')
        out=args.output/'samples'/f'{sid}.tsv.gz'; counts=collections.Counter()
        with gzip.open(out,'wt',newline='',compresslevel=3) as f:
            w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n'); w.writeheader()
            for pid,protein in aa.items():
                a,attr=features[pid]; nt=dna.get(pid,''); hs=hits.get(pid,[]); vs=variants.get((sid,pid),[])
                status=('mapped_existing' if any(x.get('stringId') for x in hs) else 'selected_unmapped' if hs else 'selected_no_mapping_record' if pid in chosen else 'not_submitted_existing_selection')
                mask=[]
                if not nt: mask.append('cds_missing')
                if nt and (len(nt)%3): mask.append('cds_length_not_multiple_3')
                if nt and set(nt)-set('ACGT'): mask.append('cds_ambiguous_bases')
                if set(protein)-set('ACDEFGHIKLMNPQRSTVWY'): mask.append('aa_nonstandard_or_stop')
                if int(a[3])<=30 or (a[0] in lengths and lengths[a[0]]-int(a[4])<30): mask.append('near_contig_edge_30bp')
                if attr.get('partial') or attr.get('truncated'): mask.append('bakta_partial_or_truncated')
                if not vs: mask.append('translation_not_checked'); mask.append('alignment_not_checked')
                elif any(v['cds_translation_verified']!='True' for v in vs): mask.append('cds_translation_unverified')
                if vs and any(v['alignment_unambiguous']!='True' for v in vs): mask.append('alignment_ambiguous_or_unavailable')
                w.writerow(dict(sample_id=sid,protein_id=pid,aa_sequence=protein,cds_sequence=nt,contig=a[0],start_1based=a[3],end_1based=a[4],strand=a[6],phase=a[7],gene_annotation=attr.get('gene',''),product=attr.get('product',''),dbxref=attr.get('Dbxref',''),gene_family='',family_status='unresolved',known_allele='',allele_status='unresolved',mapping_status=status,string_ids=';'.join(x['stringId'] for x in hs),mapping_details=json.dumps(hs,separators=(',',':'),ensure_ascii=False) if hs else '',variant_status='existing_node_comparison' if vs else 'not_computed',variant_nodes=';'.join(v['node'] for v in vs),reference_proteins=';'.join(v['reference_sample']+':'+v['reference_protein'] if v['reference_protein'] else '' for v in vs),variant_event_counts=';'.join(v['events'] for v in vs),cds_translation_verified=';'.join(v['cds_translation_verified'] for v in vs) if vs else 'unknown',alignment_unambiguous=';'.join(v['alignment_unambiguous'] for v in vs) if vs else 'unknown',quality_mask=';'.join(mask),assembly_decision=q['assembly_decision'],assembly_review_flags=q['assembly_review_flags']))
                counts[status]+=1; counts['proteins']+=1; counts['missing_cds']+=not bool(nt); counts['existing_variant_records']+=bool(vs)
        totals.update(counts)
        manifest.append({'sample_id':sid,**counts,'gff_cds_without_faa':len(extra),'output':str(out.resolve()),**{k+'_path':str(v) for k,v in paths.items()},**{k+'_sha256':v for k,v in hashes.items()},'selected_faa_path':str(selected),'selected_faa_sha256':sha(selected),'mapping_path':str(mapping),'mapping_sha256':sha(mapping)})
        if idx%50==0: print(f'{idx}/{len(cohort)} {totals["proteins"]} proteins',flush=True)
    names=sorted(set().union(*(r.keys() for r in manifest)))
    with (args.output/'manifest.tsv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=names,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(manifest)
    info={'samples':len(cohort),'counts':dict(totals),'qc_table':str(QC),'qc_sha256':sha(QC),'variant_provenance':str(VAR/'sequence_provenance.tsv'),'variant_provenance_sha256':sha(VAR/'sequence_provenance.tsv'),'variant_events':str(VAR/'variant_events.tsv'),'variant_events_sha256':sha(VAR/'variant_events.tsv'),'references':str(VAR/'references.json'),'references_sha256':sha(VAR/'references.json'),'scope':'provisional species/lineage eligible cohort; assembly QC not finalized','mapping':'existing HuyDD selected AMR/VF queries only, not an all-protein mapping','family_and_allele':'unresolved; Bakta gene annotation is not a validated family or allele','variant':'existing node-based comparisons only, not family reference; event table linked by sample_id/protein_id/node','copy_number':'one row per FAA protein; annotated copies do not measure plasmid copy number'}
    (args.output/'metadata.json').write_text(json.dumps(info,indent=2,ensure_ascii=False)+'\n')
    print(json.dumps(info,indent=2,ensure_ascii=False))
if __name__=='__main__': main()
