#!/usr/bin/env python3
"""Link AMRFinder calls to Bakta CDS only with unique exact contig sequence and coordinates."""
import argparse,collections,csv,hashlib,json
from pathlib import Path
from build_inventory import BAKTA,HUY,QC,fasta,gff,rows,sha
ROOT=Path(__file__).resolve().parent
RAW=Path('/media/data3/users/nguyendp/raw_data')
parser=argparse.ArgumentParser(); parser.add_argument('--offset',type=int,default=0); parser.add_argument('--limit',type=int); parser.add_argument('--output',type=Path,required=True); args=parser.parse_args()
out=args.output; out.mkdir(exist_ok=False); target=out/'amrfinder_exact_links.tsv'
cohort=[r for r in rows(QC) if r['genome_eligible']=='true'][args.offset:args.offset+args.limit if args.limit else None]
counts=collections.Counter(); sources=[]
fields=['sample_id','protein_id','raw_contig','bakta_contig','start_1based','end_1based','strand','element_symbol','element_name','type','subtype','method','reference_accession','reference_name','hmm_accession','hmm_description','reference_coverage_pct','reference_identity_pct','coordinate_match']
with target.open('x',newline='') as f:
    w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader()
    for i,q in enumerate(cohort,1):
        sid=q['sample_id']; raw=RAW/f'{sid}.fna'; bf=BAKTA/sid/f'{sid}.fna'; gf=BAKTA/sid/f'{sid}.gff3'; af=HUY/'all_amrfinder'/f'{sid}_amr.txt'
        if not all(p.is_file() for p in (raw,bf,gf,af)): counts['missing_source_sample']+=1; continue
        orig=fasta(raw); bakta=fasta(bf); byseq=collections.defaultdict(list)
        for k,s in bakta.items(): byseq[hashlib.sha256(s.encode()).digest()].append(k)
        contigs={k:byseq[hashlib.sha256(s.encode()).digest()] for k,s in orig.items()}
        features,_=gff(gf); dna=fasta(BAKTA/sid/f'{sid}.ffn'); coords=collections.defaultdict(list)
        for pid,(a,_) in features.items(): coords[(a[0],a[3],a[4],a[6])].append(pid)
        for r in rows(af):
            counts['amr_calls']+=1; names=contigs.get(r['Contig id'],[])
            if len(names)!=1: counts['ambiguous_or_missing_contig']+=1; continue
            candidates=coords.get((names[0],r['Start'],r['Stop'],r['Strand']),[])
            match='exact_cds'
            if not candidates:
                start=int(r['Start']); end=int(r['Stop']); strand=r['Strand']
                key=(names[0],str(start if strand=='+' else start-3),str(end+3 if strand=='+' else end),strand)
                candidates=[p for p in coords.get(key,[]) if dna.get(p,'')[-3:] in {'TAA','TAG','TGA'}]
                match='cds_excluding_stop_codon'
            if len(candidates)!=1: counts['no_unique_exact_cds']+=1; continue
            w.writerow(dict(sample_id=sid,protein_id=candidates[0],raw_contig=r['Contig id'],bakta_contig=names[0],start_1based=r['Start'],end_1based=r['Stop'],strand=r['Strand'],element_symbol=r['Element symbol'],element_name=r['Element name'],type=r['Type'],subtype=r['Subtype'],method=r['Method'],reference_accession=r['Closest reference accession'],reference_name=r['Closest reference name'],hmm_accession=r['HMM accession'],hmm_description=r['HMM description'],reference_coverage_pct=r['% Coverage of reference'],reference_identity_pct=r['% Identity to reference'],coordinate_match=match))
            counts['linked_calls']+=1
        sources.append({'sample_id':sid,'raw_fna_sha256':sha(raw),'bakta_fna_sha256':sha(bf),'amrfinder_sha256':sha(af),'raw_fna':str(raw),'bakta_fna':str(bf),'amrfinder':str(af)})
        if (i+1)%200==0: print(i+1,dict(counts),flush=True)
with (out/'amrfinder_link_sources.tsv').open('x',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(sources[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(sources)
(out/'amrfinder_link_metadata.json').write_text(json.dumps({'counts':counts,'policy':'identical whole-contig sequence, unique target contig, exact CDS coordinates or CDS excluding verified stop codon and same strand; unlinked calls are not negative','qc_sha256':sha(QC)},indent=2)+'\n')
