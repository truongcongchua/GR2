"""Read-only diagnosis of M6 train/validation predictions and inherited mapping."""
import argparse
import collections
import csv
import hashlib
import json
import math
import statistics
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
SOURCE = Path('/media/data3/users/huydd/API-1k6/datalocal')
PARTS = ('train','validation')


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path,rows,columns):
    with path.open('w') as f:
        w=csv.DictWriter(f,fieldnames=columns,delimiter='\t',lineterminator='\n')
        w.writeheader();w.writerows(rows)


def quantile(values,q):
    values=sorted(values)
    if not values:return None
    pos=(len(values)-1)*q;i=int(pos);f=pos-i
    return values[i]*(1-f)+values[min(i+1,len(values)-1)]*f


def valid_string(value):
    return value.strip() not in ('','NA','-')


def faa(path):
    result={};key=None;seq=[]
    def save():
        if key is not None:
            if key in result:raise ValueError('duplicate FASTA ID: '+key)
            result[key]=''.join(seq)
    with path.open() as f:
        for line in f:
            if line.startswith('>'):
                save();key=line[1:].split()[0];seq=[]
            elif line.strip():seq.append(line.strip())
    save();return result


def diagnostics_predictions(run,out):
    audit=json.loads((run/'data_audit.json').read_text())
    config=json.loads((run/'config.json').read_text())
    cohort={r['sample_id']:r for r in read(run/'cohort.tsv') if r['split'] in PARTS}
    allrows=[];summary=[];sample_flags=[]
    for seed in config['seeds']:
        seed_path=run/f'seed{seed}'
        expected=json.loads((seed_path/'results.json').read_text())['metrics']
        rows=[r for r in read(seed_path/'predictions.tsv') if r['split'] in PARTS]
        if len(rows)!=len(cohort) or {r['sample_id'] for r in rows}!=set(cohort):
            raise ValueError('prediction cohort mismatch')
        for r in rows:
            c=cohort[r['sample_id']]
            for key in ('split','observation_type','log2_lower','log2_upper'):
                if r[key]!=c[key]:raise ValueError('prediction/target mismatch')
            for key in ('mu','sigma','nll','log2_lower','log2_upper'):r[key]=float(r[key])
            if not all(math.isfinite(r[k]) for k in ('mu','sigma','nll')) or r['sigma']<=0:
                raise ValueError('nonfinite prediction')
            r['seed']=seed
            kind=r['observation_type'];mu=r['mu'];lo=r['log2_lower'];hi=r['log2_upper']
            r['exact_error']=mu-lo if kind=='exact' else ''
            # Positive margin means the prediction point satisfies the observation.
            r['bound_margin']=(hi-mu if kind=='left_censored' else mu-lo if kind=='right_censored'
                               else min(mu-lo,hi-mu) if kind=='interval_censored' else '')
            r['bound_violation']=max(-r['bound_margin'],0) if kind!='exact' else ''
            r['flag_mu_below_minus10']=int(mu < -10)
            r['flag_sigma_above_5']=int(r['sigma']>5)
            allrows.append(r)
        for part in PARTS:
            subset=[r for r in rows if r['split']==part]
            if len(subset)!=expected[part]['samples'] or abs(statistics.mean(r['nll'] for r in subset)-expected[part]['nll'])>1e-5:
                raise ValueError('recomputed NLL disagrees with saved metrics')
            for kind in ('exact','left_censored','right_censored','interval_censored'):
                group=[r for r in subset if r['observation_type']==kind]
                if not group:continue
                mu=[r['mu'] for r in group];sig=[r['sigma'] for r in group];loss=[r['nll'] for r in group]
                entry={'seed':seed,'split':part,'observation_type':kind,'n':len(group),
                    'mu_q05':quantile(mu,.05),'mu_median':statistics.median(mu),'mu_q95':quantile(mu,.95),
                    'sigma_q05':quantile(sig,.05),'sigma_median':statistics.median(sig),'sigma_q95':quantile(sig,.95),
                    'nll_mean':statistics.mean(loss),'mu_below_minus10_n':sum(r['flag_mu_below_minus10'] for r in group),
                    'sigma_above_5_n':sum(r['flag_sigma_above_5'] for r in group)}
                if kind=='exact':
                    err=[r['exact_error'] for r in group]
                    entry.update(mae=statistics.mean(abs(x) for x in err),rmse=math.sqrt(statistics.mean(x*x for x in err)),
                                 bias=statistics.mean(err),ea=statistics.mean(abs(x)<=1 for x in err))
                else:
                    entry.update(bound_agreement=statistics.mean(r['bound_violation']==0 for r in group),
                        mean_bound_violation=statistics.mean(r['bound_violation'] for r in group),
                        median_bound_margin=statistics.median(r['bound_margin'] for r in group))
                summary.append(entry)
    cols=['seed','split','sample_id','actual_mic_raw','observation_type','log2_lower','log2_upper','mu','sigma','nll',
          'exact_error','bound_margin','bound_violation','flag_mu_below_minus10','flag_sigma_above_5']
    write(out/'predictions_diagnostic.tsv',allrows,cols)
    cols2=['seed','split','observation_type','n','mu_q05','mu_median','mu_q95','sigma_q05','sigma_median','sigma_q95',
           'nll_mean','mae','rmse','bias','ea','bound_agreement','mean_bound_violation','median_bound_margin',
           'mu_below_minus10_n','sigma_above_5_n']
    write(out/'prediction_summary.tsv',summary,cols2)
    exact=sorted([r for r in allrows if r['observation_type']=='exact'],key=lambda r:abs(r['exact_error']),reverse=True)
    write(out/'exact_errors.tsv',exact,cols)
    extreme=sorted([r for r in allrows if r['flag_mu_below_minus10'] or r['flag_sigma_above_5']],key=lambda r:r['mu'])
    write(out/'extreme_predictions.tsv',extreme,cols)
    return allrows,summary,cohort,config,audit


def coverage(cohort,run,out):
    prov={r['sample_id']:r for r in read(run/'graph_provenance.tsv')}
    sample_rows=[];hits_out=[];unmapped_out=[];multiple_out=[];issues=[];hash_errors=[];hash_checked=0
    for i,(sid,c) in enumerate(sorted(cohort.items())):
        merge=SOURCE/'all_faa_merge_amr+abricate'/sid
        mapping=SOURCE/'all_mapping_stringproteinid_amr_virulence'/sid
        network=SOURCE/'all_networkstringproteinid_amr_virulence'/sid
        paths={'hits':merge/f'{sid}_mapping.txt','proteins':merge/f'{sid}_proteins.txt',
               'faa':merge/f'{sid}_amr_virulence_for_string.faa',
               'string_map':mapping/f'{sid}_string_mapping_local.tsv',
               'nodes':network/f'{sid}_nodes.tsv','network':network/f'{sid}_network.tsv'}
        missing=[str(p) for p in paths.values() if not p.exists()]
        if missing:
            issues.append({'sample_id':sid,'issue':'missing_files','detail':';'.join(missing)});continue
        for key,field in [('faa','sequence_source_sha256'),('nodes','nodes_sha256'),('network','network_sha256')]:
            actual=digest(paths[key]);hash_checked+=1
            if actual!=prov[sid][field]:hash_errors.append({'sample_id':sid,'file':str(paths[key]),'expected':prov[sid][field],'actual':actual})
        hits=read(paths['hits']);proteins=read(paths['proteins']);seqs=faa(paths['faa'])
        mappings=read(paths['string_map']);nodes=read(paths['nodes']);edges=read(paths['network'])
        if len({x['protein_id'] for x in proteins})!=len(proteins):
            issues.append({'sample_id':sid,'issue':'duplicate_protein_rows','detail':str(len(proteins))})
        if len({x['queryItem'] for x in mappings})!=len(mappings):
            issues.append({'sample_id':sid,'issue':'duplicate_query_rows','detail':str(len(mappings))})
        protein_ids={r['protein_id'] for r in proteins};mapped_rows=[r for r in mappings if valid_string(r['stringId'])]
        query_ids={r['queryItem'] for r in mappings};mapped_ids={r['queryItem'] for r in mapped_rows}
        node_ids={r['stringId'] for r in nodes};mapped_nodes={r['stringId'] for r in mapped_rows}
        if len(node_ids)!=len(nodes) or mapped_nodes!=node_ids:
            issues.append({'sample_id':sid,'issue':'mapping_node_set_mismatch','detail':f'mapped={len(mapped_nodes)} nodes={len(node_ids)}'})
        if query_ids!=set(seqs) or protein_ids!=set(seqs):
            issues.append({'sample_id':sid,'issue':'protein_query_faa_set_mismatch',
                'detail':f'proteins={len(protein_ids)} faa={len(seqs)} queries={len(query_ids)}'})
        used={r['protein1'] for r in edges}|{r['protein2'] for r in edges}
        if not used.issubset(node_ids):issues.append({'sample_id':sid,'issue':'edge_node_mismatch','detail':str(len(used-node_ids))})
        categories=collections.Counter((r['category'],r['status']) for r in hits)
        matched={r['protein_id'] for r in hits if r['status']=='matched' and r['protein_id']}
        for h in hits:
            hits_out.append({'sample_id':sid,'split':c['split'],'category':h['category'],'gene':h['gene'],
                'status':h['status'],'protein_id':h['protein_id'],'contig':h['original_contig'],
                'start':h['start'],'end':h['end'],'identity':h['identity'],'coverage':h['coverage']})
        mapping_by_protein={r['queryItem']:r for r in mappings}
        annotations={r['protein_id']:r for r in proteins}
        for protein in sorted(set(seqs)-mapped_ids):
            ann=annotations.get(protein,{})
            genes=sorted({h['gene'] for h in hits if h['protein_id']==protein and h['gene']})
            reason='string_no_hit' if protein in mapping_by_protein else 'no_query_row'
            unmapped_out.append({'sample_id':sid,'split':c['split'],'protein_id':protein,
                'category':ann.get('category',''),'genes':';'.join(genes),
                'description':ann.get('description',''),'reason':reason})
        for n in nodes:
            ids=n['bakta_protein_ids'].split(';') if n['bakta_protein_ids'] else []
            if len(ids)!=int(n['num_bakta_proteins']):issues.append({'sample_id':sid,'issue':'node_protein_count_mismatch','detail':n['stringId']})
            if len(ids)>1:
                multiple_out.append({'sample_id':sid,'split':c['split'],'string_id':n['stringId'],
                    'protein_count':len(ids),'protein_ids':';'.join(ids),'preferred_name':n['preferredName']})
        sample_rows.append({'sample_id':sid,'split':c['split'],
            'amr_hits':sum(r['category']=='AMR' for r in hits),'vf_hits':sum(r['category']=='VIRULENCE' for r in hits),
            'hits_total':len(hits),'hits_matched_cds':sum(r['status']=='matched' for r in hits),
            'hit_proteins_unique':len(matched),'protein_rows':len(protein_ids),'faa_proteins':len(seqs),
            'string_queries':len(query_ids),'string_mapped_proteins':len(mapped_ids),
            'string_unmapped_proteins':len(set(seqs)-mapped_ids),'string_nodes':len(node_ids),
            'many_to_one_nodes':sum(int(n['num_bakta_proteins'])>1 for n in nodes),
            'unique_edges':len(edges),'isolated_nodes':len(node_ids-used)})
        if (i+1)%300==0:print('Coverage',i+1,'/',len(cohort),flush=True)
    cols=['sample_id','split','amr_hits','vf_hits','hits_total','hits_matched_cds','hit_proteins_unique','protein_rows',
          'faa_proteins','string_queries','string_mapped_proteins','string_unmapped_proteins','string_nodes','many_to_one_nodes','unique_edges','isolated_nodes']
    write(out/'mapping_by_sample.tsv',sample_rows,cols)
    write(out/'hit_to_cds.tsv',hits_out,['sample_id','split','category','gene','status','protein_id','contig','start','end','identity','coverage'])
    write(out/'unmapped_proteins.tsv',unmapped_out,['sample_id','split','protein_id','category','genes','description','reason'])
    write(out/'many_to_one_nodes.tsv',multiple_out,['sample_id','split','string_id','protein_count','protein_ids','preferred_name'])
    write(out/'mapping_issues.tsv',issues,['sample_id','issue','detail'])
    write(out/'source_hash_mismatches.tsv',hash_errors,['sample_id','file','expected','actual'])
    status=collections.Counter((r['category'],r['status']) for r in hits_out)
    hit_status=[{'category':a,'status':b,'hits':n} for (a,b),n in sorted(status.items())]
    write(out/'hit_status_summary.tsv',hit_status,['category','status','hits'])
    unmatched=collections.Counter((r['category'],r['gene'],r['status']) for r in hits_out if r['status']!='matched')
    write(out/'unmatched_hits_summary.tsv',[{'category':a,'gene':b,'status':c,'hits':n} for (a,b,c),n in unmatched.most_common()],['category','gene','status','hits'])
    nonmapped=collections.Counter((r['category'],r['genes']) for r in unmapped_out)
    write(out/'unmapped_gene_summary.tsv',[{'category':a,'gene_symbols':b,'protein_occurrences':n} for (a,b),n in nonmapped.most_common()],['category','gene_symbols','protein_occurrences'])
    return sample_rows,hit_status,issues,hash_errors,hash_checked


def plots(rows,samples,out):
    # Each panel uses seed 42 to avoid treating the same isolate as 3 independent observations.
    rows=[r for r in rows if r['seed']==42]
    fig,axes=plt.subplots(2,2,figsize=(13,9),layout='constrained')
    groups=[(p,k) for p in PARTS for k in ('exact','left_censored','right_censored')]
    labels=[p[:3]+'\n'+{'exact':'exact','left_censored':'≤','right_censored':'>'}[k] for p,k in groups]
    for ax,field in [(axes[0,0],'mu'),(axes[0,1],'sigma')]:
        vals=[[r[field] for r in rows if r['split']==p and r['observation_type']==k] for p,k in groups]
        ax.boxplot(vals,tick_labels=labels,showfliers=False);ax.set_title(field+' theo tập và loại MIC');ax.set_ylabel('log2 MIC' if field=='mu' else 'sigma log2 MIC')
    for part,color in [('train','tab:blue'),('validation','tab:orange')]:
        r=[r for r in rows if r['split']==part and r['observation_type']=='exact']
        axes[1,0].scatter([x['log2_lower'] for x in r],[x['mu'] for x in r],label=part,alpha=.5,s=20,color=color)
    axes[1,0].set_xlabel('MIC exact (log2)');axes[1,0].set_ylabel('mu dự đoán (log2)');axes[1,0].set_title('Các nhãn exact');axes[1,0].legend()
    lims=[min(*axes[1,0].get_xlim(),*axes[1,0].get_ylim()),max(*axes[1,0].get_xlim(),*axes[1,0].get_ylim())]
    axes[1,0].plot(lims,lims,'k--',lw=1)
    for part,color in [('train','tab:blue'),('validation','tab:orange')]:
        rs=[r for r in samples if r['split']==part and r['string_queries']]
        axes[1,1].hist([r['string_mapped_proteins']/r['string_queries'] for r in rs],bins=20,range=(0,1),alpha=.55,label=part,color=color)
    axes[1,1].set_title('Tỷ lệ query protein được mapping STRING chấp nhận');axes[1,1].set_xlabel('Protein map / protein được query');axes[1,1].set_ylabel('Số mẫu');axes[1,1].legend()
    fig.suptitle('M6 không ESM — chẩn đoán train/validation, seed 42');fig.savefig(out/'diagnostic.png',dpi=160);plt.close(fig)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--run',type=Path,default=ROOT/'baselines/m6_composition_seed42_44')
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args();args.output.mkdir(parents=True,exist_ok=False)
    rows,summary,cohort,config,audit=diagnostics_predictions(args.run,args.output)
    samples,status,issues,mismatches,checked=coverage(cohort,args.run,args.output)
    plots(rows,samples,args.output)
    metadata={'run':str(args.run),'scope':'train and validation only; seed 42 plotted; all seeds in tables',
        'inputs':{'cohort_sha256':digest(args.run/'cohort.tsv'),'audit_sha256':digest(args.run/'data_audit.json'),
                  'predictions_sha256':{str(s):digest(args.run/f'seed{s}/predictions.tsv') for s in config['seeds']}},
        'mapping_source_limit':'hit and STRING mapping tables have no recorded training-time hashes; current copies only',
        'source_files_checked':checked,'source_hash_mismatches':len(mismatches),'samples_with_mapping_issues':len(set(r['sample_id'] for r in issues)),
        'flags':'mu < -10 and sigma > 5 are exploratory diagnostic thresholds, not biological cutoffs',
        'seed_counts':'seeds repeat the same isolates and are not independent samples',
        'note':'gene presence is not gene expression; STRING mapping indicates homology, not direct interaction or causal evidence'}
    (args.output/'metadata.json').write_text(json.dumps(metadata,indent=2)+'\n')
    print(json.dumps(metadata,indent=2),flush=True)


if __name__=='__main__':main()
