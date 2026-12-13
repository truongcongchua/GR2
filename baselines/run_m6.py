"""M6 inherited-data baseline: symmetric isolate-conditioned gates on STRING."""
import argparse
import csv
import hashlib
import json
import math
import random
import sys
import time
from pathlib import Path

import torch
from torch import nn

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'mic_gnn/graph_model'))
from mic_loss import normal_mic_nll

SOURCE = Path('/media/data3/users/huydd/API-1k6/datalocal')
CHANNELS = ['combined_score','experimental','database','textmining',
            'coexpression','neighborhood','fusion','cooccurence']
AMINO_ACIDS = 'ACDEFGHIKLMNPQRSTVWY'
SEQUENCE_FEATURES = ['fraction_'+aa for aa in AMINO_ACIDS]+['log1p_length','unknown_fraction']


def read_faa(path):
    proteins = {}; name = None; sequence = []
    def save():
        if name is not None:
            if name in proteins: raise ValueError('duplicate FASTA protein: '+name)
            proteins[name] = ''.join(sequence).upper().rstrip('*')
    with Path(path).open() as f:
        for line in f:
            if line.startswith('>'):
                save(); name = line[1:].split()[0]; sequence = []
            elif line.strip():
                if name is None: raise ValueError('sequence before FASTA header')
                sequence.append(line.strip())
    save()
    return proteins


def sequence_features(sequence):
    if not sequence: raise ValueError('empty protein sequence')
    length = len(sequence)
    return torch.tensor([sequence.count(aa)/length for aa in AMINO_ACIDS]+
                        [math.log1p(length),sum(aa not in AMINO_ACIDS for aa in sequence)/length])


def read(path, delimiter='\t'):
    with Path(path).open() as f:
        return list(csv.DictReader(f, delimiter=delimiter))


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def pack(graphs, device):
    xs, ids, edges, scores, membership, vectors = [], [], [], [], [], []
    offset = 0
    for i,g in enumerate(graphs):
        xs.append(g['x']); ids.append(g['ids'])
        edges.append(g['edge_index']+offset); scores.append(g['scores'])
        membership.append(torch.full((len(g['x']),),i,dtype=torch.long))
        vectors.append(g['vector']); offset += len(g['x'])
    batch = (torch.cat(xs).to(device), torch.cat(ids).to(device),
            torch.cat(edges,1).to(device), torch.cat(scores).to(device),
            torch.cat(membership).to(device), torch.stack(vectors).to(device))
    if 'event_ids' in graphs[0]:
        ev_ids=[];ev_nodes=[];ev_desc=[];offset=0
        for g in graphs:
            ev_ids.append(g['event_ids']);ev_nodes.append(g['event_nodes']+offset)
            ev_desc.append(g['event_desc']);offset+=len(g['x'])
        batch += (torch.cat(ev_ids).to(device),torch.cat(ev_nodes).to(device),torch.cat(ev_desc).to(device))
    return batch


class GatedLayer(nn.Module):
    def __init__(self, width):
        super().__init__()
        self.gate = nn.Sequential(nn.Linear(width*2+8,32),nn.ReLU(),nn.Linear(32,1))
        self.message = nn.Linear(width,width,bias=False)
        self.update = nn.Linear(width*2,width)
        self.norm = nn.LayerNorm(width)

    def weights(self,h,edges,scores):
        u,v = edges
        # Symmetric endpoint features: both orientations have the same gate.
        gate = self.gate(torch.cat((h[u]+h[v],(h[u]-h[v]).abs(),scores),1)).squeeze(1).sigmoid()
        return scores[:,0]*gate

    def forward(self,h,edges,scores):
        u,v = edges
        weights = self.weights(h,edges,scores)
        agg = torch.zeros_like(h)
        agg.index_add_(0,v,self.message(h[u])*weights[:,None])
        degree = h.new_zeros(len(h))
        degree.index_add_(0,v,scores[:,0])
        # Fixed-confidence denominator preserves gate magnitude (also degree-one nodes).
        agg = agg/degree.clamp_min(1)[:,None]
        return self.norm(h+torch.relu(self.update(torch.cat((h,agg),1))))


class M6(nn.Module):
    def __init__(self,nodes,features,width=64,node_dim=320,event_vocab_size=0,event_descriptor_dim=0,graph_mode='gated'):
        super().__init__()
        if graph_mode not in ('gated', 'no_edges'): raise ValueError('invalid graph mode')
        self.graph_mode = graph_mode
        self.node_id = nn.Embedding(nodes,8,padding_idx=0)
        self.event_embedding = nn.Embedding(event_vocab_size,32,padding_idx=0) if event_vocab_size else None
        self.event_encoder = nn.Sequential(nn.Linear(event_descriptor_dim,32),nn.ReLU()) if event_vocab_size else None
        self.encoder = nn.Sequential(nn.Linear(node_dim+8+(32 if event_vocab_size else 0),width),nn.ReLU())
        self.layers = nn.ModuleList([GatedLayer(width) for _ in range(2)])
        self.empty = nn.Parameter(torch.zeros(width))
        self.aux = nn.Sequential(nn.Linear(features,32),nn.ReLU())
        self.head = nn.Sequential(nn.Linear(width+32,32),nn.ReLU(),nn.Dropout(.2),nn.Linear(32,2))

    def forward(self,batch):
        x,ids,edges,scores,membership,vectors = batch[:6]
        if self.graph_mode == 'no_edges':
            edges, scores = edges[:, :0], scores[:0]
        inputs=[x,self.node_id(ids)]
        if self.event_embedding is not None:
            event_ids,event_nodes,event_desc=batch[6:]
            pooled_events=x.new_zeros((len(x),32))
            encoded=self.event_embedding(event_ids)+self.event_encoder(event_desc)
            pooled_events.index_add_(0,event_nodes,encoded)
            count=torch.bincount(event_nodes,minlength=len(x)).clamp_min(1).sqrt()
            inputs.append(pooled_events/count[:,None])
        h = self.encoder(torch.cat(inputs,1))
        for layer in self.layers:
            h = layer(h,edges,scores)
        pooled = h.new_zeros((len(vectors),h.shape[1]))
        pooled.index_add_(0,membership,h)
        counts = torch.bincount(membership,minlength=len(vectors))
        pooled = pooled/counts.clamp_min(1)[:,None]
        pooled = torch.where(counts[:,None]>0,pooled,self.empty[None,:])
        pred = self.head(torch.cat((pooled,self.aux(vectors)),1))
        return pred[:,0],torch.nn.functional.softplus(pred[:,1])+.1


def prepare(output,split_path,node_features='composition'):
    manifest = ROOT/'mic_gnn/data/manifests/sample_manifest.tsv'
    target_path = ROOT/'mic_gnn/data/targets/mic_targets.tsv'
    eligible = {r['sample_id'] for r in read(manifest) if r['genome_eligible']=='true'}
    split_rows = read(split_path)
    if len({r['sample_id'] for r in split_rows}) != len(split_rows):
        raise ValueError('duplicate sample in split')
    splits = {r['sample_id']:r['split'] for r in split_rows if r['sample_id'] in eligible}
    if not eligible.issubset(splits):
        raise ValueError('split missing eligible genomes')
    group_parts = {}
    for r in split_rows:
        group_parts.setdefault(r['group_id'],set()).add(r['split'])
    if any(len(v)>1 for v in group_parts.values()):
        raise ValueError('group leakage in supplied split')
    rows = [r for r in read(target_path) if r['sample_id'] in eligible
            and r['antibiotic_id']=='meropenem' and r['eligible_mic']=='true'
            and r['pre_qc_target_eligible']=='true']
    if len({r['sample_id'] for r in rows}) != len(rows):
        raise ValueError('duplicate meropenem target')
    if set(splits.values()) != {'train','validation','test'}:
        raise ValueError('unexpected split labels')
    ids = sorted(r['sample_id'] for r in rows)
    train = [s for s in ids if splits[s]=='train']
    by_id = {r['sample_id']:r for r in rows}
    kinds = {'exact':0,'left_censored':1,'right_censored':2,'interval_censored':3}
    targets = {s:(kinds[by_id[s]['observation_type']],float(by_id[s]['log2_lower']),
                  float(by_id[s]['log2_upper'])) for s in ids}
    hashes = {str(p):sha(p) for p in (manifest,target_path,split_path)}
    # Existing matrices supply the same auxiliary genotype information for future controls.
    vectors = {s:[] for s in ids}; features = []
    matrix_paths = [SOURCE.parents[1]/'amrfinder_result_rawdata/result-csv/result.csv',
                    SOURCE.parents[1]/'vilurence_result_rawdata/result-csv/virulence_matrix.csv']
    for prefix,path in zip(('AMR','VF'),matrix_paths):
        matrix = read(path,','); key = next(iter(matrix[0])); lookup = {r[key]:r for r in matrix}
        if len(lookup)!=len(matrix) or not set(ids).issubset(lookup):
            raise ValueError('missing/duplicate genotype row')
        cols = [c for c in matrix[0] if c!=key and any(float(lookup[s][c])>0 for s in train)]
        features.extend(prefix+':'+c for c in cols)
        for s in ids:
            values = [float(lookup[s][c]) for c in cols]
            if any(v not in (0,1) for v in values): raise ValueError('nonbinary presence')
            vectors[s].extend(values)
        hashes[str(path)] = sha(path)
    raw = {}; vocab = set(); provenance = []
    for i,s in enumerate(ids):
        ep = SOURCE/'all_esm2_t6_8M_amr_virulence'/s/f'{s}_esm2_node_embeddings.pt'
        np = SOURCE/'all_networkstringproteinid_amr_virulence'/s/f'{s}_network.tsv'
        node_path = SOURCE/'all_networkstringproteinid_amr_virulence'/s/f'{s}_nodes.tsv'
        node_rows = read(node_path)
        names = [r['stringId'] for r in node_rows]
        if len(set(names))!=len(names): raise ValueError('duplicate node: '+s)
        if node_features=='esm':
            payload = torch.load(ep,map_location='cpu',weights_only=True)
            if payload['sample']!=s or payload['model']!='esm2_t6_8M_UR50D' or set(names)!=set(payload['node_embeddings']):
                raise ValueError('embedding metadata/node mismatch: '+s)
            x = torch.stack([payload['node_embeddings'][n].float() for n in names]) if names else torch.empty(0,320)
            feature_source = ep
        else:
            feature_source = SOURCE/'all_faa_merge_amr+abricate'/s/f'{s}_amr_virulence_for_string.faa'
            proteins = read_faa(feature_source)
            node_vectors = []
            for r in node_rows:
                protein_ids = r['bakta_protein_ids'].split(';')
                if len(protein_ids)!=int(r['num_bakta_proteins']) or len(set(protein_ids))!=len(protein_ids):
                    raise ValueError('protein mapping count mismatch: '+s)
                node_vectors.append(torch.stack([sequence_features(proteins[p]) for p in protein_ids]).mean(0))
            x = torch.stack(node_vectors) if node_vectors else torch.empty(0,len(SEQUENCE_FEATURES))
        node_dim = 320 if node_features=='esm' else len(SEQUENCE_FEATURES)
        if x.shape!=(len(names),node_dim) or not torch.isfinite(x).all():
            raise ValueError('invalid node features: '+s)
        index = {n:j for j,n in enumerate(names)}; edge_pairs = []; scores = []; seen = set()
        for r in read(np):
            u,v = index[r['protein1']],index[r['protein2']]
            if u==v: continue
            pair = tuple(sorted((u,v)))
            if pair in seen: raise ValueError('duplicate undirected interaction: '+s)
            seen.add(pair)
            score = [float(r[c])/1000 for c in CHANNELS]
            if any(not math.isfinite(v) or v<0 or v>1 for v in score):
                raise ValueError('invalid edge scores')
            edge_pairs.extend([(u,v),(v,u)]); scores.extend([score,score])
        raw[s] = {'x':x,'names':names,
                  'edge_index':torch.tensor(edge_pairs,dtype=torch.long).reshape(-1,2).T.contiguous(),
                  'scores':torch.tensor(scores,dtype=torch.float32).reshape(-1,8),
                  'vector':torch.tensor(vectors[s])}
        if splits[s]=='train': vocab.update(names)
        provenance.append({'sample_id':s,'nodes':len(names),'undirected_edges':len(seen),
            'sequence_feature_source':str(feature_source),
            'sequence_source_sha256':sha(feature_source),'network_sha256':sha(np),'nodes_sha256':sha(node_path)})
        if (i+1)%200==0: print('Loaded graphs',i+1,'/',len(ids),flush=True)
    # Train-only node ID vocabulary and normalization, reused for all seeds and held-out data.
    node_vocab = {n:i+1 for i,n in enumerate(sorted(vocab))}
    train_x = torch.cat([raw[s]['x'] for s in train])
    mean = train_x.mean(0); std = train_x.std(0,unbiased=False).clamp_min(1e-6)
    for s,g in raw.items():
        g['ids'] = torch.tensor([node_vocab.get(n,0) for n in g['names']],dtype=torch.long)
        g['x'] = (g['x']-mean)/std
    lineage_path = ROOT/'mic_gnn/genome_processing/lineage_mlst/lineage_grouping_policy.tsv'
    lineages = {r['sample_id']:r['lineage_group_id'] for r in read(lineage_path)}
    hashes[str(lineage_path)] = sha(lineage_path)
    st_parts = {}
    for s in ids:
        st = lineages.get(s,'unknown')
        if st and st!='unknown': st_parts.setdefault(st,set()).add(splits[s])
    overlap = sorted(st for st,parts in st_parts.items() if len(parts)>1)
    summary = {'samples':len(ids),'missing_meropenem':sorted(eligible-set(ids)),
        'split_counts':{p:sum(splits[s]==p for s in ids) for p in ('train','validation','test')},
        'observation_counts':{p:{k:sum(splits[s]==p and by_id[s]['observation_type']==k for s in ids)
                               for k in kinds} for p in ('train','validation','test')},
        'lineages_crossing_splits':overlap,'unseen_lineage_evaluation':not bool(overlap),
        'source_hashes':hashes,'features':features,'node_vocabulary':node_vocab,
        'edge_channels':CHANNELS,'node_feature_type':node_features,'node_dim':node_dim,
        'node_feature_names':SEQUENCE_FEATURES if node_features=='composition' else ['ESM_'+str(i) for i in range(320)],
        'status':'inherited_data_exploratory_not_full_SNP_variant_aware_M6'}
    (output/'data_audit.json').write_text(json.dumps(summary,indent=2)+'\n')
    with (output/'graph_provenance.tsv').open('w') as f:
        writer = csv.DictWriter(f,fieldnames=list(provenance[0]),delimiter='\t',lineterminator='\n')
        writer.writeheader(); writer.writerows(provenance)
    with (output/'cohort.tsv').open('w') as f:
        f.write('sample_id\tsplit\tlineage\tobservation_type\tlog2_lower\tlog2_upper\n')
        for s in ids:
            r = by_id[s]
            f.write('\t'.join([s,splits[s],lineages.get(s,''),r['observation_type'],r['log2_lower'],r['log2_upper']])+'\n')
    torch.save({'graphs':raw,'targets':targets,'splits':splits,'rows':by_id,
                'mean':mean,'std':std,'audit':summary},output/'inputs.pt')
    return raw,targets,splits,by_id,summary,mean,std


def metrics(rows,mu,sigma,nll):
    kind = torch.tensor([r[0] for r in rows]); lower = torch.tensor([r[1] for r in rows]); upper = torch.tensor([r[2] for r in rows])
    exact = kind==0; censored = ~exact; errors = mu[exact]-lower[exact]
    violation = torch.where(kind==1,(mu-upper).clamp_min(0),
                torch.where(kind==2,(lower-mu).clamp_min(0),
                torch.where(kind==3,torch.maximum(lower-mu,mu-upper).clamp_min(0),torch.zeros_like(mu))))
    return {'samples':len(rows),'nll':nll.mean().item(),'exact_samples':int(exact.sum()),
        'exact_mae_log2':errors.abs().mean().item() if errors.numel() else None,
        'exact_rmse_log2':errors.square().mean().sqrt().item() if errors.numel() else None,
        'exact_EA':(errors.abs()<=1).float().mean().item() if errors.numel() else None,
        'censored_bound_agreement':(violation[censored]==0).float().mean().item() if censored.any() else None,
        'censored_mean_bound_violation_log2':violation[censored].mean().item() if censored.any() else None,
        'nll_by_kind':{str(k):nll[kind==k].mean().item() for k in kind.unique().tolist()}}


def train(args,data,seed):
    graphs,targets,splits,rows,audit,mean,std = data
    torch.manual_seed(seed); random.seed(seed)
    out = args.output/f'seed{seed}'; out.mkdir()
    event_vocab_size=len(audit.get('event_vocabulary',{}))+1 if 'event_vocabulary' in audit else 0
    event_descriptor_dim=audit.get('event_descriptor_dim',0)
    graph_mode = getattr(args, 'graph_mode', 'gated')
    model = M6(len(audit['node_vocabulary'])+1,len(audit['features']),args.width,audit['node_dim'],event_vocab_size,event_descriptor_dim,graph_mode).to(args.device)
    eval_parts=('train','validation') if getattr(args,'train_validation_only',False) else ('train','validation','test')
    parts = {p:sorted(s for s in graphs if splits[s]==p) for p in eval_parts}
    exact_train = [targets[s][1] for s in parts['train'] if targets[s][0]==0]
    with torch.no_grad():
        model.head[-1].bias.copy_(torch.tensor([sum(exact_train)/len(exact_train) if exact_train else 0.,2.]))
    optimizer = torch.optim.AdamW(model.parameters(),lr=args.lr,weight_decay=1e-4)
    def forward(samples):
        mu,sigma = model(pack([graphs[s] for s in samples],args.device))
        kind = torch.tensor([targets[s][0] for s in samples],device=args.device)
        lower = torch.tensor([targets[s][1] for s in samples],device=args.device)
        upper = torch.tensor([targets[s][2] for s in samples],device=args.device)
        return mu,sigma,normal_mic_nll(mu,sigma,kind,lower,upper)
    def evaluate(samples):
        model.eval(); values = []
        with torch.no_grad():
            for j in range(0,len(samples),args.batch_size):
                values.append(tuple(v.cpu() for v in forward(samples[j:j+args.batch_size])))
        return tuple(torch.cat([v[i] for v in values]) for i in range(3))
    best = float('inf'); best_epoch = 0; start = time.monotonic()
    with (out/'history.tsv').open('w') as f:
        f.write('epoch\ttrain_nll\tvalidation_nll\n')
        for epoch in range(1,args.epochs+1):
            model.train(); samples = parts['train'].copy(); random.shuffle(samples); total = 0.
            for j in range(0,len(samples),args.batch_size):
                batch = samples[j:j+args.batch_size]; optimizer.zero_grad()
                _,_,losses = forward(batch); loss = losses.mean()
                if not torch.isfinite(loss): raise ValueError('nonfinite loss')
                loss.backward(); nn.utils.clip_grad_norm_(model.parameters(),5,error_if_nonfinite=True)
                optimizer.step(); total += loss.item()*len(batch)
            _,_,losses = evaluate(parts['validation']); val = losses.mean().item()
            if not math.isfinite(val): raise ValueError('nonfinite validation NLL')
            f.write(f'{epoch}\t{total/len(samples)}\t{val}\n'); f.flush()
            if val<best:
                best,best_epoch = val,epoch
                torch.save({'state_dict':model.state_dict(),'seed':seed,'epoch':epoch,
                    'width':args.width,'node_dim':audit['node_dim'],'node_feature_type':audit['node_feature_type'],
                    'node_feature_names':audit['node_feature_names'],'node_vocabulary':audit['node_vocabulary'],
                    'event_vocabulary':audit.get('event_vocabulary',{}),'event_descriptor_dim':event_descriptor_dim,
                    'reference_sha256':audit.get('reference_sha256',''),
                    'features':audit['features'],'mean':mean,'std':std,
                    'architecture':('symmetric gated residual MPNN' if graph_mode == 'gated' else 'edge-free residual node network')+', 2 layers, mean pooling, auxiliary genotype',
                    'graph_mode':graph_mode},out/'best.pt')
            if epoch%10==0: print('seed',seed,'epoch',epoch,'validation NLL',round(val,4),flush=True)
            if epoch-best_epoch>=args.patience: break
    checkpoint = torch.load(out/'best.pt',map_location=args.device,weights_only=True)
    model.load_state_dict(checkpoint['state_dict'])
    result = {'best_epoch':best_epoch,'epochs_run':epoch,'parameters':sum(p.numel() for p in model.parameters()),
              'seconds':time.monotonic()-start,'metrics':{}}
    with (out/'predictions.tsv').open('w') as f:
        w = csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(['sample_id','split','actual_mic_raw','observation_type','log2_lower','log2_upper','mu','sigma','nll'])
        for part,samples in parts.items():
            mu,sigma,nll = evaluate(samples)
            result['metrics'][part] = metrics([targets[s] for s in samples],mu,sigma,nll)
            for s,m,scale,n in zip(samples,mu,sigma,nll):
                r = rows[s]
                w.writerow([s,part,r['actual_mic_raw'],r['observation_type'],r['log2_lower'],r['log2_upper'],m.item(),scale.item(),n.item()])
    # Fresh model reload must reproduce held-out predictions.
    model2 = M6(len(audit['node_vocabulary'])+1,len(audit['features']),args.width,audit['node_dim'],event_vocab_size,event_descriptor_dim,graph_mode).to(args.device)
    model2.load_state_dict(checkpoint['state_dict']); model2.eval()
    with torch.no_grad():
        batch = pack([graphs[s] for s in parts['validation'][:8]],args.device)
        for a,b in zip(model(batch),model2(batch)):
            torch.testing.assert_close(a,b)
    result['reload_prediction_check'] = True
    (out/'results.json').write_text(json.dumps(result,indent=2)+'\n')
    print('Completed seed',seed,json.dumps(result['metrics']['validation']),flush=True)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--split',type=Path,default=ROOT/'mic_gnn/data/splits/exploratory_species_qc_seed42/genome_splits.tsv')
    parser.add_argument('--epochs',type=int,default=120)
    parser.add_argument('--patience',type=int,default=20)
    parser.add_argument('--seeds',type=int,nargs='+',default=[42,43,44])
    parser.add_argument('--width',type=int,default=64)
    parser.add_argument('--batch-size',type=int,default=32)
    parser.add_argument('--lr',type=float,default=.001)
    parser.add_argument('--device',default='cpu')
    parser.add_argument('--node-features',choices=['composition','esm'],default='composition')
    parser.add_argument('--inputs-cache',type=Path)
    parser.add_argument('--graph-mode',choices=['gated','no_edges'],default='gated',help='no_edges retains node updates but removes all message passing')
    parser.add_argument('--train-validation-only',action='store_true')
    args = parser.parse_args()
    if min(args.epochs,args.patience,args.width,args.batch_size)<1: raise ValueError('positive arguments required')
    torch.set_num_threads(2)
    args.output.mkdir(parents=True,exist_ok=False)
    (args.output/'config.json').write_text(json.dumps({**vars(args),'node_features':'from_cache' if args.inputs_cache else args.node_features,'inputs_cache':str(args.inputs_cache) if args.inputs_cache else None,'output':str(args.output),
        'split':str(args.split),'torch_version':torch.__version__,
        'implementation_sha256':sha(__file__), 'loss_sha256':sha(ROOT/'mic_gnn/graph_model/mic_loss.py')},indent=2)+'\n')
    if args.inputs_cache:
        cached=torch.load(args.inputs_cache,map_location='cpu',weights_only=True)
        data=tuple(cached[k] for k in ('graphs','targets','splits','rows','audit','mean','std'))
        (args.output/'data_audit.json').write_text(json.dumps(cached['audit'],indent=2)+'\n')
        (args.output/'cache_source.json').write_text(json.dumps({'path':str(args.inputs_cache),'sha256':sha(args.inputs_cache)},indent=2)+'\n')
    else:
        data = prepare(args.output,args.split,args.node_features)
    results = {}
    for seed in args.seeds:
        results[str(seed)] = train(args,data,seed)
        (args.output/'results.json').write_text(json.dumps(results,indent=2)+'\n')
    summary = {}
    for part in (('validation',) if args.train_validation_only else ('validation','test')):
        summary[part] = {}
        for key in ('nll','exact_mae_log2','exact_EA'):
            vals = [r['metrics'][part][key] for r in results.values()]
            vals = [v for v in vals if v is not None]
            summary[part][key] = {'mean':sum(vals)/len(vals),
                'sd':torch.tensor(vals).std().item() if len(vals)>1 else None} if vals else None
    (args.output/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')


if __name__=='__main__':
    main()
