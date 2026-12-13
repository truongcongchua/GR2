#!/usr/bin/env python3
"""Exploratory B1/B2 comparison on the fixed 30-genome pilot cohort."""
import csv
import hashlib
import json
import random
import sys
from collections import Counter
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'mic_gnn/graph_model'))
import torch
from torch import nn
from mic_loss import normal_mic_nll, macro_drug_nll

BASE=ROOT/'mic_gnn/graph_model/pilot_baseline_seed42'
PILOT=ROOT/'mic_gnn/genome_processing/pilot'
OUT=ROOT/'amr_experiments/pilot_b1_b2_seed42'
TARGETS=ROOT/'mic_gnn/data/targets/mic_targets.tsv'


def read(path):
    with path.open() as f: return list(csv.DictReader(f,delimiter='\t'))


def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''): h.update(b)
    return h.hexdigest()


class Model(nn.Module):
    def __init__(self, drugs, features):
        super().__init__()
        self.g1=nn.Linear(3,128,bias=False); self.g2=nn.Linear(128,128,bias=False)
        self.b1=nn.Parameter(torch.zeros(128)); self.b2=nn.Parameter(torch.zeros(128))
        self.feature=nn.Linear(features,16); self.fc=nn.Linear(128+drugs+16,64)
        self.drop=nn.Dropout(.3); self.output=nn.Linear(64,2); self.drugs=drugs
    def forward(self, graphs, features, sample_ids, drug_ids):
        unique=sorted(set(sample_ids)); emb=[]
        for sid in unique:
            x,a=graphs[sid]
            h=torch.relu(a @ self.g1(x)+self.b1)
            h=torch.relu(a @ self.g2(h)+self.b2)
            emb.append(h.mean(0))
        lookup={sid:i for i,sid in enumerate(unique)}
        ix=torch.tensor([lookup[s] for s in sample_ids])
        g=torch.stack(emb)[ix]
        feats=torch.stack([features[s] for s in unique])[ix]
        d=torch.nn.functional.one_hot(drug_ids,self.drugs).float()
        h=torch.cat((g,torch.relu(self.feature(feats)),d),dim=1)
        y=self.output(self.drop(torch.relu(self.fc(h))))
        return y[:,0],torch.nn.functional.softplus(y[:,1])+.1


def main():
    torch.set_num_threads(2); OUT.mkdir(parents=True,exist_ok=False)
    splits={r['sample_id']:r['split'] for r in read(BASE/'splits.tsv')}
    nodes={s:[] for s in splits}; edges={s:[] for s in splits}
    for r in read(BASE/'nodes.tsv'): nodes[r['sample_id']].append(r)
    for r in read(BASE/'edges.tsv'): edges[r['sample_id']].append(r)
    checkpoint=torch.load(BASE/'best.pt',map_location='cpu',weights_only=True)
    graphs={}
    for sid in splits:
        rs=nodes[sid]; idx={r['string_id']:i for i,r in enumerate(rs)}
        x=torch.tensor([[float(r[k]) for k in ('degree','average_score','protein_size')] for r in rs])
        a=torch.eye(len(rs))
        for e in edges[sid]:
            i,j=idx[e['protein1']],idx[e['protein2']]; a[i,j]=a[j,i]=1
        degree=a.sum(1); a=a*degree.rsqrt()[:,None]*degree.rsqrt()[None,:]
        graphs[sid]=((x-checkpoint['mean'])/checkpoint['std'],a)
    calls={}
    for sid in splits:
        status=json.loads((PILOT/sid/'amr_status.json').read_text())
        if status['status']!='success': raise ValueError('failed AMR '+sid)
        calls[sid]={r['Element symbol'] for r in read(PILOT/sid/'amrfinder.tsv') if r['Type']=='AMR' and r['Element symbol'] not in ('','NA','-')}
    vocab=sorted(set().union(*(calls[s] for s in splits if splits[s]=='train')))
    if not vocab: raise ValueError('no train AMR features')
    features={s:torch.tensor([float(g in calls[s]) for g in vocab]) for s in splits}
    unknown={s:sorted(calls[s]-set(vocab)) for s in splits}
    (OUT/'feature_dictionary.json').write_text(json.dumps({'source':'AMRFinder Type=AMR Element symbol, presence only; dictionary from train only','symbols':vocab,'unseen_symbols_by_sample':unknown},indent=2)+'\n')
    drugs=checkpoint['drugs']; did={d:i for i,d in enumerate(drugs)}
    kinds={'exact':0,'left_censored':1,'right_censored':2,'interval_censored':3}
    target=[r for r in read(TARGETS) if r['sample_id'] in splits and r['pre_qc_target_eligible']=='true' and r['antibiotic_id'] in did]
    if len({(r['sample_id'],r['antibiotic_id']) for r in target})!=len(target): raise ValueError('duplicate target')
    def batch(part):
        rs=[r for r in target if splits[r['sample_id']]==part]
        return rs,[r['sample_id'] for r in rs],torch.tensor([did[r['antibiotic_id']] for r in rs]),torch.tensor([kinds[r['observation_type']] for r in rs]),torch.tensor([float(r['log2_lower']) for r in rs]),torch.tensor([float(r['log2_upper']) for r in rs])
    batches={k:batch(k) for k in ('train','validation','test')}
    def train(name, zero):
        torch.manual_seed(42); random.seed(42)
        model=Model(len(drugs),len(vocab)); optim=torch.optim.Adam(model.parameters(),lr=.001)
        f={s:torch.zeros_like(v) if zero else v for s,v in features.items()}
        d=OUT/name; d.mkdir()
        def evaluate(b):
            _,ss,dd,k,l,u=b; mu,sigma=model(graphs,f,ss,dd)
            nll=normal_mic_nll(mu,sigma,k,l,u)
            return macro_drug_nll(nll,dd),mu,sigma,nll
        best=float('inf')
        with (d/'history.tsv').open('w') as out:
            w=csv.writer(out,delimiter='\t',lineterminator='\n');w.writerow(['epoch','train_macro_nll','validation_macro_nll'])
            for epoch in range(1,81):
                model.train();optim.zero_grad();loss,*_=evaluate(batches['train']);loss.backward();optim.step()
                model.eval()
                with torch.no_grad(): val,*_=evaluate(batches['validation'])
                if not torch.isfinite(loss) or not torch.isfinite(val): raise ValueError('nonfinite loss')
                w.writerow([epoch,loss.item(),val.item()]);out.flush()
                if val.item()<best:
                    best=val.item();torch.save({'model':model.state_dict(),'epoch':epoch,'drugs':drugs,'symbols':vocab,'graph_mean':checkpoint['mean'],'graph_std':checkpoint['std'],'zero_features':zero},d/'best.pt')
        saved=torch.load(d/'best.pt',map_location='cpu',weights_only=True);model.load_state_dict(saved['model']);model.eval()
        metrics={}
        with (d/'predictions.tsv').open('w') as out:
            w=csv.writer(out,delimiter='\t',lineterminator='\n');w.writerow(['sample_id','antibiotic_id','split','observation_type','mu','sigma','nll'])
            for part,b in batches.items():
                with torch.no_grad(): v,mu,sigma,nll=evaluate(b)
                metrics[part]={'pairs':len(b[0]),'macro_nll':v.item(),'micro_nll':nll.mean().item()}
                for r,m,s,n in zip(b[0],mu,sigma,nll):w.writerow([r['sample_id'],r['antibiotic_id'],part,r['observation_type'],m.item(),s.item(),n.item()])
        return {'best_epoch':saved['epoch'],'metrics':metrics}
    results={'B1_zero':train('B1_zero',True),'B2_amr_presence':train('B2_amr_presence',False)}
    (OUT/'results.json').write_text(json.dumps({'status':'exploratory pilot only; group split and QC not finalized; test previously exposed','seed':42,'features':len(vocab),'unknown_counts':{s:len(v) for s,v in unknown.items()},'baseline_hashes':{n:sha(BASE/n) for n in ['nodes.tsv','edges.tsv','splits.tsv']},'targets_sha256':sha(TARGETS),'results':results},indent=2)+'\n')
    print(json.dumps(results,indent=2),flush=True)

if __name__=='__main__': main()
