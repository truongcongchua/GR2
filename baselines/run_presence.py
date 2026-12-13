"""Train MIC baselines directly from existing AMR/VF matrices; no bioinformatics jobs."""
import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path

import torch
from torch import nn

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'mic_gnn/graph_model'))
from mic_loss import normal_mic_nll, macro_drug_nll


def read(path, sep='\t'):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter=sep))


def main():
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--epochs', type=int, default=150)
    parser.add_argument('--seed', type=int, default=42)
    args = parser.parse_args()
    if args.epochs < 1:
        raise ValueError('epochs must be positive')
    torch.set_num_threads(2)
    paths = {
        'manifest': ROOT/'mic_gnn/data/manifests/sample_manifest.tsv',
        'targets': ROOT/'mic_gnn/data/targets/mic_targets.tsv',
        'split': ROOT/'mic_gnn/data/splits/exploratory_species_qc_seed42/genome_splits.tsv',
        'amr': Path('/media/data3/users/huydd/amrfinder_result_rawdata/result-csv/result.csv'),
        'vf': Path('/media/data3/users/huydd/vilurence_result_rawdata/result-csv/virulence_matrix.csv'),
    }
    eligible = {r['sample_id'] for r in read(paths['manifest']) if r['genome_eligible']=='true'}
    split_rows = read(paths['split'])
    if len({r['sample_id'] for r in split_rows}) != len(split_rows):
        raise ValueError('duplicate split sample')
    splits = {r['sample_id']:r['split'] for r in split_rows if r['sample_id'] in eligible}
    if set(splits) != eligible:
        raise ValueError('split does not cover eligible cohort')
    groups = {}
    for r in split_rows:
        groups.setdefault(r['group_id'], set()).add(r['split'])
    if any(len(s)>1 for s in groups.values()):
        raise ValueError('group leakage')
    ids = sorted(splits)
    sid = {s:i for i,s in enumerate(ids)}
    train_ix = [sid[s] for s in ids if splits[s]=='train']
    columns, blocks = [], []
    for source in ('amr','vf'):
        rows = read(paths[source], ',')
        key = next(iter(rows[0]))
        by_id = {r[key]:r for r in rows}
        if len(by_id) != len(rows) or not eligible.issubset(by_id):
            raise ValueError('duplicate or missing matrix IDs: '+source)
        names = [n for n in rows[0] if n != key]
        x = torch.tensor([[float(by_id[s][n]) for n in names] for s in ids])
        if not ((x==0)|(x==1)).all():
            raise ValueError('matrix is not binary')
        # Feature selection uses training genomes only.
        keep = x[train_ix].sum(0)>0
        blocks.append(x[:,keep])
        columns.extend(source+':'+n for n,k in zip(names,keep) if k)
    x = torch.cat(blocks,1)
    targets = [r for r in read(paths['targets']) if r['sample_id'] in eligible
               and r['pre_qc_target_eligible']=='true' and r['eligible_mic']=='true']
    if len({(r['sample_id'],r['antibiotic_id']) for r in targets}) != len(targets):
        raise ValueError('duplicate MIC pair')
    drugs = sorted({r['antibiotic_id'] for r in targets if splits[r['sample_id']]=='train'})
    did = {d:i for i,d in enumerate(drugs)}
    if any(r['antibiotic_id'] not in did for r in targets):
        raise ValueError('drug absent from training')
    kinds = {'exact':0,'left_censored':1,'right_censored':2,'interval_censored':3}
    batches = {}
    for part in ('train','validation','test'):
        rows = [r for r in targets if splits[r['sample_id']]==part]
        batches[part] = (rows, torch.tensor([sid[r['sample_id']] for r in rows]),
            torch.tensor([did[r['antibiotic_id']] for r in rows]),
            torch.tensor([kinds[r['observation_type']] for r in rows]),
            torch.tensor([float(r['log2_lower']) for r in rows]),
            torch.tensor([float(r['log2_upper']) for r in rows]))
    args.output.mkdir(parents=True, exist_ok=False)
    config = {'seed':args.seed,'epochs':args.epochs,'status':'exploratory_not_final',
        'features':columns,'drugs':drugs,'samples':len(ids),
        'split_genomes':{p:sum(s==p for s in splits.values()) for p in batches},
        'input_sha256':{k:hashlib.sha256(p.read_bytes()).hexdigest() for k,p in paths.items()},
        'inputs':{k:str(p) for k,p in paths.items()},
        'architecture':'Linear(features,64), ReLU, Dropout(0.2), Linear(64,2*drugs)',
        'optimizer':'Adam lr=0.003 weight_decay=0.0001; full batch; CPU',
        'selection':'minimum validation macro drug censored normal NLL',
        'sigma':'softplus(raw_sigma)+0.1',
        'exact_metrics':'MAE/RMSE/within-one-log2-dilution on exact observations only'}
    (args.output/'config.json').write_text(json.dumps(config,indent=2)+'\n')
    with (args.output/'splits.tsv').open('w') as f:
        f.write('sample_id\tsplit\n')
        for s in ids: f.write(s+'\t'+splits[s]+'\n')

    results = {}
    for name, features in [('drug_only',torch.ones(len(ids),1)),('amr_vf_mlp',x)]:
        torch.manual_seed(args.seed)
        model = (nn.Linear(1,2*len(drugs)) if name=='drug_only' else nn.Sequential(
            nn.Linear(x.shape[1],64),nn.ReLU(),nn.Dropout(.2),nn.Linear(64,2*len(drugs))))
        optimizer = torch.optim.Adam(model.parameters(),lr=.003,weight_decay=.0001)
        out = args.output/name
        out.mkdir()
        def evaluate(part):
            rows,si,di,k,l,u = batches[part]
            pred = model(features).reshape(len(ids),len(drugs),2)[si,di]
            mu = pred[:,0]
            sigma = torch.nn.functional.softplus(pred[:,1])+.1
            nll = normal_mic_nll(mu,sigma,k,l,u)
            return macro_drug_nll(nll,di),mu,sigma,nll
        best = float('inf')
        with (out/'history.tsv').open('w') as f:
            f.write('epoch\ttrain_macro_nll\tvalidation_macro_nll\n')
            for epoch in range(1,args.epochs+1):
                model.train(); optimizer.zero_grad()
                loss,*_ = evaluate('train')
                loss.backward(); optimizer.step(); model.eval()
                with torch.no_grad(): val,*_ = evaluate('validation')
                if not torch.isfinite(loss) or not torch.isfinite(val):
                    raise ValueError('nonfinite training/validation loss')
                f.write(f'{epoch}\t{loss.item()}\t{val.item()}\n'); f.flush()
                if val.item()<best:
                    best = val.item()
                    torch.save({'model':model.state_dict(),'epoch':epoch,'features':columns,
                                'drugs':drugs,'model_name':name},out/'best.pt')
        saved = torch.load(out/'best.pt',weights_only=True)
        model.load_state_dict(saved['model']); model.eval()
        metrics = {}
        with (out/'predictions.tsv').open('w') as f:
            w = csv.writer(f,delimiter='\t',lineterminator='\n')
            w.writerow(['sample_id','antibiotic_id','split','observation_type','mu','sigma','nll'])
            for part in batches:
                with torch.no_grad(): value,mu,sigma,nll = evaluate(part)
                rows,_,di,k,l,_ = batches[part]
                def summarize(mask):
                    exact = mask & (k==0)
                    err = mu[exact]-l[exact]
                    return {'pairs':int(mask.sum()),'micro_nll':nll[mask].mean().item(),
                        'exact_pairs':int(exact.sum()),
                        'exact_mae_log2':err.abs().mean().item() if err.numel() else None,
                        'exact_rmse_log2':err.square().mean().sqrt().item() if err.numel() else None,
                        'exact_within_one_dilution':(err.abs()<=1).float().mean().item() if err.numel() else None}
                metrics[part] = summarize(torch.ones_like(k,dtype=torch.bool))
                metrics[part]['macro_nll'] = value.item()
                metrics[part]['per_drug'] = {d:summarize(di==j) for d,j in did.items() if (di==j).any()}
                for r,m,s,n in zip(rows,mu,sigma,nll):
                    w.writerow([r['sample_id'],r['antibiotic_id'],part,r['observation_type'],m.item(),s.item(),n.item()])
        results[name] = {'best_epoch':saved['epoch'],'metrics':metrics}
        (args.output/'results.json').write_text(json.dumps(results,indent=2)+'\n')
        print(name, 'best epoch',saved['epoch'],
              {p:round(v['macro_nll'],4) for p,v in metrics.items()},flush=True)


if __name__=='__main__':
    main()
