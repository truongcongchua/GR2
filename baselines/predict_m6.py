"""Reload an M6 checkpoint and predict samples from the saved input cache."""
import argparse
import csv
from pathlib import Path

import torch

from run_m6 import M6, pack


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--checkpoint',type=Path,required=True)
    p.add_argument('--inputs',type=Path,required=True)
    p.add_argument('--samples',nargs='+',required=True)
    p.add_argument('--output',type=Path,required=True)
    args = p.parse_args()
    torch.set_num_threads(2)
    ckpt = torch.load(args.checkpoint,map_location='cpu',weights_only=True)
    data = torch.load(args.inputs,map_location='cpu',weights_only=True)
    if (ckpt['features']!=data['audit']['features'] or
        ckpt['node_vocabulary']!=data['audit']['node_vocabulary'] or
        not torch.equal(ckpt['mean'],data['mean']) or not torch.equal(ckpt['std'],data['std'])):
        raise ValueError('checkpoint/input schema or normalization mismatch')
    if ckpt.get('node_feature_type','esm')!=data['audit'].get('node_feature_type','esm'):
        raise ValueError('node feature type mismatch')
    if ckpt.get('event_vocabulary',{})!=data['audit'].get('event_vocabulary',{}) or ckpt.get('reference_sha256','')!=data['audit'].get('reference_sha256',''):
        raise ValueError('variant vocabulary/reference mismatch')
    events=len(ckpt['event_vocabulary'])+1 if ckpt.get('event_descriptor_dim',0) else 0
    model = M6(len(ckpt['node_vocabulary'])+1,len(ckpt['features']),ckpt['width'],ckpt.get('node_dim',320),events,ckpt.get('event_descriptor_dim',0),ckpt.get('graph_mode','gated'))
    model.load_state_dict(ckpt['state_dict']); model.eval()
    with torch.no_grad():
        mu,sigma = model(pack([data['graphs'][s] for s in args.samples],'cpu'))
    with args.output.open('x') as f:
        w = csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(['sample_id','mu_log2_mic','sigma_log2_mic','median_mic_mg_L'])
        for s,m,scale in zip(args.samples,mu,sigma):
            w.writerow([s,m.item(),scale.item(),2**m.item()])


if __name__=='__main__':
    main()
