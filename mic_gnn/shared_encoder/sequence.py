"""Train a small masked-residue CNN on train sequences, then freeze and cache it.

No external pretrained weights. Inference covers every residue, including long proteins,
using overlapping chunks and exact receptive-field context at internal boundaries.
"""
import argparse
import json
import random
import time
from pathlib import Path

import numpy as np
import torch
from torch import nn
from torch.nn import functional as F

AA = 'ACDEFGHIKLMNPQRSTVWY'
TOKENS = {a: i+1 for i, a in enumerate(AA)}
UNKNOWN, MASK = 21, 22


def tokenize(seq):
    return torch.tensor([TOKENS.get(a, UNKNOWN) for a in seq], dtype=torch.long)


class SequenceCNN(nn.Module):
    radius = 14

    def __init__(self):
        super().__init__()
        self.embedding = nn.Embedding(23, 16, padding_idx=0)
        self.convs = nn.ModuleList([nn.Conv1d(16, 64, 5, padding=2),
                                   nn.Conv1d(64, 64, 5, padding=4, dilation=2),
                                   nn.Conv1d(64, 64, 5, padding=8, dilation=4)])
        self.decoder = nn.Conv1d(64, 23, 1)

    def residues(self, tokens):
        mask = tokens.ne(0)[:, None, :]
        h = self.embedding(tokens).transpose(1, 2)
        for layer in self.convs:
            h = F.gelu(layer(h)) * mask
        return h

    def forward(self, tokens):
        return self.decoder(self.residues(tokens))


def pad(tokens, device):
    batch = torch.zeros(len(tokens), max(len(t) for t in tokens), dtype=torch.long)
    for i, t in enumerate(tokens):
        batch[i, :len(t)] = t
    return batch.to(device)


def pretrain(a, corpus):
    torch.manual_seed(a.seed)
    rng = random.Random(a.seed)
    indices = corpus['train_sequences'].copy()
    rng.shuffle(indices)
    indices = indices[:a.pretrain_sequences]
    sequences = corpus['sequences']
    model = SequenceCNN().to(a.device)
    opt = torch.optim.AdamW(model.parameters(), lr=0.001)
    history = []
    start = time.monotonic()
    for epoch in range(a.epochs):
        rng.shuffle(indices)
        total = n = correct = 0
        model.train()
        for j in range(0, len(indices), a.batch_size):
            ts = []
            for sid in indices[j:j+a.batch_size]:
                seq = sequences[sid]
                offset = rng.randrange(max(1, len(seq)-a.crop+1))
                ts.append(tokenize(seq[offset:offset+a.crop]))
            target = pad(ts, a.device)
            selected = (torch.rand(target.shape, device=a.device) < .15) & target.ge(1) & target.le(20)
            if not selected.any():
                continue
            x = target.clone()
            change = torch.rand(target.shape, device=a.device)
            x[selected & change.lt(.8)] = MASK
            random_pos = selected & change.ge(.8) & change.lt(.9)
            x[random_pos] = torch.randint(1, 21, (int(random_pos.sum()),), device=a.device)
            opt.zero_grad()
            logits = model(x).transpose(1, 2)[selected]
            labels = target[selected]
            loss = F.cross_entropy(logits, labels)
            if not torch.isfinite(loss):
                raise ValueError('nonfinite CNN pretrain loss')
            loss.backward()
            nn.utils.clip_grad_norm_(model.parameters(), 5, error_if_nonfinite=True)
            opt.step()
            count = len(labels)
            total += float(loss.detach())*count; n += count
            correct += int((logits.argmax(1) == labels).sum())
        record = {'epoch': epoch+1, 'masked_cross_entropy': total/n, 'masked_accuracy': correct/n}
        history.append(record)
        print('CNN pretrain', record, flush=True)
    payload = {'state_dict': model.cpu().state_dict(), 'seed': a.seed, 'history': history,
               'train_sequence_ids': indices, 'architecture': '3 Conv1D layers, kernels 5, dilation 1/2/4, width 64; mean+max pooling',
               'crop': a.crop, 'epochs': a.epochs, 'seconds': time.monotonic()-start,
               'scope': 'masked-residue self-supervision on TRAIN AA sequences only; no MIC or held-out sequence fitting; frozen for all experiments'}
    torch.save(payload, a.output / 'sequence_cnn.pt')
    return model.to(a.device)


@torch.no_grad()
def encode_sequence(model, seq, device, chunk=1024):
    """Reference single-sequence inference used in tests and small inputs."""
    tokens = tokenize(seq)
    sums = torch.zeros(64, device=device)
    maxima = torch.full((64,), -torch.inf, device=device)
    for start in range(0, len(tokens), chunk):
        end = min(len(tokens), start+chunk)
        left, right = max(0, start-model.radius), min(len(tokens), end+model.radius)
        h = model.residues(tokens[left:right][None].to(device))[0, :, start-left:end-left]
        sums += h.sum(1); maxima = torch.maximum(maxima, h.amax(1))
    return torch.cat((sums/len(tokens), maxima)).cpu()


@torch.no_grad()
def encode_all(a, c, model):
    model.eval()
    seqs = c['sequences']
    dest = a.output / 'sequence_embeddings.npy'
    result = np.lib.format.open_memmap(dest, mode='w+', dtype=np.float16, shape=(len(seqs), 128))
    # Sort by length to reduce padded computation. Long proteins handled independently.
    order = sorted(range(len(seqs)), key=lambda s: len(seqs[s]))
    for start in range(0, len(order), a.encode_batch_size):
        ids = order[start:start+a.encode_batch_size]
        short = [s for s in ids if len(seqs[s]) <= a.chunk]
        long = [s for s in ids if len(seqs[s]) > a.chunk]
        if short:
            lengths = torch.tensor([len(seqs[s]) for s in short], device=a.device)
            tokens = pad([tokenize(seqs[s]) for s in short], a.device)
            h = model.residues(tokens)
            mean = h.sum(2)/lengths[:, None]
            maximum = h.masked_fill(tokens.eq(0)[:, None, :], -torch.inf).amax(2)
            result[short] = torch.cat((mean, maximum), 1).cpu().numpy().astype(np.float16)
        for s in long:
            result[s] = encode_sequence(model, seqs[s], a.device, a.chunk).numpy().astype(np.float16)
        if start % (a.encode_batch_size*100) == 0:
            print('CNN encode', start, '/', len(order), flush=True)
            result.flush()
    result.flush()
    (a.output / 'sequence_complete.json').write_text(json.dumps({'shape': list(result.shape), 'dtype': 'float16',
        'checkpoint': 'sequence_cnn.pt', 'chunk_residues': a.chunk, 'context_residues': model.radius,
        'all_residues_used': True, 'frozen': True}, indent=2)+'\n')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--device', default='cuda:0')
    p.add_argument('--seed', type=int, default=42)
    p.add_argument('--epochs', type=int, default=3)
    p.add_argument('--pretrain-sequences', type=int, default=60000)
    p.add_argument('--batch-size', type=int, default=64)
    p.add_argument('--crop', type=int, default=512)
    p.add_argument('--encode-batch-size', type=int, default=128)
    p.add_argument('--chunk', type=int, default=1024)
    a = p.parse_args()
    torch.set_num_threads(2)
    c = torch.load(a.output / 'corpus.pt', weights_only=True, map_location='cpu')
    if (a.output / 'sequence_cnn.pt').exists():
        model = SequenceCNN().to(a.device)
        model.load_state_dict(torch.load(a.output / 'sequence_cnn.pt', weights_only=True, map_location=a.device)['state_dict'])
    else:
        model = pretrain(a, c)
    if not (a.output / 'sequence_complete.json').exists():
        encode_all(a, c, model)


if __name__ == '__main__':
    main()
