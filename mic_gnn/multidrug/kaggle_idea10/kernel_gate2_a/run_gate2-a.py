import os  # Idea 9 section 7.3c, fixed per-drug mask + learnable per-drug gate: defaults for run_gate.py (copied below)
os.environ.setdefault('RUN_NAME', 'gate2-a')
os.environ.setdefault('SLOTS', '[[["all","mask_bio mask_r0 gl","0/4"],["T1","d3_node","0/2"]],[["all","mask_bio mask_r0 gl","1/4"],["T1","d3_node","1/2"]],[["all","mask_bio mask_r0 gl","2/4"]],[["all","mask_bio mask_r0 gl","3/4"]]]')
"""Kaggle runner, Idea 9 section 7 (soft prior gate): 5 Mash folds x 3 seeds, 20 drugs, real edges, train/validation only.

SLOTS (JSON): one list per worker slot; slot i runs on GPU i % n_gpu and executes its commands one after another.
Each command = [nodeset, "config ...", "shard i/n"] -> one train_big.py process (loads the data once, runs its shard
of the (fold, config, seed) jobs). A failed command is rerun up to 3 times (finished runs are skipped).
All-node runs peak ~6.4 GB GPU, so at most 2 heavy slots per T4. best.pt files are deleted at the end.
Output: /kaggle/working/<RUN_NAME>.tar.gz.
"""
import glob, json, os, subprocess, sys, tarfile, threading, time
from pathlib import Path
import torch

SLOTS = json.loads(os.environ['SLOTS'])
SEEDS = os.environ.get('SEEDS', '42 43 44').split()
FOLDS = os.environ.get('FOLDS', '0 1 2 3 4').split()
STAGGER = int(os.environ.get('STAGGER', '60'))
NAME = os.environ['RUN_NAME']
KROOT = os.environ.get('KAGGLE_ROOT', '/kaggle')
work = Path(f'{KROOT}/working')
repo = Path(glob.glob(f'{KROOT}/input/**/mic_gnn/multidrug/train_big.py', recursive=True)[0]).parents[2]
out = work / NAME; logs = work / 'logs'; out.mkdir(exist_ok=True); logs.mkdir(exist_ok=True)
n_gpu = torch.cuda.device_count()
print('repo', repo, 'GPUs', n_gpu, [torch.cuda.get_device_name(i) for i in range(n_gpu)], 'CPUs', os.cpu_count(), 'slots', len(SLOTS), flush=True)
subprocess.run(['nvidia-smi'], check=False)
t0 = time.time(); failed = []


def run_slot(i, cmds):
    time.sleep(i * STAGGER)                     # each process loads ~4 GB at start
    for k, (nodeset, configs, shard) in enumerate(cmds):
        env = dict(os.environ, CUDA_VISIBLE_DEVICES=str(i % n_gpu), OMP_NUM_THREADS='1', MKL_NUM_THREADS='1',
                   PYTORCH_CUDA_ALLOC_CONF='expandable_segments:True')
        cmd = [sys.executable, '-u', str(repo / 'mic_gnn/multidrug/train_big.py'), '--output', str(out), '--nodesets', nodeset,
               '--modes', 'real', '--folds', *FOLDS, '--seeds', *SEEDS, '--configs', *configs.split(), '--shard', shard]
        for attempt in range(3):
            with (logs / f'slot{i}_cmd{k}.log').open('a') as f:
                code = subprocess.run(cmd, cwd=repo, env=env, stdout=f, stderr=subprocess.STDOUT).returncode
            print(f'[{time.time()-t0:6.0f}s] slot {i} cmd {k} ({nodeset} {configs} {shard}) attempt {attempt} exit {code}', flush=True)
            if code == 0:
                break
        else:
            failed.append((i, k))


threads = [threading.Thread(target=run_slot, args=(i, c)) for i, c in enumerate(SLOTS)]
for t in threads:
    t.start()
for t in threads:
    t.join()
for f in out.rglob('best.pt'):
    f.unlink()
want = {(ns, c) for cmds in SLOTS for ns, cs, _ in cmds for c in cs.split()}
missing = [(ns, c, f, s) for ns, c in sorted(want) for f in FOLDS for s in SEEDS
           if not (out / (f'{ns}_real' + ('' if c == 'base' else f'_{c}')) / f'fold{f}' / f'seed{s}' / 'results.json').exists()]
print('failed commands:', failed, 'missing:', missing, flush=True)
with tarfile.open(work / f'{NAME}.tar.gz', 'w:gz') as t:
    t.add(out, arcname=NAME); t.add(logs, arcname='logs')
print(f'done in {time.time()-t0:.0f}s', flush=True)
