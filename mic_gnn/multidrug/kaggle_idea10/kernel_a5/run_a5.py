import os  # Idea 10 A5 neighbour bag: defaults for run_idea10.py (copied below). e1_disc = control in the same run.
os.environ.setdefault('RUN_NAME', 'idea10_a5')
os.environ.setdefault('CONFIGS', 'e1_disc noctx nbr_bag nbr_bag_perm')
os.environ.setdefault('SEEDS', '42 43 44'); os.environ.setdefault('STAGGER', '30')
"""Kaggle runner, Idea 10 round 1 screening on node set T1 (real edges), 5 Mash folds x 1 seed, 20 drugs, train/validation only.

Uses every GPU: N_GPU x WORKERS_PER_GPU processes, each a train_big.py shard (--shard i/n, one process loads the data once
and runs its share of the (fold, config) jobs). A shard that fails is rerun (finished runs are skipped). best.pt files are
deleted at the end to keep the output small. Output: /kaggle/working/<RUN_NAME>.tar.gz. Defaults are round 1; kernel_a1/ sets the A1 run.
"""
import glob, os, subprocess, sys, tarfile, time
from pathlib import Path
import torch

WPG = int(os.environ.get('WORKERS_PER_GPU', '2'))
CONFIGS = os.environ.get('CONFIGS', 'base d1_lin d1_mlp wide_only b1 b3 b1b3 d3 c3').split()
SEEDS = os.environ.get('SEEDS', '42').split()
FOLDS = os.environ.get('FOLDS', '0 1 2 3 4').split()
EXTRA = os.environ.get('EXTRA_ARGS', '').split()
STAGGER = int(os.environ.get('STAGGER', '60'))     # seconds between process starts: each loads ~4 GB at start
NAME = os.environ.get('RUN_NAME', 'idea10_r1')
KROOT = os.environ.get('KAGGLE_ROOT', '/kaggle')
work = Path(f'{KROOT}/working')
repo = Path(glob.glob(f'{KROOT}/input/**/mic_gnn/multidrug/train_big.py', recursive=True)[0]).parents[2]   # dataset root; Kaggle drops the zip's top folder
out = work / NAME; logs = work / 'logs'; out.mkdir(exist_ok=True); logs.mkdir(exist_ok=True)
n_gpu = torch.cuda.device_count(); n = n_gpu * WPG
print('repo', repo, 'GPUs', n_gpu, [torch.cuda.get_device_name(i) for i in range(n_gpu)], 'CPUs', os.cpu_count(), 'workers', n, flush=True)
subprocess.run(['nvidia-smi'], check=False)
t0 = time.time()


def launch(i):
    env = dict(os.environ, CUDA_VISIBLE_DEVICES=str(i % n_gpu), OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
    cmd = [sys.executable, '-u', str(repo / 'mic_gnn/multidrug/train_big.py'), '--output', str(out), '--nodesets', 'T1', '--modes', 'real',
           '--folds', *FOLDS, '--seeds', *SEEDS, '--configs', *CONFIGS, '--shard', f'{i}/{n}'] + EXTRA
    f = (logs / f'shard{i}.log').open('a')
    return subprocess.Popen(cmd, cwd=repo, env=env, stdout=f, stderr=subprocess.STDOUT)


procs = []
for i in range(n):
    procs.append(launch(i)); print(f'[{time.time()-t0:6.0f}s] started shard {i}', flush=True)
    time.sleep(STAGGER)
for attempt in range(3):
    for i, p in enumerate(procs):
        code = p.wait(); print(f'[{time.time()-t0:6.0f}s] shard {i} exit {code}', flush=True)
        if code:
            procs[i] = launch(i)          # resumes: finished (config, fold, seed) are skipped
    if all(p.poll() == 0 for p in procs):
        break
for p in procs:
    p.wait()
for f in out.rglob('best.pt'):
    f.unlink()
missing = [(c, f, s) for c in CONFIGS for f in FOLDS for s in SEEDS
           if not (out / ('T1_real' + ('' if c == 'base' else f'_{c}')) / f'fold{f}' / f'seed{s}' / 'results.json').exists()]
print('missing:', missing, flush=True)
with tarfile.open(work / f'{NAME}.tar.gz', 'w:gz') as t:
    t.add(out, arcname=NAME); t.add(logs, arcname='logs')
print(f'done in {time.time()-t0:.0f}s', flush=True)
