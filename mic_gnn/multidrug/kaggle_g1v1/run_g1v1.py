"""Kaggle runner: G1 v1 design re-run on all 20 drugs (configs v1_real / v1_noedges / v1_shuffled + meanmax_set
baseline, seeds 42-44), one process per (config, seed), spread over all GPUs with WORKERS_PER_GPU processes per GPU.
A job that fails (e.g. CUDA OOM) is retried alone at the end. Train/validation only: the bundle has no test isolates.
Output: /kaggle/working/g1v1_all20_species_qc.tar.gz (+ logs).
"""
import glob, os, shutil, subprocess, sys, tarfile, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import torch

WORKERS_PER_GPU = int(os.environ.get('WORKERS_PER_GPU', '3'))
CONFIGS = os.environ.get('CONFIGS', 'v1_real v1_shuffled v1_noedges meanmax_set').split()   # heavy first
SEEDS = os.environ.get('SEEDS', '42 43 44').split()
EXTRA = os.environ.get('EXTRA_ARGS', '').split()          # e.g. "--epochs 1" for a local dry run
KROOT = os.environ.get('KAGGLE_ROOT', '/kaggle')
work = Path(f'{KROOT}/working')
# Kaggle unpacks an uploaded .tar into a folder; accept both the folder and the raw .tar
found = glob.glob(f'{KROOT}/input/**/repo/mic_gnn/multidrug/train.py', recursive=True)
if found:
    repo = Path(found[0]).parents[2]; owned = False      # read-only input; outputs go to /kaggle/working
else:
    repo = work / 'repo'; owned = True
    if not repo.exists():
        with tarfile.open(glob.glob(f'{KROOT}/input/**/repo.tar', recursive=True)[0]) as t:
            t.extractall(work)
print('repo', repo, flush=True)
out = work / 'g1v1_all20_species_qc'; logs = work / 'logs'
out.mkdir(exist_ok=True); logs.mkdir(exist_ok=True)

n_gpu = torch.cuda.device_count()
if not n_gpu:
    raise SystemExit('no GPU')
print('GPUs', n_gpu, [torch.cuda.get_device_name(i) for i in range(n_gpu)], '| CPUs', os.cpu_count(), flush=True)
subprocess.run(['nvidia-smi'], check=False)
jobs = [(c, s) for c in CONFIGS for s in SEEDS]
t0 = time.time()


def run(k, c, s, gpu):
    env = dict(os.environ, CUDA_VISIBLE_DEVICES=str(gpu), OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
    cmd = [sys.executable, '-u', str(repo / 'mic_gnn/multidrug/train.py'), '--inputs', str(repo / 'mic_gnn/shared_encoder/exploratory_seed42'),
           '--context', str(repo / 'mic_gnn/multidrug/ctx_v1_k3_seed42'), '--output', str(out), '--configs', c, '--seeds', s] + EXTRA
    with (logs / f'{c}_s{s}.log').open('a') as f:
        r = subprocess.run(cmd, cwd=repo, env=env, stdout=f, stderr=subprocess.STDOUT)
    print(f'[{time.time()-t0:7.0f}s] {c} seed{s} gpu{gpu} exit {r.returncode}', flush=True)
    return r.returncode


# config.json is written by the first process; create it first to avoid a race between processes
with ThreadPoolExecutor(n_gpu * WORKERS_PER_GPU) as ex:
    codes = list(ex.map(lambda a: run(a[0], *a[1], a[0] % n_gpu), enumerate(jobs)))
failed = [j for j, code in zip(jobs, codes) if code]
for c, s in failed:                          # retry alone (train.py resumes finished runs and restarts unfinished ones)
    shutil.rmtree(out / c / f'seed{s}', ignore_errors=True)
    run(0, c, s, 0)
missing = [(c, s) for c, s in jobs if not (out / c / f'seed{s}' / 'results.json').exists()]
print('missing after retry:', missing, flush=True)
shutil.copytree(logs, out / 'logs', dirs_exist_ok=True)
with tarfile.open(work / 'g1v1_all20_species_qc.tar.gz', 'w:gz') as t:
    t.add(out, arcname='g1v1_all20_species_qc')
if owned:
    shutil.rmtree(repo)
print(f'done in {time.time()-t0:.0f}s', flush=True)
