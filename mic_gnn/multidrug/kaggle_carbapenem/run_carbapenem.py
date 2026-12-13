"""Kaggle runner (2026-11-12): G1 (this week's gated 2-layer design, gate2ir_*) trained on ONE carbapenem at a time
(meropenem, imipenem; the catalog has no ertapenem), with its controls (shuffled / no edges) and the no-graph
baseline attn_set. The same G1 and baseline are also trained on all 20 drugs here, so single-drug vs multi-drug is
compared on the same hardware. One process per (drug set, config, seed), spread over all GPUs; failed jobs (e.g.
CUDA OOM) are retried alone. Train/validation only: the bundle has no test labels.
Output: /kaggle/working/carbapenem_single_species_qc/{meropenem,imipenem,all20}/<config>/seed*/ (+ .tar.gz, logs).
"""
import glob, os, shutil, subprocess, sys, tarfile, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import torch

WORKERS_PER_GPU = int(os.environ.get('WORKERS_PER_GPU', '3'))
SINGLE = os.environ.get('SINGLE_DRUGS', 'meropenem imipenem').split()
SINGLE_CONFIGS = os.environ.get('SINGLE_CONFIGS', 'gate2ir_real gate2ir_shuffled gate2ir_noedges attn_set').split()
ALL20_CONFIGS = os.environ.get('ALL20_CONFIGS', 'gate2ir_real attn_set').split()
SEEDS = os.environ.get('SEEDS', '42 43 44').split()
EXTRA = os.environ.get('EXTRA_ARGS', '').split()          # e.g. "--epochs 1" for a dry run
KROOT = os.environ.get('KAGGLE_ROOT', '/kaggle')
work = Path(f'{KROOT}/working')
found = glob.glob(f'{KROOT}/input/**/repo/mic_gnn/multidrug/train.py', recursive=True)
if found:                                  # Kaggle unpacks an uploaded .tar into a folder
    repo = Path(found[0]).parents[2]; owned = False
else:
    repo = work / 'repo'; owned = True
    if not repo.exists():
        with tarfile.open(glob.glob(f'{KROOT}/input/**/repo.tar', recursive=True)[0]) as t:
            t.extractall(work)
print('repo', repo, flush=True)
out = work / 'carbapenem_single_species_qc'; logs = work / 'logs'
out.mkdir(exist_ok=True); logs.mkdir(exist_ok=True)

n_gpu = torch.cuda.device_count()
if not n_gpu:
    raise SystemExit('no GPU')
print('GPUs', n_gpu, [torch.cuda.get_device_name(i) for i in range(n_gpu)], '| CPUs', os.cpu_count(), flush=True)
subprocess.run(['nvidia-smi'], check=False)
# 20-drug jobs first (slowest), then single-drug jobs
jobs = [('all20', c, s) for c in ALL20_CONFIGS for s in SEEDS] + [(d, c, s) for d in SINGLE for c in SINGLE_CONFIGS for s in SEEDS]
print(len(jobs), 'jobs', flush=True)
t0 = time.time()


def run(d, c, s, gpu):
    env = dict(os.environ, CUDA_VISIBLE_DEVICES=str(gpu), OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
    cmd = [sys.executable, '-u', str(repo / 'mic_gnn/multidrug/train.py'), '--inputs', str(repo / 'mic_gnn/shared_encoder/exploratory_seed42'),
           '--context', str(repo / 'mic_gnn/multidrug/ctx_r5_seed42'), '--output', str(out / d), '--configs', c, '--seeds', s] + EXTRA
    if d != 'all20':
        cmd += ['--drugs', d]
    with (logs / f'{d}_{c}_s{s}.log').open('a') as f:
        r = subprocess.run(cmd, cwd=repo, env=env, stdout=f, stderr=subprocess.STDOUT)
    print(f'[{time.time()-t0:7.0f}s] {d} {c} seed{s} gpu{gpu} exit {r.returncode}', flush=True)
    return r.returncode


for d in {j[0] for j in jobs}:              # config.json is written by the first process of each folder
    (out / d).mkdir(exist_ok=True)
with ThreadPoolExecutor(n_gpu * WORKERS_PER_GPU) as ex:
    codes = list(ex.map(lambda a: run(*a[1], a[0] % n_gpu), enumerate(jobs)))
failed = [j for j, code in zip(jobs, codes) if code]
for d, c, s in failed:                      # retry alone
    shutil.rmtree(out / d / c / f'seed{s}', ignore_errors=True)
    run(d, c, s, 0)
missing = [j for j in jobs if not (out / j[0] / j[1] / f'seed{j[2]}' / 'results.json').exists()]
print('missing after retry:', missing, flush=True)
shutil.copytree(logs, out / 'logs', dirs_exist_ok=True)
with tarfile.open(work / 'carbapenem_single_species_qc.tar.gz', 'w:gz') as t:
    t.add(out, arcname='carbapenem_single_species_qc')
if owned:
    shutil.rmtree(repo)
print(f'done in {time.time()-t0:.0f}s', flush=True)
