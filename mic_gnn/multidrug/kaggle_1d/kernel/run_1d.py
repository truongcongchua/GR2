"""Kaggle runner for idea 1d: runs every (model, weight decay, seed) job of locus_ctr.py in parallel over all GPUs.

Each job is its own process with CUDA_VISIBLE_DEVICES set round-robin; WORKERS_PER_GPU processes share a GPU
(the models are tiny, so the limit is CPU-side launch overhead, not GPU memory). Heavy (attention / graph) models
are scheduled first. Each job writes to its own directory; results are merged into /kaggle/working/out_1d and
packed as out_1d.tar.gz. Validation only: the bundle contains no test isolates or labels.
"""
import glob, json, os, shutil, subprocess, sys, tarfile, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import torch

WORKERS_PER_GPU = int(os.environ.get('WORKERS_PER_GPU', '2'))
MODELS = os.environ.get('MODELS', 'fignn fignn_uniform autoint autoint_uniform gdcn dcnv2 mlp additive').split()   # heavy first
WDS = os.environ.get('WDS', '1e-4 1e-3').split()
SEEDS = os.environ.get('SEEDS', '42 43 44').split()
EXTRA = os.environ.get('EXTRA_ARGS', '').split()          # e.g. "--epochs 30" for a local dry run
KROOT = os.environ.get('KAGGLE_ROOT', '/kaggle')

bundle = Path(glob.glob(f'{KROOT}/input/**/locus_bundle.npz', recursive=True)[0])
script = Path(glob.glob(f'{KROOT}/input/**/locus_ctr.py', recursive=True)[0])
work = Path(f'{KROOT}/working'); jobs_dir = work / 'jobs'; final = work / 'out_1d'
jobs_dir.mkdir(exist_ok=True); final.mkdir(exist_ok=True)

n_gpu = torch.cuda.device_count()
workers = max(1, n_gpu * WORKERS_PER_GPU) if n_gpu else max(1, os.cpu_count() or 1)
print('bundle', bundle, '| GPUs', n_gpu, [torch.cuda.get_device_name(i) for i in range(n_gpu)], '| CPUs', os.cpu_count(), '| workers', workers, flush=True)
subprocess.run(['nvidia-smi'], check=False)

jobs = [(m, w, s) for m in MODELS for w in WDS for s in SEEDS]
t0 = time.time()


def run(args):
    k, (m, w, s) = args
    out = jobs_dir / f'{m}_wd{w}_s{s}'
    env = dict(os.environ, OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
    if n_gpu:
        env['CUDA_VISIBLE_DEVICES'] = str(k % n_gpu)
    cmd = [sys.executable, '-u', str(script), '--bundle', str(bundle), '--output', str(out),
           '--models', m, '--wds', w, '--seeds', s, '--device', 'cuda' if n_gpu else 'cpu', *EXTRA]
    with open(out.with_suffix('.log'), 'w') as log:
        rc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, env=env).returncode
    print(f'[{time.time()-t0:7.0f}s] {m:16s} wd {w} seed {s}: exit {rc}', flush=True)
    return m, w, s, rc


with ThreadPoolExecutor(workers) as pool:
    results = list(pool.map(run, enumerate(jobs)))

failed = [r for r in results if r[3] != 0]
rows = []
for d in sorted(jobs_dir.glob('*/locus_*/seed*')):
    dest = final / d.parent.name / d.name
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copytree(d, dest, dirs_exist_ok=True)
    r = json.loads((d / 'results.json').read_text())
    rows.append(f"{r['model']}\t{r['wd']:g}\t{r['seed']}\t{r['validation_macro_nll']:.5f}\t{r['train_macro_nll']:.5f}\t{r['best_epoch']}\t{r['seconds']}\t{r['parameters']}")
(final / 'summary.tsv').write_text('model\twd\tseed\tvalidation_macro_nll\ttrain_macro_nll\tbest_epoch\tseconds\tparameters\n' + '\n'.join(sorted(rows)) + '\n')
for log in jobs_dir.glob('*.log'):
    shutil.copy(log, final / log.name)
(final / 'run_info.json').write_text(json.dumps({'gpus': n_gpu, 'workers': workers, 'jobs': len(jobs), 'failed': failed,
                                                  'wall_seconds': round(time.time() - t0, 1)}, indent=1) + '\n')
with tarfile.open(work / 'out_1d.tar.gz', 'w:gz') as tar:
    tar.add(final, arcname='out_1d')
shutil.rmtree(jobs_dir)
print(open(final / 'summary.tsv').read())
print('failed jobs:', failed, '| wall seconds', round(time.time() - t0))
