"""Kaggle runner: re-run the 6 missing (nodeset, mode, fold, seed) jobs of the family-0-seed experiment (prior v3), all in parallel on every GPU.
Repo = link farm: files of the idea10-r1 dataset (symlinks) overlaid with the current multidrug/*.py and runs/rank_prior_v3 from the overlay dataset."""
import glob, os, shutil, subprocess, sys, tarfile, time
from pathlib import Path
import torch
K = Path('/kaggle'); work = K/'working'
def root(pattern, exclude=None):
    hits = [p for p in glob.glob(f'{K}/input/**/{pattern}', recursive=True) if not exclude or exclude not in p]
    return Path(hits[0])
base = root('mic_gnn/multidrug/train_big.py', 'overlay').parents[2]
ov = root('mic_gnn/multidrug/runs/rank_prior_v3/selected_T1.pt').parents[4]
repo = work/'repo'
for p in base.rglob('*'):
    d = repo/p.relative_to(base)
    if p.is_dir(): d.mkdir(parents=True, exist_ok=True)
    else: d.parent.mkdir(parents=True, exist_ok=True); d.symlink_to(p)
for p in ov.rglob('*'):
    if p.is_file():
        d = repo/p.relative_to(ov); d.parent.mkdir(parents=True, exist_ok=True)
        if d.is_symlink() or d.exists(): d.unlink()
        shutil.copy(p, d)
out = work/'fam0seed'; logs = work/'logs'; out.mkdir(exist_ok=True); logs.mkdir(exist_ok=True)
JOBS = [('T1', 'real', 4, 43), ('T1', 'noedges', 3, 42), ('T2', 'noedges', 3, 44), ('T2', 'noedges', 4, 42), ('T3', 'real', 2, 43), ('T3', 'noedges', 4, 44)]
n_gpu = torch.cuda.device_count(); print('GPUs', n_gpu, [torch.cuda.get_device_name(i) for i in range(n_gpu)], flush=True)
t0 = time.time()
def launch(i):
    ns, m, f, s = JOBS[i]
    env = dict(os.environ, CUDA_VISIBLE_DEVICES=str(i % n_gpu), OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
    cmd = [sys.executable, '-u', str(repo/'mic_gnn/multidrug/train_big.py'), '--output', str(out), '--prior', str(repo/'mic_gnn/multidrug/runs/rank_prior_v3'),
           '--nodesets', ns, '--modes', m, '--folds', str(f), '--seeds', str(s), '--threads', '1']
    return subprocess.Popen(cmd, cwd=repo, env=env, stdout=(logs/f'job{i}.log').open('a'), stderr=subprocess.STDOUT)
procs = []
for i in range(len(JOBS)):
    procs.append(launch(i)); time.sleep(45)          # each loads ~4 GB at start
for attempt in range(2):
    for i, p in enumerate(procs):
        code = p.wait(); print(f'[{time.time()-t0:.0f}s] job {i} {JOBS[i]} exit {code}', flush=True)
        if code: procs[i] = launch(i)
for p in procs: p.wait()
for f in out.rglob('best.pt'): f.unlink()
with tarfile.open(work/'fam0seed.tar.gz', 'w:gz') as t: t.add(out, arcname='fam0seed'); t.add(logs, arcname='logs')
shutil.rmtree(repo)
print(f'done in {time.time()-t0:.0f}s', flush=True)
