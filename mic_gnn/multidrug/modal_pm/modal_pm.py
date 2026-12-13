"""Modal app: the ML-GCN group of the point-mutation grid ('_pm' configs), one GPU container per seed.

Same train.py as the server, same split, same budget; only the hardware differs (Modal A10G vs server RTX 2080 Ti),
so the three configs that are compared with each other (attn_set_molid_pm, mlgcn_class_pm, mlgcn_shuffled_pm) all run
here. The volume holds train + validation data only (labels filtered, no test isolates); see upload.sh.

  modal run --detach mic_gnn/multidrug/modal_pm/modal_pm.py          # start (keeps running if this shell exits)
  modal volume get klebsiella-pm runs/point_species_qc_modal <local dir>   # fetch results
"""
import modal

CONFIGS = ['attn_set_molid_pm', 'mlgcn_class_pm', 'mlgcn_shuffled_pm']
SEEDS = [42, 43, 44]
GPU = 'T4'

app = modal.App('klebsiella-pm')
vol = modal.Volume.from_name('klebsiella-pm')
image = modal.Image.debian_slim(python_version='3.12').pip_install(
    'torch==2.5.1', 'numpy==2.1.3', extra_index_url='https://download.pytorch.org/whl/cu121')


@app.function(image=image, gpu=GPU, volumes={'/data': vol}, timeout=8 * 3600)
def train_seed(seed: int):
    import os, subprocess, threading, time
    root = '/data/KLEBSIELLA'; out = '/data/runs/point_species_qc_modal'
    os.makedirs(out, exist_ok=True)
    env = dict(os.environ, AMR_TXT='/data/amr_txt')
    cmd = ['python', '-u', f'{root}/mic_gnn/multidrug/train.py', '--inputs', f'{root}/mic_gnn/shared_encoder/exploratory_seed42',
           '--context', f'{root}/mic_gnn/multidrug/ctx_r5_seed42', '--output', out, '--configs', *CONFIGS, '--seeds', str(seed)]
    stop = threading.Event()

    def commit_loop():                       # persist finished configs even if the container is interrupted later
        while not stop.wait(600):
            vol.commit()
    threading.Thread(target=commit_loop, daemon=True).start()
    with open(f'{out}/seed{seed}.log', 'w') as log:
        subprocess.run(['nvidia-smi'], stdout=log, stderr=subprocess.STDOUT)
        rc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, env=env, cwd=root).returncode
    stop.set(); vol.commit()
    return seed, rc, time.time()


@app.local_entrypoint()
def main():
    for seed, rc, _ in train_seed.map(SEEDS):
        print('seed', seed, 'exit', rc)
