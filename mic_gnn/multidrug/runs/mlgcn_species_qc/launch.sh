#!/bin/bash
# Queued 2026-11-12: wait for G1 gated runs (PIDs 116521 116564 116606), then ML-GCN grid (one process per seed),
# then paired bootstrap reports. Train/validation only; test is never read.
cd /media/data3/users/luongdth/KLEBSIELLA
PY=/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python
O=mic_gnn/multidrug/runs/mlgcn_species_qc
G=mic_gnn/multidrug/runs/g1v2_all20_species_qc
CFGS="attn_set_mol attn_set_molid mlgcn_class mlgcn_shuffled mlgcn_learned"
echo "$(date) waiting for gated runs"
while kill -0 116521 2>/dev/null || kill -0 116564 2>/dev/null || kill -0 116606 2>/dev/null; do sleep 60; done
echo "$(date) gated runs finished"
$PY mic_gnn/multidrug/paired_bootstrap.py --a $G:attn_noedges --b $G:gate1_real --b $G:gate2ir_real --b $G:gate1_noedges --b $G:gate2ir_noedges \
    --json $G/bootstrap_gated_vs_attn_noedges.json > $G/bootstrap_gated.txt 2>&1
for s in 42 43 44; do
  $PY -u mic_gnn/multidrug/train.py --context mic_gnn/multidrug/ctx_r5_seed42 --output $O --configs $CFGS --seeds $s > $O/seed$s.log 2>&1 &
  sleep 20
done
wait
echo "$(date) ML-GCN grid finished"
$PY mic_gnn/multidrug/paired_bootstrap.py --a $O:attn_set_molid --b $O:mlgcn_class --b $O:mlgcn_shuffled --b $O:mlgcn_learned \
    --json $O/bootstrap_vs_attn_set_molid.json > $O/bootstrap.txt 2>&1
$PY mic_gnn/multidrug/paired_bootstrap.py --a $O:mlgcn_shuffled --b $O:mlgcn_class --json $O/bootstrap_class_vs_shuffled.json >> $O/bootstrap.txt 2>&1
$PY mic_gnn/multidrug/paired_bootstrap.py --a $G:attn_set --b $O:attn_set_mol --b $O:attn_set_molid --json $O/bootstrap_drugrepr_vs_attn_set.json >> $O/bootstrap.txt 2>&1
echo "$(date) done"
