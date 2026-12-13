#!/bin/bash
# 2026-11-12: same configs as G1 gated / ML-GCN plus the AMRFinder point-mutation vector ('_pm'), 3 seeds on GPU.
# Old runs (runs/g1v2_all20_species_qc, runs/mlgcn_species_qc) are untouched and were re-verified with
# verify_old_runs.py (max abs diff 1.6e-8). Train/validation only; test is never read.
cd /media/data3/users/luongdth/KLEBSIELLA
PY=/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python
O=mic_gnn/multidrug/runs/point_species_qc
G=mic_gnn/multidrug/runs/g1v2_all20_species_qc
M=mic_gnn/multidrug/runs/mlgcn_species_qc
CFGS="attn_set_pm gate2ir_noedges_pm gate2ir_real_pm gate2ir_shuffled_pm attn_set_molid_pm mlgcn_class_pm mlgcn_shuffled_pm"
for s in 42 43 44; do
  $PY -u mic_gnn/multidrug/train.py --context mic_gnn/multidrug/ctx_r5_seed42 --output $O --configs $CFGS --seeds $s > $O/seed$s.log 2>&1 &
  sleep 20
done
wait
echo "$(date) grid finished"
$PY mic_gnn/multidrug/paired_bootstrap.py --a $G:attn_set --b $O:attn_set_pm --b $G:gate2ir_noedges --json $O/bootstrap_vs_attn_set.json > $O/bootstrap_vs_attn_set.txt 2>&1
$PY mic_gnn/multidrug/paired_bootstrap.py --a $O:gate2ir_noedges_pm --b $O:gate2ir_real_pm --b $O:gate2ir_shuffled_pm --b $O:attn_set_pm --json $O/bootstrap_g1.json > $O/bootstrap_g1.txt 2>&1
$PY mic_gnn/multidrug/paired_bootstrap.py --a $O:mlgcn_shuffled_pm --b $O:mlgcn_class_pm --b $O:attn_set_molid_pm --json $O/bootstrap_mlgcn.json > $O/bootstrap_mlgcn.txt 2>&1
echo "$(date) bootstrap finished"
