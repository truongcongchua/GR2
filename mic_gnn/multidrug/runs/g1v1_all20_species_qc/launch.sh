#!/bin/bash
# 2026-11-12: G1 v1 design (context_graph/, previously meropenem only) re-run on all 20 drugs so that
# no graph / G1 v1 / G1 v2 / G1 v2 gated can be compared on the same split, encoder, head and budget.
# Graph: context_graph/k3_seed42 converted by convert_v1_context.py (all ~5.2k proteins are nodes, k=3).
# No-graph baseline for v1 = meanmax_set in runs/g1v2_all20_species_qc. Train/validation only; test never read.
cd /media/data3/users/luongdth/KLEBSIELLA
PY=/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python
O=mic_gnn/multidrug/runs/g1v1_all20_species_qc
G=mic_gnn/multidrug/runs/g1v2_all20_species_qc
echo "$(date) waiting for point_species_qc grid to free the GPU"
while pgrep -f "runs/point_species_qc" > /dev/null; do sleep 120; done
echo "$(date) start"
for s in 42 43 44; do
  $PY -u mic_gnn/multidrug/train.py --context mic_gnn/multidrug/ctx_v1_k3_seed42 --output $O --configs v1_real v1_noedges v1_shuffled --seeds $s > $O/seed$s.log 2>&1 &
  sleep 30
done
wait
echo "$(date) grid finished"
$PY mic_gnn/multidrug/vme_compare.py \
  --config "no_graph_meanmax=$G/meanmax_set" --config "v1_noedges=$O/v1_noedges" --config "v1_shuffled=$O/v1_shuffled" --config "v1_real=$O/v1_real" \
  --config "no_graph_attn=$G/attn_set" --config "v2_noedges=$G/attn_noedges" --config "v2_shuffled=$G/attn_shuffled" --config "v2_real=$G/attn_real" \
  --config "v2gate_noedges=$G/gate2ir_noedges" --config "v2gate_shuffled=$G/gate2ir_shuffled" --config "v2gate_real=$G/gate2ir_real" \
  --pair no_graph_meanmax:v1_real --pair v1_noedges:v1_real --pair v1_shuffled:v1_real \
  --pair v1_real:v2_real --pair v1_real:v2gate_real --pair v2gate_noedges:v2gate_real \
  --output $O/compare_v1_v2 > $O/compare_v1_v2.log 2>&1
echo "$(date) comparison finished"
