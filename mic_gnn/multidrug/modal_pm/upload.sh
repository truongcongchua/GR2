#!/bin/bash
# Upload code + train/validation data for modal_pm.py to the Modal volume 'klebsiella-pm' (mirrors the repo layout).
# Labels: stage/targets/mic_targets.tsv keeps train + validation rows only (6,337 test rows removed).
# AMRFinder: stage/amr_txt has train + validation isolates only. protein_graphs/context graphs contain no test isolates.
set -euo pipefail
cd /media/data3/users/luongdth/KLEBSIELLA
MODAL=/media/data3/users/luongdth/anaconda3/bin/modal
S=mic_gnn/multidrug/modal_pm/stage
V=klebsiella-pm
$MODAL volume create $V 2>/dev/null || true
put() { $MODAL volume put --force $V "$1" "$2"; }
for f in baselines/run_m6.py mic_gnn/graph_model/mic_loss.py mic_gnn/shared_encoder/dual_model.py mic_gnn/shared_encoder/dual_train.py \
         mic_gnn/shared_encoder/train.py mic_gnn/multidrug/data.py mic_gnn/multidrug/model.py mic_gnn/multidrug/train.py \
         mic_gnn/multidrug/drug_graph.py mic_gnn/multidrug/drug_features.npz; do
  put "$f" "/KLEBSIELLA/$f"
done
E=mic_gnn/shared_encoder/exploratory_seed42
for f in corpus.pt protein_graphs.pt variant_features.npy variant_scaler.npz sequence_embeddings.npy input_audit.json; do
  put "$E/$f" "/KLEBSIELLA/$E/$f"
done
C=mic_gnn/multidrug/ctx_r5_seed42
for f in context_graphs.pt metadata.json; do put "$C/$f" "/KLEBSIELLA/$C/$f"; done
put $S/targets/mic_targets.tsv /KLEBSIELLA/mic_gnn/data/targets/mic_targets.tsv
put $S/targets/antibiotic_catalog.tsv /KLEBSIELLA/mic_gnn/data/targets/antibiotic_catalog.tsv
put $S/amr_txt /amr_txt
$MODAL volume ls $V /KLEBSIELLA/mic_gnn/shared_encoder/exploratory_seed42
echo "upload finished"
