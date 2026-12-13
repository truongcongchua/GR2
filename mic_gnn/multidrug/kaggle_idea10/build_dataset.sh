#!/bin/bash
# Stage the files train_big.py needs (train + validation inputs only) into one folder and upload it as a Kaggle dataset.
#   bash mic_gnn/multidrug/kaggle_idea10/build_dataset.sh [create|version]
set -e
R=/media/data3/users/luongdth/KLEBSIELLA
S=/media/data3/users/luongdth/kaggle_stage/idea10
mkdir -p $S/repo/baselines $S/repo/mic_gnn/{graph_model,shared_encoder/exploratory_seed42,multidrug/runs/rank_prior_v2,data/targets,data/splits}
cp $R/baselines/run_m6.py $S/repo/baselines/
cp $R/mic_gnn/graph_model/mic_loss.py $S/repo/mic_gnn/graph_model/
cp $R/mic_gnn/shared_encoder/*.py $S/repo/mic_gnn/shared_encoder/
for f in corpus.pt protein_graphs.pt variant_features.npy variant_scaler.npz sequence_embeddings.npy; do cp -n $R/mic_gnn/shared_encoder/exploratory_seed42/$f $S/repo/mic_gnn/shared_encoder/exploratory_seed42/; done
cp $R/mic_gnn/multidrug/*.py $R/mic_gnn/multidrug/drug_features.npz $R/mic_gnn/multidrug/locus_all.npz $S/repo/mic_gnn/multidrug/
mkdir -p $S/repo/mic_gnn/multidrug/big_graph_k3 $S/repo/mic_gnn/multidrug/ctx_r5_seed42
cp -n $R/mic_gnn/multidrug/big_graph_k3/big_graph.pt $S/repo/mic_gnn/multidrug/big_graph_k3/
mkdir -p $S/repo/mic_gnn/multidrug/big_graph_k3_pm && cp $R/mic_gnn/multidrug/big_graph_k3_pm/{pm_host.pt,metadata.json} $S/repo/mic_gnn/multidrug/big_graph_k3_pm/
cp -n $R/mic_gnn/multidrug/ctx_r5_seed42/{context_graphs.pt,metadata.json} $S/repo/mic_gnn/multidrug/ctx_r5_seed42/
cp $R/mic_gnn/multidrug/runs/rank_prior_v2/selected_T*.pt $S/repo/mic_gnn/multidrug/runs/rank_prior_v2/
cp $R/mic_gnn/data/targets/{mic_targets.tsv,antibiotic_catalog.tsv} $S/repo/mic_gnn/data/targets/
cp -r $R/mic_gnn/data/splits/mash_cv5_seed42 $S/repo/mic_gnn/data/splits/
cp $R/mic_gnn/multidrug/kaggle_idea10/dataset-metadata.json $S/
du -sh $S
[ -n "$1" ] && kaggle datasets $1 -p $S --dir-mode zip ${2:+-m "$2"}
