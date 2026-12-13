# multidrug: mô hình 20 kháng sinh (hiện hành)

Kiến trúc, loss, chỉ số và kết quả: [tài liệu 03](../../docs/03_MO_HINH_DANH_GIA.md). G1 v2, đặc trưng thuốc, xếp hạng node: [tài liệu 02](../../docs/02_XU_LY_GENOME_DAC_TRUNG.md). Mọi lượt chạy trên cả 20 thuốc, train + validation của split Mash; **test chưa đọc**.

## File

| File | Việc |
|---|---|
| `data.py`, `model.py`, `train.py` | Nạp dữ liệu; `MultiDrugModel` (encoder, G1, cổng, attention theo thuốc, head), `DrugGCN`; huấn luyện, `CONFIGS`, `--drugs` để chạy một nhóm thuốc |
| `build_amr_context.py` | Dựng G1 v2 (bán kính 5 gene quanh AMR/MGE) → `ctx_r5_seed42/` |
| `build_drug_features.py`, `drug_smiles.tsv`, `drug_features.npz` | Đặc trưng thuốc (one-hot, nhóm, Morgan); `drug_graph.py`: đồ thị thuốc cho ML-GCN |
| `report.py`, `sir.py`, `vme_me_report.py`, `vme_compare.py` | M0, `analysis.md`, bảng VME/ME (`table2_vme_me.tsv`); `paper_table2_reference.tsv` là số của Ryu 2024 |
| `analyze_me_genes.py` | Chẩn đoán VME/ME của một cấu hình: isolate nhạy mang lời gọi AMRFinder khớp thuốc (gene, Method), lỗi β-lactam theo enzyme × ST (docs/04 mục 7) |
| `me_noenz_check/` | Kiểm chứng giả thuyết softmax cho ME β-lactam ở isolate không enzyme (docs/04 mục 7)). Chạy trong thư mục đó: `me_noenz.py` (ME, tỉ lệ đoán R so với prior), `me_noenz2.py` (AUC, đặc trưng), `me_noenz3.py` (ảnh hưởng của DropNode/E1), `me_noenz4.py` (theo ST), `f1_sim.py <cấu hình>` (mô phỏng F1), `auc_by_drug.py --runs <thư mục> --base <mốc> --cfg <cấu hình...>` (AUC và VME/ME theo thuốc, bước 1 của kế hoạch 22/11), `paired_bootstrap_folds.py --a <thư mục> --b <thư mục>` (paired bootstrap theo fold, NLL theo khoảng, bước 2), `f1_residual.py --run <thư mục cấu hình bins>` (lỗi còn lại sau F1, docs/04 mục 7), `f1_quantile.py --run <thư mục cấu hình bins>` (F1: phân vị q theo thuốc, chọn chéo fold; cần `probs.tsv` từ `train_big.py --predict-only --configs <tên cũ của thư mục> --output <thư mục chứa cấu hình>`). Cấu hình `f4`, `f4_hi` (DropNode chừa node cơ chế, bước 3) có trong `train_big.py`. **Tên tiếng Anh** (`graph+dropnode+bins` = `e1_disc`…): từ điển mục 13, truyền thẳng vào `--configs`; kết quả ở `runs/cpu_idea10_f4/` |
| `data_check/` | Kiểm tra sau F1 (docs/04 mục 7): `assembly_check.py` (chất lượng lắp ráp, tìm lại gene bla bằng blastn, số bản sao gene từ độ phủ contig), `error_budget.py` (ngân sách lỗi theo hồ sơ cơ chế), `blend_lookup3.py` (trộn P của mô hình với bảng tra theo hồ sơ, luật ba lớp như F1), `blend_cv.py` (cách rẻ làm chặt: w chọn chéo fold, không để nhãn fold đang chấm lọt vào lựa chọn). Idea 11 (đồ thị quần thể isolate): `knn_blend0.py` (láng giềng mềm theo hồ sơ, trộn sau mô hình, các đối chứng), `knn_blend0_nested.py` (bốn biến thể + chọn lồng chéo fold), `knn_blend05.py` (cổng học được, env `gr2`), `knn_blend0_report.py` (theo thuốc, exact, ST chưa gặp); đầu ra `runs/knn_blend0/`, `runs/knn_blend05/`. Chạy từ `mic_gnn/multidrug`: `python data_check/<script> --run runs/cpu_idea10_e/T1_real_e1_disc` |
| `build_profile_features.py`, `profile_all.npz` | Idea 13 thí nghiệm 7: đặc trưng hồ sơ cơ chế không nhãn (X: isolate × phần tử AMRFinder; REL: thuốc × phần tử). `train_big.py --configs prof_lin prof_mlp prof_lin_perm prof_mlp_perm` (nhánh `prof` trong `big_model.py`; `--prof` đường dẫn npz) |
| `data_check/idea13_*.py` | Kiểm tra rẻ Idea 13 (docs/04 mục 9): `idea13_check12.py` (allele chưa gặp, che allele), `idea13_check3.py` (baseline Mash/hồ sơ), `idea13_check4.py` (gyrA×parC), `idea13_check56.py` (allele gần nhất, cạnh tri thức), `idea13_check67.py` (cạnh mịn, khoảng cách láng giềng), `idea13_exp7_subsets.py` (tập con allele/ST lạ). Cần ma trận Mash `mash dist all_genomes.msh` cho kiểm tra 3 và 7' |
| `paired_bootstrap.py` | So hai cấu hình trên cùng isolate, CI 95% theo nhóm thuốc (không gồm nhiễu seed) |
| `diagnose_g1.py`, `carbapenem_compare.py`, `precheck_interactions.py`, `precheck_lineage_shift.py`, `verify_old_runs.py` | Chẩn đoán G1, so 1 thuốc với 20 thuốc, kiểm tra trước Idea 1d và Idea 8 |
| `make_mash_folds.py` | 5 fold theo nhóm Mash (nhóm lớn nhất ghim ở train) → `mic_gnn/data/splits/mash_cv5_seed42/` |
| `build_big_graph.py`, `big_model.py`, `train_big.py`, `test_big_graph.py` | G1 trên đồ thị to: cấu trúc từng isolate (`big_graph_k3/`), mô hình, huấn luyện 5 fold với tập đỉnh `all`/`T1–T3`/`rand_T1–T3`, kiểm thử |
| `build_pm_host.py` → `big_graph_k3_pm/`, `export_locus_all.py` → `locus_all.npz` | Idea 10: nối đỉnh `pm:` vào protein chủ (A1); ma trận locus 1d của mọi isolate (D1, cột chọn theo fold trong `train_big.py`) |
| `kaggle_idea10/` | Idea 10 trên Kaggle 2 × T4: `build_dataset.sh` (dataset), `run_idea10.py` (runner chia shard), `kernel_a1/`, `kernel_r1_seeds/`, `kernel_r2/`, `kernel_r3/` (mỗi đợt một kernel), `screen_report.py` (so theo fold với mốc cùng lượt, VME/ME, cổng). Kết quả: `runs/kaggle_idea10_{r1,r1_3seeds,a1,r2,r3}/screen.md`. Sau `build_dataset.sh version` phải đợi vài phút mới push kernel, nếu không kernel gắn phiên bản dataset cũ |
| `rank_nodes_mi.py`, `check_mi_ranking.py`, `rank_nodes_prior.py` | Idea 9: xếp hạng node theo MI (B) và prior sinh học (F) |
| `xgb_aft.py` | XGBoost AFT (đối chứng) |
| `kaggle_1d/` (Idea 1d, `locus_ctr.py`), `kaggle_carbapenem/`, `kaggle_g1v1/`, `modal_pm/` | Chạy trên Kaggle/Modal; `*-metadata.json` là cấu hình kernel/dataset |
| `test_multidrug.py` | Kiểm thử đơn vị |

## Lệnh

```bash
PY=/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python
$PY mic_gnn/multidrug/build_amr_context.py --output mic_gnn/multidrug/ctx_r5_seed42          # ~3 phút
$PY -u mic_gnn/multidrug/train.py --context mic_gnn/multidrug/ctx_r5_seed42 \
    --output mic_gnn/multidrug/runs/<run_moi> --configs attn_set gate2ir_real gate2ir_noedges gate2ir_shuffled
$PY mic_gnn/multidrug/report.py --run mic_gnn/multidrug/runs/<run_moi> --context mic_gnn/multidrug/ctx_r5_seed42
$PY mic_gnn/multidrug/paired_bootstrap.py --help
# Idea 10: cấu hình mới trên T1 (train_big.py --configs ..., xem CONFIGS); A1 cần --pm-host-nodes
$PY -u mic_gnn/multidrug/train_big.py --output mic_gnn/multidrug/runs/<run_moi> --nodesets T1 --modes real --configs graph graph+locus_linear graph+drug_hier+class_bias
bash mic_gnn/multidrug/kaggle_idea10/build_dataset.sh version "ghi chu"      # cập nhật dataset Kaggle
# chạy trên CPU (mô hình nhỏ: 1 luồng CPU ≈ T4), mỗi tiến trình ~3,7 GB RAM; nhóm E so theo NLL theo khoảng
for i in 0 1 2 3 4 5 6; do OMP_NUM_THREADS=1 nohup $PY -u mic_gnn/multidrug/train_big.py --output mic_gnn/multidrug/runs/<run_moi> --nodesets T1 --modes real \
    --configs graph+dropnode+interval graph+dropnode+bins --device cpu --allow-cpu --threads 1 --shard $i/7 > shard$i.log 2>&1 & done
$PY mic_gnn/multidrug/kaggle_idea10/screen_report.py mic_gnn/multidrug/runs/<run_moi> --metric interval --base graph+dropnode+interval
$PY mic_gnn/multidrug/kaggle_idea10/screen_report.py mic_gnn/multidrug/runs/kaggle_idea10_r1/idea10_r1
$PY mic_gnn/multidrug/rank_nodes_mi.py && $PY mic_gnn/multidrug/check_mi_ranking.py
$PY mic_gnn/multidrug/rank_nodes_prior.py --workers 10 --output mic_gnn/multidrug/runs/<thu_muc_moi>
$PY mic_gnn/multidrug/test_multidrug.py
# đồ thị to + 5 fold Mash (thứ tự: fold → cấu trúc → thống kê → huấn luyện)
$PY mic_gnn/multidrug/make_mash_folds.py --output mic_gnn/data/splits/mash_cv5_seed42
$PY mic_gnn/multidrug/build_big_graph.py --output mic_gnn/multidrug/big_graph_k3
$PY mic_gnn/multidrug/train_big.py --output mic_gnn/multidrug/runs/big_g1_stats --stats-only --nodesets all T1 T2 T3 rand_T1 rand_T2 rand_T3
$PY -u mic_gnn/multidrug/train_big.py --output mic_gnn/multidrug/runs/<run_moi> --nodesets all --modes real noedges --folds 0 --seeds 42
$PY mic_gnn/multidrug/train.py --context mic_gnn/multidrug/ctx_r5_seed42 --cv mic_gnn/data/splits/mash_cv5_seed42 --fold 0 \
    --output mic_gnn/multidrug/runs/<run_moi> --configs attn_set gate2ir_noedges   # hai mốc cũ trên cùng fold
$PY mic_gnn/multidrug/test_big_graph.py
```

## Lượt chạy (`runs/`)

| Thư mục | Nội dung |
|---|---|
| `g1v1_all20_species_qc/`, `g1v2_all20_species_qc/` | G1 v1/v2 và bản cổng (`gate1`, `gate2ir`), `diagnose_g1.json`, `bootstrap_gated.txt` |
| `mlgcn_species_qc/` | ML-GCN, `bootstrap.txt` |
| `point_species_qc/` | Các cấu hình `_pm` (thêm đột biến điểm) |
| `locus_species_qc/kaggle_1d_v1/out_1d/` | Idea 1d, `vme_me_compare.md` |
| `carbapenem_single_species_qc_kaggle_download/compare/` | Một thuốc so với 20 thuốc |
| `precheck_interactions/`, `precheck_lineage_shift/` | Kiểm tra trước Idea 1d và Idea 8 |
| `big_g1_timing/` (lượt đo thời gian, bản mới), `big_g1_timing_oldcode/` (bản cũ dừng ở epoch 14), `big_g1_stats/` (thống kê đỉnh/cạnh theo fold), `big_g1_step1/`, `big_g1_step2/` (lưới bước 1–2), `big_g1_randT1/` (đối chứng random-k cho T1), `baselines_mash_cv5/` (hai mốc cũ `attn_set`, `gate2ir_noedges` trên 5 fold) | G1 trên đồ thị to |
| `rank_mi/` (v1: `rank_mi_v1/`), `rank_prior_v2/` (v1 có lỗi đột biến điểm: `rank_prior/`) | Idea 9 |

Mỗi lượt có `config.json`, `results.json` theo seed, `analysis.md`. Checkpoint, `predictions.tsv`, `selected_*.pt` không nằm trong git.

## Giới hạn

- 2 isolate train thiếu trong `protein_graphs.pt` (22.177 thay vì 22.215 cặp train).
- Cờ AMR chỉ có cho lời gọi AMRFinder nối được (~80,5%); cờ MGE từ regex trên chú thích Bakta. IS phổ biến nên ~11% protein vẫn nằm trong G1 v2.
- Chỉ so các lượt cùng phần cứng (máy chủ, Kaggle); `vme_compare.py` yêu cầu cùng tập thuốc.
