# multidrug: mô hình 20 kháng sinh (hiện hành)

Kiến trúc, loss, chỉ số và kết quả: [tài liệu 03](../../docs/03_MO_HINH_KET_QUA.md). G1 v2, đặc trưng thuốc, xếp hạng node: [tài liệu 02](../../docs/02_XU_LY_GENOME_DAC_TRUNG.md). Mọi lượt chạy trên cả 20 thuốc, train + validation của split Mash; **test chưa đọc**.

## File

| File | Việc |
|---|---|
| `data.py`, `model.py`, `train.py` | Nạp dữ liệu; `MultiDrugModel` (encoder, G1, cổng, attention theo thuốc, head), `DrugGCN`; huấn luyện, `CONFIGS`, `--drugs` để chạy một nhóm thuốc |
| `build_amr_context.py` | Dựng G1 v2 (bán kính 5 gene quanh AMR/MGE) → `ctx_r5_seed42/` |
| `build_drug_features.py`, `drug_smiles.tsv`, `drug_features.npz` | Đặc trưng thuốc (one-hot, nhóm, Morgan); `drug_graph.py`: đồ thị thuốc cho ML-GCN |
| `report.py`, `sir.py`, `vme_me_report.py`, `vme_compare.py` | M0, `analysis.md`, bảng VME/ME (`table2_vme_me.tsv`); `paper_table2_reference.tsv` là số của Ryu 2024 |
| `paired_bootstrap.py` | So hai cấu hình trên cùng isolate, CI 95% theo nhóm thuốc (không gồm nhiễu seed) |
| `diagnose_g1.py`, `carbapenem_compare.py`, `precheck_interactions.py`, `precheck_lineage_shift.py`, `verify_old_runs.py` | Chẩn đoán G1, so 1 thuốc với 20 thuốc, kiểm tra trước Idea 1d và Idea 8 |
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
$PY mic_gnn/multidrug/rank_nodes_mi.py && $PY mic_gnn/multidrug/check_mi_ranking.py
$PY mic_gnn/multidrug/rank_nodes_prior.py --workers 10 --output mic_gnn/multidrug/runs/<thu_muc_moi>
$PY mic_gnn/multidrug/test_multidrug.py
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
| `rank_mi/` (v1: `rank_mi_v1/`), `rank_prior_v2/` (v1 có lỗi đột biến điểm: `rank_prior/`) | Idea 9 |

Mỗi lượt có `config.json`, `results.json` theo seed, `analysis.md`. Checkpoint, `predictions.tsv`, `selected_*.pt` không nằm trong git.

## Giới hạn

- 2 isolate train thiếu trong `protein_graphs.pt` (22.177 thay vì 22.215 cặp train).
- Cờ AMR chỉ có cho lời gọi AMRFinder nối được (~80,5%); cờ MGE từ regex trên chú thích Bakta. IS phổ biến nên ~11% protein vẫn nằm trong G1 v2.
- Chỉ so các lượt cùng phần cứng (máy chủ, Kaggle); `vme_compare.py` yêu cầu cùng tập thuốc.
