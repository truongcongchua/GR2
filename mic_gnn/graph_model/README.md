# graph_model: loss MIC, mapping STRING và graph pilot

| File | Việc |
|---|---|
| `mic_loss.py`, `test_mic_loss.py` | **Loss có xét cận dùng chung cho mọi mô hình**: `normal_mic_nll`, `macro_drug_nll` (xem [tài liệu 03, mục 2](../../docs/03_MO_HINH_KET_QUA.md#2-loss-và-huấn-luyện)) |
| `pilot_mapping.py` | BLASTp protein AMR/VIRULENCE vào STRING (identity ≥ 90%, coverage hai phía ≥ 80%, E ≤ 1e-10); cần `genome_processing/env_amr/` |
| `build_graphs_gpu.py` | Dựng graph STRING mỗi mẫu từ mapping `unique_top` (gộp protein cùng STRING ID), có thể chạy GPU |
| `build_amr_vectors.py` | Vector presence AMR, từ điển chỉ train |
| `run_pilot_baseline.py`, `pilot_baseline_seed42/` | Baseline GCN 30 mẫu pilot (lịch sử; `amr_experiments/run_pilot.py` còn đọc) |
| `pilot_mapping_checked_90_80/` | Mapping pilot đã kiểm tra |
| `continue_mapping.py` | Điều phối mapping toàn bộ (đã dừng) |

```bash
PY=/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python
$PY -m unittest discover -s mic_gnn/graph_model -p 'test_mic_loss.py' -v
# chuỗi "phần 2" (lịch sử): annotation + AMRFinder → mapping → graph → vector AMR; mọi output phải là thư mục mới
$PY mic_gnn/scripts/genome_continue.py
$PY mic_gnn/graph_model/pilot_mapping.py --source full --output mic_gnn/graph_model/mapping_full
$PY mic_gnn/graph_model/build_graphs_gpu.py --mapping mic_gnn/graph_model/mapping_full/mapping.tsv \
    --source mic_gnn/genome_processing/full --output mic_gnn/graph_model/graphs_full --device cuda:0
$PY mic_gnn/graph_model/build_amr_vectors.py --graphs mic_gnn/graph_model/graphs_full \
    --splits mic_gnn/data/splits/exploratory_species_qc_seed42/genome_splits.tsv --output mic_gnn/graph_model/amr_vectors_full
```

`macro_drug_nll` tính trung bình từng thuốc rồi qua thuốc trên tập được đưa vào; nếu dùng minibatch phải kiểm tra trọng số vẫn đúng mục tiêu macro. Snapshot 778 mẫu (`completed_snapshot/`) không nằm trong git.
