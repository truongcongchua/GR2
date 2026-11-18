# G1 v2 và mô hình đa thuốc (20 kháng sinh)

**Quy ước dự án (từ 11/11/2026):** mọi thí nghiệm, chẩn đoán và đối chứng chạy trên cả 20 kháng sinh. Phân tích theo một thuốc, nhóm thuốc hoặc gene cơ chế (ví dụ carbapenemase) chỉ là phân tầng của kết quả đa thuốc, không phải kết quả chính.

Triển khai bốn thay đổi sau chẩn đoán G1 (lượt 11/11/2026). Chạy trên GPU; train và validation của split `exploratory_species_qc_seed42` (nhóm Mash, tránh mẫu gần trùng). **Test chưa đọc.**

| Thay đổi | Cách làm | File |
|---|---|---|
| Thu hẹp G1 | Giữ gene trong bán kính 5 gene (cùng contig) quanh gene AMR (AMRFinder, liên kết CDS chính xác) và gene phần tử di động; cạnh nối gene cách nhau ≤3 hạng. Trung vị 566 node và 2.736 cạnh có hướng mỗi isolate (trước: ~5.157 protein, ~30.000 cạnh). | `build_amr_context.py` |
| Làm giàu node | Cờ lớp AMRFinder (β-lactam, aminoglycoside, quinolone, tetracycline, sulfonamide, trimethoprim, fosfomycin, phenicol, macrolide, efflux/multidrug, khác), phân lớp carbapenem/cephalosporin, đột biến điểm, stress, virulence; cờ MGE từ chú thích Bakta (integrase, transposase/IS, recombinase, tiếp hợp/mobilization). | như trên |
| Pooling theo thuốc | Sau G1, mỗi thuốc có một truy vấn attention (4 head) chọn protein trên toàn bộ ~5.000 protein; so với mean/max chung. Trọng số attention được lưu (`attention_top.tsv`, mục `attention` trong `results.json`). | `model.py` |
| Một mô hình, 20 thuốc, loss có xét cận | Mỗi isolate đi qua encoder một lần; head chung nhận (vector theo thuốc, biểu diễn thuốc); NLL có xét cận chỉ trên cặp có nhãn, trung bình theo thuốc rồi theo thuốc; μ = trung bình exact train của thuốc + độ lệch học được. | `train.py` |
| Biểu diễn thuốc | one-hot theo thuốc (20), one-hot theo nhóm (7), hoặc fingerprint Morgan (bán kính 2, 1.024 bit, log-count; thuốc phối hợp cộng fingerprint các thành phần) qua cùng một MLP. SMILES từ PubChem lưu ở `drug_smiles.tsv`. | `build_drug_features.py`, `drug_features.npz` |

## Cấu hình (cùng ngân sách: lr 0,001, batch 16, tối đa 120 epoch, patience 20, seed 42–44, width 64)

`meanmax_set` (mốc), `attn_set`, `attn_noedges`, `attn_shuffled`, `attn_real`, `meanmax_real`, `attn_real_group`, `attn_real_mol`. Xem `CONFIGS` trong `train.py`.
Đối chứng đồ thị giữ nguyên ý nghĩa: `no_edges` giữ cùng đặc trưng node (gồm cờ) nhưng tắt truyền tin; `shuffled` hoán vị danh tính gene (kèm cờ) trong subgraph, giữ cấu trúc cạnh. Kết luận về bối cảnh gene chỉ lấy từ `attn_real` so với `attn_noedges` và `attn_shuffled`.
Chọn checkpoint bằng **macro NLL validation theo thuốc**.

**Sửa G1 theo ego/neighbor separation (12/11/2026):** tham số mới của `MultiDrugModel`: `fusion` (`replace`: thay vector gốc như bản đầu; `gated`: \(u = h + \text{cổng}\cdot\text{chiếu}(c)\), không thay \(h\), cổng khởi tạo gần đóng), `ctx_layers` (số lớp truyền tin) và `ctx_alpha` (initial residual kiểu GCNII). Cấu hình mới: `gate1_{real,noedges,shuffled}` (1 lớp) và `gate2ir_{real,noedges,shuffled}` (2 lớp, α = 0,2). `results.json` ghi thêm `context_stats` (cosine giữa gene kề nhau trước/sau bối cảnh, độ mở cổng) và `report.py` in bảng theo dõi làm mịn cùng bảng NLL theo nhóm thuốc tách theo có/không gene cơ chế của chính nhóm. Test: `test_multidrug.py` (cổng đóng thì kết quả trùng `set_only`).

## Cách chạy

```bash
PY=/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python
# SMILES/fingerprint (RDKit chỉ cần khi dựng lại; train không cần)
$PY mic_gnn/multidrug/build_amr_context.py --output mic_gnn/multidrug/ctx_r5_seed42      # ~3 phút
$PY -u mic_gnn/multidrug/train.py --context mic_gnn/multidrug/ctx_r5_seed42 --output mic_gnn/multidrug/runs/g1v2_all20_species_qc --configs attn_real
$PY mic_gnn/multidrug/report.py --run mic_gnn/multidrug/runs/g1v2_all20_species_qc --context mic_gnn/multidrug/ctx_r5_seed42
$PY mic_gnn/multidrug/test_multidrug.py
```

## VME / ME (Table 2 của Ryu và cộng sự, Sci Rep 2024)

`report.py` thêm bảng VME, ME theo thuốc và gộp (`All`) cho mọi cấu hình, tính từ `predictions.tsv` (không cần train lại): `runs/<run>/table2_vme_me.tsv` và mục cuối `analysis.md`. Nhãn thật từ `data/targets/sir_labels.tsv` (tạo bằng `mic_gnn/scripts/build_sir_labels.py` từ `/media/data/biodataset/KlebsiellaPneumoniae/Labels/`), bỏ nhóm I; ngưỡng CLSI 2017 ở `data/targets/sir_breakpoints.tsv` (cefazolin dùng ngưỡng đường tiết niệu vì nhãn có sẵn theo ngưỡng đó). Cột XGBoost/8-mer/10-mer CNN chép từ bài (`paper_table2_reference.tsv`, CLSI 2023): chỉ tham chiếu.

## Giới hạn cần nhớ

- 1.306 isolate (train 1.142, validation 164): 2 isolate train của split gốc (1.144) không có trong `protein_graphs.pt`, nên 22.177 thay vì 22.215 cặp train; validation đủ 3.161 cặp.
- Cờ AMR chỉ có cho các lời gọi AMRFinder liên kết được với CDS duy nhất, chính xác (45.473/56.453 ≈ 80,5%); lời gọi không liên kết không bị coi là âm tính. Cờ MGE dựa vào chú thích văn bản của Bakta (regex), có thể gộp hoặc bỏ sót.
- Subgraph hiện lấy 116 gene di động mỗi isolate làm seed trung bình; IS phổ biến nên ~11% protein vẫn nằm trong G1.
- Split vẫn là thăm dò: lineage giao nhau giữa train/validation (xem README split), validation nhỏ; chưa kết luận tổng quát hóa sang dòng mới.
- Chưa có: mô hình riêng từng thuốc để đối chứng "học chung", phân tầng theo có/không gene cơ chế, bootstrap theo nhóm, XGBoost M1/M2 đa thuốc.

## Chẩn đoán: vì sao cạnh thật làm tệ hơn (`diagnose_g1.py`, kết quả `runs/g1v2_all20_species_qc/diagnose_g1.json`)

- Thiệt hại tập trung ở isolate có carbapenemase (37/164): meropenem NLL 2,57 (`attn_real`) so với 1,42 (`attn_set`), 1,59 (`attn_noedges`); imipenem 2,29 so với 1,40.
- **Làm mịn quá mức (oversmoothing):** cosine giữa hai đầu mỗi cạnh G1 tăng từ ~0,39 (trước lớp context) lên 0,75–0,91 sau 2 lớp truyền tin; không cạnh chỉ 0,28–0,35. Vector KPC gần như trùng với vector transposase/IS bên cạnh.
- Attention cho meropenem trên node carbapenemase (isolate carb+): `attn_set` 0,067 (≈370 lần đồng đều), `attn_noedges` 0,026, `attn_real` 0,000.
- Mô hình cạnh thật phụ thuộc vào cạnh (tắt cạnh lúc suy luận: macro 0,71 → 1,07–1,46), nên không phải "bỏ qua nhánh".
- Train NLL của `attn_real` không thấp hơn (0,495 so với 0,464 `attn_noedges`): đây là mất thông tin, không chỉ overfit.
- Lý do khả dĩ: thiết kế thay `u[node] = g` bỏ vector gốc của gene, và láng giềng KPC (Tn4401) là gene có mặt cả ở isolate không kháng — đồ thị dị loại (heterophily), nơi truyền tin trung bình hóa làm mất danh tính node.

## ML-GCN trên 20 thuốc và paired bootstrap (12/11/2026)

- `drug_graph.py`: đồ thị thuốc dựng sẵn theo chuyên gia, không tinh chỉnh. Cạnh trọng số 1 giữa hai thuốc cùng nhóm (nhóm `other` không nối với nhau), 0,5 giữa các nhóm β-lactam, có self-loop. Bản `class_shuffled` hoán vị nhãn thuốc với seed 0: giữ nguyên cấu trúc nhưng gán sai thuốc, trùng 52/140 cạnh với đồ thị thật vì khối β-lactam dày.
- `model.py` / `DrugGCN`: `e = e + GCN(A, e)` (2 lớp, residual). `e` vừa là query attention vừa là đầu vào head. Chế độ `learned` dựng ma trận kề bằng softmax trên tích các vector thuốc (kiểu A-GCN).
- Cấu hình mới trong `train.py`, đều dùng nhánh tập (`set_only`) và attention:
  - `attn_set_mol`, `attn_set_molid`: không có đồ thị thuốc. `molid` = fingerprint + one-hot danh tính.
  - `mlgcn_class`, `mlgcn_shuffled`, `mlgcn_learned`: dùng `molid` làm đặc trưng node.
- `paired_bootstrap.py`: so hai cấu hình trên cùng các isolate validation, có tách theo nhóm thuốc, không cần train lại. Khoảng tin cậy chỉ phản ánh nhiễu do lấy mẫu isolate, không gồm nhiễu do seed; cột `per seed` cho thấy phần nhiễu seed.
- Lượt chạy: `runs/mlgcn_species_qc/launch.sh`.

## Xếp hạng node (Idea 9, chưa huấn luyện)

Chi tiết và kết quả: [Idea 9](../../Idea%209%20-%20Xep%20hang%20node%20theo%20MI.md).

| Script | Độ đo | Đầu ra |
|---|---|---|
| `rank_nodes_mi.py`, `check_mi_ranking.py` | B: NMI với nhãn R/S, chỉ trên train; node = family + đột biến điểm `pm:` | `runs/rank_mi/` (v1 cũ: `runs/rank_mi_v1/`) |
| `rank_nodes_prior.py` | F: prior sinh học, không nhãn (AMRFinder + curated + operon + vùng ≤5/15 kb) | `runs/rank_prior_v2/` (v1 có lỗi `pm:`: `runs/rank_prior/`) |

Cả hai ghi `selected_*.pt` = `{sample_id: LongTensor id node}` trong cùng không gian id (`runs/rank_mi/node_names.json`: 16.107 family rồi các node `pm:`).
