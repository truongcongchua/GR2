# VME / ME: idea 1d (Kaggle, v1) so với G1 và ML-GCN

Split `exploratory_species_qc_seed42`, **validation** (164 isolate, 2122 cặp R, 844 cặp S, bỏ nhóm I), trung bình 3 seed (42–44).
Định nghĩa giống `sir.py`: μ làm tròn về nấc pha loãng, so với ngưỡng CLSI 2017; dự đoán I không tính là lỗi.
Output Kaggle tải lại ngày 2026-11-12, sha256 của `out_1d.tar.gz` trùng bản cũ (f19eb9e9…), tức chưa có version mới.

Script: `mic_gnn/multidrug/vme_compare.py`. Số đầy đủ: `vme_me_compare.{tsv,json,log}` (tất cả 16 cấu hình 1d + 14 G1 + 5 ML-GCN + XGB/locus local), `vme_me_compare_pm.{tsv,json,log}` (thêm G1 có đột biến điểm `runs/point_species_qc`).

- *pooled*: gộp toàn bộ cặp (bị nhóm beta-lactam lấn át).
- *macro*: trung bình theo thuốc.
- *macro_rel*: chỉ tính 12 thuốc có ≥10 R và ≥10 S ở validation.

## Bảng chính

| Cấu hình | macro NLL | VME pooled | ME pooled | VME macro | ME macro | VME macro_rel | ME macro_rel |
|---|---|---|---|---|---|---|---|
| 1d `mlp` wd1e-3 | **0.604** | 0.039 | 0.068 | 0.086 | 0.156 | 0.076 | 0.135 |
| 1d `gdcn` wd1e-3 | 0.605 | 0.034 | 0.074 | 0.077 | 0.160 | 0.068 | 0.141 |
| 1d `dcnv2` wd1e-3 | 0.619 | 0.032 | 0.081 | 0.075 | 0.166 | 0.066 | 0.149 |
| 1d `fignn` wd1e-4 | 0.630 | 0.040 | 0.152 | 0.094 | 0.259 | 0.096 | 0.244 |
| 1d `additive` wd1e-3 | 0.640 | 0.043 | 0.051 | 0.085 | 0.136 | 0.083 | 0.103 |
| G1 `attn_set` | 0.669 | 0.112 | 0.113 | 0.170 | 0.207 | 0.235 | 0.197 |
| G1 `gate2ir_noedges` | 0.639 | 0.095 | 0.083 | 0.124 | 0.158 | 0.204 | 0.151 |
| G1 `gate2ir_real` | 0.655 | 0.085 | 0.128 | 0.122 | 0.230 | 0.197 | 0.221 |
| G1 `attn_real_mol` | 0.655 | 0.048 | 0.139 | 0.062 | 0.223 | 0.102 | 0.239 |
| G1 + điểm `attn_set_pm` | 0.664 | 0.087 | 0.137 | 0.128 | 0.197 | 0.184 | 0.218 |
| G1 + điểm `gate2ir_noedges_pm` | 0.705 | 0.111 | 0.148 | 0.167 | 0.282 | 0.253 | 0.244 |
| ML-GCN `mlgcn_class` | 0.709 | 0.138 | 0.085 | 0.152 | 0.146 | 0.219 | 0.156 |
| XGB d2 + điểm (local, tham chiếu) | 0.559 | 0.039 | 0.050 | 0.079 | 0.105 | 0.070 | 0.114 |

## Paired bootstrap theo isolate (1000 lần; âm = 1d ít lỗi hơn)

| 1d `mlp` wd1e-3 so với | VME pooled | ME pooled | VME macro_rel | ME macro_rel |
|---|---|---|---|---|
| G1 `attn_set` | −0.074 [−0.092, −0.055] | −0.045 [−0.061, −0.028] | −0.159 | −0.062 |
| G1 `gate2ir_noedges` (G1 tốt nhất) | −0.056 [−0.069, −0.043] | −0.015 [−0.029, −0.002] | −0.128 | −0.017 [−0.040, +0.008] |
| G1 + điểm `attn_set_pm` | −0.048 [−0.063, −0.033] | −0.068 [−0.087, −0.050] | −0.107 | −0.083 |
| ML-GCN `mlgcn_class` | −0.099 [−0.121, −0.076] | −0.017 [−0.031, −0.002] | −0.142 | −0.021 [−0.046, +0.005] |

## VME tách theo nhóm thuốc (pooled; VME/ME)

| Nhóm | 1d `mlp` | G1 `attn_set` | G1 `gate2ir_noedges` | G1+điểm `attn_set_pm` | ML-GCN `class` |
|---|---|---|---|---|---|
| carbapenem | 0.09/0.04 | 0.12/0.03 | 0.09/0.04 | 0.06/0.04 | 0.09/0.03 |
| cephalosporin | 0.02/0.16 | 0.03/0.15 | 0.02/0.14 | 0.01/0.25 | 0.13/0.07 |
| penicillin+ức chế | 0.01/0.16 | 0.01/0.20 | 0.01/0.14 | 0.01/0.26 | 0.01/0.35 |
| monobactam | 0.01/0.30 | 0.03/0.37 | 0.02/0.30 | 0.01/0.30 | 0.12/0.30 |
| aminoglycoside | **0.19**/0.03 | 0.49/0.02 | 0.36/0.02 | 0.38/0.03 | 0.31/0.04 |
| fluoroquinolone | **0.01**/0.06 | 0.10/0.06 | 0.12/0.06 | 0.08/0.06 | 0.13/0.06 |
| khác (tet, SXT, nitro) | **0.06**/0.05 | 0.29/0.34 | 0.25/0.17 | 0.25/0.35 | 0.26/0.17 |

Phần lớn chênh lệch đến từ hai thuốc. **Gentamicin** (74 R / 82 S): VME 0.23 ở 1d so với 0.96 (`attn_set`), 0.98 (`gate2ir_noedges`), 0.81 (`attn_set_pm`), 0.79 (ML-GCN). **Tetracycline** (74/76): 0.14 so với 0.87 / 0.67 / 0.76 / 0.56. Nghĩa là gần như mọi isolate kháng gentamicin/tetracycline đều bị G1 và ML-GCN đoán là nhạy. Carbapenem và beta-lactam thì gần như ngang nhau.

## Ghi chú

- Cả 16 cấu hình 1d đều có VME pooled 0.03–0.06, thấp hơn mọi cấu hình G1 / ML-GCN chạy trên gene không có biểu diễn phân tử. `attn_real_mol` là ngoại lệ ở VME (0.048), nhưng ME của nó cao.
- Các mô hình tương tác (`fignn`, `autoint`) có ME cao (0.14–0.16), chủ yếu do ciprofloxacin/levofloxacin và nhóm khác. `mlp`, `gdcn`, `additive` cân bằng hơn.
- Thêm đột biến điểm vào G1 (`_pm`) chỉ giảm VME một phần: aminoglycoside từ 0.49 xuống 0.38, gentamicin vẫn 0.81. Vậy khoảng cách với 1d **không chỉ do đột biến điểm**. Giả thuyết (chưa kiểm): biểu diễn gene của G1 làm mờ các gene aac(3)/aac(6')/tet(A)… so với cột nhị phân riêng của 1d. Cần kiểm tra các gene này có trong tập node G1 không và attention lên chúng ra sao.
- Grid `point_species_qc` vẫn đang chạy: `gate2ir_real_pm` mới có 2 seed, `gate2ir_shuffled_pm` chưa có seed nào.
- Đây là validation, vốn đã dùng cho early stopping và để chọn cấu hình. Chỉ có 164 isolate. Nhiều thuốc có <10 S (cefazolin, ceftriaxone, ceftazidime, cefuroxime, ampicillin(_sulbactam), aztreonam, nitrofurantoin) nên ME của chúng rất nhiễu, ví dụ ceftriaxone ME 1.00 ở 1d chỉ ứng với 6 isolate S.
