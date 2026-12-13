# 03. Mô hình và cách đánh giá

Cập nhật 13/12/2026. Trước: [02. Xử lý genome](02_XU_LY_GENOME_DAC_TRUNG.md). Sau: [04. Kết quả](04_KET_QUA.md), [05. Hướng tiếp theo](05_HUONG_TIEP_THEO.md).

## 1. Mô hình hiện tại: `graph+dropnode+bins`

Một mô hình cho cả 20 thuốc. Mỗi chủng đi qua phần mã hóa **một lần**; mỗi thuốc có một vector riêng; phần đầu ra dùng chung cho mọi thuốc.

```text
MỘT CHỦNG
  node = family trong tập T1 (~71 mỗi chủng) + node đột biến điểm pm:
  vector đầu vào mỗi node: [biến thể 242][embedding CNN 128][cờ 12][family][allele] + cờ node (AMR, MGE, mép contig) + log số bản
        │
  ① Encoder dùng chung (Linear + ReLU) → h (64 chiều)
  ② Nhánh đồ thị G1: 2 lớp truyền tin trên cạnh "gene nằm cạnh nhau" (cổng theo cạnh, LayerNorm)
     ghép kiểu cổng: u = h + σ(W[h‖c]) ⊙ proj(c)     (giữ vector gốc, bối cảnh chỉ cộng thêm)
  ③ DropNode 0,2: lúc học, giấu ngẫu nhiên 20% node của mỗi chủng
        ▼
  ④ Gộp theo thuốc: attention 4 head, câu hỏi q_d sinh từ vector thuốc → z_{i,d}
THUỐC: one-hot 20 chiều → MLP → e_d
        ▼
  ⑤ Đầu ra "bins": MLP([z_{i,d} ‖ e_d]) → xác suất cho từng nấc pha loãng của thuốc d
```

- **Nhánh đồ thị không tạo vector riêng.** Nó chỉ sửa vector của node rồi đưa chung vào bước gộp.
- **Ghép kiểu cổng là bắt buộc.** Bản đầu ghép kiểu thay thế (u = c) làm vector KPC gần trùng vector transposase bên cạnh (cosine 0,39 → 0,75–0,91), và VME carbapenem lên 81% ([04, mục 2](04_KET_QUA.md#2-đa-thuốc-trên-split-cũ-1112112026)).
- **Đầu ra theo nấc (bins)** thay cho phân phối Normal: MIC có thể có hai đỉnh (ví dụ imipenem, ciprofloxacin), Normal một đỉnh không biểu diễn được.
- Mã: `mic_gnn/multidrug/big_model.py` (`BigGraphModel`), huấn luyện `train_big.py`. Đường cũ (G1 trên đồ thị riêng từng chủng) là `model.py` / `train.py`.

## 2. Hàm mất mát

**Mất mát là NLL (log-likelihood âm) có xét nhãn kiểm duyệt:** mô hình bị phạt theo xác suất nó đặt vào khoảng chứa MIC thật.

| Nhãn | Xác suất cần lớn |
|---|---|
| exact z | P(MIC rơi vào nấc z), tức khoảng (z−1, z] |
| ≤ u | P(MIC ≤ u) = tổng xác suất các nấc ≤ u |
| > l | P(MIC > l) |

- **Trung bình theo thuốc trước, rồi trung bình đều 20 thuốc** (macro), để thuốc nhiều nhãn không lấn át (`train.py: flat_nll, batch_loss`, dùng chung cho `train_big.py`). Cặp thiếu nhãn bị bỏ qua.
- Bản Normal cũ (`graph_model/mic_loss.py: normal_mic_nll`) dùng công thức mật độ cho exact và log-CDF cho nhãn kiểm duyệt. Khi so đầu ra theo nấc với đầu ra Normal phải dùng **NLL theo khoảng** (exact z tính như khoảng (z−1, z]), vì mật độ và xác suất không so trực tiếp được.
- **Ngân sách chung:** AdamW, lr 10⁻³, batch 16 chủng, tối đa 120 epoch, dừng sớm sau 20 epoch không cải thiện, width 64, 3 seed (42–44). Chọn epoch tốt nhất theo macro NLL validation. **VME/ME không vào loss, không dùng chọn epoch.**

## 3. Chỉ số

| Chỉ số | Nghĩa | Ghi chú |
|---|---|---|
| **Macro NLL theo khoảng** ↓ (chính) | NLL trung bình từng thuốc, rồi trung bình đều 20 thuốc | Tách thêm phần từ nhãn exact và phần từ nhãn kiểm duyệt |
| M0 | Đoán theo phân bố MIC train của từng thuốc, không nhìn genome | Mốc 0,844 (split cũ) |
| **VME** | Chủng kháng bị đoán nhạy / tổng chủng kháng | Lỗi nguy hiểm nhất (bệnh nhân nhận thuốc vô dụng) |
| **ME** | Chủng nhạy bị đoán kháng / tổng chủng nhạy | Thuốc có ít chủng nhạy thì ME rất nhạy với vài lỗi |
| MAE, EA | Trên nhãn exact; EA = lệch ≤ 1 nấc | Validation ít nhãn exact |
| AUC trong nhóm | Khả năng **xếp hạng** kháng trên nhạy, không phụ thuộc vạch gọi | Dùng để phân biệt "mô hình tốt hơn" với "chỉ dời vạch" |

**Cách tính VME/ME:** nhãn thật từ `sir_labels.tsv` (CLSI 2017, **bỏ nhóm I**); dự đoán = **trung vị** phân phối MIC dự đoán so với ngưỡng (`multidrug/sir.py`). Báo kèm số chủng R/S; nhóm dưới 10 chủng rất nhiễu. Mô hình Normal học theo khoảng phải cộng 0,5 nấc vào μ trước khi so (nếu không, VME/ME lệch vì quy ước).

**Đọc kết quả theo thuốc (F1, đã chốt).** Mô hình cho xác suất từng nấc. Luật chuẩn đọc ở trung vị (q = 0,5). F1 cho mỗi thuốc một phân vị q riêng (q < 0,5 thì ít gọi kháng hơn), **chọn trên 4 fold còn lại** rồi áp lên fold thứ 5. Quy tắc chọn: ME thấp nhất với VME của thuốc tăng không quá 1 điểm. F1 không đổi nhãn hay ngưỡng CLSI, chỉ đổi cách đọc con số dự đoán (giống bù sai số của một nhiệt kế luôn đo cao). Luôn báo cả số ở q = 0,5. Script `me_noenz_check/f1_quantile.py` (cần `probs.tsv`, tạo bằng `train_big.py --predict-only`).

**Mốc ngoài để đối chiếu, không so trực tiếp:**
- Nguyen 2018 (XGBoost, cùng dữ liệu, CLSI, 10 fold ngẫu nhiên): EA 92%, VME 3,1%, ME 3,7%. Ryu 2024 (CNN) trích lại các số này; CNN của Ryu đạt VME 3,4%, ME 13,1%. Fold ngẫu nhiên dễ hơn nhiều so với fold Mash, vì cùng dòng có ở cả train lẫn test.
- Ngưỡng chấp nhận cho thiết bị kháng sinh đồ (FDA 2009, CLSI M52): ME < 3%; VME cận trên khoảng tin cậy ≤ 7,5% (FDA) hoặc < 3% (M52); CA, EA ≥ 90%. EUCAST chưa đặt ngưỡng cho dự đoán từ genome. Dự án theo cách đo CLSI/FDA, dùng FDA làm mục tiêu tham khảo.

## 4. Quy tắc nhận một cấu hình

Áp dụng cho mọi so sánh từ 20/11/2026:

1. **Mục tiêu:** macro NLL theo khoảng thấp hơn mốc ở **≥ 4/5 fold Mash**, hiệu trung bình **≤ −0,01**, mỗi fold 3 seed. Mốc chạy **cùng lượt** (cùng máy, cùng code).
2. **Cổng VME:** VME tổng không tăng quá **1 điểm %**, không nhóm thuốc nào tăng quá **3 điểm %**. ME báo kèm, không chặn.
3. **Trước khi chốt vào cấu hình cuối:** paired bootstrap theo fold (`me_noenz_check/paired_bootstrap_folds.py`): lấy mẫu lại chủng trong từng fold 2.000 lần, cho khoảng tin cậy 95% của hiệu. Khoảng này không gồm nhiễu seed.
4. **Đối chứng bắt buộc cho đồ thị:** cạnh thật phải thắng **cả** "không cạnh" (cùng nhánh, cùng tham số, tắt truyền tin) **và** "cạnh xáo trộn". Thắng mô hình không có nhánh đồ thị chưa đủ, vì có thể chỉ do cờ node hoặc thêm tham số.
5. **Đối chứng cho chọn node/đặc trưng:** phải thắng tập ngẫu nhiên cùng kích thước (random-k).
6. **Báo theo nhóm thuốc** và theo tập con: ST chưa gặp ở train, allele chưa gặp ở train.
7. **Ngưỡng đặt trước khi xem số.** Phân tích thêm sau khi thấy số phải ghi rõ là phân tích bổ sung.

**Độ lạc quan chung của số CV:** epoch tốt nhất được chọn bằng chính fold đang chấm, nên số tuyệt đối hơi lạc quan; hiệu giữa cấu hình vẫn công bằng. Mọi quyết định đều dùng cùng 5 fold. **Số báo cáo cuối phải đo trên test, chạy một lần.**

**Kết quả trên split cũ** (validation 164 chủng, trước 18/11/2026) chọn chỉ theo NLL, chưa qua cổng VME, không so trực tiếp với số 5 fold Mash.

## 5. Tên cấu hình

Quy tắc: `<nền>+<thay đổi>+...`, theo thứ tự nền → điều chuẩn → đầu ra. Tập node (T1, all) là tiền tố thư mục (`T1_real_<tên>`), không nằm trong tên. `train_big.py --configs` nhận cả tên mới lẫn tên cũ; thư mục đã chạy giữ tên cũ.

| Tên | Tên cũ trong code | Nghĩa | Kết quả |
|---|---|---|---|
| `set` | `setonly` | Chỉ tập protein, không đồ thị (đường `train_big`) | mốc |
| `graph` | `base` | G1 trên đồ thị to, đầu ra Normal | mốc cũ |
| `graph+dropnode` | `d3_node` | + DropNode 0,2 | nhận |
| `graph+dropnode+interval` | `node_int` | Normal, loss theo khoảng | thua E1 |
| **`graph+dropnode+bins`** | **`e1_disc`** | **+ đầu ra theo nấc (E1). Nền hiện tại** | **nhận** |
| `graph+bins` | `e1_nodrop` | E1 không DropNode | thua |
| `graph+dropnode+mix2` | `e2_mix` | Hỗn hợp hai Gaussian | loại |
| `graph_noctx+dropnode+bins` | `noctx` | Không bối cảnh nào | đối chứng A5 |
| `neighbour_bag(+_shuffled)+dropnode+bins` | `nbr_bag(_perm)` | Túi láng giềng thay truyền tin (A5) | loại |
| `graph+dropnode_bg`, `_bg_0.4` | `f4`, `f4_hi` | DropNode chỉ giấu node nền (F4) | loại |
| `graph+locus_linear` / `_mlp` / `_poe` | `d1_lin` / `d1_mlp` / `d1_poe` | Thêm nhánh locus kiểu Wide & Deep (D1) | loại |
| `locus_only` | `wide_only` | Chỉ MLP trên cột locus (Idea 1d) | ngang G1 |
| `set+graph` | `hyb` | Lai tập + đồ thị | loại |
| `graph+drug_hier`, `+class_bias` | `b1`, `b3` | Vector thuốc phân cấp; độ lệch attention lớp gene × thuốc | loại |
| `graph+din_attn`, `+gated_attn` | `c3`, `c4` | Hàm attention khác | loại |
| `graph+famdrop`, `graph+ema` | `d3_fam`, `ema` | Bỏ embedding family; trung bình trượt trọng số | loại |
| `graph+typed_edges`, `+pm_edges` | `a1_types`, `a1_pm`, `a1_full` | Cạnh có kiểu; nối `pm:` vào gene chứa nó (A1) | loại |
| `graph+dropnode+soft_gate(…)` | `gate`, `gate_perm`, `gate_nopen`, `gate_hi` | Núm mở mềm theo prior | loại |
| `graph+dropnode+drug_mask_bio` / `_rand0–2` | `mask_bio` / `mask_r0–2` | Mặt nạ node cố định theo thuốc 14/6 | hòa |
| `graph+dropnode+drug_gate_learned(_shuffled)` | `gl(_perm)` | Núm học được theo (node, thuốc) | quá khớp |
| `graph+catalogaa`, `graph+dropnode+bins+catalogaa` | `abs_aa`, `e1_abs` | Amino acid tuyệt đối tại vị trí danh mục (V1) | loại |
| `graph+dropnode+bins+profile_linear` / `_mlp` (`_shuffled`) | `prof_lin` / `prof_mlp` (`_perm`) | Hồ sơ cơ chế làm đầu vào (chẩn đoán) | chẩn đoán |
| `graph+dropnode+bins+knn_profile` / `+knn_gate` | `knn_blend0/nested` / `knn_blend05/gate_full` | Trộn sau với láng giềng theo hồ sơ (Idea 11, chỉ tham chiếu) | tham chiếu |

Đường cũ (`train.py`): `attn_set` (= `set` cũ, one-hot), `attn_real` (G1 ghép thay thế), `gate1_*`, `gate2ir_*` (G1 ghép cổng 1 hoặc 2 lớp), hậu tố `_real` / `_shuffled` / `_noedges` / `_mol` / `_group` / `_pm`; `mlgcn_*` (đồ thị 20 thuốc).

## 6. Bản đồ code

| Việc | File |
|---|---|
| Đồ thị to, tập node | `multidrug/build_big_graph.py`, `rank_nodes_prior.py`, `build_pm_host.py` |
| Mô hình, huấn luyện (đường chính) | `multidrug/big_model.py`, `train_big.py` (`CONFIGS`, `--cv`, `--fold`, `--predict-only`, `--shard i/n`) |
| Đường cũ | `multidrug/data.py`, `model.py`, `train.py`, `drug_graph.py` |
| Loss | `graph_model/mic_loss.py`; `multidrug/train.py: flat_nll, batch_loss` |
| So cấu hình | `kaggle_idea10/screen_report.py --metric interval --base <tên>`, `me_noenz_check/paired_bootstrap_folds.py`, `compare_cv.py`, `report_big.py` |
| VME/ME, F1, AUC | `multidrug/sir.py`, `me_noenz_check/f1_quantile.py`, `auc_by_drug.py`, `me_noenz*.py` |
| Phân tích lỗi, kiểm tra rẻ | `multidrug/data_check/` (`error_budget.py`, `blend_cv.py`, `assembly_check.py`, `ablate_inputs.py`, `ablate_variant_blocks.py`, `idea13_check*.py`, `knn_blend*.py`) |
| Kaggle | `multidrug/kaggle_idea10/` (`run_idea10.py`, `kernel_*`) |
| Kiểm thử | `multidrug/test_big_graph.py`, `test_multidrug.py` |

```bash
PY=/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python
cd mic_gnn/multidrug
# 5 fold Mash × 3 seed trên CPU, chia 4 tiến trình
$PY train_big.py --output runs/<ten_luot> --nodesets T1 --modes real \
    --configs graph+dropnode+bins <cau_hinh_moi> --device cpu --allow-cpu --threads 1 --shard 0/4
$PY kaggle_idea10/screen_report.py runs/<ten_luot> --metric interval --base e1_disc
$PY me_noenz_check/paired_bootstrap_folds.py --a runs/<moc> --b runs/<moi>
```

Mỗi lượt lưu `config.json`, `results.json`, `predictions.tsv`, `probs.tsv` (đầu ra theo nấc) theo `fold*/seed*/`; checkpoint không nằm trong git.
