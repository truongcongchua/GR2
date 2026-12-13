# 03. Mô hình, đánh giá và kết quả

Cập nhật: **18/11/2026**. Tài liệu 3/3 của luồng chính. Trước: [01. Bài toán và dữ liệu](01_BAI_TOAN_DU_LIEU.md), [02. Xử lý genome và đặc trưng](02_XU_LY_GENOME_DAC_TRUNG.md). Ý tưởng đang thử: các file `Idea …` ở thư mục gốc (mục 8).

**Mọi kết quả dưới đây là thăm dò trên validation** (164 isolate, split Mash, chưa giữ riêng dòng). Test chưa đọc cho mô hình đa thuốc.

## 1. Kiến trúc đa thuốc hiện hành

Một mô hình cho cả 20 thuốc. Mỗi isolate đi qua encoder **một lần**; phía thuốc tạo vector \(e_d\); head dùng chung trả \((\mu_{i,d}, \sigma_{i,d})\) của log₂ MIC. Mã: `mic_gnn/multidrug/model.py` (`MultiDrugModel`, `DrugGCN`).

```text
PHÍA GENE (một isolate, ~5.000 protein)
  mỗi protein p: [biến thể][embedding CNN][cờ chất lượng][family][allele]
        │
  ① Encoder protein dùng chung (Linear + ReLU) ──► h_p (64 chiều)
        ├── protein ngoài G1: u_p = h_p                      (= nhánh tập)
        └── ~566 gene quanh AMR/MGE ──► ② nhánh G1 (tùy chọn)
                 c⁰ = h_p + Linear(cờ node) → truyền tin 1–2 lớp (cổng theo cạnh, residual, LayerNorm) → c_p
                 ghép: thay thế u_p = c_p   hoặc   cổng u_p = h_p + σ(W[h_p‖c_p]) ⊙ proj(c_p)
        ▼
  ③ Pooling theo thuốc: attention 4 head, truy vấn q_d sinh từ e_d:  z_{i,d} = Σ_p a_{p,d} v_p
     (bản đơn giản: mean + max chung cho mọi thuốc)
PHÍA THUỐC (20 thuốc)
  ④ đặc trưng thuốc (one-hot | nhóm | fingerprint | molid) ─ MLP ─► e_d
  ⑤ ML-GCN (tùy chọn): e_d ← e_d + GCN(A, e)   (đồ thị 20 thuốc)
        ▼
  ⑥ Head: MLP([z_{i,d} ‖ e_d]) → Δ, σ ;  μ_{i,d} = (log₂ MIC exact trung bình train của thuốc d) + Δ
  ⑦ Loss: NLL có xét cận, trung bình trong từng thuốc rồi đều trên các thuốc
```

Nhánh G1 **không** tạo vector riêng; nó sửa vector của gene trong đồ thị con rồi đưa chung vào pooling. Sơ đồ có thể chỉnh: `docs/diagrams/kien-truc-tong-the-tuan-2026-11-12.drawio`.

## 2. Loss và huấn luyện

Giả định \(Z \mid \text{genome}, \text{thuốc} \sim \mathcal N(\mu, \sigma^2)\) trên log₂ MIC (`mic_gnn/graph_model/mic_loss.py`, `normal_mic_nll`):

| Nhãn | NLL |
|---|---|
| exact \(z\) | \(\log\sigma + \tfrac12((z-\mu)/\sigma)^2 + \tfrac12\log 2\pi\) |
| cận trên \(z \le u\) | \(-\log\Phi((u-\mu)/\sigma)\) |
| cận dưới \(z > l\) | \(-\log(1-\Phi((l-\mu)/\sigma))\) |
| khoảng \((l,u)\) | \(-\log[\Phi((u-\mu)/\sigma) - \Phi((l-\mu)/\sigma)]\) |

Tính bằng log-CDF ổn định số. Cặp thiếu nhãn bị mask. Loss tổng = trung bình NLL theo cặp trong từng thuốc, rồi trung bình đều trên các thuốc (`macro_drug_nll`; `train.py: batch_loss`), để thuốc nhiều cặp không lấn át. \(2^\mu\) là trung vị MIC, không phải kỳ vọng.

**Ngân sách chung cho mọi cấu hình:** AdamW, lr 10⁻³, batch 16 isolate, tối đa 120 epoch, dừng sớm sau 20 epoch không cải thiện, width 64, seed 42–44. Chọn checkpoint bằng **macro NLL validation**.

## 3. Đánh giá

| Chỉ số | Định nghĩa | Ghi chú |
|---|---|---|
| **macro NLL** ↓ (chính) | NLL trung bình từng thuốc, rồi trung bình đều 20 thuốc | Báo thêm micro NLL và macro bỏ ampicillin, cefazolin, cefuroxime |
| M0 | Dự đoán bằng phân bố MIC train của từng thuốc | Mốc: **0,844** |
| **VME / ME** | VME = isolate kháng bị đoán nhạy / tổng kháng; ME = isolate nhạy bị đoán kháng / tổng nhạy | Bắt buộc trong mọi báo cáo. Nhãn thật `sir_labels.tsv` (CLSI 2017), **bỏ nhóm I**; dự đoán = μ làm tròn về nấc pha loãng gần nhất so với ngưỡng (`sir.py: predicted_class`, `vme_me`). Báo kèm số isolate R/S; nhóm < 10 mẫu rất nhiễu |
| MAE log₂, EA | Trên exact; EA = \(|\hat z - z| \le 1\) | Validation chỉ 554 exact, vài thuốc 1–3 exact |
| Paired bootstrap | `paired_bootstrap.py`: lấy mẫu lại isolate, so hai cấu hình trên cùng isolate, CI 95% toàn bộ và theo nhóm thuốc | CI **không** gồm nhiễu seed |

Tham chiếu: XGBoost của Ryu và cộng sự (Sci Rep 2024, Table 2) VME 3,1%, ME 3,7%, nhưng dùng CLSI 2023 trên toàn bộ dữ liệu, nên chỉ để đối chiếu (`multidrug/paper_table2_reference.tsv`).

**Quy tắc kết luận:**
- Độ lệch chuẩn giữa seed 0,03–0,07; sai khác dưới ~0,04 coi như chưa phân biệt được. Chỉ tin cải thiện khi **cả 3 seed cùng dấu**: với mỗi seed tính hiệu macro NLL (cấu hình mới − cấu hình đối chứng); âm là cấu hình mới tốt hơn (NLL thấp hơn), dương là tệ hơn. "Cùng dấu" nghĩa là cả 3 hiệu đều âm (hoặc đều dương); áp dụng tương tự cho các fold.
- Với mỗi đồ thị, chạy 4 cấu hình cùng kiến trúc và ngân sách: chỉ nhánh tập, không cạnh, cạnh xáo trộn, cạnh thật. **Cạnh thật chỉ có ích khi tốt hơn cả xáo trộn và không cạnh**; tốt hơn mỗi nhánh tập có thể chỉ do cờ node hoặc thêm tham số.
- Chọn node, chọn đặc trưng: phải thắng **random-k cùng kích thước tập của từng isolate**.
- Báo theo thuốc, nhóm thuốc và có/không gene cơ chế chính của nhóm (không chỉ carbapenemase).

## 4. Ký hiệu

| Nhóm ký hiệu | Nghĩa |
|---|---|
| **M0–M6** | Kế hoạch đánh giá cuối: M0 phân bố train; M1 XGBoost gene AMR; M2 XGBoost gene + biến thể + chất lượng; M3 mạng nơ-ron không cạnh; M4 STRING trọng số cố định; M5 cạnh đổi ngẫu nhiên giữ bậc; M6 STRING trọng số học theo mẫu (gate). Chỉ M0 và M6 đã chạy |
| **E1–E4** | Bốn phép thử encoder (meropenem): E1 protein map STRING, không CNN; E2 + CNN; E3 + toàn bộ protein; E4 + truyền tin STRING |
| **A–D** | Hai nhánh (meropenem): A chỉ nhánh tập; B chỉ nhánh STRING; C hai nhánh không cạnh; D hai nhánh có cạnh |
| **G1–G7** | Các loại đồ thị bổ sung (mục 7) |

Tên cấu hình đa thuốc (`CONFIGS` trong `multidrug/train.py`):

| Tên | Pooling | G1 | Cạnh | Ghép | Thuốc | ML-GCN |
|---|---|---|---|---|---|---|
| `attn_set` | attention | tắt | — | — | one-hot | tắt |
| `meanmax_set` | mean + max | tắt | — | — | one-hot | tắt |
| `attn_real` / `_shuffled` / `_noedges` | attention | 2 lớp | thật / xáo trộn / không | thay thế | one-hot | tắt |
| `attn_real_mol`, `attn_real_group` | attention | 2 lớp | thật | thay thế | fingerprint / nhóm | tắt |
| `gate1_*` | attention | 1 lớp | 3 chế độ | cổng | one-hot | tắt |
| `gate2ir_*` | attention | 2 lớp + initial residual (c ← 0,8c + 0,2c⁰) | 3 chế độ | cổng | one-hot | tắt |
| `attn_set_mol` / `attn_set_molid` | attention | tắt | — | — | fingerprint / molid | tắt |
| `mlgcn_class` / `_shuffled` / `_learned` | attention | tắt | — | — | molid | theo nhóm / hoán vị / học được |
| hậu tố `_pm` | | | | | | thêm node đột biến điểm |

## 5. Dòng thời gian kết quả

### 5.1. Giai đoạn chỉ meropenem (lịch sử, trước 11/11/2026)

**M6 v2** (`baselines/`): STRING + biến thể có vị trí + vector AMR/VF, gate đối xứng `sigmoid(MLP([h_u+h_v, |h_u−h_v|, 8 kênh STRING]))`. NLL validation **0,402** (3 seed), nhưng khác đầu vào và kiến trúc nên không so trực tiếp với các lượt sau.

**E1–E4** (`mic_gnn/shared_encoder/`): NLL validation 0,791 / 0,782 / 0,791 / 0,793. Test thăm dò (322 mẫu, 8 exact) 0,393 / 0,388 / 0,476 / 0,444. Không thành phần nào (trình tự, thêm protein, cạnh STRING) được chứng minh có ích; test này đã bị dùng nên không còn độc lập.

**Hai nhánh A–D:** NLL 0,544 / 0,870 / 0,679 / 0,724. A (chỉ nhánh tập) tốt nhất. **Chẩn đoán STRING** (08/11): nhánh STRING chỉ thấy ~65 protein, không có carbapenemase; 46% cạnh có ở ≥ 90% isolate; tắt cạnh lúc suy luận đổi NLL < 0,04. Kết luận: "STRING ở dạng này không thể có ích", chưa phải "STRING vô ích".

**G1 v1** (toàn bộ protein, k = 3): chỉ nhánh tập 0,531, không cạnh 0,562, xáo trộn 0,532, cạnh thật 0,528; chênh nhỏ hơn nhiễu seed. Bối cảnh quanh KPC gần như hằng định: 40 dạng láng giềng, hai dạng chính là cùng transposon `tnpA–tnp–istB–tnp–tnp–DUF305` theo hai chiều.

### 5.2. Đa thuốc, G1 v2 (11/11/2026)

`runs/g1v2_all20_species_qc/`. macro NLL validation, 3 seed:

| Cấu hình | macro NLL |
|---|---:|
| M0 | 0,844 |
| `meanmax_set` | 0,673 ± 0,018 |
| `attn_set` | 0,669 ± 0,032 |
| `attn_noedges` | 0,671 ± 0,028 |
| `attn_shuffled` | 0,660 ± 0,013 |
| `attn_real` | 0,711 ± 0,017 |
| `meanmax_real` | 0,683 ± 0,018 |
| `attn_real_group` | 0,855 ± 0,019 |
| `attn_real_mol` | 0,655 ± 0,036 |

Cạnh thật **tệ hơn** không cạnh (+0,039, CI 0,023–0,056), chủ yếu ở carbapenem (+0,261). Attention theo thuốc ngang mean/max.

**Chẩn đoán** (`diagnose_g1.py`): **làm mịn quá mức**. Cosine giữa hai gene kề nhau tăng từ ~0,39 lên 0,75–0,91 sau 2 lớp; vector KPC gần như trùng vector transposase bên cạnh. Attention của meropenem trên node KPC: 0,067 (`attn_set`), 0,000 (`attn_real`). Train NLL không thấp hơn, tức mất thông tin chứ không phải overfit. Nguyên nhân: thiết kế thay thế bỏ vector gốc, trong đồ thị dị loại (láng giềng KPC cũng có ở isolate nhạy).

### 5.3. Sửa G1 bằng cổng (12/11/2026)

| Biến thể | cạnh thật | xáo trộn | không cạnh |
|---|---:|---:|---:|
| `gate1` | 0,666 ± 0,007 | 0,684 ± 0,018 | 0,653 ± 0,030 |
| `gate2ir` | 0,655 ± 0,013 | 0,651 ± 0,025 | **0,639 ± 0,032** |

Giữ vector gốc sửa được thiệt hại (cosine còn 0,50–0,55; VME carbapenem 81% → 15%), nhưng **cạnh thật vẫn không hơn không cạnh** (`gate2ir_real − gate2ir_noedges` = +0,015, CI −0,002 đến 0,034). Không đầu tư thêm vào truyền tin trên G1 ở dạng này.

### 5.4. ML-GCN: đồ thị giữa 20 thuốc (12/11/2026)

Đồ thị dựng sẵn (`drug_graph.py`): trọng số 1 giữa thuốc cùng nhóm, 0,5 giữa các nhóm β-lactam, self-loop. Phía gene chỉ dùng nhánh tập.

| Cấu hình | macro NLL |
|---|---:|
| `attn_set` (one-hot) | 0,669 ± 0,032 |
| `attn_set_mol` | 0,762 ± 0,018 |
| `attn_set_molid` | 0,723 ± 0,070 |
| `mlgcn_class` | 0,709 ± 0,047 |
| `mlgcn_shuffled` | 0,705 ± 0,035 |
| `mlgcn_learned` | 0,722 ± 0,029 |

ML-GCN không có ích: đồ thị đúng ngang đồ thị hoán vị (+0,004). **Fingerprint tệ hơn one-hot** trong nhánh tập (+0,093), mâu thuẫn với bảng 5.2; không ghi "fingerprint tốt hơn one-hot" vào báo cáo.

### 5.5. VME / ME (validation, 3 seed, theo cặp isolate–thuốc)

| Cấu hình | VME | ME | VME carbapenem | VME aminoglycoside |
|---|---:|---:|---:|---:|
| Số cặp R / S | 2.122 | 844 | 69 | 272 |
| `attn_set` | 11,2% | 11,3% | 12,1% | 10,0% |
| `attn_noedges` | 9,8% | 13,1% | 27,5% | 9,1% |
| `attn_real` | 11,2% | 14,8% | **81,2%** | 5,5% |
| `gate2ir_noedges` | 9,5% | 8,3% | 8,7% | 11,5% |
| `gate2ir_real` | 8,5% | 12,8% | 15,0% | 8,0% |
| `mlgcn_class` | 13,8% | 8,5% | 8,7% | 13,0% |
| **Idea 1d, MLP trên tập locus** | **3,9%** | **6,8%** | xấp xỉ G1 | |
| *XGBoost (Ryu 2024, tham chiếu)* | *3,1%* | *3,7%* | | |

**Idea 1d** (`kaggle_1d/locus_ctr.py`, chạy Kaggle): mỗi isolate là vector trạng thái của một tập locus nhỏ chọn trên train (gene AMRFinder + vị trí đột biến điểm), qua các mô hình kiểu dự đoán click quảng cáo: additive, MLP, DCN-V2, GDCN, AutoInt. MLP (wd 10⁻³): macro NLL 0,604, VME 0,039 / ME 0,068; GDCN 0,034 / 0,074. VME thấp hơn mọi cấu hình G1/ML-GCN, CI không chứa 0. Khác biệt chủ yếu ở **gentamicin** (VME 0,23 so với 0,79–0,98) và **tetracycline** (0,14 so với 0,56–0,87); thêm đột biến điểm vào G1 (`_pm`) không thu hẹp khoảng cách. Chi tiết: [Idea 1d](../Idea%201d%20-%20Tuong%20tac%20dac%20trung%20tren%20tap%20locus.md).

ME của nhóm "khác" cao (17–36%) do trimethoprim/sulfamethoxazole: 84% isolate nhạy bị đoán kháng ở cả `attn_set` lẫn `gate2ir_real`.

### 5.6. Một thuốc so với 20 thuốc (13/11/2026)

`train.py --drugs`, Kaggle (`kaggle_carbapenem/`, kết quả `runs/carbapenem_single_species_qc_kaggle_download/compare/`). Học riêng từng carbapenem **tệ hơn** học chung: VME meropenem `attn_set` 31% (1 thuốc) so với 7,6% (20 thuốc); `gate2ir_real` 70,5% so với 28,6% (hai seed sụp về toàn S). Chỉ so với lượt 20 thuốc chạy cùng phần cứng Kaggle.

### 5.7. Kiểm tra dòng (Idea 8, 12/11/2026)

`runs/precheck_lineage_shift/`. Validation có 103/164 ST258; quan hệ gene → kiểu hình ổn định giữa dòng ở gentamicin, tetracycline, meropenem, trimethoprim/sulfamethoxazole, nhưng có đường tắt theo dòng (ST258 kháng tobramycin 94% kể cả khi không có cơ chế; `ompK35_E42RfsTer47` có ở 100% ST258). Chi tiết: [Idea 8](../Idea%208%20-%20Tong%20quat%20hoa%20sang%20dong%20chua%20gap.md).

### 5.8. Xếp hạng node (Idea 9, 16–18/11/2026, chưa huấn luyện)

Đã có tập node theo MI (độ đo B) và prior sinh học (độ đo F); chưa huấn luyện. Xem [tài liệu 02, mục 6.3](02_XU_LY_GENOME_DAC_TRUNG.md#63-tập-node-đã-xếp-hạng-idea-9-chưa-huấn-luyện) và [Idea 9](../Idea%209%20-%20Xep%20hang%20node%20theo%20MI.md).

## 6. Kết luận hiện tại

1. **Chưa có bằng chứng** đồ thị gene (STRING, G1) hay đồ thị thuốc (ML-GCN) cải thiện macro NLL so với nhánh tập. Lý do chung đã đo: cạnh gần như giống nhau ở mọi isolate, nên truyền tin chỉ là một phép biến đổi cố định.
2. Mô hình tập locus nhỏ (Idea 1d) cho VME/ME thấp nhất trong các mô hình của dự án, nhờ chủ yếu gentamicin và tetracycline; vẫn cao hơn tham chiếu XGBoost.
3. Học chung 20 thuốc tốt hơn học riêng (ít nhất ở carbapenem).
4. Mọi số liệu chủ yếu đo trên ST258 đã gặp; chưa có kết quả trên split giữ riêng dòng.

## 7. Các loại đồ thị đã đề xuất

Một đồ thị chỉ có thể giúp khi (i) có node cho gene quyết định kháng thuốc, (ii) cạnh khác nhau giữa isolate, (iii) mang tín hiệu nhánh tập chưa có. Đồ thị phải dựng chỉ từ train.

| Mã | Đồ thị | Trạng thái |
|---|---|---|
| G1 | Bối cảnh gene trên contig | Đã thử v1, v2, cổng: cạnh thật không hơn đối chứng |
| G2 | Pangenome Panaroo chiếu xuống isolate | Chưa làm (cạnh cùng loại thông tin với G1) |
| G3 | Tri thức cơ chế kháng | Gộp vào Idea 1d / prior F của Idea 9 |
| G4 | STRING mở rộng ra toàn inventory | Chưa làm (tốn BLASTp toàn bộ) |
| G5 | Đồng chọn lọc hiệu chỉnh theo dòng | Chưa làm, dễ rò dòng |
| G6 | Plasmid/replicon | Chưa làm, cần công cụ gom plasmid; số bản sao gene chủ yếu là dấu vết dòng (Idea 8) |
| G7 | Đồ thị giữa các isolate | Chỉ dùng đối chiếu rủi ro rò dòng |

Assembly phân mảnh (trung vị 108 contig) nên gene plasmid hay nằm trên contig ngắn; "thiếu láng giềng vì sát mép" khác "không có láng giềng".

## 8. Việc tiếp theo và các ý tưởng

| Ý tưởng | File | Trạng thái |
|---|---|---|
| Tổng hợp ý tưởng từ lĩnh vực khác | [Idea từ lĩnh vực khác](../Idea%20từ%20lĩnh%20vực%20khác.md) | Danh mục ưu tiên |
| 1a. Hệ gợi ý isolate × thuốc | [Idea 1a](../Idea%201a%20-%20Recommender%20isolate%20x%20thuoc.md) | Phân tích; mô hình hiện tại đã là recommender dựa trên nội dung |
| 1d. Tương tác đặc trưng trên tập locus | [Idea 1d](../Idea%201d%20-%20Tuong%20tac%20dac%20trung%20tren%20tap%20locus.md) | Đã chạy, tốt nhất về VME/ME |
| 8. Tổng quát hóa sang dòng chưa gặp | [Idea 8](../Idea%208%20-%20Tong%20quat%20hoa%20sang%20dong%20chua%20gap.md) | Kiểm tra xong; chọn mô hình và báo cáo theo dòng |
| 9. Xếp hạng node, đồ thị to | [Idea 9](../Idea%209%20-%20Xep%20hang%20node%20theo%20MI.md), [Độ đo A–F](../Độ%20đo%20xếp%20hạng%20node%20protein.md) | Đã chọn node, chưa huấn luyện |

**Kế hoạch thí nghiệm kế tiếp (đang thống nhất, 18/11/2026; chưa chạy): G1 trên "đồ thị to".**

- **Đồ thị to = một đồ thị chung + masking.** Tập đỉnh và tập cạnh cố định, đánh số một lần; mỗi isolate bật một phần đỉnh và cạnh. Như vậy cùng một gene luôn có cùng chỉ số đỉnh ở mọi isolate (yêu cầu của người hướng dẫn). Mỗi isolate có tập cạnh khác nhau là đúng ý muốn, không phải lỗi của G1 cũ: lỗi cũ là chỉ số **đỉnh** không dùng chung.
- **Đỉnh là family (+ đột biến điểm `pm:`), không phải protein.** Đếm trên 1.142 isolate train, quy tắc cạnh G1 (cùng contig, cách ≤ 3 gene):

  | Cách đặt đỉnh | Đỉnh / isolate | Cạnh / isolate | Đỉnh đồ thị chung | Cạnh đồ thị chung | Mỗi isolate dùng | Cạnh validation chưa có ở train |
  |---|---:|---:|---:|---:|---:|---:|
  | Protein vật lý | 5.144 | 14.893 | 5.892.753 | không có cạnh chung | 0,09% | 100% |
  | Trình tự aa giống hệt | 5.142 | 14.891 | 141.511 | 632.918 | 3,6% | 10,4% |
  | **Family** | 5.111 | 14.807 | **16.107** | **78.227** | **32%** | **1,0%** |

  Protein vật lý chỉ thuộc một isolate, nên đồ thị chung trên protein thực chất vẫn là mỗi isolate một đồ thị riêng. Trình tự giống hệt quá thưa (đổi một aa là thành đỉnh mới). Family gộp các biến thể của cùng gene vào một đỉnh; thông tin biến thể vẫn nằm trong đặc trưng đỉnh (vector biến thể, embedding chuỗi, allele của từng isolate). Bậc trung vị của đỉnh family là 7; đỉnh bậc cao nhất khoảng 120–180 (ví dụ `tnp~~~insB` 137).
- **Cạnh:** tập cạnh chung = mọi cặp family từng nằm kề nhau (≤ 3 gene, cùng contig) ở isolate train. Quy tắc bật: mỗi isolate chỉ bật cạnh mà **hai gene thật sự kề nhau trong genome của nó**, đặc trưng cạnh lấy từ isolate đó. Không bật theo "có mặt cả hai đầu", vì khi đó hai gene phổ biến luôn được nối, cạnh gần như hằng số như STRING.
- **Ba chi tiết khi chuyển từ protein sang family:**
  1. **Gộp nhiều bản cùng family trong một isolate thành một đỉnh.** Một chủng có thể có 2+ bản của cùng gene (transposase nhiều bản trên plasmid, gene nhân đôi); mỗi bản là một protein có vector riêng. Chỉ khoảng 33/5.144 protein mỗi isolate (< 1%) bị gộp. Các cách đã cân nhắc:

     | Cách | Ưu | Nhược |
     |---|---|---|
     | **Trung bình vector + đặc trưng log(1 + số bản)** (đã chốt 18/11/2026) | Đơn giản, ổn định; vẫn biết có mấy bản | Nếu chỉ một bản mang biến thể quan trọng, tín hiệu bị pha loãng |
     | Max theo từng chiều | Giữ tín hiệu mạnh nhất | Mất số bản, dễ nhiễu |
     | Attention trong family (học trọng số từng bản) | Linh hoạt, ít tham số | Thêm một bước học |
     | Giữ từng bản làm đỉnh con, dùng chung id family | Không mất thông tin | Không còn "một family một đỉnh", gần lại đồ thị riêng từng chủng |

     Cạnh trùng (nhiều cặp bản kề nhau) gộp thành một cạnh: khoảng cách nhỏ nhất, thêm số lần kề nhau. Hướng sau: nếu phân tích cho thấy số bản hoặc một bản cụ thể quan trọng với thuốc nào đó, thử attention trong family.
  2. **Cạnh lạ** (cặp kề nhau ở validation/test chưa từng gặp ở train; 1,0% cạnh validation): **giữ, xử lý như cạnh bình thường** ở bước 1–2. Lý do: G1 không học tham số riêng cho từng cạnh, cổng của cạnh tính từ vector hai đỉnh và đặc trưng cạnh, nên cạnh lạ vẫn tính được; cạnh lấy từ genome của chính isolate (dữ liệu đầu vào, không phải nhãn), nên không rò rỉ. Bỏ cạnh lạ sẽ mất thông tin thật của chủng mới, và mất nhiều hơn ở test nếu gặp dòng lạ. Nếu bước 3 học tham số riêng cho từng cạnh, gán cạnh lạ vào một loại "cạnh lạ" có embedding riêng. Báo tỷ lệ cạnh lạ trong mọi lượt.
  3. **Bỏ family số 0** (tên rỗng). Panaroo gom protein thành family; protein không gom được (protein validation/test không đạt ngưỡng BLAST với reference train, một ít protein train Panaroo không giữ) được gán số 0 làm chỗ giữ tạm "chưa biết family". Đây là một giỏ chứa nhiều protein không liên quan, không phải một gene. Nếu làm đỉnh, nó nối với 4.004 family (tin truyền qua nó là hỗn hợp vô nghĩa) và hành xử khác nhau giữa train (0,5% protein) và validation (3%). Bỏ nó mất khoảng 0,5% protein train, không mất gene nào có tên.
- **Lọc tần suất: không lọc** (đã chốt 18/11/2026). Cơ chế đã cân nhắc: với mỗi đỉnh (family hoặc `pm:`), đếm số isolate train **mang** nó; đỉnh có ở dưới 5 isolate train bị bỏ khỏi tập đỉnh (chỉ dùng train, không dùng nhãn; với 5 fold thì đếm lại trong từng fold). Tác động trên 1.142 isolate train:

  | Tập đỉnh | Trước lọc | Sau lọc ≥ 5 | Mất trung bình mỗi isolate |
  |---|---:|---:|---:|
  | Toàn bộ | 16.199 | 10.789 | 0,2% |
  | T0 | 165 | 83 | 1,6% |
  | T1 | 331 | 224 | 0,4% |
  | T2 | 802 | 634 | 0,6% |
  | T3 | 1.609 | 1.359 | 0,6% |

  Đỉnh bị bỏ trong T0 là gene và đột biến kháng thuốc hiếm mà mạnh: blaFOX5, blaDHA1 (AmpC, kháng cephalosporin), blaOXA2, floR, ermB; đột biến làm hỏng porin ompK35 (carbapenem, cephalosporin); đột biến làm hỏng ramR (tăng bơm đẩy); mgrB, pmrB, crrB (colistin, không có trong 20 thuốc).

  | | Không lọc (chọn) | Lọc ≥ 5 isolate | Gộp đỉnh hiếm vào nhóm |
  |---|---|---|---|
  | Cách làm | Giữ mọi đỉnh có ở ≥ 1 isolate train | Bỏ đỉnh có ở < 5 isolate train | Đỉnh hiếm không bỏ mà gộp: `pm:` theo gene (mọi `pm:ramR_*` thành "ramR hỏng"), gene AMR hiếm theo lớp AMRFinder |
  | Ưu | Không mất thông tin; đơn giản; đỉnh hiếm vẫn có biểu diễn tốt vì vector đỉnh chủ yếu đến từ encoder dùng chung (trình tự, biến thể), chỉ embedding family học từ ít mẫu | Bớt tham số học từ quá ít mẫu, giảm nguy cơ học thuộc; đồ thị gọn hơn | Giữ tín hiệu cơ chế của đỉnh hiếm, mỗi nhóm đủ mẫu để học |
  | Nhược | Embedding family của đỉnh hiếm học từ 1–4 isolate, dễ học thuộc; đồ thị toàn bộ lớn hơn | Mất gene và đột biến hiếm nhưng mạnh; ngưỡng 5 tùy ý; lợi ích nhỏ (mỗi isolate mất < 1%) | Phải đặt quy tắc gộp, thêm một bước thiết kế |

  Ghi chú sửa sai: con số "1.309/1.649 đỉnh T3 chỉ có ở < 10 isolate" (Idea 9) là số isolate mà đỉnh **được chọn** (nằm gần gene kháng), không phải số isolate **mang** family; với đồ thị to, đỉnh bật khi isolate mang family, nên số cần xét là bảng trên. Hướng sau: gộp đỉnh hiếm vào nhóm nếu phân tích cho thấy chúng quan trọng.
- **Đỉnh đột biến điểm `pm:`** (93 đỉnh, tài liệu 02 mục 6.3). **Quyết định bước 1–2: để cô lập, không có cạnh** (đã chốt 18/11/2026), vì đột biến nằm bên trong một gene chứ không phải một gene riêng trên contig, nên không có láng giềng theo vị trí; để cô lập cũng giữ so sánh cạnh thật / không cạnh sạch. Hướng sau (bước 3): nối mỗi đỉnh `pm:` với đỉnh family của gene chứa nó (ví dụ `pm:gyrA_S83I` – gyrA), để gene nhận được thông tin đột biến.
- **Lọc node trên đồ thị to (cách chính):** tập đỉnh = hợp các tập T của mọi isolate train (T1: 332 family); mỗi isolate bật đỉnh nào nó có trong tập đó. Đối chứng ngẫu nhiên tương ứng: chọn ngẫu nhiên cùng số family làm tập đỉnh. **Biến thể để sau:** lọc theo từng isolate (mỗi isolate chỉ bật đỉnh mà T chọn cho chính nó); viết sẵn thành cờ trong code, chỉ chạy trên tập T tốt nhất sau bước 2.
- **Ghép mặc định:** cổng `gate2ir` (giữ vector gốc), không dùng bản thay thế (làm mịn quá mức, mục 5.2).
- **Ba bước:**
  1. G1 đồ thị to trên **toàn bộ node**: mốc mới.
  2. Cùng mô hình trên tập node đã lọc **T1, T2, T3** (prior F, Idea 9).
  3. Trên tập node tốt nhất, mới cải tiến cơ chế cạnh (ví dụ cạnh học được kiểu AutoInt, với đối chứng attention đều).
- **Chế độ cạnh (đã chốt 18/11/2026):** mọi lượt chạy **cạnh thật** và **không cạnh** (cùng nhánh đồ thị, cùng cờ đỉnh, cùng số tham số, chỉ tắt truyền tin). "Không cạnh" là đối chứng "không đồ thị" công bằng: so với mô hình không có nhánh đồ thị thì phần thắng có thể chỉ do cờ đỉnh hoặc thêm tham số (đã xảy ra: G1 tắt cạnh 0,639 tốt hơn mô hình không nhánh đồ thị 0,669). **Cạnh xáo trộn** (cùng hình dạng đồ thị, gene bị đổi chỗ) chỉ chạy ở bước 1 và cho cấu hình chung kết, để trả lời "cạnh phải nối đúng gene mới có ích không".
- **Đối chứng lọc node:** ở bước 2, **tập family ngẫu nhiên cùng số đỉnh** với T1/T2/T3, chạy cạnh thật và không cạnh.
- **Mốc tham chiếu** (chỉ ghi số cũ, không chạy lại; so được vì cùng split, cùng validation, cùng cách tính):

  | Tên gọi | Tên trong code | Là gì | Số |
  |---|---|---|---|
  | **Mốc không đồ thị** | `attn_set` | Encoder protein + attention theo thuốc, không có nhánh đồ thị (mục 5.2) | macro NLL 0,669 |
  | **Mốc G1 tắt cạnh (macro NLL tốt nhất hiện có)** | `gate2ir_noedges` | G1 có cổng, tắt hết cạnh (mục 5.3) | macro NLL 0,639 |
  | **Mốc VME tốt nhất: MLP trên gene AMR + đột biến điểm** | Idea 1d `mlp` | Mô hình nhỏ trên tập locus AMRFinder (mục 5.5) | VME 3,9%, ME 6,8% |

- **Số lượt bước 1–2:** toàn bộ đỉnh × (thật, xáo trộn, không cạnh) = 9; T1/T2/T3 × (thật, không cạnh) = 18; ngẫu nhiên cùng số đỉnh × (thật, không cạnh) = 18; tổng 45 (đã gồm 3 seed).
- **Đánh giá (đã chốt 18/11/2026): 5 fold theo nhóm Mash** trên 1.306 isolate train + validation của split hiện tại; test 324 isolate không đụng. 20 thuốc, macro NLL, VME/ME, 3 seed mỗi fold. Fold theo dòng (ST) để làm sau, cho cấu hình chung kết.
  - **Nhóm khổng lồ:** nhóm Mash lớn nhất có 557 isolate (43%), lớn gấp đôi một fold (~260), nên **ghim luôn ở train**; chỉ chia ~749 isolate còn lại (140 nhóm) thành 5 fold ~150 isolate, cân số isolate và số cặp, không tách nhóm, không dùng nhãn.
  - **Tính lại trong từng fold:** tập cạnh chung, tập đỉnh (hợp tập T), tần suất chọn seed của prior, μ khởi tạo theo thuốc, chuẩn hóa. **Giữ cố định:** family Panaroo, reference, CNN (đắt, không dùng nhãn). Hạn chế: family dựng từ train gốc, có cả isolate nay nằm trong validation của fold; không rò nhãn nhưng có thể lạc quan nhẹ.
  - Dừng sớm theo validation của fold; độ lệch này như nhau cho mọi cấu hình.
  - **Quyết định:** paired bootstrap trong từng fold; chỉ tin cải thiện khi cùng dấu ở ≥ 4/5 fold. Số cũ trên validation 164 isolate chỉ còn để đối chiếu, không so trực tiếp; mốc "không đồ thị" và "G1 tắt cạnh" phải chạy lại trên cùng 5 fold.
  - Chi phí: 15 cấu hình × 5 fold × 3 seed = 225 lượt huấn luyện cho bước 1–2 (chưa đo thời gian một lượt).
  - **Giới hạn diễn giải:** fold theo Mash vẫn đo trên dòng đã gặp (ST258, ST307 có ở cả train và validation). Kết luận bước 1–2 không phải kết luận tổng quát hóa sang dòng mới. Fold theo ST (ghim ST307 + ST258 = 926 isolate vào train, chia ~380 isolate / 83 ST còn lại) để sau.
- Kỳ vọng: bước 1 có thể gần G1 cũ, vì encoder đã dùng embedding family chung; điểm mới chủ yếu ở bước 2 và 3.

Việc đang chờ khác: (1) thêm seed hoặc CV theo nhóm để tách sai khác nhỏ, nếu bước trên chọn một validation; (2) khóa split giữ riêng dòng (ST + Mash), dựng lại family/reference, đánh giá lại; (3) mô hình riêng từng thuốc và XGBoost M1/M2 đa thuốc làm đối chứng; (4) bootstrap theo nhóm/dòng.

**Tiêu chí hoàn thành đồ án:** split theo dòng đã khóa; đầu vào có QC; đối chứng công bằng trên cùng bộ cặp nhãn 20 thuốc; kết quả test theo thuốc, macro và VME/ME; lệnh nhận genome mới và xuất bảng MIC 20 thuốc kèm σ; tài liệu chạy lại được. Không bắt buộc mô hình đồ thị phải thắng; kết luận phải khớp bằng chứng, kết quả âm vẫn báo đủ.

## 9. Bản đồ code và lệnh chạy

| Việc | File / hàm |
|---|---|
| Nạp dữ liệu, batch, đột biến điểm, μ khởi tạo | `multidrug/data.py`: `load_inputs`, `make_batch`, `load_point_mutations`, `drug_mean_from_train` |
| Mô hình | `multidrug/model.py`: `MultiDrugModel` (encoder, G1, cổng, attention, head), `DrugGCN` |
| Loss | `graph_model/mic_loss.py`: `normal_mic_nll`, `macro_drug_nll`; `multidrug/train.py`: `flat_nll`, `batch_loss` |
| Huấn luyện, cấu hình | `multidrug/train.py`: `CONFIGS`, `train_one`, `subset_drugs` (`--drugs`) |
| Lớp truyền tin có cổng (M6) | `baselines/run_m6.py`: `GatedLayer` |
| Báo cáo, M0, VME/ME | `multidrug/report.py`, `multidrug/sir.py`, `multidrug/vme_compare.py`, `multidrug/vme_me_report.py` |
| So sánh cặp | `multidrug/paired_bootstrap.py` |
| Chẩn đoán G1 | `multidrug/diagnose_g1.py` |
| Idea 1d | `multidrug/kaggle_1d/export_locus_bundle.py`, `locus_ctr.py` |

```bash
PY=/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python
$PY -u mic_gnn/multidrug/train.py --context mic_gnn/multidrug/ctx_r5_seed42 \
    --output mic_gnn/multidrug/runs/<run_moi> --configs attn_set gate2ir_real gate2ir_noedges
$PY mic_gnn/multidrug/report.py --run mic_gnn/multidrug/runs/<run_moi> --context mic_gnn/multidrug/ctx_r5_seed42
$PY mic_gnn/multidrug/paired_bootstrap.py ...        # xem --help
$PY mic_gnn/multidrug/test_multidrug.py              # kiểm thử đơn vị
```

Mỗi lượt lưu `config.json`, `results.json` theo seed, `analysis.md`, `table2_vme_me.tsv`; checkpoint và `predictions.tsv` không nằm trong git.
