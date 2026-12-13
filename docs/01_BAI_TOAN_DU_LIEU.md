# 01. Bài toán, dữ liệu, nhãn MIC và cách chia tập

Cập nhật: **18/11/2026**. Tài liệu 1/3 của luồng chính. Tiếp theo: [02. Xử lý genome và đặc trưng](02_XU_LY_GENOME_DAC_TRUNG.md), [03. Mô hình và kết quả](03_MO_HINH_KET_QUA.md). Thuật ngữ: [từ điển](TU_DIEN_THUAT_NGU.md).

## 1. Bài toán

**Đầu vào:** genome của một chủng *Klebsiella pneumoniae* và tên một kháng sinh trong danh mục 20 thuốc. **Đầu ra:** MIC dự đoán (nồng độ ức chế tối thiểu, mg/L) trên thang log₂, kèm độ bất định σ. Với genome mới, mô hình trả bảng MIC cho cả 20 thuốc.

Trọng tâm là **dự đoán cho dòng vi khuẩn chưa xuất hiện trong train**. Bốn câu hỏi nghiên cứu:

1. Thông tin biến thể gene/protein có giúp hơn chỉ biết gene có hay không?
2. Đồ thị liên hệ giữa protein (STRING, bối cảnh gene, …) có giúp so với mô hình cùng dữ liệu nhưng không có đồ thị, và khác nhau thế nào giữa các nhóm thuốc?
3. Học chung 20 thuốc trên một encoder có tốt hơn mô hình riêng từng thuốc?
4. Lợi ích đó còn không khi gặp dòng mới?

Không đặt mục tiêu dự đoán cho kháng sinh ngoài danh mục. Đề xuất đề tài gốc (chỉ meropenem) giữ ở [T2-v2](../T2-v2.md).

**Quy ước phạm vi (từ 11/11/2026):** mọi thí nghiệm, chẩn đoán, đối chứng chạy trên **cả 20 kháng sinh**. Phân tích theo một thuốc, nhóm thuốc hay một cơ chế (ví dụ carbapenemase) chỉ là phân tầng của kết quả đa thuốc. Kết quả chỉ trên meropenem trước ngày này là lịch sử thăm dò, không so trực tiếp với kết quả đa thuốc.

## 2. Nguồn dữ liệu

| Dữ liệu | Vị trí | Ghi chú |
|---|---|---|
| Bảng MIC nguồn | `/media/data/biodataset/KlebsiellaPneumoniae/data_map.csv` | Cột `Genome`, `SRA ID`, `PATRIC ID`, `Antibiotic`, `Actual MIC`, `Predicted MIC`. SHA-256 `3c08ea76…1876` |
| Genome | `/media/data/biodataset/KlebsiellaPneumoniae/raw_data/<sample_id>.fna` | 1.667 assembly đọc ngắn |
| Nhãn S/I/R có sẵn | `/media/data/biodataset/KlebsiellaPneumoniae/Labels/` | BV-BRC, BD Phoenix, CLSI 2017 |
| Bảng S3 của bài nguồn | `mic_gnn/data/sources/source_table_S3.xlsx` | Dùng đối chiếu CSV |
| STRING v12.0 (*K. pneumoniae* 272620) | `/media/data3/biodataset/Kp_MCG78578/` | Chuỗi, thông tin protein, cạnh |
| Annotation Bakta | `/media/data3/users/nguyendp/raw_data/results_bakta/` | FAA, FFN, GFF3 cho 1.630 mẫu |
| AMRFinder thô | `/media/data3/users/huydd/amrfinder_result_rawdata/result-txt/<id>_amr.txt` | Một file mỗi mẫu, có cả đột biến điểm |
| Dữ liệu kế thừa khác | `nguyendp/raw_data/` (ABRicate CARD/VFDB, ma trận presence), `huydd/API-1k6/datalocal/` (VFDB, mapping STRING, ESM-2, graph cũ) | Không dùng làm nguồn chính; CARD và AMRFinder là hai nguồn gọi AMR khác nhau |

Bộ dữ liệu: Nguyen và cộng sự (2018), MIC đo bằng BD-Phoenix, đơn vị µg/mL (= mg/L). `Actual MIC` là đích; **không** dùng `Predicted MIC` làm đích hay đặc trưng. MIC, S/I/R, ST, mã mẫu không bao giờ là đặc trưng đầu vào.

## 3. Nhãn MIC

### 3.1. Đơn vị quan sát

Một quan sát là cặp `(sample_id, antibiotic_id)`. Nguồn có **32.313 cặp**, 1.667 genome, 20 thuốc; lưới 1.667 × 20 thiếu 1.027 ô (không tạo nhãn giả). Không có khóa trùng, không có chuỗi MIC không parse được.

### 3.2. Nhãn bị cắt (censored)

Máy xét nghiệm chỉ đo trong một dải nồng độ, nên nhiều kết quả chỉ biết một phía. Đặt \(z = \log_2(\text{MIC})\):

| MIC gốc | Kiểu | Thông tin trên thang log₂ |
|---|---|---|
| `2` | exact | \(z = 1\) |
| `<=1` | left-censored (cận trên) | \(z \le 0\) |
| `>8` | right-censored (cận dưới) | \(z > 3\) |

**Không** đổi `>8` thành 16 hay `<=1` thành 1. "Exact" chỉ có nghĩa là giá trị được báo không mang dấu. Trên 32.313 cặp nguồn: 4.738 exact, 6.985 cận trên, 20.590 cận dưới.

### 3.3. Thuốc phối hợp

Ampicillin/Sulbactam, Piperacillin/Tazobactam, Trimethoprim/Sulfamethoxazole ghi dạng `16/8` (nồng độ hai thành phần, không phải phép chia). Theo bài nguồn, **lấy thành phần đầu làm đích**, giữ thành phần hai để truy vết. 211 dòng trimethoprim/sulfamethoxazole ghi `<=0.5/9` thay vì `<=0.5/9.5` được gắn cờ, giữ nguyên.

### 3.4. Bảng nhãn đã xử lý

| File (`mic_gnn/data/`) | Nội dung |
|---|---|
| `manifests/sample_manifest.tsv` | Một dòng/genome: đường dẫn, SHA-256, quyết định QC |
| `targets/mic_targets.tsv` | Một dòng/cặp: MIC gốc, dấu, thành phần, `observation_type`, `log2_mic` (chỉ exact), `log2_lower`/`log2_upper` (`-inf`/`inf` là không giới hạn), `eligible_mic`, nguồn |
| `targets/antibiotic_catalog.tsv` | 20 thuốc, quy tắc thuốc phối hợp |
| `targets/mic_target_rules.json` | Phiên bản quy tắc parse, hash nguồn |
| `targets/sir_labels.tsv` | Nhãn S/I/R có sẵn (dùng cho VME/ME) |
| `targets/sir_breakpoints.tsv` | Ngưỡng CLSI 2017 (cefazolin dùng ngưỡng đường tiết niệu) |
| `targets/mic_preprocessing_rules.md` | Quy tắc tiền xử lý chi tiết |

Tạo lại: `python mic_gnn/scripts/build_mic_targets.py` rồi `validate_mic_targets.py` (đọc ~9 GB genome để tính lại hash; script dừng nếu nguồn đổi hash hoặc nếu sẽ ghi đè quyết định QC). Nhãn S/I/R: `mic_gnn/scripts/build_sir_labels.py`.

### 3.5. Phân bố nhãn theo thuốc

Split thăm dò `exploratory_species_qc_seed42`, cặp `eligible_mic = true`: **22.177 cặp train, 3.161 validation, 6.260 test**; theo kiểu: 4.607 exact, 6.757 `≤`, 20.234 `>`.

| Kháng sinh | Cặp train / val / test | Exact train / val / test | % `≤` | % `>` |
|---|---|---|---:|---:|
| Amikacin | 1.142 / 164 / 324 | 237 / 85 / 30 | 72 | 6 |
| Ampicillin | 1.141 / 164 / 324 | 10 / 1 / 19 | 0 | 98 |
| Ampicillin/Sulbactam | 1.140 / 164 / 323 | 86 / 23 / 84 | 0 | 88 |
| Aztreonam | 1.124 / 163 / 320 | 91 / 9 / 46 | 11 | 80 |
| Cefazolin | 1.142 / 164 / 324 | 22 / 5 / 26 | 3 | 94 |
| Cefepime | 1.071 / 157 / 307 | 242 / 64 / 82 | 24 | 50 |
| Cefoxitin | 1.130 / 159 / 320 | 236 / 63 / 87 | 25 | 51 |
| Ceftazidime | 1.142 / 164 / 324 | 84 / 21 / 82 | 5 | 83 |
| Ceftriaxone | 1.142 / 164 / 324 | 45 / 16 / 32 | 8 | 86 |
| Cefuroxime sodium | 1.094 / 148 / 296 | 10 / 2 / 17 | 5 | 93 |
| Ciprofloxacin | 1.142 / 164 / 321 | 19 / 3 / 52 | 9 | 87 |
| Gentamicin | 1.142 / 164 / 324 | 220 / 41 / 66 | 39 | 41 |
| Imipenem | 1.141 / 164 / 324 | 164 / 12 / 33 | 67 | 20 |
| Levofloxacin | 1.141 / 164 / 324 | 22 / 3 / 20 | 19 | 78 |
| Meropenem | 1.137 / 164 / 322 | 147 / 13 / 8 | 68 | 22 |
| Nitrofurantoin | 642 / 75 / 164 | 80 / 17 / 58 | 1 | 81 |
| Piperacillin/Tazobactam | 1.138 / 164 / 323 | 306 / 61 / 200 | 2 | 64 |
| Tetracycline | 1.142 / 164 / 324 | 498 / 76 / 73 | 13 | 47 |
| Tobramycin | 1.142 / 163 / 324 | 293 / 23 / 146 | 28 | 44 |
| Trimethoprim/Sulfamethoxazole | 1.142 / 164 / 324 | 60 / 16 / 20 | 19 | 76 |

Cần nhớ khi đọc kết quả:
- Ampicillin, cefazolin, cefuroxime gần như toàn `>`: phân bố biên đã giải thích gần hết nhãn, nên báo riêng, không để chi phối kết luận.
- Nitrofurantoin chỉ ~55% genome có nhãn.
- Validation có rất ít exact ở ampicillin (1), cefuroxime (2), ciprofloxacin (3), levofloxacin (3): MAE/EA theo từng thuốc này không dùng để xếp hạng.
- Nhãn lệch mạnh theo R/S (ví dụ ampicillin chỉ 3 isolate train nhạy) làm thống kê theo nhãn (MI, VME/ME từng thuốc) rất nhiễu.

## 4. QC genome và cohort

| Bước | Công cụ | Kết quả |
|---|---|---|
| Đo assembly | `mic_gnn/scripts/genome_assembly_qc.py` | 1.667/1.667 đo được, 0 sai hash. Trung vị 5,50 Mb, **108 contig**, N50 **146 kb**. 21 mẫu > 1.000 contig, 4 mẫu N50 < 10 kb (chỉ là cờ, không loại) |
| Định loài | Kleborate 3.1.3 (`enterobacterales__species`, Mash tới bộ tham chiếu; ≤ 0,02 strong, ≤ 0,04 weak) | 1.636 *K. pneumoniae* strong, 2 weak, 27 loài khác, 2 unknown → **loại 31** (600 cặp MIC) |
| Dòng MLST | Kleborate `klebsiella_pneumo_complex__mlst` | 1.577 exact ST, 58 gần profile, 1 không gọi được. Người nghiên cứu **loại 6 mẫu `2LV/3LV`**; 52 mẫu `-1LV` gộp với ST gần nhất để chia tập |
| Gần trùng | Mash 2.3, k = 21, sketch 10.000, ngưỡng 0,001, nối thành phần liên thông | 85.656 cặp gần, 343 nhóm, nhóm lớn nhất 559 mẫu |
| Trùng tuyệt đối | Hash file và hash tập contig | Không có |

**Cohort đã khóa ngày 05/11/2026: 1.630 genome** (`mic_gnn/genome_processing/cohort_lock_2026-11-05.json`), 31.598 cặp đủ điều kiện. Các cờ assembly còn lại được giữ để đánh giá độ tin cậy, không tự động loại. Không xóa genome hay dòng MIC đã loại; lý do ghi trong manifest.

File chính: `genome_processing/assembly_metrics.tsv`, `species_all/species_and_qc.tsv`, `species_assembly_review.tsv`, `lineage_mlst/lineage_assignments.tsv`, `lineage_mlst/lineage_grouping_policy.tsv`, `mash_provisional_groups.tsv`. Quy tắc QC: `genome_processing/QC_POLICY.md`.

Phân biệt hai ngưỡng Mash: 0,02/0,04 so với **bộ tham chiếu định loài**; 0,001 so **các genome trong bộ** để nhóm chia tập.

## 5. Chia train / validation / test

### 5.1. Nguyên tắc

- Chia theo **genome/nhóm trước**, rồi mới nhân ra cặp thuốc: một genome không thể ở train cho thuốc này và test cho thuốc khác.
- Mục tiêu 70/10/20 theo nhóm; không tách nhóm để đạt đúng tỷ lệ.
- Mọi thứ học từ dữ liệu (từ điển, chuẩn hóa, family, reference, điểm xếp hạng node) **chỉ fit trên train**. Validation chọn cấu hình và dừng sớm; test chỉ đọc sau khi khóa thiết kế.
- 30 mẫu pilot đã xem kết quả và nhóm của chúng không được vào test.

### 5.2. Công cụ

`mic_gnn/scripts/split_grouped_mic.py`: sinh ngẫu nhiên nhiều cách gán nguyên nhóm (PyTorch, có thể chạy GPU), chấm điểm

\[
\text{điểm} = \sum_{s \in \{\text{train,val,test}\}} \big[(\text{tỷ lệ genome}_s - t_s)^2 + (\text{tỷ lệ cặp MIC}_s - t_s)^2\big], \quad t = (0{,}7;\ 0{,}1;\ 0{,}2)
\]

và giữ cách có điểm thấp nhất. Không dùng giá trị MIC hay điểm mô hình để chọn.

```bash
PY=/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python
$PY mic_gnn/scripts/split_grouped_mic.py --exploratory --device cuda:0 --seed 42 \
    --candidates 100000 --batch-size 2048 --output mic_gnn/data/splits/<thu_muc_moi>
# split giữ riêng dòng: thêm --groups mic_gnn/genome_processing/lineage_mlst/st_groups_for_split.tsv
# (bảng nhóm tạo bằng mic_gnn/scripts/make_lineage_st_groups.py)
```

Thư mục output phải chưa tồn tại. Đầu ra: `genome_splits.tsv`, `group_splits.tsv`, `mic_splits.tsv`, `split_summary.tsv`, `drug_summary.tsv`, `observation_summary.tsv`, `run_metadata.json`. Chế độ cuối dùng `--groups <bảng đã chốt> --groups-finalized` và từ chối QC `pending`.

### 5.3. Các split hiện có (`mic_gnn/data/splits/`, đều là thăm dò)

| Split | Nhóm | Train / val / test (genome) | Dùng để |
|---|---|---|---|
| `exploratory_species_qc_seed42` | Mash | 1.144 / 164 / 328 | Gốc của split đang dùng |
| `exploratory_locked_cohort_seed42` | Mash, bỏ 6 mẫu loại | **1.142 / 164 / 324** | **Mọi kết quả mô hình hiện tại** |
| `exploratory_lineage_st_seed42` | ST (MLST) | 1.140 / 163 / 327 | Đánh giá dòng chưa gặp; chưa huấn luyện |

**Giới hạn quan trọng:**
- Split Mash chỉ chặn bản gần như giống hệt. Validation có **103/164 isolate ST258** và 119/164 isolate có ST đã gặp ở train ([Idea 8](../Idea%208%20-%20Tong%20quat%20hoa%20sang%20dong%20chua%20gap.md)). Mọi kết luận hiện tại chủ yếu đo khả năng dự đoán trên ST258 đã gặp.
- Split ST: ST307 (575) và ST258 (401) nằm hết trong train (86% train), test chủ yếu dòng nhỏ; chưa kiểm tra phân bố carbapenemase giữa các tập. Chưa kết hợp ràng buộc Mash với ST.
- Test của split Mash đã được xem ở lượt E1–E4 ([tài liệu 03, mục 5.1](03_MO_HINH_KET_QUA.md#51-giai-đoạn-chỉ-meropenem-lịch-sử-trước-11112026)), nên không còn độc lập cho cấu hình được chọn.
- **Nhóm khổng lồ và chia fold theo nhóm.** Trên 1.306 isolate train + validation (test 324 isolate để riêng):

  | Cách nhóm | Số nhóm | Các nhóm lớn nhất |
  |---|---:|---|
  | Mash (tránh gần trùng) | 141 | 557 isolate (43%), 264, 108, 75 |
  | ST (riêng dòng) | 85 | ST307 551 (42%), ST258 375 (29%), ST16 78, ST15 43 |

  Một fold trong 5 fold lẽ ra có ~260 isolate; nhóm 557 hay ST307 một mình đã gấp đôi, fold chứa nó sẽ có validation gần nửa dữ liệu. Vì vậy phải **ghim nhóm khổng lồ luôn ở train** rồi chỉ chia phần còn lại (split hiện tại thực chất cũng vậy). Hai cách khác nhau ở câu hỏi được trả lời:

  | | Fold theo Mash (tránh gần trùng) | Fold theo ST (riêng dòng) |
  |---|---|---|
  | Ghim ở train | Nhóm 557 | ST307 + ST258 (926 isolate, 71%) |
  | Phần chia 5 fold | ~749 isolate, mỗi fold ~150 | ~380 isolate, 83 ST, mỗi fold ~76 |
  | Trả lời câu hỏi | Chủng mới nhưng thuộc dòng đã gặp | Dòng **chưa gặp**, câu hỏi chính của đồ án |
  | So với số cũ | Gần như cùng kiểu validation hiện tại | Không so được |
  | Rủi ro | Vẫn chủ yếu đo trên dòng đã gặp | Fold nhỏ, ít chủng kháng carbapenem (KPC chủ yếu ở ST258, đã ghim vào train), nhiều thuốc thiếu chủng R hoặc S nên VME/ME rất nhiễu |

  Biến thể của fold ST: để riêng ST258 làm một fold ("train không có ST258, dự đoán ST258"), phép thử dòng mạnh nhất nhưng train gần như không còn KPC. Quyết định hiện tại (18/11/2026): fold theo Mash cho bước sàng lọc, fold theo ST cho cấu hình chung kết ([tài liệu 03, mục 8](03_MO_HINH_KET_QUA.md#8-việc-tiếp-theo-và-các-ý-tưởng)).
- 2 isolate train không có trong `protein_graphs.pt`, nên mô hình dùng 22.177 thay vì 22.215 cặp train.

## 6. Môi trường

| Môi trường | Dùng cho |
|---|---|
| `gr2` (`/media/data3/users/luongdth/anaconda3/envs/gr2`) | Code dự án: Python 3.12, PyTorch 2.5.1 CUDA 12.1, NumPy, openpyxl, Biopython. Không cần PyTorch Geometric |
| `mic_gnn/genome_processing/env_core`, `env_amr`, `env_kleborate` | Công cụ tin sinh (Prokka, AMRFinderPlus, Kleborate, BLAST, Mash); danh sách gói ở `env_*_explicit.txt` |

```bash
conda activate gr2            # hoặc gọi trực tiếp $PY như trên
conda env create -f environment.yml   # dựng lại trên máy khác; chi tiết gói: docs/gr2-conda-explicit.txt, docs/gr2-pip-freeze.txt
nvidia-smi                    # máy chủ có RTX 2080 Ti; kiểm tra GPU rảnh trước khi chạy dài
```

Huấn luyện nặng còn chạy trên Kaggle (`mic_gnn/multidrug/kaggle_*`) và Modal (`modal_pm/`); khi so sánh, chỉ so các lượt chạy cùng phần cứng.
