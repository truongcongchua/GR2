# 01. Bài toán, dữ liệu, nhãn và cách chia tập

Cập nhật 13/12/2026. Đọc tiếp: [02. Đặc trưng genome](02_XU_LY_GENOME_DAC_TRUNG.md) · [03. Mô hình và đánh giá](03_MO_HINH_DANH_GIA.md) · [04. Kết quả](04_KET_QUA.md) · [05. Hướng tiếp theo](05_HUONG_TIEP_THEO.md) · [Từ điển](TU_DIEN_THUAT_NGU.md).

## 1. Bài toán

- **Vào:** genome của một chủng *Klebsiella pneumoniae*. **Ra:** MIC dự đoán cho cả 20 kháng sinh, trên thang log₂, kèm độ bất định.
- MIC (nồng độ ức chế tối thiểu) là nồng độ thuốc thấp nhất làm vi khuẩn ngừng mọc. MIC cao hơn ngưỡng lâm sàng thì gọi là kháng (R), thấp hơn thì nhạy (S).
- Mục tiêu chính: dự đoán đúng cho **chủng thuộc dòng chưa gặp lúc huấn luyện**.
- Bốn câu hỏi nghiên cứu:
  1. Biết biến thể bên trong gene có giúp hơn chỉ biết gene có hay không?
  2. Đồ thị liên hệ giữa các gene có giúp hơn mô hình cùng dữ liệu nhưng không có đồ thị? Khác nhau thế nào giữa các nhóm thuốc?
  3. Học chung 20 thuốc có tốt hơn học riêng từng thuốc?
  4. Lợi ích còn giữ được khi gặp dòng mới không?
- **Phạm vi (từ 11/11/2026):** mọi thí nghiệm chạy trên cả 20 thuốc. Kết quả theo một thuốc hay một cơ chế chỉ là cách chia nhỏ kết quả chung. Kết quả chỉ trên meropenem trước ngày này là lịch sử. Đề xuất đề tài gốc (chỉ meropenem): [tham_khao/de_xuat_goc_T2.md](tham_khao/de_xuat_goc_T2.md).
- Không dự đoán cho kháng sinh ngoài 20 thuốc này.

## 2. Nguồn dữ liệu

Bộ dữ liệu của Nguyen và cộng sự (2018): MIC đo bằng máy BD-Phoenix, đơn vị mg/L.

| Dữ liệu | Vị trí | Ghi chú |
|---|---|---|
| Bảng MIC | `/media/data/biodataset/KlebsiellaPneumoniae/data_map.csv` | Dùng cột `Actual MIC`. **Không** dùng `Predicted MIC` |
| Genome | `/media/data/biodataset/KlebsiellaPneumoniae/raw_data/<sample_id>.fna` | 1.667 genome, giải trình tự đọc ngắn |
| Nhãn S/I/R có sẵn | `/media/data/biodataset/KlebsiellaPneumoniae/Labels/` | Từ BV-BRC, ngưỡng CLSI 2017 |
| Bảng S3 của bài gốc | `mic_gnn/data/sources/source_table_S3.xlsx` | Để đối chiếu |
| STRING v12.0 | `/media/data3/biodataset/Kp_MCG78578/` | Mạng tương tác protein, chỉ dùng ở giai đoạn đầu |
| Chú thích gene (Bakta) | `/media/data3/users/nguyendp/raw_data/results_bakta/` | Protein, gene và tọa độ của 1.630 mẫu |
| AMRFinder | `/media/data3/users/huydd/amrfinder_result_rawdata/result-txt/<id>_amr.txt` | Gene kháng thuốc và đột biến điểm, mỗi mẫu một file |

MIC, S/I/R, ST và mã mẫu **không bao giờ** là đầu vào của mô hình.

## 3. Nhãn MIC

**Đơn vị quan sát** là một cặp (chủng, thuốc). Có 32.313 cặp trên 1.667 genome. Bảng 1.667 × 20 thiếu 1.027 ô; không điền nhãn giả.

**Nhãn bị cắt.** Máy chỉ đo trong một dải nồng độ, nên nhiều kết quả chỉ biết một phía. Gọi z = log₂(MIC):

| MIC gốc | Loại | Nghĩa |
|---|---|---|
| `2` | chính xác | z = 1 |
| `<=1` | cận trên | z ≤ 0 |
| `>8` | cận dưới | z > 3 |

- Không đổi `>8` thành 16 hay `<=1` thành 1. Mô hình học trực tiếp từ khoảng (xem tài liệu 03).
- Trên 32.313 cặp: 4.738 chính xác, 6.985 cận trên, 20.590 cận dưới.

**Thuốc phối hợp** (ampicillin/sulbactam, piperacillin/tazobactam, trimethoprim/sulfamethoxazole) ghi dạng `16/8`: lấy thành phần đầu làm nhãn. 211 dòng TMP/SMX ghi `<=0.5/9` (thay vì `/9.5`) được gắn cờ, giữ nguyên.

**File nhãn** (`mic_gnn/data/`):

| File | Nội dung |
|---|---|
| `manifests/sample_manifest.tsv` | Mỗi genome một dòng: đường dẫn, mã băm, quyết định QC |
| `targets/mic_targets.tsv` | Mỗi cặp một dòng: MIC gốc, loại nhãn, `log2_lower`/`log2_upper`, `eligible_mic` |
| `targets/antibiotic_catalog.tsv` | 20 thuốc và quy tắc thuốc phối hợp |
| `targets/sir_labels.tsv`, `sir_breakpoints.tsv` | Nhãn S/I/R và ngưỡng CLSI 2017 |
| `targets/mic_preprocessing_rules.md` | Quy tắc tiền xử lý chi tiết |

Tạo lại: `python mic_gnn/scripts/build_mic_targets.py` rồi `validate_mic_targets.py`; nhãn S/I/R: `build_sir_labels.py`. Script dừng nếu dữ liệu nguồn đổi.

### 3.1. Phân bố nhãn theo thuốc (split cũ `exploratory_species_qc_seed42`)

22.177 cặp train, 3.161 validation, 6.260 test.

| Thuốc | Cặp train/val/test | Chính xác train/val/test | % `≤` | % `>` |
|---|---|---|---:|---:|
| Amikacin | 1.142/164/324 | 237/85/30 | 72 | 6 |
| Ampicillin | 1.141/164/324 | 10/1/19 | 0 | 98 |
| Ampicillin/Sulbactam | 1.140/164/323 | 86/23/84 | 0 | 88 |
| Aztreonam | 1.124/163/320 | 91/9/46 | 11 | 80 |
| Cefazolin | 1.142/164/324 | 22/5/26 | 3 | 94 |
| Cefepime | 1.071/157/307 | 242/64/82 | 24 | 50 |
| Cefoxitin | 1.130/159/320 | 236/63/87 | 25 | 51 |
| Ceftazidime | 1.142/164/324 | 84/21/82 | 5 | 83 |
| Ceftriaxone | 1.142/164/324 | 45/16/32 | 8 | 86 |
| Cefuroxime | 1.094/148/296 | 10/2/17 | 5 | 93 |
| Ciprofloxacin | 1.142/164/321 | 19/3/52 | 9 | 87 |
| Gentamicin | 1.142/164/324 | 220/41/66 | 39 | 41 |
| Imipenem | 1.141/164/324 | 164/12/33 | 67 | 20 |
| Levofloxacin | 1.141/164/324 | 22/3/20 | 19 | 78 |
| Meropenem | 1.137/164/322 | 147/13/8 | 68 | 22 |
| Nitrofurantoin | 642/75/164 | 80/17/58 | 1 | 81 |
| Piperacillin/Tazobactam | 1.138/164/323 | 306/61/200 | 2 | 64 |
| Tetracycline | 1.142/164/324 | 498/76/73 | 13 | 47 |
| Tobramycin | 1.142/163/324 | 293/23/146 | 28 | 44 |
| TMP/SMX | 1.142/164/324 | 60/16/20 | 19 | 76 |

Cần nhớ khi đọc kết quả:
- Ampicillin, cefazolin, cefuroxime gần như toàn `>`: gần như chủng nào cũng kháng, nên báo riêng.
- Nitrofurantoin chỉ ~55% genome có nhãn.
- Vài thuốc có rất ít nhãn chính xác ở validation (ampicillin 1, cefuroxime 2, ciprofloxacin 3, levofloxacin 3): không dùng sai số MIC của chúng để xếp hạng mô hình.

### 3.2. Nhãn S/I/R và độ lệch S/R

Đếm trên 1.306 chủng train + validation (ngưỡng CLSI 2017; VME/ME bỏ nhóm I):

| Thuốc | S | I | R | % S trong S+R | Ngưỡng S ≤ / R ≥ (mg/L) |
|---|---:|---:|---:|---:|---|
| amikacin | 980 | 231 | 95 | 91% | 16 / 64 |
| ampicillin | 3 | 9 | 1.293 | 0% | 8 / 32 |
| ampicillin/sulbactam | 47 | 62 | 1.195 | 4% | 8 / 32 |
| aztreonam | 136 | 15 | 1.136 | 11% | 4 / 16 |
| cefazolin | 48 | 0 | 1.258 | 4% | 16 / 32 |
| cefepime | 309 | 141 | 778 | 28% | 2 / 16 |
| cefoxitin | 435 | 112 | 742 | 37% | 8 / 32 |
| ceftazidime | 67 | 23 | 1.216 | 5% | 4 / 16 |
| ceftriaxone | 42 | 31 | 1.233 | 3% | 1 / 4 |
| cefuroxime | 47 | 5 | 1.190 | 4% | 8 / 32 |
| ciprofloxacin | 88 | 9 | 1.209 | 7% | 1 / 4 |
| gentamicin | 705 | 37 | 564 | 56% | 4 / 16 |
| imipenem | 844 | 24 | 437 | 66% | 1 / 4 |
| levofloxacin | 154 | 15 | 1.136 | 12% | 2 / 8 |
| meropenem | 815 | 41 | 445 | 65% | 1 / 4 |
| nitrofurantoin | 30 | 76 | 611 | 5% | 32 / 128 |
| piperacillin/tazobactam | 255 | 127 | 920 | 22% | 16 / 128 |
| tetracycline | 608 | 126 | 572 | 52% | 4 / 16 |
| tobramycin | 442 | 251 | 612 | 42% | 4 / 16 |
| TMP/SMX | 280 | 0 | 1.026 | 21% | 2 / 4 |

Hệ quả:
- **Nhãn server đúng ngưỡng CLSI 2017:** áp ngưỡng lên MIC đo thật thì khớp nhãn ở cả 20 thuốc (0 cặp lệch). Ngoại lệ: cefazolin dùng ngưỡng **đường tiết niệu** (S ≤ 16, R ≥ 32); 51 cặp ceftriaxone có MIC bị cắt giữa hai ngưỡng nên dùng nguyên nhãn server. Nhãn S/I/R luôn lấy từ server; bảng ngưỡng chỉ dùng để đổi MIC **dự đoán** thành S/I/R.
- **ME có mẫu số rất nhỏ** ở hầu hết β-lactam, quinolone, nitrofurantoin (chỉ 0–12% chủng nhạy): vài lỗi là ME tăng hàng chục điểm %. Ngược lại, **VME có mẫu số nhỏ** ở amikacin (95 chủng kháng).
- ME rất nhạy với **vạch gọi kháng**. Muốn so ME giữa hai mô hình thì luôn xem kèm VME.
- Carbapenem: nồng độ thấp nhất của máy bằng đúng ngưỡng S, nên không biết chủng nhạy cách ngưỡng bao xa.
- Nhiều thuốc có ngưỡng S và R chỉ cách 1–2 nấc: lệch một nấc có thể đổi lớp.
- Bài gốc (Nguyen 2018) đạt VME 3,1%, ME 3,7%, nhưng trên 10 fold **ngẫu nhiên** (cùng dòng ở cả train lẫn test), dễ hơn nhiều so với cách chia của dự án.

## 4. Kiểm tra chất lượng genome (QC)

| Bước | Công cụ | Kết quả |
|---|---|---|
| Đo bản ghép genome | `mic_gnn/scripts/genome_assembly_qc.py` | Trung vị 5,50 Mb, **108 contig**, N50 146 kb. 21 mẫu > 1.000 contig, 4 mẫu N50 < 10 kb (chỉ gắn cờ) |
| Xác định loài | Kleborate 3.1.3 | 1.636 đúng *K. pneumoniae*, 2 gần đúng, 27 loài khác, 2 không rõ → **loại 31** |
| Xác định dòng (ST) | Kleborate MLST | 1.577 ST chính xác, 58 gần đúng, 1 không gọi được. **Loại 6 mẫu** khác ST gần nhất ≥ 2 locus; 52 mẫu khác 1 locus gộp vào ST gần nhất |
| Nhóm gần trùng | Mash (k = 21, ngưỡng khoảng cách 0,001) | 343 nhóm; nhóm lớn nhất 559 mẫu |
| Trùng tuyệt đối | Mã băm file và contig | Không có |

**Cohort đã khóa 05/11/2026: 1.630 genome**, 31.598 cặp (`mic_gnn/genome_processing/cohort_lock_2026-11-05.json`). Không xóa mẫu đã loại; lý do ghi trong manifest. Quy tắc QC: `genome_processing/QC_POLICY.md`.

Hai ngưỡng Mash khác nhau: 0,02/0,04 là để so với bộ tham chiếu xác định loài; 0,001 là để so các genome trong bộ với nhau, dùng nhóm chủng gần trùng khi chia tập.

## 5. Chia tập

### 5.1. Nguyên tắc

- Chia theo **nhóm genome**, rồi mới nhân ra cặp thuốc: một genome không thể ở train cho thuốc này mà ở test cho thuốc khác.
- Mọi thứ học từ dữ liệu (family, bản tham chiếu, chuẩn hóa, điểm xếp hạng, bảng tra) **chỉ tính trên train**. Validation để chọn cấu hình; **test chỉ đọc một lần sau khi khóa thiết kế**.
- 30 mẫu pilot đã xem kết quả không được vào test.

Công cụ: `mic_gnn/scripts/split_grouped_mic.py` sinh nhiều cách gán nguyên nhóm, chọn cách có tỉ lệ genome và tỉ lệ cặp gần 70/10/20 nhất. Không dùng nhãn hay điểm mô hình để chọn. Thư mục output phải chưa tồn tại.

```bash
PY=/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python
$PY mic_gnn/scripts/split_grouped_mic.py --exploratory --device cuda:0 --seed 42 \
    --candidates 100000 --batch-size 2048 --output mic_gnn/data/splits/<thu_muc_moi>
```

### 5.2. Các split hiện có (`mic_gnn/data/splits/`)

| Split | Nhóm theo | Train / val / test | Dùng cho |
|---|---|---|---|
| `exploratory_locked_cohort_seed42` | Mash | 1.142 / 164 / 324 genome | Kết quả trước 18/11/2026 |
| **`mash_cv5_seed42`** | Mash, 5 fold | 1.306 chủng train + val chia 5 fold; **test 324 chủng để riêng, chưa đọc** | **Mọi kết quả từ 18/11/2026** |
| `exploratory_lineage_st_seed42` | ST | 1.140 / 163 / 327 | Chưa dùng |

**5 fold Mash** (`multidrug/make_mash_folds.py`):
- Nhóm Mash lớn nhất (557 chủng, 43%) to gấp đôi một fold, nên **luôn nằm ở train** (gọi là fold −1). 749 chủng còn lại chia thành 5 fold: bốn fold 121–122 chủng, fold 2 là cụm ST258 (264 chủng).
- Mỗi fold chỉ so cấu hình với nhau **trong cùng fold**, vì các fold rất khác nhau (fold 0 chủ yếu ST16, fold 2 toàn ST258).

**Giới hạn của cách chia này:**
- Fold Mash chỉ chặn chủng gần như giống hệt. Cùng một ST vẫn có thể nằm ở cả train và validation: 610/749 chủng được chấm có ST đã gặp ở train. Vì vậy kết quả chủ yếu đo khả năng dự đoán trên **dòng đã gặp**. Để bù, mọi báo cáo kèm tập con **139 chủng có ST chưa gặp**.
- Đã cân nhắc chia fold theo ST (trả lời đúng câu hỏi "dòng chưa gặp"), nhưng ST307 + ST258 chiếm 71% phải ghim ở train, phần còn lại chỉ ~76 chủng mỗi fold và rất ít chủng kháng carbapenem. **Quyết định 19/11/2026: dùng fold Mash cho mọi bước, kể cả cấu hình cuối.**
- Test của split cũ đã bị xem ở giai đoạn meropenem (E1–E4), nên không còn độc lập cho cấu hình được chọn khi đó.
- 2 chủng train thiếu đặc trưng protein, nên mô hình dùng 22.177 thay vì 22.215 cặp train.

## 6. Môi trường

| Môi trường | Dùng cho |
|---|---|
| `gr2` (`/media/data3/users/luongdth/anaconda3/envs/gr2`) | Code dự án: Python 3.12, PyTorch 2.5.1 (CUDA 12.1) |
| `mic_gnn/genome_processing/env_core`, `env_amr`, `env_kleborate` | Công cụ tin sinh (Prokka, AMRFinderPlus, Kleborate, BLAST, Mash) |

```bash
conda env create -f environment.yml   # dựng lại; danh sách gói: docs/gr2-conda-explicit.txt, docs/gr2-pip-freeze.txt
nvidia-smi                            # máy chủ có RTX 2080 Ti; kiểm tra GPU rảnh trước khi chạy dài
```

Huấn luyện nặng còn chạy trên Kaggle (`mic_gnn/multidrug/kaggle_*`) và Modal. Chỉ so các lượt chạy cùng phần cứng và cùng đợt.
