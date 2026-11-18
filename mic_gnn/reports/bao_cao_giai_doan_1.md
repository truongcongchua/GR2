> **Lưu ý cập nhật:** Đây là báo cáo lịch sử; 31 genome đã được đánh dấu loại theo loài. Trạng thái hiện tại ở [bảng rà soát](../genome_processing/species_assembly_review.tsv) và [tóm tắt QC](../genome_processing/species_qc_summary.json); QC assembly vẫn chờ.

# Giai đoạn 1 — dữ liệu đích MIC nhiều kháng sinh

Các bảng được tạo từ Actual MIC; Predicted MIC chỉ tham gia đối chiếu nguồn đầy đủ, không có trong đích hay đặc trưng.

- Genome trong manifest: **1667**; tất cả trạng thái QC: `pending`.
- Thuốc ứng viên: **20**; dòng nguồn: **32313**; cặp duy nhất: **32313**.
- Cặp đạt kiểm tra nguồn/parse và ghép genome trước QC: **32313**; cặp chưa đạt: **0**.
- `eligible_mic=pending` là chưa thể chốt train: cần QC genome, graph và split. Không áp bộ lọc S/I/R.
- Số cặp không có dòng đo trong lưới genome có nguồn × thuốc: **1027**; không tạo dòng hay nhãn giả.
- Chuỗi không dấu (exact): **4738**; có cận trên: **6985**; có cận dưới: **20590**; chưa parse: **0**.
- Exact nghĩa là giá trị được báo không có dấu giới hạn; không khẳng định đo chính xác tuyệt đối.
- SHA-256 CSV: `3c08ea764764db16e0a69e80d6013b196133b22d0ad70bbcba9b35e0cf0a1876`; SHA-256 bảng S3: `888eec311d771cf753f60bc965d9dda0e6f5f6be3a36d2e705ac8f11c0316f94`; đối chiếu toàn bộ sáu cột, cùng thứ tự.
- Nguồn công bố đơn vị µg/mL (= mg/L), phương pháp BD-Phoenix ở mức nghiên cứu; chưa kiểm chứng QC cho từng phép xét nghiệm.

## Phân bố theo thuốc

| Thuốc | Cặp | Exact | Cận trên | Cận dưới | Ngưỡng/giá trị thấp nhất | Ngưỡng/giá trị cao nhất | Đủ trước QC | Cần xem xét | Không có dòng đo* |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Amikacin | 1667 | 354 | 1210 | 103 | 4 | 32 | 1667 | 0 | 0 |
| Ampicillin | 1666 | 30 | 1 | 1635 | 2 | 16 | 1666 | 0 | 1 |
| Ampicillin/Sulbactam | 1664 | 209 | 0 | 1455 | 2 | 16 | 1664 | 0 | 3 |
| Aztreonam | 1644 | 149 | 180 | 1315 | 1 | 16 | 1644 | 0 | 23 |
| Cefazolin | 1667 | 55 | 43 | 1569 | 1 | 32 | 1667 | 0 | 0 |
| Cefepime | 1571 | 398 | 383 | 790 | 0.5 | 16 | 1571 | 0 | 96 |
| Cefoxitin | 1645 | 394 | 423 | 828 | 4 | 16 | 1645 | 0 | 22 |
| Ceftazidime | 1667 | 196 | 86 | 1385 | 0.5 | 16 | 1667 | 0 | 0 |
| Ceftriaxone | 1667 | 100 | 135 | 1432 | 0.5 | 32 | 1667 | 0 | 0 |
| Cefuroxime sodium | 1575 | 31 | 75 | 1469 | 4 | 16 | 1575 | 0 | 92 |
| Ciprofloxacin | 1664 | 82 | 158 | 1424 | 0.5 | 2 | 1664 | 0 | 3 |
| Gentamicin | 1667 | 333 | 651 | 683 | 0.5 | 8 | 1667 | 0 | 0 |
| Imipenem | 1666 | 213 | 1120 | 333 | 0.25 | 8 | 1666 | 0 | 1 |
| Levofloxacin | 1666 | 48 | 331 | 1287 | 1 | 4 | 1666 | 0 | 1 |
| Meropenem | 1660 | 170 | 1127 | 363 | 0.023 | 16 | 1660 | 0 | 7 |
| Nitrofurantoin | 895 | 159 | 17 | 719 | 16 | 64 | 895 | 0 | 772 |
| Piperacillin/Tazobactam | 1662 | 589 | 25 | 1048 | 2 | 64 | 1662 | 0 | 5 |
| Tetracycline | 1667 | 657 | 232 | 778 | 1 | 8 | 1667 | 0 | 0 |
| Tobramycin | 1666 | 471 | 472 | 723 | 0.5 | 8 | 1666 | 0 | 1 |
| Trimethoprim/Sulfamethoxazole | 1667 | 100 | 316 | 1251 | 0.5 | 2 | 1667 | 211 | 0 |

*Thiếu dòng đo tính trên các ID có ít nhất một bản ghi trong CSV; không suy nguyên nhân thiếu. Cột thấp nhất/cao nhất là số hoặc ngưỡng được báo theo mg/L, không phải MIC thật nhỏ nhất/lớn nhất khi có dấu giới hạn.

## Cờ xem xét và lý do chưa đạt

- `secondary_0.5_9_differs_from_0.5_9.5_source_records`: **211** cặp. Nguồn S3 ghi `<=0.5/9`, trong khi các dòng khác ghi `<=0.5/9.5`. Không xác định được từ S3 vì sao khác; giữ cả hai nguyên văn. Đích thành phần đầu dùng theo bài gốc; cờ chưa tự loại cặp, cần đối chiếu nguồn phòng xét nghiệm nếu có.
- Không có cặp bị loại ở bước kiểm tra nguồn/parse và ghép genome.

## Đọc các tệp

- `data/manifests/sample_manifest.tsv`: một dòng/genome, SHA-256 được tính lại từ file.
- `data/targets/mic_targets.tsv`: một dòng/cặp, giữ MIC gốc và cận log2; `-inf`/`inf` là cận vô hạn, ô trống là không áp dụng.
- `data/targets/antibiotic_catalog.tsv` và `mic_target_rules.json`: ID thuốc, thành phần, nguồn và quy tắc tạo đích.
- `reports/mic_distribution.tsv`: phân bố chi tiết MIC gốc theo thuốc. `data/targets/mic_target_conflicts.tsv`: bản ghi trùng khóa cần xử lý (có thể chỉ có header).
- Thuốc phối hợp dùng thành phần đầu làm đích theo bài gốc, giữ thành phần thứ hai. Không tự sửa bất đồng ở cột nồng độ phụ.
- Chưa thực hiện QC sinh học, kiểm tra loài, genome gần trùng, tạo graph, split hoặc huấn luyện. Một genome có nhiều thuốc không phải nhiều genome độc lập.

Nguồn: [Nguyen và cộng sự 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC5765115/); [bảng S3](https://static-content.springer.com/esm/art%3A10.1038%2Fs41598-017-18972-w/MediaObjects/41598_2017_18972_MOESM2_ESM.xlsx); [đặc tả MIC](../../docs/DAC_TA_DU_DOAN_MIC.md).
