# Dữ liệu và bản nền MIC

**Bắt đầu tại [kế hoạch toàn bộ đồ án](../docs/KE_HOACH_DO_AN.md).** Dùng toàn bộ dữ liệu đủ điều kiện sau kiểm tra chất lượng để xây dựng, huấn luyện và đánh giá mô hình MIC. Bộ 30 mẫu và các kết quả đã tính dùng cho kiểm tra kỹ thuật, không xác định phạm vi hoàn thành đồ án. Danh sách giữ/dọn ở [hướng dẫn dọn workspace](../docs/DON_DEP_THEO_KE_HOACH_MOI.md).

Phần dưới mô tả manifest genome và đích `Actual MIC` được chuẩn bị ở giai đoạn 1. Các bảng này là đầu ra trước QC sinh học, chưa phải tập train đã chốt; mô hình pilot không thay đổi trạng thái eligibility của toàn bộ nguồn.

- `data/manifests/sample_manifest.tsv`: một dòng/genome, đường dẫn, SHA-256, liên kết ID và trạng thái QC.
- `data/targets/mic_targets.tsv`: một dòng/cặp genome–kháng sinh, MIC gốc, dấu, thành phần và cận log2; có ID và số dòng của nguồn.
- `data/targets/antibiotic_catalog.tsv`: danh mục thuốc và quy tắc dùng thành phần đầu với thuốc phối hợp.
- `data/targets/mic_target_rules.json`: phiên bản quy tắc, SHA-256 nguồn, đơn vị, cách parse và loss dự kiến.
- `data/targets/mic_target_conflicts.tsv`: ghi mọi dòng của các cặp trùng khóa; hiện chỉ có header.
- `data/sources/source_table_S3.xlsx`: bản sao bảng nguồn S3 dùng đối chiếu CSV; `previous_meropenem_I.tsv` lưu 115 ID của kết quả S/R cũ chỉ để kiểm tra không bỏ sót các mẫu đó.
- `reports/bao_cao_giai_doan_1.md` và `reports/mic_distribution.tsv`: số lượng, lý do loại/cờ và phân bố chi tiết.

`pre_qc_target_eligible=true` chỉ nghĩa là bản ghi đã ghép genome, có nguồn và parse được. `eligible_mic=pending` nghĩa là chưa có kết luận train do QC/graph chưa hoàn thành; cặp của genome bị loại theo loài có `eligible_mic=false`. Không lọc MIC dựa trên S/I/R; không dùng `eligible_main_sr` của thư mục cũ. `log2_mic` chỉ có cho kết quả không mang dấu; với kết quả có dấu, dùng `log2_lower`, `log2_upper` cùng `observation_type` và cờ đóng/mở. `-inf` và `inf` là cận vô hạn, ô trống là không áp dụng.

Với Trimethoprim/Sulfamethoxazole, 211 dòng `<=0.5/9` có cờ vì nguồn còn ghi `<=0.5/9.5` ở các dòng khác. Thành phần thứ hai được giữ nguyên; đích thành phần đầu thực hiện theo bài nguồn. Cờ là thông tin cần xem xét, không tự sửa số và không loại cặp khỏi danh sách sơ bộ. Chưa có bằng chứng xác định nguyên nhân khác biệt.

Tạo lại (cần Python và `openpyxl`; đọc khoảng 9 GB genome để tính lại SHA-256):

```bash
python mic_gnn/scripts/build_mic_targets.py
python mic_gnn/scripts/validate_mic_targets.py
```

Script yêu cầu `data_map.csv` và bảng S3 đúng hash đã xác minh và đối chiếu toàn bộ các dòng. Nếu đầu vào thay đổi, script dừng để điều tra thay vì tự coi nguồn mới tương đương. Các tùy chọn `--csv`, `--genome-dir`, `--s3` chỉ thay đường dẫn; nội dung CSV/S3 vẫn phải khớp hash đã chốt. Script ghi các tệp đầu ra cố định trong `mic_gnn/` và không chỉnh dữ liệu nguồn.

Nguồn S3 và danh sách đối chiếu đã nằm trong `mic_gnn/data/sources/`.

Đặc tả chung tại [DAC_TA_DU_DOAN_MIC.md](../docs/DAC_TA_DU_DOAN_MIC.md); kế hoạch toàn bộ đồ án tại [KE_HOACH_DO_AN.md](../docs/KE_HOACH_DO_AN.md).

Quyết định loại theo loài và cảnh báo assembly đang chờ xem: [species_assembly_review.tsv](genome_processing/species_assembly_review.tsv), [tóm tắt](genome_processing/species_qc_summary.json). Không xóa genome hoặc các cặp MIC đã loại. Script `build_mic_targets.py` từ chối ghi đè manifest sau khi có quyết định QC.

Mô hình đa thuốc (20 kháng sinh), G1 v2 và biểu diễn thuốc: [multidrug/README.md](multidrug/README.md). Từ 11/11/2026 mọi huấn luyện và đánh giá dùng cả 20 kháng sinh; các thư mục `shared_encoder`, `context_graph` cũ chỉ còn là lịch sử meropenem.
