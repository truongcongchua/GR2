# Giai đoạn 2: dữ liệu và theo dõi

Theo [kế hoạch toàn bộ đồ án](../../docs/KE_HOACH_DO_AN.md), cần xử lý dữ liệu đủ điều kiện từ toàn bộ nguồn. Kiểm kê hiện có 30 pilot và 66 mẫu full thành công, tổng 71 genome khác nhau trước lọc; đây là tiến độ kỹ thuật, không phải cỡ mẫu cuối. Lô toàn bộ đã được dừng trước đây. Code chạy lô và môi trường vẫn cần giữ để hoàn thiện quy trình; kiểm tra trạng thái, cách chạy lại mẫu lỗi và cấu hình trước khi tiếp tục. Xem [hướng dẫn giữ/dọn](../../docs/DON_DEP_THEO_KE_HOACH_MOI.md). Kết quả Prokka trong thư mục này và inventory Bakta tái sử dụng là hai nguồn khác nhau. [Inventory protein Bakta](../protein_inventory/README.md) hiện bao phủ 1.630 isolate theo cohort QC tạm thời, nhưng không làm QC assembly trở thành đã khóa. Phần dưới mô tả cách vận hành code hiện có.

Quy tắc phân tích và giới hạn QC ở `QC_POLICY.md`; kết quả, phiên bản và tiến độ tóm tắt ở `../reports/bao_cao_giai_doan_2.md`.

Khi các tiến trình đang chạy, có thể kiểm tra:

```bash
find mic_gnn/genome_processing/pilot -name status.json | wc -l
find mic_gnn/genome_processing/pilot -name amr_status.json | wc -l
python mic_gnn/scripts/genome_collect_species.py
tail -30 mic_gnn/genome_processing/continuation.log
```

`status.json` và `amr_status.json` có thể ghi lỗi; đếm file không đồng nghĩa thành công. Kết quả pilot chỉ hoàn chỉnh khi cả `pilot_status.tsv` và `pilot_amr_status.tsv` đã được ghi. Các bảng `pilot_validation.tsv`, `pilot_call_review.tsv`, `pilot_porin_comparison.tsv` và `pilot_protein_coordinates.tsv` là snapshot; supervisor sẽ dựng lại sau khi pilot xong.

Supervisor `genome_continue.py` chờ pilot và các lô loài thành công, xác thực đủ ID và tệp, lưu `execution_policy.json`, sau đó chạy phân tích toàn bộ với 4 tác vụ (2 CPU/tác vụ). Nó dừng nếu pilot/định loài thất bại, hoặc quá 3 giờ chưa có đủ kết quả; xem `continuation.log`. Không chạy thêm một bản supervisor cùng lúc. Bộ phân tích toàn bộ ghi `full/<sample_id>/status.json` sau từng mẫu, cùng log và đầu ra; `full/summary.tsv` chỉ xuất hiện khi xong cả cohort. Sau đó sẽ tạo `full/genome_qc.tsv`, `full/mic_pair_qc.tsv`, `full/protein_coordinates.tsv`, `full/amrfinder_review.tsv`, `full/porin_summary.tsv` và `../reports/bao_cao_giai_doan_2_toan_bo.md`.

Tất cả eligibility cuối vẫn pending. Mẫu lỗi hoặc có cảnh báo phải rà soát; trạng thái không có đột biến porin được báo không khẳng định gene vắng mặt hoặc protein hoạt động. Không xóa hoặc chạy lại trực tiếp lên thư mục output Prokka đang tồn tại; kiểm tra log và trạng thái trước khi xử lý lỗi. Danh sách môi trường explicit và `database_sha256.tsv` lưu phiên bản và nguồn/kiểm tra toàn vẹn; dữ liệu gốc vẫn được đọc tại đường dẫn manifest.
