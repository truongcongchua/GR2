# Gán dòng MLST

Đã chạy `klebsiella_pneumo_complex__mlst` của Kleborate 3.1.3 cho 1.636 genome theo cohort lúc chạy. Sau đó, người nghiên cứu quyết định loại sáu mẫu `2LV/3LV`, còn 1.630 genome đủ điều kiện. Các file kết quả MLST gốc giữ đủ 1.636 mẫu để truy vết; dùng manifest và bảng chính sách nhóm để chọn cohort hiện tại. Module dùng `minimap2` trên CPU; lệnh tái tạo kết quả gốc: `python mic_gnn/scripts/run_lineage_mlst.py --workers 4 --batch-size 50` từ gốc dự án.

- `lineage_assignments.tsv`: một dòng cho mỗi mẫu; `st` giữ nguyên giá trị công cụ, bảy cột allele giữ nguyên giá trị gốc.
- `call_status=exact_st`: khớp ST trong database; dùng được làm nhãn ST đã xác nhận theo schema này.
- `call_status=closest_profile`: giá trị dạng `ST307-1LV` nghĩa là gần profile ST307 với một locus khác; **không** xem là ST307 chính xác. Cần quyết định cách nhóm trước split giữ riêng dòng.
- `call_status=no_call`: công cụ không gán được profile ST.
- `unknown_alleles`: các locus có kết quả không phải số allele khớp chính xác; `*` là khớp không chính xác, `-` là không tìm thấy hit. Xem cột allele gốc để phân biệt.
- `lineage_review.tsv`: chỉ 59 mẫu `closest_profile` hoặc `no_call` để rà soát.
- `run_metadata.json`: phiên bản công cụ, SHA-256 của manifest và cơ sở dữ liệu MLST, số mẫu và thống kê.
- `batches/`: kết quả gốc và log từng lô; script tái sử dụng lô hoàn chỉnh khi chạy lại.

MLST không sử dụng GPU. Bảng kết quả MLST giữ nguyên kết quả công cụ; quy tắc nhóm cho split được lưu riêng bên dưới.

## Quy tắc nhóm cho phân tích dòng chưa gặp

Chạy `python mic_gnn/scripts/prepare_lineage_groups.py` từ gốc dự án. `lineage_grouping_policy.tsv` chứa 1.630 mẫu còn đủ điều kiện và nhãn nhóm dùng **để ràng buộc split**, tách khỏi `raw_st` của Kleborate. 1.577 mẫu exact giữ nhãn ST; 52 mẫu `-1LV` dùng ST gần nhất làm nhãn nhóm bảo thủ, nhưng `raw_st` vẫn là kết quả gần đúng. Một mẫu `NA` có `primary_unseen_st_eligible=false` và `lineage_group_id` trống; mẫu này vẫn thuộc cohort. Không coi mẫu không rõ ST là dòng độc lập.

Mẫu `NA` `573.14412` đã được xem lại bằng chỉ số assembly sẵn có: 3.729.293 bp, 1.702 contig, N50 2.410 bp; các cờ cho thấy assembly phân mảnh và cần thận trọng, chưa xác định được ST thật. Quyết định giữ mẫu trong cohort không đổi. `lineage_grouping_summary.json` lưu số lượng và các chỉ số này.

Sáu mẫu `573.13072`, `573.13273`, `573.13325`, `573.13804`, `573.13835`, `573.13916` đã bị loại theo quyết định của người nghiên cứu; lý do được ghi trong manifest và bảng MIC. Thư mục và script rà soát riêng sáu mẫu đã được xóa theo yêu cầu.

Khi tạo split B, giữ cả các mẫu cùng `lineage_group_id` và cùng nhóm Mash trong một tập. Bảng này chưa phải split cuối; nhóm Mash hiện vẫn là nhóm thăm dò.
