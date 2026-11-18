# Chính sách QC giai đoạn 2 (chưa khóa)

Quyết định theo yêu cầu: chỉ *Klebsiella pneumoniae* với định loài `strong` tiếp tục được xem xét; mẫu `weak`, `unknown` hoặc loài khác bị đánh dấu loại theo loài. QC assembly và nhóm Mash chưa khóa; mẫu còn lại vẫn `pending`. Bảng `species_assembly_review.tsv` lưu cảnh báo và trạng thái, `species_qc_summary.json` lưu số lượng. Không xóa genome hay các dòng MIC.

- Bắt buộc xem xét lỗi đọc FASTA, assembly rỗng và SHA-256 khác manifest; các trường hợp này không được chọn pilot tự động. SHA-256 file giống nhau chỉ chứng minh nội dung file trùng; SHA khác không chứng minh hai genome độc lập. Cần thêm so sánh nội dung trình tự và gần trùng trước khi nhóm split.
- Báo chiều dài tổng, số contig, N50, số và tỷ lệ N, ký tự khác A/C/G/T/N. Các trị số này không tự xác minh loài, độ nhiễm hoặc sự hoàn chỉnh. Chưa đặt ngưỡng kích thước/N50/contig hoặc loại mẫu khi chưa xem pilot và kiểm chứng nguồn.
- Chọn tối đa 30 genome bằng tối đa hóa tham lam số nhóm chưa phủ, với thứ tự sample_id để phá hòa. Nhóm gồm thuốc, kiểu quan sát và cận/giá trị log2 thấp/cao theo tứ phân vị riêng thuốc, cùng ba nhóm số contig. Cận censor chỉ là cận, không phải MIC thật. Chi tiết từng lựa chọn nằm trong `pilot_selection.tsv`; chọn pilot không định nghĩa split hay hiệu năng cuối.
- Chỉ kết luận không phát hiện khi công cụ/DB đúng phiên bản chạy thành công và đầu vào đủ chất lượng; lỗi chạy, chưa chạy, mảnh ở mép contig hoặc bằng chứng không đủ phải phân biệt với không phát hiện.
- Các cặp MIC của mẫu bị loại theo loài được đánh dấu `eligible_mic=false`, lý do `genome_species_excluded`; các cặp khác vẫn pending. Quyết định assembly chờ người dùng hỏi thầy; cảnh báo không tự động làm mẫu bị loại.

## Rà soát bổ sung 27/10/2026

- Bổ sung 6 mẫu cực trị tại `qc_extremes.tsv`, ngoài danh sách pilot, để kiểm tra kích thước, N50 và số contig. Kleborate 3.1.3 cảnh báo N50 < 10.000, tổng kích thước ngoài khoảng riêng loài và mọi base mơ hồ; các cảnh báo là cờ rà soát, không tự động loại.
- Phép rà soát hit AMRFinder đánh dấu khoảng cách ≤30 bp tới đầu hoặc cuối contig và coverage <90% làm tiêu chí xem xét kỹ. Đây là ngưỡng sàng lọc pilot do dự án đặt, không tự suy chức năng hay áp làm ngưỡng loại toàn bộ.
- Nhóm Mash k=21, sketch=10.000, ngưỡng thăm dò 0,001 là thành phần liên thông, chưa chốt làm nhóm split; cạnh bắc cầu có thể nối các mẫu có khoảng cách trực tiếp lớn hơn ngưỡng.
- Prokka 1.14.6 `--noanno` tạo CDS và trình tự để AMRFinderPlus tìm độc lập. Sản phẩm CDS trong GFF được ghi `unannotated protein`; không coi đây là annotation chức năng đầy đủ. Trên mẫu 573.13048, so sánh với Prokka mặc định cho 5.090 protein có ID và trình tự giống nhau; phép kiểm chứng này chưa chứng minh tương đương trên mọi assembly.
- Trong bảng rà soát AMRFinder, identity <90% được gắn cờ như một gợi ý cần xem; các hit HMM có thể dùng tiêu chí khác và không được tự loại chỉ vì identity. Tọa độ protein khác CDS được gắn cờ, không sửa âm thầm.
- Bước mở rộng chỉ bắt đầu sau khi 30 mẫu pilot có tệp annotation/AMR hợp lệ và tất cả các lô định loài kết thúc thành công. Phân tích mở rộng là thu thập lời gọi cho mọi genome với trạng thái eligibility `pending`; genome khớp loài yếu không tự nhận tùy chọn AMRFinder theo loài.
