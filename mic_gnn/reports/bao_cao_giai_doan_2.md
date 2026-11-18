> **Lưu ý cập nhật:** Đây là báo cáo lịch sử; 31 genome đã được đánh dấu loại theo loài. Trạng thái hiện tại ở [bảng rà soát](../genome_processing/species_assembly_review.tsv) và [tóm tắt QC](../genome_processing/species_qc_summary.json); QC assembly vẫn chờ.

# Giai đoạn 2 — tiến độ sinh tin học

Trạng thái: **đang chạy, chưa hoàn thành**. Bảng `mic_processed.tsv` giữ nguyên eligibility `pending`; các cờ QC chưa phải quyết định loại mẫu.

## Đã thực hiện

- Quét 1.667 assembly, khớp SHA-256 với manifest; số contig 4–5.155, tổng chiều dài 2.750.007–8.883.036 bp. Không có hai file trùng SHA-256 hoặc hai tập contig có cùng trình tự, xét không phụ thuộc header và thứ tự contig; không loại trừ đảo chiều contig hoặc gần trùng.
- Chọn 30 mẫu pilot bằng quy tắc trong `../genome_processing/QC_POLICY.md`. Kiểm tra bổ sung 6 assembly cực trị. Kleborate 3.1.3 nhận diện cả 30 pilot là *K. pneumoniae*, `strong`; hai pilot có cảnh báo base mơ hồ. Kết quả kích thước, contig và N50 của pilot khớp phép đo độc lập.
- Trong 6 mẫu cực trị, 573.13732 có kích thước 2.750.007 bp và nhận diện loài `weak`. Mẫu 573.12957 có 5.155 contig, 573.13353 dài 8.883.036 bp, và 573.14412 có N50 2.410 bp; Kleborate gắn cờ bất thường. Các cờ cần xem xét, không tự động loại.
- Mash 2.3, k=21, sketch=10.000, ngưỡng thăm dò 0,001 cho 343 thành phần liên thông, nhóm lớn nhất 559 mẫu. Đây là single-linkage, có thể nối dây chuyền; chưa là split hay bằng chứng tất cả cặp cùng nhóm cách nhau dưới 0,001. Chi tiết `../genome_processing/mash_summary.json`, `../genome_processing/mash_provisional_groups.tsv`.
- Đã cài Prokka 1.14.6, AMRFinderPlus 4.2.7 với DB 2026-08-07.1 và Kleborate 3.1.3 trong môi trường riêng; danh sách package tại `../genome_processing/env_*_explicit.txt`, SHA-256 các file cơ sở dữ liệu tại `../genome_processing/database_sha256.tsv`. Không dùng môi trường thất bại trước đó.
- Thử Prokka mặc định và `--noanno` trên 573.13048 cho cùng 5.090 protein với ID và chuỗi giống nhau; lần lượt 8 phút 21 giây và 45 giây trong điều kiện chạy khác nhau. Đây chỉ là đối chiếu một genome. `--noanno` không gán chức năng CDS; AMRFinderPlus tìm AMR và tập gene `--plus` riêng. AMRFinderPlus đã chạy thử thành công, xuất contig, tọa độ, phương pháp, coverage và identity.

## Đang chạy

Pilot Prokka `--noanno` và AMRFinderPlus đã hoàn thành 30/30 mẫu; trạng thái và log riêng tại `../genome_processing/pilot/`. Xác thực 30 mẫu thành công, thu 1.026 hit AMR/plus, không phát hiện ID protein thiếu hoặc tọa độ vượt giới hạn contig. Trong các hit, 17 gần mép contig, 19 có coverage <90%, và 94 có identity <90% (các nhóm có thể chồng nhau; một số hit HMM dùng tiêu chí khác). Chi tiết `../genome_processing/pilot_validation.tsv`, `pilot_call_review.tsv`, `pilot_porin_comparison.tsv` và `pilot_protein_coordinates.tsv`. Cờ đầu contig ≤30 bp, identity/coverage <90% là ngưỡng rà soát, không tự xác nhận mất chức năng; hit HMM có phương pháp đánh giá riêng.

Kiểm tra loài và QC assembly cho toàn bộ manifest đang chạy trong `../genome_processing/species_all/`. Lệnh `python mic_gnn/scripts/genome_collect_species.py` chỉ tổng hợp các lô đã hoàn thành và kiểm tra đủ ID. `../genome_processing/continuation.log` ghi tiến độ supervisor: chỉ khi pilot hợp lệ và các lô loài thành công mới bắt đầu phân tích toàn bộ bằng `genome_full_analysis.py`; sau đó tổng hợp QC genome và cặp MIC. Dung lượng và thời gian cuối phải đo khi các bước hoàn tất.

## Việc còn lại và giới hạn

Kiểm tra toàn bộ kết quả pilot, hit cắt cụt/gần mép contig và sự khác biệt định nghĩa Omp giữa hai công cụ; hoàn thành phân tích toàn bộ và rà soát các lô lỗi. Kleborate AMR/porin hiện chạy trên pilot, còn pipeline toàn bộ dùng AMRFinderPlus; không mặc định chúng bao phủ cùng tập biến thể. Các hit `--plus` chỉ phản ánh phạm vi DB, không phải danh mục virulence đầy đủ. Việc khóa QC cuối và quyết định eligibility phụ thuộc kiểm tra các trường hợp cảnh báo và graph; chưa xem các giá trị đang chờ như vắng mặt gene hoặc mẫu bị loại.
