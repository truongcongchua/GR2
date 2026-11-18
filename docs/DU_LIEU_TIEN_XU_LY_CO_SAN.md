# Dữ liệu tiền xử lý có sẵn

Kiểm tra ngày 05/11/2026. Các đầu ra chính dưới đây phủ đủ 1.667 ID trong manifest.

| Thư mục | Nội dung |
|---|---|
| `/media/data3/users/nguyendp/raw_data/results/` | 1.667 AMR CARD + 1.667 VFDB, bằng ABRicate |
| `nguyendp/raw_data/extracted_results/` | 3.334 CSV tên gene và trình tự nucleotide AMR/VF |
| `nguyendp/raw_data/lan1/` | Ma trận presence: 262 gene AMR, 336 gene VF |
| `nguyendp/raw_data/results_bakta/` | Annotation Bakta; FAA, FFN và GFF3 đã dùng cho cả 1.630 mẫu trong cohort QC tạm thời |
| `/media/data3/users/huydd/API-1k6/datalocal/` | AMRFinder, VFDB, FAA, protein AMR+VF, mapping STRING, mạng, ESM-2 và graph cho 1.667 mẫu |
| `huydd/amrfinder_result_rawdata/result-csv/result.csv` | Ma trận presence 222 ký hiệu AMRFinder |
| `huydd/vilurence_result_rawdata/result-csv/virulence_matrix.csv` | Ma trận presence 336 gene VF |

Đường dẫn rút gọn trong bảng tính từ `/media/data3/users/`.

Graph `graph322d/`: theo code, node gồm ESM-2 320 chiều + identity + bitscore; cạnh có 8 feature STRING. Có code GAT/checkpoint trong `GNNnew/`, `GNNpart2/`. Chưa xác thực toàn bộ nội dung embedding/graph.

Lưu ý: CARD và AMRFinder là hai nguồn gọi AMR khác nhau. Không dùng `NUM_FOUND` trong ma trận Nguyên làm số lượng gene vì đã bị nhị phân hóa. Manifest hiện giữ 1.630 mẫu; áp dụng danh sách này khi train.

## Hướng tiếp tục

Dùng đầu ra có sẵn để chạy baseline, không chạy lại tiền xử lý sinh học. Theo quyết định mới, baseline graph chính là [M6 với gate theo isolate](../baselines/M6.md), dùng đặc trưng thành phần amino acid/độ dài từ FAA, STRING và AMR/VF (không ESM) để dự đoán meropenem. MLP presence giữ làm mốc phụ. Tái dùng nhãn và split nhóm hiện có; giữ nguyên dấu giới hạn đo trong loss.

## Inventory protein đã hợp nhất

[Inventory v1](../mic_gnn/protein_inventory/README.md) giữ một dòng cho mỗi protein Bakta của 1.630 isolate: 8.451.484 protein có CDS, trong đó 8.316.862 chưa nằm trong tập AMR/VF từng được đưa đi mapping STRING. Manifest ghi hash nguồn và số lượng theo isolate; bảng mapping kế thừa HuyDD chỉ áp dụng cho tập được chọn. Không gộp protein cùng STRING ID và không suy plasmid copy number từ số bản ghi.

Bảng nối AMRFinder có 45.473 lời gọi trên 44.605 protein, gồm 6.154 lời gọi `ALLELEX`; 10.980 lời gọi chưa nối theo quy tắc contig/tọa độ. Có 105.075 protein nối được provenance so sánh biến thể theo node từ pipeline v2; không phải mọi protein đều có event hay reference khả dụng. Family, allele và biến thể theo reference family chưa hoàn chỉnh; thiếu dữ liệu không phải kết quả âm tính. Cohort dùng quyết định loài/dòng hiện tại, QC assembly và split cuối chưa khóa.

## Định danh gene family và STRING

Protein inventory có khóa `(sample_id, protein_id)`; STRING ID là mapping để dùng graph prior, không phải khóa protein xuyên isolate. Hệ `family_id` được xây riêng cho train của từng split/fold từ pangenome, rồi đóng băng reference để gán validation/test. Những protein không gán được family hoặc không có STRING vẫn giữ trình tự, đặc trưng trình tự riêng và trạng thái unknown; không suy gene vắng mặt. Xem quy trình, kiểm tra ID và giới hạn của phương pháp tại [gene_family/README.md](../mic_gnn/gene_family/README.md), và hợp đồng graph tại [kế hoạch](KE_HOACH_DO_AN.md). Split thăm dò đã lọc cohort không thay thế split cuối theo lineage.

Lượt Panaroo thăm dò trên 1.142 isolate train đã tạo 16.106 family; 5.858.301/5.892.753 protein inventory train có membership. Có 34.452 protein train chưa có membership và 19.009 ID Panaroo không khớp inventory, hai số có mẫu số khác nhau. Validation/test chưa được gán; xem [kết quả và quy trình](../mic_gnn/gene_family/README.md#membership-panaroo-train-seed-42).
