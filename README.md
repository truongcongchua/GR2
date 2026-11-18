# Đồ án dự đoán MIC từ genome Klebsiella

Bài toán: dự đoán MIC của **20 kháng sinh** cho *K. pneumoniae* từ genome; mỗi quan sát là một cặp isolate–kháng sinh. Bắt đầu với [kế hoạch đồ án](docs/KE_HOACH_DO_AN.md) và [đặc tả dữ liệu MIC](docs/DAC_TA_DU_DOAN_MIC.md). Các kết quả pilot chỉ dùng để phát triển; QC và split cuối vẫn chưa chốt.

[Dữ liệu tiền xử lý có sẵn](docs/DU_LIEU_TIEN_XU_LY_CO_SAN.md) và [baseline dùng trực tiếp ma trận AMR/VF](baselines/README.md).

Mô hình đa thuốc hiện hành (G1 v2, attention theo thuốc, biểu diễn thuốc bằng fingerprint) và kết quả validation: [mic_gnn/multidrug/](mic_gnn/multidrug/README.md). **Quy ước: mọi nghiên cứu chạy trên toàn bộ 20 kháng sinh.**

Baseline graph khởi đầu: [M6 với gate theo isolate, dùng dữ liệu kế thừa](baselines/M6.md). Inventory protein theo từng isolate, bao gồm protein chưa được đưa đi mapping: [hướng dẫn và giới hạn](mic_gnn/protein_inventory/README.md).

Phiên bản M6 dùng biến thể theo vị trí, cách train GPU và kết quả validation mới nhất: [đặc trưng biến thể v2](baselines/VARIANT_FEATURES.md).

## Cấu trúc

| Đường dẫn | Nội dung |
|---|---|
| `docs/` | Kế hoạch, đặc tả và ghi nhận dọn workspace |
| `mic_gnn/data/` | Manifest genome, bảng MIC và bản sao dữ liệu đối chiếu |
| `mic_gnn/scripts/` | Script tạo, kiểm tra MIC và xử lý genome; tiền tố `genome_` dành cho xử lý genome |
| `mic_gnn/genome_processing/` | Kết quả QC, định loài, Mash, annotation, môi trường và cơ sở dữ liệu công cụ |
| `mic_gnn/graph_model/` | Code graph, loss, mapping và kết quả baseline pilot |
| `mic_gnn/protein_inventory/` | Inventory protein Bakta theo isolate, provenance, mapping hiện có và liên kết AMRFinder |
| `mic_gnn/reports/` | Báo cáo và thống kê đã tạo |
| `amr_experiments/` | Code và kết quả pilot so sánh đặc trưng AMR |
| `huydd/`, `gnn_thamkhao.pdf`, `T2-v2.txt`, `baitoan.md` | Tài liệu tham khảo và tài liệu hiện có |

Xem [hướng dẫn dữ liệu MIC](mic_gnn/README.md), [xử lý genome](mic_gnn/genome_processing/README.md), [graph và baseline](mic_gnn/graph_model/README.md), [thử nghiệm AMR](amr_experiments/README.md) để biết lệnh và giới hạn của từng phần.

Các thư mục được truy cập trực tiếp bằng tên mới; đã bỏ các liên kết tên cũ. Môi trường Conda và các bảng đường dẫn đang dùng đã được chuyển sang cấu trúc mới. Log của các lần chạy trước vẫn giữ nguyên nội dung lịch sử. Thông tin đổi đường dẫn nằm trong [biên bản refactor](docs/REFACTOR_PATHS.json). Dữ liệu genome nguồn nằm ngoài workspace.

Hướng dẫn chạy chia tập theo nhóm, gồm chế độ thử và chế độ sau QC: [HUONG_DAN_CHIA_DU_LIEU.md](docs/HUONG_DAN_CHIA_DU_LIEU.md). Có hai split thăm dò tách riêng trong `mic_gnn/data/splits/`: `exploratory_species_qc_seed42` (nhóm Mash, tránh mẫu gần trùng) và `exploratory_lineage_st_seed42` (giữ riêng dòng theo ST).

Môi trường Python của dự án: [hướng dẫn gr2](docs/MOI_TRUONG_GR2.md) và [cấu hình môi trường](environment.yml).
