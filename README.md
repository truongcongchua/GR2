# Dự đoán MIC của 20 kháng sinh từ genome *Klebsiella pneumoniae*

Với genome của một chủng *K. pneumoniae*, dự đoán MIC (log₂, kèm độ bất định) cho 20 kháng sinh, ưu tiên khả năng dự đoán trên **dòng vi khuẩn chưa gặp**. Dữ liệu: 1.630 genome sau QC, 31.598 cặp genome–thuốc (Nguyen và cộng sự 2018, BD-Phoenix). Mọi thí nghiệm chạy trên cả 20 thuốc.

## Trạng thái (13/12/2026)

- **Mô hình tốt nhất:** `graph+dropnode+bins` — đồ thị gene trên tập node T1, DropNode 0,2, đầu ra xác suất theo từng nấc pha loãng. Macro NLL theo khoảng **0,620**; VME/ME **3,8 / 12,6%**, sau khi chọn vạch gọi kháng theo từng thuốc (F1) là **4,6 / 10,3%**.
- **Đo trên 5 fold Mash × 3 seed của train + validation. Test 324 chủng chưa đọc.**
- **Cạnh của đồ thị chưa bao giờ giúp rõ rệt.** Phần thắng đến từ chọn node, DropNode, đầu ra theo nấc và thông tin bên trong gene. Chi tiết và lý do: [04](docs/04_KET_QUA.md).
- **Việc tiếp theo:** chạy test một lần; thử thay G1 bằng đồ thị tương tác học được ([05](docs/05_HUONG_TIEP_THEO.md)).

## Đọc theo thứ tự

| | Tài liệu | Nội dung |
|---|---|---|
| 1 | [01. Bài toán và dữ liệu](docs/01_BAI_TOAN_DU_LIEU.md) | Nguồn dữ liệu, nhãn MIC bị kiểm duyệt, nhãn S/I/R, QC genome, cách chia tập, môi trường |
| 2 | [02. Xử lý genome và đặc trưng](docs/02_XU_LY_GENOME_DAC_TRUNG.md) | Bakta, AMRFinder, gene family, đặc trưng protein và vector biến thể, đồ thị, đặc trưng thuốc |
| 3 | [03. Mô hình và cách đánh giá](docs/03_MO_HINH_DANH_GIA.md) | Kiến trúc, hàm mất mát, chỉ số, quy tắc nhận một cấu hình, tên cấu hình, bản đồ code |
| 4 | [04. Kết quả](docs/04_KET_QUA.md) | Mọi kết quả theo thứ tự thời gian, gồm cả kết quả âm, và kết luận hiện tại |
| 5 | [05. Hướng tiếp theo](docs/05_HUONG_TIEP_THEO.md) | Việc còn mở theo thứ tự ưu tiên, và bảng các hướng đã loại kèm lý do |
| | [Từ điển thuật ngữ](docs/TU_DIEN_THUAT_NGU.md) | Tra khi gặp từ lạ (sinh học, học máy, đồ thị, cách đánh giá) |
| | [Tham khảo](docs/tham_khao/) | Tra cứu tài liệu ngoài, nghi vấn về bài Ryu 2024, đề xuất đề tài gốc, PDF |

Người mới nên đọc 01 → 02 → 03, rồi tra từ điển khi cần; 04 và 05 là phần tra cứu khi làm tiếp.

## Cấu trúc thư mục

| Đường dẫn | Nội dung |
|---|---|
| `docs/` | Tài liệu luồng chính, từ điển, tham khảo (`tham_khao/`), sơ đồ (`diagrams/`), danh sách gói môi trường |
| `mic_gnn/data/` | Manifest genome, nhãn MIC và S/I/R, ngưỡng CLSI, các split (gồm `splits/mash_cv5_seed42/`) |
| `mic_gnn/scripts/` | Tạo nhãn, QC genome, chia tập |
| `mic_gnn/genome_processing/` | Kết quả QC, định loài, Mash, MLST; môi trường công cụ tin sinh |
| `mic_gnn/protein_inventory/` | Bảng protein Bakta, nối kết quả AMRFinder |
| `mic_gnn/gene_family/` | Gene family Panaroo (chỉ train) |
| `mic_gnn/shared_encoder/` | Đặc trưng protein, CNN chuỗi |
| `mic_gnn/graph_model/` | Hàm mất mát có xét nhãn kiểm duyệt |
| `mic_gnn/multidrug/` | **Mô hình 20 thuốc hiện hành**: đồ thị to, huấn luyện, phân tích lỗi (`data_check/`), các lượt chạy (`runs/`) |
| `mic_gnn/context_graph/`, `baselines/`, `amr_experiments/` | Giai đoạn meropenem: đồ thị G1 bản 1, baseline M6, pilot đặc trưng AMR |
| `bao_cao_tuan/` | Báo cáo gửi người hướng dẫn |

Mỗi thư mục code có README ngắn: làm gì, lệnh chạy, đầu ra. Dữ liệu genome, bảng trung gian lớn, checkpoint và log không nằm trong git (xem `.gitignore`).

## Bắt đầu nhanh

```bash
cd /media/data3/users/luongdth/KLEBSIELLA/mic_gnn/multidrug
PY=/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python
$PY test_big_graph.py                                    # kiểm thử
$PY train_big.py --output runs/<ten_luot_moi> --nodesets T1 --modes real \
    --configs graph+dropnode+bins --device cpu --allow-cpu --threads 1 --shard 0/4
$PY kaggle_idea10/screen_report.py runs/<ten_luot_moi> --metric interval --base e1_disc
```

Quy ước: thư mục output luôn mới (script không ghi đè); test chỉ đọc sau khi khóa thiết kế; mọi báo cáo kèm VME/ME; đặt ngưỡng quyết định **trước** khi xem số.
