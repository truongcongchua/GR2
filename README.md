# Dự đoán MIC của 20 kháng sinh từ genome *Klebsiella pneumoniae*

Với genome của một chủng *K. pneumoniae*, dự đoán MIC (log₂, kèm độ bất định) cho 20 kháng sinh, ưu tiên khả năng dự đoán trên **dòng vi khuẩn chưa gặp**. Dữ liệu: 1.630 genome sau QC, 31.598 cặp genome–thuốc (Nguyen và cộng sự 2018, BD-Phoenix). Mọi thí nghiệm chạy trên cả 20 thuốc.

## Đọc theo thứ tự

1. [01. Bài toán, dữ liệu, nhãn MIC và cách chia tập](docs/01_BAI_TOAN_DU_LIEU.md): nguồn dữ liệu, nhãn bị cắt, QC genome, split, môi trường.
2. [02. Xử lý genome, protein và đặc trưng](docs/02_XU_LY_GENOME_DAC_TRUNG.md): Bakta, AMRFinder, STRING, gene family, đặc trưng protein, đồ thị, đặc trưng thuốc.
3. [03. Mô hình, đánh giá và kết quả](docs/03_MO_HINH_KET_QUA.md): kiến trúc đa thuốc, loss, chỉ số (macro NLL, VME/ME), dòng thời gian kết quả, việc tiếp theo, bản đồ code.
4. [Từ điển thuật ngữ](docs/TU_DIEN_THUAT_NGU.md): tra khi gặp từ lạ.

Ý tưởng đang thử (mỗi file một hướng): [Idea từ lĩnh vực khác](Idea%20từ%20lĩnh%20vực%20khác.md), [1a](Idea%201a%20-%20Recommender%20isolate%20x%20thuoc.md), [1d](Idea%201d%20-%20Tuong%20tac%20dac%20trung%20tren%20tap%20locus.md), [8](Idea%208%20-%20Tong%20quat%20hoa%20sang%20dong%20chua%20gap.md), [9](Idea%209%20-%20Xep%20hang%20node%20theo%20MI.md), [độ đo xếp hạng node](Độ%20đo%20xếp%20hạng%20node%20protein.md). Đề xuất đề tài gốc (chỉ meropenem): [T2-v2](T2-v2.md).

## Cấu trúc thư mục

| Đường dẫn | Nội dung |
|---|---|
| `docs/` | Ba tài liệu luồng chính, từ điển, sơ đồ (`diagrams/`), danh sách gói môi trường |
| `mic_gnn/data/` | Manifest genome, nhãn MIC và S/I/R, ngưỡng CLSI, split |
| `mic_gnn/scripts/` | Tạo nhãn, QC genome (`genome_*`), chia tập |
| `mic_gnn/genome_processing/` | Kết quả QC, định loài, Mash, MLST; môi trường công cụ tin sinh |
| `mic_gnn/protein_inventory/` | Inventory protein Bakta, nối AMRFinder |
| `mic_gnn/gene_family/` | Gene family Panaroo (chỉ train) |
| `mic_gnn/shared_encoder/` | Đặc trưng protein, CNN chuỗi, phép thử E1–E4 và hai nhánh A–D (meropenem) |
| `mic_gnn/context_graph/` | Đồ thị bối cảnh gene G1 v1 (meropenem) |
| `mic_gnn/graph_model/` | Loss có xét cận, mapping STRING và graph pilot |
| `mic_gnn/multidrug/` | **Mô hình 20 thuốc hiện hành**, G1 v2, ML-GCN, Idea 1d, xếp hạng node, các lượt chạy (`runs/`) |
| `baselines/` | Baseline M6 (STRING + gate) và presence |
| `amr_experiments/` | Pilot so sánh đặc trưng AMR |

Mỗi thư mục code có README ngắn: làm gì, lệnh chạy, đầu ra. Dữ liệu genome, bảng trung gian lớn, checkpoint và log không nằm trong git (xem `.gitignore`).

## Bắt đầu nhanh

```bash
cd /media/data3/users/luongdth/KLEBSIELLA
PY=/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python
$PY mic_gnn/multidrug/test_multidrug.py                       # kiểm thử mô hình đa thuốc
$PY -u mic_gnn/multidrug/train.py --context mic_gnn/multidrug/ctx_r5_seed42 \
    --output mic_gnn/multidrug/runs/<run_moi> --configs attn_set
$PY mic_gnn/multidrug/report.py --run mic_gnn/multidrug/runs/<run_moi> --context mic_gnn/multidrug/ctx_r5_seed42
```

Quy ước: thư mục output luôn mới (script không ghi đè); test chỉ đọc sau khi khóa thiết kế; mọi báo cáo kèm VME/ME.
