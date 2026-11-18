# Kết quả dọn workspace theo kế hoạch đồ án

Đã dọn ngày 27/10/2026 theo yêu cầu. Kế hoạch thực hiện chính ở [KE_HOACH_DO_AN.md](KE_HOACH_DO_AN.md). Các đường dẫn tính từ `KLEBSIELLA/`.

## Đã dọn

- Các lượt chạy bị thay thế: `mic_gnn/graph_model/pilot_mapping_90_80/`, `pilot_baseline_interrupted/`, `pilot_baseline_prior_gcn_bias/` và `mic_gnn/genome_processing/pilot_full_interrupted/`.
- Các đầu ra thử Prokka: `mic_gnn/genome_processing/prokka_smoke/`, `prokka_noanno_smoke/`; môi trường thử `mic_gnn/genome_processing/env/`; cache Python trong code dự án và bốn file PID cũ.
- Nhãn và ví dụ classifier cũ: `stage1_mic_labels/`, `reproduction_gnn/` cùng môi trường của nó.
- Tài liệu ngoài quy trình chính: `docs/KE_HOACH_TAI_LAP_GNN.md`, `docs/DOI_CHIEU_GCN_VA_MA_SERVER.md`, `docs/KE_HOACH_CAI_TIEN_DAC_TRUNG_BIEN_THE.md` và bản kế hoạch cũ trong `docs/archive/`.
- Đầu ra dở của các mẫu `573.12925`, `573.12926`, `573.12927`, `573.12928`, `573.12930` trong `mic_gnn/genome_processing/full/`. Các mẫu này vẫn thuộc dữ liệu nguồn và cần xử lý lại khi chạy lô chính. Log và status cũ được lưu tại `mic_gnn/genome_processing/failed_run_logs/`.

Trước khi dọn đã kiểm tra không thấy tiến trình liên quan đang chạy. Các thư mục mẫu lỗi đã được bỏ khỏi `full/` để script không bỏ qua status lỗi hoặc vướng thư mục Prokka dở.

## Những mục được giữ

| Folder/file | Vai trò |
|---|---|
| `T2-v2.txt` | Giữ theo yêu cầu |
| `mic_gnn/data/`, `mic_gnn/reports/`, `mic_gnn/scripts/` | Dữ liệu, báo cáo và code xử lý toàn bộ |
| `mic_gnn/genome_processing/pilot/`, các mẫu thành công trong `mic_gnn/genome_processing/full/` | Kết quả đã tính cho quy trình đồ án |
| `mic_gnn/genome_processing/species_all/`, bảng QC và Mash | Chọn mẫu, đối chiếu chất lượng và chia tập |
| `mic_gnn/genome_processing/env_core/`, `env_amr/`, `env_kleborate/`, `db/` | Công cụ/database cho annotation, AMR, loài và mapping |
| `mic_gnn/genome_processing/*_explicit.txt`, `database_sha256.tsv`, `execution_policy.json` | Phiên bản và cấu hình xử lý |
| `mic_gnn/graph_model/` | Loss, code graph/mapping và các kết quả pilot còn dùng; `pilot_baseline_seed42/best.pt` vẫn được code pilot đọc |
| `amr_experiments/` | Code cải tiến AMR và kết quả kiểm tra |
| `docs/KE_HOACH_DO_AN.md`, `docs/DAC_TA_DU_DOAN_MIC.md`, `baitoan.md` | Kế hoạch và quy tắc dữ liệu |
| `gnn_thamkhao.pdf`, `huydd/` | Tài liệu tham khảo/cá nhân chưa được xác định là thừa |

Genome/`data_map.csv` tại `/media/data/biodataset/KlebsiellaPneumoniae/`, STRING tại `/media/data3/biodataset/Kp_MCG78578/` và môi trường train dùng chung `/media/data3/users/luongdth/anaconda3/envs/gr1/` nằm ngoài danh sách dọn và vẫn được giữ.
