# Phần 2: từ genome đến graph và vector AMR

Chạy từ thư mục gốc dự án. Quy trình gồm annotation và AMRFinderPlus trên CPU → mapping protein với STRING bằng BLAST trên CPU → tạo graph bằng GPU → tạo bảng vector AMR trên CPU. GPU chỉ dùng trong bước dựng graph.

## 1. Kiểm tra môi trường

```bash
nvidia-smi
/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python -c 'import torch; print(torch.__version__, torch.cuda.is_available())'
```

PyTorch phải báo `True`. Xem `docs/MOI_TRUONG_GR2.md`; công cụ genome, database và STRING cần có tại đường dẫn đã cấu hình.

## 2. Annotation và AMRFinderPlus

```bash
/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python mic_gnn/scripts/genome_continue.py
```

Bước này dùng dữ liệu genome trong `assembly_metrics.tsv`, thông tin loài và database đã ghim. Kết quả ở `mic_gnn/genome_processing/full/`. Các mẫu đã có `status.json` được giữ lại và không chạy lại; mẫu lỗi cần xem log và xử lý riêng trước khi chạy tiếp. Nếu muốn tính lại một mẫu, kiểm tra và di chuyển thư mục mẫu tương ứng ra ngoài `full/` trước khi chạy. Không chạy đồng thời nhiều bản.

## 3. Mapping protein sang STRING

Sau khi tất cả mẫu có annotation và AMRFinder thành công và có `full/summary.tsv`, `full/qc_summary.json`:

```bash
/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python mic_gnn/graph_model/pilot_mapping.py \
  --source full --output mic_gnn/graph_model/mapping_full
```

Tên script có chữ pilot vì kế thừa tên cũ, nhưng lệnh này chạy toàn bộ mẫu. Ngưỡng mặc định: identity ≥90%, độ phủ query và subject ≥80%, E-value ≤1e-10. `mapping.tsv` ghi kết quả protein; `samples.tsv` ghi toàn bộ mẫu thành công, kể cả mẫu không có protein được chọn. Kết quả mapping cần được rà soát; eligibility cuối vẫn pending.

## 4. Dựng graph bằng GPU

```bash
/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python mic_gnn/graph_model/build_graphs_gpu.py \
  --mapping mic_gnn/graph_model/mapping_full/mapping.tsv \
  --source mic_gnn/genome_processing/full \
  --output mic_gnn/graph_model/graphs_full --device cuda:0
```

Chỉ mapping `unique_top` thành node; mapping đồng điểm bị loại. `--min-score` mặc định 0, giữ các cạnh có trong file STRING. Graph rỗng vẫn được ghi nhận. Output gồm `graphs.pt`, `graph_summary.tsv`, `amr_calls.tsv` và `metadata.json`. Mỗi node có degree, điểm liên hệ trung bình và độ dài protein; ma trận kề không trọng số được chuẩn hóa và có self-loop. Tensor được lưu trên CPU để dễ nạp lại.

## 5. Tạo vector AMR

```bash
/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python mic_gnn/graph_model/build_amr_vectors.py \
  --graphs mic_gnn/graph_model/graphs_full \
  --splits mic_gnn/data/splits/exploratory_species_qc_seed42/genome_splits.tsv \
  --output mic_gnn/graph_model/amr_vectors_full
```

Split hiện tại là **thăm dò, chưa phải split cuối sau QC**. Script yêu cầu mọi mẫu trong graph có trong split; nếu cohort không khớp, phải chốt danh sách và split thống nhất trước khi chạy. Từ điển gene lấy từ train. `amr_vectors.tsv` chứa 0/1 theo mẫu, `feature_dictionary.json` ghi thứ tự gene và `unseen_symbols.tsv` ghi gene chưa thấy trong train.

Các thư mục output ở bước 3–5 phải chưa tồn tại; đổi tên cho lần chạy mới. Không coi mẫu lỗi là không có gene. Trước thực nghiệm chính cần chốt QC, split và quy tắc xử lý graph rỗng.
