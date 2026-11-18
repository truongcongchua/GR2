# Graph và bản nền MIC pilot

Lộ trình hiện tại ở [kế hoạch toàn bộ đồ án](../../docs/KE_HOACH_DO_AN.md); các mục cần giữ/xóa ở [hướng dẫn dọn](../../docs/DON_DEP_THEO_KE_HOACH_MOI.md). Supervisor mapping toàn bộ đã dừng. Giai đoạn 3 chưa khóa dữ liệu nghiên cứu cuối, nhưng baseline 30 mẫu đã train và nạp lại checkpoint để dự đoán thành công.

## Các mục đang dùng

| Mục | Vai trò |
|---|---|
| `pilot_baseline_seed42/` | Graph, split, scaler trong checkpoint, cấu hình và dự đoán baseline; `amr_experiments/run_pilot.py` đang đọc trực tiếp |
| `pilot_mapping_checked_90_80/` | Mapping STRING pilot đã kiểm tra |
| `pilot_mapping.py` | Tạo mapping bằng BLAST; hiện cần `mic_gnn/genome_processing/env_amr/` |
| `run_pilot_baseline.py` | Dựng graph và chạy baseline pilot |
| `mic_loss.py`, `test_mic_loss.py` | Loss MIC có giới hạn đo và kiểm tra số học |

Pilot mapping: 30 mẫu, 309 protein AMR/virulence được chọn, 176 unique top, 133 unmapped. Ngưỡng thăm dò: identity ≥90%, coverage query và subject ≥80%, E-value ≤1e-10 trên một HSP; giữ hit đồng điểm. Tương đồng chuỗi chưa tự giải quyết paralog hoặc chứng minh tương đương chức năng. Kết quả không đại diện tỷ lệ map toàn cohort.

Graph dùng node AMR hoặc virulence map được vào STRING; ba feature là degree, average score nội bộ và protein size. Giữ cạnh vô hướng, GCN không dùng score làm edge weight; self-loop phục vụ tính toán. Scaler fit trên train. Split theo nhóm Mash thăm dò, chưa là kiểm định trên dòng vi khuẩn chưa gặp. Baseline hai lớp GCN 128 chiều, mean pooling, thuốc one-hot, head Normal với sigma floor 0,1; checkpoint chọn bằng validation macro NLL.

## Chạy lại khi cần

Không cần chạy lại nếu chỉ đọc kết quả hiện tại. Mapping phải ghi vào thư mục mới:

```bash
python mic_gnn/graph_model/pilot_mapping.py --output mic_gnn/graph_model/pilot_mapping_new
```

Kiểm tra loss:

```bash
/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python -m unittest discover -s mic_gnn/graph_model -p 'test_mic_loss.py' -v
```

`macro_drug_nll` tính mean từng thuốc rồi mean qua thuốc trên tập được cung cấp. Code hiện dùng toàn batch; nếu đổi sang minibatch phải kiểm tra sampling/trọng số vẫn đúng mục tiêu macro.

Các lượt mapping/baseline bị thay thế đã được dọn. `continue_mapping.py` là code điều phối mapping toàn bộ cần giữ để xem xét sử dụng/sửa. Không lấy graph, split hoặc scaler pilot làm mặc định cho bộ dữ liệu chính.

Dựng graph và xuất danh sách AMR từ đầu ra đã xử lý bằng GPU: [hướng dẫn phần 2](HUONG_DAN_PHAN_2_GPU.md). Annotation, AMRFinderPlus và BLAST vẫn chạy CPU.
