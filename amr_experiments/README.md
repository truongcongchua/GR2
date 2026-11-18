# amr_experiments: pilot so sánh đặc trưng AMR (lịch sử)

Phép thử luồng trên 30 genome pilot (cùng graph, split, cặp MIC với `mic_gnn/graph_model/pilot_baseline_seed42`), không phải đánh giá xác nhận. B1 và B2 cùng kiến trúc, seed, 80 epoch, loss macro theo thuốc; B1 dùng vector zero, B2 dùng presence ký hiệu AMRFinder type AMR (từ điển train). Chỉ 6 genome test, một seed, test đã lộ.

```bash
/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python amr_experiments/run_pilot.py   # đổi biến OUT sang thư mục mới trước khi chạy
```

Kết quả: `pilot_b1_b2_seed42/`.
