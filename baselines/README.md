# Baseline MIC từ ma trận có sẵn

**Baseline graph: [M6 có gate theo isolate](M6.md).** Phiên bản thử nghiệm mới dùng [đặc trưng biến thể v2](VARIANT_FEATURES.md), gồm hướng dẫn train GPU và kết quả validation; nó chưa phải phân tích biến thể toàn genome. [Inventory toàn protein](../mic_gnn/protein_inventory/README.md) là đầu ra bổ sung. Phần MLP dưới đây là baseline phi đồ thị phụ.

`run_presence.py` đọc trực tiếp presence AMRFinder + VFDB của huydd và nhãn MIC dự án. Không chạy annotation, gọi gene, mapping hay embedding.

- `drug_only`: một phân phối Normal log2 MIC cho mỗi thuốc, không dùng genome.
- `amr_vf_mlp`: presence AMR/VF → MLP 64 chiều, dropout 0,2 → mu/sigma cho mỗi thuốc.
- Dùng toàn bộ genome `genome_eligible=true`; tái dùng split nhóm `exploratory_species_qc_seed42`, không chia lại. Feature chưa xuất hiện trong train bị bỏ; không chọn feature bằng validation/test.
- Loss: censored Normal NLL, lấy trung bình theo thuốc. Giữ dấu giới hạn đo MIC; không biến cận thành nhãn exact. Adam, 150 epoch, chọn checkpoint theo validation macro NLL.
- Báo cáo NLL trên toàn bộ quan sát; MAE/RMSE log2 và tỷ lệ sai lệch ≤1 dilution chỉ trên nhãn exact, có kết quả từng thuốc.

Chạy từ thư mục dự án (đầu ra phải là thư mục mới):

```bash
/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python baselines/run_presence.py --output baselines/presence_seed42
```

Mỗi lần chạy lưu cấu hình, hash đầu vào, feature train, split thực dùng, lịch sử train, checkpoint tốt nhất, dự đoán và `results.json`. Script nạp lại checkpoint trước khi tính kết quả.

Đây là baseline thăm dò, một seed, trên split nhóm hiện có; không phải kết quả đánh giá cuối. Mô hình này làm mốc phi đồ thị trước khi so sánh GNN. Tổng hợp dữ liệu kế thừa: [ghi chú](../docs/DU_LIEU_TIEN_XU_LY_CO_SAN.md).
