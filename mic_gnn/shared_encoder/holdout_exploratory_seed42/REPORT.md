# Test thăm dò: bốn phép thử encoder protein

Đã đánh giá đủ 12 checkpoint đã chọn theo validation. Tập test có 324 genome, 322 mẫu có nhãn meropenem hợp lệ; 8 exact, 290 cận trên, 24 cận dưới, 0 khoảng. Mọi mô hình dùng cùng các mẫu và nhãn.

Tiêu chí xếp hạng được ghi trước khi đọc nhãn test là NLL trung bình ba seed; NLL tính trên cả nhãn exact và censored, thấp hơn tốt hơn. MAE và EA chỉ tính trên nhãn exact.

| Phép thử | Cấu hình | NLL test ↓, mean ± SD seed | MAE log₂ exact ↓ | EA exact ↑ | NLL validation ↓ |
|---|---|---:|---:|---:|---:|
| E1 | Family/allele + biến thể + mask; protein map | 0.3926 ± 0.0199 | 9.228 | 0.0% | 0.7907 |
| E2 | E1 + CNN trình tự trên protein map | 0.3882 ± 0.0077 | 10.339 | 0.0% | 0.7824 |
| E3 | E2 + toàn bộ protein còn lại | 0.4764 ± 0.0318 | 5.644 | 12.5% | 0.7912 |
| E4 | E3 + GNN | 0.4443 ± 0.0348 | 6.482 | 12.5% | 0.7928 |

**Theo NLL trung bình trên test, cấu hình thấp nhất là E2.** SD chỉ thể hiện biến thiên giữa ba seed trên cùng test; không phải khoảng tin cậy cho quần thể.

Trên 8 mẫu exact, E2 có MAE trung bình 10.339 log₂ và EA 0.0%; trung vị sigma dự đoán qua các mẫu và seed là 8.15 log₂. E3 có MAE exact thấp nhất, nhưng chỉ có 8 mẫu exact nên chưa đủ để xếp hạng chắc chắn theo chỉ số này. NLL chủ yếu phản ánh các mẫu có nhãn giới hạn trong tập test; không nên dựa vào NLL để kết luận mô hình dự đoán MIC chính xác.

| Thay đổi | ΔNLL sau − trước | Bootstrap 95% theo nhóm lineage |
|---|---:|---:|
| E1 → E2 | -0.0044 | [-0.0081, -0.0009] |
| E2 → E3 | +0.0882 | [+0.0346, +0.1402] |
| E3 → E4 | -0.0321 | [-0.0546, -0.0038] |

Bootstrap là mô tả các chênh lệch ghép cặp theo isolate, dùng trung bình loss ba seed, lấy mẫu lại nhóm lineage 3.000 lần; chưa hiệu chỉnh cho nhiều so sánh hay việc xếp hạng model trên test. Không coi khoảng này là kiểm chứng độc lập cho model được chọn.

Trong các mẫu test có nhãn, 198 mẫu thuộc nhóm lineage xuất hiện trong train hoặc validation; 123 mẫu thuộc nhóm chưa thấy trong hai tập đó; 1 mẫu chưa xác định được lineage. Đây là split thăm dò, không phải đánh giá giữ riêng lineage.

Kiểm tra đầu vào đã tái lập nguyên bản 4 mẫu validation và 48 dự đoán từ checkpoint; sai khác mu/sigma lớn nhất 1.9e-06. CNN, family reference, allele vocabulary và scaler đều giữ cố định từ train; chưa fit lại bằng test.

Có 0 mẫu test có nhãn không có hash mạng trong provenance của baseline cũ; hash mạng hiện tại được ghi trong `collection_audit.json`. Các mạng còn lại đã khớp provenance cũ.

Việc dùng tập test này để xếp hạng bốn cấu hình đã dùng test cho lựa chọn mô hình. Cần một tập đánh giá độc lập, tốt nhất giữ riêng lineage, để kiểm tra cấu hình được chọn. Bộ CNN tự pretrain nhỏ và tập cạnh STRING hiện có chỉ là một cấu hình cụ thể; kết quả không khái quát cho mọi encoder hoặc graph.

`results.tsv`, `results.json`, `predictions.tsv`, `raw_predictions.json`, `frozen_evaluation_manifest.json`, `features_audit.json`, `collection_audit.json` và `evaluation_protocol.json` lưu kết quả, kiểm toán và provenance.
