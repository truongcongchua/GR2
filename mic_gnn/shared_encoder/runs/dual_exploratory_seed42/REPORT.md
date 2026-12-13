# Đánh giá validation thăm dò: hai nhánh protein

Cùng 1.137 mẫu train và 164 validation có nhãn; các số dưới là trung bình ba seed 42–44. Validation có 13 exact. Split không giữ riêng lineage và đã được sử dụng để chọn checkpoint/cấu hình; test thăm dò không được dùng ở lượt này.

| Cấu hình | NLL ↓ | MAE exact log₂ ↓ | EA exact ↑ | Trung vị sigma validation | Tham số |
|---|---:|---:|---:|---:|---:|
| A | 0.5440 | 2.038 | 35.9% | 4.263 | 343766 |
| B | 0.8696 | 6.979 | 5.1% | 5.670 | 343766 |
| C | 0.6788 | 2.590 | 25.6% | 4.874 | 343766 |
| D | 0.7235 | 2.822 | 30.8% | 4.547 | 343766 |

A: nhánh tập; B: nhánh STRING; C: hai nhánh, không có cạnh; D: hai nhánh, có cạnh. C–D dùng cùng kiến trúc và tham số; khác biệt có thể chịu biến thiên seed và quá trình chọn checkpoint. CNN cố định; không có vector AMR/VF riêng.

Không rút kết luận chắc chắn từ 13 mẫu exact; kiểm tra từng seed và NLL theo loại nhãn trong `results.json`. Một tập độc lập theo lineage là cần thiết sau khi khóa thiết kế.
