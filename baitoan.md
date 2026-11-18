# Bài toán dự đoán MIC từ genome Klebsiella pneumoniae

Mục tiêu chính: với genome của một chủng vi khuẩn và thông tin kháng sinh, dự đoán MIC của cặp chủng–kháng sinh. Khi nhận genome mới, trả bảng MIC dự đoán cho các kháng sinh trong danh mục đã học. Danh mục ứng viên hiện có 20 thuốc trong `data_map.csv`; danh mục đủ điều kiện được chốt sau kiểm tra dữ liệu.

Đích học lấy từ `Actual MIC`, giữ cả kết quả có dấu như `<=1`, `>8` cùng thông tin thuốc phối hợp. Không dùng `Predicted MIC` của bảng nguồn làm đích hoặc feature. Giữ thông tin giới hạn đo trong huấn luyện, không tự thay bằng một MIC chính xác.

S/I/R là diễn giải phụ từ MIC bằng breakpoint phù hợp từng thuốc/phiên bản/chỉ định. Mẫu thuộc I vẫn được dùng để học MIC nếu có dữ liệu hợp lệ. Khả năng dự đoán MIC không tự chứng minh hiệu quả điều trị trên từng bệnh nhân.

Một genome có thể có nhiều dòng MIC tương ứng các thuốc khác nhau. Tất cả các dòng của cùng genome/nhóm gần trùng phải nằm trong cùng tập train, validation hoặc test khi đánh giá khả năng dự đoán cho genome mới.

- [Kế hoạch toàn bộ đồ án dự đoán MIC](docs/KE_HOACH_DO_AN.md).
- [Danh sách folder/file cần giữ và dọn](docs/DON_DEP_THEO_KE_HOACH_MOI.md).
- [Đặc tả MIC, loss và đánh giá](docs/DAC_TA_DU_DOAN_MIC.md).

Đầu ra được tổ chức tại `mic_gnn/` và `amr_experiments/`. Mục tiêu hiện tại là MIC nhiều thuốc.
