# Thử nghiệm nhanh cải tiến MIC

Lộ trình chính: [kế hoạch toàn bộ đồ án](../docs/KE_HOACH_DO_AN.md). Mục tiêu là xây dựng và đánh giá GCN dự đoán MIC trên toàn bộ dữ liệu đủ điều kiện, có so sánh phần bổ sung AMR. Script và kết quả 30 genome bên dưới là bản thử kỹ thuật; cần hoàn thiện code cho bộ dữ liệu chính. Xem [danh sách giữ/dọn workspace](../docs/DON_DEP_THEO_KE_HOACH_MOI.md) trước khi dọn dữ liệu.

Kết quả pilot `pilot_b1_b2_seed42/` là phép thử luồng và so sánh thăm dò, không phải đánh giá xác nhận. 30 genome, cùng graph/split/cặp MIC của `mic_gnn/graph_model/pilot_baseline_seed42`. Split Mash chỉ là tạm thời, QC eligibility chưa chốt và test đã được xem ở pilot trước.

B1 và B2 có cùng kiến trúc, seed, ngân sách 80 epoch, lựa chọn checkpoint theo validation và censored normal NLL macro theo thuốc. B1 dùng vector zero; B2 dùng vector presence của `Element symbol` thuộc Type AMR từ AMRFinderPlus, có thể gồm ký hiệu biến thể điểm. Từ điển chỉ lấy từ các genome train; gene chưa thấy ở train không được thêm vào từ điển. Các feature là lời gọi của công cụ, không tự khẳng định tác động chức năng. Hai mô hình có cùng số tham số. Các hash graph/split và danh sách feature nằm trong `results.json` và `feature_dictionary.json`; checkpoint và dự đoán trong các thư mục B1/B2.

Chạy lại vào thư mục đầu ra khác sau khi đổi biến OUT trong script; script không ghi đè thư mục hiện có. Lệnh:

```bash
/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python amr_experiments/run_pilot.py
```

Đây chưa phải B4 hoặc kết quả đủ để kết luận gene/biến thể cải thiện MIC: chưa bổ sung có hệ thống allele và porin, chưa khóa QC/split, pilot chỉ có 6 genome test, một seed, và test đã lộ. Cần cohort độc lập/lớn hơn và đối chứng đã khóa trước khi kết luận.
