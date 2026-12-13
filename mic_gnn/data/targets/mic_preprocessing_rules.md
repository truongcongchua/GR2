[mic_target_rules.json](/media/data3/users/luongdth/KLEBSIELLA/mic_gnn/data/targets/mic_target_rules.json) là **bản ghi các quy tắc đã dùng để chuẩn bị dữ liệu MIC**, cùng kế hoạch về loss sau này. Nó không chứa MIC của từng mẫu; các giá trị đó nằm trong `mic_targets.tsv`.

Ví dụ, khi gặp MIC gốc `<=1`, quy tắc trong file xác định đây là kết quả **có cận trên**, rồi lưu cận đó trên thang log₂ trong `mic_targets.tsv`.

## 1. Tên và phiên bản quy tắc

```json
"rule_id": "mic_observed_censoring_v1",
"schema_version": "1.0"
```

- `rule_id` là tên của bộ quy tắc tạo đích MIC.
- `schema_version` là phiên bản cấu trúc thông tin đang dùng.

Chúng giúp nhận biết một bảng `mic_targets.tsv` đã được tạo theo quy tắc nào. Nếu thay đổi quy tắc trong tương lai, cần ghi phiên bản mới để tránh nhầm giữa các lần xử lý.

## 2. Nguồn dữ liệu và checksum

```json
"source_csv": ".../data_map.csv",
"source_csv_sha256": "...",
"source_s3": ".../source_table_S3.xlsx",
"source_s3_sha256": "..."
```

- `source_csv`: file dữ liệu đang dùng.
- `source_s3`: bảng S3 đi kèm bài báo gốc, dùng để đối chiếu.
- Các trường `sha256`: checksum của **toàn bộ file tương ứng**.

Các trường `source_s3_url` và `source_publication` là đường dẫn đến bảng S3 và bài báo. Trường `source_comparison` ghi rằng CSV đã được đối chiếu với S3 trên **cả sáu cột, toàn bộ dòng và theo đúng thứ tự**.

## 3. Phương pháp và đơn vị

```json
"measurement_method": "BD-Phoenix, as described at study level; individual test QC not verified",
"source_unit": "ug/mL",
"normalized_unit": "mg/L",
"unit_conversion": "1 ug/mL = 1 mg/L"
```

Bài báo mô tả MIC được đo bằng hệ thống **BD-Phoenix**. Đây là thông tin phương pháp ở mức nghiên cứu; ta chưa có kết quả QC phòng xét nghiệm riêng cho từng phép đo.

Đơn vị nguồn là µg/mL. Bảng mới dùng mg/L; hai đơn vị này có cùng giá trị số:

```text
1 µg/mL = 1 mg/L
```

Do đó, MIC `1` trong nguồn vẫn là `1` sau khi đổi cách ghi đơn vị.

## 4. Giữ MIC gốc và xử lý dấu so sánh

```json
"raw_mic_policy": "Retain source string and comparison; do not use Predicted MIC as target or feature."
```

Quy tắc này yêu cầu giữ nguyên `Actual MIC` và dấu của nó. Cột `Predicted MIC` trong bảng nguồn không được dùng làm đích học hay đặc trưng đầu vào.

Phần `comparison` định nghĩa cách hiểu dấu:

| MIC gốc | Kiểu được ghi | Ý nghĩa |
|---|---|---|
| `1` hoặc `=1` | `exact` | Giá trị được báo là 1, không có dấu giới hạn |
| `<1` | `left_censored_open` | MIC nhỏ hơn 1, không gồm 1 |
| `<=1` | `left_censored_closed` | MIC nhỏ hơn hoặc bằng 1 |
| `>8` | `right_censored_open` | MIC lớn hơn 8, không gồm 8 |
| `>=8` | `right_censored_closed` | MIC lớn hơn hoặc bằng 8 |

Trong `mic_targets.tsv`, kiểu chính được ghi là `exact`, `left_censored` hoặc `right_censored`; các cột `lower_inclusive` và `upper_inclusive` ghi riêng việc có bao gồm đầu mút hay không.

**`exact` chỉ có nghĩa là giá trị nguồn không mang dấu giới hạn.** Nó không có nghĩa phép xét nghiệm có độ chính xác tuyệt đối.

## 5. Miền giá trị và log₂

```json
"domain": "positive concentration; TSV log2 bounds use -inf and inf; ...",
"log2_policy": "log2 of primary component after normalization; exact only populates log2_mic"
```

MIC phải là nồng độ dương. Sau khi chuẩn hóa đơn vị, giá trị hoặc cận MIC được đổi sang thang `log₂`:

| MIC gốc | `log2_mic` | Cận dưới log₂ | Cận trên log₂ |
|---|---:|---:|---:|
| `1` | `0` | `0` | `0` |
| `<=1` | để trống | `-inf` | `0` |
| `>8` | để trống | `3` | `inf` |

Vì `log₂(1) = 0` và `log₂(8) = 3`, nên `>8` trở thành **cận dưới mở tại 3**. `-inf` và `inf` biểu diễn cận không bị giới hạn trên thang log₂.

Với kết quả có dấu, `log2_mic` để trống: ta chỉ biết cận, chưa biết MIC thật để điền một giá trị chính xác.

## 6. Thuốc phối hợp

Phần `combinations` khai báo ba thuốc có hai thành phần:

| Thuốc | Thành phần đầu — dùng làm đích | Thành phần thứ hai — vẫn được giữ |
|---|---|---|
| Ampicillin/Sulbactam | Ampicillin | Sulbactam |
| Piperacillin/Tazobactam | Piperacillin | Tazobactam |
| Trimethoprim/Sulfamethoxazole | Trimethoprim | Sulfamethoxazole |

Ví dụ, `16/8` là hai nồng độ thành phần được báo, **không phải phép chia**. Theo quy tắc của bài nguồn, mô hình dự kiến dùng `16` làm đích và vẫn giữ `8` để truy xuất dữ liệu gốc.

## 7. Cờ cần xem xét

```json
"secondary_0.5_9_differs_from_0.5_9.5_source_records": "..."
```

Trong nguồn có cả `<=0.5/9` và `<=0.5/9.5` cho Trimethoprim/Sulfamethoxazole. Có **211 dòng `<=0.5/9`** được gắn cờ để phân biệt và xem xét sau.

`review_flag_effect` cho biết cờ này hiện chỉ mang tính thông tin: các dòng vẫn được giữ trong tập sơ bộ với thành phần đầu `0.5`. Không có kết luận rằng `9` là lỗi, và không tự sửa nó thành `9.5`.

## 8. Trùng lặp, thiếu MIC và điều kiện sử dụng

Các trường này mô tả cách xử lý dữ liệu bất thường:

- `duplicates`: nếu một cặp chủng–thuốc có nhiều dòng nguồn, không tự chọn một dòng; lưu các dòng đó vào `mic_target_conflicts.tsv` để xử lý.
- `missing_mic`: cặp không có dòng đo thì không tạo MIC giả; dòng MIC thiếu hoặc sai định dạng sẽ bị loại ở mức cặp đó.
- `pre_qc_target_eligible`: cặp có một dòng nguồn, MIC đọc được, một genome ghép được và ID nhất quán.
- `eligible_mic`: hiện là `pending` với cặp đạt kiểm tra sơ bộ, vì còn chờ QC genome và kiểm tra graph.
- `qc_status`: `pending` vì giai đoạn này chưa kiểm tra chất lượng assembly hoặc xác minh loài.

`breakpoint_policy` ghi rõ: **không lọc S/I/R để tạo đích MIC**. Mẫu thuộc I vẫn được giữ nếu dữ liệu MIC hợp lệ.

## 9. Kế hoạch hàm loss

```json
"loss_plan": {
  "status": "proposed_not_implemented",
  "name": "Gaussian log2 MIC censored negative log likelihood",
  ...
}
```

Đây là **kế hoạch huấn luyện**, chưa phải loss đã được triển khai hoặc kiểm nghiệm. Ý tưởng là mô hình dự đoán một phân phối trên thang log₂ MIC; loss sử dụng thông tin khác nhau tùy loại quan sát:

- `exact`: dùng giá trị MIC được báo.
- `left`: dùng cận trên, ví dụ `<=1`.
- `right`: dùng cận dưới, ví dụ `>8`.
- `interval`: dùng cả hai cận nếu sau này có khoảng hữu hạn.

`training_aggregation` đề xuất tính loss trung bình cho từng thuốc rồi lấy trung bình giữa các thuốc, để thuốc có nhiều dòng không mặc định chi phối toàn bộ thí nghiệm. Cách này vẫn cần được kiểm tra khi triển khai.

## 10. Hai trường cuối

- `source_file_integrity`: ghi rằng checksum nguồn đã được kiểm tra và checksum genome được tính lại từ nội dung file genome.
- `output_order`: các dòng đầu ra được sắp theo `sample_id`, rồi theo tên kháng sinh. Đây là **thứ tự sắp xếp file**, không phải thứ tự train hay split.