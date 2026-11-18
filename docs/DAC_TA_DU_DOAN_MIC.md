# Đặc tả đích và đánh giá dự đoán MIC

> **Phạm vi cập nhật 11/11/2026:** [kế hoạch đồ án](KE_HOACH_DO_AN.md) quay lại **học và đánh giá trên toàn bộ 20 kháng sinh**. Học chung nhiều thuốc, loss trung bình theo thuốc và chỉ số chính macro NLL theo thuốc ở mục 1, 6 và 7 dưới đây **là thiết kế hiện hành**. Đánh giá chính vẫn là split giữ riêng dòng (MLST, kết hợp ràng buộc gần trùng), như T2-v2; split chỉ chống gần trùng là đánh giá phụ. (Ghi chú 28/10/2026 giới hạn phạm vi vào meropenem đã hết hiệu lực.)

Cập nhật: 27/10/2026. Bảng đích MIC đã tạo tại `mic_gnn/`; đã có kết quả xử lý genome và huấn luyện pilot, nhưng bộ dữ liệu chính/QC/split chưa chốt. Kế hoạch toàn bộ đồ án ở [KE_HOACH_DO_AN.md](KE_HOACH_DO_AN.md). Các quy tắc kỹ thuật dưới đây là tài liệu tra cứu; các phân tích mở rộng không tự trở thành yêu cầu bắt buộc của đồ án.

## 1. Câu hỏi nghiên cứu và đơn vị dữ liệu

Đầu vào là genome của một chủng và kháng sinh trong danh mục đã học. Đầu ra là MIC dự đoán theo mg/L (= µg/mL), giá trị log2 và khoảng dự đoán nếu được hiệu chỉnh. Với genome mới, chạy trên từng thuốc được hỗ trợ để tạo bảng dự đoán.

- Một genome có một `sample_id` và một graph; PATRIC ID được giữ dạng chuỗi, không chuyển thành số thực.
- Một quan sát có khóa `(sample_id, antibiotic_id)` trong bảng hiện tại. Nếu bổ sung phép đo lặp sau này, phải có `measurement_id` và quy tắc giải quyết bất đồng; không lấy dòng đầu hoặc trung bình âm thầm.
- MIC gốc/đơn vị/phương pháp là đích và provenance. MIC thật, S/I/R, Predicted MIC cũ, mã bệnh viện hay ID mẫu không được đưa vào feature genome–thuốc.
- Mô hình học chung các thuốc là lựa chọn chính để kiểm tra lợi ích chia sẻ biểu diễn. Tính hữu ích của học chung phải được đối chiếu với mô hình theo từng thuốc; nhiều dòng hơn không bảo đảm tăng chất lượng.
- Chưa có mục tiêu suy rộng tới thuốc hoàn toàn mới. One-hot không cung cấp cấu trúc hóa học hay mô tả thuốc cho khả năng đó.

## 2. Kiểm kê toàn bộ CSV hiện tại

Nguồn: `/media/data/biodataset/KlebsiellaPneumoniae/data_map.csv`, SHA-256 `3c08ea764764db16e0a69e80d6013b196133b22d0ad70bbcba9b35e0cf0a1876`.

CSV có 32.313 cặp duy nhất, 1.667 PATRIC ID và 20 kháng sinh; tất cả ID ghép được genome. Không có ô Actual MIC trống trong các dòng hiện diện. Ma trận 1.667 × 20 có 1.027 cặp không được ghi nhận; những cặp này không được tự tạo MIC.

Bảng dưới là kiểm kê chuỗi trước parse/QC: “không dấu” là chuỗi không có dấu giới hạn, kể cả các chuỗi thuốc phối hợp; chưa có nghĩa mọi dòng đã đủ điều kiện train.

| Kháng sinh | Số cặp | Không dấu | Có giới hạn |
|---|---:|---:|---:|
| Amikacin | 1.667 | 354 | 1.313 |
| Ampicillin | 1.666 | 30 | 1.636 |
| Ampicillin/Sulbactam | 1.664 | 209 | 1.455 |
| Aztreonam | 1.644 | 149 | 1.495 |
| Cefazolin | 1.667 | 55 | 1.612 |
| Cefepime | 1.571 | 398 | 1.173 |
| Cefoxitin | 1.645 | 394 | 1.251 |
| Ceftazidime | 1.667 | 196 | 1.471 |
| Ceftriaxone | 1.667 | 100 | 1.567 |
| Cefuroxime sodium | 1.575 | 31 | 1.544 |
| Ciprofloxacin | 1.664 | 82 | 1.582 |
| Gentamicin | 1.667 | 333 | 1.334 |
| Imipenem | 1.666 | 213 | 1.453 |
| Levofloxacin | 1.666 | 48 | 1.618 |
| Meropenem | 1.660 | 170 | 1.490 |
| Nitrofurantoin | 895 | 159 | 736 |
| Piperacillin/Tazobactam | 1.662 | 589 | 1.073 |
| Tetracycline | 1.667 | 657 | 1.010 |
| Tobramycin | 1.666 | 471 | 1.195 |
| Trimethoprim/Sulfamethoxazole | 1.667 | 100 | 1.567 |
| Tổng | 32.313 | 4.738 | 27.575 |

Nguồn S3 và bài [Nguyen và cộng sự (2018)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5765115/) đã đối chiếu ở giai đoạn trước: Actual MIC là giá trị phòng xét nghiệm; bài nêu BD-Phoenix và µg/mL. Thông tin đó mô tả bộ dữ liệu, không thay thế QC từng phép xét nghiệm.

## 3. Biểu diễn MIC và giới hạn đo

MIC có dấu chỉ cung cấp một khoảng: `<=1` cho biết MIC không quá 1, còn `>8` cho biết MIC lớn hơn 8. Đây là quan sát bị giới hạn bởi dải đo (censored), không phải thiếu nhãn. Giữ chúng để học phần thông tin có thật.

Đặt `z = log2(MIC theo mg/L)`. Khai báo log2 lấy trên giá trị số theo đơn vị đã chuẩn hóa; MIC phải dương. Các cận mở/đóng phải được giữ cho truy vết và diễn giải breakpoint.

| MIC gốc | Kiểu quan sát | Đích/cận ở thang log2 |
|---|---|---|
| `1` | exact (giá trị được báo, không mang dấu) | `z = 0` |
| `0.094` | exact | `z = log2(0.094)`, không làm tròn |
| `<=1` | left_censored | `z <= 0` |
| `<1` | left_censored | `z < 0` |
| `>8` | right_censored | `z > 3` |
| `>=8` | right_censored | `z >= 3` |
| Khoảng hữu hạn đã được nguồn mô tả rõ | interval_censored | Cận dưới/trên log2 và cờ bao gồm đầu mút |

Giới hạn MIC dương tương ứng `-inf` ở cận log2 dưới của quan sát left-censored. Trường hợp right-censored có cận trên `+inf`. Với exact, có thể lưu hai cận bằng nhau nhưng phải dùng nhánh likelihood mật độ, không dùng xác suất của khoảng độ rộng 0.

“Exact” trong schema chỉ có nghĩa giá trị được báo không mang dấu, không có nghĩa đã biết true MIC vật lý với độ chính xác vô hạn. Xét nghiệm có độ phân giải và sai số; mô hình chính coi các giá trị này là quan sát điểm. Không tự suy khoảng pha loãng cho từng phép đo khi chưa có nguồn về dải/nấc đo.

Không đổi `>8` thành 16 hoặc `<=1` thành 1 trong đích chính. Bài gốc có quy tắc uncensor để huấn luyện mô hình của họ (`>x → 2x`, `<x → x/2`, bỏ dấu `<=`/`>=`); nếu cần tái hiện phải có đích/thí nghiệm riêng và báo đó là giả định thay thế cận.

## 4. Thuốc phối hợp

Không diễn giải `16/8` là phép chia. Đây là nồng độ hai thành phần theo thứ tự trong tên thuốc. Lưu nguyên chuỗi, giá trị từng thành phần và dấu.

Bài nguồn dùng thành phần đầu làm đích mô hình. Kế hoạch MIC sẽ áp dụng quy tắc này theo từng mục trong `antibiotic_catalog.tsv`, với đơn vị và ngữ cảnh thành phần thứ hai được lưu:

- Ampicillin/Sulbactam: dữ liệu như `16/8`, `8/4`, `>16/8`; giữ tỷ lệ thành phần được báo.
- Piperacillin/Tazobactam: dữ liệu như `16/4`, `>64/4`, `<=2/4`; giữ nồng độ tazobactam được báo.
- Trimethoprim/Sulfamethoxazole: dữ liệu gồm `1/19`, `2/38`, `<=0.5/9` và `<=0.5/9.5`. Gắn cờ bất nhất thành phần phụ, đối chiếu nguồn; không tự đổi 9 thành 9,5.

Dấu áp lên nồng độ thành phần đầu theo quy tắc nguồn được lưu, không áp log2 lên chuỗi kép. Nếu không xác minh được cách hiểu, giữ bản ghi gốc và đặt cặp vào danh sách cần xử lý; chỉ phát hành đích hợp lệ khi có quy tắc rõ. Không xóa toàn bộ thuốc phối hợp vì parser ban đầu chỉ hỗ trợ một số.

## 5. Schema dự kiến và eligibility

`sample_manifest.tsv`, một dòng/genome:

- `sample_id`, `genome_path`, `genome_sha256`, `genome_count`, `genome_source`.
- `qc_status`, `genome_eligible`, `exclusion_reasons`; QC chưa chạy được ghi `pending`, không ghi `pass`.

`mic_targets.tsv`, một dòng/cặp quan sát:

- ID mẫu/thuốc, tên kháng sinh gốc, `actual_mic_raw`, `comparison`.
- Giá trị số thành phần đầu, chuỗi/giá trị thành phần phụ, đơn vị gốc/chuẩn, `observation_type`.
- `log2_mic` chỉ có ở exact; `log2_lower`, `log2_upper`, cờ cận mở/đóng cho các kiểu khoảng.
- `source_csv`, `source_csv_sha256`, `source_row`, `source_s3_row`, `measurement_method`, `source_verification`.
- `target_status`, `eligible_mic`, `review_flags`, `exclusion_reasons`, `target_rule_id`.

`mic_target_rules.json` lưu phiên bản schema, hash nguồn, parse từng thuốc, đơn vị, log2, biểu diễn cận, thiếu/xung đột, phiên bản quy tắc. TSV dùng `-inf`/`inf` cho cận; JSON dùng `null` và cờ unbounded, không ghi token Infinity không hợp lệ. Cấu hình mô hình/loss lưu family phân phối, tham số scale, trọng số thuốc và cách tính metrics.

Một cặp đủ điều kiện khi ghép duy nhất một genome hợp lệ, có MIC parse được, đơn vị/quy tắc rõ và không còn xung đột ngăn tạo đích. Trước QC báo riêng “đủ điều kiện về nguồn/parse” và “đã qua QC”, chưa gọi tất cả là train.

Không loại cặp vì S/I/R, vì khoảng cắt breakpoint hoặc vì thuộc mức MIC hiếm. Cặp thiếu đo không tạo đích giả. Một genome thiếu MIC Meropenem vẫn có thể huấn luyện các thuốc khác. Mọi lý do loại được báo theo cặp và genome.

## 6. Loss MIC dự kiến

Lựa chọn chính ban đầu là mô hình xác suất `Z | genome, drug ~ Normal(mu, sigma²)` trên log2 MIC. Đây là giả định cần kiểm tra, không phải khẳng định true MIC của mỗi thuốc luôn phân phối Gaussian. Head trả `mu` và scale dương, có `sigma_min` được lưu để tránh scale tiến về 0; kiểm tra độ nhạy với scale floor/regularization bằng validation, khóa trước test.

Gọi `Phi` là CDF chuẩn, `phi` là mật độ chuẩn; NLL một quan sát:

- Exact `z`: `log(sigma) + 0.5*((z-mu)/sigma)^2 + 0.5*log(2*pi)`.
- Left-censored, cận `u`: `-log Phi((u-mu)/sigma)`.
- Right-censored, cận `l`: `-log(1-Phi((l-mu)/sigma))`.
- Interval-censored `(l,u)`: `-log[Phi((u-mu)/sigma)-Phi((l-mu)/sigma)]`.

Với phân phối liên tục, thay cận mở bằng đóng không đổi xác suất, nhưng cờ vẫn phải được giữ cho nguồn và diễn giải phụ. Dùng log-CDF/log-survival và phép trừ ở thang log ổn định; không trừ hai CDF gần nhau rồi log trực tiếp. Kiểm tra giá trị/gradient ở đuôi, exact và mọi kiểu cận trước train thật.

Loss tổng là trung bình NLL theo cặp trong từng thuốc rồi trung bình trên các thuốc đủ điều kiện. Cấu hình sampling/trọng số batch phải tương ứng đúng với mục tiêu này. Thiếu MIC thì không tính loss.

`2**mu` là trung vị MIC dưới giả định log-normal, không phải kỳ vọng số học. Không cắt dự đoán vào dải đo rồi báo đó là cải thiện; nếu làm tròn để hiển thị, vẫn lưu giá trị liên tục để đánh giá.

NLL kết hợp mật độ của exact và xác suất của censored; chỉ so sánh các mô hình trên cùng tập cặp, đơn vị, schema và scale rule. Báo từng loại quan sát và baseline theo thuốc, vì phần lớn cặp censored có thể được giải thích bởi phân bố biên mà chưa cần genome. Không đồng nhất NLL tốt với sai số true MIC ngoài dải đo nhỏ.

Có thể đối chiếu ordinal MIC-bin hoặc quy tắc uncensor gốc nếu pilot cho thấy ít mức đo/giả định phân phối không phù hợp; đó vẫn là dự đoán mức MIC, không đổi mục tiêu thành S/R. Đổi phương pháp phải chốt trước test và cập nhật các đối chứng đồng bộ.

## 7. Split và đánh giá

- Split theo genome/nhóm gần trùng trước nhân các cặp thuốc. Cùng genome không ở train cho thuốc A và test cho thuốc B trong thí nghiệm dự đoán genome mới.
- Tỷ lệ mục tiêu 70/10/20 theo nhóm; lưu số thực tế và độ phủ thuốc/exact/censored. Dùng cùng split/đích cho mọi mô hình so sánh; scaler/từ điển chỉ fit train.
- Chỉ số chính: macro NLL test theo thuốc, chọn checkpoint bằng cùng chỉ số trên validation. Báo micro NLL để thấy ảnh hưởng số cặp; công bố danh sách thuốc được đưa vào macro và trường hợp không đánh giá được.
- Trên exact: MAE/RMSE theo log2, bias có dấu, EA = tỷ lệ `abs(pred_log2_mic - log2_mic) <= 1`, tương đương trong hệ số hai; R² chỉ khi đủ mẫu/biến thiên. Báo cỡ mẫu và điểm từng thuốc trước macro.
- Trên censored: báo NLL, tỷ lệ dự đoán điểm phù hợp cận, khoảng cách vi phạm cận theo log2. Điểm trong khoảng không chứng minh gần true MIC, không gọi đó là EA trên giá trị thật.
- Không thay cận bằng số rồi tính MAE/RMSE/EA chung như biết MIC chính xác. Phần exact chỉ chiếm 4.738/32.313 dòng, có thể không đại diện các MIC ngoài ngưỡng.
- Kiểm tra scale, độ phủ khoảng trên exact với giới hạn chọn mẫu; hiệu chỉnh bằng validation. Độ bao phủ true MIC của censored chưa quan sát được đầy đủ.
- Chạy seed 42, 43, 44 trên cùng split, báo từng seed/mean ± SD. Bootstrap so sánh mô hình theo nhóm genome, giữ mọi thuốc của nhóm đi cùng; không bootstrap từng dòng như độc lập.
- Báo từng thuốc, dải MIC, kiểu quan sát, dòng vi khuẩn/cơ chế, số nhóm; nêu độ thiếu đo có thể không ngẫu nhiên và giới hạn suy rộng tới bệnh viện/quần thể khác.
- Breakpoint chỉ dùng diễn giải phụ theo từng thuốc/phiên bản/chỉ định. Với MIC gốc khoảng, chỉ gán S/I/R khi mọi giá trị trong khoảng cùng lớp; báo I/chưa xác định riêng. Không dùng việc suy lớp này để lọc cặp train MIC.

Bảng dự đoán theo cặp tối thiểu có ID/thuốc/split, MIC gốc và loại quan sát, cận, `pred_log2_mic`, `pred_mic_mg_L`, `pred_sigma_log2`, khoảng dự đoán (nếu dùng), seed/checkpoint/version. Không công bố xác suất S/R thay cho MIC.

## 8. Trạng thái đầu ra cũ và việc tiếp theo

Bảng Meropenem S/R theo hướng trước đã được dọn. Số 1.545 phản ánh việc bỏ 115 mẫu I, không áp dụng cho nghiên cứu MIC. Các file đó chưa chứa đích MIC nhiều thuốc/censored loss; không dùng cột `eligible_main_sr` lọc dữ liệu MIC.

Giai đoạn 1 MIC đã được tạo tại [`mic_gnn/`](../mic_gnn/README.md): CSV và S3 được đối chiếu lại, SHA-256 genome được tính lại. Eligibility cuối còn chờ QC; sau đó mới graph, split và train MIC. Tiếp tục thực hiện theo kế hoạch đồ án hiện tại.

Nguồn tham khảo về biểu diễn và giới hạn MIC: [Biffignandi và cộng sự (2024)](https://www.microbiologyresearch.org/content/journal/mgen/10.1099/mgen.0.001222?crawler=true). Lựa chọn loss nêu trên là thiết kế của kế hoạch hiện tại, không gán là phương pháp của bài nguồn.
