# Báo cáo kỹ thuật Phần 1 — Chuẩn bị dữ liệu dự đoán MIC

> **Quyết định khóa cohort 05/11/2026:** Người nghiên cứu khóa cohort 1.630 genome theo quyết định loại 31 mẫu theo loài và 6 mẫu 2LV/3LV. Các cờ assembly hiện có vẫn được lưu; không tự loại thêm mẫu. Quyết định này không khóa nhóm lineage hay split. Xem [biên bản và hash](../mic_gnn/genome_processing/cohort_lock_2026-11-05.json). Những mô tả chưa chốt cohort bên dưới là lịch sử.

> **Cập nhật QC sau báo cáo:** Đã loại 31 mẫu theo loài và sáu mẫu `2LV/3LV` theo quyết định của người nghiên cứu, còn 1.630 genome và 31.598 cặp MIC. Meropenem có 168 exact, 1.099 cận trên và 356 cận dưới. Các bảng QC, manifest và MIC đã được đồng bộ bằng `finalize_genome_qc.py`. Các đoạn dưới mô tả trạng thái `pending` là ảnh chụp lịch sử trước quyết định này; split thăm dò vẫn chưa phải split cuối.

**Ảnh chụp trạng thái:** 28/10/2026. Đọc theo thứ tự từ trên xuống. Số liệu ở đây là số đã kiểm tra trong workspace tại thời điểm viết; các bước xử lý genome của Phần 2 đang chạy nên tiến độ của chúng có thể thay đổi.

> **Kết luận quan trọng:** Đã ghép và kiểm tra dữ liệu MIC, đo assembly và định loài trên 1.667 genome, tạo nhóm Mash, đánh dấu loại 31 genome theo quyết định về loài và tạo split **thử**. Chưa chốt QC assembly; nhóm Mash và split cuối cũng chưa được khóa. Không gọi split thử là bài kiểm tra cuối.

## 1. Phần 1 đang làm gì?

Máy tính sẽ học dự đoán MIC từ genome và tên thuốc. Trước khi học, cần trả lời ba câu hỏi:

1. Kết quả MIC có ghép đúng **mẫu** và **thuốc** không?
2. Genome nào thuộc phạm vi nghiên cứu và có đủ chất lượng để xét tiếp?
3. Chia dữ liệu thế nào để các genome quá giống nhau không nằm ở những tập khác nhau?

Hình dung genome là một quyển sách hướng dẫn tạo ra vi khuẩn; MIC là kết quả thử một loại thuốc trên vi khuẩn đó. Một quyển sách có thể có nhiều kết quả thử thuốc.

| Khái niệm | Hiểu đơn giản |
|---|---|
| Genome | Toàn bộ thông tin di truyền của một vi khuẩn, lưu dưới dạng các chữ A, C, G, T. |
| Mẫu/chủng/genome trong báo cáo | Một bản ghi có `sample_id`; trong phạm vi bảng này, mỗi ID gắn với một file genome. Không tự suy hai ID chắc chắn độc lập về sinh học. |
| Kháng sinh | Thuốc dùng để ức chế hoặc tiêu diệt vi khuẩn. |
| MIC | Nồng độ thuốc tối thiểu được dùng để đánh giá khả năng ức chế sự phát triển của vi khuẩn trong phép thử. |
| Cặp genome–thuốc | Một genome ghép với một thuốc và kết quả MIC của thuốc đó; cùng một genome có thể tạo nhiều cặp. |
| QC — quality control | Kiểm tra chất lượng; đánh dấu giữ, loại hoặc chờ xem lại kèm lý do. |
| Train / validation / test | Lần lượt là tập để học, tập để điều chỉnh trong lúc phát triển, và tập để đánh giá cuối. |
| Rò rỉ dữ liệu — data leakage | Thông tin không nên có từ phần đánh giá ảnh hưởng đến học hoặc lựa chọn mô hình. Genome test gần như trùng genome train có thể làm kết quả có vẻ tốt hơn mức dự kiến trên genome mới. |

**Đơn vị:** `bp` là số cặp base trong DNA. Đơn vị MIC của nguồn được ghi là `µg/mL`, bằng về số với `mg/L`: 1 µg/mL = 1 mg/L. Thông tin phương pháp BD-Phoenix được ghi ở mức nghiên cứu; không có bằng chứng QC riêng cho từng phép đo.

## 2. Bản đồ dữ liệu và code

Đường dẫn trong bảng tính từ thư mục gốc `KLEBSIELLA/`; các liên kết có thể mở trực tiếp trong IDE.

| Cần tìm | File | Ý nghĩa |
|---|---|---|
| Bảng MIC nguồn | [data_map.csv](/media/data/biodataset/KlebsiellaPneumoniae/data_map.csv) | Các cột nguồn gồm `Genome`, `SRA ID`, `PATRIC ID`, `Antibiotic`, `Actual MIC`, `Predicted MIC`. |
| Genome nguồn | `/media/data/biodataset/KlebsiellaPneumoniae/raw_data/<sample_id>.fna` | Mỗi file FASTA `.fna` chứa các đoạn DNA của một ID. |
| Danh sách genome | [sample_manifest.tsv](../mic_gnn/data/manifests/sample_manifest.tsv) | Một dòng/mẫu, đường dẫn, hash, quyết định QC. |
| Bảng MIC đã xử lý | [mic_targets.tsv](../mic_gnn/data/targets/mic_targets.tsv) | Một dòng cho mỗi cặp mẫu–thuốc, giữ MIC gốc và thông tin cận. |
| Tạo bảng MIC | [build_mic_targets.py](../mic_gnn/scripts/build_mic_targets.py) | Kiểm tra nguồn, ghép, parse MIC, ghi bảng; có bảo vệ để không ghi đè QC đã quyết định. |
| Kiểm tra MIC | [validate_mic_targets.py](../mic_gnn/scripts/validate_mic_targets.py) | Kiểm tra lại ID, nguồn, khoảng MIC và trạng thái loại theo loài. |
| Đo assembly | [genome_assembly_qc.py](../mic_gnn/scripts/genome_assembly_qc.py) → [assembly_metrics.tsv](../mic_gnn/genome_processing/assembly_metrics.tsv) | Đếm contig, tổng chiều dài, N50, N và kiểm tra hash. |
| Định loài | [genome_species_all.py](../mic_gnn/scripts/genome_species_all.py) → [species_and_qc.tsv](../mic_gnn/genome_processing/species_all/species_and_qc.tsv) | Chạy Kleborate theo lô, ghi loài, mức khớp và cảnh báo. |
| Quyết định loài / xem assembly | [apply_species_qc.py](../mic_gnn/scripts/apply_species_qc.py) → [species_assembly_review.tsv](../mic_gnn/genome_processing/species_assembly_review.tsv) | Đánh dấu loại theo loài, giữ assembly chờ người dùng hỏi thầy. |
| So sánh genome gần nhau | [mash_pairs_le_0.001.tsv](../mic_gnn/genome_processing/mash_pairs_le_0.001.tsv), [genome_mash_groups.py](../mic_gnn/scripts/genome_mash_groups.py), [mash_provisional_groups.tsv](../mic_gnn/genome_processing/mash_provisional_groups.tsv) | Cặp gần trực tiếp, code nối nhóm, và nhóm tạm. |
| Chia thử | [split_grouped_mic.py](../mic_gnn/scripts/split_grouped_mic.py) → [exploratory_species_qc_seed42](../mic_gnn/data/splits/exploratory_species_qc_seed42/) | Tìm cách chia theo nhóm, cân bằng genome và cặp MIC. |
| Quy tắc / hướng dẫn | [QC_POLICY.md](../mic_gnn/genome_processing/QC_POLICY.md), [hướng dẫn chia](HUONG_DAN_CHIA_DU_LIEU.md) | Quyết định đã có, việc còn chờ và lệnh chạy. |

**CSV và TSV:** cả hai là bảng văn bản; CSV thường ngăn cột bằng dấu phẩy, TSV ngăn bằng ký tự tab. Dòng đầu là tên cột. File `.json` là văn bản lưu thông tin theo cặp tên–giá trị, như `"seed": 42`.

## 3. Ghép genome với MIC

### 3.1. Dùng khóa gì?

Một **khóa** là thông tin dùng để tìm đúng bản ghi. Ở đây:

- `PATRIC ID` trong CSV là ID mẫu; tên file `.fna` và `sample_id` dùng cùng ID này. Ví dụ `573.14412` ↔ `573.14412.fna`.
- Một kết quả MIC được xác định bằng **hai phần**: `(sample_id, antibiotic_id)`. Cùng một ID có thể có nhiều thuốc, nên chỉ dùng ID mẫu là chưa đủ để nhận diện một dòng MIC.
- `Actual MIC` là kết quả thực nghiệm được dùng làm đích học. `Predicted MIC` có trong nguồn nhưng không được đưa vào đích hoặc đặc trưng. “Đích” là đáp án máy cần học dự đoán.

Các dòng code nên đọc trong [build_mic_targets.py](../mic_gnn/scripts/build_mic_targets.py):

1. **Dòng 13–29:** vị trí đầu vào, tên cột, danh sách ba thuốc phối hợp và quy tắc nhận dạng chuỗi MIC.
2. **Dòng 86–114:** `verify_source()` tính SHA-256 và đối chiếu cả sáu cột với bảng S3. SHA-256 là “dấu vân tay số” cho nội dung file; cùng hash cho thấy nội dung khớp với bản được ghi nhận, không tự chứng minh chất lượng sinh học.
3. **Dòng 135–165:** tìm file `.fna`, lấy ID và tạo danh sách genome. Nếu thiếu file, có nhiều file cùng ID hoặc thông tin định danh mâu thuẫn thì ghi lý do.
4. **Dòng 168–203:** gom theo cặp ID–thuốc; ghi dòng trùng vào bảng xung đột, parse MIC và tạo các trường truy vết. Không tự chọn một dòng khi khóa bị lặp.
5. **Dòng 123–127:** bảo vệ các quyết định QC đã ghi: script dừng trước khi ghi đè. Không xóa hoặc sửa QC chỉ để vượt kiểm tra này.
6. [validate_mic_targets.py](../mic_gnn/scripts/validate_mic_targets.py), **dòng 24–43 và 46–109:** kiểm tra ví dụ hợp lệ/không hợp lệ, khóa duy nhất, liên kết tới nguồn và trạng thái loại theo loài.

### 3.2. Dấu `<=` và `>` nghĩa là gì?

Máy xét nghiệm không phải lúc nào cũng cho một con số chính xác. Nếu bảng ghi `<=1`, ta biết MIC **không lớn hơn 1**, không biết chính xác nó bằng bao nhiêu. Nếu ghi `>8`, ta biết MIC **lớn hơn 8**. Loại thông tin biết một phía như vậy gọi là **censored — bị giới hạn bởi phép đo**.

Script giữ dấu và biến đổi nồng độ sang **log2**: log2(1) = 0, log2(2) = 1, log2(4) = 2. Mỗi bước log2 tương ứng gấp đôi nồng độ. Ký hiệu `-inf`/`inf` có nghĩa cận dưới/cận trên không bị giới hạn trên thang log2, không phải một giá trị MIC đo được.

| MIC gốc | Kiểu | Giá trị `log2_mic` | Khoảng log2 | Cách hiểu |
|---|---|---|---|---|
| `2` | `exact` | 1 | [1, 1] | Nguồn báo số không kèm dấu. Không khẳng định phép đo chính xác tuyệt đối. |
| `<=1` | `left_censored` | Trống | (-∞, 0] | Chỉ biết MIC không vượt 1. |
| `>8` | `right_censored` | Trống | (3, +∞) | Chỉ biết MIC lớn hơn 8. |

Trong [build_mic_targets.py](../mic_gnn/scripts/build_mic_targets.py), **dòng 40–71**, `parse_mic` kiểm tra số dương, tách dấu và thành phần, chuyển log2 và ghi cận. `lower_inclusive`/`upper_inclusive` cho biết đầu mút được tính vào khoảng hay không. Để trống ở cận vô cực vì không áp dụng.

### 3.3. Thuốc phối hợp, trùng và thiếu

Ba thuốc phối hợp là `Ampicillin/Sulbactam`, `Piperacillin/Tazobactam` và `Trimethoprim/Sulfamethoxazole`. Chuỗi như `16/8` có hai thành phần. Quy tắc đã chọn theo bài nguồn: **lấy thành phần đầu làm đích**, giữ thành phần hai nguyên văn để truy vết. Xem [antibiotic_catalog.tsv](../mic_gnn/data/targets/antibiotic_catalog.tsv) và [mic_target_rules.json](../mic_gnn/data/targets/mic_target_rules.json).

Có **211 dòng** trimethoprim/sulfamethoxazole ghi `<=0.5/9`, trong khi các dòng khác ghi `<=0.5/9.5`. Chúng được gắn `review_flags`, giữ nguyên và không tự loại chỉ vì khác số thứ hai. Không biết nguyên nhân khác biệt chỉ từ các bảng hiện có.

Ở bước trước QC: 1.667 genome, 20 thuốc, **32.313 cặp có dòng đo**; không phát hiện khóa mẫu–thuốc trùng và không có chuỗi MIC không parse được. Có **1.027 ô thiếu dòng đo** nếu lập lưới 1.667 × 20. Thiếu dòng đo không phải MIC bằng 0 và không tạo nhãn giả. [mic_target_conflicts.tsv](../mic_gnn/data/targets/mic_target_conflicts.tsv) hiện chỉ có dòng tên cột.

Trên toàn bộ 32.313 cặp nguồn: 4.738 `exact`, 6.985 cận trên và 20.590 cận dưới. Đây là số **trước khi loại theo loài**, không phải số học cuối. Xem [báo cáo phân bố lịch sử](../mic_gnn/reports/bao_cao_giai_doan_1.md) và [mic_distribution.tsv](../mic_gnn/reports/mic_distribution.tsv).

### 3.4. Đọc một dòng MIC

Mở [mic_targets.tsv, tìm mẫu 573.14412](../mic_gnn/data/targets/mic_targets.tsv) và tìm dòng `meropenem`. Kết quả gốc là `<=1`; `observation_type=left_censored`, `log2_upper=0`, `log2_mic` để trống. `source_row=989` giúp tìm dòng CSV gốc; `eligible_mic=pending` vì genome của mẫu này còn chờ QC assembly. `pre_qc_target_eligible=true` chỉ nói dòng đã qua kiểm tra ghép/parse ban đầu, **không** nói mẫu đã được duyệt cuối.

## 4. QC genome: file, assembly và loài

### 4.1. Assembly là gì? Đọc bảng nào?

Giải trình tự DNA tạo ra các đoạn đọc; **assembly** là quá trình ghép chúng lại. Kết quả thường có nhiều **contig** — đoạn DNA liên tục đã ghép. Ví dụ xé cuốn sách thành mảnh và ghép lại: nếu còn nhiều đoạn rời thì sách bị phân mảnh.

Mở [assembly_metrics.tsv](../mic_gnn/genome_processing/assembly_metrics.tsv):

| Cột | Ý nghĩa | Cách hiểu |
|---|---|---|
| `sample_id`, `genome_path` | ID và đường dẫn file | Dùng tìm lại genome gốc. |
| `expected_sha256`, `observed_sha256`, `hash_match` | Hash mong đợi, hash đo lại, kết quả so sánh | `true` nghĩa file khớp manifest; không chứng minh đúng loài hoặc sạch nhiễm. |
| `total_bp` | Tổng chiều dài các contig | Nhỏ hoặc lớn bất thường là lý do xem lại, chưa tự xác định nguyên nhân. |
| `contigs` | Số đoạn | Số rất lớn gợi ý phân mảnh; không tự kết luận genome hỏng. |
| `n50` | Độ dài contig tại điểm cộng các contig từ dài đến ngắn đạt ít nhất 50% tổng chiều dài | N50 thấp gợi ý các đoạn ngắn; N50 cao không chứng minh không nhiễm hoặc không thiếu gene. |
| `n_bases`, `n_fraction` | Số và tỷ lệ chữ `N` không xác định base | Vài `N` là thông tin cần ghi, không tự loại. `n_fraction` là tỷ lệ, nhân 100 mới ra %. |
| `other_ambiguous_bases` | Số ký tự ngoài A/C/G/T/N | Cần rà soát nếu có. |
| `status`, `error` | Script có đọc và đo được không, và lỗi nếu có | `measured` chỉ nói đã đo, không phải QC đạt. |

Ví dụ N50: có các đoạn dài 6, 3, 1; tổng là 10. Đoạn dài nhất 6 đã phủ ít nhất một nửa tổng, nên N50 = 6. Xem thêm [định nghĩa N50 của NCBI](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/reference-docs/data-reports/genome-assembly/).

**Code cần đọc:** [genome_assembly_qc.py](../mic_gnn/scripts/genome_assembly_qc.py), dòng 23–44: đọc FASTA, đếm độ dài và base, sắp xếp chiều dài để tính N50. **Lưu ý chạy lại:** dòng 46 hiện trỏ tới `data/manifests/genome_metadata.tsv`, nhưng file hiện có là `sample_manifest.tsv`; script còn ghi đè các bảng assembly và pilot. Vì thế chỉ đọc code, chưa chạy lại nguyên trạng. Cần sửa/thiết kế đầu vào và output an toàn trước khi tái chạy.

Kết quả hiện có: 1.667/1.667 được đo; 0 lỗi đọc và 0 hash mismatch theo [assembly_summary.json](../mic_gnn/genome_processing/assembly_summary.json). Trung vị chiều dài khoảng **5.499.899 bp**, trung vị số contig **108**, trung vị N50 **146.314 bp**. Có 38 mẫu có `N`, nhiều nhất 12 `N`; 0 mẫu có ký tự ngoài A/C/G/T/N. Có 21 mẫu hơn 1.000 contig, 4 mẫu N50 dưới 10.000 bp; các mốc này chỉ dùng để xem xét, chưa phải quyết định loại.

### 4.2. Định loài bằng Kleborate

**Loài** là nhóm phân loại vi khuẩn; đồ án hiện chọn *Klebsiella pneumoniae*. **Genome tham chiếu** là genome đã có tên loài được dùng làm mẫu so sánh. Kleborate 3.1.3 dùng Mash để tìm tham chiếu gần nhất trong bộ kèm theo gói. Theo [tài liệu Kleborate](https://kleborate.readthedocs.io/en/development/General_modules.html), bộ tham chiếu được tuyển chọn từ NCBI.

| Khoảng cách Mash tới tham chiếu gần nhất | `species_match` | Nghĩa |
|---|---|---|
| ≤ 0,02 | `strong` | Khớp mạnh theo ngưỡng của công cụ. |
| > 0,02 và ≤ 0,04 | `weak` | Khớp yếu; cần thận trọng. |
| > 0,04 | Trống, `species=unknown` | Không gán loài theo ngưỡng; không chứng minh mẫu chắc chắn là loài khác. |

**Đọc code:** [genome_species_all.py](../mic_gnn/scripts/genome_species_all.py), dòng 8–20: lấy các assembly đã đo và hash khớp, chia lô tối đa 100, gọi `kleborate -m enterobacterales__species,general__contig_stats`; `status.json` ghi thành công/lỗi từng lô. [genome_collect_species.py](../mic_gnn/scripts/genome_collect_species.py), dòng 8–25: chỉ thu lô thành công và kiểm tra ID có đủ/không lặp. Bảng [species_and_qc.tsv](../mic_gnn/genome_processing/species_all/species_and_qc.tsv) có `strain` là ID, `species`, `species_match`, các số assembly và `QC_warnings`. [run_summary.json](../mic_gnn/genome_processing/species_all/run_summary.json) cho thấy 17/17 lô thành công.

Kết quả: 1.638 mẫu được gọi *K. pneumoniae* (1.636 `strong`, 2 `weak`), 27 mẫu gọi loài Klebsiella khác, 2 `unknown`. Hai mẫu `weak` và `unknown` là kết quả không chắc chắn; việc loại khỏi bộ chính là quyết định phạm vi/chất lượng của đồ án, không khẳng định chắc chắn loài thật của chúng.

### 4.3. Quyết định đã áp dụng và phần còn chờ

Bạn đã chọn: chỉ xét tiếp *K. pneumoniae* `strong`; đánh dấu loại `weak`, `unknown`, và loài khác. **Không xóa** file hay dòng MIC.

| Lý do | Genome đánh dấu loại | Cặp MIC liên quan |
|---|---:|---:|
| Loài khác | 27 | 521 |
| `weak` | 2 | 40 |
| `unknown` | 2 | 39 |
| Tổng | **31** | **600** |

Còn **1.636 genome** và **31.713 cặp** chờ QC assembly; QC được thực hiện trên genome, số cặp chỉ mô tả các kết quả MIC phụ thuộc vào genome. Trong 1.636 genome đó có **57 mẫu ít nhất một cờ assembly** trong bảng rà soát; cờ không đồng nghĩa bị loại. Các mẫu còn lại cũng vẫn `pending` vì chưa chốt chính sách assembly.

**Đọc code:** [apply_species_qc.py](../mic_gnn/scripts/apply_species_qc.py), dòng 45–55 quyết định lý do theo loài; dòng 59–87 kiểm tra ID và chuyển `genome_eligible`/`eligible_mic` sang `false` cho mẫu loại; dòng 88–112 ghi cờ assembly và tóm tắt. Ngưỡng hơn 1.000 contig ở dòng 95 chỉ là **cờ xem xét do dự án đặt**, không phải luật sinh học hay ngưỡng loại. Script có ghi vào các bảng: không chạy lại khi đang sửa QC thủ công hoặc có quyết định mới chưa được hỗ trợ.

Trong [species_assembly_review.tsv](../mic_gnn/genome_processing/species_assembly_review.tsv): `species_decision=excluded` là đã loại theo phạm vi loài; `species_decision=in_scope` chỉ là qua bước loài; `assembly_decision=pending_user_consultation` là chờ hỏi thầy. `assembly_review_flags` liệt kê dấu hiệu, không phải kết luận bệnh lý. [species_qc_summary.json](../mic_gnn/genome_processing/species_qc_summary.json) là thống kê.

### 4.4. Ví dụ xuyên suốt: mẫu 573.14412

1. Trong [species_and_qc.tsv](../mic_gnn/genome_processing/species_all/species_and_qc.tsv), tìm `573.14412`: *K. pneumoniae*, `strong`; cảnh báo `total_size,N50`.
2. Trong [assembly_metrics.tsv](../mic_gnn/genome_processing/assembly_metrics.tsv), mẫu có **3.729.293 bp**, **1.702 contig**, **N50 2.410 bp**, 0 `N`, hash khớp. Những chỉ số này đủ để đặt câu hỏi về chất lượng assembly, chưa tự chứng minh nguyên nhân.
3. Trong [species_assembly_review.tsv](../mic_gnn/genome_processing/species_assembly_review.tsv), mẫu `in_scope` theo loài nhưng assembly vẫn `pending_user_consultation`, với ba cờ: kích thước, N50 và hơn 1.000 contig. Chưa bị loại theo assembly.
4. Trong [mic_targets.tsv](../mic_gnn/data/targets/mic_targets.tsv), Meropenem `<=1`, kết quả MIC vẫn `pending` do genome chưa được quyết định cuối.
5. Trong split thử, [genome_splits.tsv](../mic_gnn/data/splits/exploratory_species_qc_seed42/genome_splits.tsv) đặt mẫu này vào `test`. **Đó chỉ là phân công thử**, không phải xác nhận mẫu đủ điều kiện hay test cuối. Sau khi hỏi thầy, nếu loại mẫu cần cập nhật QC và tạo lại split theo quy tắc đã khóa.

## 5. Trùng và gần trùng: hai câu hỏi khác nhau

**Trùng file:** `assembly_summary.json` cho biết không phát hiện hai file có cùng SHA-256. Hai file có thể có trình tự giống nhau nhưng header hoặc cách sắp xếp khác, do đó hash file khác không chứng minh chúng khác về sinh học.

**Trùng tập contig:** [genome_identical_sequences.py](../mic_gnn/scripts/genome_identical_sequences.py), dòng 9–18, bỏ header, tính hash từng chuỗi contig, sắp xếp rồi hash cả tập; kết quả [identical_contig_sets.tsv](../mic_gnn/genome_processing/identical_contig_sets.tsv) không có nhóm trùng. Cách này không tự nhận ra cùng trình tự khi contig bị đảo chiều, bị chia/ghép khác, hay chỉ gần giống.

**Gần trùng:** Mash cắt chuỗi thành các từ ngắn **k-mer**, tính bản tóm tắt gọi là **sketch** bằng MinHash rồi ước lượng khoảng cách. Giống như so sánh những dấu vân tay đại diện thay vì đọc hết hai cuốn sách; khoảng cách nhỏ gợi ý giống nhau, nhưng không phải trực tiếp là phần trăm giống nhau. [Bài báo Mash](https://pmc.ncbi.nlm.nih.gov/articles/PMC4915045/).

Lần so sánh giữa các genome trong bộ dùng Mash 2.3, `k=21`, sketch `10.000`, ngưỡng thăm dò `0,001`. [mash_dist.log](../mic_gnn/genome_processing/mash_dist.log) ghi lệnh `mash dist ... -d 0.001`, exit 0; đường dẫn `stage2` trong log là tên lịch sử. [all_genomes.msh](../mic_gnn/genome_processing/all_genomes.msh) chứa sketch; [mash_pairs_le_0.001.tsv](../mic_gnn/genome_processing/mash_pairs_le_0.001.tsv) là các cặp được ghi ở ngưỡng này, không chứa đầy đủ khoảng cách các cặp xa hơn.

Trong một dòng cặp, hai cột đầu là file tham chiếu và file mẫu, cột thứ ba là khoảng cách ước lượng, tiếp theo là p-value của phép so sánh Mash và số hash chung/tổng số hash. Bảng có cả bản ghi A–B và B–A; khi thống kê cặp **duy nhất**, hai chiều chỉ tính một lần. Không nên coi mỗi dòng là một genome mới.

**Nhóm nối liên thông:** nếu A gần B và B gần C, cả ba cùng nhóm để không tách A–B hay B–C qua các tập; không suy A gần C trực tiếp. [genome_mash_groups.py](../mic_gnn/scripts/genome_mash_groups.py), dòng 7–23, dùng `parent`/`find` để gộp nhóm, kiểm tra đủ bản ghi so sánh mẫu với chính nó và từ chối cặp vượt ngưỡng. Dòng 24–27 ghi nhóm và tóm tắt.

Toàn nguồn có **85.656 cặp gần duy nhất**, **343 nhóm tạm**, nhóm lớn nhất **559 mẫu**. Những con số này tính trước loại theo loài; bảng split thử giữ nhãn nhóm đã tạo, sau đó chọn các genome còn xét tiếp. Ngưỡng 0,001 và nhóm nối liên thông là lựa chọn đang dùng thử, không phải bằng chứng mọi cặp trong một nhóm đều dưới ngưỡng hoặc mô hình sẽ tổng quát hóa cho mọi quần thể.

**Đừng nhầm hai ngưỡng:** 0,02/0,04 ở trên dùng so sánh với **bộ tham chiếu định loài**; 0,001 dùng so sánh **các genome trong bộ để nhóm chia dữ liệu**. Mục tiêu và sketch của hai phép khác nhau.

## 6. Chia nhóm train/validation/test

### 6.1. Vì sao giữ pilot ngoài test?

Đã có 30 mẫu pilot mà kết quả mô hình đã được xem. Nếu sau đó cho chúng hoặc nhóm genome gần của chúng vào test cuối, test có thể không còn độc lập với quá trình phát triển. [pilot_selection.tsv](../mic_gnn/genome_processing/pilot_selection.tsv) liệt kê pilot; nhóm chứa bất kỳ pilot nào được đưa vào train hoặc validation. Nhóm được xác định từ bảng nhóm đầy đủ trước khi lọc genome, nên cả nhóm vẫn được đánh dấu ngay cả khi bản thân mẫu pilot bị loại.

Phân biệt [split pilot 30 mẫu cũ](../mic_gnn/graph_model/pilot_baseline_seed42/splits.tsv) với **split thử 1.636 mẫu** bên dưới. Test của pilot đã được xem và không phải test cuối.

### 6.2. Script chọn cách chia như thế nào?

[split_grouped_mic.py](../mic_gnn/scripts/split_grouped_mic.py):

1. **Dòng 53–81:** đọc cấu hình `--seed`, `--device`, `--candidates`, `--batch-size`; kiểm tra output chưa tồn tại. Chế độ cuối yêu cầu `--groups-finalized` và từ chối QC `pending`; cờ xác nhận do người chạy khai báo, không tự kiểm định nhóm đúng.
2. **Dòng 85–121:** đọc manifest, nhóm, pilot, MIC; kiểm tra ID/khóa, lọc mẫu và cặp hợp lệ. `--exploratory` cho phép dùng `pending` đã qua kiểm tra trước QC; mẫu bị đánh dấu `false` vẫn bị loại.
3. **Dòng 122–148:** tính số genome và số cặp cho từng nhóm; đánh dấu các nhóm có pilot; điều chỉnh xác suất lấy nhóm không chứa pilot để bù cho việc các nhóm pilot không thể vào test. Genome không còn cặp hợp lệ được liệt kê trong metadata và không vào split.
4. **Dòng 149–168:** dùng bộ sinh số ngẫu nhiên của PyTorch với seed, tạo các ứng viên theo batch trên `cuda:0`, không tách nhóm, không đưa nhóm pilot vào test, chấm điểm và giữ ứng viên có điểm thấp nhất.
5. **Dòng 196–208:** ghi danh sách genome, nhóm, cặp, bảng thống kê và metadata. Output phải là thư mục mới; script không ghi đè thư mục đã tồn tại.

**GPU** là bộ xử lý có thể tính nhiều phép cùng lúc. Nó giúp tính điểm nhiều ứng viên theo batch; các bước đọc file/đối chiếu vẫn chủ yếu chạy CPU. **Seed** là số khởi tạo bộ sinh số ngẫu nhiên để có thể lặp lại cùng cấu hình.

Công thức điểm, với `s` chạy qua train, validation, test:

```text
điểm = tổng_s [ (tỷ lệ genome_s − tỷ lệ mục tiêu_s)²
              + (tỷ lệ cặp MIC_s − tỷ lệ mục tiêu_s)² ]
```

Mục tiêu là 0,7 / 0,1 / 0,2. Hai đại lượng có trọng số bằng nhau; điểm thấp hơn nghĩa là gần tỷ lệ tổng hơn. Đây là **điểm chia dữ liệu**, không phải điểm dự đoán. Giá trị MIC, phân bố MIC theo thuốc và điểm mô hình **không được dùng** để chọn ứng viên. Vì vậy cần kiểm tra riêng số cặp theo thuốc. Tìm 100.000 cách ngẫu nhiên không bảo đảm tìm được cách tốt nhất trong mọi cách có thể.

### 6.3. Kết quả split thử sau khi loại theo loài

Kết quả tại [exploratory_species_qc_seed42](../mic_gnn/data/splits/exploratory_species_qc_seed42/). Seed 42, 100.000 ứng viên, batch 2.048, thiết bị CUDA; ứng viên thứ 84.327 theo chỉ số bắt đầu từ 0 được chọn. `status=exploratory_not_final` trong [run_metadata.json](../mic_gnn/data/splits/exploratory_species_qc_seed42/run_metadata.json).

| Tập | Genome | % genome | Cặp MIC | % cặp | Nhóm | Thuốc có cặp |
|---|---:|---:|---:|---:|---:|---:|
| Train | 1.144 | 69,93% | 22.215 | 70,05% | 123 | 20 |
| Validation | 164 | 10,02% | 3.161 | 9,97% | 18 | 20 |
| Test | 328 | 20,05% | 6.337 | 19,98% | 177 | 20 |
| Tổng | 1.636 | 100% | 31.713 | 100% | 318 | 20 thuốc khác nhau |

**Cách đọc cột:** `genomes` đếm số vi khuẩn; `pairs` đếm số kết quả mẫu–thuốc; `groups` đếm nhóm còn thành viên trong tập; `drugs_with_pairs=20` chỉ cho biết có ít nhất một cặp của từng thuốc, không chứng minh mỗi thuốc đủ dữ liệu hoặc cân bằng MIC. Xem [split_summary.tsv](../mic_gnn/data/splits/exploratory_species_qc_seed42/split_summary.tsv).

[genome_splits.tsv](../mic_gnn/data/splits/exploratory_species_qc_seed42/genome_splits.tsv): `sample_id`, `group_id`, `split`. [group_splits.tsv](../mic_gnn/data/splits/exploratory_species_qc_seed42/group_splits.tsv): nhóm, số genome/cặp và `contains_pilot_group`. [mic_splits.tsv](../mic_gnn/data/splits/exploratory_species_qc_seed42/mic_splits.tsv): khóa mẫu–thuốc và tập; muốn xem MIC cần ghép với `mic_targets.tsv` theo cả hai cột. [drug_summary.tsv](../mic_gnn/data/splits/exploratory_species_qc_seed42/drug_summary.tsv): số cặp cho từng thuốc và tập. Ví dụ Nitrofurantoin có 642 train, 75 validation, 165 test; không suy đủ chất lượng chỉ từ số này. [observation_summary.tsv](../mic_gnn/data/splits/exploratory_species_qc_seed42/observation_summary.tsv) đếm `exact`, cận trên, cận dưới theo tập.

Đã kiểm tra trực tiếp các bản ghi cặp Mash còn trong split: không có cặp được ghi với khoảng cách ≤0,001 nằm ở hai tập, và nhóm pilot không vào test. Kiểm tra này dựa trên các cặp **đã được Mash ghi nhận**, không chứng minh không có sự giống nhau theo mọi cách đo khác. Hash của bốn đầu vào hiện khớp với hash ghi trong `run_metadata.json`; nếu đầu vào đổi, split này có thể không còn phù hợp.

## 7. Cách tự đọc và kiểm tra an toàn

Mở terminal từ thư mục dự án:

```bash
conda activate gr2
cd /media/data3/users/luongdth/KLEBSIELLA

# Xem tên các cột và một vài dòng; không sửa file
head -n 3 mic_gnn/genome_processing/assembly_metrics.tsv
head -n 3 mic_gnn/genome_processing/species_all/species_and_qc.tsv
head -n 3 mic_gnn/data/targets/mic_targets.tsv

# Tìm mẫu cụ thể
rg '^573\.14412\b' mic_gnn/genome_processing/species_assembly_review.tsv
rg '^573\.14412\b' mic_gnn/data/splits/exploratory_species_qc_seed42/genome_splits.tsv

# Xem thống kê split thử
cat mic_gnn/data/splits/exploratory_species_qc_seed42/split_summary.tsv

# Kiểm tra các bảng MIC/loài; script kiểm tra này không ghi output
python mic_gnn/scripts/validate_mic_targets.py
```

Tệp quá rộng trong terminal có thể mở bằng VS Code hoặc công cụ đọc bảng TSV; giữ ID như `573.14412` ở dạng **văn bản**, không chuyển thành số thập phân. Các script tạo/tổng hợp dữ liệu có thể ghi lại file: đọc code và hướng dẫn trước khi chạy. Đặc biệt, không tự chạy lại script tạo MIC, áp QC, tính assembly hoặc tổng hợp loài trên kết quả hiện có chỉ để xem thông tin. [Hướng dẫn chia](HUONG_DAN_CHIA_DU_LIEU.md) có lệnh chạy thử vào một thư mục mới.

## 8. Điều đã xong, chưa xong và hạn chế

| Mục | Trạng thái tại thời điểm viết |
|---|---|
| Ghép `Actual MIC`, phát hiện trùng, thiếu và parse | Đã làm trên nguồn; giữ dấu MIC và truy vết. |
| Đo assembly và định loài | Có kết quả cho 1.667 genome; `measured`/`strong` không chứng minh hoàn chỉnh hoặc không nhiễm. |
| Quyết định loài | Đã đánh dấu loại 31, không xóa; 1.636 mẫu còn lại chưa được duyệt assembly. |
| Rà soát assembly | **Chưa chốt**, đang chờ hỏi thầy; 57 mẫu trong phạm vi loài có cờ, nhưng cờ không tự loại. |
| Nhóm gần trùng | Có nhóm Mash tạm và quyết định dùng làm điểm xuất phát; cần chốt ngưỡng/phạm vi và giữ các nhóm pilot khỏi test. |
| Split | Có split thử sau loại theo loài; **chưa phải split cuối**. Tạo lại sau khi chốt QC và nhóm, xác nhận ranh giới rồi khóa trước khi đánh giá. |
| Phần 2 | Annotation/AMR cho cohort đang chạy; snapshot graph đang có là bước xử lý khác, không chứng minh QC assembly hay split đã được chốt. Trạng thái chạy có thể thay đổi. |

Lưu ý `genome_assembly_qc.py` hiện trỏ tới manifest không tồn tại như mục 4.1; việc tái chạy cần xử lý riêng. Không tự khẳng định độ hoàn chỉnh hoặc sạch nhiễm khi chưa có phép kiểm tra phù hợp. Phân tích theo ngưỡng Mash cũng không bảo đảm tổng quát hóa sang bệnh viện, dòng vi khuẩn hoặc quần thể khác.

## 9. Tài liệu tham khảo

- Nguồn dữ liệu, bối cảnh MIC và bảng S3: [Nguyen và cộng sự, 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC5765115/), [bảng S3](https://static-content.springer.com/esm/art%3A10.1038%2Fs41598-017-18972-w/MediaObjects/41598_2017_18972_MOESM2_ESM.xlsx).
- [Kleborate: định loài và chỉ số contig](https://kleborate.readthedocs.io/en/development/General_modules.html); bản cài trong dự án là 3.1.3, ngưỡng thực tế được đối chiếu với code bản cài.
- [Mash: MinHash và ước lượng khoảng cách genome](https://pmc.ncbi.nlm.nih.gov/articles/PMC4915045/).
- [NCBI: định nghĩa contig N50](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/reference-docs/data-reports/genome-assembly/).
- [Khuyến nghị DOME cho kiểm định học máy trong sinh học](https://doi.org/10.1038/s41592-021-01205-4).
