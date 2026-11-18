# Kế hoạch đồ án: dự đoán MIC của 20 kháng sinh từ genome vi khuẩn

Cập nhật: **11/11/2026**. Áp dụng cho *Klebsiella pneumoniae*.

> **Quy ước phạm vi (từ 11/11/2026):** toàn bộ nghiên cứu, gồm phát triển, chẩn đoán, đối chứng và đánh giá, thực hiện trên **cả 20 kháng sinh**; mỗi quan sát là một cặp *(isolate, kháng sinh, MIC)*, mọi cặp của cùng genome luôn ở cùng một tập. Không chạy hay kết luận riêng cho một thuốc hoặc một cơ chế (ví dụ carbapenemase) làm kết quả chính; phân tích theo thuốc, nhóm thuốc hoặc gene cơ chế là phân tầng của kết quả đa thuốc. Các kết quả E1–E4, A–D và G1 v1 ở mục 2–3 được chạy **chỉ trên nhãn meropenem**, giữ làm lịch sử thăm dò, không so trực tiếp với kết quả đa thuốc. Kết quả đa thuốc đầu tiên ở [mục 3, Bước 3](#kết-quả-đa-thuốc-đầu-tiên-g1-v2-11112026). Đánh giá chính trên dòng chưa gặp vẫn giữ nguyên.

## 1. Mục tiêu

Dự đoán MIC — nồng độ thuốc cần để ức chế vi khuẩn — của **20 kháng sinh** từ thông tin gene và protein: với một genome, trả bảng MIC dự đoán cho mọi thuốc trong danh mục. Trọng tâm là dự đoán cho **dòng vi khuẩn chưa xuất hiện trong dữ liệu huấn luyện**.

Cần trả lời bốn câu hỏi:

- Thông tin biến thể gene/protein có giúp dự đoán tốt hơn chỉ biết có gene hay không?
- Mạng liên hệ giữa các protein (STRING, bối cảnh gene…) có giúp ích so với mô hình dùng cùng dữ liệu nhưng không có mạng, và lợi ích đó khác nhau thế nào giữa các nhóm thuốc?
- Học chung nhiều thuốc trên một encoder có tốt hơn mô hình riêng cho từng thuốc?
- Lợi ích đó có còn khi gặp dòng vi khuẩn mới?

Không đặt mục tiêu dự đoán cho kháng sinh chưa có trong danh mục. Danh tính thuốc mặc định là one-hot; đã so thêm biểu diễn cấu trúc phân tử (fingerprint) để chia sẻ thông tin giữa các thuốc cùng họ, không nhằm thuốc mới (xem Bước 3).

## 2. Dữ liệu và kết quả đang có

**Cách đọc tài liệu:** mỗi mẫu là một chủng vi khuẩn được phân lập (isolate), có bộ gen (genome) và có thể có nhãn MIC cho tối đa 20 kháng sinh; mỗi cặp isolate–kháng sinh có nhãn là một quan sát. Train là tập dùng để học mô hình; validation dùng chọn cấu hình và thời điểm dừng học; test dùng đánh giá sau khi khóa thiết kế. Một cách chia các mẫu vào ba tập được gọi là **split**. Split thăm dò hiện tại phục vụ phát triển; nó chưa bảo đảm các dòng di truyền (lineage) được giữ riêng giữa các tập.

Các thuật ngữ thường gặp:

| Thuật ngữ | Nghĩa trong tài liệu |
|---|---|
| QC; cohort | QC là kiểm tra chất lượng; cohort là danh sách mẫu đã được chọn theo các quy tắc của nghiên cứu. |
| Annotation; inventory | Annotation là kết quả xác định gene/protein trên bộ gen; inventory là danh sách đầy đủ các bản ghi protein được giữ từ kết quả đó. |
| Gene family; allele; reference | Family là nhóm gene/protein tương đồng; allele là phiên bản cụ thể của một gene; reference là trình tự quy ước để so sánh biến thể, không mặc định là phiên bản nhạy thuốc. |
| Mapping STRING | Đối chiếu protein của mẫu với protein trong mạng tham chiếu STRING. “Chưa map” có thể do chưa được đối chiếu hoặc đối chiếu chưa đạt yêu cầu; không đồng nghĩa protein không có chức năng. |
| CDS; mask | CDS là trình tự nucleotide mã hóa protein; mask là dấu hiệu cho biết dữ liệu có, thiếu hoặc chưa đủ tin cậy. |
| Encoder; embedding | Encoder biến đầu vào thành vector số; embedding là vector biểu diễn đó. CNN đọc chuỗi theo thứ tự, giúp biểu diễn protein khác nhau ngay cả khi chưa có family. |
| GNN; node; cạnh | GNN là mạng nơ-ron xử lý đồ thị. Node là phần tử được biểu diễn, ở đây là protein hoặc node STRING tùy kiến trúc; cạnh nối hai node có bằng chứng liên hệ chức năng. |
| Pooling; head | Pooling tổng hợp nhiều vector protein thành vector của một mẫu; head dùng vector tổng hợp để dự đoán MIC. |
| Exact; censored | Exact là nhãn có giá trị cụ thể trong dữ liệu. Censored là nhãn chỉ biết cận hoặc khoảng, ví dụ `≤1` (cận trên) hoặc `>16` (cận dưới); không được biến chúng thành giá trị exact. |
| NLL ↓ | Sai số đánh giá phân phối dự đoán, có xét cả nhãn exact và censored; thấp hơn tốt hơn khi so trên cùng nhãn và cách tính. NLL không phải tỷ lệ dự đoán đúng. |
| MAE log₂ ↓; EA ↑ | MAE là sai lệch tuyệt đối trung bình trên thang log₂. EA là tỷ lệ dự đoán lệch không quá 1 đơn vị log₂, tức trong khoảng một nửa đến hai lần MIC nhãn. Cả hai chỉ tính trên exact; ↓ là thấp hơn tốt hơn, ↑ là cao hơn tốt hơn. |
| Mã M, E, A–D, G | Tài liệu dùng bốn nhóm ký hiệu, mỗi nhóm một mục đích: **M0–M6** là các mô hình trong kế hoạch đánh giá cuối; **E1–E4** là bốn phép thử encoder; **A–D** là bốn cấu hình hai nhánh với đồ thị STRING; **G1–G7** là các loại đồ thị bổ sung (G1: bối cảnh gene), mỗi loại được thử bằng bốn cấu hình có tên mô tả như “cạnh thật”, “không cạnh”. Bốn **cải tiến** thiết kế được đánh số 1–4 để không nhầm với A–D. |
| Seed; checkpoint; baseline | Seed là số khởi tạo bộ sinh ngẫu nhiên; checkpoint là trạng thái mô hình được lưu; baseline là mô hình làm mốc so sánh. Ba seed giúp thấy độ biến thiên giữa các lần học, không thay thế đánh giá trên dữ liệu độc lập. |

| Hạng mục | Trạng thái |
|---|---|
| Bộ mẫu | Đã khóa **1.630 genome**, sau khi loại 31 mẫu theo loài và 6 mẫu `2LV/3LV`; giữ các cảnh báo chất lượng còn lại |
| Nhãn MIC | Đã chuẩn hóa dữ liệu 20 thuốc; **đồ án dùng toàn bộ 20 thuốc** (31.598 cặp đủ điều kiện trên 32.313 cặp nguồn) |
| Danh sách protein | Có **8.451.484 protein** từ 1.630 mẫu, kèm trình tự, vị trí và thông tin chất lượng |
| Nhóm dòng di truyền | Đã có kết quả MLST và quy tắc nhóm; đã tạo **split giữ riêng dòng thăm dò theo ST** (`exploratory_lineage_st_seed42`), **chưa khóa cách chia tập cuối** và chưa huấn luyện trên split này |
| Nhóm gene/protein tương đồng (gene family) | Panaroo đã tạo **16.106 family** từ 1.142 mẫu train của split thăm dò; nối được **5.858.301 protein** với inventory |
| Mô hình thử nghiệm | **Đa thuốc (20 kháng sinh), 11/11/2026:** G1 v2 (subgraph quanh gene AMR/di động, cờ lớp AMRFinder), attention pooling theo thuốc và ba cách biểu diễn thuốc, 8 cấu hình × 3 seed trên validation của split tránh mẫu gần trùng; chưa chạy test. Lịch sử (chỉ meropenem): M6, E1–E4, A–D, G1 v1; chưa phải kết quả đánh giá cuối |

16.106 family là tổng số nhóm tìm thấy trong **toàn bộ tập train**, không phải số gene của mỗi mẫu. Validation và test của split thăm dò đã được gán family theo reference train cố định và nối vào mô hình. Test này đã được dùng để xếp hạng cấu hình và không còn là tập đánh giá độc lập cho cấu hình được chọn. Khi đổi sang split theo dòng, phải xây lại family và reference từ train mới.

Split thăm dò (nhóm Mash, tránh mẫu gần trùng) có 1.142 genome train, 164 validation và 324 test, tổng 1.630 genome. Số mẫu có nhãn meropenem hợp lệ tương ứng là **1.137, 164 và 322**; vì vậy số genome không luôn bằng số mẫu dùng để tính sai số MIC. Mọi kết quả mô hình ở các mục dưới đây đều thuộc split này và chỉ dùng nhãn meropenem.

**Nhãn của 20 kháng sinh trên cùng split** (cặp có `eligible_mic = true`, cohort 1.630 genome; tính ngày 11/11/2026 từ `mic_gnn/data/targets/mic_targets.tsv` và `splits/exploratory_locked_cohort_seed42/genome_splits.tsv`). Tổng **22.177 cặp train, 3.161 validation, 6.260 test**; theo kiểu nhãn: 4.607 exact, 6.757 cận trên (`≤`, left-censored), 20.234 cận dưới (`>`, right-censored), không có khoảng hữu hạn. So với chỉ meropenem, validation tăng từ 164 lên 3.161 cặp và từ **13 lên 554 MIC exact**.

| Kháng sinh | Cặp train / val / test | Exact train / val / test | % `≤` | % `>` |
|---|---|---|---:|---:|
| Amikacin | 1.142 / 164 / 324 | 237 / 85 / 30 | 72 | 6 |
| Ampicillin | 1.141 / 164 / 324 | 10 / 1 / 19 | 0 | 98 |
| Ampicillin/Sulbactam | 1.140 / 164 / 323 | 86 / 23 / 84 | 0 | 88 |
| Aztreonam | 1.124 / 163 / 320 | 91 / 9 / 46 | 11 | 80 |
| Cefazolin | 1.142 / 164 / 324 | 22 / 5 / 26 | 3 | 94 |
| Cefepime | 1.071 / 157 / 307 | 242 / 64 / 82 | 24 | 50 |
| Cefoxitin | 1.130 / 159 / 320 | 236 / 63 / 87 | 25 | 51 |
| Ceftazidime | 1.142 / 164 / 324 | 84 / 21 / 82 | 5 | 83 |
| Ceftriaxone | 1.142 / 164 / 324 | 45 / 16 / 32 | 8 | 86 |
| Cefuroxime sodium | 1.094 / 148 / 296 | 10 / 2 / 17 | 5 | 93 |
| Ciprofloxacin | 1.142 / 164 / 321 | 19 / 3 / 52 | 9 | 87 |
| Gentamicin | 1.142 / 164 / 324 | 220 / 41 / 66 | 39 | 41 |
| Imipenem | 1.141 / 164 / 324 | 164 / 12 / 33 | 67 | 20 |
| Levofloxacin | 1.141 / 164 / 324 | 22 / 3 / 20 | 19 | 78 |
| Meropenem | 1.137 / 164 / 322 | 147 / 13 / 8 | 68 | 22 |
| Nitrofurantoin | 642 / 75 / 164 | 80 / 17 / 58 | 1 | 81 |
| Piperacillin/Tazobactam | 1.138 / 164 / 323 | 306 / 61 / 200 | 2 | 64 |
| Tetracycline | 1.142 / 164 / 324 | 498 / 76 / 73 | 13 | 47 |
| Tobramycin | 1.142 / 163 / 324 | 293 / 23 / 146 | 28 | 44 |
| Trimethoprim/Sulfamethoxazole | 1.142 / 164 / 324 | 60 / 16 / 20 | 19 | 76 |

Cách đọc: % tính trên mọi cặp của thuốc ở cả ba tập. Một số thuốc gần như toàn bộ là `>` (ampicillin 98%, cefazolin 94%, cefuroxime 93%): phân bố biên đã giải thích gần hết nhãn, genome khó thêm thông tin, nên phải báo riêng và không để chúng chi phối kết luận. Nitrofurantoin chỉ có khoảng 55% số genome có nhãn. Validation một số thuốc có rất ít exact (ampicillin 1, cefuroxime 2, ciprofloxacin 3, levofloxacin 3), nên MAE/EA theo từng thuốc đó không dùng để xếp hạng.

Split thăm dò thứ hai, **giữ riêng dòng theo ST**, đã được tạo ngày 11/11/2026 trong `mic_gnn/data/splits/exploratory_lineage_st_seed42/`, không đè split Mash: **1.140 train, 163 validation, 327 test** (tổng 1.630 genome; 45, 8 và 96 nhóm ST; không ST nào nằm ở hai tập). ST307 và ST258 (976 genome, 60% cohort) nằm hết trong train, nên test chủ yếu gồm các dòng nhỏ, và chưa kiểm tra tỷ lệ carbapenemase giữa các tập. Chưa có kết quả mô hình trên split này. Cách tạo và giới hạn: [hướng dẫn chia dữ liệu](HUONG_DAN_CHIA_DU_LIEU.md#giữ-riêng-dòng-theo-st-mlst).

Ngày 06/11/2026 đã chạy [bốn phép thử encoder dùng chung](../mic_gnn/shared_encoder/runs/exploratory_seed42/REPORT.md), mỗi cấu hình ba seed. Các phép thử này khảo sát lần lượt **thông tin trình tự**, **phạm vi protein** và **cạnh STRING**; không chỉ thay đổi encoder:

| Mã | Đầu vào và cách xử lý | Thay đổi và câu hỏi so sánh | NLL validation ↓ |
|---|---|---|---:|
| **E1** | Chỉ protein map STRING; dùng family/allele, biến thể và mask; chưa dùng CNN chuỗi, không truyền tin qua cạnh. | Mốc khởi đầu: các đặc trưng family, allele, biến thể và chất lượng cho kết quả thế nào? | 0,791 |
| **E2** | Cùng protein và đặc trưng như E1; thêm CNN đọc trình tự amino acid; không truyền tin qua cạnh. | **E1 → E2:** thêm biểu diễn trình tự có giúp khi giữ cùng tập protein map không? | 0,782 |
| **E3** | Dùng cùng encoder có CNN như E2 cho toàn bộ inventory, gồm protein map và protein còn lại; không truyền tin qua cạnh. | **E2 → E3:** thêm các protein chưa có mapping STRING có giúp không? Nhóm này bao gồm protein chưa từng được gửi đi mapping. | 0,791 |
| **E4** | Cùng protein và đặc trưng như E3; bật truyền tin GNN trên các cạnh STRING hiện có, rồi tổng hợp biểu diễn protein. | **E3 → E4:** thêm thông tin quan hệ qua cạnh có giúp trên cùng đầu vào không? | 0,793 |

E1–E4 dùng cùng bộ nhãn, hàm đánh giá có xét nhãn giới hạn và ba seed; mỗi cấu hình được huấn luyện riêng. NLL trong bảng là trung bình ba seed trên validation. E4 chưa có nhánh riêng tổng hợp toàn bộ protein **trước GNN** như thiết kế hai nhánh ở Bước 3. Các chênh lệch điểm số là kết quả thăm dò, không tự chứng minh nguyên nhân.

Tập validation chỉ có 13 MIC exact trong 164 mẫu; split chưa giữ riêng lineage. Lượt này chưa cho thấy thêm toàn bộ protein hoặc GNN cải thiện NLL validation trung bình. M6 biến thể v2 cũ đạt 0,402 trên cùng mẫu và nhãn, nhưng dùng đầu vào và kiến trúc khác nên không thể quy nguyên nhân chênh lệch cho một thành phần.

[Đánh giá test thăm dò](../mic_gnn/shared_encoder/holdout_exploratory_seed42/REPORT.md) có 322 mẫu có nhãn meropenem, gồm 8 exact, 290 cận trên và 24 cận dưới. NLL test trung bình của bốn phép thử lần lượt là **0,3926; 0,3882; 0,4764; 0,4443**; E2 thấp nhất theo tiêu chí NLL đã định trước. Tuy nhiên, E2 có MAE **10,339 log₂** và EA **0%** trên 8 mẫu exact; E3 có MAE exact thấp hơn (**5,644 log₂**) nhưng số mẫu quá ít để xếp hạng chắc chắn theo chỉ số này. Chưa thể kết luận mô hình dự đoán MIC đủ tốt. Cần đánh giá độc lập, ưu tiên giữ riêng lineage, sau khi chọn cấu hình.

**Diễn giải riêng tác dụng của GNN:** phải so E3 với E4 vì hai cấu hình nhận cùng protein và đặc trưng. Trên test thăm dò, GNN giảm NLL từ **0,4764 xuống 0,4443**, nhưng tăng MAE exact từ **5,644 lên 6,482 log₂**; EA exact giữ ở **12,5%**. Trên validation, NLL trung bình tăng nhẹ từ **0,791 lên 0,793**. Kết quả chưa nhất quán giữa chỉ số và tập dữ liệu, nên chưa thể kết luận GNN luôn có lợi hoặc luôn làm giảm chất lượng.

**Đọc nhanh:** bốn phép thử E1–E4 chênh nhau rất ít trên validation (NLL 0,782–0,793) và không nhất quán giữa validation, test và các chỉ số; chưa thành phần nào (trình tự, thêm protein, cạnh STRING) được chứng minh là giúp ích.

E2 → E3 thêm toàn bộ protein còn lại và làm NLL test tăng; E3 → E4 bật GNN và cải thiện một phần NLL. So trực tiếp E2 với E4 thay đổi cả tập protein và cách tổng hợp, nên không tách được tác dụng riêng của GNN. Nhiễu từ protein ít liên quan, khó chọn tín hiệu khi đầu vào lớn, cạnh STRING chưa phù hợp với MIC hoặc hiện tượng làm đồng nhất biểu diễn qua truyền tin là các giả thuyết cần kiểm chứng, chưa phải nguyên nhân đã xác nhận. NLL xét cả phân bố và độ bất định trên nhãn exact/censored, còn MAE chỉ xét giá trị dự đoán trên 8 mẫu exact, nên hai chỉ số có thể thay đổi theo hướng khác nhau.

## 3. Các bước thực hiện

### Bước 1 — Kiểm tra mẫu, xác định dòng và chốt cách chia dữ liệu

**Phương pháp đã dùng và lý do:**

| Công việc | Công cụ và dữ liệu đã chạy | Ý nghĩa và kết quả |
|---|---|---|
| Kiểm tra chất lượng bộ gen | Đọc FASTA của 1.667 genome, đối chiếu mã kiểm tra file; đo tổng chiều dài, số đoạn lắp ráp, N50 và base chưa rõ | Phát hiện file lỗi hoặc bộ gen phân mảnh; các cảnh báo được lưu để đánh giá độ tin cậy, không tự động loại mẫu |
| Xác định loài | Kleborate 3.1.3 trên 1.667 genome; so với bộ tham chiếu đi kèm | Chọn đúng phạm vi *K. pneumoniae*: loại 27 mẫu ngoài loài, 2 mẫu khớp yếu và 2 mẫu chưa rõ loài |
| Xác định dòng bằng MLST | Module `klebsiella_pneumo_complex__mlst` của Kleborate 3.1.3 trên 1.636 mẫu còn lại; đối chiếu biến thể của 7 gene với cơ sở dữ liệu allele/profile | Tổ hợp 7 gene tạo mã dòng ST, dùng để giữ các mẫu cùng dòng trong một tập khi đánh giá dòng mới |
| Tìm mẫu gần trùng | Mash 2.3 trên 1.667 genome gốc, `k=21`, sketch 10.000, khoảng cách ≤0,001; nối các cặp đạt ngưỡng thành nhóm | Ước lượng độ giống nhau của toàn bộ genome để tránh các mẫu quá giống nhau xuất hiện ở cả train và test; nhóm sẽ được đối chiếu lại với cohort đã khóa |

FASTA là định dạng lưu trình tự; contig là một đoạn trình tự được lắp ráp. N50 là độ dài đoạn mà các đoạn dài ít nhất bằng nó chiếm tối thiểu một nửa tổng chiều dài bộ gen lắp ráp. Trong Mash, `k=21` là độ dài các đoạn nucleotide được so sánh; sketch 10.000 là bản tóm tắt các đoạn đó. Các con số này giúp tái lập xử lý, không phải tham số của mô hình dự đoán MIC.

MLST xác định dòng qua tổ hợp allele của 7 gene; ST là mã của một tổ hợp đã có trong cơ sở dữ liệu. Kết quả MLST: 1.577 mẫu khớp ST chính xác, 58 mẫu gần profile (tổ hợp allele) đã biết và 1 mẫu chưa gọi được ST. Ký hiệu `1LV`, `2LV`, `3LV` chỉ số vị trí gene trong bộ MLST khác với profile gần nhất, không phải số đột biến trên toàn genome. Sau quyết định loại 6 mẫu `2LV/3LV`, cohort còn **1.630 mẫu**. Trong đó, 52 mẫu `-1LV` được nhóm với ST gần nhất để chia tập thận trọng, nhưng kết quả MLST gốc vẫn được giữ; đây không phải xác nhận chúng có cùng ST. Mẫu chưa gọi được ST vẫn được giữ trong cohort và báo riêng ngoài đánh giá chính về dòng chưa gặp.

Nhóm Mash hiện là thăm dò; nhóm lớn nhất có 559 mẫu trên bộ gốc. Do cách nối nhóm có tính bắc cầu, hai mẫu trong cùng nhóm không nhất thiết gần nhau trực tiếp. Cần kiểm tra các cặp sát ngưỡng và kết hợp với MLST trước khi khóa split. Mash phản ánh độ giống genome; MLST cung cấp nhãn dòng theo 7 gene, nên cần cả hai ràng buộc cho đánh giá chính.

Nguồn để viết báo cáo: [báo cáo QC và phương pháp](BAO_CAO_KY_THUAT_PHAN_1.md), [cấu hình MLST](../mic_gnn/genome_processing/lineage_mlst/run_metadata.json), [quy tắc nhóm dòng](../mic_gnn/genome_processing/lineage_mlst/README.md) và [quyết định khóa cohort](../mic_gnn/genome_processing/cohort_lock_2026-11-05.json). MLST đã chạy; việc còn lại là kiểm chứng nhóm và khóa split, không chạy lại toàn bộ nếu nguồn và cấu hình không đổi.

Chia dữ liệu thành train (học mô hình), validation (chọn cấu hình) và test (đánh giá cuối), mục tiêu khoảng **70% / 10% / 20%** nếu cấu trúc nhóm cho phép.

Có hai cách chia để so sánh:

| Cách chia | Quy tắc | Mục đích |
|---|---|---|
| Tránh mẫu gần trùng | Các mẫu rất giống nhau phải ở cùng tập | Đánh giá trên mẫu mới |
| Giữ riêng dòng | Các mẫu cùng dòng và các mẫu gần trùng phải ở cùng tập | **Đánh giá chính trên dòng chưa gặp** |

Kiểm tra nhóm trước khi chia; không tách nhóm chỉ để đạt đúng tỷ lệ. Các mẫu đã dùng phát triển mô hình phải được giữ ngoài test. Mẫu chưa xác định được dòng được báo riêng. Lưu danh sách mẫu, quy tắc nhóm và seed để chạy lại được.

**Kết quả cần có:** split cuối, số mẫu và số cặp nhãn MIC **theo từng kháng sinh và kiểu nhãn** ở từng tập, kiểm tra không trùng nhóm/dòng giữa các tập. Split chia theo genome/nhóm trước, rồi mới nhân ra các cặp thuốc, nên không genome nào ở train cho thuốc này và test cho thuốc khác.

**Hiện trạng (11/11/2026):** cách chia *tránh mẫu gần trùng* và cách chia *giữ riêng dòng theo ST* đều đã có bản thăm dò, lưu ở hai thư mục riêng. Bản giữ riêng dòng chia theo ST thuần, chưa kết hợp thêm ràng buộc Mash; chưa có bản khóa. Số cặp nhãn theo thuốc của split ST chưa được tính; cần kiểm tra thêm phân bố cơ chế kháng (carbapenemase, ESBL, gene aminoglycoside…) giữa các tập, vì ST258/ST307 nằm hết trong train.

### Bước 2 — Hoàn thiện dữ liệu gene và protein

Dùng lại annotation Bakta của 1.630 mẫu để lấy trình tự protein, trình tự gene và tọa độ. Nối kết quả AMRFinderPlus theo contig và tọa độ đã kiểm chứng để bổ sung bằng chứng về gene kháng thuốc; kiểm tra các trường hợp không nối được thay vì mặc định không có gene. Mỗi protein giữ mã riêng theo mẫu; gene family dùng để liên kết protein giữa các mẫu, còn **STRING ID chỉ dùng để nối với mạng tham chiếu**. Không gộp các protein chỉ vì chúng có cùng family hoặc STRING ID.

Quy trình family:

GFF là file ghi vị trí và loại gene từ annotation; BLASTp là công cụ đối chiếu trình tự protein. Identity đo tỷ lệ amino acid giống nhau trong phần được căn chỉnh; coverage đo phần chuỗi được căn chỉnh so với toàn chuỗi. E-value là chỉ số thống kê của kết quả đối chiếu, thấp hơn tương ứng kết quả ít có khả năng xuất hiện ngẫu nhiên hơn theo mô hình của công cụ.

1. Chạy Panaroo trên GFF Bakta của **train** của đúng split để nhóm gene tương đồng, có bước làm sạch các vấn đề annotation và gene phân mảnh. Lượt thăm dò dùng Panaroo 1.8.1, `--clean-mode strict --remove-invalid-genes` trên 1.142 mẫu train; protein không được Panaroo giữ vẫn còn trong inventory.
2. Cố định hệ này, rồi dùng BLASTp gán protein validation/test với tham chiếu train. Ngưỡng thử hiện tại: giống nhau ≥90%, phần chuỗi được căn chỉnh ≥80% ở cả hai phía, E-value ≤1e-10; đồng điểm giữa family được đánh dấu mơ hồ. Cách này mô phỏng gặp mẫu mới mà không dùng validation/test để định nghĩa family.
3. Protein chưa gán được vẫn giữ trình tự và đặc trưng riêng, kèm dấu hiệu family chưa biết; không dùng một vector chung cho mọi protein mới.

Khi đổi split, phải xây lại family/reference từ train mới. Kết quả Panaroo hiện tại phục vụ split thăm dò.

Contig, tọa độ và strand của từng protein đã nằm trong inventory; đây là nguồn dựng đồ thị bối cảnh gene (G1, xem Bước 3). Chưa có dữ liệu plasmid/replicon: tên contig chỉ là `contig_1, contig_2…` riêng từng mẫu, nên cần chạy thêm công cụ gom và định loại plasmid trước khi dựng G6.

Bổ sung thông tin gene kháng thuốc, biến thể và chất lượng phát hiện. Kiểm tra kỹ hai protein màng OmpK35/OmpK36. Phân biệt **có**, **không phát hiện sau kiểm tra hợp lệ** và **chưa xác định**; không coi thiếu kết quả là gene vắng mặt. Chỉ kết luận protein bị cắt cụt hoặc mất chức năng khi có bằng chứng phù hợp.

**Kết quả cần có:** bảng protein/family/biến thể, trạng thái chất lượng và dữ liệu đầu vào thống nhất cho các mô hình.

### Bước 3 — Xây mô hình và đối chứng

Mô hình đề xuất dùng thông tin protein của từng mẫu và mạng STRING, nơi cạnh biểu thị bằng chứng về liên hệ chức năng giữa protein. Chỉ số tin cậy STRING hỗ trợ xây mạng; trọng số học được không tự chứng minh tương tác vật lý hoặc quan hệ nhân quả. Mức truyền thông tin giữa hai protein được học dựa trên trạng thái của chúng trong mẫu đó.

Đối chứng là mô hình hoặc biến thể được dùng để kiểm tra một giả thuyết cụ thể. Bảng M0–M6 dưới đây là **kế hoạch đánh giá cuối**, chưa phải danh sách tất cả mô hình đã chạy. M6 biến thể v2 là bản graph đã có để làm mốc phát triển; E1–E4 và lượt hai nhánh là các phép thử thăm dò riêng, không tự thay thế toàn bộ đối chứng M0–M5.

So sánh các mô hình sau:

| Mã | Mô hình | Vai trò |
|---|---|---|
| M0 | Dự đoán từ phân bố MIC train, không dùng genome | Mốc đơn giản nhất |
| M1 | XGBoost chỉ dùng gene kháng thuốc | Mốc gene kháng thuốc |
| M2 | XGBoost dùng gene, biến thể và chất lượng | Đối chứng mạnh không dùng mạng |
| M3 | Mạng nơ-ron dùng protein, không có cạnh | Kiểm tra giá trị của các cạnh |
| M4 | Mạng STRING với trọng số cố định | Kiểm tra lợi ích của trọng số học theo mẫu |
| M5 | Giống M6, nhưng đổi ngẫu nhiên cạnh và giữ số cạnh của từng node | Kiểm tra ý nghĩa của mạng sinh học |
| M6 | Mạng STRING với trọng số học theo mẫu | Phương pháp đề xuất |

M2–M6 phải nhận cùng nguồn thông tin gene/protein để so sánh công bằng. Thử thêm M6 bỏ thông tin biến thể và M6 có trọng số cạnh không phụ thuộc mẫu để xác định thành phần nào tạo ra lợi ích.

**Phép thử bổ sung sau E1–E4 — chưa chạy:** E2 + GNN, chỉ trên protein map. Giữ cùng danh sách protein, embedding CNN, family/allele/biến thể/mask, head/pooling, loss, split, seed và ngân sách huấn luyện với E2; chỉ bật truyền tin trên các cạnh STRING của tập protein đó theo cùng backbone. So với E2 để kiểm tra GNN trên đầu vào mapped, rồi đối chiếu với E3–E4 để xem tác dụng của graph có phụ thuộc phạm vi protein hay không. Phát triển và chọn cấu hình trên train/validation; tập test thăm dò đã xem chỉ dùng để mô tả kết quả hiện có, không dùng tiếp để điều chỉnh mô hình. Xác nhận cấu hình được chọn bằng tập đánh giá độc lập sau khi khóa thiết kế.

**Bốn cải tiến (đánh số 1–4) là gì?** Đây là bốn thay đổi nối tiếp nhau trong cách chuẩn bị và xử lý dữ liệu protein. Cải tiến 1–3 tạo đầu vào và biểu diễn dùng chung; cải tiến 4 xác định cách đưa các biểu diễn đó tới dự đoán MIC. Chúng không phải tên mô hình đối chứng; các cấu hình thí nghiệm có tên riêng ở phần sau.

Sơ đồ vị trí trong pipeline:

```text
1. Inventory toàn bộ protein annotation sau QC
                │
2. Gán family / allele; STRING là thuộc tính mapping
                │
3. Encoder chung: chuỗi + family/allele + biến thể + mask
                │
                ├── Nhánh toàn bộ protein ── SetPool ──────┐
                │                                          ├── Head → μ, σ
                └── Protein map ── GNN STRING ── GraphPool ┘
                                  4
```

**Cải tiến 1 — Lấy toàn bộ protein đã được annotation sau kiểm tra chất lượng (QC).** Trước đây, nếu chỉ xét các protein được chọn theo gene kháng thuốc/yếu tố độc lực (AMR/VF) hoặc đã gửi đi đối chiếu với STRING, ta có thể bỏ sót những protein chưa từng được chọn để đối chiếu. A tạo một danh sách đầy đủ các protein từ annotation của mỗi genome sau QC, trước các bước lọc đó. Mỗi bản ghi giữ ID riêng trong isolate, trình tự amino acid, CDS tương ứng nếu có, tọa độ, nguồn và các dấu hiệu chất lượng. Protein được giữ riêng kể cả khi nhiều bản ghi map tới cùng một STRING ID; số bản ghi annotation không được diễn giải thành số bản sao plasmid. Danh sách này là đầu vào chung: nhánh tập nhận toàn bộ, còn nhánh STRING nhận phần map.

**Cải tiến 2 — Tách định danh protein khỏi mã STRING.** STRING cung cấp mạng liên hệ chức năng và mã để nối một số protein vào mạng; nó không phải hệ định danh duy nhất cho mọi protein. Gene family là nhóm các gene/protein tương đồng dùng để liên kết thông tin giữa isolate. Dùng Panaroo xây family và chọn reference từ tập train; giữ cố định hệ này khi gán protein validation/test. Protein không gán được family vẫn giữ trình tự và được đánh dấu family chưa biết. STRING ID chỉ là thuộc tính mapping để chiếu cạnh cho nhánh graph. Khi đổi split, phải xây lại family/reference từ train của split mới.

**Cải tiến 3 — Dùng cùng encoder cho protein map và không map.** Encoder là bộ mã hóa biến thông tin của từng protein thành vector học được \(h_p\). Nó kết hợp CNN đọc chuỗi amino acid theo thứ tự, family và allele đã xác thực nếu có, sự kiện biến thể so với family reference, cùng mask chất lượng. Biến thể gồm thay thế/thêm/xóa amino acid và sự kiện nucleotide trong CDS, kể cả SNP đồng nghĩa; chỉ chuỗi protein không biểu diễn được SNP đồng nghĩa. Khi thiếu reference hoặc alignment không tin cậy, mask cho biết **chưa xác định**, không coi là không có biến thể. Trạng thái family unknown không ép mọi protein về cùng một vector vì encoder vẫn nhận trình tự. CNN của lượt thử hiện tại được huấn luyện tự giám sát trên train và đóng băng, không phải ESM.

**Cải tiến 4 — Cho mọi protein đường đi trực tiếp tới dự đoán.** Sau encoder chung, nhánh tập tổng hợp \(h_p\) của tất cả protein bằng SetPool trước khi truyền tin qua graph. Nhánh STRING lấy \(h_p\) của protein map, cho GNN truyền thông tin theo cạnh STRING rồi tổng hợp bằng GraphPool; node map không có cạnh vẫn được pool. Head ghép các biểu diễn nhánh để dự đoán \(\mu\) và \(\sigma\) của phân phối log₂(MIC), tức giá trị trung tâm và độ bất định của mô hình. Nhánh tập giữ đường đi của protein kể cả khi mapping thay đổi; pooling không bảo đảm mô hình học được tín hiệu của từng protein. Trong thiết kế đầy đủ có thể ghép thêm vector AMR/VF, nhưng lượt hai nhánh hiện tại chưa có vector riêng này.

**Hai nhánh cụ thể là gì?** Đây là hai cách xử lý protein của **cùng một isolate**, cùng xuất phát từ biểu diễn do encoder chung tạo ra:

| Nhánh | Nhận protein nào? | Xử lý thế nào? | Thông tin đưa tới head |
|---|---|---|---|
| **Nhánh toàn bộ protein, còn gọi là nhánh tập** | Mọi protein trong inventory, gồm protein map và không map STRING. | Tổng hợp các vector protein bằng SetPool, trước GNN và không cần cạnh. | Thông tin tổng hợp từ các protein của mẫu, kể cả những protein chưa có mapping STRING. |
| **Nhánh STRING, còn gọi là nhánh graph** | Các protein map STRING; giữ cả protein map nhưng không có cạnh. | GNN truyền thông tin theo cạnh STRING rồi GraphPool tổng hợp các vector sau xử lý. Trong đối chứng không cạnh, các lớp vẫn xử lý từng node nhưng không truyền thông tin giữa node. | Thông tin từ tập protein map và, khi bật cạnh, từ quan hệ giữa chúng. |

Head ghép hai vector của hai nhánh để tạo **một dự đoán MIC cho isolate**, không phải hai MIC riêng. Protein map xuất hiện trong cả hai nhánh; protein không map chỉ đi qua nhánh tập. Ví dụ minh họa: nếu một mẫu có 5.000 protein, trong đó 300 protein map STRING, nhánh tập nhận 5.000 protein và nhánh STRING nhận 300 protein đó. Không chia thành một nhánh 300 protein map và một nhánh 4.700 protein không map. Các số trong ví dụ chỉ để giải thích luồng dữ liệu, không phải thống kê thực nghiệm.

Sơ đồ chi tiết có thể chỉnh sửa: [kiến trúc M6 v2, hai nhánh và E2](diagrams/baseline-m6-va-hai-nhanh.drawio). M6 v2 cũ có vector AMR/VF riêng; lượt hai nhánh đang thử **chưa** bổ sung vector đó. Khi bổ sung, phải cấp cùng nguồn AMR/VF cho các đối chứng.

**M6, E1–E4 và mô hình hai nhánh liên quan thế nào?**

M6 v2 là mô hình ban đầu. Các phép thử E1–E4 thay đổi cách mô hình nhận và xử lý protein. Mô hình hai nhánh dùng cách biểu diễn protein mới, đồng thời giữ cách truyền thông tin theo mạng STRING của M6.

| Tên | Hiểu đơn giản |
|---|---|
| **M6 v2** | Mô hình cũ: dùng các node STRING và biến thể của chúng, xử lý qua mạng rồi dự đoán MIC. Có thêm thông tin gene kháng thuốc và yếu tố độc lực (AMR/VF) riêng. |
| **E1** | Thử cách biểu diễn protein theo nhóm gene tương đồng và biến thể; chỉ dùng protein map STRING, chưa đọc chuỗi bằng CNN và chưa dùng cạnh. |
| **E2** | E1 thêm bộ đọc chuỗi protein. Kiểm tra thông tin trình tự có giúp không. |
| **E3** | E2 nhận thêm mọi protein còn lại. Kiểm tra mở rộng đầu vào có giúp không. |
| **E4** | E3 thêm truyền thông tin theo cạnh STRING, dùng lại cách tính của lớp mạng trong M6. |
| **Hai nhánh** | Một nhánh tổng hợp mọi protein ngay sau bộ mã hóa; nhánh còn lại xử lý protein map qua mạng STRING. Ghép hai kết quả để dự đoán MIC. Lượt này chưa thêm AMR/VF riêng. |

**Khác biệt chính:** E4 tổng hợp protein sau các lớp mạng. Mô hình hai nhánh có thêm một đường tổng hợp mọi protein **trước khi qua mạng**, để chúng luôn có đường tới đầu ra. Các mô hình mới được huấn luyện riêng; chúng dùng lại cách tính của lớp mạng M6, không dùng nguyên mô hình M6 đã học.

**Cách đọc ký hiệu:** “cải tiến 1–4” là bốn ý tưởng thiết kế ở phần trên: lấy toàn bộ protein, dùng nhóm gene độc lập STRING, dùng bộ mã hóa chung và tạo hai nhánh. Các chữ A–D dưới đây là bốn cách bật/tắt nhánh để kiểm tra thiết kế đó; chúng không tương ứng một-một với bốn cải tiến.

**Bốn cấu hình đối chứng của thử nghiệm hai nhánh (A–D):** mỗi cấu hình dùng cùng nguồn đặc trưng và ba seed; chỉ thay đổi việc bật nhánh và cạnh để so sánh.

| Cấu hình thí nghiệm | Nhánh toàn bộ protein | Nhánh STRING | Cạnh STRING | Câu hỏi kiểm tra |
|---|---|---|---|---|
| **A** — chỉ nhánh tập | Bật | Tắt | Không dùng | Chỉ tổng hợp toàn bộ protein dự đoán thế nào? |
| **B** — chỉ nhánh STRING | Tắt | Bật | Bật | Chỉ dùng graph protein map dự đoán thế nào? |
| **C** — hai nhánh, không cạnh | Bật | Bật | Tắt | Hai nhánh hoạt động thế nào khi không truyền tin qua cạnh? |
| **D** — hai nhánh, có cạnh | Bật | Bật | Bật | Thêm truyền tin STRING vào cấu hình hai nhánh có ích không? |

So sánh **C với D** để kiểm tra tác dụng của cạnh: hai cấu hình giữ cùng kiến trúc và tham số, chỉ khác bật truyền tin. Kết quả còn chịu biến thiên seed và chọn checkpoint. Split và validation là thăm dò, chưa giữ riêng lineage; không dùng lại test thăm dò để điều chỉnh. Xem [hướng dẫn và đầu ra](../mic_gnn/shared_encoder/README.md#thử-nghiệm-hai-nhánh-song-song).

**Thông số triển khai ban đầu:**

- Encoder tạo vector 64 chiều cho mỗi protein. CNN cố định, tức không cập nhật trọng số CNN khi học MIC.
- Pooling (gộp nhiều vector protein thành một vector của mẫu) lấy trung bình (mean), giá trị lớn nhất theo từng chiều (max) và log số protein.
- Nhánh STRING có hai lớp truyền tin: gate học mức cho phép thông tin qua mỗi cạnh, residual giữ thêm biểu diễn đầu vào của lớp.
- Dropout 0,2 tạm bỏ ngẫu nhiên một phần giá trị khi huấn luyện để giảm phụ thuộc vào một số đặc trưng.
- Mỗi nhánh được chiếu về vector 64 chiều và chuẩn hóa bằng LayerNorm trước khi ghép vào head. Mẫu không có protein map dùng vector rỗng học được và mask thiếu.
- Hàm sai số vẫn xét đúng các cận đo MIC; không coi độ bất định dự đoán là đã được hiệu chuẩn chỉ vì mô hình xuất ra sigma.
- OmpK35/OmpK36 đi theo quy tắc protein chung; vẫn cần kiểm tra trạng thái không phát hiện, phân mảnh hoặc thiếu annotation.

<!-- DUAL_VALIDATION_START -->
**Kết quả validation hai nhánh:** trung bình ba seed 42–44, trên cùng 164 mẫu có nhãn; chỉ có 13 mẫu exact. Kết quả thăm dò, chưa kiểm chứng trên lineage mới.

| Cấu hình | NLL ↓ | MAE exact log₂ ↓ | EA exact ↑ |
|---|---:|---:|---:|
| A | 0.5440 | 2.038 | 35.9% |
| B | 0.8696 | 6.979 | 5.1% |
| C | 0.6788 | 2.590 | 25.6% |
| D | 0.7235 | 2.822 | 30.8% |

A: nhánh tập; B: nhánh STRING; C: hai nhánh không cạnh; D: hai nhánh có cạnh. So sánh C–D chịu biến thiên seed và chọn checkpoint. NLL gồm nhãn exact/censored; MAE/EA exact có số mẫu nhỏ. Xem [báo cáo và kiểm tra cohort](../mic_gnn/shared_encoder/runs/dual_exploratory_seed42/REPORT.md).
<!-- DUAL_VALIDATION_END -->

**Kết luận trên validation thăm dò:** cấu hình **A** có NLL thấp nhất (**0,5440**) trong bốn cấu hình. A chỉ dùng nhánh tập để tổng hợp toàn bộ protein; không dùng cạnh STRING hay truyền tin qua đồ thị trong dự đoán. So C với D, bật cạnh làm NLL trung bình tăng từ **0,6788 lên 0,7235**; kết quả này chưa chứng minh mọi cách dùng đồ thị đều kém hiệu quả. MAE và EA chỉ dựa trên **13 mẫu MIC exact**, nên chưa thể xếp hạng chắc chắn theo hai chỉ số đó. Lượt hai nhánh chưa được đánh giá trên test; split hiện tại chưa giữ riêng dòng và validation đã được dùng để chọn checkpoint. Cần khóa cấu hình rồi đánh giá trên tập độc lập, ưu tiên giữ riêng dòng.

**Chẩn đoán vì sao nhánh STRING chưa giúp (08/11/2026).** Phân tích dữ liệu đầu vào và checkpoint của lượt hai nhánh cho thấy đồ thị STRING hiện tại chưa thể trả lời câu hỏi “mạng có ích không”, vì ba lý do đã đo được:

| Quan sát | Số liệu | Hệ quả |
|---|---|---|
| Nhánh STRING nhận rất ít protein | Trung vị 65 protein map trên khoảng 5.157 protein mỗi mẫu (1,2%); 93 family, chủ yếu yếu tố độc lực (ent, fim, mrk, tss) | Phần lớn protein, kể cả những protein biến động giữa các chủng, không có node |
| Gene quyết định kháng carbapenem không nằm trong nhánh STRING | Mọi bản ghi blaKPC (454), blaNDM-1 (7), blaOXA-48 (3) đều ở trạng thái `selected_unmapped`; OmpK36 chỉ map 350/1.312 | Nhánh B không phân biệt được mẫu có và không có carbapenemase (μ validation cùng khoảng −7 đến −8 ở hai nhóm), trong khi cấu hình A phân biệt được (khoảng +2 so với −8) |
| Cạnh gần như giống nhau ở mọi mẫu | 402 cặp family có cạnh; khoảng 46% có mặt ở ít nhất 90% mẫu | Cạnh gần như không mang thông tin riêng của từng isolate. Tắt cạnh của D lúc suy luận chỉ đổi NLL validation dưới 0,04 (seed 43 còn giảm từ 0,716 xuống 0,675) |

Carbapenemase gần như quyết định nhãn trên dữ liệu này: trong train, 296/306 mẫu nhãn cận dưới `>` có KPC/NDM/OXA-48, còn 656/684 mẫu nhãn cận trên `≤` không có. Do đó A → C (thêm nhánh STRING nhưng chưa bật cạnh) tăng NLL 0,544 → 0,679 nhiều hơn C → D (bật cạnh, 0,679 → 0,724, nằm trong độ lệch chuẩn giữa các seed của C là 0,105). Giả thuyết phù hợp nhất là nhánh STRING thêm tham số và nhiễu mà không thêm thông tin về cơ chế kháng; hai nhánh học chung cũng có thể cạnh tranh nhau. Đây là chẩn đoán trên 164 mẫu validation chưa giữ riêng dòng, chưa phải kết luận; “STRING không có ích” chưa được chứng minh, chỉ có “STRING ở dạng hiện tại không thể có ích”.

**Các loại đồ thị bổ sung để kiểm tra lại câu hỏi “mạng có ích không”.** Một đồ thị chỉ có thể giúp khi (i) có node cho gene quyết định kháng thuốc, (ii) cạnh khác nhau giữa các isolate và (iii) mang tín hiệu mà nhánh tập chưa có. Mọi loại dưới đây dùng lại encoder chung, nhánh tập và đầu ra \(\mu,\sigma\) của thiết kế hai nhánh; chỉ thay nhánh STRING bằng nhánh graph khác để so sánh công bằng. Thứ tự là **hiệu quả dự kiến**, được ước đoán từ sinh học và dữ liệu hiện có, chưa phải kết quả thực nghiệm:

| Hạng | Đồ thị | Node và cạnh | Dữ liệu cần | Hiệu quả dự kiến | Trạng thái |
|---|---|---|---|---|---|
| G1 | **Bối cảnh gene trong từng isolate** | Node là protein; cạnh nối các gene kề nhau trên cùng contig, kèm khoảng cách, strand tương đối và cờ bối cảnh bị cắt ở mép contig. **v2:** chỉ giữ gene trong bán kính 5 gene quanh gene AMR và gene di động (trung vị 566 node, 2.736 cạnh), node có cờ lớp AMRFinder và cờ MGE | Contig, tọa độ, strand trong inventory; AMRFinder liên kết CDS | Cao (dự kiến): thấy được transposon quanh blaKPC và gene IS gần ompK35/36, mà nhánh tập không thấy | **v1** (meropenem, 11/11): không có bằng chứng giúp ích. **v2** (20 thuốc, 11/11, macro NLL validation): cạnh thật 0,711 so với không cạnh 0,671, xáo trộn 0,660, chỉ nhánh tập 0,669; tệ hơn chủ yếu ở carbapenem; nguyên nhân đã đo: làm mịn quá mức (cosine gene kề nhau 0,39 → 0,75–0,91). **Sửa ego/neighbor (`gate1`, `gate2ir`, 12/11): xong 18 lượt**: cổng giảm hẳn tác hại (macro NLL 0,655–0,666 so với 0,711 của bản cũ; cosine 0,50–0,55) nhưng cạnh thật vẫn không tốt hơn không cạnh (0,639–0,653), **chưa có bằng chứng cạnh giúp ích**; chờ phân tích theo cơ chế. Chi tiết: mục "Kết quả đa thuốc đầu tiên" và "Sửa G1 theo ego/neighbor separation" bên dưới |
| G2 | **Pangenome Panaroo chiếu xuống từng isolate** | Node là family; cạnh lấy từ `final_graph.gml` của train, giữ các cạnh thật sự có trong isolate | Kết quả Panaroo (đã có cho split thăm dò) | Cao đến trung bình: định danh node chung giữa các isolate, thấy biến thể cấu trúc | Chưa làm; phải xây lại theo train của split cuối |
| G3 | **Đồ thị tri thức cơ chế kháng** | Node là nhóm gene có vai trò đã biết (β-lactamase, porin, bơm đẩy, bộ điều hòa); cạnh theo tri thức cơ chế | CARD/AMRFinder (đã có); cạnh điều hòa phải tổng hợp từ tài liệu | Trung bình: nhỏ, hợp với số mẫu ít, dễ diễn giải | Chưa làm |
| G4 | **Đa quan hệ: STRING mở rộng + bối cảnh** | Map toàn bộ inventory vào STRING; GNN nhiều loại cạnh | BLASTp toàn inventory vào STRING | Trung bình: giữ câu hỏi gốc về STRING nhưng sửa độ phủ | Chưa làm |
| G5 | **Đồng chọn lọc hiệu chỉnh theo dòng** | Cạnh giữa family đồng hiện nhiều hơn mức giải thích bởi ST | Ma trận family × isolate, MLST | Trung bình đến thấp; dễ phản ánh phả hệ nếu hiệu chỉnh không tốt | Chưa làm |
| G6 | **Plasmid/replicon** | Gom contig thành plasmid, gán loại replicon; cạnh cùng plasmid | Chưa có: cần chạy thêm công cụ gom/định loại plasmid | Tiềm năng cao nhưng phụ thuộc chất lượng gom từ assembly đọc ngắn | Chưa làm |
| G7 | **Đồ thị giữa các isolate** (giống genome) | Node là isolate; cạnh theo khoảng cách Mash/MLST | Mash, MLST (đã có) | Tốt trên split ngẫu nhiên, **kém trên dòng chưa gặp** | Chỉ dùng làm đối chiếu rủi ro rò rỉ dòng |

Mọi đồ thị phải chỉ được xây (chọn cạnh, tính tần suất) từ train, rồi áp dụng cho validation/test; đồ thị giữa các isolate (G7) và đồng chọn lọc (G5) đặc biệt dễ làm rò thông tin dòng. Assembly hiện phân mảnh (trung vị 108 contig mỗi genome, N50 trung vị khoảng 146 kb), nên gene trên plasmid hay nằm trên contig ngắn; với G1 phải coi “thiếu láng giềng vì sát mép contig” khác với “không có láng giềng”.

**Đồ thị bối cảnh gene G1 — thiết kế.** Mỗi isolate là một đồ thị riêng, dựng chỉ từ vị trí gene trên contig:

- **Node:** mọi protein của isolate.
- **Cạnh:** nối hai protein trên cùng contig nếu thứ tự theo tọa độ cách nhau không quá \(k=3\) mỗi phía. Mỗi cặp kề nhau có hai cạnh có hướng, một cạnh mỗi chiều.
- **Đặc trưng cạnh:** khoảng cách thứ tự gene, khoảng cách nucleotide, cùng hay ngược strand (chiều đọc của gene trên DNA), và nguồn nằm trước hay sau đích theo tọa độ.
- **Đặc trưng node:** số láng giềng còn có ở mỗi bên (tối đa \(k\), chia cho \(k\)). Gene sát mép contig, nơi assembly bị đứt, nhờ đó được phân biệt với gene thật sự đứng riêng.
- **Độc lập với nhãn và split:** không dùng STRING ID, family, allele hay nhãn để chọn cạnh. Trung vị khoảng 29.900 cạnh có hướng mỗi isolate.

Mã, mô tả và kết quả tại [mic_gnn/context_graph/](../mic_gnn/context_graph/README.md).

**Kết quả mô tả láng giềng (G1).** Trên 1.306 isolate train/validation: bản ghi carbapenemase (464, mỗi isolate một) có phần tử di động (`tnp`, `tnpA`, `istB`) trong cửa sổ láng giềng ở 99,4% trường hợp và có bối cảnh đầy đủ hai phía ở 90,1%; chỉ có 40 dạng láng giềng khác nhau, trong đó hai dạng chính (239 và 143 bản ghi) là cùng một cấu trúc `tnpA – tnp – istB – tnp – tnp – DUF305` theo hai chiều ngược nhau. Họ OmpK35 và OmpK36 nằm trong bối cảnh nhiễm sắc thể bảo tồn (0,1% có phần tử di động). Do đó ở mức gene, bối cảnh quanh KPC gần như hằng định giữa các chủng; sự khác biệt giữa các biến thể transposon ở vùng không mã hóa (ví dụ promoter) không nằm trong đồ thị này.

**Kết quả validation G1.** Bốn cấu hình dưới đây dùng cùng encoder, nhánh tập, head, loss, ngân sách (lr 0,001, batch 16, tối đa 120 epoch, patience 20) và ba seed 42–44. Chúng chỉ khác nhau ở nhánh thứ hai, chạy trên **toàn bộ** protein của isolate:

| Cấu hình | Nhánh thứ hai | Kiểm tra điều gì |
|---|---|---|
| **Chỉ nhánh tập** (`set_only`) | Không có | Mốc so sánh |
| **Không cạnh** (`no_edges`) | Có, nhưng mỗi gene được xử lý riêng, không truyền tin | Chỉ thêm tham số thì có giúp không |
| **Cạnh xáo trộn** (`shuffled`) | Có cạnh, nhưng danh tính gene bị hoán vị ngẫu nhiên trong từng isolate (giữ cấu trúc và bậc) | Cấu trúc đồ thị tự nó có giúp không khi láng giềng bị sai |
| **Cạnh thật** (`real`) | Có cạnh bối cảnh gene thật | Bối cảnh gene thật có ích không |

Kết luận về tác dụng của bối cảnh chỉ lấy từ so sánh **cạnh thật** với **không cạnh** và **cạnh xáo trộn**, không phải với chỉ nhánh tập. Trung bình ba seed trên cùng 164 mẫu validation (13 exact), split chưa giữ riêng dòng, chưa đánh giá trên test:

| Cấu hình | NLL ↓ | NLL nhóm có carbapenemase (38 mẫu) | NLL nhóm không có (126 mẫu) | MAE exact log₂ ↓ | EA exact ↑ |
|---|---:|---:|---:|---:|---:|
| Chỉ nhánh tập | 0,531 ± 0,095 | 1,560 | 0,220 | 1,344 | 41,0% |
| Không cạnh | 0,562 ± 0,077 | 1,791 | 0,191 | 2,071 | 33,3% |
| Cạnh xáo trộn | 0,532 ± 0,101 | 1,675 | 0,187 | 1,495 | 51,3% |
| **Cạnh thật** | **0,528 ± 0,070** | 1,652 | 0,189 | 1,597 | 46,2% |

(± là độ lệch chuẩn giữa ba seed; số liệu đầy đủ tại [analysis.md](../mic_gnn/context_graph/runs/g1_k3_seed42/analysis.md).) **Chưa có bằng chứng bối cảnh gene thật có ích.** Cạnh thật chỉ tốt hơn không cạnh (0,528 so với 0,562); so với chỉ nhánh tập (0,531) và cạnh xáo trộn (0,532) thì gần như bằng nhau, chênh lệch nhỏ hơn nhiều so với độ lệch giữa các seed (0,07–0,10), và cạnh thật chỉ tốt hơn chỉ nhánh tập ở một trong ba seed (43). Cạnh xáo trộn ngang cạnh thật nghĩa là đổi láng giềng sang gene khác không làm kết quả xấu đi. Trong nhóm có carbapenemase, nơi mô hình sai nhiều nhất, cạnh thật (1,652) không tốt hơn chỉ nhánh tập (1,560). Epoch tốt nhất rất sớm (3–12), cho thấy mô hình khớp nhanh trên 1.137 mẫu train. MAE và EA dựa trên 13 mẫu exact nên không dùng để xếp hạng.

**So sánh với đồ thị STRING.** Hai bảng đến từ hai lượt chạy riêng (mã khác nhau, cùng dữ liệu, split, loss và ba seed). Với mỗi đồ thị, “thêm nhánh” nghĩa là thêm nhánh đồ thị vào mốc chỉ nhánh tập:

| NLL validation | Mốc chỉ nhánh tập | Thêm nhánh, không cạnh | Thêm nhánh, có cạnh thật | Chênh so với mốc (có cạnh thật) |
|---|---:|---:|---:|---:|
| STRING (khoảng 65 protein map mỗi mẫu): A, C, D | 0,544 | 0,679 (C) | 0,724 (D) | **+0,180** |
| G1 (toàn bộ protein): chỉ nhánh tập, không cạnh, cạnh thật | 0,531 | 0,562 | 0,528 | **−0,003** |

NLL nhóm có carbapenemase (trung bình ba seed): STRING A 1,75, B 2,80, C 1,87, D 2,18; G1 chỉ nhánh tập 1,56, không cạnh 1,79, cạnh xáo trộn 1,68, cạnh thật 1,65.

Cách đọc: (i) thêm nhánh STRING làm kết quả xấu đi rõ so với mốc (+0,135 khi chưa có cạnh, +0,180 khi có cạnh), còn thêm nhánh G1 thì không (+0,031 khi bỏ cạnh, −0,003 khi có cạnh thật); (ii) ở cả hai đồ thị, cạnh thật không hơn rõ ràng đối chứng không cạnh hoặc cạnh xáo trộn trong biên độ giữa các seed, nên chưa có bằng chứng truyền thông tin qua cạnh giúp ích; (iii) mốc chỉ nhánh tập của hai lượt chạy lệch nhau 0,013 (0,544 so với 0,531) và 0,19 ở nhóm carbapenemase dù cấu hình gần như giống hệt, nên chênh lệch tuyệt đối giữa hai lượt cần đọc trong biên độ đó. **Không nên kết luận G1 tốt hơn STRING nhờ bối cảnh gene**, vì hai nhánh khác nhau cả ở độ phủ protein (65 so với toàn bộ) lẫn loại cạnh. Điều có thể nói: nhánh đồ thị phủ toàn bộ protein, trong đó có carbapenemase, không làm kết quả xấu đi như nhánh chỉ có protein map STRING; điều này phù hợp với chẩn đoán độ phủ ở trên nhưng chưa được kiểm tra riêng (ví dụ STRING mở rộng ra toàn bộ protein, tức G4). Việc làm tiếp: G2 và G6, và đánh giá lại tất cả trên split giữ riêng dòng.

**Phạm vi của các kết quả trên:** chẩn đoán STRING và G1 là trên meropenem, nơi một yếu tố (carbapenemase) gần như quyết định nhãn và bối cảnh quanh KPC gần như hằng định. Kết luận “chưa có bằng chứng đồ thị có ích” **không tự áp dụng cho thuốc khác** và phải được kiểm tra lại trên thiết kế đa thuốc.

#### Mở rộng mô hình sang 20 kháng sinh

Giữ nguyên encoder chung, nhánh tập, các nhánh đồ thị và loss có xét cận; chỉ đổi đầu ra và cách tổng hợp loss:

- **Đơn vị học:** mỗi isolate đi qua encoder và các nhánh **một lần**, tạo vector \(z_i\). Head đa đầu ra trả \((\mu_{i,d}, \sigma_{i,d})\) cho cả 20 thuốc \(d\); loss chỉ tính trên các cặp có nhãn (mask cặp thiếu, không tạo nhãn giả). Phương án thay thế: ghép embedding thuốc vào head; chọn một phương án trên validation rồi khóa.
- **Khởi tạo:** bias \(\mu\) của từng thuốc bằng trung bình log₂ MIC exact train của thuốc đó, như hiện làm cho meropenem.
- **Loss:** trung bình NLL theo cặp trong từng thuốc, rồi trung bình đều trên các thuốc ([đặc tả MIC, mục 6](DAC_TA_DU_DOAN_MIC.md#6-loss-mic-dự-kiến)), để thuốc nhiều cặp không lấn át. Chọn checkpoint bằng macro NLL validation theo thuốc.
- **Pooling theo thuốc (thử sau mốc):** mean/max pooling hiện tạo một vector chung cho mọi thuốc, nên tín hiệu của vài gene liên quan một thuốc bị pha loãng trong khoảng 5.000 protein. Thử attention pooling với một truy vấn học được cho mỗi thuốc hoặc nhóm thuốc, so với mean/max trên cùng ngân sách.
- **Đối chứng học chung:** với một số thuốc đại diện, chạy mô hình riêng cho từng thuốc cùng kiến trúc để xem học chung có giúp không ([đặc tả MIC, mục 1](DAC_TA_DU_DOAN_MIC.md#1-câu-hỏi-nghiên-cứu-và-đơn-vị-dữ-liệu)).
- **Mọi đối chứng M0–M6 và A–D, G1–G7** phải chuyển sang cùng bộ cặp nhãn; M0 là phân bố MIC train **theo từng thuốc**; M1/M2 (XGBoost) huấn luyện một mô hình mỗi thuốc hoặc thêm one-hot thuốc, cùng nguồn đặc trưng.

**Thứ tự chạy lại:** (1) chỉ nhánh tập đa thuốc làm mốc mới (đã có: `meanmax_set`); (2) G1 với bốn cấu hình như trên (đã có bản G1 v2); (3) A–D STRING; (4) các đồ thị G2/G6. Không so trực tiếp NLL đa thuốc với NLL meropenem cũ.

**Nhóm thuốc và cơ chế để phân tích đồ thị.** Lợi ích của đồ thị bối cảnh có thể khác nhau theo cơ chế; đây là giả thuyết từ sinh học, chưa kiểm chứng trên dữ liệu này:

| Nhóm thuốc | Thuốc trong dữ liệu | Cơ chế chính ở *K. pneumoniae* | G1 (bối cảnh gene) có thể thấy? |
|---|---|---|---|
| Carbapenem | Meropenem, imipenem | Carbapenemase (KPC/NDM/OXA-48), porin OmpK35/36 | Hạn chế: bối cảnh KPC gần như hằng định; khác biệt nằm ở promoter/số bản sao |
| Cephalosporin, monobactam, penicillin + ức chế | Cefazolin, cefuroxime, ceftriaxone, ceftazidime, cefepime, cefoxitin, aztreonam, ampicillin(/sulbactam), piperacillin/tazobactam | ESBL (CTX-M thường sau ISEcp1), AmpC trên plasmid, SHV nội tại | Có thể: IS cung cấp promoter, gene gần nhau trên plasmid |
| Aminoglycoside | Amikacin, gentamicin, tobramycin | Enzyme biến đổi (aac, aph, ant) trong cassette integron; 16S methylase (armA, rmt) | Có thể: thứ tự cassette so với promoter Pc |
| Fluoroquinolone | Ciprofloxacin, levofloxacin | Đột biến gyrA/parC (nhiễm sắc thể), qnr, aac(6')-Ib-cr | Phần đột biến điểm: không (thuộc đặc trưng biến thể); qnr: có thể |
| Khác | Tetracycline, trimethoprim/sulfamethoxazole, nitrofurantoin | tet(A/D), dfrA/sul1 trong integron, oqxAB, ramR/nfsA | dfrA/sul1: có thể; đột biến điều hòa: không |

Báo kết quả theo từng thuốc, theo nhóm trên và theo có/không gene cơ chế chính của nhóm (thay cho phân tầng chỉ theo carbapenemase).

**Kết quả cần có:** code, cấu hình và mô hình đã lưu cho từng phương án. Các so sánh lần lượt tách tác dụng của thông tin biến thể, cạnh sinh học, trọng số học theo mẫu và học chung nhiều thuốc, thay vì thay nhiều thành phần rồi quy cải thiện cho một yếu tố.

#### Kết quả đa thuốc đầu tiên (G1 v2, 11/11/2026)

Mã và cách chạy: [mic_gnn/multidrug/](../mic_gnn/multidrug/README.md); báo cáo đầy đủ: `mic_gnn/multidrug/runs/g1v2_all20_species_qc/analysis.md`. Một mô hình cho cả 20 thuốc, loss có xét cận và trung bình theo thuốc, chọn checkpoint bằng macro NLL validation; split tránh mẫu gần trùng (`exploratory_species_qc_seed42`), 1.142 isolate train, 164 validation (3.161 cặp), 3 seed, **chỉ validation, test chưa đọc**.

**Thay đổi so với G1 v1:** (i) G1 chỉ giữ gene trong bán kính 5 gene quanh gene AMR (AMRFinder) và gene phần tử di động, trung vị 566 node và 2.736 cạnh (trước ~5.157 protein, ~30.000 cạnh); (ii) node thêm cờ lớp AMRFinder, phân lớp carbapenem/cephalosporin và cờ MGE (integrase, IS/transposase, recombinase, tiếp hợp); (iii) mỗi thuốc có truy vấn attention riêng thay cho mean/max chung; (iv) biểu diễn thuốc: one-hot theo thuốc, one-hot theo nhóm, fingerprint Morgan từ SMILES PubChem.

| Cấu hình | macro NLL ↓ (3 seed) |
|---|---:|
| M0: phân bố MIC train theo thuốc | 0,844 |
| mean/max, chỉ nhánh tập | 0,673 ± 0,018 |
| attention, chỉ nhánh tập | 0,669 ± 0,032 |
| attention, G1 không cạnh | 0,671 ± 0,028 |
| attention, G1 cạnh xáo trộn | 0,660 ± 0,013 |
| attention, G1 cạnh thật | 0,711 ± 0,017 |
| mean/max, G1 cạnh thật | 0,683 ± 0,018 |
| attention, G1 cạnh thật, thuốc one-hot theo nhóm | 0,855 ± 0,019 |
| attention, G1 cạnh thật, thuốc là fingerprint | **0,655 ± 0,036** |

Kết luận (thăm dò): (1) cạnh thật không giúp mà còn tệ hơn không cạnh (+0,039) và cạnh xáo trộn (+0,051), chủ yếu ở carbapenem (khoảng 75% mức tệ đi ròng) và cefoxitin, amikacin; một số thuốc lại tốt hơn (tobramycin, ciprofloxacin, aztreonam, gentamicin), chưa phân tích; (2) attention theo thuốc ngang mean/max (−0,004, đổi dấu giữa seed); (3) fingerprint tốt hơn one-hot theo thuốc (−0,055, cả 3 seed), one-hot theo nhóm kém hẳn (+0,144) vì không phân biệt thuốc cùng nhóm. Sai khác dưới ~0,04 nằm trong biến thiên seed; validation nhỏ và đã dùng để dừng sớm.

**Chẩn đoán cạnh thật làm tệ hơn** (`diagnose_g1.py`): hai lớp truyền tin làm cosine giữa hai gene kề nhau tăng từ ~0,39 lên 0,75–0,91 (không cạnh: 0,28–0,35), tức làm mịn quá mức; vì thiết kế thay vector gốc của gene bằng vector sau truyền tin, attention không còn thấy gene riêng (ví dụ attention của meropenem trên node KPC giảm từ 0,067 ở chỉ nhánh tập về 0,000 ở cạnh thật). Train NLL của cạnh thật không thấp hơn, nên là mất thông tin chứ không chỉ khớp quá. Hướng thử tiếp: giữ vector gốc và thêm bối cảnh qua kênh riêng (ego/neighbor separation), 1 lớp thay vì 2, train hai giai đoạn; phân tầng theo gene cơ chế của từng nhóm thuốc.

**Sửa G1 theo ego/neighbor separation (12/11/2026, đã chạy xong 18 lượt).** Hai thay đổi nhỏ nhất đánh vào cơ chế vừa đo, cùng ngân sách và cùng split với bảng trên (thuốc one-hot, attention theo thuốc, 3 seed). Đây là một phần ưu tiên 1 trong [Idea từ lĩnh vực khác](../Idea%20từ%20lĩnh%20vực%20khác.md) (mục 2, H2GCN/JK).

| Cấu hình | Thiết kế |
|---|---|
| `gate1_*` | Giữ vector gốc \(h\) của gene, thêm bối cảnh qua kênh riêng: \(u = h + \sigma(W[h \| c])\odot \mathrm{proj}(c)\), trong đó \(c\) là đầu ra của **1 lớp** truyền tin. Cổng khởi tạo gần đóng (≈0,11), nên mô hình bắt đầu như chỉ nhánh tập. |
| `gate2ir_*` | Như trên nhưng 2 lớp truyền tin kèm initial residual kiểu GCNII (\(c \leftarrow 0{,}8\,c + 0{,}2\,c_0\) sau mỗi lớp). |

Mỗi biến thể chạy đủ ba chế độ: cạnh thật (`real`), không cạnh (`noedges`), cạnh xáo trộn (`shuffled`), tức 6 cấu hình × 3 seed. Theo dõi thêm cosine giữa gene kề nhau trước/sau bối cảnh và độ mở cổng (ghi trong `results.json`, `analysis.md`). Chưa làm: nối đầu ra mọi lớp (JK), ghép \([h \| \text{láng giềng}]\) của H2GCN gốc, láng giềng bậc cao.

**Kết quả** (macro NLL validation, trung bình 3 seed; báo cáo đầy đủ `runs/g1v2_all20_species_qc/bootstrap_gated.txt`):

| Biến thể | cạnh thật | cạnh xáo trộn | không cạnh |
|---|---:|---:|---:|
| `gate1` (1 lớp) | 0,666 ± 0,007 | 0,684 ± 0,018 | 0,653 ± 0,030 |
| `gate2ir` (2 lớp + initial residual) | 0,655 ± 0,013 | 0,651 ± 0,025 | **0,639 ± 0,032** |

Mốc cùng bảng: `attn_set` 0,669, `attn_noedges` 0,671, `attn_real` (thay thế vector gốc) 0,711.

1. **Giữ vector gốc sửa được phần lớn thiệt hại.** Cosine giữa gene kề nhau sau bối cảnh còn 0,50–0,55 ở `real` (so với 0,75–0,91 ở bản thay thế); cổng mở trung bình 0,31–0,38. Carbapenem không còn bị hại nặng ở `gate2ir_real` (so với `attn_noedges`: +0,009, CI −0,046 đến 0,064; trước đó +0,261). `gate1_real` vẫn hại carbapenem (+0,170, CI 0,117–0,228, chủ yếu do seed 44).
2. **Nhưng cạnh thật vẫn không có ích ròng.** So với cùng biến thể không cạnh: `gate2ir_real` − `gate2ir_noedges` = +0,015 (CI −0,002 đến 0,034), `gate1_real` − `gate1_noedges` = +0,013. Hai biến thể `real` và `shuffled` ngang nhau. Vì vậy hướng truyền tin trên G1 không được ủng hộ; không nên đầu tư thêm (JK, H2GCN gốc) ở dạng này.
3. **Cải thiện nhỏ nhưng có đến từ cấu trúc cổng chứ không từ cạnh:** `gate2ir_noedges` − `attn_noedges` = −0,032 (CI −0,047 đến −0,016), nhưng seed 44 ngược dấu (+0,020), nên coi là chưa chắc.
4. **Theo nhóm thuốc:** aminoglycoside tốt hơn nhất quán ở mọi biến thể gated, kể cả không cạnh (−0,08 đến −0,09; seed 44 ngược dấu); nhóm "khác" cũng tốt hơn. Khoảng tin cậy ở đây chỉ gồm nhiễu do lấy mẫu isolate, không gồm nhiễu seed.

**Đồ thị trên 20 thuốc kiểu ML-GCN (12/11/2026, đã chuẩn bị, xếp hàng chạy sau lượt gated).** Ý từ phân loại ảnh đa nhãn (mục 5 của [Idea từ lĩnh vực khác](../Idea%20từ%20lĩnh%20vực%20khác.md)), nhắm vấn đề học chung 20 thuốc có lợi khác nhau theo thuốc. Đây là đồ thị **giữa các thuốc** (20 node, giống nhau ở mọi isolate), không phải đồ thị gene G1. Phía genome dùng nhánh tập, không có G1, để hiệu ứng chỉ đến từ phía thuốc. Vector thuốc \(e\) đi qua GCN 2 lớp có residual, \(e \leftarrow e + \mathrm{GCN}(A, e)\), rồi mới làm truy vấn attention và đầu vào head, nên mỗi thuốc vẫn giữ danh tính riêng. Mã: `mic_gnn/multidrug/drug_graph.py` và `DrugGCN` trong `model.py`.

| Cấu hình | Biểu diễn thuốc | Đồ thị thuốc | Vai trò |
|---|---|---|---|
| `attn_set_mol` | fingerprint | không | mốc còn thiếu (trước đây chỉ có `attn_real_mol`) |
| `attn_set_molid` | fingerprint + one-hot danh tính | không | mốc trực tiếp của ML-GCN |
| `mlgcn_class` | như trên | theo nhóm thuốc | ý chính |
| `mlgcn_shuffled` | như trên | cùng đồ thị, hoán vị tên thuốc | đối chứng |
| `mlgcn_learned` | như trên | học được (softmax trên tích vector thuốc, kiểu A-GCN) | không cần tri thức chuyên gia |

Đồ thị theo nhóm được dựng sẵn, không tinh chỉnh: trọng số 1 giữa hai thuốc cùng nhóm (nhóm "khác" không nối với nhau vì không đồng nhất), 0,5 giữa các nhóm β-lactam, có self-loop. Không dùng đồng kháng tính từ train vì ST258 làm tương quan này phản ánh dòng nhiều hơn cơ chế. Đối chứng hoán vị còn yếu: 14/20 thuốc là β-lactam nên khối cạnh β-lactam dày, và đồ thị hoán vị vẫn trùng 52/140 cạnh với đồ thị thật. Nếu `class` và `shuffled` gần nhau thì không kết luận được nhiều.

Khác ML-GCN gốc (Chen và cộng sự, CVPR 2019): bản gốc dùng đồ thị đồng xuất hiện nhãn từ train và đầu ra GCN là bộ phân loại; ở đây đồ thị dựng theo nhóm thuốc và đầu ra là vector thuốc. Nên gọi là "lấy cảm hứng từ ML-GCN". ML-GCN và A-GCN chưa kiểm tra bài gốc, cần đọc trước khi trích.

**Công cụ đánh giá mới: paired bootstrap** (`mic_gnn/multidrug/paired_bootstrap.py`, không cần train lại). Lấy mẫu lại isolate validation, so hai cấu hình trên cùng isolate, trung bình hiệu macro NLL qua các seed chung, báo khoảng tin cậy 95% toàn bộ và theo nhóm thuốc. Chạy thử trên kết quả G1 v2: cạnh thật kiểu thay thế so với không cạnh +0,039 (CI 0,023–0,056); riêng carbapenem +0,261 (0,161–0,366); aminoglycoside −0,041 (−0,069 đến −0,011). Khoảng tin cậy chỉ phản ánh nhiễu do lấy mẫu isolate, **không gồm nhiễu do seed**; chỉ tin một cải thiện khi cả 3 seed cùng dấu. Chưa phải bootstrap theo nhóm/dòng như bước 4 yêu cầu (đơn vị lấy mẫu hiện là isolate, trong split tránh gần trùng).

Lịch: `mic_gnn/multidrug/runs/mlgcn_species_qc/launch.sh` (đã chạy xong 04:56 ngày 12/11, không lỗi). Đã kiểm tra bằng test đơn vị và chạy thử 1 epoch trên CPU.

**Kết quả** (macro NLL validation, 3 seed; báo cáo `runs/mlgcn_species_qc/bootstrap.txt`):

| Cấu hình | macro NLL |
|---|---:|
| `attn_set` (one-hot; mốc cũ) | 0,669 ± 0,032 |
| `attn_set_mol` | 0,762 ± 0,018 |
| `attn_set_molid` | 0,723 ± 0,070 |
| `mlgcn_class` | 0,709 ± 0,047 |
| `mlgcn_shuffled` | 0,705 ± 0,035 |
| `mlgcn_learned` | 0,722 ± 0,029 |

1. **ML-GCN không cho thấy lợi ích.** `mlgcn_class` − `attn_set_molid` = −0,014 (CI −0,035 đến 0,007), seed 44 ngược dấu. `mlgcn_class` − `mlgcn_shuffled` = +0,004 (CI −0,015 đến 0,023): đồ thị thuốc đúng không hơn đồ thị gán sai thuốc, nên cải thiện nhỏ nếu có không đến từ cấu trúc nhóm thuốc. `mlgcn_learned` ngang `molid` (−0,001).
2. **Theo nhóm:** đồ thị thật tốt hơn hoán vị ở carbapenem (−0,088), penicillin (−0,038), aminoglycoside (−0,068), nhóm "khác" (−0,086) nhưng tệ hơn ở cephalosporin (+0,106), monobactam (+0,115), fluoroquinolone (+0,042); cộng lại triệt tiêu. Đối chứng hoán vị trùng 52/140 cạnh nên cũng không sạch hoàn toàn.
3. **Phát hiện ở mốc: fingerprint tệ hơn one-hot trong nhánh tập.** `attn_set_mol` − `attn_set` = +0,093 (CI 0,075–0,110) và `attn_set_molid` − `attn_set` = +0,054 (CI 0,038–0,069), tệ hơn ở hầu hết nhóm thuốc. Điều này **mâu thuẫn với kết luận "fingerprint tốt hơn one-hot (−0,055)"** của bảng G1 v2, vốn chỉ quan sát khi có G1 cạnh thật (`attn_real_mol` 0,655 so với `attn_real` 0,711). Lúc đó phần lợi có thể là do one-hot kết hợp G1 cạnh thật tệ, không phải do fingerprint tốt. **Không ghi "fingerprint tốt hơn one-hot" vào báo cáo** cho đến khi kiểm tra lại (ví dụ `attn_noedges` và `gate2ir_noedges` với fingerprint).
4. **Nhiễu seed lớn hơn hầu hết sai khác:** độ lệch chuẩn giữa seed 0,03–0,07, `attn_set_molid` seed 44 (0,643) khác seed 42 (0,770) gần 0,13. Kết quả dùng lại tập validation 164 isolate để dừng sớm. Cần thêm seed hoặc CV nhiều fold trước khi tin sai khác dưới ~0,05 (xem [mục 2 trong Idea từ lĩnh vực khác](../Idea%20từ%20lĩnh%20vực%20khác.md)).

**Kết luận chung cho G1 và ML-GCN (thăm dò, validation):** chưa có bằng chứng rằng đồ thị gene (G1) hoặc đồ thị thuốc cải thiện macro NLL so với nhánh tập. Tín hiệu duy nhất còn lại là khác biệt theo nhóm thuốc (aminoglycoside, nhóm "khác"), gợi ý hướng gate theo thuốc kiểu MMoE/PLE cần kiểm tra bằng thêm seed.

Giới hạn: 2 isolate train của split gốc thiếu trong `protein_graphs.pt` (22.177 thay vì 22.215 cặp train); cờ AMR chỉ có cho ~80% lời gọi AMRFinder liên kết được CDS duy nhất; cờ MGE dựa vào regex trên chú thích Bakta; chưa có mô hình riêng từng thuốc để đối chứng học chung, chưa bootstrap theo nhóm/dòng (mới có bootstrap theo isolate), chưa chạy trên split giữ riêng dòng.

### Bước 4 — Huấn luyện và đánh giá

- **Giữ đúng nhãn MIC dạng giới hạn**, ví dụ `≤1` hoặc `>16`; dùng hàm học có xét giới hạn đo, không thay chúng bằng giá trị chính xác.
- Chỉ học từ điển, chuẩn hóa và chọn đặc trưng trên train. Dùng validation để chọn cấu hình; khóa thiết kế trước khi đánh giá test.
- Chạy mô hình có yếu tố ngẫu nhiên với seed **42, 43, 44**; giới hạn ban đầu **10 cấu hình mỗi họ mô hình**. Với M5, dùng ít nhất **5 mạng ngẫu nhiên**.
- Với mỗi đồ thị mới (G1–G7), chạy bốn cấu hình cùng kiến trúc và ngân sách: chỉ nhánh tập, không cạnh (tắt truyền tin), cạnh xáo trộn (cùng cấu trúc nhưng danh tính gene bị hoán vị ngẫu nhiên; đóng vai trò M5 khi đồ thị không phải mạng sinh học) và cạnh thật. Báo theo từng thuốc và nhóm thuốc, phân tầng theo có/không gene cơ chế chính của nhóm (ví dụ carbapenemase cho carbapenem, ESBL cho cephalosporin), vì nhóm có cơ chế mới là nơi đồ thị có thể giúp ước lượng mức MIC.
- **Chỉ số chính: macro NLL theo thuốc** (trung bình NLL từng thuốc, rồi trung bình đều trên các thuốc). Báo thêm micro NLL trên mọi cặp. Danh sách thuốc vào macro chính phải được chốt trên train/validation trước khi xem test; báo cả macro trên đủ 20 thuốc và macro bỏ các thuốc gần như toàn `>` (ampicillin, cefazolin, cefuroxime).
- **VME và ME theo từng thuốc và gộp (kiểu Table 2 của Ryu và cộng sự, Sci Rep 2024)** cho mọi phương pháp, trong mọi báo cáo định kỳ. VME = tỉ lệ isolate kháng bị dự đoán nhạy; ME = tỉ lệ isolate nhạy bị dự đoán kháng. Nhãn thật là nhãn S/I/R có sẵn (`mic_gnn/data/targets/sir_labels.tsv`, nguồn BV-BRC, BD Phoenix, CLSI 2017), **bỏ nhóm Intermediate**; dự đoán là μ làm tròn về nấc pha loãng gần nhất so với ngưỡng CLSI 2017 (`sir_breakpoints.tsv`, đã đối chiếu 31.547/31.547 nhãn xác định được). Bài báo dùng CLSI 2023 nên số của bài chỉ để tham chiếu. Báo kèm số isolate R và S, vì thuốc có dưới 10 mẫu một nhóm cho VME/ME rất nhiễu.
- Báo **MAE trên thang log₂** và tỷ lệ dự đoán lệch không quá một bậc pha loãng (**EA**) trên nhãn exact, **theo từng thuốc** kèm số exact; chỉ gộp macro trên các thuốc đủ exact. Báo NLL theo kiểu nhãn và so với M0 theo thuốc, vì phần lớn cặp censored có thể được giải thích bằng phân bố biên.
- So sánh trên cùng mẫu test; báo kết quả theo dòng, số mẫu và khoảng bất định. Ước lượng khoảng tin cậy bằng cách lấy mẫu lại theo nhóm/dòng (bootstrap), giữ mọi thuốc của một genome đi cùng nhau, để các isolate liên quan và các cặp cùng isolate không bị tính thành các quan sát độc lập. So sánh hai cấu hình theo cặp seed và theo cặp mẫu, không chỉ so trung bình. Khi đủ nhóm, bổ sung ba lượt chia giữ riêng dòng. Chỉ tính S/I/R khi đã chọn ngưỡng phân loại phù hợp và xử lý được nhãn giới hạn.

S/I/R là nhóm phân loại độ nhạy kháng sinh theo tiêu chuẩn được chọn; ý nghĩa nhóm I và ngưỡng MIC phụ thuộc tiêu chuẩn. Chúng không phải đầu ra có sẵn của mô hình dự đoán MIC liên tục. Cần ghi rõ tiêu chuẩn, phiên bản và cách xử lý các nhãn chỉ biết cận trước khi tính chỉ số phân loại.

Nếu M6 chỉ tốt hơn M1 thì chưa đủ chứng minh mạng hữu ích. Nếu chỉ tốt ở cách chia tránh mẫu gần trùng thì chưa đủ kết luận dự đoán tốt trên dòng mới. Kết quả không cải thiện vẫn cần được báo đầy đủ.

**Kết quả cần có:** bảng so sánh mô hình, kiểm tra từng thành phần và phân tích các trường hợp dự đoán sai.

### Bước 5 — Đóng gói và viết báo cáo

Tạo lệnh nhận genome mới và xuất **bảng MIC dự đoán cho 20 kháng sinh** cùng \(\sigma\) và trạng thái chất lượng. Lưu mã nguồn, dữ liệu tham chiếu, split, cấu hình, mô hình và dự đoán từng cặp mẫu–thuốc để tái lập kết quả.

Bàn giao báo cáo, slide và ví dụ chạy. Ghi rõ phạm vi: một bộ dữ liệu (BD-Phoenix, Nguyen và cộng sự 2018), 20 kháng sinh trong danh mục, không suy rộng tới thuốc mới; dữ liệu độc lập hoặc biểu diễn trình tự lớn là các hướng mở rộng khi còn thời gian.

## 4. Thứ tự ưu tiên và tiêu chí hoàn thành

**Chốt split → hoàn thiện protein/family/biến thể → tạo đầu vào chung → chuyển loader/head/loss sang đa thuốc → chạy mốc chỉ nhánh tập đa thuốc → chạy lại đối chứng và đồ thị → đánh giá test → báo cáo.** Có thể kiểm tra dữ liệu protein song song với việc chốt split.

Đồ án hoàn thành khi có split theo dòng đã khóa, dữ liệu đầu vào có kiểm tra chất lượng, các đối chứng công bằng trên cùng bộ cặp nhãn 20 thuốc, kết quả test theo từng thuốc và macro, và bộ tài liệu chạy lại được. Không bắt buộc M6 phải thắng; kết luận phải phù hợp với bằng chứng.

## 5. Tài liệu tra cứu

- [Quy trình và kết quả gene family](../mic_gnn/gene_family/README.md)
- [Danh sách protein theo mẫu](../mic_gnn/protein_inventory/README.md)
- [Quy tắc chia dữ liệu](HUONG_DAN_CHIA_DU_LIEU.md)
- [Kiến trúc M6 đang có](../baselines/M6.md) và [đặc trưng biến thể](../baselines/VARIANT_FEATURES.md)
- [Đặc tả nhãn MIC](DAC_TA_DU_DOAN_MIC.md)
- [Bản kế hoạch chi tiết lưu để tra cứu](KE_HOACH_DO_AN_CHI_TIET.md)
