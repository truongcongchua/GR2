# 05. Hướng tiếp theo

Cập nhật 13/12/2026. Căn cứ: [04. Kết quả](04_KET_QUA.md). Chỉ giữ hướng **còn dùng được** hoặc **chưa thử mà kết quả hiện tại chưa bác**. Hướng đã thử thất bại, hoặc chưa thử nhưng kết quả hiện tại cho thấy là ngõ cụt, nằm gọn ở mục 4.

**Tiêu chí của chủ dự án cho mọi hướng mới** (2/12/2026):
- **Thay** đồ thị trong nhánh đồ thị, không thêm nhánh hay đồ thị phụ.
- Cạnh và cấu trúc phải **học từ dữ liệu**: không dùng bảng tri thức viết tay, không tra nhãn của chủng train lúc dự đoán. Thống kê lấy từ train (ví dụ đồng xuất hiện) chấp nhận được, nhưng phải ghi rõ.
- Chạy đủ 20 thuốc, 5 fold Mash × 3 seed, qua quy tắc nhận ở [03, mục 4](03_MO_HINH_DANH_GIA.md#4-quy-tắc-nhận-một-cấu-hình); báo riêng ST chưa gặp và allele chưa gặp.

## 1. Ưu tiên 1: chạy test một lần

Mọi số hiện tại đều là CV và hơi lạc quan. Số báo cáo cuối bắt buộc phải có. Cần chốt **trước khi đọc nhãn test**:

1. **Mô hình nào dự đoán test:** trung bình 5 mô hình CV × 3 seed, hay huấn luyện lại trên toàn bộ train + validation với số epoch cố định. Ghi lựa chọn và lý do.
2. **Cấu hình:** `graph+dropnode+bins` (T1, cạnh thật). Nếu ưu tiên 2 qua quy tắc trước thời điểm chốt thì thay bằng cấu hình đó.
3. **Ensemble 3 seed** (trung bình xác suất): báo riêng; mọi mốc so sánh cũng phải là ensemble.
4. **F1:** chọn q từng thuốc trên toàn bộ dự đoán CV, áp một lần lên test. Báo cả q = 0,5 và F1.
5. **Mốc chạy cùng test:** M0, `set`, `locus_only`; báo kèm Nguyen 2018 (chỉ đối chiếu).
6. **Kết quả phụ chạy một lần:** bản trộn với bảng tra theo hồ sơ và Idea 11 bậc 0.5 (kho tra = train + validation, gồm cả nhóm 557 chủng). Chỉ gọi là kết quả phụ.
7. **Báo cáo:** NLL theo khoảng, VME/ME, EA theo thuốc và nhóm thuốc kèm khoảng tin cậy; tách ST chưa gặp, allele chưa gặp; ngân sách lỗi như [04, mục 7](04_KET_QUA.md#7-lỗi-vmeme-và-cách-đọc-theo-thuốc-2022112026).

## 2. Ưu tiên 2: thay G1 bằng đồ thị tương tác học được

**Ý tưởng.** Giữ nguyên mọi thứ (encoder, T1, DropNode, đầu ra theo nấc), chỉ thay cạnh "gene nằm cạnh nhau" bằng cạnh **do mô hình tự học** giữa các node T1 có mặt trong một chủng: trọng số cạnh tính từ trạng thái hai node (self-attention kiểu AutoInt/Fi-GNN, hoặc graph transformer với vị trí trên contig làm độ lệch cộng vào điểm attention). Như vậy cạnh khác nhau giữa các chủng và có thể bắt tương tác giữa các locus không nằm cạnh nhau (ví dụ enzyme × porin).

**Căn cứ và rủi ro, nói thẳng:**
- Ủng hộ: cạnh cố định đã thất bại vì giống nhau ở mọi chủng ([04, mục 10](04_KET_QUA.md#10-kết-luận-hiện-tại)); thí nghiệm 7 cho thấy G1 thiếu đường đi cho thông tin "phần tử nào liên quan thuốc nào"; Idea 1d (MLP/GDCN trên locus) có VME/ME thấp nhất trên split cũ.
- Chống: kiểm tra "dữ liệu có chỗ cho tương tác không" **không kết luận**, chỉ rõ ở cefepime (và amikacin, 9% R); chưa bài AMR nào cho thấy cách này thắng mô hình cộng tính trên chia theo dòng; ~1.100 chủng dễ quá khớp.
- Nếu thất bại, kết luận trung thực là: **không đồ thị nào hợp tiêu chí cải thiện được G1 trần.** Đó vẫn là kết quả báo cáo được.

**Thiết kế đề xuất:** 1 lớp, 4 head, dropout attention 0,1–0,2, ghép kiểu cổng (giữ vector gốc). Biến thể phụ trong cùng lượt: vector node được thuốc điều biến (FiLM: h' = γ(thuốc) ⊙ h + β(thuốc), đặt sau nhánh đồ thị), nhắm đúng chỗ thí nghiệm 7 chỉ ra.

**Đối chứng bắt buộc** (cùng tham số): G1 thật (nền); không cạnh; attention đều (mọi trọng số bằng nhau); độ lệch vị trí xáo trộn; với FiLM: thuốc hoán vị.

**Nhận khi:** Δ ≤ −0,010 so với G1 ở ≥ 4/5 fold, hơn "không cạnh" và "attention đều" ít nhất 0,010, qua cổng VME. Chi phí: code vừa phải, 5 fold × 3 seed khoảng 1–1,5 giờ CPU mỗi cấu hình.

## 3. Ưu tiên thấp: chưa thử, còn cơ sở

Mỗi hướng ghi điều kiện để làm. Không làm khi chưa đạt điều kiện.

| Hướng | Vì sao còn giữ | Điều kiện / bước rẻ trước |
|---|---|---|
| **Attention thưa** (entmax-1.5 thay softmax ở bước gộp, trên T3 hoặc toàn bộ node) | Cho mô hình tự chọn node thay vì prior T1 cố định; rẻ, chỉ đổi một hàm. Không phải bảng viết tay | Làm ngay sau ưu tiên 2 nếu còn thời gian; đối chứng T1 và random-k |
| **Hai nhánh mã hóa T1 / toàn bộ node, trộn theo thuốc** | Toàn bộ node thắng 14 thuốc, T1 thắng 6 thuốc; mặt nạ chỉ ở bước gộp thì không đủ | Trước tiên tính NLL/AUC riêng 14 thuốc trên dự đoán có sẵn (vài phút); không cải thiện thì bỏ. Cách chia 14/6 phải chọn lại trong fold trong |
| **Đơn vị di động làm node trung gian** (gene → đoạn quanh MGE → genome, gộp hai tầng) | 84% gene mắc phải nằm cạnh MGE; thêm node MGE giúp β-lactam (−0,025); thay được cạnh gene–gene bằng cấu trúc học từ dữ liệu | Đếm số đơn vị mỗi chủng và độ ổn định giữa chủng cùng dòng; nếu gần như cố định (như bối cảnh KPC 40 dạng) thì bỏ |
| **Embedding protein tiền huấn luyện** (ESM-2; Bacformer có bối cảnh genome) | CNN tự huấn luyện chỉ đáng +0,005; nguồn dữ liệu ngoài lớn hơn nhiều, không dùng nhãn | Kiểm checkpoint, giấy phép, dữ liệu tiền huấn luyện có trùng chủng của dự án không; đối chứng CNN, ESM-2 không bối cảnh, Bacformer, có và không cạnh |
| **Huấn luyện chống đường tắt theo dòng** (GroupDRO, V-REx theo nhóm Mash/ST; tráo node nền giữa chủng khác dòng cùng hồ sơ) | Có dấu đoán theo dòng (ME, núm học được mở node dòng); F1 dồn VME vào dòng mới | Thêm bootstrap theo nhóm ST; tài liệu cho thấy hiếm khi thắng ERM tinh chỉnh tốt, nên coi là thử nghiệm |
| **Số bản sao KPC** làm đặc trưng (độ phủ contig / độ phủ nhiễm sắc thể) | Tín hiệu thật ở carbapenem (AUC 0,66, giữ cả trong ST258) | Lợi tối đa nhỏ (carbapenem 12% số cặp ME) |
| **Promoter và IS chèn phía trước gene** | Vùng ngoài CDS chưa có trong bất kỳ đầu vào nào | So cờ MGE trong 3 gene giữa chủng nhạy mang gene và chủng kháng mang cùng gene (dữ liệu đã có); chỉ đi tiếp nếu khác biệt |
| **Sửa lỗ hổng family 0** | 148 chủng mất node của gene bla | Việc đúng đắn của đường ống; không kỳ vọng cải thiện (VME nhóm này không cao hơn) |
| **Chọn node bằng MI có điều kiện theo dòng** | MI thường chọn dấu dòng; bản có điều kiện có thể tìm gene ngoài prior cho 5 thuốc prior thiếu cơ chế (amikacin, ampicillin, ceftazidime, aztreonam, nitrofurantoin) | Chỉ khi entmax và hai nhánh không giải quyết được |
| **Thí nghiệm phụ "panel đã đo"** (biết MIC vài thuốc, đoán phần còn lại) | Bài toán thực tế khác của phòng xét nghiệm; mô hình hiện tại đã là hệ gợi ý dựa trên nội dung | Khóa panel trước khi chạy; đối chứng "chỉ panel, không genome". Không thuộc kết quả chính |
| **Kiểm các nghi vấn về CNN trên bảng 10-mer** (Ryu 2024) | Cần khi so với bài đó trong báo cáo | Danh sách kiểm tra ở [tham_khao/nghi_van_cnn_10mer.md](tham_khao/nghi_van_cnn_10mer.md) |

## 4. Đã loại

**Đã chạy và không qua:**

| Hướng | Lý do (chi tiết ở 04) |
|---|---|
| STRING (mọi dạng, kể cả mở rộng ra toàn bộ protein) | Không có carbapenemase, cạnh gần như cố định; mở rộng chỉ tốn BLASTp mà không đổi bản chất |
| G1 ghép thay thế; thêm lớp truyền tin | Làm mịn quá mức, mất thông tin KPC |
| Đồ thị 20 thuốc (ML-GCN), fingerprint / encoder phân tử thuốc | Đồ thị đúng ngang hoán vị; fingerprint không nhất quán; 20 thuốc đều có trong train |
| Cạnh có kiểu, nối `pm:` vào gene chứa nó (A1) | Không thắng đối chứng hoán vị |
| Túi láng giềng thay truyền tin (A5) | +0,013, tệ hơn không bối cảnh |
| Nhánh locus Wide & Deep (D1), lai tập + đồ thị | Không ổn định, đường tắt dòng; nhánh rộng lấn át |
| Vector thuốc phân cấp, độ lệch lớp gene × thuốc (B1, B3) | Không hơn DropNode, VME quinolone tăng |
| Attention kiểu DIN, attention có cổng, bỏ embedding family, EMA, trộn theo độ chính xác | 0–3/5 fold |
| Hỗn hợp hai Gaussian (E2) | 3/5 fold, −0,008 |
| DropNode chỉ giấu node nền (F4) | 0–2/5 fold, hại quinolone và carbapenem (lặp lại trên hai máy) |
| Núm mở mềm theo prior, mặt nạ 14/6, núm học được theo (node, thuốc) | Hòa hoặc quá khớp; núm học được mở node dòng |
| Amino acid tuyệt đối tại vị trí danh mục (V1) | +0,002, quinolone tệ đi |
| Đồ thị allele (cây AMRFinder, tương đồng trình tự) | Lùi về nút cha = lùi về họ; lùi về allele gần nhất không hơn |
| Đồ thị vị trí trong gene, tương tác gyrA × parC | 0/5 fold |
| Tìm lại gene bla bị AMRFinder bỏ sót | Chỉ 3/77 chủng, đều SHV |

**Chưa chạy, nhưng kết quả hiện tại cho thấy là ngõ cụt:**

| Hướng | Vì sao |
|---|---|
| Bộ giải mã truy vấn thuốc (Query2Label), MMoE nhiều chuyên gia, hypernetwork, ghép tháp song tuyến | Mọi thay đổi ở phía thuốc và cách ghép đã thử đều hòa; điểm nghẽn không nằm ở phía thuốc |
| Pooling biết số lượng (F3); cột tóm tắt cơ chế viết tay (F2) | Giả thuyết softmax bị bác; F2 là bảng viết tay và mô hình đã biết "không có enzyme" |
| Gộp nhiều bản sao bằng attention (A6) | Mọi family AMR thật chỉ có 1 bản mỗi chủng |
| Tự giám sát trên đồ thị to (A8) | 1.142 genome quá ít; embedding tiền huấn luyện ngoài (mục 3) cho cùng lợi ích |
| Đầu ra cộng tính theo nhóm cơ chế (D2), đồ thị cơ chế phân cấp / dị thể gene–cơ chế–thuốc, ràng buộc đơn điệu | Cần bảng gán cơ chế viết tay (trái tiêu chí); cạnh Subclass thô tách R/S yếu |
| Node allele riêng cho SHV | Allele trùng lặp với vector biến thể (độ thuần khiết 1,000) |
| Đồ thị pangenome (G2), đồng chọn lọc (G5), plasmid khi chưa có công cụ phân loại plasmid (G6) | Cạnh cố định như G1, hoặc dễ rò dòng; số bản sao gene chủ yếu là dấu dòng |
| Transformer trên thứ tự gene dọc genome (tự huấn luyện) | Bối cảnh láng giềng gần như không được dùng (A5); nếu cần bối cảnh thì dùng Bacformer tiền huấn luyện |
| Fold theo ST | Đã quyết định dùng fold Mash cho mọi bước (19/11/2026) |

**Giữ làm mốc tham chiếu, không phát triển tiếp** (theo quyết định của chủ dự án, 2/12/2026, vì là tri thức viết tay hoặc tra cứu nhãn): trộn bảng tra theo hồ sơ, Idea 11 (cả bậc 1 chưa làm), nhánh hồ sơ cơ chế (thí nghiệm 7), loại cơ chế mịn viết tay.
