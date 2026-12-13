# Nghi vấn: CNN trên bảng 10-mer có dùng được "lân cận" không?

Ghi ngày 11/12/2026. Mục đích: lưu lại nghi vấn để kiểm tra sau. **Chưa kiểm tra gì cả**; mọi mục "nghi vấn" bên dưới là suy luận từ mô tả trong bài, chưa chạy thí nghiệm nào.

Bài đang nói tới: Ryu và cộng sự, *Integrating genomic and molecular data to predict antimicrobial minimum inhibitory concentration in Klebsiella pneumoniae* (Sci Rep 2024, 14:25951, doi 10.1038/s41598-024-75973-2). PDF: [papers/ryu2024_s41598-024-75973-2.pdf](papers/ryu2024_s41598-024-75973-2.pdf).

## 1. Nghi vấn chính

Bài đưa bảng đếm 10-mer vào **Conv2D (kernel 3, 64 rồi 128 bộ lọc) + MaxPooling**. Conv2D giả định các hàng và cột **lân cận có liên quan với nhau**. Với dữ liệu này, giả định đó có thể không đúng.

**Lập luận:**
- Mỗi hàng của ma trận (22209, 20) là một 10-mer. Các hàng được đánh chỉ số **theo thứ tự bảng chữ cái** rồi giữ nguyên thứ tự sau khi lọc (bài ghi: đánh số 0 đến 524.799 theo bảng chữ cái, sau đó chỉ giữ 10-mer quan trọng và đánh lại số 0 đến 22.208).
- Hai hàng cạnh nhau chỉ giống nhau ở **các ký tự đầu**, không liên quan gì về sinh học. Ví dụ `AAAAAAAAAC` và `AAAAAAAAAG`.
- Các 10-mer chồng lấn nhau thật sự (trượt một base, như `ACGTACGTAC` và `CGTACGTACG`) lại nằm **rất xa nhau** trong thứ tự bảng chữ cái. Nên một gene (rải ra nhiều 10-mer chồng lấn) không thành một vùng liền nhau trong ma trận.
- Sau khi lọc còn 22.209 trên 524.800 hàng, hàng xóm trong ma trận càng ít liên quan.
- Cột là mức đếm (0 đến 19), có thứ tự thật (mức 12 gần mức 13), nên lân cận theo cột hợp lý hơn lân cận theo hàng.

**Nếu nghi vấn đúng:** bộ lọc 3×3 chỉ nhìn các hàng xóm vô nghĩa, và hiệu năng của CNN không đến từ việc dò "mẫu cục bộ" mà từ phần Dense phía sau (hoạt động gần như MLP trên đặc trưng đã chọn). Khi đó CNN không có lợi thế cấu trúc so với MLP hoặc XGBoost.

## 2. Điều bài viết nói, để đối chiếu

Đã đọc toàn bộ nội dung chính (mở đầu, phương pháp, kết quả, thảo luận). **Chưa đọc** phụ lục (Supplementary Tables 1–6, Supp. Fig. 1–3), vì không có trong file PDF. Mã nguồn công khai ở GitHub, tác giả `ByeonggyuRyu` (kho `CNN_MIC_Prediction` và `Enformer_MIC_Prediction`), chưa xem.

- Chọn đặc trưng: huấn luyện 10 mô hình XGBoost bằng 10-fold, chỉ giữ 10-mer có `weight` khác 0 ở **ít nhất một** trong 10 mô hình (hợp, không phải giao), nên ra con số lẻ 22.209.
- Mã hóa đếm: `ceil(log_1,5529 F)` cho F ≥ 1, nên các số đếm 1 đến 4.281 rơi vào 20 mức (0 đến 19). F = 0 thành vector toàn 0.
- SMILES của thuốc: ma trận (130, 20). **Xếp chồng 256 bản rồi cắt từ chỉ số 11.071** để ra đúng 22.209 hàng (130 × 256 − 11.071 = 22.209). Câu này trong PDF bị lỗi chữ nên số 256 là **suy ra từ phép tính**, cần đối chiếu lại với bản gốc. Vì 11.071 mod 130 = 21, mẫu lặp bị dịch pha 21 hàng; bài không nói lý do. (Lúc giải thích hình, tôi đã đoán 171 bản chép rồi cắt cuối; đoán đó **sai**.)
- Ghép: cộng hai ma trận rồi chia 2. Bài nói đã thử nhân, nối, và hai CNN riêng rồi gộp ở lớp Dense, và cộng cho kết quả tốt nhất. Lý do bài đưa ra: giữ được "tổ chức không gian" của từng ma trận (nhận định của tác giả, bài không nêu bằng chứng).
- Nhãn: log2 MIC từ −3 đến +7, 11 lớp, softmax + cross-entropy.
- Kết quả (Bảng 1): độ chính xác raw 0,838 và trong sai số ±1 bậc pha loãng 0,922 với CNN; XGBoost compact 0,697 và 0,923. Tức CNN hơn rõ ở raw, bằng nhau ở ±1.
- Chia dữ liệu: 11 phần bằng nhau, 10 phần làm 10-fold train, phần thứ 11 chỉ để kiểm tra. Chọn đặc trưng chỉ dùng 10 phần train.
- Chỉ số đánh giá: raw accuracy, 1-tier **và có VME/ME** (Bảng 2, theo ngưỡng CLSI 2023). *(Trước đó tôi nói bài không có VME/ME; điều đó sai.)*
- VME/ME của CNN 10-mer: tổng VME 0,034, **ME 0,131** (XGBoost: VME 0,031, ME 0,037). Bài nhận ME cao là do lệch về phía kháng (kháng nhiều gấp hơn ba lần nhạy: 22.393 so với 7.044) và do bài toán đa lớp. Ví dụ ME theo thuốc: ampicillin 1,0 (chỉ 4 mẫu nhạy), nitrofurantoin 0,8, aztreonam 0,444, cefepime 0,392, piperacillin/tazobactam 0,342, cefazolin 0,289. VME của hai carbapenem **tệ hơn** XGBoost: imipenem 0,103 (XGB 0,040), meropenem 0,112 (XGB 0,048). Ciprofloxacin và levofloxacin không có mẫu nhạy nào nên ME là NaN.
- Cả bốn con số trên (VME/ME) là cùng bộ dữ liệu 20 thuốc, cùng phép chia, nên có thể dùng làm mốc so sánh với dự án sau khi quy đổi ngưỡng cho khớp.
- Nhãn: MIC dạng `> x` được đổi thành `2x`, `< x` thành `x/2` (các giá trị bị chặn bởi giới hạn đo bị thay bằng số cụ thể). Nên cân nhắc cùng với lưu ý về nửa bậc pha loãng của dự án.
- Dữ liệu: **cùng bộ dữ liệu với Nguyen et al. 2018** (Houston Methodist, Long et al. 2017), ghép bằng SPAdes qua PATRIC, đo MIC bằng BD-Phoenix cho 20 thuốc, 1.667 genome, 32.312 cặp (loại 3 cặp meropenem không phải lũy thừa của 2 còn 32.309).
- XGBoost ở bước chọn đặc trưng là **một mô hình dùng chung cho cả 20 thuốc**: thuốc được thêm làm 20 cột one-hot (chỉ số 524.800–524.819). Nên tập 22.209 10-mer là chung cho mọi thuốc, không phải chọn riêng từng thuốc.
- **Kiểm tra nhánh thuốc:** bài so CNN có SMILES với **20 mô hình riêng, mỗi thuốc một mô hình, không có SMILES**. 12/20 thuốc tốt hơn, trung bình +6,2 điểm phần trăm ở 1-tier; thuốc tốt hơn nhiều nhất là nitrofurantoin (51,2% lên 95,7%). 8 thuốc không cải thiện. Phép so này đổi cả hình thức mô hình (một mô hình chung và 20 mô hình riêng), nên chưa tách riêng tác dụng của SMILES.
- **Lập luận trong bài về việc dùng 10-mer:** bài tự nói hiệu năng cao chủ yếu đến từ bước **chọn đặc trưng bằng XGBoost** (cho phép dùng 10-mer thay 8-mer), và bổ sung SMILES. Bài **không có ablation nào về thứ tự hàng hay giả định lân cận của Conv2D**, nên nghi vấn chính chưa bị bài trả lời hay bác bỏ.
- **Giới hạn bài tự nêu:** quy trình chọn đặc trưng dài (huấn luyện 10 XGBoost mất khoảng 24 giờ), kém diễn giải, và dữ liệu thiếu đa dạng (1.133/1.667 isolate thuộc 5 loại MLST phổ biến nhất; các isolate gần như cùng dòng vẫn có MIC khác nhau).
- **Về chia dữ liệu:** bài chia 32.309 *cặp* thành 11 phần. Tôi tìm khắp văn bản **không thấy** nói đến nhóm theo genome, theo dòng hay phân tầng; nghi vấn 3a giữ nguyên, chưa bị bác bỏ.


## 3. Các nghi vấn phụ

**3a. Chia theo cặp genome-thuốc, không theo genome (bài không nói có nhóm).** Bài chia 32.309 *cặp* genome-kháng sinh ra 11 phần. Nếu chia ở mức cặp thì cùng một genome (với thuốc khác) có thể nằm ở cả train và test, kèm các genome gần như giống hệt cùng dòng. Điều này có thể làm độ chính xác trông cao hơn thực tế. Cả bài (đã đọc toàn bộ phần chính) không nhắc đến việc nhóm theo genome hay dòng; mã nguồn có thể trả lời. Dự án đã chọn 5-fold chia theo nhóm Mash để tránh đúng vấn đề này. **Cần xác nhận** bằng mã nguồn trên GitHub của bài.

**3b. Số tham số lớp Dense đầu có thể rất lớn.** Ước lượng thô của tôi: sau hai lần conv và pooling, Flatten ra vài triệu giá trị, nhân 64 nút thành cỡ trăm triệu tham số. Từ code (padding `'same'`) tính tay ra khoảng 227 triệu, xem 3e. Chỉ có khoảng 1,6 nghìn genome. Cần đếm chính xác bằng `model.summary()`.

**3c. Nhãn đa lớp rời rạc.** Dùng softmax 11 lớp coi các mức MIC như lớp rời rạc không có thứ tự, nên sai lệch hai bậc bị phạt giống sai lệch mười bậc. Chỉ số 1-tier phản ánh phần này.

**3d. Có cùng tập dữ liệu không.** Bài dùng 1.667 genome, 32.312 cặp, 20 thuốc. Dự án này có 1.630 isolate. Cần đối chiếu danh sách isolate trước khi so sánh số liệu trực tiếp (số ID dạng `573.xxxxx` trong tên contig là mã genome của PATRIC).

## 3e. Phát hiện từ mã nguồn

Nguồn: file code duy nhất trong kho `CNN_MIC_Prediction` (bạn dán lại, ngày 11/12/2026). **Tôi chưa chạy code**; mọi con số bên dưới là đọc code và tính tay.

Kho này **không** chứa bước chạy KMC, bước chọn 22.209 10-mer bằng XGBoost, và bước chia train/val/test. Code chỉ nhận danh sách 10-mer và ba file CSV đã làm sẵn. Vì vậy không kiểm tra rò rỉ hay cách chia chỉ bằng file này; phải xem ba file CSV (có thể trong kho) hoặc hỏi tác giả.

**Quan trọng**

- **Phép cộng ma trận làm mất nguồn ở mức từng ô.** Đầu vào là `(genome + thuốc) / 2` (hàm `convertKmers`), một ma trận duy nhất (22209, 20, 1) đi vào CNN; không có nhánh nào của mạng xử lý riêng genome hay thuốc. Cả hai ma trận chỉ gồm 0 và 1, nên mỗi ô chỉ có 0, 0,5 hoặc 1. Ô 0,5 nghĩa là đúng một nguồn có số 1, nhưng không biết nguồn nào. Ví dụ:

  ```
  Genome G          Thuốc S           (G + S) / 2
  hàng1: 0 0 1 0    1 0 0 0           0,5  0   0,5  0
  hàng2: 0 0 0 0    0 0 1 0           0    0   0,5  0
  hàng3: 1 0 0 0    0 0 0 1           0,5  0   0    0,5
  ```
  Hàng 1 cột 2 (0,5) là 10-mer có mặt; hàng 2 cột 2 (0,5) là ký tự SMILES, còn 10-mer vắng. Hai ô cùng giá trị. Mạng vẫn có thể học dần mẫu cố định của từng thuốc rồi "trừ" nó đi, nhưng phải học 20 mẫu cỡ 22.209 × 20 từ khoảng 1,6 nghìn genome. Hàng của ma trận thuốc không ứng với 10-mer nào nên vị trí số 1 của thuốc so với genome là tùy ý. **Bài nói đã thử nối kênh, nhân và hai CNN riêng, và cộng cho kết quả tốt nhất**, nên đây là nghi vấn về thiết kế, chưa có bằng chứng rằng cộng làm kết quả kém.
- **Số tham số lớp Dense đầu khoảng 227 triệu** (đã biết padding `'same'`): sau hai lần conv và pooling còn 5.552 × 5 × 128 = 3.553.280 giá trị sau Flatten; × 64 nút ≈ 227.409.984 tham số. Các lớp conv chỉ khoảng 74 nghìn. Code có `model.summary()` nên chạy sẽ in số chính xác. Không có dropout hay weight decay.
- **Bước chọn đặc trưng, chia dữ liệu và KMC nằm ngoài kho** (xem trên).

**Nhỏ**

- **Cột mức 1 không bao giờ được dùng.** Đếm 1 vào cột 0; đếm 2 cho `ceil(log_1,5529 2) = ceil(1,57) = 2`. Từ đếm ≥ 2 mức nhỏ nhất là 2, nên thực tế chỉ 19/20 cột có tác dụng. Ảnh hưởng gần như không có.
- **`EarlyStopping` không bật `restore_best_weights`**, nên mô hình lưu là của epoch cuối (thường sau epoch tốt nhất khoảng 4 epoch). Không làm số liệu đẹp hơn; nếu có tác động thì hơi bất lợi cho mô hình. Chú ý: validation được dùng để dừng sớm và giảm learning rate, nên số validation (0,846) hơi lạc quan hơn số test (0,838).
- **Lỗi tên biến ở khối cuối:** gọi `test(lstVal, modelRep, ...)` nhưng biến đã định nghĩa là `model_rep`. Có thể báo `NameError` nếu chạy đúng như trong kho; bản họ dùng khi làm bài có thể khác.
- `model.predict` từng mẫu một trong `test` (chậm); `DataGenerator.__len__` dùng `floor` nên batch cuối thiếu mẫu bị bỏ.
- Mỗi lần dựng một mẫu, code đọc lại toàn bộ file KMC của genome (cả trong mỗi epoch). Chậm nhưng không sai.
- SMILES lấy từ PubChem (qua `pubchempy`) mỗi lần chạy, 20 lần gọi mạng, nên kết quả phụ thuộc vào việc PubChem còn trả về đúng chuỗi như lúc làm bài. Với các thuốc phối hợp, chưa kiểm tra CID ứng với hợp chất nào.
- `SmilesVectorizer` dùng cấu hình mặc định; tôi chưa kiểm tra các tùy chọn (độ dài tối đa, có chuẩn hóa SMILES hay không).

## 4. Cách kiểm tra (đề xuất)

Theo quy ước dự án: tất cả 20 thuốc, chia fold theo nhóm Mash, báo cáo VME/ME ngoài độ chính xác.

| # | Thí nghiệm | Nếu... thì |
|---|---|---|
| E1 | **Xáo ngẫu nhiên thứ tự 22.209 hàng** (một hoán vị cố định cho mọi genome), huấn luyện lại đúng cấu hình CNN | Kết quả không đổi: Conv2D không dùng cấu trúc lân cận theo hàng, nghi vấn đúng. Kết quả tụt rõ: thứ tự bảng chữ cái có mang thông tin nào đó |
| E2 | Thay phần Conv bằng MLP trên cùng ma trận (hoặc cùng đặc trưng đã chọn), số tham số tương đương | MLP bằng CNN: không cần cấu trúc conv |
| E3 | **Sắp lại hàng theo vị trí trên một genome tham chiếu** *K. pneumoniae* (cần ánh xạ 22.209 10-mer lên tham chiếu; một 10-mer có thể ánh xạ nhiều chỗ) rồi chạy lại CNN | Tốt hơn hẳn: lân cận thật có ích, và cách sắp theo bảng chữ cái đã làm mất lợi thế của CNN |
| E4 | Xáo thứ tự **cột** (20 mức đếm) | Không đổi: tính thứ tự của mức đếm không được dùng |
| E5 | Bỏ nhánh thuốc, hoặc xáo ma trận SMILES giữa các thuốc | Không đổi: mô hình bỏ qua thông tin thuốc |
| E6 | Đếm tham số (`model.summary()`) | Xác nhận hay bác bỏ ước lượng ở 3b |
| E7 | Chạy lại với chia fold theo nhóm Mash thay cho chia theo cặp | Độ chính xác tụt nhiều: chia theo cặp đã làm số liệu trông cao (3a) |
| E9 | Thay phép cộng bằng **hai kênh riêng** (genome một kênh, thuốc một kênh), giữ nguyên phần còn lại (xem 3e) | Tốt hơn: cộng làm mất nguồn. Không đổi hoặc kém hơn: đúng như bài báo (cộng tốt nhất) |
| E8 | Báo VME/ME theo từng thuốc, kèm raw và 1-tier. Đặt cạnh Bảng 2 của bài (ME 0,131, VME carbapenem trên 0,10) | Để so sánh được với báo cáo của dự án. Chú ý ngưỡng CLSI 2023 của bài có thể khác ngưỡng dự án |

Thứ tự gợi ý: E6 (rẻ nhất), rồi E1 (trả lời trực tiếp nghi vấn chính), rồi E7 và E2.

## 5. Chưa biết

- Việc ba file CSV train/val/test có chung `PATRIC ID` giữa các tập hay không (kiểm tra bằng một phép giao tập hợp nếu có file).
- Kho `CNN_MIC_Prediction` có kèm ba file CSV và danh sách 10-mer không. Tôi mới thấy file code, chưa xem cả kho.
- Số liệu 227 triệu tham số là tính tay từ code (padding `'same'`), chưa chạy `model.summary()`.
