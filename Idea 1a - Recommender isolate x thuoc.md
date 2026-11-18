# 1a. Hệ gợi ý: isolate là user, thuốc là item, MIC là rating

Cập nhật: **12/11/2026**. Mục con của [Idea từ lĩnh vực khác](Idea%20từ%20lĩnh%20vực%20khác.md), mục 1a. File tổng giữ bản tóm tắt; file này ghi chi tiết tài liệu, số liệu kiểm tra trên dữ liệu và thiết kế thí nghiệm.

## Tóm tắt

- Mô hình hiện tại **đã là một recommender dựa trên nội dung** (content-based / inductive matrix completion): tháp isolate là \(z_i\) từ genome, tháp thuốc là fingerprint, ghép bằng MLP, cộng thêm bias theo thuốc. Ánh xạ này dùng để trình bày và trích dẫn.
- Ma trận MIC **gần như đầy** (khoảng 97% ô có nhãn). Lý do chính để dùng matrix completion (dữ liệu thưa) không đúng với bộ dữ liệu này. Cái khó thật là **cold-start hoàn toàn** ở test và **nhãn bị cắt rất nặng**.
- Ý dùng được trong thiết lập chính (cold-start):
  - Thử các cách ghép tháp: tích vô hướng, song tuyến, MLP.
  - Dẫn IMC và DropoutNet làm cơ sở lý thuyết.
- Ý chỉ dùng được trong **thí nghiệm phụ** (lab đã đo vài thuốc): huấn luyện kiểu DropoutNet (che ngẫu nhiên MIC đầu vào), IGMC, MeLU. Bắt buộc có đối chứng *chỉ dùng panel, không dùng genome* để biết genome đóng góp thêm bao nhiêu.

---

## 1. Ánh xạ bài toán

| Recommender | Đồ án |
|---|---|
| User | Isolate (1.630; train 1.142) |
| Item | Thuốc (20) |
| Rating | log2 MIC, phần lớn là khoảng (`≤`, `>`), không phải giá trị chính xác |
| Đặc trưng nội dung của user | Vector genome \(z_i\) (pooling trên khoảng 5.000 protein) |
| Đặc trưng nội dung của item | Fingerprint phân tử (`mic_gnn/multidrug/drug_features.npz`) |
| User mới (cold-start) | Isolate test thuộc ST chưa gặp (split `exploratory_lineage_st_seed42`) |
| Item bias | `drug_mean` trong [model.py](mic_gnn/multidrug/model.py) |

### Kiểm tra trên dữ liệu (`mic_targets.tsv`, `eligible_mic = true`)

**Độ phủ.** 17/20 thuốc có nhãn ở ≥ 98,6% isolate. Ba thuốc thiếu đáng kể:

| Thuốc | Độ phủ |
|---|---|
| nitrofurantoin | 54,0% |
| cefepime | 94,2% |
| cefuroxime | 94,4% |

Phần "điền ô trống" của bài toán vì vậy rất nhỏ.

**Mức cắt nhãn.** Nhiều thuốc gần như không có thông tin ở mức isolate:

| Thuốc | Số nhãn `>` (cắt phải) | Số nhãn chính xác |
|---|---|---|
| ampicillin | 1.598 / 1.629 | 30 |
| cefazolin | 1.535 / 1.630 | 53 |
| cefuroxime | 1.434 / 1.538 | 29 |
| ampicillin–sulbactam | 1.434 / 1.627 | 193 |

Trong recommender, cách xử lý gần nhất là coi rating là nhãn thứ bậc (GC-MC dùng nhãn cạnh rời rạc, OrdNMF dùng mô hình ngưỡng). Loss khoảng hiện tại đã xử lý đúng điểm này nên không cần thay.

**Thiếu không ngẫu nhiên (MNAR).** Isolate kháng meropenem (cận dưới log2 ≥ 1) có nhãn nitrofurantoin ở **46,4%**, còn isolate không kháng là **57,6%**. Toàn bộ cohort đo bằng BD-Phoenix nên khác biệt không do phương pháp đo. Cơ chế có thể là panel theo loại bệnh phẩm: nitrofurantoin chỉ dùng cho nhiễm trùng tiết niệu, và các lab thường báo cáo kết quả kháng sinh có chọn lọc/theo tầng (selective/cascade reporting). Đây mới là giả thuyết, chưa kiểm tra. MF-MNAR (Hernández-Lobato và cộng sự, ICML 2014) mô hình hóa đồng thời giá trị và cơ chế thiếu. Với độ phủ gần đủ như trên, chỉ cần **ghi nhận điểm này trong báo cáo** cho nitrofurantoin, không cần đưa MNAR vào mô hình.

### Head hiện tại theo cách gọi của recommender

`out = head(concat(z, e))` rồi `mu = drug_mean + out[..., 0]` ([model.py:111](mic_gnn/multidrug/model.py#L111)). Đây là kiểu ghép bằng MLP như NCF, cộng bias theo item. Hai lưu ý:

- **Pooling mean/max:** \(z_i\) không phụ thuộc thuốc, nên mô hình là hai tháp đúng nghĩa.
- **Attention theo thuốc:** \(z_{i,d}\) phụ thuộc thuốc, nên tháp isolate "nhìn thấy" item. Cấu trúc này giống DIN (mục 1b của file tổng) hơn là hai tháp. Khi viết báo cáo phải gọi đúng tên từng cấu hình.

---

## 2. Các họ phương pháp và mức áp dụng

### 2.1. Matrix completion transductive: MF, GC-MC, LightGCN

- **GC-MC** (van den Berg, Kipf, Welling 2017) coi rating là cạnh có nhãn thứ bậc trên đồ thị hai phía user–item. Đặc trưng nội dung đi qua một phép biến đổi rồi trộn với embedding học từ đồ thị. Tác giả báo cáo GC-MC tốt hơn rõ rệt các phương pháp cùng thời khi có thông tin phụ (Flixster, Douban, YahooMusic).
- **LightGCN** (He và cộng sự, SIGIR 2020) bỏ phép biến đổi đặc trưng và hàm phi tuyến, chỉ giữ phép lan truyền tuyến tính rồi lấy tổng có trọng số qua các lớp. Tác giả báo cáo tốt hơn NGCF khoảng 16% (tương đối).
- **Áp dụng:** **không dùng được cho test.** Isolate test không có cạnh nào, nên embedding của nó chỉ đến từ đặc trưng nội dung. Khi đó GC-MC quy về đúng mô hình hiện tại.
- **Bài học giữ lại:** LightGCN cho thấy phép biến đổi phi tuyến trên đồ thị thường không cần. Điều này khớp với kết quả G1 v2: truyền tin làm hại chứ không giúp.

### 2.2. Inductive matrix completion (IMC) với đặc trưng phụ

- **IMC** (Jain & Dhillon 2013; ứng dụng gene–bệnh: Natarajan & Dhillon, *Bioinformatics* 2014): \(\hat r_{ij} = x_i^\top W H^\top y_j\), học trên đặc trưng của cả hai phía. Mô hình dự đoán được cho bệnh không có trong train, điều mà matrix completion truyền thống và các phương pháp dựa trên mạng không làm được. **Deep IMC** (DIMC) thay hai phép chiếu tuyến tính bằng mạng nơ-ron.
- **Áp dụng:** đây là **tên gọi đúng nhất cho mô hình hiện tại**: DIMC với nhãn khoảng. Nên trích IMC/DIMC thay vì GC-MC khi mô tả kiến trúc.

### 2.3. Cold-start bằng nội dung: DropoutNet, CLCRec, Heater

- **DropoutNet** (Volkovs và cộng sự, NeurIPS 2017) coi cold-start là bài toán thiếu dữ liệu đầu vào. Khi huấn luyện, phần đầu vào sở thích (embedding học từ tương tác) bị che ngẫu nhiên, còn đặc trưng nội dung giữ nguyên. Nhờ đó một mô hình phục vụ được cả user cũ lẫn user mới.
- **CLCRec** (2021) dùng học tương phản giữa embedding cộng tác và embedding nội dung. **Heater** (ràng buộc embedding nội dung gần embedding cộng tác) chỉ xuất hiện như baseline trong các bài tìm được; chưa đọc bài gốc.
- **Áp dụng trong thiết lập chính:** không có thành phần cộng tác ở test, nên DropoutNet không thêm gì.
- **Áp dụng trong thí nghiệm phụ:** đây là **cách cài đặt gọn nhất**. Đầu vào gồm \(z_i\) và vector MIC đã đo (có mask). Khi huấn luyện, che ngẫu nhiên các thuốc trong vector đó. Khi đánh giá, chỉ mở các thuốc của panel đã khóa. Cùng một mô hình chạy được cả chế độ "chỉ genome" (che hết) và "genome + panel".

### 2.4. Matrix completion inductive dựa trên đồ thị: IGMC

- **IGMC** (Zhang & Chen, ICLR 2020) lấy đồ thị con bao quanh 1 bước quanh cặp (user, item), gán nhãn node theo vai trò, rồi dùng GNN hồi quy rating. Mô hình không học embedding riêng cho từng user, nên chuyển được sang user mới mà không cần huấn luyện lại. Khi huấn luyện phải xóa cạnh đích khỏi đồ thị con.
- **Giới hạn, tác giả tự nêu:** IGMC **không giải quyết cold-start cực đoan**, vì đồ thị con của user không có tương tác nào sẽ rỗng.
- **Áp dụng:** chỉ trong thí nghiệm phụ. Đồ thị con của isolate test gồm các thuốc trong panel và những isolate train có MIC ở các thuốc đó. Cần lưu ý đồ thị con này kéo isolate train vào, gần giống G7. Không được tạo cạnh isolate–isolate dựa trên genome.

### 2.5. Meta-learning cho user mới: MeLU, TCRP

- **MeLU** (Lee và cộng sự, KDD 2019) dùng MAML để cá nhân hóa mô hình từ vài tương tác của user mới. Bài cũng đề xuất chiến lược chọn *evidence candidates*, tức nên hỏi user mới về item nào trước, thay cho cách hỏi item phổ biến. Trong đồ án, câu hỏi này tương ứng với **nên đo thuốc nào trước**.
- **TCRP** (Ma và cộng sự, *Nature Cancer* 2021) là tiền lệ cùng ý trong dự đoán đáp ứng thuốc: học few-shot trên dòng tế bào, rồi tinh chỉnh với vài mẫu cho mô / bệnh nhân mới. So và cộng sự (2023, *Nature Machine Intelligence*) đã kiểm tra tái lập kết quả này.
- **Áp dụng:** với 20 thuốc và panel 2–3 thuốc, mỗi isolate chỉ có 2–3 "shot". Fine-tune theo từng isolate kiểu MAML dễ overfit. Ưu tiên DropoutNet (2.3), chỉ thử MeLU nếu còn thời gian.

### 2.6. Chọn thuốc cần đo: active matrix completion

- Sun & Murphy (*Bioinformatics* 2021) làm matrix completion cho đáp ứng thuốc dạng phân loại, chọn ô cần đo bằng uncertainty sampling. Các bài drug–target dùng ma trận dự đoán đầy đủ để chọn nhãn cần hỏi tiếp.
- **Áp dụng:** câu hỏi "thuốc nào nên đo để dự đoán các thuốc còn lại tốt nhất" có ý nghĩa lâm sàng. Nhưng nếu chọn panel theo dữ liệu thì **panel phải được chọn trên train/validation**, rồi khóa trước khi chạy test. Đây là phân tích bổ sung, không thay panel lâm sàng đã khóa.

---

## 3. Tiền lệ trong sinh học

### Dự đoán đáp ứng thuốc ung thư (dòng tế bào × thuốc)

Đây là tương tự gần nhất về cấu trúc, và nhiều bài nói thẳng "dòng tế bào là user, thuốc là item":

- **CaDRReS** (Suphavilai và cộng sự): chiếu dòng tế bào và thuốc vào cùng một không gian dược-di truyền ẩn, dự đoán được cho dòng tế bào / bệnh nhân chưa gặp. Đây là thiết lập cold-start giống đồ án.
- **DSPLMF** (Emdadi & Eslahchi, *Front. Genet.* 2020): logistic MF có điều chuẩn bằng độ tương đồng dòng tế bào (biểu hiện, đột biến, CNV) và độ tương đồng thuốc (cấu trúc hóa học). Đánh giá trên GDSC và CCLE.
- **DEERS:** recommender nơ-ron với autoencoder cho hai phía, báo cáo R = 0,82 trên dòng tế bào chưa gặp.

### AMR

- **De Waele, Menschaert, Waegeman** (*eLife* 13, 2024): recommender hai nhánh, nhánh phổ MALDI-TOF và nhánh thuốc, trên DRIAMS. Tốt hơn các mô hình riêng theo loài/thuốc, và fine-tune được sang dữ liệu của lab khác. Có code (`maldi-nn`). Phản biện chỉ ra mô hình không giải thích được đặc trưng nào liên quan đến kháng. Đồ án trả lời được điểm này bằng attention trên gene.
- **Seraj & Zare-Mirakabad** (hội nghị tin sinh học Iran; trang nhóm ghi 2024, Civilica ghi năm 1401 tức 2022–2023): CMF cho *A. baumannii* gồm ma trận kiểu hình, ma trận tương đồng vi khuẩn và ma trận tương đồng kháng sinh; 12 thuốc; CV 5 fold, accuracy 81,5%, AUC 0,80. Không có toàn văn. **Đánh giá theo CV ngẫu nhiên, không giữ riêng dòng.**
- **Inda-Díaz và cộng sự** (bioRxiv 2023, sau đăng ở *mBio*): transformer dự đoán kết quả kháng sinh đồ của thuốc **chưa được làm**, từ các kết quả đã có và dữ liệu bệnh nhân. Dùng khoảng 3 triệu kết quả AST của *E. coli* máu từ 30 nước châu Âu, kèm conformal prediction. Bản đăng báo cáo major error trung bình < 5% cho quinolone, cephalosporin và carbapenem. Đây là **đối chứng trực tiếp cho thí nghiệm phụ**: không dùng genome, chỉ dùng panel.
- **Corbin và cộng sự** (2020, EHR Stanford): suy ra nhạy cảm với cephalosporin thế hệ mới từ thế hệ cũ. Cho thấy một phần lợi ích của panel đến từ những cặp thuốc gần như trùng nhau.

---

## 4. Thiết kế thí nghiệm phụ: panel tối thiểu đã đo

### 4.1. Khóa panel trước

- Panel chọn theo tình huống lâm sàng và **ghi vào file trước khi chạy**. Tối đa hai panel để tránh chọn panel theo kết quả.
- **Lưu ý về ví dụ ampicillin + ceftriaxone + ciprofloxacin.** Trong dữ liệu, ampicillin có 1.598/1.629 nhãn là `>16`, nên gần như là hằng số. *K. pneumoniae* vốn kháng ampicillin tự nhiên (SHV chromosome), nên đưa ampicillin vào panel hầu như không thêm thông tin. Nếu giữ ampicillin vì lý do lâm sàng (thực tế lab có đo), phải ghi rõ trong báo cáo rằng panel thực chất chỉ có hai thuốc mang thông tin. Việc chọn panel thuộc về người làm đồ án và thầy hướng dẫn. File này chỉ nêu số liệu.

### 4.2. Cấu hình so sánh

Mọi cấu hình đánh giá trên **cùng tập thuốc đích** (20 thuốc trừ các thuốc trong panel), cùng split giữ riêng dòng, ba seed 42–44.

| # | Cấu hình | Đầu vào | Vai trò |
|---|---|---|---|
| R0 | Mô hình chính hiện tại | Genome | Mốc cold-start |
| R1 | Chỉ panel | MIC của panel (khoảng, mã hóa cận dưới/cận trên + cờ cắt) | Kiểu Inda-Díaz. Cho biết panel một mình làm được bao nhiêu |
| R2 | Genome + panel, kiểu DropoutNet | \(z_i\) + MIC panel có mask, che ngẫu nhiên khi huấn luyện | Cấu hình chính của thí nghiệm phụ |
| R3 | XGBoost (M2) + đặc trưng panel | Đặc trưng M2 + MIC panel | Đối chứng mạnh, không dùng mạng nơ-ron |
| R4 (tùy chọn) | IGMC | Đồ thị con isolate–thuốc quanh panel | Chỉ chạy nếu R2 thắng R1 rõ |

### 4.3. Cách đọc kết quả

- **Genome có thêm thông tin không:** so R2 với R1. Nếu R2 ≈ R1 thì phần lớn lợi ích đến từ tương quan giữa các thuốc, không đến từ genome.
- **Tách theo quan hệ với panel:** báo cáo riêng (a) thuốc **cùng nhóm** với thuốc trong panel (ví dụ ceftriaxone → cefazolin/ceftazidime; ciprofloxacin → levofloxacin) và (b) thuốc **khác nhóm** (carbapenem, aminoglycoside, nitrofurantoin, tetracycline, trimethoprim–sulfamethoxazole). Cải thiện ở nhóm (a) là chuyện đương nhiên; nhóm (b) mới cho thấy mô hình học được gì.
- **Chỉ số:** macro NLL theo thuốc, kèm **VME/ME** theo breakpoint cho từng thuốc, theo quy ước báo cáo. Nitrofurantoin chỉ tính trên các isolate có nhãn và ghi chú MNAR.
- **Rò rỉ:** MIC panel chỉ là đầu vào, không bao giờ là đích. Che ngẫu nhiên chỉ áp dụng trên train. Validation dùng đúng panel đã khóa.

---

## 5. Thí nghiệm nhỏ trong thiết lập chính: cách ghép hai tháp

Đây là ý duy nhất trong mục 1a áp dụng thẳng vào kết quả chính:

- **Tích vô hướng:** \(\mu_{id} = b_d + \langle f(z_i), g(e_d)\rangle\), giống De Waele 2024 và MF cổ điển.
- **Song tuyến:** \(\mu_{id} = b_d + f(z_i)^\top W g(e_d)\), giống IMC.
- **MLP trên concat:** cấu hình hiện tại.

Theo trí nhớ (chưa tìm lại được bài), Rendle và cộng sự (RecSys 2020, *Neural Collaborative Filtering vs. Matrix Factorization Revisited*) cho thấy tích vô hướng thường không thua MLP khi tinh chỉnh công bằng. Thí nghiệm này rẻ: chỉ đổi head, giữ nguyên encoder và pooling. Chạy trên cả 20 thuốc. Tích vô hướng có thêm lợi ích diễn giải: \(f(z_i)\) và \(g(e_d)\) nằm trong cùng một không gian, nên vẽ được thuốc và isolate trên cùng một hình.

---

## 6. Không làm

- GC-MC/LightGCN transductive có isolate test trong đồ thị: test không có cạnh, và dễ vô tình dùng nhãn test.
- Đồ thị isolate–isolate (G7) hoặc label propagation: rò thông tin dòng.
- MF-MNAR đầy đủ: độ phủ 97%, không đáng công.

## 7. Thứ tự đề xuất

| Thứ tự | Việc | Thiết lập | Chi phí |
|---|---|---|---|
| 1 | Đổi cách ghép tháp (dot / bilinear / MLP) | Chính | Thấp |
| 2 | Viết phần ánh xạ recommender/IMC trong báo cáo, kèm số liệu độ phủ, mức cắt và MNAR | Trình bày | Thấp |
| 3 | Thí nghiệm phụ R0–R3 với panel đã khóa | Phụ | Trung bình |
| 4 | IGMC (R4), MeLU, chọn panel bằng active learning | Phụ | Cao |

## Nguồn

**Recommender**
- [GC-MC, van den Berg, Kipf, Welling 2017](https://arxiv.org/abs/1706.02263)
- [LightGCN, SIGIR 2020](https://arxiv.org/abs/2002.02126)
- [IGMC, ICLR 2020](https://arxiv.org/abs/1904.12058) · [code IGMC](https://github.com/muhanzhang/IGMC)
- [IMC cho gene–bệnh, Natarajan & Dhillon, Bioinformatics 2014](https://www.cs.utexas.edu/users/inderjit/public_papers/imc_bioinformatics14.pdf) · [phần mềm IMC](https://bigdata.oden.utexas.edu/software/inductive-matrix-completion/) · [Deep IMC](https://ieeexplore.ieee.org/document/8983275)
- [DropoutNet, NeurIPS 2017](https://proceedings.neurips.cc/paper/2017/file/dbd22ba3bd0df8f385bdac3e9f8be207-Paper.pdf) · [CLCRec](https://arxiv.org/pdf/2107.05315)
- [MeLU, KDD 2019](https://arxiv.org/abs/1908.00413)
- [OrdNMF, ICML 2020](https://proceedings.mlr.press/v119/gouvert20a.html) · [MF-MNAR, ICML 2014](https://jmhl.org/wp-content/uploads/2014/05/missingdataicml2014.pdf)
- [Active matrix completion, Sun & Murphy (slide)](https://realworldml.github.io/files/slides/15_An_Improved_Matrix_Completion_Algorithm_For_Categorical_Variables_Application_to_Active_Learning_of_Drug_Responses.pdf) · [Matrix completion with queries](https://arxiv.org/pdf/1705.00399)

**Đáp ứng thuốc ung thư**
- [DSPLMF, Front. Genet. 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7056895/) · [CaDRReS (bioRxiv)](https://www.biorxiv.org/content/10.1101/215327v1.full.pdf)
- [TCRP, Nature Cancer 2021](https://research.tudelft.nl/en/publications/few-shot-learning-creates-predictive-models-of-drug-response-that) · [Reusability report, NMI 2023](https://www.nature.com/articles/s42256-023-00688-4)

**AMR**
- [De Waele và cộng sự, eLife 2024](https://elifesciences.org/articles/93242) · [phản biện](https://elifesciences.org/articles/93242/peer-reviews)
- [CMF cho *A. baumannii*](https://bioinformatics.aut.ac.ir/publication/2024-seraj-antimicrobial-resistance-prediction-in-acinetobacter-baumannii-using-collaborative-matrix-factorization/) · [Civilica](https://civilica.com/doc/1848054)
- [Inda-Díaz và cộng sự, transformer cho AST (bioRxiv)](https://www.biorxiv.org/content/10.1101/2023.05.09.539832v1) · [bản đăng](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12892988/)
- [Corbin và cộng sự 2020, EHR](https://pmc.ncbi.nlm.nih.gov/articles/PMC7233062)
- [Selective/cascade reporting và antibiogram (2023)](https://aminer.org/pub/643bd2bf0746dc40e3169463/selective-and-cascade-reporting-of-antimicrobial-susceptibility-testing-results-and-its-impact)

**Ghi theo trí nhớ, cần kiểm tra trước khi trích:** Heater (cơ chế cụ thể), Rendle và cộng sự RecSys 2020 (NCF vs MF), Jain & Dhillon 2013 (bài lý thuyết IMC), DEERS (tên tác giả).
