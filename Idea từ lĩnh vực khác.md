# Ý tưởng đồ thị từ các lĩnh vực khác

Cập nhật: **12/11/2026**. Bổ sung cho [tài liệu 03: mô hình và kết quả](docs/03_MO_HINH_KET_QUA.md).

Theo gợi ý của thầy hướng dẫn: tìm ý tưởng ở các bài toán ngoài học sâu cho tin sinh học, như mạng xã hội, hệ gợi ý, quảng cáo, thị giác máy tính, NLP và phát hiện gian lận. Mỗi ý dưới đây nêu bài toán gốc, phần tương ứng trong đồ án, cách áp dụng và đối chứng cần có. Các ý được chọn theo bốn vấn đề đã đo được trong kế hoạch:

- **(P1) Truyền tin làm mất tín hiệu gene riêng.** Ở G1 v2, cạnh thật làm cosine giữa hai gene kề nhau tăng từ khoảng 0,39 lên 0,75–0,91, và attention của meropenem trên KPC giảm từ 0,067 về 0,000.
- **(P2) Gene quyết định rất ít so với khoảng 5.000 protein mỗi isolate.** Mean/max pooling dễ làm loãng tín hiệu.
- **(P3) Học chung 20 thuốc có lợi khác nhau theo thuốc.** Cạnh thật làm hại carbapenem nhưng giúp tobramycin và ciprofloxacin. One-hot theo nhóm kém (+0,144), fingerprint tốt hơn (−0,055).
- **(P4) Đánh giá chính là dòng chưa gặp.** ST258/ST307 (60% cohort) nằm hết trong train của split ST.

Mọi thử nghiệm theo quy ước của kế hoạch: chạy trên **cả 20 thuốc**, chỉ số chính là macro NLL theo thuốc, ba seed 42–44, phân tầng theo nhóm thuốc và gene cơ chế, và chọn cấu hình trên validation, không dùng test.

---

## 1. Hệ gợi ý và quảng cáo (recommender, CTR)

### 1a. Isolate là user, thuốc là item, MIC là rating

> Chi tiết, số liệu kiểm tra và thiết kế thí nghiệm: [Idea 1a - Recommender isolate x thuoc.md](Idea%201a%20-%20Recommender%20isolate%20x%20thuoc.md).

- **Bài toán gốc:** điền ma trận rating user × item còn thiếu ô. GC-MC coi việc này là dự đoán cạnh có nhãn trên đồ thị hai phía, đặc trưng nội dung đưa vào làm đặc trưng node. LightGCN là bản đơn giản hóa. IGMC là bản inductive.
- **Tương ứng:** bảng MIC 1.630 × 20 thiếu ô (nitrofurantoin chỉ khoảng 55% isolate có nhãn). Đặc trưng isolate là vector genome \(z_i\), đặc trưng thuốc là fingerprint hoặc embedding.
- **Nhận xét:** head hiện tại (vector isolate kết hợp fingerprint thuốc) **về bản chất đã là recommender hai tháp**. Cách nhìn này giúp trình bày và trích dẫn, không đòi kiến trúc mới.
- **Tiền lệ trong AMR:**
  - De Waele và cộng sự (eLife 2024): recommender hai nhánh từ phổ MALDI-TOF, ghép embedding phổ và embedding thuốc bằng tích vô hướng. Tốt hơn các mô hình riêng theo loài/thuốc.
  - Collaborative matrix factorization cho *A. baumannii*: vi khuẩn là vector có/không gene, kháng sinh là fingerprint, kết hợp ma trận tương đồng vi khuẩn và thuốc, cho 12 thuốc.
- **Giới hạn: test là cold-start hoàn toàn.** Isolate test không có nhãn nào. GC-MC và LightGCN là transductive. IGMC tuy inductive nhưng vẫn cần user có vài tương tác, nên **không giải quyết được dòng chưa gặp**. Truyền tin trên đồ thị isolate–thuốc chỉ giúp phía thuốc. Đồ thị isolate–isolate (G7) dễ rò thông tin dòng; không dùng.
- **Thí nghiệm phụ (không thay kết quả chính):** giả sử phòng lab đã đo một bảng tối thiểu, dự đoán các thuốc còn lại. Bảng này phải khóa trước theo tình huống lâm sàng, ví dụ ampicillin + ceftriaxone + ciprofloxacin, không chọn ngẫu nhiên. Ở thiết lập này, các ý tưởng kiểu IGMC dùng được thật.

### 1b. Target attention: Deep Interest Network (DIN, KDD 2018)

- **Bài toán gốc:** user có hàng nghìn hành vi trong lịch sử. Hành vi nào quan trọng tùy món hàng đang xét, nên trọng số được tính lại theo từng món.
- **Tương ứng (P2):** protein là lịch sử, thuốc là món hàng. Attention pooling theo thuốc của G1 v2 chính là ý này.
- **Lấy được gì:** "activation unit" cho thuốc tương tác trực tiếp với từng protein (ghép vector thuốc, vector protein và tích của chúng qua một MLP), thay vì một vector truy vấn cố định. Các bản sau (DIEN, BST, ETA) có kỹ thuật cho chuỗi rất dài.
- **Đối chứng:** attention theo thuốc hiện có (0,669).

### 1c. Học đa nhiệm: MMoE (KDD 2018), PLE (RecSys 2020)

- **Bài toán gốc:** dự đoán đồng thời click, mua hàng, thời gian xem. Gặp *negative transfer* và *seesaw* (nhiệm vụ này tốt lên thì nhiệm vụ kia tệ đi).
- **Tương ứng (P3):** 20 thuốc là 20 nhiệm vụ. Kết quả G1 v2 cho thấy seesaw giữa carbapenem và aminoglycoside/fluoroquinolone.
- **Cách áp dụng:** nhiều expert (ví dụ expert nhánh tập, expert nhánh G1), mỗi thuốc một gate softmax chọn expert. PLE tách thêm expert dùng chung và expert riêng theo thuốc.
- **Diễn giải:** giá trị gate theo thuốc trả lời trực tiếp câu hỏi "đồ thị có ích cho nhóm thuốc nào".
- **Đối chứng:** chỉ nhánh tập; nhánh tập + G1 ghép cố định (không gate).

### 1d. Tương tác đặc trưng theo từng mẫu: Fi-GNN (CIKM 2019), AutoInt, DCN-V2

- **Bài toán gốc:** click thường do *tổ hợp* đặc trưng. Fi-GNN coi mỗi trường đặc trưng là một node, các trường tương tác qua cạnh có attention, và cho phép giải thích. AutoInt dùng self-attention, DCN-V2 dùng lớp cross.
- **Tương ứng:** kháng thuốc thường do tổ hợp gene, ví dụ ESBL/AmpC kết hợp mất OmpK36 cho kháng carbapenem khi không có carbapenemase.
- **Cách áp dụng:** node là một **tập nhỏ locus** (gene AMR, porin, bơm đẩy, bộ điều hòa, vài trăm family biến động nhất). Cạnh là đồ thị đầy đủ có attention học được. Trạng thái node (có/không, allele, biến thể, mask) khác nhau theo isolate. Đây là điểm khác STRING, vì cạnh STRING gần như giống nhau ở mọi mẫu.
- **Ràng buộc:** danh sách family biến động chỉ được chọn từ train.
- **Đối chứng:** Factorization Machine, và quan trọng hơn là **M2 (XGBoost)**, vì cây quyết định vốn đã học được tương tác kiểu KPC × mất OmpK36. Fi-GNN chỉ có ý nghĩa nếu tốt hơn M2.

### 1e. Gợi ý dựa trên đồ thị tri thức: KGAT (KDD 2019)

- **Bài toán gốc:** ghép đồ thị user–item với đồ thị tri thức thuộc tính, rồi truyền tin có attention để phân biệt mức quan trọng của láng giềng.
- **Tương ứng:** G3 mở rộng, với đường đi `isolate —có→ blaKPC —thủy phân→ carbapenem —gồm→ meropenem`. Thuốc cũng là node, nên đường gene → cơ chế → thuốc mang tín hiệu riêng cho từng thuốc. Attention trên đường đi dùng để diễn giải. Cạnh thuốc–cơ chế lấy từ CARD/AMRFinder.
- **Lưu ý:** G1 v2 đã có cờ lớp AMRFinder (carbapenem/cephalosporin) trên node, tức một phần đường đi này đã nằm trong đặc trưng. Phải so với cấu hình đó. Đây là dùng tri thức chuyên gia nên phải nêu rõ trong báo cáo.

---

## 2. Mạng xã hội, mạng trích dẫn: dị tính (heterophily) và làm mịn quá mức

- **Bài toán gốc:** trên đồ thị mà hai node nối nhau thường *khác* nhau, GNN thông thường còn kém MLP không dùng cạnh. H2GCN (NeurIPS 2020) đưa ra ba thiết kế:
  1. Tách vector của chính node khỏi vector láng giềng (ego/neighbor separation).
  2. Dùng láng giềng bậc cao.
  3. Ghép biểu diễn của mọi lớp.

  Jumping Knowledge Networks (ICML 2018) nối đầu ra mọi lớp, kể cả lớp 0, tới đầu ra.
- **Tương ứng (P1):** đồ thị bối cảnh gene có tính dị tính, vì blaKPC kề transposase, mà transposase không mang tín hiệu kháng. Chẩn đoán G1 v2 là triệu chứng điển hình.
- **Cách áp dụng:** \(h_p' = [\,h_p \,\|\, \mathrm{AGG}(h_{N(p)})\,]\) thay cho thay thế \(h_p\). Thử 1 lớp và 2 lớp, kèm JK (concat hoặc max qua các lớp). Đây là hướng đã ghi trong kế hoạch; H2GCN và JK cho cơ sở để trích dẫn.
- **Đối chứng:** bộ bốn cấu hình G1 (chỉ nhánh tập, không cạnh, cạnh xáo trộn, cạnh thật), giữ nguyên ngân sách. Kiểm tra lại attention trên node KPC và cosine giữa gene kề nhau.
- **Đọc thêm (chưa kiểm tra chi tiết):** APPNP, GPR-GNN, các khảo sát về oversmoothing.

---

## 3. Thị giác máy tính và giải phẫu bệnh số: Multiple Instance Learning (MIL)

- **Bài toán gốc:** ảnh tiêu bản (whole-slide image) cắt thành hàng nghìn mảnh nhưng chỉ có một nhãn cho cả ảnh, và chỉ vài mảnh chứa khối u.
- **Tương ứng (P2):** genome là "túi" khoảng 5.000 protein, nhãn ở mức isolate, chỉ vài gene quyết định.
- **Các phương pháp:**
  - **Attention-based Deep MIL** (Ilse và cộng sự, ICML 2018): chuẩn của attention pooling; nên thử bản *gated attention*.
  - **CLAM:** attention nhiều nhánh, mỗi lớp một nhánh, tương ứng mỗi thuốc một nhánh.
  - **TransMIL:** thêm tương quan giữa instance và thông tin vị trí. Vị trí tương ứng với vị trí gene trên contig, nên đây là cách khác để đưa bối cảnh G1 vào mà không truyền tin qua cạnh.
- **Set Transformer (ICML 2019):** lớp PMA pooling bằng k seed vector học được. Đặt **k = 20, mỗi thuốc một seed**, là dạng chuẩn của attention theo thuốc, có sẵn code.
- **Vai trò:** làm mốc pooling chuẩn để trích dẫn, so với attention hiện có.

---

## 4. Phân loại văn bản (NLP): genome là văn bản, gene là từ

- **Bài toán gốc:** TextING (ACL 2020) coi mỗi văn bản là một đồ thị riêng, từ là node, cạnh là đồng xuất hiện trong cửa sổ trượt, **mặc định dài 3**. TextGSL gắn nhiều loại cạnh (đồng xuất hiện, cú pháp, ngữ nghĩa).
- **Tương ứng:** gần như đúng G1 (k = 3). Đây là tiền lệ để trích. Các loại cạnh tương ứng là kề nhau trên contig, cùng plasmid và tương đồng trình tự, khớp với G4/G6.
- **Bài học thêm:** trong NLP, các mô hình đồ thị từ (TextGCN, TextING) về sau bị Transformer có mã hóa vị trí vượt qua. Gợi ý một thay thế cho G1: đọc chuỗi gene theo thứ tự trên contig bằng attention và vị trí tương đối, giới hạn trong cửa sổ quanh gene AMR/MGE, thay cho truyền tin qua cạnh. Cách này tránh làm mịn quá mức (P1).

---

## 5. Phân loại đa nhãn trong thị giác máy tính: đồ thị giữa 20 thuốc

- **Bài toán gốc:** ML-GCN (Chen và cộng sự, CVPR 2019) dựng đồ thị có hướng trên các nhãn. GCN biến đồ thị đó thành bộ classifier phụ thuộc lẫn nhau, áp lên vector toàn ảnh. A-GCN học đồ thị tương quan nhãn thích nghi thay cho đồ thị tự thiết kế.
- **Tương ứng (P3):** ảnh là \(z_i\), nhãn là 20 thuốc. Đầu ra của GCN là trọng số head riêng của từng thuốc. Đồ thị chỉ 20 node nên rẻ. Ý này trả lời thẳng câu hỏi số 3 (học chung nhiều thuốc).
- **Lưu ý:**
  - **Cạnh đồng kháng từ train bị nhiễu bởi dòng.** ST258 vừa mang KPC vừa mang nhiều gene kháng khác, nên đồng kháng phản ánh dòng nhiều hơn cơ chế. Ưu tiên cạnh theo nhóm thuốc/cơ chế, hoặc đồ thị học được (A-GCN). Nếu dùng đồng kháng, phải tính trên nhãn có xét cận, không coi `>16` là exact.
  - **Giữ danh tính riêng của từng thuốc trên node** (fingerprint cộng embedding riêng). One-hot theo nhóm đã kém vì không phân biệt được thuốc cùng nhóm.
- **Đối chứng:** fingerprint không có GCN (0,655). Thực tế cần mốc `attn_set` + fingerprint (chưa có ở G1 v2), cộng đối chứng hoán vị tên thuốc.
- **Trạng thái (12/11/2026):** đã cài với đồ thị theo nhóm thuốc dựng sẵn (không dùng đồng kháng từ train) và đầu ra GCN là vector thuốc, không phải bộ phân loại như bản gốc, nên gọi là "lấy cảm hứng từ ML-GCN". Cấu hình `mlgcn_*` trong `mic_gnn/multidrug/`. Kết quả: `mlgcn_class` 0,709, `mlgcn_shuffled` 0,705, `attn_set_molid` 0,723; đồ thị đúng không hơn đồ thị hoán vị (+0,004, CI −0,015 đến 0,023), nên chưa có bằng chứng ML-GCN có ích.

---

## 6. Phát hiện gian lận: lớp hiếm và láng giềng gây nhiễu

- **Bài toán gốc:** CARE-GNN (CIKM 2020) chống kẻ gian lận "ngụy trang" bằng cách kết nối với người bình thường. Mô hình học chọn láng giềng nào nên nghe, theo độ tương đồng có xét nhãn. PC-GNN (2021) xử lý mất cân bằng lớp bằng lấy mẫu cân bằng nhãn.
- **Tương ứng (P1, P2):** gene kháng là lớp hiếm trong khoảng 5.000 protein; IS/transposase là láng giềng gây nhiễu.
- **Cách áp dụng:** chọn hoặc gán trọng số láng giềng có học thay cho cửa sổ k = 3 cố định.

---

## 7. Siêu đồ thị và đồ thị dị thể

- **Hypergraph (HGNN, AAAI 2019; gợi ý theo nhóm như ConsRec, HCR):** một hyperedge nối nhiều node, mã hóa tương quan bậc cao. Một plasmid, integron hay transposon là một hyperedge nối mọi gene nó mang, tự nhiên hơn nối từng cặp. Hợp với G6 và cassette aminoglycoside/dfrA–sul1. Cần dữ liệu plasmid/replicon trước.
- **HGT (đồ thị dị thể):** tham số phụ thuộc loại node và loại cạnh, dùng khi gộp protein, family, plasmid và thuốc vào một đồ thị. Nhiều tham số; với 1.142 isolate train, rủi ro học thuộc cao. Để sau G6.

---

## 8. Tổng quát hóa ngoài phân phối: dòng chưa gặp là một "môi trường" mới

> Chi tiết, số liệu kiểm tra và thiết kế thí nghiệm: [Idea 8 - Tong quat hoa sang dong chua gap.md](Idea%208%20-%20Tong%20quat%20hoa%20sang%20dong%20chua%20gap.md). Kiểm tra 12/11/2026: validation của split `species_qc` có 103/164 isolate ST258 (119/164 có ST đã có trong train), nên mọi số phát triển đến nay là trên dòng đã gặp.

- **Bài toán gốc:** EERM (ICLR 2022) huấn luyện GNN giảm cả trung bình lẫn phương sai rủi ro qua nhiều môi trường, dựa trên giả định kiểu IRM: có một phần thông tin trong \(x\) dự đoán \(y\) ổn định qua các môi trường.
- **Tương ứng (P4):** môi trường là ST hoặc nhóm dòng (đã có từ MLST). Phạt phương sai loss giữa các ST để mô hình học cơ chế thay vì dấu vết dòng. Đây là ý duy nhất nhắm thẳng vào đánh giá chính.
- **Lưu ý:**
  - Các phương pháp kiểu IRM thường không thắng ERM khi so công bằng (*In Search of Lost Domain Generalization*, Gulrajani & Lopez-Paz; ghi theo trí nhớ, cần kiểm tra bài gốc).
  - Bắt đầu bằng phương pháp rẻ: **V-REx** (phạt phương sai loss giữa môi trường) hoặc **GroupDRO**, rồi mới đến EERM.
  - **Cách chọn mô hình quan trọng hơn phương pháp.** Validation phải gồm các ST không có trong train (split `exploratory_lineage_st_seed42`); nếu không, validation sẽ thưởng cho mô hình học dấu vết dòng.
  - Số môi trường rất lệch (ST258/ST307 chiếm 60%, nhiều ST chỉ vài mẫu). Gom các ST nhỏ thành nhóm trước khi tính phạt.

---

## 9. Phân tích sống còn và kinh tế lượng: nhãn bị cắt

Survival analysis (DeepHit, mô hình hazard rời rạc) và mô hình Tobit xử lý đúng loại nhãn `≤`/`>`. Loss hiện tại đã xét cận, nên đây không phải ưu tiên về mô hình. Các chỉ số đánh giá bên đó (C-index, hiệu chuẩn khi có cắt) có thể bổ sung cho NLL.

---

## Ý nên tránh

Label propagation hoặc giả định đồng tính (homophily) kiểu mạng xã hội trên đồ thị isolate–isolate (G7): dễ rò thông tin dòng, chỉ dùng làm đối chiếu rủi ro rò rỉ.

## Thứ tự ưu tiên đề xuất

| Thứ tự | Ý tưởng | Vấn đề nhắm tới | Chi phí | Đối chứng chính |
|---|---|---|---|---|
| 1 | Sửa G1 theo H2GCN/JK (giữ vector gốc, tách kênh láng giềng, 1–2 lớp). **Đã chạy: sửa được thiệt hại nhưng cạnh thật vẫn không hơn không cạnh/xáo trộn** | P1 | Thấp | Bốn cấu hình G1 v2 |
| 2 | Gate theo thuốc kiểu MMoE/PLE trên nhánh tập + nhánh đồ thị | P3 | Thấp | Ghép cố định, chỉ nhánh tập |
| 3 | ML-GCN trên 20 thuốc (cạnh theo nhóm/cơ chế hoặc học được). **Đã chạy 12/11/2026: không thắng đối chứng hoán vị, xem [tài liệu 03, mục 5.4](docs/03_MO_HINH_KET_QUA.md#54-ml-gcn-đồ-thị-giữa-20-thuốc-12112026)** | P3 | Thấp | Fingerprint không GCN |
| 4 | Gated attention MIL / PMA k = 20 làm mốc pooling | P2 | Thấp | Attention hiện có |
| 5 | Fi-GNN/Transformer trên tập locus nhỏ | P2, tương tác | Trung bình | M2 (XGBoost), FM |
| 6 | V-REx/GroupDRO theo ST trên split giữ riêng dòng. **Đề xuất làm ngay sau 1d, bất kể kết quả 1d** (cùng DFR, cân bằng nhóm, chọn mô hình bỏ-một-dòng); xem [Idea 8](Idea%208%20-%20Tong%20quat%20hoa%20sang%20dong%20chua%20gap.md) | P4 | Thấp | ERM cùng split |
| 7 | Transformer theo thứ tự gene trên contig (thay G1) | P1 | Trung bình | G1 cạnh thật / xáo trộn |
| 8 | KGAT/G3; hypergraph/G6; HGT | Cơ chế, plasmid | Cao | Cờ lớp AMRFinder trên node |
| Phụ | Recommender với bảng thuốc tối thiểu đã đo | Ứng dụng | Thấp | Mô hình không biết thuốc nào |

## Nguồn

**Hệ gợi ý và tiền lệ AMR**
- [De Waele và cộng sự, eLife 2024: recommender MALDI-TOF hai nhánh](https://elifesciences.org/articles/93242)
- [Collaborative matrix factorization cho *A. baumannii*](https://bioinformatics.aut.ac.ir/publication/2024-seraj-antimicrobial-resistance-prediction-in-acinetobacter-baumannii-using-collaborative-matrix-factorization/)
- [IGMC, ICLR 2020](https://arxiv.org/pdf/1904.12058.pdf) · [IMC-GAE](https://arxiv.org/pdf/2108.11124) · [Khảo sát recommender inductive](https://arxiv.org/pdf/2211.06365)
- [DIN, KDD 2018](https://arxiv.org/abs/1706.06978v4) · [DGIN](https://arxiv.org/html/2311.10764v2) · [ETA (tóm tắt)](https://www.besthub.dev/articles/efficient-target-attention-eta-for-long-term-user-behavior-modeling-in-click-through-rate-prediction-df2f393fbd41)
- [PLE, RecSys 2020](https://csse.szu.edu.cn/staff/panwk/recommendation/IRT-SupplementaryInformation-MTR/PLE.pdf) · [torch-rechub: MMoE/PLE](https://datawhalechina.github.io/torch-rechub/models/mtl.html) · [Ghi chú MTL trong recsys](https://allyoushawn.github.io/docs/ml_misc/mtl_recsys)
- [Fi-GNN, CIKM 2019](https://arxiv.org/pdf/1910.05552) · [code Fi-GNN](https://github.com/CRIPAC-DIG/Fi_GNNs)
- [AutoInt](https://arxiv.org/pdf/1810.11921) · [DCN V2 (tóm tắt)](https://lukesalamone.github.io/posts/deep-cross-net-v2)
- [KGAT, KDD 2019](https://arxiv.org/abs/1905.07854)

**Đồ thị dị tính, làm mịn quá mức**
- [H2GCN, NeurIPS 2020](https://proceedings.nips.cc/paper_files/paper/2020/file/58ae23d878a47004366189884c2f8440-Paper.pdf) · [arXiv 2006.11468](https://arxiv.org/abs/2006.11468)
- [JK-Net, ICML 2018](https://proceedings.mlr.press/v80/xu18c.html) · [Oversmoothing và deep supervision](https://arxiv.org/pdf/2202.12508)

**MIL và tập hợp**
- [Attention-based Deep MIL, ICML 2018](https://mlanthology.org/icml/2018/ilse2018icml-attentionbased) · [TransMIL](https://arxiv.org/pdf/2106.00908.pdf) · [Khảo sát MIL cho ảnh tiêu bản](https://arxiv.org/pdf/2408.09476)
- [Set Transformer, ICML 2019](https://arxiv.org/pdf/1810.00825)

**NLP**
- [TextING, ACL 2020](https://arxiv.org/pdf/2004.13826) · [code TextING](https://github.com/CRIPAC-DIG/TextING) · [Khảo sát GNN cho phân loại văn bản](https://arxiv.org/pdf/2304.11534)

**Gian lận, siêu đồ thị, ngoài phân phối, sống còn**
- [CARE-GNN, CIKM 2020](https://api.emergentmind.com/papers/2008.08692) · [CARE-GNN (BUAA)](https://research.buaa.edu.cn/en/publications/enhancing-graph-neural-network-based-fraud-detectors-against-camo/)
- [HGNN](https://alphaxiv.org/abs/1809.09401) · [ConsRec](https://arxiv.org/pdf/2302.03555) · [SHGCN](https://arxiv.org/abs/2111.03344v1)
- [EERM, ICLR 2022](https://arxiv.org/abs/2202.02466v5)
- [Deep Learning for Survival Analysis: A Review](https://arxiv.org/pdf/2305.14961)

**Chưa có trong kết quả tìm kiếm, ghi theo trí nhớ, cần kiểm tra bài gốc trước khi trích:** ML-GCN (Chen và cộng sự, CVPR 2019), A-GCN, HGT (Hu và cộng sự, WWW 2020), V-REx, GroupDRO, *In Search of Lost Domain Generalization* (Gulrajani & Lopez-Paz), CLAM, TextGSL, PC-GNN (Liu và cộng sự, WWW 2021).
