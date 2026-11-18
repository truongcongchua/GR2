# 1d. Tương tác đặc trưng kiểu CTR trên một tập locus nhỏ

Cập nhật: **12/11/2026**. Mục con của [Idea từ lĩnh vực khác](Idea%20từ%20lĩnh%20vực%20khác.md), mục 1d. File tổng giữ bản tóm tắt; file này ghi lý do chọn hướng, tài liệu của lĩnh vực dự đoán CTR, số liệu kiểm tra trên dữ liệu và thiết kế thí nghiệm.

## Tóm tắt

__SUMMARY__

---

## 0. Vì sao chọn hướng này sau khi dừng G1 và ML-GCN

Các đồ thị đã thử có chung một điểm yếu: **cạnh gần như giống nhau ở mọi isolate**.

- STRING: khoảng 46% cạnh family–family có mặt ở ≥ 90% isolate, và nhánh chỉ thấy khoảng 65 protein, không có carbapenemase.
- G1: bối cảnh quanh KPC chỉ có 40 dạng, hai dạng chính là cùng một transposon. Cạnh thật không hơn cạnh xáo trộn ở mọi biến thể (`gate2ir_real` − `gate2ir_noedges` = +0,015).
- ML-GCN: đồ thị 20 thuốc giống hệt nhau ở mọi isolate; đồ thị đúng không hơn đồ thị hoán vị (+0,004).

Khi cạnh là hằng số, truyền tin chỉ là thêm một phép biến đổi cố định, nên không mang thông tin riêng của từng mẫu. Hướng 1d đổi chỗ: **cấu trúc tương tác học được và giống nhau, còn trạng thái node (có/không gene, có/không đột biến) khác nhau theo isolate.** Đây cũng là câu hỏi RQ1 của [T2-v2](T2-v2.md): tương tác giữa các yếu tố biến đổi có thêm thông tin cho MIC không.

So với các hướng còn lại:

| Hướng | Lý do không làm trước |
|---|---|
| G1 tiếp (JK, H2GCN gốc) | Đã dừng theo quyết định 12/11; cạnh thật không hơn đối chứng |
| G2 Panaroo | Cạnh lại là kề nhau trên pangenome, cùng loại thông tin với G1; phải dựng lại theo split cuối |
| G3 tri thức cơ chế | Nhỏ, hợp số mẫu ít. **Gộp vào 1d** làm biến thể có cạnh tiên nghiệm (mục 5) |
| G4 STRING mở rộng | Chi phí BLASTp toàn inventory; STRING đã cho kết quả âm |
| G5, G7 | Dễ rò thông tin dòng |
| G6 plasmid | Tiềm năng cao nhưng cần công cụ gom plasmid trước; để sau |
| 1b DIN, 3 MIL/PMA | Attention theo thuốc đã ngang mean/max (−0,004), ít chỗ để cải thiện |
| 1c MMoE/PLE | Các expert hiện có (nhánh tập, nhánh G1) không khác nhau về thông tin; chỉ đáng làm khi có một nhánh mới mang tín hiệu riêng, ví dụ nhánh locus của 1d |
| 8 V-REx/GroupDRO | Rẻ và nhắm thẳng đánh giá chính. **Làm song song** khi đã có mốc trên split giữ riêng dòng (mục 6) |

---

## 1. Ánh xạ bài toán

| Dự đoán CTR | Đồ án |
|---|---|
| Một lượt hiển thị quảng cáo | Một cặp (isolate, thuốc) |
| Trường đặc trưng (field): tuổi, giới, ID quảng cáo… | Locus: một gene AMR, một vị trí đột biến (gyrA S83, parC S80, ompK36 L3…), một porin |
| Giá trị của trường | Trạng thái của locus trong isolate: có/không, allele, loại đột biến |
| Tương tác bậc 2, bậc cao | Tổ hợp cơ chế: gyrA + parC; ESBL/AmpC + mất porin; aac(6')-Ib-cr + qnr |
| Click/không click (log loss) | log₂ MIC có cận (NLL có xét cận) |
| Đặc trưng ngữ cảnh của quảng cáo | Vector thuốc (one-hot hoặc fingerprint) |

Hai điểm khác dữ liệu CTR, quyết định cách chọn mô hình:

- **Quy mô:** CTR có hàng triệu đến hàng tỉ mẫu, hàng triệu giá trị đặc trưng thưa. Đồ án có 1.142 isolate train và vài trăm locus. Các mô hình CTR nhiều tham số dễ học thuộc ở đây.
- **Tương tác có thật về sinh học, nhưng không phải lúc nào cũng cần mô hình tương tác.** Nhiều tương tác là "ngưỡng" (đủ 2 đột biến QRDR thì kháng), mà cây quyết định và MLP học được dễ dàng.

---

## 2. Kiểm tra trên dữ liệu

__DATA__

---

## 3. Các họ phương pháp trong lĩnh vực CTR

### 3.1. Tương tác bậc 2 tường minh: FM, FFM, FiBiNET

- **Factorization Machine** (Rendle, ICDM 2010): \(\hat y = b + \sum_j w_j x_j + \sum_{j<k} \langle v_j, v_k\rangle x_j x_k\). Mỗi đặc trưng có một vector ẩn, nên ước lượng được tương tác của cặp hiếm gặp cùng nhau. FFM cho mỗi đặc trưng một vector riêng theo từng trường đối tác; tốn bộ nhớ.
- **FiBiNET** (RecSys 2019): lớp SENET học trọng số quan trọng cho từng trường theo mẫu, rồi lớp song tuyến \(v_j^\top W v_k\) thay tích vô hướng. Tác giả báo cáo bản sâu tốt hơn DeepFM, xDeepFM trên Criteo và Avazu.
- **Áp dụng:** FM theo thuốc là mốc tương tác rẻ nhất; cài thử ở mục 2. Trọng số SENET theo isolate tương ứng câu hỏi "locus nào quan trọng với isolate này".

### 3.2. Tương tác bậc cao tường minh: DCN, DCN-V2, xDeepFM, GDCN

- **DCN-V2** (Wang và cộng sự, WWW 2021): lớp cross \(x_{l+1} = x_0 \odot (W_l x_l + b_l) + x_l\). Mỗi lớp tăng bậc tương tác thêm 1. Có bản mixture of low-rank rẻ hơn khoảng 30%. Tác giả báo cáo thắng các mô hình cùng thời sau khi tinh chỉnh kỹ, và đã dùng trong hệ thống của Google. Mức hơn trên Criteo nhỏ (log loss 0,4406 so với 0,4420 của AutoInt+, theo một bản tóm tắt; cần kiểm tra lại trong bài gốc).
- **xDeepFM** (KDD 2018): Compressed Interaction Network, tương tác ở mức vector. Chưa đọc bài gốc.
- **GDCN** (Wang và cộng sự, CIKM 2023): thêm cổng thông tin ở mỗi bậc để lọc tương tác không có ích, và giảm chiều embedding theo mức quan trọng của trường.
- **Áp dụng:** cổng của GDCN cùng tinh thần với cổng đã thử ở G1 (`gate2ir`), là thứ duy nhất ở G1 có dấu hiệu tốt (−0,032 so với `attn_noedges`, seed 44 ngược dấu). Lớp cross 2–3 bậc đủ cho các tổ hợp cơ chế đã biết (gyrA + parC + qnr là bậc 3).

### 3.3. Tương tác qua attention hoặc đồ thị: AutoInt, Fi-GNN

- **AutoInt** (Song và cộng sự, CIKM 2019): self-attention nhiều head trên embedding các trường. Nhiều lớp chồng lên cho tương tác bậc cao. Trọng số attention cho biết mô hình dựa vào tổ hợp nào.
- **Fi-GNN** (Li và cộng sự, CIKM 2019): mỗi trường là một node của đồ thị đầy đủ, cạnh có attention học được, node cập nhật bằng GRU qua nhiều bước. Trọng số cạnh đọc như mức quan trọng của tương tác, trọng số node như mức quan trọng của trường. Có trong thư viện FuxiCTR.
- **Áp dụng:** đây là phần "đồ thị" của hướng 1d, và là điểm khác G1: node là locus có trạng thái theo isolate, cạnh học được chứ không lấy từ vị trí trên contig. Mỗi isolate chỉ có vài chục locus "bật", nên đồ thị nhỏ. Đối chứng bắt buộc: cùng mô hình với attention bị cố định đều (không học cạnh).

### 3.4. Mô hình hai luồng đơn giản: FinalMLP

- **FinalMLP** (Mao và cộng sự, AAAI 2023): hai MLP song song có cổng chọn đặc trưng, ghép bằng song tuyến. Thông điệp của bài: **một MLP được tinh chỉnh tốt đã rất mạnh**, nhiều mô hình tương tác phức tạp không hơn.
- **Áp dụng:** MLP trên cùng tập locus là mốc nơ-ron phải thắng trước khi nói tới tương tác tường minh.

### 3.5. Bài học về đánh giá: BARS/FuxiCTR

- **Open Benchmarking for CTR** (Zhu và cộng sự, CIKM 2021): chạy lại 24 mô hình trên Criteo và Avazu trong cùng khung, hơn 4.600 thí nghiệm. Kết luận: khác biệt giữa nhiều mô hình **nhỏ hơn bài gốc báo cáo**, có lúc ngược với bài gốc.
- **Áp dụng:** cùng ngân sách tinh chỉnh cho mọi mô hình, kể cả mốc. Ở đồ án, seed sd 0,03–0,07, nên cần CV nhiều fold (mục 4.4). Mô hình trên locus nhỏ rất rẻ nên làm được.

### 3.6. Ngoài CTR: dữ liệu bảng và phát hiện tương tác

- **Cây vẫn mạnh trên dữ liệu bảng cỡ vừa** (Grinsztajn, Oyallon, Varoquaux, NeurIPS 2022, 45 bộ dữ liệu khoảng 10.000 mẫu). Lý do tác giả nêu: mạng nơ-ron kém bền với đặc trưng không mang thông tin và khó học hàm không trơn. Dữ liệu locus (nhị phân, có ngưỡng) đúng là loại này. Một nghiên cứu sau cho kết quả ngược lại với bộ dữ liệu dưới 5.000 mẫu, nên không có kết luận chung; phải đo.
- **XGBoost với nhãn có cận:** objective `survival:aft` (Barnwal, Cho, Hocking, JCGS 2022; có sẵn từ XGBoost 1.2) nhận trực tiếp cận dưới/cận trên, xử lý cả cắt trái, cắt phải và khoảng. Nhờ vậy M2 dùng **cùng loại loss** với mô hình nơ-ron, so sánh công bằng hơn việc đổi nhãn có cận thành giá trị chính xác. `xgboost` chưa có trong môi trường `gr2`; cần cài.
- **Phát hiện tương tác từ mô hình đã học:** Archipelago (Tsang, Rambhatla, Liu, NeurIPS 2020) gán đóng góp cho từng tổ hợp đặc trưng của một dự đoán. Neural Interaction Detection (Tsang và cộng sự, ICLR 2018, ghi theo trí nhớ) đọc tương tác từ trọng số MLP. Dùng để kiểm tra mô hình có học đúng tổ hợp đã biết (gyrA + parC, ESBL + porin) không, thay cho việc đọc attention.

---

## 4. Tiền lệ trong AMR

- **Nguyen và cộng sự** (*Sci Rep* 8:421, 2018): chính bộ dữ liệu của đồ án (1.668 isolate, 20 kháng sinh, BD-Phoenix). XGBoost trên đếm 10-mer. Cây trên k-mer đã học được tương tác nhờ cấu trúc cây; đây là mốc phải trích.
- **Bulman và cộng sự** (*mSystems* 2021): 166 isolate kháng carbapenem, 74% ST258. Hồi quy tuyến tính thấy số bản sao blaKPC và một số đột biến porin gắn với MIC carbapenem cao hơn, đột biến ompK37 gắn với MIC thấp hơn, ESBL không liên quan. **Học máy không cải thiện đáng kể** so với hồi quy, cũng không tìm ra gene mới. Đây là cảnh báo trực tiếp cho hướng 1d: trên một nhóm dòng hẹp, mô hình tương tác có thể không hơn mô hình cộng tính.
- **Bằng chứng sinh học của tương tác:** mất OmpK35/36 cộng ESBL hoặc AmpC (ví dụ blaDHA-1) cho kiểu hình kháng carbapenem khi không có carbapenemase; một đột biến ompK36 làm tăng tác dụng của blaDHA-1 (epistasis). Với quinolone, kháng mức cao cần nhiều đột biến QRDR (gyrA + parC), qnr và aac(6')-Ib-cr cộng thêm.
- **AMR-GNN** (*Nat. Commun.* 2026, *P. aeruginosa*): node là isolate, không phải gene. Tác giả nêu kháng ceftolozane/tazobactam đến từ tương tác nhiều đột biến, và đồ thị xử lý tốt hơn luật. Đồ thị isolate–isolate dễ rò dòng (G7), nên chỉ trích ý "tương tác đột biến", không lấy kiến trúc.
- **DeepMDC** (bioRxiv 2025.11.04.686393): Modern Hopfield Network trên mọi ORF, coi là bài toán MIL; thử meropenem, cefepime, ceftazidime, gentamicin. Gần với nhánh tập hiện tại hơn là với 1d.
- **Chưa tìm thấy** bài nào dùng FM/DCN/AutoInt/Fi-GNN trên tập gene AMR và đột biến để dự đoán MIC. Nếu đúng như vậy, đây là khoảng trống, nhưng cần tìm thêm trước khi viết "chưa có ai làm".

---

## 5. Thiết kế thí nghiệm

### 5.1. Tập locus (chọn trên train)

- **Gene AMR:** cột của ma trận AMRFinder (`result.csv`) có mặt trong train.
- **Đột biến điểm và gene bị phá:** các lời gọi `POINT` và `POINT_DISRUPT` trong file AMRFinder gốc (`result-txt/*_amr.txt`): gyrA, parC, ompK35, ompK36, ramR, acrR, oqxR, mgrB, pmrB… Chỉ giữ biến thể có ít nhất k isolate train (đề xuất k = 5, khóa trước).
- **Mở rộng sau (tùy chọn):** vài trăm family biến động nhất từ `gene_family`, chọn trên train. Đây là chỗ mô hình có thể tìm thấy tương tác ngoài tri thức AMRFinder.
- **Không dùng:** ST, nhóm Mash, hay bất kỳ đặc trưng nào mã hóa dòng.

### 5.2. Cấu hình so sánh

Mọi cấu hình: cả 20 thuốc, NLL có xét cận, macro theo thuốc, cùng tập locus, cùng ngân sách tinh chỉnh (lưới weight decay/dropout nhỏ, chọn trên validation).

| # | Cấu hình | Tương tác | Vai trò |
|---|---|---|---|
| L0 | M0: phân bố train theo thuốc | không | Mốc sàn |
| L1 | Cộng tính theo thuốc: \(\mu_d = b_d + w_d^\top x\) | không | Đo lượng thông tin không cần tương tác |
| L2 | FM theo thuốc (L1 + bậc 2 hạng thấp) | bậc 2 | Mốc tương tác rẻ nhất |
| L3 | MLP chung, đầu ra 2×20 | ẩn | Mốc nơ-ron (FinalMLP: MLP tốt đã mạnh) |
| L4 | XGBoost `survival:aft`, một mô hình mỗi thuốc (M2) | cây | Đối chứng mạnh, cùng loss có cận |
| L5 | DCN-V2/GDCN 2–3 lớp cross + MLP | bậc 2–3 tường minh | Ý chính, loại "cross" |
| L6 | Fi-GNN/AutoInt: locus là token, thuốc là token truy vấn | attention học được | Ý chính, loại "đồ thị" |
| L6-đc | L6 với attention cố định đều | không học cạnh | Đối chứng của L6 |
| L6-G3 | L6 có thêm cạnh tiên nghiệm theo cơ chế (G3: cùng lớp AMRFinder, gene–porin cho β-lactam) | tiên nghiệm | Gộp G3; so với L6 |
| L7 | Nhánh locus tốt nhất + nhánh tập hiện có (`attn_set`), gate theo thuốc kiểu MMoE | ghép | Locus có bổ sung cho toàn bộ protein không |

### 5.3. Cách đọc kết quả

- **Có tương tác hữu ích không:** L2/L5/L6 so với L1 và L3. Nếu L3 ≈ L5 ≈ L6 thì tương tác tường minh không thêm gì so với MLP.
- **Có hơn cây không:** L5/L6 so với L4. Nếu không hơn L4, chỉ được nói "đạt mức XGBoost với khả năng diễn giải".
- **Có hơn toàn bộ protein không:** L3/L5/L6 so với `attn_set` (0,669). Nếu tập locus nhỏ thắng nhánh 5.000 protein, phải ghi rõ: tín hiệu chính nằm trong tri thức AMRFinder, nhánh protein chưa trích được nó.
- **Theo cơ chế:** báo riêng các nhóm thuốc, và trong từng nhóm, tách isolate có/không gene cơ chế chính (bảng ở mục 2). Nơi tương tác có thể giúp: quinolone (số đột biến QRDR × qnr/cr), carbapenem không có carbapenemase (ESBL/AmpC × porin), aminoglycoside không có 16S methylase.
- **Diễn giải:** dùng Archipelago/attention để kiểm tra các tổ hợp đã biết có nằm trong top tương tác không. Chỉ coi là kiểm tra hợp lý, không phải phát hiện mới.
- **Chỉ số:** macro NLL theo thuốc, kèm **VME/ME** theo từng thuốc, MAE/EA trên nhãn exact.

### 5.4. Giảm nhiễu đánh giá

Mô hình trên vài trăm locus train full-batch trong vài phút trên CPU. Vì vậy:

- Chạy **5 fold theo nhóm** trên train + validation (giữ nguyên nhóm của split), 3 seed mỗi fold, thay cho một tập validation 164 isolate.
- So hai cấu hình bằng paired bootstrap theo isolate (`paired_bootstrap.py`) trong từng fold, và chỉ tin khi cùng dấu ở đa số fold.
- **Split:** mọi so sánh phát triển chạy trên split tránh mẫu gần trùng (`exploratory_species_qc_seed42`), cùng split với G1, ML-GCN và `attn_set`, để số so được với nhau. Split giữ riêng dòng (`exploratory_lineage_st_seed42`) chỉ dùng khi đã khóa thiết kế, và khi đó phải chạy lại cả mốc (`attn_set`, M0) trên split đó. Trên split này hiện chưa có mốc nào.

---

## 6. Làm song song: V-REx/GroupDRO theo ST (mục 8 của file tổng)

Mô hình locus rẻ, nên là chỗ thử V-REx hợp lý nhất: phạt phương sai loss giữa các nhóm ST (gom ST nhỏ), so với ERM cùng mô hình. Ý này chỉ có nghĩa trên split giữ riêng dòng, nên làm sau khi đã có mốc trên split đó, không trộn với các so sánh trên split tránh gần trùng. Lý do làm song song: nếu tương tác học được chỉ là dấu vết dòng (ST258 mang cả KPC, CTX-M, đột biến QRDR, mất OmpK35), lợi ích sẽ mất trên dòng chưa gặp, và V-REx là cách kiểm tra rẻ.

---

## 7. Không làm

- Mô hình CTR nhiều tham số đầy đủ (xDeepFM, FFM với mọi cặp trường) trên hàng nghìn family: quá nhiều tham số so với 1.142 isolate.
- Thêm ST hoặc nhóm dòng làm đặc trưng.
- Chọn tập locus hoặc ngưỡng tần suất theo kết quả validation.
- Diễn giải attention như cơ chế sinh học khi chưa so với đối chứng attention cố định.

## 8. Thứ tự đề xuất

| Thứ tự | Việc | Chi phí |
|---|---|---|
| 1 | Chốt tập locus (gene + POINT/POINT_DISRUPT, ngưỡng k), dựng ma trận và lưu vào `mic_gnn/multidrug/` | Thấp |
| 2 | L1–L4 với CV 5 fold trên split tránh gần trùng, chạy GPU. Cài `xgboost` cho L4 | Thấp |
| 3 | L5 (DCN-V2/GDCN) và L6 (AutoInt/Fi-GNN) + đối chứng attention cố định | Trung bình |
| 4 | L7: ghép nhánh locus với nhánh tập, gate theo thuốc | Trung bình |
| 5 | Sau khi khóa thiết kế: chạy lại mốc và mô hình locus tốt nhất trên split giữ riêng dòng, thêm V-REx | Thấp |
| 6 | L6-G3; mở rộng locus sang family biến động | Trung bình |

## Nguồn

**Dự đoán CTR**
- [Fi-GNN, CIKM 2019](https://arxiv.org/abs/1910.05552) · [AutoInt, CIKM 2019](https://arxiv.org/abs/1810.11921)
- [DCN V2, WWW 2021](https://arxiv.org/abs/2008.13535) · [GDCN, CIKM 2023](https://arxiv.org/abs/2311.04635)
- [FiBiNET, RecSys 2019](https://arxiv.org/abs/1905.09433) · [FinalMLP, AAAI 2023](https://arxiv.org/abs/2304.00902)
- [FuxiCTR / Open Benchmarking for CTR](https://aitopics.org/doc/arxivorg:AE6942EC) · [BarsCTR](https://www.bohrium.com/paper-details/barsctr-open-benchmarking-for-click-through-rate-prediction/867746584601821459-108611)

**Dữ liệu bảng, nhãn có cận, phát hiện tương tác**
- [Grinsztajn và cộng sự, NeurIPS 2022](https://arxiv.org/abs/2207.08815)
- [XGBoost AFT, Barnwal, Cho, Hocking](https://arxiv.org/abs/2006.04920)
- [Archipelago, NeurIPS 2020](https://arxiv.org/abs/2006.10965)

**AMR**
- [Nguyen và cộng sự, Sci Rep 2018](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5765115/)
- [Bulman và cộng sự, mSystems 2021](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8547452/)
- [β-lactamase và OmpK35/36 ở *K. pneumoniae* sinh ESBL](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9280233/) · [Tiến hóa từng bước của kháng carbapenem (medRxiv)](https://www.medrxiv.org/content/10.1101/2021.06.21.21259170.full.pdf)
- [AMR-GNN, Nat. Commun. 2026](https://www.nature.com/articles/s41467-026-69934-8)
- [DeepMDC (bioRxiv)](https://www.biorxiv.org/content/10.1101/2025.11.04.686393.full.pdf)

**Ghi theo trí nhớ, cần kiểm tra trước khi trích:** FM (Rendle, ICDM 2010), FFM, xDeepFM (Lian và cộng sự, KDD 2018), Neural Interaction Detection (Tsang và cộng sự, ICLR 2018), tác giả FinalMLP và Fi-GNN, số log loss của DCN-V2 (lấy từ bản tóm tắt bên thứ ba).
