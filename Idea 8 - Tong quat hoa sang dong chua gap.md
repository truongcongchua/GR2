# 8. Tổng quát hóa sang dòng chưa gặp: mỗi dòng là một "môi trường"

Cập nhật: **12/11/2026**. Mục con của [Idea từ lĩnh vực khác](Idea%20từ%20lĩnh%20vực%20khác.md), mục 8. File tổng giữ bản tóm tắt; file này ghi lý do chọn hướng, tài liệu của lĩnh vực tổng quát hóa ngoài phân phối (domain generalization, subpopulation shift), số liệu kiểm tra trên dữ liệu và thiết kế thí nghiệm.

## Tóm tắt

- **Đây là hướng duy nhất còn lại đáng làm bất kể 1d thắng hay thua.** Nó không thêm thông tin đầu vào mà đổi cách huấn luyện và cách chọn mô hình, nên áp được lên mọi backbone: mô hình locus của 1d (nếu 1d thắng), mô hình cộng tính/MLP L1/L3 của 1d (nếu 1d thua), và nhánh tập `attn_set`. Nó nhắm thẳng vào đánh giá chính (dòng chưa gặp), trong khi mọi số phát triển đến nay đều đo trên dòng đã gặp.
- **Phát hiện kiểm tra quan trọng nhất:** validation của split đang dùng (`exploratory_species_qc_seed42`) có **103/164 isolate là ST258** và **119/164 isolate có ST đã có trong train**. Mọi kết luận G1, ML-GCN, `attn_set` đến nay vì vậy chủ yếu đo khả năng dự đoán trên ST258 đã gặp.
- **Quan hệ gene → kiểu hình khá ổn định giữa các dòng** ở gentamicin, tetracycline, meropenem, trimethoprim–sulfamethoxazole (mục 2.3). Đây là điều kiện để các phương pháp kiểu "học phần bất biến" có cơ sở.
- **Nhưng có dấu vết dòng mạnh mà mô hình có thể dùng như đường tắt:** ST258 kháng tobramycin 94% và ceftazidime 98% ngay cả khi không có cơ chế theo định nghĩa thô ở mục 2.3, và `ompK35_E42RfsTer47` có ở 100% nhóm này so với 0–2% nhóm đối chiếu. Một mô hình học "có `ompK35_E42RfsTer47` → kháng tobramycin" sẽ đúng trên train và validation hiện tại nhưng sai trên dòng khác.
- **Tín hiệu "số bản sao gene" từ coverage chủ yếu là dấu vết dòng:** aac(6')-Ib × amikacin cho ρ = 0,64 khi gộp nhưng −0,15 trong ST258; carbapenemase × meropenem ρ ≈ 0 ở mọi dòng. Kết quả này cũng hạ ưu tiên của G6 (mục 0).
- **Kỳ vọng thực tế:** tài liệu của lĩnh vực (DomainBed, WILDS, Rosenfeld và cộng sự) cho thấy các phương pháp tinh vi hiếm khi thắng ERM được tinh chỉnh kỹ. Phần chắc chắn có giá trị là **cách chọn mô hình theo dòng** và **báo cáo theo dòng**; phương pháp huấn luyện là phần thử. Kết quả âm vẫn dùng được trong báo cáo.

---

## 0. Vì sao chọn hướng này, bất kể kết quả 1d

Tiêu chí: hướng tiếp theo phải (i) không phụ thuộc việc 1d thắng hay thua, (ii) trả lời một câu hỏi còn mở của đồ án, (iii) có số liệu kiểm tra ủng hộ trước khi đầu tư.

| Hướng | Phụ thuộc 1d? | Kiểm tra trước | Kết luận |
|---|---|---|---|
| **8. V-REx/GroupDRO/DFR theo dòng** | Không: áp lên mọi backbone | Mục 2: nhãn lệch mạnh theo dòng; validation hiện tại là dòng đã gặp | **Làm tiếp** |
| 1c MMoE/PLE | Có: chỉ đáng làm khi có nhánh locus mang tín hiệu riêng (1d L7) | — | Nằm trong 1d (L7) |
| G6 plasmid / siêu đồ thị (mục 7) | Không | Gene AMR mắc phải nằm trên contig rất ngắn: < 10 kb ở 84% bản ghi aminoglycoside, 80% CTX-M, 82% tet; chỉ carbapenemase thường nằm trên contig dài hơn (trung vị 20,8 kb). Gom plasmid từ assembly đọc ngắn sẽ kém. Tín hiệu số bản sao từ coverage không có trong từng dòng (mục 2.5). Chưa có công cụ gom plasmid trong môi trường (`mob_recon`, `platon` không có) | Để sau; chỉ làm nếu có thời gian và cài được MOB-suite |
| 4. Transformer theo thứ tự gene (thay G1) | Không | Cùng nguồn thông tin với G1; cạnh G1 thật không hơn xáo trộn ở mọi biến thể | Không ưu tiên |
| G2 Panaroo, G4 STRING mở rộng | Không | Cùng loại cạnh hằng định với G1/STRING | Không ưu tiên |
| 1b DIN, 3 MIL/PMA | Không | Attention theo thuốc ≈ mean/max (−0,004) | Không ưu tiên |
| 9 Survival | Không | Loss đã xét cận | Chỉ mượn chỉ số |

Lý do chính: nếu 1d thắng, câu hỏi tiếp theo bắt buộc là "tương tác học được có còn trên dòng chưa gặp không"; nếu 1d thua, câu hỏi vẫn là "mô hình tốt nhất hiện có có học dấu vết dòng không". Cả hai trường hợp đều cần đúng bộ công cụ của mục này.

---

## 1. Ánh xạ bài toán

| Tổng quát hóa ngoài phân phối | Đồ án |
|---|---|
| Môi trường / domain / nhóm (group) | Dòng: ST hoặc nhóm ST (từ MLST, `st_groups_for_split.tsv`) |
| Đặc trưng bất biến (nhân quả) | Gene và đột biến cơ chế: carbapenemase, aac(3)-II, tet(A), gyrA S83… |
| Đặc trưng giả (spurious) | Dấu vết dòng: SNP/đột biến cố định trong dòng (`ompK35_E42RfsTer47` ở ST258), gene "đi nhờ" trên cùng plasmid/khung dòng, cả tập family nền |
| Subpopulation shift | Tỷ lệ dòng ở test khác train (ST307 + ST258 = 86% train split dòng, 0% test) |
| Domain generalization | Test gồm dòng chưa gặp (96 ST) |
| Worst-group accuracy | NLL/VME của dòng hoặc nhóm thuốc tệ nhất |
| Waterbirds: chim nước ↔ nền nước | Tobramycin kháng ↔ dấu vết ST258 |

Khác biệt so với các benchmark thị giác máy tính:

- **Rất ít môi trường lớn.** Train của split dòng có 45 ST nhưng chỉ 4 ST có ≥ 20 isolate; 35 ST có < 5 isolate. Các phương pháp cần nhiều môi trường (IRM, EERM) không có đủ dữ liệu.
- **Đường tắt có thể đúng một phần về sinh học.** Đột biến cố định trong dòng (ví dụ mất OmpK35) có thể thật sự góp vào kháng. Mục tiêu không phải cấm mô hình dùng chúng, mà là kiểm tra mô hình còn đúng không khi tổ hợp đó không xuất hiện.

---

## 2. Kiểm tra trên dữ liệu

Script: [precheck_lineage_shift.py](mic_gnn/multidrug/precheck_lineage_shift.py); kết quả đầy đủ: `mic_gnn/multidrug/runs/precheck_lineage_shift/output.txt`. Không huấn luyện mô hình. Nhãn test chỉ được đếm mô tả (tỷ lệ kháng), không dùng để chọn gì. S/I/R theo CLSI 2017, bỏ I.

### 2.1. Thành phần dòng của hai split

| Split | Tập | Isolate | Số ST | ST lớn nhất | Isolate có ST đã có trong train |
|---|---|---|---|---|---|
| Tránh gần trùng (`species_qc`) | train | 1.144 | 79 | ST307 548, ST258 272, ST16 78, ST15 43 | — |
| | validation | 164 | 19 | **ST258 103**, ST280 27, ST405 10 | **119 / 164** |
| | test | 328 | 93 | ST258 26, ST307 24, ST13 21 | 185 / 328 |
| Giữ riêng dòng (`lineage_st`) | train | 1.140 | 45 | ST307 575, ST258 401, ST45 27, ST37 26 | — |
| | validation | 163 | 8 | ST16 87, ST15 55, ST20 10 | 0 / 163 |
| | test | 327 | 96 | ST280 27, ST13 23, ST147 22, ST17 20 | 0 / 327 |

Hai hệ quả:

1. **Số phát triển hiện có đo trên dòng đã gặp.** Validation `species_qc` có 63% là ST258. Early stopping và chọn cấu hình theo validation này thưởng cho mô hình nhớ ST258.
2. **Validation của split dòng chỉ là hai dòng** (ST16, ST15 chiếm 87%). Dùng nó để chọn mô hình là chọn theo hai dòng, nhiễu cao. Cần validation theo kiểu bỏ-một-môi-trường trong train (mục 5.2).

### 2.2. Tỷ lệ kháng lệch mạnh theo dòng

Trích một số thuốc (đầy đủ 20 thuốc trong output). "Khác" là các ST còn lại, tách theo tập của split dòng.

| Thuốc | ST307 | ST258 | Khác (train) | Khác (val) | Khác (test) |
|---|---|---|---|---|---|
| ciprofloxacin | 100% | 100% | 60% | 92% | 64% |
| levofloxacin | 100% | 100% | 40% | 88% | 32% |
| tobramycin | 23% | 97% | 49% | 49% | 52% |
| gentamicin | 66% | 16% | 45% | 21% | 43% |
| amikacin | 1% | 43% | 5% | 1% | 3% |
| meropenem | 36% | 62% | 9% | 4% | 6% |
| ceftazidime | 100% | 100% | 67% | 91% | 80% |
| cefoxitin | 74% | 79% | 25% | 25% | 23% |
| tetracycline | 59% | 18% | 63% | 62% | 66% |

Ở split dòng, 86% train là ST307/ST258, nơi quinolone và cephalosporin thế hệ 3 kháng gần 100%. Một mô hình chỉ học "isolate giống ST307/ST258 → kháng" đã có loss train thấp ở các thuốc này. Validation của split dòng (ST16/ST15) lại kháng quinolone 88–92%, gần train hơn test (32–64%), nên validation đó sẽ đánh giá quá cao mô hình học dấu vết dòng.

### 2.3. Quan hệ cơ chế → kiểu hình có ổn định giữa các dòng không

Định nghĩa cơ chế **thô, chỉ dùng cho kiểm tra này**, từ file AMRFinder gốc: meropenem = có gene subclass CARBAPENEM loại AMR; ceftazidime = CEPHALOSPORIN hoặc CARBAPENEM; ciprofloxacin = gyrA S83*; tobramycin = aac(6')-Ib*, aac(3)-II*, ant(2'')*, armA, rmt*; gentamicin = aac(3)-II/IV*, ant(2'')*, armA, rmt*; tetracycline = tet(*); trimethoprim–sulfamethoxazole = dfrA* và sul*. Ô: % kháng (số isolate).

| Thuốc | Cơ chế | ST307 | ST258 | Khác (train) | Khác (val) | Khác (test) |
|---|---|---|---|---|---|---|
| meropenem | + | 95% (190) | 96% (241) | 67% (15) | 38% (13) | 67% (21) |
| | − | 5% (360) | 4% (142) | 3% (146) | 1% (149) | 2% (303) |
| gentamicin | + | 99% (365) | 90% (41) | 92% (78) | 89% (36) | 94% (137) |
| | − | 4% (198) | 7% (336) | 2% (85) | 2% (126) | 3% (174) |
| tetracycline | + | 89% (240) | 92% (26) | 98% (89) | 98% (92) | 98% (169) |
| | − | 34% (274) | 12% (322) | 19% (72) | 7% (60) | 26% (137) |
| tobramycin | + | **36%** (247) | 98% (272) | 89% (70) | 91% (55) | 95% (135) |
| | − | 1% (159) | **94%** (113) | 3% (61) | 4% (51) | 4% (121) |
| ciprofloxacin | + | 100% (575) | 100% (401) | 95% (61) | 100% (141) | 100% (75) |
| | − | — | — | 38% (98) | 29% (17) | 52% (225) |
| ceftazidime | − | — | **98%** (110) | 19% (47) | 60% (15) | 42% (88) |
| amikacin | + | 4% (72) | **49%** (123) | 7% (68) | 1% (103) | 6% (157) |
| | − | 0% (485) | **31%** (64) | 3% (95) | 0% (57) | 0% (163) |

Đọc:

- **Gentamicin, tetracycline (cơ chế +), meropenem (cơ chế −), trimethoprim–sulfamethoxazole (cơ chế +):** tỷ lệ gần như giống nhau ở mọi môi trường. Đây là phần "bất biến", mô hình đúng sẽ chuyển được sang dòng mới.
- **Meropenem cơ chế + ở dòng nhỏ chỉ 38–67%** so với 95–96% ở ST307/ST258, dù n nhỏ (13–21). Mức MIC khi có carbapenemase phụ thuộc nền dòng (porin, loại enzyme), nên mô hình học trên hai dòng lớn có thể dự đoán quá cao ở dòng khác.
- **Tobramycin ở ST307 (cơ chế +, 36%) và ST258 (cơ chế −, 94%)** lệch hẳn các môi trường khác. Có thể do định nghĩa cơ chế thô (ví dụ aac(3)-IIa cho gentamicin nhưng tác dụng yếu với tobramycin; gene bị gọi thiếu ở mép contig), chưa kết luận về sinh học. Điểm quan trọng cho mô hình: ở ST258 có kiểu hình mà các gene AMRFinder không giải thích theo cách chung, nên mô hình dễ học "đây là ST258".
- **Amikacin ở ST258** kháng 31–49% bất kể cơ chế, nơi khác 0–7%.

### 2.4. Dấu vết dòng sẵn có trong đặc trưng

Phần tử AMRFinder giàu nhất trong nhóm ST258 kháng nhưng không có cơ chế (so với isolate nhạy ngoài ST258):

| Thuốc | n | Phần tử (tỷ lệ trong nhóm / nhóm đối chiếu) |
|---|---|---|
| tobramycin | 106 | `ompK35_E42RfsTer47` 1,00 / 0,00; oqxB 0,99 / 0,18; blaSHV-12 0,75 / 0,02; aadA2 0,68 / 0,08 |
| ceftazidime | 108 | `ompK35_E42RfsTer47` 1,00 / 0,02; gyrA_S83I 1,00 / 0,09; parC_S80I 1,00 / 0,11; aac(6')-Ib 0,78 / 0,01; blaSHV-12 0,73 / 0,02 |
| amikacin | 20 | `ompK35_E42RfsTer47` 1,00 / 0,00; aadA2 0,95 / 0,13; catA1 0,90 / 0,03 |

`ompK35_E42RfsTer47` là cờ ST258 gần như hoàn hảo, và nó **đã nằm trong tập locus của 1d** (lời gọi POINT/POINT_DISRUPT). blaSHV-12 (ESBL) có trong 73% nhóm ceftazidime, cho thấy định nghĩa cơ chế thô ở 2.3 bỏ sót SHV-12, nên dòng 98% của ceftazidime phần lớn là do định nghĩa, không phải thiếu cơ chế. Với tobramycin và amikacin thì chưa thấy gene cơ chế rõ ràng. Thí nghiệm "bỏ cờ dòng" ở mục 5.4 dùng chính các phần tử này.

### 2.5. Số bản sao gene từ coverage: chủ yếu là dấu vết dòng

Header FASTA của SPAdes còn `length` và `cov`. Tỷ số coverage contig chứa gene / coverage nhiễm sắc thể (trung vị có trọng số độ dài của các contig ≥ 50 kb) là ước lượng thô số bản sao. Train của `species_qc`, ρ Spearman với cận dưới log₂ MIC:

| Gene × thuốc | Gộp | ST258 | ST307 | ST khác |
|---|---|---|---|---|
| carbapenemase × meropenem | −0,04 (n 398) | 0,08 | −0,07 | −0,05 |
| blaCTX-M × cefepime | −0,19 (659) | — | −0,12 | −0,05 |
| aac(6')-Ib* × amikacin | **0,64** (424) | **−0,15** | 0,62 (79) | 0,29 |
| aac(6')-Ib* × tobramycin | 0,06 | −0,20 | 0,32 | 0,16 |

aac(6')-Ib ở ST258 có tỷ số trung vị 8,9 (nơi khác 1,2–2,1), và ST258 kháng amikacin nhiều hơn. Tương quan gộp 0,64 vì vậy phần lớn là "đây là ST258" (nghịch lý Simpson); trong ST258 tương quan âm. Ngoại lệ đáng ghi là ST307 (ρ 0,62, n 79), cần thêm mẫu. Carbapenemase không có tín hiệu số bản sao trong dữ liệu này, khác với kết quả hồi quy của Bulman và cộng sự (2021) trên một cohort khác. Kết luận cho kế hoạch: đặc trưng số bản sao (và G6 dựa trên nó) **phải được đánh giá trên dòng chưa gặp**, nếu không sẽ trông có ích chỉ nhờ dấu vết dòng.

---

## 3. Các họ phương pháp trong lĩnh vực

### 3.1. Bài học về đánh giá: DomainBed, WILDS

- **DomainBed** (Gulrajani & Lopez-Paz, *In Search of Lost Domain Generalization*, ICLR 2021): 7 bộ dữ liệu, nhiều thuật toán, 3 cách chọn mô hình. Kết luận: **ERM tinh chỉnh kỹ cho kết quả ngang mức tốt nhất**; không thuật toán nào hơn ERM quá 1 điểm khi so cùng điều kiện. Tác giả cho rằng một thuật toán DG không kèm cách chọn mô hình là chưa hoàn chỉnh.
- **WILDS** (Koh và cộng sự, ICML 2021): 10 bộ dữ liệu có dịch chuyển thật (bệnh viện, vùng địa lý…). Huấn luyện thường kém hẳn ngoài phân phối so với trong phân phối, và **khoảng cách này còn nguyên** với các phương pháp xử lý dịch chuyển đã có. Phân biệt hai loại: domain generalization (test là miền mới) và subpopulation shift (test có tỷ lệ nhóm khác). Đồ án có cả hai.
- **Áp dụng:** (i) mốc chính là ERM với cùng ngân sách tinh chỉnh; (ii) cách chọn mô hình (validation là dòng nào) phải khóa trước và báo cùng kết quả; (iii) báo cả trung bình lẫn môi trường tệ nhất.

### 3.2. Dùng nhãn môi trường khi huấn luyện: GroupDRO, V-REx, IRM

- **GroupDRO** (Sagawa, Koh, Hashimoto, Liang, ICLR 2020): cực tiểu loss của nhóm tệ nhất, bằng bộ tối ưu ngẫu nhiên tăng trọng số dần cho nhóm đang có loss cao. Điểm chính của bài: với mạng nhiều tham số, GroupDRO **chỉ có tác dụng khi điều chuẩn đủ mạnh** (L2 lớn, dừng sớm); không có điều chuẩn, nó gần như ERM vì loss train của mọi nhóm đều về 0. Điều chuẩn mạnh cải thiện worst-group accuracy 10–40 điểm phần trăm trên Waterbirds, CelebA, MultiNLI. Có thêm hiệu chỉnh theo kích thước nhóm (group adjustment).
- **V-REx** (Krueger và cộng sự, ICML 2021): phạt phương sai loss giữa các môi trường, \(\mathcal L = \sum_e R_e + \beta\,\mathrm{Var}_e(R_e)\). Tác giả lập luận REx hơn IRM khi dịch chuyển nhân quả và dịch chuyển hiệp biến xảy ra cùng lúc. Chỉ một siêu tham số \(\beta\), cài trong vài dòng.
- **IRM** (Arjovsky và cộng sự, 2019; ghi theo trí nhớ): tìm biểu diễn sao cho bộ phân loại tối ưu giống nhau ở mọi môi trường. **Rosenfeld, Ravikumar, Risteski** (*The Risks of IRM*, ICLR 2021): trong trường hợp phi tuyến, IRM có thể thất bại nặng khi test không đủ giống train, và các phương án thay thế khi đó cũng thất bại; IRM và các biến thể về cơ bản không cải thiện so với ERM. Vì vậy không dùng IRM làm phương pháp chính.
- **Áp dụng:** với 3–5 môi trường đã gom (mục 5.1), V-REx và GroupDRO là hai lựa chọn rẻ nhất. GroupDRO đặc biệt hợp vì nhóm nhỏ ("ST khác") hiện bị ST307/ST258 lấn át trong loss trung bình.

### 3.3. Cân bằng dữ liệu và huấn luyện lại lớp cuối: rẻ và thường đủ

- **Cân bằng nhóm** (Idrissi, Arjovsky, Pezeshki, Lopez-Paz, CLeaR 2022): chỉ lấy mẫu con hoặc gán trọng số cân bằng theo nhóm đã đạt worst-group accuracy ngang các phương pháp tốt nhất, nhanh hơn và không thêm siêu tham số. Tác giả cho rằng nhãn nhóm quan trọng nhất ở **khâu chọn mô hình**, không phải khâu huấn luyện. Đây là mốc bắt buộc trước GroupDRO.
- **JTT** (Liu và cộng sự, ICML 2021): huấn luyện ERM, rồi huấn luyện lại với trọng số cao cho các mẫu mô hình đầu đoán sai. Không cần nhãn nhóm khi huấn luyện, chỉ cần ở validation để tinh chỉnh. Với đồ án, nhãn ST đã có nên JTT chỉ là phương án dự phòng; ý hay: các cặp (isolate, thuốc) ST258 "kháng không cơ chế" ở mục 2.4 nhiều khả năng là nhóm mẫu mà JTT sẽ nhấn mạnh.
- **DFR** (Kirichenko, Izmailov, Wilson, ICLR 2023): mạng ERM vẫn học được đặc trưng cốt lõi, chỉ có lớp cuối đặt trọng số quá cao cho đặc trưng giả. Huấn luyện lại **chỉ lớp cuối** (tương đương hồi quy logistic) trên một tập nhỏ nơi tương quan giả không còn. Rẻ, dễ tinh chỉnh, ngang hoặc hơn các phương pháp tốt nhất trên các benchmark tương quan giả.
- **Áp dụng DFR:** giữ encoder đã học trên train, huấn luyện lại head theo thuốc trên một tập "cân bằng theo dòng": cùng số isolate mỗi nhóm ST trong train, hoặc dùng các ST nhỏ của train (không dùng validation/test). Phép thử này cũng trả lời một câu hỏi chẩn đoán: đặc trưng của nhánh tập có chứa tín hiệu cơ chế dùng được ngoài dòng hay không.

### 3.4. Biểu diễn không chứa thông tin dòng: DANN, CORAL

- **DANN** (Ganin và cộng sự, JMLR 2016): thêm bộ phân loại miền và lớp đảo gradient (gradient reversal), để biểu diễn tốt cho nhiệm vụ chính nhưng không phân biệt được miền. Ở đồ án: một đầu phụ đoán nhóm ST từ \(z_i\), gradient đảo chiều vào encoder.
- **Deep CORAL** (Sun & Saenko, 2016; ghi theo trí nhớ): khớp hiệp phương sai đặc trưng giữa các miền.
- **Giới hạn quan trọng:** dòng và cơ chế tương quan thật (ST258 gần như luôn có KPC). Ép \(z\) không chứa thông tin dòng có thể xóa luôn tín hiệu KPC. Vì vậy chỉ thử DANN như một biến thể, và phải đo trong từng tầng cơ chế (mục 5.4).

### 3.5. Làm phẳng cực tiểu và trung bình trọng số: SWAD

- **SWAD** (Cha và cộng sự, NeurIPS 2021): cực tiểu phẳng cho khoảng cách tổng quát hóa miền nhỏ hơn. SWAD lấy trung bình trọng số dày đặc theo từng bước, có cơ chế tránh đoạn đã học thuộc; đứng đầu năm benchmark DomainBed, hơn trung bình khoảng 1,6 điểm.
- **Áp dụng:** rất rẻ và không cần nhãn môi trường. Ở đồ án seed sd 0,03–0,07 và best epoch 2–20, nên trung bình trọng số (hoặc trung bình dự đoán qua seed) có thể giảm phương sai đáng kể. Phải so với **ensemble cùng số seed**, nếu không lợi ích chỉ là ensemble.

### 3.6. Tổng quát hóa ngoài phân phối trên đồ thị

- **EERM** (Wu và cộng sự, ICLR 2022): sinh nhiều "môi trường ảo" bằng các bộ sinh cạnh đối kháng, rồi giảm trung bình và phương sai rủi ro. Thiết kế cho một đồ thị lớn; đồ án đã có nhãn môi trường thật nên không cần sinh môi trường.
- **CIGA** (Chen và cộng sự, NeurIPS 2022): tách đồ thị con mang thông tin nhân quả về nhãn bằng mục tiêu thông tin, giữ thông tin bất biến trong cùng lớp; không cần nhãn môi trường. Thử trên 16 bộ dữ liệu, có DrugOOD.
- **GSAT** (Miao, Liu, Li, ICML 2022): attention ngẫu nhiên theo nguyên lý nút cổ chai thông tin, chặn phần đồ thị không liên quan nhiệm vụ. Báo cáo tăng tới 20% AUC diễn giải và 5% độ chính xác so với các phương pháp trước.
- **Áp dụng:** CIGA/GSAT về bản chất là **chọn một tập con nhỏ** node/cạnh dự đoán nhãn ổn định, trùng với vấn đề P2 (vài gene trong khoảng 5.000 protein) và với node locus của 1d (L6). Nếu L6 của 1d có ích, nút cổ chai kiểu GSAT trên attention locus là biến thể đáng thử: nó vừa là chính quy hóa chống học dấu vết dòng, vừa cho attention có ý nghĩa hơn attention thường. Nếu 1d thua, không cần mục này.

### 3.7. Thống kê và di truyền học quần thể

- **Anchor regression** (Rothenhäusler, Meinshausen, Bühlmann, Peters, JRSS-B 2021): dùng biến ngoại sinh ("anchor") để nội suy giữa bình phương tối thiểu thường và hai giai đoạn (IV); cho bảo đảm dự đoán trước dịch chuyển cả khi giả định IV bị vi phạm. Khi anchor regression và OLS cho cùng kết quả ("anchor stability"), hệ số có thể đọc theo nghĩa nhân quả. Áp dụng tự nhiên cho mô hình cộng tính L1 của 1d, với anchor là one-hot nhóm ST: một tham số \(\gamma\) điều chỉnh mức phạt phần dư tương quan với dòng.
- **GWAS vi khuẩn:** pyseer (Lees và cộng sự, 2018) hiệu chỉnh cấu trúc quần thể bằng MDS của ma trận khoảng cách làm hiệu ứng cố định, hoặc mô hình hỗn hợp với ma trận kinship. bugwas (Earle và cộng sự, *Nat. Microbiol.* 2016) tách **hiệu ứng locus** khỏi **hiệu ứng dòng**: khi cấu trúc quần thể mạnh, không phải lúc nào cũng quy được về một locus, nhưng bản thân dòng vẫn mang tín hiệu. Ý dùng cho đồ án: báo riêng phần dự đoán giải thích được bằng locus cơ chế và phần chỉ giải thích được bằng dòng (mục 5.4, cấu hình "chỉ dòng").

---

## 4. Tiền lệ trong AMR

- **Yu, Wheeler, Barquist** (*PLoS Biol.* 23(12): e3003539, 2025): hơn 24.000 genome, 5 loài **gồm *K. pneumoniae***, 27 kháng sinh, LightGBM trên SNP lõi và gene phụ. Chia theo clade cho AUC thấp hơn hẳn chia ngẫu nhiên; thêm clade vào train cải thiện AUC nhưng vẫn còn lệch rất mạnh ở precision và recall, tức mô hình vẫn lẫn dấu vết dòng với gene kháng. Tăng số mẫu không cứu được. Đổi đặc trưng (unitig) không đổi kết luận. Khuyến nghị: kiểm định chéo theo clade, học máy có xét dòng mượn từ mô hình hỗn hợp của GWAS, dùng vị trí trên cây phát sinh làm mốc để xem học máy có thêm gì không. Theo bản đọc được, bài **không thử phương pháp giảm nhiễu dòng** (trọng số, mô hình hỗn hợp), chỉ đề xuất. Đây là khoảng trống trực tiếp cho mục này. (Chưa đọc phần số liệu riêng của *K. pneumoniae* trong hình phụ lục.)
- ***M. tuberculosis*** (*Bioinformatics* 2023, PMC10351970): so sánh phân tầng, chọn đặc trưng và random forest có trọng số đặc trưng để giảm phụ thuộc dòng; nêu rằng giả định mẫu độc lập không đúng do quan hệ tổ tiên giữa isolate. Chưa đọc chi tiết kết quả.
- **Ý kiến ngược:** một nghiên cứu trên 9 tổ hợp loài–thuốc cho rằng chia ngẫu nhiên có thể là đại diện tốt cho hiệu năng lâm sàng (theo kết quả tìm kiếm, chưa đọc bài). Ở đồ án, đánh giá chính đã chốt là dòng chưa gặp, nên ý này chỉ nhắc khi viết thảo luận.
- **Đồ án hiện tại:** chưa có kết quả nào trên split giữ riêng dòng. Toàn bộ G1, ML-GCN, `attn_set` là trên `species_qc`.

---

## 5. Thiết kế thí nghiệm

### 5.1. Định nghĩa môi trường (khóa trước, chỉ dùng train)

- **Mặc định:** E1 = ST307, E2 = ST258, E3 = các ST còn lại của train gom thành một nhóm. Lý do: chỉ hai ST lớn; 35 ST có < 5 isolate không thể tính loss riêng ổn định.
- **Biến thể (khóa trước, báo cả hai):** E3 tách thành 2–3 nhóm theo cụm Mash thô hơn trên train (ví dụ ngưỡng 0,005), chỉ giữ nhóm ≥ 20 isolate.
- **Không dùng** ST hoặc nhóm làm đặc trưng đầu vào; nhãn môi trường chỉ dùng trong loss và khâu chọn mô hình.

### 5.2. Chọn mô hình

Đây là phần quan trọng nhất (DomainBed, Idrissi và cộng sự).

- **Split:** `exploratory_lineage_st_seed42`. Test không đọc cho tới khi khóa thiết kế.
- **Validation chính: bỏ một môi trường.** Ba fold: huấn luyện trên hai môi trường, đánh giá trên môi trường còn lại (ST307, ST258, nhóm ST khác). Chọn cấu hình theo trung bình (và báo môi trường tệ nhất) của ba fold.
- **Validation phụ:** tập validation của split dòng (ST16/ST15/ST20, 163 isolate), dùng cho early stopping của lượt cuối và báo cáo; không dùng một mình để chọn cấu hình vì chỉ có hai dòng chính.
- **Đồng thời báo số trên `species_qc`** để thấy khoảng cách dòng đã gặp và chưa gặp của từng cấu hình.

### 5.3. Backbone

Chọn theo kết quả 1d, nhưng thí nghiệm không phụ thuộc kết quả đó:

| Trường hợp | Backbone |
|---|---|
| 1d thắng (L5/L6 hơn L1/L3/L4) | Mô hình locus tốt nhất của 1d + L1 + L4 (XGBoost) |
| 1d thua | L1 (cộng tính) và L3 (MLP) của 1d + L4 |
| Cả hai trường hợp, sau cùng | `attn_set` (nhánh tập, 5.000 protein) |

Mô hình locus đọc split trực tiếp (như [precheck_interactions.py](mic_gnn/multidrug/precheck_interactions.py)), full batch, vài phút trên GPU. `attn_set` cần **dựng lại corpus family theo train của split dòng** (`mic_gnn/shared_encoder/exploratory_seed42` hiện gắn với split `species_qc`); đây là chi phí chính, nên làm sau.

### 5.4. Cấu hình so sánh

Mọi cấu hình: cả 20 thuốc, NLL có xét cận, macro theo thuốc, ba seed 42–44, cùng ngân sách tinh chỉnh (lưới nhỏ weight decay/dropout và siêu tham số riêng của phương pháp, chọn theo mục 5.2).

| # | Cấu hình | Cần nhãn môi trường | Vai trò |
|---|---|---|---|
| D0 | ERM | Không | Mốc chính |
| D0-ens | ERM, trung bình dự đoán 3 seed | Không | Đối chứng của D6 |
| D-dòng | Chỉ one-hot nhóm ST + bias thuốc (không genome) | — | Mức dự đoán chỉ nhờ dòng; trên dòng chưa gặp phải về M0 |
| D1 | ERM + trọng số cân bằng môi trường | Có | Mốc rẻ nhất (Idrissi và cộng sự) |
| D2 | GroupDRO + L2 mạnh | Có | Worst-group |
| D3 | V-REx (\(\beta\) theo lưới nhỏ, khởi động bằng ERM vài epoch) | Có | Bất biến rủi ro |
| D4 | DANN: đầu phụ đoán môi trường từ \(z\), đảo gradient | Có | Biểu diễn không chứa dòng |
| D5 | DFR: giữ encoder của D0, huấn luyện lại head trên tập train cân bằng theo môi trường | Có (ở lớp cuối) | Đặc trưng ERM có đủ dùng không |
| D6 | SWA/SWAD trên D0 | Không | Cực tiểu phẳng |
| D7 | Anchor regression (chỉ cho L1), anchor = one-hot môi trường | Có | Bản tuyến tính có cơ sở thống kê |

### 5.5. Cách đọc kết quả

- **Khoảng cách dòng:** cùng cấu hình, NLL trên `species_qc` validation so với bỏ-một-môi-trường. Báo cho D0 trước tiên; đây là kết quả dùng được ngay cả khi mọi phương pháp đều thua ERM.
- **Có phương pháp nào hơn ERM không:** D1–D7 so với D0 (và D6 so với D0-ens), paired bootstrap **theo nhóm ST** (không theo isolate), chỉ tin khi cùng dấu ở cả 3 seed và ≥ 2/3 fold.
- **Theo thuốc và cơ chế:** báo riêng 20 thuốc và nhóm thuốc; trong từng thuốc, tách isolate có/không cơ chế (bảng 2.3, sửa định nghĩa thô trước, ví dụ thêm SHV ESBL cho cephalosporin). Nơi kỳ vọng có lợi: quinolone, tobramycin, amikacin, cephalosporin (lệch theo dòng lớn nhất ở mục 2.2–2.3). Nơi không kỳ vọng: gentamicin, tetracycline (đã bất biến).
- **Kiểm tra dùng cờ dòng (phản thực tế):** trên isolate validation/fold giữ lại, đặt `ompK35_E42RfsTer47` (và các phần tử ở bảng 2.4) về 0 hoặc về giá trị của dòng khác, đo dự đoán thay đổi bao nhiêu với tobramycin/amikacin/ceftazidime. D0 thay đổi lớn mà D2/D3 nhỏ là bằng chứng trực tiếp hơn NLL về việc giảm học đường tắt. Chỉ áp dụng cho backbone locus.
- **Chỉ số:** macro NLL theo thuốc; NLL của môi trường tệ nhất; **VME/ME theo từng thuốc** (đánh dấu thuốc có < 10 isolate R hoặc S trong tập đánh giá); MAE/EA trên nhãn exact.

### 5.6. Nhiễu đánh giá

- Môi trường "ST khác" ở fold bỏ-một-môi-trường có 164 isolate; ST258 401, ST307 575. Nhiễu nhỏ hơn validation 164 isolate hiện tại nhưng các ST nhỏ vẫn nhiều nhiễu.
- Bootstrap theo nhóm ST là bắt buộc ở đây (kế hoạch bước 4 đã yêu cầu), vì các isolate cùng ST không độc lập. `paired_bootstrap.py` hiện lấy mẫu theo isolate; cần thêm tùy chọn lấy mẫu theo nhóm.

---

## 6. Không làm

- IRM hoặc EERM làm phương pháp chính: quá ít môi trường, và tài liệu cho thấy không hơn ERM.
- Đưa ST, nhóm Mash hoặc khoảng cách tới dòng train vào làm đặc trưng.
- Chọn định nghĩa môi trường, \(\beta\) hay cấu hình theo test, hoặc theo riêng validation ST16/ST15.
- Diễn giải "mô hình đã học cơ chế" chỉ vì NLL tốt hơn; cần thêm kiểm tra phản thực tế ở 5.5.
- Kết luận về đặc trưng số bản sao hoặc G6 trên split `species_qc`.

## 7. Thứ tự đề xuất

| Thứ tự | Việc | Chi phí |
|---|---|---|
| 1 | Khóa định nghĩa môi trường và cách chọn mô hình (5.1, 5.2); thêm bootstrap theo nhóm ST vào `paired_bootstrap.py` | Thấp |
| 2 | D0 và D-dòng trên backbone locus L1/L3 (có sẵn từ precheck 1d), cả `species_qc` và split dòng: đo khoảng cách dòng | Thấp |
| 3 | D1, D2, D3, D6 trên backbone locus | Thấp |
| 4 | D5 (DFR) và kiểm tra cờ dòng | Thấp |
| 5 | Dựng lại corpus family cho split dòng; D0 và cấu hình tốt nhất trên `attn_set` | Trung bình |
| 6 | D4 (DANN), D7 (anchor regression); GSAT nếu L6 của 1d có ích | Trung bình |

## Nguồn

**Tổng quát hóa ngoài phân phối: đánh giá**
- [In Search of Lost Domain Generalization (DomainBed), ICLR 2021](https://arxiv.org/abs/2007.01434)
- [WILDS, ICML 2021](https://proceedings.mlr.press/v139/koh21a.html)

**Phương pháp dùng nhãn nhóm/môi trường**
- [GroupDRO, Sagawa và cộng sự, ICLR 2020](https://arxiv.org/abs/1911.08731)
- [V-REx / REx, Krueger và cộng sự, ICML 2021](https://proceedings.mlr.press/v139/krueger21a.html)
- [The Risks of Invariant Risk Minimization, ICLR 2021](https://arxiv.org/abs/2010.05761)
- [Simple data balancing, Idrissi và cộng sự, CLeaR 2022](https://proceedings.mlr.press/v177/idrissi22a.html)
- [JTT, Liu và cộng sự, ICML 2021](https://proceedings.mlr.press/v139/liu21f.html)
- [DFR, Kirichenko, Izmailov, Wilson, ICLR 2023](https://arxiv.org/abs/2204.02937)
- [DANN, Ganin và cộng sự, JMLR 2016](https://jmlr.org/papers/v17/15-239.html)
- [SWAD, Cha và cộng sự, NeurIPS 2021](https://arxiv.org/abs/2102.08604)

**Đồ thị**
- [EERM, ICLR 2022](https://arxiv.org/abs/2202.02466)
- [CIGA, NeurIPS 2022](https://proceedings.neurips.cc/paper_files/paper/2022/hash/8b21a7ea42cbcd1c29a7a88c444cce45-Abstract.html) · [code](https://github.com/LFhase/CIGA)
- [GSAT, ICML 2022](https://proceedings.mlr.press/v162/miao22a.html) · [code](https://github.com/Graph-COM/GSAT)

**Thống kê, GWAS vi khuẩn**
- [Anchor regression, JRSS-B 2021](https://arxiv.org/abs/1801.06229)
- [bugwas: lineage effects, Earle và cộng sự 2016](https://arxiv.org/abs/1510.06863)
- [pyseer, Lees và cộng sự 2018](https://www.biorxiv.org/content/10.1101/266312v1.full.pdf)

**AMR**
- [Yu, Wheeler, Barquist, PLoS Biol. 2025, doi:10.1371/journal.pbio.3003539](https://pmc.ncbi.nlm.nih.gov/articles/PMC12707637/)
- [Giảm phụ thuộc dòng ở *M. tuberculosis*, Bioinformatics 2023](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10351970/)
- [Bulman và cộng sự, mSystems 2021](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8547452/)

**Ghi theo trí nhớ, cần kiểm tra trước khi trích:** IRM (Arjovsky, Bottou, Gulrajani, Lopez-Paz 2019), Deep CORAL (Sun & Saenko 2016), số liệu riêng của *K. pneumoniae* trong Yu và cộng sự (hình phụ lục chưa đọc), tác giả và kết quả của bài *M. tuberculosis* 2023, nghiên cứu "chia ngẫu nhiên là đại diện tốt" (chưa xác định bài).
