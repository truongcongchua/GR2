# 04. Kết quả

Cập nhật 13/12/2026. Cách đo và quy tắc nhận: [03](03_MO_HINH_DANH_GIA.md). Hướng tiếp theo: [05](05_HUONG_TIEP_THEO.md).

**Mọi số ở đây đo trên train/validation.** Test (324 chủng) chưa đọc. Từ mục 5 trở đi: 5 fold Mash × 3 seed, 20 thuốc. Trước đó: validation 164 chủng của split cũ, không so trực tiếp với số 5 fold. Hiệu Δ âm nghĩa là cấu hình mới tốt hơn.

**Tóm tắt một dòng:** mô hình tốt nhất là `graph+dropnode+bins`, NLL theo khoảng 0,620, VME/ME 3,8/12,6% (sau F1: 4,6/10,3%). Cải tiến thật đến từ **chọn node T1, DropNode, đầu ra theo nấc và thông tin bên trong gene**. **Cạnh của đồ thị chưa bao giờ giúp rõ rệt.**

## 1. Giai đoạn chỉ meropenem (trước 11/11/2026)

- **Mốc M6** (STRING + biến thể, cổng đối xứng): NLL 0,402. Khác đầu vào và kiến trúc, không so với sau.
- **Bốn phép thử encoder:** thêm CNN chuỗi, thêm toàn bộ protein, thêm truyền tin STRING đều không có ích rõ (NLL 0,782–0,793). Lượt này đã đọc test thăm dò, nên test đó không còn độc lập (test hiện tại là split mới).
- **Hai nhánh:** chỉ nhánh tập 0,544, tốt nhất; chỉ STRING 0,870. **STRING bị bỏ:** mỗi chủng chỉ ~65 protein có trong STRING, không có carbapenemase nào, 46% cạnh có ở ≥ 90% chủng, tắt cạnh lúc dự đoán đổi NLL < 0,04.
- **G1 bản 1** (mọi protein): tập 0,531, không cạnh 0,562, xáo trộn 0,532, cạnh thật 0,528; chênh nhỏ hơn nhiễu seed. Bối cảnh quanh KPC gần như cố định: 40 dạng, hai dạng chính là cùng một transposon theo hai chiều.

## 2. Đa thuốc trên split cũ (11–12/11/2026)

**Lưới G1 bản 2** (`runs/g1v2_all20_species_qc/`, macro NLL, 3 seed):

| Cấu hình | NLL | | Cấu hình | NLL |
|---|---:|---|---|---:|
| M0 | 0,844 | | `attn_real` (G1 ghép thay thế) | 0,711 |
| `attn_set` (chỉ tập) | 0,669 | | `attn_shuffled` / `attn_noedges` | 0,660 / 0,671 |
| `meanmax_set` | 0,673 | | `gate2ir_real` / `gate2ir_noedges` (ghép cổng) | 0,655 / **0,639** |
| `attn_real_mol` (fingerprint thuốc) | 0,655 | | `attn_real_group` (chỉ nhóm thuốc) | 0,855 |

- **Ghép thay thế làm mất thông tin.** Sau 2 lớp, vector gene kề nhau gần trùng nhau (cosine 0,39 → 0,75–0,91); attention của meropenem lên node KPC 0,067 → 0,000; VME carbapenem 81%. Train NLL không thấp hơn, nên đây là mất thông tin, không phải học thuộc.
- **Ghép cổng sửa được** (VME carbapenem 81 → 15%), nhưng cạnh thật vẫn không hơn không cạnh (+0,015, khoảng tin cậy −0,002 đến 0,034).
- **Đồ thị 20 thuốc (ML-GCN) không giúp:** đồ thị đúng ngang đồ thị hoán vị (0,709 so với 0,705). **Fingerprint thuốc không nhất quán:** giúp với G1 (0,655) nhưng tệ hơn one-hot với nhánh tập (0,762 so với 0,669).

## 3. VME/ME trên split cũ và mô hình locus (Idea 1d)

| Cấu hình | VME | ME | VME carbapenem |
|---|---:|---:|---:|
| `attn_set` | 11,2% | 11,3% | 12,1% |
| `attn_real` | 11,2% | 14,8% | 81,2% |
| `gate2ir_noedges` | 9,5% | 8,3% | 8,7% |
| **Idea 1d: MLP trên vector locus** | **3,9%** | **6,8%** | ≈ G1 |

- **Idea 1d:** mỗi chủng là một vector có/không của các locus nhỏ (gene AMRFinder + vị trí đột biến điểm), đưa qua các mô hình kiểu dự đoán click quảng cáo (MLP, DCN-V2, GDCN, AutoInt). MLP: NLL 0,604, VME/ME 3,9/6,8%. Khác biệt nằm ở **gentamicin** (VME 23% so với 79–98%) và **tetracycline** (14% so với 56–87%). Thêm node đột biến điểm vào G1 không thu hẹp khoảng cách.
- Trên 5 fold Mash (mục 6), `locus_only` chỉ ngang G1 T1 về NLL.

## 4. Một thuốc hay 20 thuốc; kiểm tra dòng

- **Học chung 20 thuốc tốt hơn học riêng** (carbapenem): VME meropenem 31% (học riêng) so với 7,6% (học chung).
- **Kiểm tra dòng (Idea 8):** validation cũ có 103/164 chủng ST258. Quan hệ gene → kháng ổn định giữa các dòng ở gentamicin, tetracycline, meropenem, TMP/SMX, nhưng có **đường tắt theo dòng**: ST258 kháng tobramycin 94% kể cả khi không có cơ chế; `ompK35_E42RfsTer47` có ở 100% ST258. Đây là lý do chuyển sang fold Mash.

## 5. Đồ thị to và chọn node (18–19/11/2026)

`runs/big_g1_step1/`, `big_g1_step2/`, `big_g1_randT1/`. Node = family, cạnh = gene nằm cạnh nhau ([02, mục 5](02_XU_LY_GENOME_DAC_TRUNG.md#5-đồ-thị)).

| Tập node | Số node chung | Cạnh | NLL | VME | ME |
|---|---:|---|---:|---:|---:|
| **T1** | 312 | thật | **0,657** | **5,7%** | **8,3%** |
| T1 | 312 | không | 0,665 | 5,7% | 9,0% |
| T2 / T3 | 742 / 1.501 | thật | 0,663 / 0,677 | 6,4 / 7,4% | 9,8 / 9,0% |
| Toàn bộ | 15.540 | thật / không / xáo trộn | 0,705 / 0,699 / 0,726 | 7,2% | 14,2% |
| T1 ngẫu nhiên (`rand_T1`) | 312 | thật | 0,798 | 13,9% | 17,3% |

- **Chọn node là phần thắng chính.** Tập càng nhỏ càng tốt (toàn bộ 0,705 → T1 0,657). T1 thắng tập ngẫu nhiên cùng kích thước ở **5/5 fold** (+0,09 đến +0,22), nên các gene được chọn mang thông tin thật. Tập ngẫu nhiên còn tệ hơn toàn bộ node: mất gene quyết định hại hơn giữ thêm node nhiễu.
- **Cạnh giúp rất ít:** cạnh thật − không cạnh khoảng −0,01, cùng dấu 3/5 fold ở T1. Ở toàn bộ node, cạnh thật không hơn không cạnh.
- **Vì sao G1 chỉ hơn nhánh tập một chút** (`runs/why_g1/`): so với nhánh tập cùng đường huấn luyện (`set`, 0,686), G1 T1 tốt hơn −0,030 ở 4/5 fold, VME −1,8 điểm. Phần thắng gần hết ở **gentamicin (−0,300)**, tetracycline, TMP/SMX; bỏ gentamicin thì chỉ thắng 2/5 fold. G1 thua nhẹ ở cephalosporin, vì 63–82% attention mạnh nhất của nhánh tập nằm ở protein ngoài T1 (khung plasmid, IS, gene không tên), tức "nền" của dòng.
  - Lai tập + đồ thị (`set+graph`): tệ hơn G1 (+0,014); nhánh tập học nhanh hơn và lấn át.
  - T1 + node MGE lân cận (518 node): hòa về tổng; giúp cephalosporin (−0,025), carbapenem (−0,022), hại aminoglycoside (+0,078). **Chưa có một tập node chung thắng cả hai nhóm.**
- **Gene mắc phải đi cùng MGE:** 84% gene AMR mắc phải có gene MGE trong vòng 3 gene (nền ngẫu nhiên 12,6%); gene nội tại 0,2%; đột biến điểm 0%.

## 6. Cải tiến trên G1 T1 (19–22/11/2026)

Sàng lọc trên Kaggle (`runs/kaggle_idea10_*`) và CPU (`runs/cpu_idea10_*`); mỗi đợt so với mốc chạy cùng lượt.

| Thay đổi | Fold thắng | Δ NLL | Kết luận |
|---|---:|---:|---|
| **DropNode 0,2** (2 đợt độc lập) | 5/5, 5/5 | −0,027, −0,028 | **nhận**; 0,2 ≈ 0,3 > 0,1 |
| **Đầu ra theo nấc (E1) + DropNode**, so với Normal + DropNode cùng loss | 4/5 | **−0,019** [−0,028; −0,010] | **nhận**; EA exact 0,47 → 0,61. Bỏ DropNode hoặc bỏ E1 đều tệ hơn |
| Hỗn hợp hai Gaussian | 3/5 | −0,008 | loại |
| Nhánh locus kiểu Wide & Deep (D1) | 3–4/5 | −0,015 … −0,023 | loại: không ổn định, fold 4 luôn tệ (đường tắt dòng ở gentamicin), không hơn DropNode |
| Vector thuốc phân cấp + độ lệch lớp gene × thuốc (B1+B3) | 4/5 | −0,026 (cùng DropNode) | loại: không hơn DropNode, VME quinolone +2,4 |
| Cạnh có kiểu, nối `pm:` vào gene chứa nó (A1) | ≤ 4/5 | −0,013 … −0,003 | loại: không thắng đối chứng gene chứa bị hoán vị |
| Bỏ embedding family, EMA, trộn theo độ chính xác, attention có cổng, attention kiểu DIN | 0–3/5 | −0,008 … +0,022 | loại |
| DropNode chỉ giấu node nền (F4), CPU và Kaggle | 0–2/5 | +0,008 / −0,000 | loại: tốt ở penicillin/chất ức chế, xấu ở quinolone (+0,03 đến +0,06) và carbapenem |
| **Túi láng giềng thay truyền tin (A5)** (Kaggle, mới ghi 13/12) | | | loại, xem dưới |

**Phân tích nguyên nhân (trước E1):** nhãn exact chỉ 17% số cặp nhưng chiếm 52% NLL; mô hình Normal chỉ đặt ~17% xác suất vào đúng nấc. DropNode giảm phần NLL từ nhãn kiểm duyệt, nhánh locus giảm phần exact. Hiệu chỉnh σ không giúp, vì vấn đề là dạng phân phối một đỉnh. Từ đó mới thử đầu ra theo nấc.

**A5: bối cảnh làm đặc trưng, không truyền tin.** Mỗi node nhận thêm trung bình embedding family của các gene cạnh nó (≤ 3 gene), không có lớp truyền tin. So với `graph+dropnode+bins` cùng lượt (0,622):

| Cấu hình | Δ NLL | Theo fold |
|---|---:|---|
| Không bối cảnh nào (`noctx`) | +0,004 | +0,011 −0,001 +0,006 +0,008 −0,005 |
| Túi láng giềng (`nbr_bag`) | +0,013 | +0,034 −0,011 +0,007 +0,035 −0,000 |
| Túi láng giềng hoán vị (`nbr_bag_perm`) | +0,008 | |

Bỏ hết bối cảnh chỉ tệ đi +0,004, tức **truyền tin của G1 đóng góp rất ít**; túi láng giềng còn tệ hơn không có gì. Kết luận chung của mục 2, 5, 6: thông tin láng giềng trên DNA gần như không được mô hình dùng.

**Chọn node riêng theo thuốc (Idea 9):**
- *Núm mở mềm theo prior* (giữ mọi node, mỗi node một núm 0–1 theo nhóm thuốc, khởi tạo theo tầng T): hòa (+0,003); núm không học. Theo thuốc: toàn bộ node thắng đúng 14 thuốc (β-lactam, amikacin, nitrofurantoin), T1 thắng 6 thuốc (tetracycline, TMP/SMX, gentamicin, tobramycin, hai quinolone).
- *Mặt nạ cố định 14/6* (14 thuốc nhìn toàn bộ node, 6 thuốc chỉ nhìn T1): hòa (+0,006, 3/5), tốt hơn 3 cách chia ngẫu nhiên (+0,016 đến +0,033); AUC không đổi, ME giảm 9,7 → 8,1% chỉ do dời vạch. Cách chia 14/6 được rút ra và kiểm trên cùng 5 fold, nên chỉ là giả thuyết làm việc.
- *Núm học được theo (node, thuốc)*: quá khớp (+0,090, 0/5), mở hàng trăm node `group_*` và gene plasmid (dấu dòng).

## 7. Lỗi VME/ME và cách đọc theo thuốc (20–22/11/2026)

Mô hình `graph+dropnode+bins`: **VME 3,8%, ME 12,6%**.

**ME cao chủ yếu vì chủng nhạy là thiểu số.** Ở β-lactam và TMP/SMX, chủng nhạy chỉ bằng 1/4 đến 1/7 chủng kháng (ví dụ ceftazidime 65 S / 666 R), nên vài lỗi đã làm ME lớn. Tỉ lệ đoán R theo nhóm thuốc gần bằng tỉ lệ R thật. Hướng lỗi khác XGBoost của Nguyen 2018: XGBoost dồn về đoán nhạy (R→S 663, S→R 348), mô hình này dồn về đoán kháng (356 / 464).

**β-lactam, chủng nhạy không có ESBL/carbapenemase:**
- ST258: ME 88% (48 cặp). Có cơ sở thống kê: trong ST258 không enzyme, chủng kháng nhiều gấp ~10 lần chủng nhạy.
- ST khác: ME 19% trên 1.143 cặp, MIC thấp hơn hẳn ngưỡng. Đây là lỗi mô hình.
- **Giả thuyết "attention softmax không biểu diễn được việc thiếu gene" bị bác:** trong nhóm, mô hình đoán R 30% so với R thật 28% (không rơi về 91% của cả thuốc); AUC trong nhóm 0,77–0,81 ở mọi mô hình, kể cả 1d không có softmax (0,79). ME khác nhau giữa các mô hình chủ yếu do **vạch gọi bị dời**: E1, loss theo khoảng, DropNode làm ME nhóm này 8,7 → 18,6% nhưng VME 37 → 30%. Có thêm dấu đoán theo dòng: ST của chủng nhạy bị đoán sai có 72% R trong train, so với 42% ở chủng đoán đúng.

**F1 (đọc theo phân vị riêng từng thuốc, chọn chéo fold): giữ.**

| | q = 0,5 | F1 |
|---|---:|---:|
| VME / ME toàn bộ | 3,8 / 12,6% | **4,6 / 10,3%** (qua cổng; aminoglycoside +1,8 điểm VME) |
| β-lactam không enzyme, ngoài ST258 | 30,4 / 18,6% | 40,6 / 9,5% |
| ME theo fold | 9,3; 11,3; 15,2; 18,3; 11,3 | 7,0; 8,4; 15,2; 13,6; 9,3 |

q ổn định giữa fold (cefuroxime 0,2 ở cả 5 fold); tetracycline, gentamicin giữ q ≈ 0,5. F1 chỉ đổi ME lấy VME (AUC không đổi). Ở ST chưa gặp, VME tăng 7,0 → 8,8%: cái giá của F1 dồn vào dòng mới.

**Lỗi còn lại sau F1:**
- 63,5% số cặp ME là chủng nhạy **mang gene khớp thuốc**. 76% cặp ME có MIC dự đoán cao hơn thật ≥ 3 nấc: đoán sai hẳn, không phải lệch ±1 nấc. ST258 chiếm 41% số cặp ME.
- 41% số cặp VME là chủng kháng **không có gene khớp**. Ở β-lactam ngoài ST258, 88% chủng kháng không enzyme có MIC vượt nồng độ cao nhất; thứ tách chúng khỏi chủng nhạy là dấu plasmid đa kháng (sul1 58% so với 9%, qacEΔ1, operon kim loại), không phải cơ chế β-lactam.
- **Gene β-lactamase không bị bỏ sót:** chất lượng lắp ráp của chủng kháng không enzyme không kém hơn (98 contig, N50 178 kb); gióng thẳng 74 trình tự bla lên assembly chỉ thấy thêm 3/77 chủng, đều là biến thể SHV. Còn lại có thể là mất plasmid trước khi giải trình tự, cơ chế không phải enzyme, hoặc sai nhãn.
- **Số bản sao gene:** chỉ có tín hiệu ở KPC (chủng nhạy mang KPC có ít bản hơn, AUC 0,66, giữ cả trong ST258 lẫn ST khác). ESBL, sul, dfrA, gene aminoglycoside: AUC ≈ 0,5.
- **Chia theo hồ sơ cơ chế** (tập gene/đột biến AMRFinder khớp thuốc; tỉ lệ kháng của hồ sơ đếm trên các fold khác):

  | ME sau F1 | % ME | Điểm ME |
  |---|---:|---:|
  | Hồ sơ phần lớn nhạy (< 50% kháng): mô hình sai | 42,9% | 4,4 |
  | Hồ sơ ≥ 90% kháng: dữ liệu gene không phân biệt được | 22,6% | 2,3 |
  | Hồ sơ 50–90% kháng | 17,9% | 1,8 |
  | Hồ sơ hiếm (< 3 chủng ở fold khác) | 16,6% | 1,7 |

  Đổi ngưỡng (3/5/10 chủng; 80/90/95%) thì phần "mô hình sai" vẫn 39–43%. Vậy **gần một nửa ME là mô hình chưa dùng hết thông tin cơ chế có sẵn**; phần giới hạn dữ liệu thật chỉ ~2,3 điểm ME.
- **Trộn mô hình với bảng tra theo hồ sơ** (trọng số chọn chéo fold theo nhóm thuốc, rồi F1): VME/ME **4,7/7,7%**, ME thấp hơn ở 5/5 fold. Lợi giữ được ở 139 chủng có ST chưa gặp (ME 6,7 → 4,5%). Là kết quả phụ; bảng tra chỉ cho xác suất S/I/R, không cho MIC.

**Idea 11: đồ thị quần thể chủng (chỉ làm mốc tham chiếu).** Nối mỗi chủng với các chủng train có hồ sơ cơ chế giống (Jaccard), trộn phân phối MIC của láng giềng với dự đoán của mô hình.

| Cách trộn | Δ NLL | Fold | VME/ME sau F1 |
|---|---:|---:|---|
| Bậc 0: tham số chọn lồng chéo fold | −0,038 [−0,047; −0,030] | 5/5 | 4,9 / 7,8% |
| **Bậc 0.5: cổng học được trên dự đoán ngoài fold** | **−0,049** [−0,058; −0,040] | 5/5 | **4,4 / 7,7%** |
| Bậc 0.5 + lùi về family và Subclass khi hồ sơ hiếm | thêm −0,007 (gần hết ở quinolone) | 5/5 | 4,1 / 8,7% (ME tệ hơn ở cephalosporin) |

Đối chứng: hồ sơ xáo trộn → tự bỏ láng giềng (0,000); tra theo ST → +0,007. Lợi lớn hơn ở ST chưa gặp (−0,060 so với −0,037). Còn tệ hơn nền ở gentamicin, amikacin. Chủ dự án không chọn hướng này (là bộ nhớ nhãn ghép sau mô hình, không phải kiến trúc), nên nó chỉ là mốc.

## 8. Mô hình dùng gì bên trong gene (2/12/2026)

**Cách đo:** giữ nguyên mô hình đã học, lúc dự đoán **xáo một loại đầu vào giữa các protein cùng family** (nên "gene nào có mặt" giữ nguyên), rồi đo NLL tệ đi bao nhiêu (`data_check/ablate_inputs.py`, `ablate_variant_blocks.py`). Đo **mức mô hình dựa vào** đầu vào, không đo thông tin còn thiếu.

| Làm hỏng | Δ NLL | Fold tệ đi | ME |
|---|---:|---:|---:|
| Allele AMRFinder | +0,000 | 2/5 | 12,7% |
| Embedding chuỗi CNN | +0,005 | 4/5 | 13,4% |
| Bỏ node `pm:` | +0,012 | 5/5 | 12,2% |
| **Vector biến thể** | **+0,048** | 5/5 | 16,1% |
| Vector biến thể + bỏ `pm:` | +0,060 | 5/5 | |
| **Chỉ còn family có mặt + số bản** | **+0,070** | 5/5 | 17,4% |

- **Thông tin bên trong gene được dùng thật**, nặng nhất ở quinolone (vector biến thể +0,154; ME quinolone 13,3 → 27,2% khi xáo).
- **Allele trùng lặp, không bị bỏ phí:** vector biến thể đã xác định allele hoàn toàn (độ thuần khiết 1,000); allele chỉ khác 0 ở 0,07% protein.
- **Vector biến thể và `pm:` cộng tính** (0,048 + 0,012 = 0,060): hai cách đọc cùng một thông tin, mỗi cách học được một phần.
- **Trong vector biến thể, các khối thay thế nhau:** hỏng ô băm +0,010, hỏng mọi khối khác +0,020, hỏng cả vector +0,048. Khối "kiểu × vùng" không đóng góp (−0,002).
- **V1 (amino acid tuyệt đối tại 87 vị trí danh mục, không băm, không phụ thuộc bản tham chiếu): không cải thiện.** Δ +0,002 ở cả hai nền; quinolone tệ đi (+0,018, +0,036). Hash chật và bản tham chiếu kháng là có thật, nhưng sửa chúng không giúp. Khả năng: ở gyrA 83/87, parC 80 thông tin trùng `pm:`; các vị trí còn lại chủ yếu là dấu dòng (`acrR_109`, `acrR_114` xác định hoàn toàn bởi ST).
- **Family 0:** 148 chủng có gene bla chỉ nằm trên protein family 0, nên mất node, nhưng VME β-lactam của nhóm này không cao hơn (1,2% so với 3,4%).

## 9. Thay đồ thị G1: các kiểm tra của Idea 13 (2/12/2026)

Mục tiêu (chủ dự án): **thay** đồ thị trong nhánh đồ thị bằng một đồ thị tốt hơn và tổng quát hơn, **không thêm** nhánh, không dùng bảng viết tay hay tra nhãn. Mọi kiểm tra có ngưỡng đặt trước (`data_check/idea13_check*.py`, `runs/idea13_checks/`).

| Kiểm tra | Kết quả | Hệ quả |
|---|---|---|
| 1. Chủng mang allele chưa gặp ở train | 9,7% chủng validation; gần hết là β-lactamase (chủ yếu SHV); aminoglycoside ≤ 0,8% | chỉ có chỗ ở β-lactamase |
| 2. Che 10% allele, đoán bằng cách lùi về họ gene | Trần 96,3%, lùi về họ 93,9%, lùi về nút cha trong cây AMRFinder **giống hệt** lùi về họ | cây allele không thêm gì |
| 5. Lùi về allele gần nhất theo trình tự | −0,15 điểm so với lùi về họ (trung vị 0,00); ở β-lactam khoảng trần − họ chỉ +0,71 điểm | **đồ thị allele: dừng** |
| 3. Tra láng giềng thay cho mô hình | Mash gần nhất kém mô hình +0,28 đến +0,40 NLL; tra theo hồ sơ cơ chế chỉ kém +0,058 | lợi chủ yếu từ cơ chế, không từ dòng |
| 4. Tương tác gyrA × parC (hồi quy logistic) | 0/5 fold tốt hơn −0,01 | **đồ thị vị trí trong gene: dừng** |
| 6. Cạnh tri thức Subclass → thuốc | Chỉ 15/50 cạnh tách R/S ≥ 30 điểm; cephalosporin yếu (gộp cả SHV nội tại); "đạt" ở 4 thuốc là giả (R ≥ 95%, phần tử mạnh nhất là fosA, dấu loài) | cạnh thô không dùng được |
| 6'. Loại cơ chế mịn (carbapenemase, CTX-M, AmpC, SHV/TEM ESBL tách khỏi không ESBL, porin) so với token thô | 5/5 fold tốt hơn (log-loss −0,06 đến −0,37) | nhưng G1 đã có node theo họ gene; và đây là bảng viết tay |
| 7'. Khi nào tra láng giềng có ích | Khoảng cách Mash không mang tín hiệu ổn định; độ hỗ trợ của hồ sơ thì có; tra bảng hại aminoglycoside (+0,33), quinolone (+0,10) | |

**Thí nghiệm 7: hồ sơ cơ chế làm đầu vào tường minh (chẩn đoán).** Thêm vào `graph+dropnode+bins` một nhánh cộng vào xác suất các nấc, nhận danh sách phần tử AMRFinder khớp thuốc (gene và đột biến; từ vựng chọn trên train của fold, ≥ 3 chủng). Không dùng nhãn nào, không có kho tra (`runs/cpu_idea13_prof/`).

| Cấu hình | Δ NLL | Theo fold | VME / ME |
|---|---:|---|---|
| nền | | | 3,8 / 12,6% |
| `profile_linear` | −0,031 [−0,037; −0,025] | −0,047 −0,026 −0,012 −0,028 −0,040 | 3,9 / 11,7% |
| **`profile_mlp`** | **−0,052** [−0,062; −0,042] | −0,084 −0,056 −0,018 −0,047 −0,055 | **4,1 / 8,5%** |
| hồ sơ xáo trộn giữa chủng (linear / mlp) | −0,001 / −0,001 | | 4,1 / 12,5%, 4,0 / 12,6% |

- **Đạt mọi điều kiện đặt trước** (VME đo ngày 13/12/2026, qua cổng: tăng +0,3 điểm, không nhóm nào quá +1,6 điểm). Đối chứng xáo trộn ≈ 0, nên lợi ích đến từ thông tin hồ sơ thật, không phải từ thêm tham số.
- Lợi không giảm ở chủng mang allele chưa gặp (−0,076) và vẫn có ở ST chưa gặp (−0,049); cỡ tập con nhỏ.
- **Ý nghĩa:** G1 chưa có đường đi tốt cho thông tin "phần tử nào liên quan thuốc nào". Một nhánh tường minh lấy lại, và vượt, phần lợi Idea 11 lấy bằng tra cứu. **Chủ dự án không chọn làm hướng chính** (là luật viết tay của AMRFinder và giống tra cứu); nền so sánh vẫn là G1 trần.

**Kiểm tra cuối: dữ liệu có chỗ cho tương tác không** (cho ứng viên "đồ thị tương tác học được"). So hồi quy logistic, cây tăng cường độ sâu 1 (không tương tác) và độ sâu 3 (có tương tác) trên vector locus, 12 thuốc có tỉ lệ R 8–92%.
- Theo ngưỡng: **không kết luận** (2/5 fold đạt; chỉ cefepime và TMP/SMX có lợi ổn định).
- So với mô hình cộng tính tốt nhất cho từng thuốc: trung bình chỉ −0,006; rõ ở cefepime (−0,089) và amikacin (−0,082, chỉ 9% R). Cây độ sâu 3 cũng bắt được dấu dòng, nên ngay số của cefepime có thể là hiệu ứng dòng.

## 10. Kết luận hiện tại

1. **Đồ thị gene–gene cố định không giúp.** STRING, G1 bản 1–2, đồ thị to và đồ thị 20 thuốc: cạnh thật không hơn rõ "không cạnh" hay "xáo trộn"; bỏ hết bối cảnh chỉ mất +0,004. Lý do đo được: cạnh gần như giống nhau ở mọi chủng.
2. **Thứ giúp thật:** chọn node T1 (thắng ngẫu nhiên 5/5 fold), DropNode 0,2 (−0,028), đầu ra theo nấc (−0,019), thông tin bên trong gene (đáng 0,070, chủ yếu vector biến thể).
3. **Học chung 20 thuốc tốt hơn học riêng.**
4. **ME cao chủ yếu do mẫu số nhỏ và vạch gọi**, không do softmax. F1 giữ, cho VME/ME 4,6/10,3%.
5. **Gần một nửa ME còn lại là mô hình chưa dùng hết thông tin cơ chế.** Ba cách đưa hồ sơ cơ chế vào (trộn bảng tra, Idea 11, nhánh hồ sơ) đều giúp rõ (−0,038 đến −0,052, ME xuống 7,7–8,5%). Đây là chẩn đoán đã kiểm chứng; nhưng cả ba dùng luật viết tay hoặc tra nhãn, nên không phải hướng chính.
6. **Giới hạn dữ liệu thật** chỉ khoảng 2,3 điểm ME (hồ sơ ≥ 90% kháng) và phần VME của chủng kháng không có cơ chế nhìn thấy; gene không bị AMRFinder bỏ sót.
7. **Mọi số liệu chủ yếu đo trên dòng đã gặp** (fold Mash vẫn có ST258, ST307 ở cả train và validation). Kết quả không phải kết luận tổng quát hóa sang dòng mới.
