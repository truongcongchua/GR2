# Từ điển thuật ngữ

Cập nhật: **18/11/2026**. Giải thích các thuật ngữ dùng trong ba tài liệu luồng chính ([01](01_BAI_TOAN_DU_LIEU.md), [02](02_XU_LY_GENOME_DAC_TRUNG.md), [03](03_MO_HINH_KET_QUA.md)) và các file Idea. Mỗi mục gồm định nghĩa ngắn và, khi có, ví dụ trong đồ án. Số liệu lấy từ dữ liệu của đồ án.

Mục lục:
1. [Vi khuẩn, genome và gene](#1-vi-khuẩn-genome-và-gene)
2. [Kháng thuốc và AMRFinder](#2-kháng-thuốc-và-amrfinder)
3. [Phần tử di động](#3-phần-tử-di-động-mge)
4. [MIC, nhãn và chỉ số lâm sàng](#4-mic-nhãn-và-chỉ-số-lâm-sàng)
5. [Dòng vi khuẩn và chia dữ liệu](#5-dòng-vi-khuẩn-và-chia-dữ-liệu)
6. [Học máy cơ bản](#6-học-máy-cơ-bản)
7. [Đồ thị và GNN](#7-đồ-thị-và-gnn)
8. [Kiến trúc và tên cấu hình trong đồ án](#8-kiến-trúc-và-tên-cấu-hình-trong-đồ-án)
9. [Đánh giá và thống kê](#9-đánh-giá-và-thống-kê)
10. [Ý tưởng từ lĩnh vực khác](#10-ý-tưởng-từ-lĩnh-vực-khác)
11. [Xếp hạng node (Idea 9)](#11-xếp-hạng-node-idea-9)

---

## 1. Vi khuẩn, genome và gene

**Isolate (chủng phân lập).** Một mẫu vi khuẩn lấy từ một bệnh nhân rồi nuôi riêng. Mỗi isolate có một genome và một bộ nhãn MIC. Đồ án có 1.630 isolate *Klebsiella pneumoniae*.

**Genome.** Toàn bộ DNA của một isolate, gồm nhiễm sắc thể và các plasmid.

**Nhiễm sắc thể (chromosome).** Phân tử DNA chính của vi khuẩn. Gene trên nhiễm sắc thể thường có ở mọi isolate cùng loài, ví dụ blaSHV-1 của *K. pneumoniae*.

**Plasmid.** Phân tử DNA nhỏ, vòng, nằm ngoài nhiễm sắc thể. Có thể truyền giữa các vi khuẩn. Nhiều gene kháng thuốc (ví dụ blaKPC, blaCTX-M) nằm trên plasmid.

**Giải trình tự đọc ngắn (short-read).** Máy đọc DNA thành các đoạn ngắn (khoảng 150 nucleotide), rồi phần mềm ghép lại. Vùng lặp lại (như phần tử di động) khó ghép, nên genome thường vỡ thành nhiều đoạn.

**Contig.** Một đoạn DNA liền mạch đã ghép được. Một genome đọc ngắn có thể có hàng chục đến hàng trăm contig. Đồ thị G1 chỉ nối các gene **trên cùng contig**, nên contig ngắn làm bối cảnh bị cắt cụt.

**Gene và protein.** Gene là đoạn DNA mang mã của một protein. Mỗi isolate có khoảng 5.000 protein. Mô hình làm việc ở mức protein.

**Chiều phiên mã (strand).** Gene có thể được đọc theo chiều xuôi (+) hoặc ngược (−) trên DNA. Hai gene kề nhau cùng chiều thường được bật/tắt cùng nhau.

**Operon.** Nhóm gene kề nhau, cùng chiều, được phiên mã cùng một lúc.

**Promoter.** Đoạn DNA ngay trước gene, quyết định gene được bật mạnh hay yếu. Phần tử IS chèn vào trước một gene có thể mang promoter mạnh, làm gene kháng thuốc biểu hiện nhiều hơn.

**Family (họ protein).** Nhóm protein giống nhau ở các isolate khác nhau, coi là "cùng một gene". Trong đồ án, family lấy từ Panaroo trên train.

**Panaroo.** Công cụ gom gene của nhiều genome thành các family (pangenome).

**Reference của family.** Một trình tự đại diện cho family, dùng để so sánh và tìm biến thể. Đây là quy ước so sánh, không phải phiên bản "nhạy" hay "gốc".

**Biến thể (variant).** Chỗ khác nhau giữa protein của một isolate và reference của family, ví dụ thay một amino acid hoặc mất một đoạn.

**Đột biến điểm (point mutation).** Biến thể ở một vị trí, ví dụ gyrA_S83I là amino acid thứ 83 của gyrA đổi từ S sang I, gây kháng quinolone.

**Allele.** Một phiên bản cụ thể của gene, ví dụ blaKPC-2 và blaKPC-3 là hai allele của KPC. Trong đồ án, allele chỉ lấy khi AMRFinder xác định chính xác 100%.

**Bakta.** Công cụ chú thích genome: tìm gene và đặt tên/mô tả chức năng. Cờ phần tử di động trong G1 tìm từ khóa trên mô tả của Bakta.

---

## 2. Kháng thuốc và AMRFinder

**AMR (antimicrobial resistance).** Kháng thuốc kháng sinh.

**Kháng sinh β-lactam.** Họ kháng sinh có chung một cấu trúc hóa học là vòng β-lactam. Gồm penicillin, cephalosporin, carbapenem, monobactam. **14/20 thuốc** của đồ án là β-lactam.

**Các nhóm trong 20 thuốc của đồ án:**

| Nhóm | Thuốc |
|---|---|
| Carbapenem | meropenem, imipenem |
| Cephalosporin | cefazolin, cefuroxime, cefoxitin, ceftriaxone, ceftazidime, cefepime |
| Penicillin (+ chất ức chế) | ampicillin, ampicillin/sulbactam, piperacillin/tazobactam |
| Monobactam | aztreonam |
| Aminoglycoside | amikacin, gentamicin, tobramycin |
| Fluoroquinolone | ciprofloxacin, levofloxacin |
| Khác | tetracycline, trimethoprim/sulfamethoxazole (TMP-SMX), nitrofurantoin |

**β-lactamase.** Enzyme của vi khuẩn cắt vòng β-lactam, làm thuốc mất tác dụng. Mỗi loại phá được một số thuốc nhất định:
- **Penicillinase phổ hẹp** (blaTEM-1, blaSHV-1, blaSHV-11): chủ yếu phá penicillin. *K. pneumoniae* vốn mang SHV trên nhiễm sắc thể nên **tự nhiên kháng ampicillin**; vì thế ampicillin có 1.598/1.629 nhãn là `> 16`.
- **ESBL** (β-lactamase phổ rộng, ví dụ blaCTX-M-15, blaSHV-12): phá thêm cephalosporin thế hệ 3–4 (ceftriaxone, ceftazidime, cefepime).
- **AmpC:** phá cephalosporin kể cả cefoxitin; ít bị chất ức chế β-lactamase chặn.
- **Carbapenemase** (blaKPC, blaNDM, blaOXA-48): phá cả carbapenem, gần như mọi β-lactam.

**Chất ức chế β-lactamase.** Sulbactam, tazobactam đi kèm penicillin để chặn enzyme. Vì vậy ampicillin/sulbactam là một thuốc khác với ampicillin.

**Porin (OmpK35, OmpK36).** "Cổng" trên màng ngoài cho thuốc đi vào tế bào. Đột biến làm mất porin giúp vi khuẩn kháng carbapenem kể cả khi không có carbapenemase, nhất là khi đi kèm ESBL/AmpC.

**Bơm đẩy (efflux pump).** Protein bơm thuốc ra khỏi tế bào, ví dụ oqxAB, acrAB. Thường gây kháng nhẹ với nhiều nhóm thuốc.

**Enzyme biến đổi aminoglycoside.** Gắn thêm nhóm hóa học vào aminoglycoside để thuốc mất tác dụng. Tên theo kiểu aac (acetyl), aph (phosphate), ant/aad (nucleotide), ví dụ aac(6')-Ib, aac(3)-IIe.

**16S methylase (armA, rmt).** Biến đổi đích của aminoglycoside trên ribosome, gây kháng rất mạnh với cả nhóm.

**AMRFinder (AMRFinderPlus, NCBI).** Công cụ quét genome, so với thư viện các gene và đột biến kháng thuốc đã biết. Kết quả là một bảng, mỗi dòng là một lần phát hiện.

**Lần phát hiện (call, "lời gọi").** Một dòng của AMRFinder: gene X ở vị trí Y trên contig Z. Ví dụ: "contig 0002, vị trí 44373–45230: blaSHV-11, Class BETA-LACTAM". Cả 1.667 isolate có 26.137 lần phát hiện kháng thuốc. Khoảng 19% không gán được duy nhất cho một protein trong đồ án, nên không có cờ.

**Type (AMRFinder).** Loại phát hiện: AMR (kháng thuốc), STRESS (chịu kim loại nặng, chất diệt khuẩn), VIRULENCE (độc lực, giúp gây bệnh).

**Class (nhóm, AMRFinder).** Họ kháng sinh mà gene làm kháng. Class ghép bằng `/` nghĩa là kháng cả hai họ. Trong dữ liệu:

| Class | Gene ví dụ | Số lần phát hiện | Liên quan thuốc trong đồ án |
|---|---|---:|---|
| BETA-LACTAM | blaKPC, blaCTX-M, blaSHV, blaTEM | 6.356 | 14 thuốc β-lactam |
| QUINOLONE | gyrA, parC (đột biến), qnrB | 3.748 | ciprofloxacin, levofloxacin |
| PHENICOL/QUINOLONE | oqxA, oqxB (bơm đẩy) | 3.244 | một phần quinolone |
| AMINOGLYCOSIDE | aac, aph, aadA, armA | 3.155 | amikacin, gentamicin, tobramycin |
| FOSFOMYCIN | fosA | 1.738 | không |
| EFFLUX, MULTIDRUG | acrF, emrD, ramR | 1.790 | gián tiếp |
| TRIMETHOPRIM | dfrA | 1.371 | TMP-SMX |
| SULFONAMIDE | sul1, sul2 | 1.291 | TMP-SMX |
| MACROLIDE | mph(A) | 1.032 | không |
| PHENICOL | catA, floR | 1.017 | không |
| TETRACYCLINE | tet(A), tet(D) | 817 | tetracycline |
| AMINOGLYCOSIDE/QUINOLONE | aac(6')-Ib-cr | 377 | cả hai họ |
| COLISTIN, RIFAMYCIN, STREPTOTHRICIN, BLEOMYCIN… | mgrB, arr, sat2 | khoảng 200 | không |

Nitrofurantoin không có Class tương ứng.

**Subclass (phân lớp, AMRFinder).** Thuốc cụ thể hoặc nhóm nhỏ trong Class. Có 31 giá trị trong dữ liệu. Với β-lactam:

| Subclass | Ý nghĩa | Gene ví dụ | Số lần phát hiện | Số isolate |
|---|---|---|---:|---:|
| BETA-LACTAM (chung) | Không nói rõ nhóm nhỏ | blaSHV-11, blaTEM-1 | 2.552 | 1.502 |
| CARBAPENEM | Kháng carbapenem | blaKPC-2; đột biến porin ompK35, ompK36 | 1.927 | 1.081 |
| CEPHALOSPORIN | Kháng cephalosporin | blaCTX-M-15, blaCTX-M-14, blaOXA-1 | 1.519 | 1.113 |
| CEFIDEROCOL/CEPHALOSPORIN | Như trên, thêm cefiderocol | blaSHV-12 | 350 | 350 |
| CEFIDEROCOL | Chỉ cefiderocol | cirA | 8 | 8 |

Lưu ý: Subclass CARBAPENEM gồm cả đột biến mất porin, không chỉ carbapenemase. Các Class khác cũng có Subclass, ví dụ aminoglycoside có STREPTOMYCIN, GENTAMICIN, KANAMYCIN, AMIKACIN/KANAMYCIN/TOBRAMYCIN; tetracycline có TETRACYCLINE, TIGECYCLINE.

**Cờ phân lớp trong G1.** Hiện chỉ có 2 cờ: carbapenem và cephalosporin, vì β-lactam là Class duy nhất mà một cờ Class gộp các gene có mức kháng rất khác nhau (blaKPC-2 và blaSHV-11 đều là "β-lactam"). Chưa có cờ cho Subclass aminoglycoside; đây là thiếu sót đã ghi nhận.

---

## 3. Phần tử di động (MGE)

**MGE (mobile genetic element).** Đoạn DNA có thể di chuyển trong genome hoặc giữa các vi khuẩn, thường mang theo gene kháng thuốc.

**Transposon (Tn).** Đoạn DNA "nhảy" được từ chỗ này sang chỗ khác. Ví dụ Tn4401 mang blaKPC.

**IS (insertion sequence).** Transposon ngắn nhất, thường chỉ mang gene transposase. Ví dụ ISKpn6, ISKpn7 nằm hai bên blaKPC trong Tn4401; ISEcp1 thường nằm trước blaCTX-M.

**Transposase.** Enzyme cắt và dán transposon/IS. Trong G1 có tên kiểu tnpA, tnpR.

**Integron và integrase.** Integron là "giá đỡ" chứa một dãy cassette gene kháng thuốc; integrase (intI) chèn cassette vào. Ví dụ cassette dfrA, aadA thường nằm sau sul1 trong integron lớp 1.

**Recombinase / resolvase.** Enzyme cắt và nối lại DNA, giúp tái tổ hợp.

**Tiếp hợp (conjugation).** Cách plasmid truyền từ vi khuẩn này sang vi khuẩn khác qua tiếp xúc. Gene liên quan: tra, mob, relaxase.

**Cờ MGE trong G1 (4).** Integrase, transposase/IS, recombinase, tiếp hợp. Lấy bằng tìm từ khóa trên mô tả của Bakta, nên có thể sót hoặc nhầm. Khoảng 8,7% node có cờ transposase/IS, 8,0% có cờ tiếp hợp.

---

## 4. MIC, nhãn và chỉ số lâm sàng

**MIC (nồng độ ức chế tối thiểu).** Nồng độ thuốc thấp nhất (mg/L) làm vi khuẩn không mọc được. MIC càng cao thì vi khuẩn càng kháng.

**Nấc pha loãng và thang log₂.** MIC đo theo các nấc gấp đôi: 0,5; 1; 2; 4; 8; 16 mg/L. Lấy log₂ thì mỗi nấc cách nhau 1 đơn vị (4 mg/L là 2, 16 mg/L là 4). Mô hình dự đoán trên thang log₂.

**BD-Phoenix.** Máy đo kháng sinh đồ tự động dùng cho cả cohort. Mỗi thuốc chỉ đo trong một khoảng nồng độ hữu hạn.

**Nhãn chính xác và nhãn bị cắt (censored).**
- Chính xác: "MIC = 4".
- Cắt trái: "MIC ≤ 4", tức vi khuẩn không mọc ở nồng độ thấp nhất đã thử.
- Cắt phải: "MIC > 16", tức vẫn mọc ở nồng độ cao nhất đã thử.

Phần lớn nhãn bị cắt. Ví dụ ampicillin có 1.598/1.629 nhãn là `> 16`.

**Loss có xét cận (NLL khoảng).** Với nhãn `> 16`, mô hình được tính điểm theo xác suất nó đặt cho đoạn (16, +∞), chứ không ép về một số cụ thể.

**Ngưỡng (breakpoint).** Giá trị MIC để xếp vi khuẩn vào S, I hoặc R. Đồ án dùng ngưỡng **CLSI 2017**.

**S / I / R.** Nhạy (susceptible), trung gian (intermediate), kháng (resistant). Khi tính VME/ME, đồ án **bỏ nhóm I**.

**CLSI.** Viện tiêu chuẩn xét nghiệm lâm sàng Hoa Kỳ, ban hành ngưỡng S/I/R. Ngưỡng thay đổi theo năm.

**VME (very major error).** Isolate thật sự **kháng** nhưng bị đoán là **nhạy**, chia cho tổng isolate kháng. Lỗi nguy hiểm nhất: bác sĩ có thể dùng thuốc không có tác dụng.

**ME (major error).** Isolate thật sự **nhạy** nhưng bị đoán là **kháng**, chia cho tổng isolate nhạy. Làm bỏ phí một thuốc dùng được.

**Cách đồ án đổi dự đoán thành S/I/R.** Lấy μ dự đoán, làm tròn về nấc pha loãng gần nhất, rồi so với ngưỡng. Dự đoán rơi vào I không tính là lỗi.

**EA (essential agreement).** Tỉ lệ dự đoán nằm trong ±1 nấc pha loãng so với MIC thật, tính trên nhãn chính xác.

**MNAR (thiếu không ngẫu nhiên).** Nhãn bị thiếu theo một quy luật liên quan đến chính giá trị đó. Ví dụ nitrofurantoin chỉ có nhãn ở 54% isolate, và isolate kháng meropenem ít có nhãn này hơn (46% so với 58%).

---

## 5. Dòng vi khuẩn và chia dữ liệu

**MLST và ST (sequence type).** Cách xếp loại isolate theo trình tự 7 gene "giữ nhà". Mỗi tổ hợp là một ST. Các isolate cùng ST có quan hệ họ hàng gần.

**Dòng (lineage).** Nhóm isolate có chung tổ tiên gần, thường được đại diện bằng ST. **ST258** (401 genome) và **ST307** (575 genome) là hai dòng lớn, chiếm 60% cohort. ST258 thường mang KPC.

**Mash và mẫu gần trùng.** Mash đo khoảng cách nhanh giữa hai genome. Hai genome có khoảng cách dưới 0,001 coi là **gần như giống hệt** và phải nằm cùng một tập khi chia dữ liệu.

**Train / validation / test.**
- Train: dữ liệu để mô hình học.
- Validation: dùng để chọn cấu hình và dừng sớm.
- Test: chỉ dùng một lần ở cuối. **Test chưa được đọc** trong mọi kết quả hiện tại.

**Split `exploratory_species_qc_seed42` (split Mash).** Chia theo nhóm Mash: tránh mẫu gần trùng nằm ở hai tập, nhưng cùng một ST vẫn có thể ở cả train và validation. 1.142 train, 164 validation. Đây là split của mọi kết quả trong báo cáo.

**Split `exploratory_lineage_st_seed42` (split ST).** Chia theo ST: không ST nào nằm ở hai tập. Trả lời câu hỏi "mô hình có dùng được cho dòng chưa gặp không". Chưa có kết quả mô hình trên split này.

**Rò rỉ (leakage).** Thông tin của tập đánh giá lọt vào lúc huấn luyện, làm kết quả đẹp giả. Ví dụ dựng đồ thị nối isolate với isolate theo độ giống genome (G7) dễ để mô hình "nhận ra dòng" thay vì học cơ chế.

---

## 6. Học máy cơ bản

**Vector.** Một dãy số biểu diễn một đối tượng. Ví dụ mỗi protein được biểu diễn bằng vector \(h_p\) gồm 64 số.

**Embedding (bảng tra học được, embedding layer).** Dùng cho đối tượng rời rạc như một family hay một allele: mô hình giữ một **bảng**, mỗi dòng là một vector ngắn, mỗi đối tượng có một dòng. Khi cần, mô hình tra dòng tương ứng (giống tra từ điển). Điểm khác với one-hot là các số trong bảng **không cố định**: ban đầu là số ngẫu nhiên, rồi được cập nhật cùng các trọng số khác trong lúc huấn luyện, để các đối tượng có tác động giống nhau lên MIC có vector gần nhau. Ví dụ trong đồ án: bảng family có 16 số mỗi dòng (`nn.Embedding(families, 16)`), bảng allele có 8 số mỗi dòng. Về mặt toán, nó tương đương nhân one-hot với một ma trận học được, nhưng tra bảng nhanh hơn. Hạn chế: đối tượng hiếm hoặc chưa từng thấy trong train thì dòng của nó gần như chưa được học (liên quan đến câu hỏi tổng quát hóa sang dòng mới).

**Embedding chuỗi.** Vector tóm tắt một chuỗi amino acid, do CNN tính ra, khác với embedding dạng bảng tra ở trên: không có bảng theo từng protein, vì CNN tính được cho mọi chuỗi, kể cả chuỗi chưa từng thấy.

**Học tự giám sát bằng che chữ (masked-residue pretraining).** Cách huấn luyện không cần nhãn: che ngẫu nhiên 15% amino acid của một chuỗi rồi bắt mạng đoán lại. Muốn đoán đúng, mạng phải học các quy luật của chuỗi protein. Đồ án chỉ dùng chuỗi của tập train, không dùng nhãn MIC, rồi đóng băng CNN.

**Đóng băng (freeze).** Giữ nguyên trọng số của một mô-đun, không cập nhật nữa trong các lần huấn luyện sau.

**Lớp Linear.** Phép nhân vector với ma trận cộng hằng số: \(y = Wx + b\).

**ReLU.** Hàm \(\max(0, x)\), giúp mạng học quan hệ phi tuyến.

**Sigmoid \(\sigma\).** Biến một số bất kỳ thành số trong khoảng (0, 1). Dùng làm "cổng".

**Softmax.** Biến một dãy số thành các tỉ lệ dương có tổng bằng 1. Dùng trong attention.

**MLP.** Vài lớp Linear xen kẽ ReLU.

**Residual (skip connection).** Cộng đầu vào vào đầu ra: \(x + f(x)\). Giữ lại thông tin gốc, giúp mạng sâu học ổn định.

**LayerNorm.** Chuẩn hóa vector để các số không quá lớn hay quá nhỏ.

**Dropout.** Tắt ngẫu nhiên một phần số khi huấn luyện để tránh học thuộc.

**One-hot.** Vector toàn 0 trừ một vị trí bằng 1. One-hot thuốc dài 20, cho biết "đây là thuốc nào" mà không có thông tin hóa học.

**Fingerprint Morgan.** Vector mô tả cấu trúc phân tử (các nhóm nguyên tử xuất hiện), tính từ công thức SMILES. Thuốc giống nhau về hóa học có fingerprint giống nhau.

**SMILES.** Cách viết công thức phân tử thành một chuỗi ký tự. Đồ án lấy từ PubChem.

**CNN (mạng tích chập).** Mạng đọc chuỗi theo cửa sổ trượt. Đồ án dùng CNN tự huấn luyện trên chuỗi protein train để tạo embedding chuỗi 128 chiều, rồi đóng băng.

**Hàm băm (hash function).** Hàm biến một dữ liệu bất kỳ (chuỗi chữ, bộ số) thành một số nguyên lớn trông như ngẫu nhiên, nhưng **cùng đầu vào luôn cho cùng kết quả**. Đồ án dùng blake2b.

**Băm có dấu (signed feature hashing; trong đồ án gọi "hash biến thể").** Cách đổi một danh sách biến đổi có độ dài thay đổi thành **vector cố định 128 chiều** mà không cần lập từ điển mọi đột biến có thể có. Với mỗi biến đổi (khác biệt so với bản tham chiếu):
1. Ghép các thành phần thành một chuỗi, ví dụ `"famX|AA_SUB|83|0|S|I"` (họ, loại, vị trí, offset, base cũ, base mới), rồi băm ra một số nguyên \(h\).
2. **Chọn ô:** \(h \bmod 128\) cho biết cộng vào ô thứ mấy trong 128 ô.
3. **Chọn dấu:** một bit khác của \(h\) quyết định cộng **+1** hay **−1**. Đây là chữ "có dấu".
4. Cộng ±1 vào ô đó. Làm vậy cho mọi biến đổi của protein.

Tính chất:
- Cùng một đột biến (ví dụ gyrA S83I) luôn vào cùng một ô với cùng một dấu ở mọi isolate, nên mô hình học được "ô 57 dương nghĩa là có đột biến này".
- Đột biến chưa từng thấy trong train vẫn được xử lý, vì không cần tra từ điển.

**Va chạm** (hai biến đổi khác nhau rơi vào cùng ô) là không tránh khỏi vì chỉ có 128 ô.
- Không có dấu (luôn +1): hai đột biến trùng ô cộng dồn thành 2, trông như một tín hiệu mạnh dù không liên quan.
- Có dấu: chúng có xu hướng triệt tiêu nhau (+1 và −1), và tích vô hướng giữa hai vector sau băm là ước lượng không chệch của tích vô hướng ban đầu.
- Để bù thông tin bị lẫn, đồ án thêm hai khối khác vào vector biến thể: vị trí tương đối (48 chiều) và base cũ/mới (48 chiều).
- Chưa đo riêng mức nhiễu do va chạm; muốn có số cụ thể cần chạy đối chứng với kích thước băm lớn hơn.

*Thuộc mảng nào:* học máy, mục **kỹ thuật đặc trưng (feature engineering)** và **giảm chiều dữ liệu**. Tên chuẩn là **feature hashing** hay **hashing trick** (Weinberger và cộng sự, ICML 2009, "Feature Hashing for Large Scale Multitask Learning"); bản "có dấu" là bản thêm hàm dấu ±1. Gốc ý tưởng đến từ cấu trúc dữ liệu **bảng băm** và từ **Count Sketch** (Charikar và cộng sự, 2002) trong thuật toán xử lý dữ liệu luồng. Có sẵn trong thư viện: `sklearn.feature_extraction.FeatureHasher`, `HashingVectorizer` (tham số `alternate_sign=True`), Vowpal Wabbit.

*Liên quan nhưng khác:* random projection (Johnson–Lindenstrauss) cũng giảm chiều bằng phép chiếu ngẫu nhiên; Mash (MinHash) cũng dùng hàm băm trong tin sinh học nhưng để ước lượng độ giống giữa hai tập, không phải để tạo đặc trưng.

**Cờ chất lượng.** 12 giá trị 0/1 hoặc tỉ lệ cho biết dữ liệu của một protein đáng tin đến đâu: allele có xác minh được không, gene gần mép contig, có mã dừng giữa chuỗi, họ protein chưa rõ hoặc mơ hồ, gióng hàng với bản tham chiếu không chắc chắn, v.v.

**Bản tham chiếu của family.** Protein đại diện của một family, dùng làm mốc để so: mỗi protein của isolate được gióng hàng với nó, và các khác biệt (thay, chèn, mất) trở thành "biến thể".

**Attention.** Cơ chế tính trọng số cho từng phần tử rồi cộng có trọng số. Có câu hỏi (query), khóa (key), giá trị (value). Nhiều "head" là nhiều bộ trọng số song song.

**Pooling.** Gộp tập vector của nhiều protein thành một vector cho cả isolate. Mean/max lấy trung bình và giá trị lớn nhất; attention lấy tổng có trọng số.

**Học đa nhiệm (multi-task).** Một mô hình học nhiều mục tiêu cùng lúc. Ở đây là 20 thuốc.

**Huấn luyện, epoch, batch.** Epoch là một lượt đi qua toàn bộ train. Batch là nhóm mẫu xử lý cùng lúc (16 isolate).

**AdamW, learning rate.** Thuật toán cập nhật trọng số; learning rate là bước cập nhật (10⁻³).

**Dừng sớm (early stopping).** Dừng huấn luyện khi chỉ số validation không cải thiện sau một số epoch (20). Checkpoint tốt nhất trên validation được giữ lại.

**Seed.** Số khởi tạo cho phần ngẫu nhiên (trọng số ban đầu, thứ tự dữ liệu trong batch, dropout, phép xáo trộn cạnh). Cùng seed, cùng dữ liệu, cùng code thì chạy lại ra cùng kết quả; đổi seed thì kết quả dao động. Trong đồ án, đổi seed làm macro NLL lệch 0,03–0,07, lớn hơn nhiều sai khác giữa các cấu hình, nên mỗi cấu hình chạy 3 seed (42, 43, 44), báo trung bình ± độ lệch chuẩn, và chỉ tin một cải thiện khi cả 3 seed cùng dấu (hiệu macro NLL "mới − đối chứng" của từng seed đều âm, tức cấu hình mới tốt hơn ở cả 3 seed). Seed không thay cho dữ liệu độc lập: nó đo nhiễu do huấn luyện, không đo nhiễu do chọn isolate (phần đó do fold và bootstrap đo).

**Học thuộc (overfitting).** Mô hình nhớ train nhưng kém trên dữ liệu mới.

**XGBoost (M2).** Mô hình cây quyết định tăng cường; mạnh với dữ liệu dạng bảng và tự học được tương tác giữa đặc trưng.

---

## 7. Đồ thị và GNN

**Đồ thị (graph).** Tập **node** (đỉnh) và **cạnh** nối các node. Cạnh có thể có hướng và có đặc trưng riêng.

**Láng giềng (neighbor).** Các node nối trực tiếp với một node.

**Đặc trưng node / cạnh.** Thông tin gắn với mỗi node / mỗi cạnh. Xem chi tiết G1 ở mục 8.

**GNN (mạng nơ-ron đồ thị).** Mạng học trên đồ thị, cập nhật vector của mỗi node theo láng giềng.

**Truyền tin (message passing).** Mỗi lớp GNN: mỗi node nhận "tin" từ láng giềng, gộp lại, rồi cập nhật vector của mình. Hai lớp nghĩa là node nhận được tin từ láng giềng cách 2 bước.

**GCN.** Dạng GNN cơ bản (Kipf & Welling 2017): lấy trung bình vector láng giềng có chuẩn hóa theo bậc.

**Cổng cạnh (edge gating).** Mỗi cạnh có một số từ 0 đến 1 học được, quyết định node nghe láng giềng đó nhiều hay ít. Lớp `GatedLayer` của đồ án dùng cách này.

**Làm mịn quá mức (oversmoothing).** Sau nhiều lớp truyền tin, các node kề nhau trở nên gần như giống hệt nhau. Ở G1 bản đầu, cosine giữa gene kề nhau tăng từ khoảng 0,39 lên 0,75–0,91.

**Cosine similarity.** Đo hai vector cùng hướng đến đâu: 1 là giống hệt, 0 là không liên quan.

**Đồng tính / dị tính (homophily / heterophily).** Đồng tính: node nối nhau thường giống nhau (bạn bè cùng sở thích). Dị tính: node nối nhau thường khác nhau. Bối cảnh gene là dị tính: blaKPC nằm cạnh transposase, nhưng transposase cũng có ở isolate nhạy.

**H2GCN.** GNN cho đồ thị dị tính (NeurIPS 2020). Ý chính dùng trong đồ án: tách vector của chính node khỏi vector láng giềng (ego/neighbor separation).

**GCNII, initial residual.** Mỗi lớp giữ lại một phần vector ban đầu để chống làm mịn quá mức. `gate2ir` giữ 20%.

**JK (Jumping Knowledge).** Nối đầu ra của mọi lớp GNN lại. Chưa làm.

**Đồ thị con (subgraph).** Một phần của đồ thị lớn. G1 chỉ giữ khoảng 566 gene quanh gene AMR và gene di động.

---

## 8. Kiến trúc và tên cấu hình trong đồ án

Đánh số khối theo sơ đồ kiến trúc ở [tài liệu 03, mục 1](03_MO_HINH_KET_QUA.md#1-kiến-trúc-đa-thuốc-hiện-hành).

**① Encoder protein.** Biến 5 loại thông tin của mỗi protein (biến thể, embedding chuỗi, 12 cờ chất lượng, family, allele) thành vector \(h_p\) 64 chiều. Dùng chung cho mọi protein.

**Nhánh tập (set branch, `*_set`).** Coi isolate là một **tập** protein, không quan tâm vị trí: \(u_p = h_p\). Mô hình nền.

**② Nhánh đồ thị G1 (đồ thị bối cảnh gene).** Đồ thị con của từng isolate. Hạt giống là gene AMR (AMRFinder) và gene di động. Node là gene trong bán kính 5 gene quanh hạt giống, cạnh nối gene cách nhau ≤ 3 vị trí trên cùng contig. Nhánh này **sửa vector** của các gene trong đồ thị con, không tạo vector riêng.

**Đặc trưng cạnh G1 (4).**

| Đặc trưng | Ý nghĩa |
|---|---|
| Khoảng cách thứ hạng | Cách nhau 1, 2 hay 3 gene (chia cho 3) |
| Khoảng cách bp | Khoảng trống DNA giữa hai gene (log, 0 nếu chồng lấn) |
| Cùng chiều phiên mã | 1 nếu cùng chiều |
| Gene nguồn nằm trước | 1 nếu cạnh đi từ vị trí nhỏ sang lớn trên contig (vị trí tọa độ, không phải chiều phiên mã) |

**Đặc trưng node G1 (22).**

| Nhóm | Số cờ | Giá trị |
|---|---|---|
| Khoảng cách tới đầu trái / đầu phải contig (tối đa 5 gene, chia 5) | 2 | 0; 0,2; 0,4; 0,6; 0,8; 1 |
| Class AMRFinder (10 nhóm) + "lớp khác" | 11 | 0 hoặc 1 |
| Subclass carbapenem, cephalosporin | 2 | 0 hoặc 1 |
| Đột biến điểm | 1 | 0 hoặc 1 |
| Stress, độc lực | 2 | 0 hoặc 1 |
| MGE: integrase, transposase/IS, recombinase, tiếp hợp | 4 | 0 hoặc 1 |

Các cờ không loại trừ nhau. 76% node không có cờ AMR hay MGE nào. Khoảng 29% node có ít nhất một đầu sát mép contig.

**Ba chế độ cạnh (đối chứng).**
- **Cạnh thật (`real`):** cạnh nối gene kề nhau trên contig.
- **Cạnh xáo trộn (`shuffled`):** giữ khung cạnh, nhưng hoán vị ngẫu nhiên vector gene trong đồ thị con, nên láng giềng là gene bất kỳ của cùng isolate.
- **Không cạnh (`noedges`):** bỏ hết cạnh; các lớp vẫn chạy với cùng số tham số, mỗi gene chỉ tự biến đổi.

Cạnh thật chỉ có ích khi tốt hơn **cả** xáo trộn **và** không cạnh.

**Hai cách ghép.**
- **Thay thế (`replace`, bản đầu):** \(u_p = c_p\); vector gốc mất.
- **Cổng (`gated`, bản sửa):** \(u_p = h_p + \sigma(W[h_p\|c_p]) \odot \text{proj}(c_p)\); vector gốc được giữ, bối cảnh chỉ cộng thêm.

**③ Pooling theo thuốc.** Mỗi thuốc có một câu hỏi attention riêng, ra 20 vector \(z_{i,d}\) cho mỗi isolate.

**④ Biểu diễn thuốc.** One-hot (`onehot`), one-hot nhóm (`group`), fingerprint (`mol`), fingerprint + one-hot (`molid`).

**⑤ ML-GCN (đồ thị thuốc).** Đồ thị 20 node thuốc. Cạnh 1 giữa thuốc cùng nhóm, 0,5 giữa các nhóm β-lactam. Vector thuốc đi qua GCN 2 lớp có residual. Biến thể: theo nhóm (`mlgcn_class`), hoán vị tên thuốc (`mlgcn_shuffled`), tự học (`mlgcn_learned`, kiểu A-GCN).

**⑥ Head.** MLP trên \([z_{i,d} \| e_d]\), ra μ (cộng với MIC trung bình train của thuốc) và σ.

**⑦ Loss.** NLL có xét cận, trung bình trong từng thuốc rồi qua 20 thuốc.

**Tên cấu hình.**

| Tên | Ý nghĩa |
|---|---|
| `meanmax_set` | Nhánh tập, pooling mean/max |
| `attn_set` | Nhánh tập, attention theo thuốc, one-hot |
| `attn_real` / `attn_shuffled` / `attn_noedges` | G1 bản đầu (thay thế, 2 lớp), 3 chế độ cạnh |
| `attn_real_mol`, `attn_real_group` | G1 bản đầu, cạnh thật, thuốc là fingerprint / one-hot nhóm |
| `gate1_*` | G1 cổng, 1 lớp, 3 chế độ cạnh |
| `gate2ir_*` | G1 cổng, 2 lớp + initial residual, 3 chế độ cạnh |
| `attn_set_mol`, `attn_set_molid` | Nhánh tập, thuốc là fingerprint / fingerprint + one-hot |
| `mlgcn_class` / `mlgcn_shuffled` / `mlgcn_learned` | Nhánh tập + ML-GCN |

**M0.** Mốc đơn giản nhất: dự đoán theo phân bố MIC train của từng thuốc, không nhìn genome. Macro NLL 0,844.

**G2–G7.** Các loại đồ thị khác trong kế hoạch: pangenome (G2), tri thức cơ chế (G3), STRING mở rộng (G4), đồng chọn lọc (G5), plasmid (G6), isolate–isolate (G7, không dùng vì rò rỉ dòng).

**STRING.** Cơ sở dữ liệu tương tác protein–protein. Nhánh STRING cũ (A–D) bỏ sót carbapenemase vì chúng không có trong STRING.

---

## 9. Đánh giá và thống kê

**NLL (negative log-likelihood).** Đo mô hình đặt bao nhiêu xác suất vào nhãn thật; thấp hơn là tốt hơn. Phạt cả đoán sai lẫn tự tin quá mức.

**Macro / micro NLL.** Macro: trung bình trong từng thuốc rồi trung bình đều 20 thuốc (thuốc nào cũng quan trọng như nhau). Micro: trung bình trên mọi cặp isolate–thuốc. **Chỉ số chính là macro.**

**Cặp isolate–thuốc.** Một ô trong bảng 1.630 × 20. Validation có 3.161 cặp có nhãn.

**Độ lệch chuẩn giữa seed.** Kết quả thay đổi bao nhiêu khi chỉ đổi seed. Hiện khoảng 0,03–0,07, lớn hơn phần lớn sai khác giữa các cấu hình.

**Paired bootstrap.** Lấy mẫu lại các isolate validation có hoàn lại nhiều lần, mỗi lần tính hiệu hai cấu hình **trên cùng các isolate**. Cho khoảng tin cậy của hiệu. Chỉ phản ánh nhiễu do chọn isolate, không gồm nhiễu do seed.

**Khoảng tin cậy 95% (CI).** Khoảng chứa hiệu thật với độ tin cậy 95% (theo bootstrap). Nếu CI chứa 0 thì chưa phân biệt được hai cấu hình.

**Kết quả âm.** Thí nghiệm cho thấy ý tưởng không giúp. Vẫn có giá trị khi có đối chứng đầy đủ.

---

## 10. Ý tưởng từ lĩnh vực khác

**Recommender (hệ gợi ý).** Bài toán điền ma trận user × item. Trong đồ án: isolate là user, thuốc là item, MIC là rating. Chi tiết: [Idea 1a](../Idea%201a%20-%20Recommender%20isolate%20x%20thuoc.md).

**Cold-start.** User mới chưa có tương tác nào. Isolate test là cold-start hoàn toàn vì không có nhãn nào.

**Hai tháp (two-tower).** Một tháp biểu diễn user, một tháp biểu diễn item, rồi ghép lại. Mô hình hiện tại thuộc dạng này (tháp isolate và tháp thuốc).

**ML-GCN.** Phân loại ảnh đa nhãn (CVPR 2019): dựng đồ thị trên các nhãn để các nhãn liên quan chia sẻ thông tin. Đồ án dùng ý này cho 20 thuốc.

**A-GCN.** Biến thể của ML-GCN: đồ thị giữa nhãn do mô hình tự học.

**MMoE / PLE.** Học đa nhiệm trong quảng cáo: nhiều "chuyên gia", mỗi nhiệm vụ một cổng chọn chuyên gia. Đề xuất cho tuần tới: mỗi thuốc tự chọn có dùng nhánh đồ thị hay không.

**Seesaw / negative transfer.** Trong học đa nhiệm: nhiệm vụ này tốt lên thì nhiệm vụ kia tệ đi. Ví dụ cạnh thật hại carbapenem nhưng giúp aminoglycoside.

**MIL (multiple instance learning).** Từ giải phẫu bệnh số: một ảnh lớn cắt thành nhiều mảnh, chỉ có một nhãn cho cả ảnh. Tương ứng: genome là "túi" 5.000 protein, chỉ vài gene quyết định.

**V-REx / GroupDRO / EERM.** Phương pháp tổng quát hóa ngoài phân phối: ép mô hình làm tốt đều trên mọi "môi trường" (ở đây là các ST), để học cơ chế thay vì dấu vết dòng.

---

## 11. Xếp hạng node (Idea 9)

**Xếp hạng node (node ranking).** Chấm điểm từng gene family của một isolate rồi chỉ giữ top-k, để giảm ~5.000 node mỗi isolate xuống một tập nhỏ trước khi dựng graph mới. Hai độ đo đã làm: B (thông tin tương hỗ, có nhãn) và F (prior sinh học, không nhãn). Xem [Độ đo xếp hạng node protein](../Độ%20đo%20xếp%20hạng%20node%20protein.md).

**NMI (normalized mutual information).** Mức gene có/không liên quan tới nhãn R/S, chia cho entropy của nhãn để so được giữa các thuốc. Tính chỉ trên tập train.

**Prior sinh học (độ đo F).** Chọn node bằng kiến thức đã biết, không dùng nhãn. Năm tập lồng nhau: T0 = gene AMRFinder gọi + đột biến điểm; T0c = T0 + danh sách curated (44 gene, do người viết soạn, là giả định); T1 = T0c + gene cùng operon; T2 = T1 + gene cách ≤ 5 kb; T3 = T1 + gene cách ≤ 15 kb (T3 chứa T2). Trung vị 15/66/71/78/83 node mỗi isolate. Mã: `mic_gnn/multidrug/rank_nodes_prior.py`; kết quả ở mục 6 của [Idea 9](../Idea%209%20-%20Xep%20hang%20node%20theo%20MI.md).

**Đồ thị to (đồ thị chung + masking).** Một đồ thị dùng cho mọi isolate: tập đỉnh và tập cạnh cố định, đánh số một lần; mỗi isolate bật một phần (masking). Đỉnh là family (không phải protein vật lý, vì protein chỉ thuộc một isolate), nên cùng một gene luôn có cùng chỉ số đỉnh ở mọi isolate; protein cùng family trong một isolate gộp thành một đỉnh. Tập cạnh = mọi cặp family từng kề nhau ở isolate train; mỗi isolate chỉ bật cạnh mà hai gene thật sự kề nhau trong genome của nó ("mặt nạ cạnh theo isolate"). Nếu bật theo có mặt hai đầu thì cạnh lại gần như hằng số. Trên train: 16.107 đỉnh, 78.227 cạnh, mỗi isolate dùng ~32% đỉnh.

**Family số 0.** Chỗ giữ tạm cho protein chưa gán được family (không đạt ngưỡng BLAST hoặc Panaroo không giữ). Không phải một gene; bị loại khi dùng family làm đỉnh.

**Cạnh lạ.** Cạnh của isolate validation/test mà hai family chưa từng kề nhau ở train. Ở G1 vẫn dùng bình thường, vì mô hình không học tham số riêng cho từng cạnh.

**Đỉnh đột biến điểm (`pm:`).** Một đỉnh cho mỗi đột biến điểm cụ thể do AMRFinder gọi, ví dụ `pm:gyrA_S83I`. Cần vì gene như gyrA có ở mọi chủng: biết "có gyrA" không giúp gì, thông tin nằm ở chỗ gyrA có bị đột biến không. Hình dung gyrA là ổ khóa mà thuốc (chìa) tra vào: chủng nào cũng có ổ khóa, nhưng nếu một mảnh ở vị trí 83 bị thay thì chìa không vừa nữa; đỉnh `pm:gyrA_S83I` là bóng đèn sáng khi có đúng kiểu thay đó. Trên G1 hiện để cô lập (không cạnh), vì đột biến là "lỗi chính tả" bên trong một gene chứ không phải gene nằm cạnh gene khác.

**Cạnh cũ (cạnh cố định).** Cạnh được quyết định trước khi học, từ nguồn ngoài hoặc quy tắc cố định: STRING (cơ sở dữ liệu tương tác protein), G1 (gene nằm cạnh nhau trên DNA), ML-GCN (đồ thị giữa 20 thuốc). Trong đồ án chúng gần như giống nhau ở mọi isolate, nên truyền tin qua chúng không giúp phân biệt mẫu.

**Cạnh học được (tương tác học được).** Không vẽ dây trước; mô hình tự học cặp node nào cùng có mặt thì ảnh hưởng tới kháng thuốc (hướng Idea 1d). Cấu trúc tương tác chung cho mọi isolate, còn trạng thái node (có/không gene, đột biến) khác nhau theo isolate.

**Operon.** Chuỗi gene liền nhau, cùng strand, cách nhau ngắn (ở đây ≤200 bp), thường được phiên mã cùng nhau. Gene nằm cạnh một gene kháng thuốc cùng operon được coi là có liên quan.

**Seed mở rộng.** Gene AMR dùng làm điểm xuất phát để kéo thêm gene lân cận vào tập. Chỉ gene AMR không phải đột biến điểm và có family ở ≤90% isolate train mới được làm seed; gene nội tại (blaSHV, fosA, oqxAB) bị loại vì sẽ kéo cùng một nhóm gene lõi vào mọi isolate.

**Bảng nối chính xác (`amrfinder_exact_links.tsv`).** Bảng nối lời gọi AMRFinder với `(sample_id, protein_id)` theo quy tắc bảo thủ (trình tự, tọa độ và strand phải khớp). Có 45.473 lời gọi, nhưng 10.980 lời gọi gốc không nối được. Chỉ có 2.597 dòng POINT.

**Lỗi lấy đột biến điểm (pm-node bug).** Trong `rank_nodes_prior.py`, node đột biến điểm (`pm:parC_S80I`, `pm:gyrA_S83I`...) được lấy từ bảng nối chính xác. Bảng này thiếu phần lớn lời gọi POINT, nên nhiều isolate thực tế mang đột biến lại bị tính là không mang. Hệ quả: tập prior thiếu node đột biến điểm, và các dòng ciprofloxacin, levofloxacin, cefazolin, ceftriaxone trong bảng so với MI sai (hiện `nan%` hoặc 11%). Cách sửa: đọc `pm:` từ file `*_amr.txt` gốc của AMRFinder (Subtype bắt đầu bằng POINT), như `rank_nodes_mi.py` đã làm. Phát hiện 16/11/2026, đã sửa 18/11/2026 (kết quả mới ở `runs/rank_prior_v2/`).
