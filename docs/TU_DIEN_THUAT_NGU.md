# Từ điển thuật ngữ

Cập nhật: **13/12/2026**. Giải thích thuật ngữ dùng trong các tài liệu luồng chính ([01](01_BAI_TOAN_DU_LIEU.md), [02](02_XU_LY_GENOME_DAC_TRUNG.md), [03](03_MO_HINH_DANH_GIA.md), [04](04_KET_QUA.md), [05](05_HUONG_TIEP_THEO.md)). Mỗi mục gồm định nghĩa ngắn và, khi có, ví dụ trong đồ án. Số liệu lấy từ dữ liệu của đồ án.

Mục lục:
1. [Vi khuẩn, genome và gene](#1-vi-khuẩn-genome-và-gene)
2. [Kháng thuốc và AMRFinder](#2-kháng-thuốc-và-amrfinder)
3. [Phần tử di động](#3-phần-tử-di-động-mge)
4. [MIC, nhãn và chỉ số lâm sàng](#4-mic-nhãn-và-chỉ-số-lâm-sàng)
5. [Dòng vi khuẩn và chia dữ liệu](#5-dòng-vi-khuẩn-và-chia-dữ-liệu)
6. [Học máy cơ bản](#6-học-máy-cơ-bản)
7. [Đồ thị và GNN](#7-đồ-thị-và-gnn)
8. [Kiến trúc và tên cấu hình](#8-kiến-trúc-và-tên-cấu-hình)
9. [Đánh giá và thống kê](#9-đánh-giá-và-thống-kê)
10. [Phân tích lỗi và hồ sơ cơ chế](#10-phân-tích-lỗi-và-hồ-sơ-cơ-chế)
11. [Ý tưởng mượn từ lĩnh vực khác](#11-ý-tưởng-mượn-từ-lĩnh-vực-khác)
12. [Vài lưu ý hay nhầm](#12-vài-lưu-ý-hay-nhầm)
13. [Mã hóa trình tự DNA](#13-mã-hóa-trình-tự-dna-cho-mô-hình-học-máy)

---

## 1. Vi khuẩn, genome và gene

**Nhuộm Gram.** Kỹ thuật nhuộm tiêu bản vi khuẩn do Hans Christian Gram phát minh năm 1884, thuộc vi sinh học lâm sàng (chẩn đoán phòng xét nghiệm). Các bước: nhuộm crystal violet (tím) kèm iodine, tẩy màu bằng cồn hoặc aceton, rồi nhuộm đối chiếu safranin (hồng/đỏ). Vi khuẩn giữ màu tím là Gram dương, mất màu tím và bắt màu hồng là Gram âm. Thường là bước đầu khi có mẫu bệnh phẩm, trước khi nuôi cấy và làm kháng sinh đồ (nguồn nhãn MIC của đồ án), giúp chọn kháng sinh theo kinh nghiệm. Với đồ án chỉ cần nắm ở mức khái niệm.

**Vi khuẩn Gram âm.** Nhóm vi khuẩn không giữ màu tím khi nhuộm Gram, do vách tế bào có lớp peptidoglycan mỏng và bên ngoài còn có **màng ngoài** chứa lipopolysaccharide (LPS). Vi khuẩn Gram dương thì peptidoglycan dày và không có màng ngoài. Màng ngoài là hàng rào làm nhiều kháng sinh khó thấm vào, nên Gram âm thường kháng thuốc tốt hơn. Thuốc đi vào qua các lỗ **porin** trên màng ngoài, nên mất porin là một cơ chế kháng carbapenem (xem mục Porin ở phần 2). *K. pneumoniae* là Gram âm, cùng nhóm với *E. coli*, *Pseudomonas*, *Acinetobacter*.

**Isolate (chủng phân lập).** Một mẫu vi khuẩn lấy từ một bệnh nhân rồi nuôi riêng. Mỗi isolate có một genome và một bộ nhãn MIC. Đồ án có 1.630 isolate *Klebsiella pneumoniae*.

**Genome.** Toàn bộ DNA của một isolate, gồm nhiễm sắc thể và các plasmid.

**Nhiễm sắc thể (chromosome).** Phân tử DNA chính của vi khuẩn. Gene trên nhiễm sắc thể thường có ở mọi isolate cùng loài, ví dụ blaSHV-1 của *K. pneumoniae*.

**Plasmid.** Phân tử DNA nhỏ, vòng, nằm ngoài nhiễm sắc thể. Có thể truyền giữa các vi khuẩn. Nhiều gene kháng thuốc (ví dụ blaKPC, blaCTX-M) nằm trên plasmid.

**Giải trình tự (sequencing).** Quá trình đọc ra thứ tự các nucleotide (A, T, G, C) của DNA. Quy trình điển hình: tách DNA từ vi khuẩn, cắt thành nhiều đoạn nhỏ, rồi cho máy đọc từng đoạn. Máy không đọc được cả genome liền một mạch, nên đầu ra là một đống đoạn đọc chưa có thứ tự, cần bước ghép genome để nối lại.

**Nucleotide (base).** Đơn vị cấu thành DNA, có bốn loại A, T, G, C. "Dài 150 nucleotide" hay "150 bp (base pair, cặp base)" là cách đo độ dài trình tự. Genome *K. pneumoniae* khoảng 5 triệu bp.

**Read (đoạn đọc).** Một đoạn DNA ngắn do máy giải trình tự đọc ra, là đơn vị dữ liệu thô. Máy đọc ngắn cho các read khoảng 150 nucleotide, một genome có vài triệu read. Mỗi read có thể sai vài base (lỗi đọc). Chưa biết read nằm ở đâu trong genome; phần mềm ghép phải tự tìm chỗ các read chồng lên nhau.

**Độ phủ (coverage, depth).** Trung bình mỗi vị trí trong genome được các read phủ qua bao nhiêu lần. Công thức xấp xỉ: độ phủ = (số read × độ dài read) / độ dài genome. Ví dụ 1 triệu read × 150 bp / 5 triệu bp = 30×, tức mỗi base được đọc khoảng 30 lần. Độ phủ cao thì sửa được lỗi đọc (so nhiều lần) và ít vùng bị bỏ sót, nhưng tốn chi phí hơn. Độ phủ thấp thì ghép dễ bị đứt, nhiều contig hơn. Trong tiêu đề contig của SPAdes, `cov_77.3174` là độ phủ trung bình của contig đó. Contig có độ phủ cao bất thường so với phần còn lại thường là plasmid nhiều bản sao hoặc đoạn lặp. **Độ phủ mục tiêu và độ phủ thực tế khác nhau.** Người làm thí nghiệm chọn gián tiếp độ phủ mục tiêu qua lượng dữ liệu cần đọc (ví dụ muốn 30× với genome 5 triệu bp, read 150 bp thì cần khoảng 1 triệu read). Đó chỉ là kỳ vọng. Thực tế read rơi ngẫu nhiên nên vùng được phủ nhiều, vùng ít; vùng giàu GC bị đọc kém hơn; plasmid nhiều bản sao được phủ cao hơn nhiễm sắc thể; khi nhiều mẫu chạy chung một lượt thì số read mỗi mẫu cũng khác nhau. Công cụ ghép genome không đặt độ phủ mà chỉ **đo** lại từ dữ liệu, riêng cho từng contig (con số `cov_...` trong tên contig), nên các contig của cùng một genome có độ phủ khác nhau. Theo mô hình Lander–Waterman (nhớ từ kiến thức chung, chưa kiểm tra), tỉ lệ vị trí không được phủ lần nào xấp xỉ e^(−độ phủ): khoảng 37% ở 1×, cỡ 10⁻¹³ ở 30×.

**Giải trình tự đọc ngắn (short-read).** Máy đọc DNA thành các đoạn ngắn (khoảng 150 nucleotide), rồi phần mềm ghép lại. Vùng lặp lại (như phần tử di động) khó ghép, nên genome thường vỡ thành nhiều đoạn.

**Quy trình giải trình tự Illumina (đọc ngắn).** Mô tả theo hiểu biết chung, chưa đối chiếu tài liệu kỹ thuật.
1. *Chuẩn bị mẫu (library prep):* tách DNA, cắt thành mảnh vài trăm base, gắn **adapter** (đoạn DNA đã biết) vào hai đầu để bám lên chip và làm chỗ bắt đầu đọc.
2. *Tạo cụm (cluster):* mảnh DNA bám lên mặt kính (flow cell) rồi được nhân lên tại chỗ (bridge amplification) thành một cụm vài nghìn bản sao giống hệt. Một phân tử đơn lẻ phát tín hiệu quá yếu; cả cụm cùng phát một màu thì chụp được. Mỗi cụm cho đúng một read; một flow cell có hàng trăm triệu cụm.
3. *Đọc bằng cách tổng hợp (sequencing by synthesis):* mỗi chu kỳ đọc một base của mọi cụm cùng lúc. Cho vào bốn loại nucleotide, mỗi loại gắn thuốc huỳnh quang khác màu và một nhóm chặn ở đầu nối; polymerase gắn đúng một nucleotide vào mỗi bản sao theo nguyên tắc bắt cặp; rửa sạch; chụp ảnh, màu của cụm cho biết base; hóa chất cắt thuốc nhuộm và nhóm chặn; lặp lại. 150 chu kỳ cho read 150 base.

**Lệch pha (phasing, pre-phasing) và giới hạn độ dài read.** Mọi bản sao trong cụm phải đồng bộ. Nhưng ở mỗi chu kỳ, một số bản sao không gắn được nucleotide (tụt lại một base, *phasing*) hoặc nhóm chặn bong sớm nên gắn thêm một nucleotide (chạy trước một base, *pre-phasing*). Các lệch này cộng dồn, màu của cụm bị lẫn và máy khó gọi đúng base. Ví dụ giả định: nếu mỗi chu kỳ 0,5% bản sao lệch thì sau 150 chu kỳ còn khoảng 0,995¹⁵⁰ ≈ 47% còn đồng bộ, sau 300 chu kỳ còn khoảng 22% (con số minh họa, không phải tỉ lệ thật). Thêm vào đó thuốc nhuộm và enzyme gây hư hại, một số mạch mất khỏi kính, nên tín hiệu yếu dần. Vì vậy đầu read chính xác, cuối read kém; máy cho mỗi base một điểm chất lượng và phần mềm thường cắt đoạn cuối chất lượng thấp. Đây là lý do read chỉ khoảng 150–300 base.

**Đọc cặp (paired-end).** Máy đọc cả hai đầu của mảnh DNA, mỗi đầu khoảng 150 base, cho hai read cách nhau một khoảng đã biết. Nhờ đó đọc được mảnh dài hơn giới hạn của một read, và thông tin cặp giúp ghép genome nối contig tốt hơn. Chưa biết dữ liệu của đồ án dùng đọc cặp hay đọc đơn.

**Giải trình tự ngẫu nhiên (shotgun) và điều kiện nối read.** Genome được cắt ngẫu nhiên nên các read bắt đầu ở vị trí ngẫu nhiên, không có bước nhảy cố định. Hai read nối được nếu chồng lên nhau ít nhất một đoạn tối thiểu (với đồ thị de Bruijn là ≥ k−1). Độ phủ quyết định khoảng cách trung bình giữa các điểm bắt đầu read: bằng độ dài read chia cho độ phủ (150 bp ở 30× thì cỡ 5 base một read; ở 1× thì cỡ 150, bằng độ dài read nên nhiều chỗ không có chồng lấn). Độ phủ cao không giải quyết được **vùng lặp dài hơn read** (như phần tử di động): mọi read nằm trọn trong vùng đó trông giống hệt nhau nên không biết nối vào đâu, vì thế genome thường đứt ở vùng lặp.

**Vì sao máy không đọc được cả genome liền một mạch.** Máy đọc ngắn giới hạn bởi hóa học (lệch pha và tín hiệu yếu như trên); DNA dài cũng dễ gãy khi tách chiết và được cắt chủ động ở bước chuẩn bị mẫu. Genome *K. pneumoniae* khoảng 5 triệu bp, một read 150 bp chỉ bằng khoảng 1/33.000. Máy đọc dài (PacBio, Nanopore) đọc được hàng chục nghìn base nhưng đắt hơn hoặc lỗi nhiều hơn (tùy loại) và vẫn chưa đọc nổi cả nhiễm sắc thể. Dữ liệu của đồ án dùng đọc ngắn nên có nhiều contig.

**Contig.** Một đoạn DNA liền mạch đã ghép được. Một genome đọc ngắn có thể có hàng chục đến hàng trăm contig. Đồ thị G1 chỉ nối các gene **trên cùng contig**, nên contig ngắn làm bối cảnh bị cắt cụt.

**Ghép genome (genome assembly).** Bước nối hàng triệu đoạn đọc ngắn (reads) chồng lấn nhau thành các contig, vì máy không đọc được cả genome liền một mạch. Chất lượng ghép quyết định genome vỡ thành bao nhiêu contig, từ đó quyết định gene nào được coi là "cùng contig" trong G1.

**k-mer.** Chuỗi gồm k ký tự liên tiếp trong một trình tự (DNA: k nucleotide; protein: k amino acid). Ví dụ k = 4, đoạn `ATGCGT` cho ba k-mer `ATGC`, `TGCG`, `GCGT`; một trình tự dài L có L − k + 1 k-mer. k nhỏ thì ít đặc hiệu (nhiều chỗ trùng ngẫu nhiên), k lớn thì đặc hiệu nhưng nhạy với một đột biến đơn (một base đổi làm hỏng k k-mer chứa nó). Ý nghĩa tùy ngữ cảnh:
- *Sinh học:* k-mer là "chữ" của trình tự. Một k-mer đủ dài (khoảng 21–31 nucleotide) gần như chỉ xuất hiện ở một vị trí trong genome, nên có thể coi như **dấu vân tay**: isolate mang k-mer của gene kháng thuốc thì rất có thể mang gene đó, không cần ghép hay chú giải genome. Hai genome càng chia sẻ nhiều k-mer thì càng cùng dòng. Số lần một k-mer xuất hiện trong reads còn cho biết độ phủ và số bản sao.
- *Ghép genome:* k-mer là cạnh và đỉnh của đồ thị de Bruijn (SPAdes). Đồ thị này sinh ra từ reads, không có gene hay ý nghĩa sinh học sẵn.
- *Đo khoảng cách:* Mash (MinHash) chỉ giữ một mẫu nhỏ các k-mer đã băm làm "bản phác" của genome, rồi so tỉ lệ k-mer chung để ước lượng khoảng cách. Đồ án dùng cách này để chia fold theo nhóm Mash.
- *Mô hình dạng bảng (cây quyết định, hồi quy, MLP):* mỗi k-mer là một đặc trưng (đếm hoặc có/không), rất nhiều chiều (4^k có thể), nên thường lọc hoặc băm. Đã dùng nhiều trong dự đoán kháng thuốc trực tiếp từ genome (không cần chú giải gene), nhưng khó diễn giải vì một gene bị chia thành nhiều k-mer và k-mer của vùng nền (dòng) lẫn với k-mer cơ chế.
- *Mô hình chuỗi (CNN, Transformer, mô hình ngôn ngữ DNA):* k-mer làm **token**. CNN dùng bộ lọc rộng k như một máy dò motif, một số mô hình ngôn ngữ DNA tách chuỗi thành k-mer làm từ vựng. Chuỗi cả genome quá dài (khoảng 5 triệu base) nên thường chỉ áp dụng lên từng gene hoặc từng vùng.
- *Mô hình đồ thị:* k-mer có thể là node (đồ thị de Bruijn, đồ thị k-mer chung giữa các genome) hoặc dùng làm đặc trưng cho node. Khác với G1 của đồ án: node của G1 là gene (protein), không phải k-mer, nên G1 giữ được ý nghĩa sinh học của từng node.
- *Đồ án:* không dùng k-mer làm đầu vào, mà dùng gene/family/biến thể đã chú giải (AMRFinder, Panaroo). Lý do: dễ diễn giải và gắn với cơ chế. Đánh đổi là bỏ sót những gì AMRFinder không biết (cơ chế mới, đột biến ngoài danh mục), vì k-mer thì không phụ thuộc danh mục.

**Nguồn gốc khái niệm k-mer và vì sao phải chọn k.** Ba bài toán độc lập dẫn đến k-mer (lịch sử tôi nhớ từ kiến thức chung, chưa kiểm tra bài gốc, năm và tên tác giả cần đối chiếu nếu đưa vào báo cáo):
1. *So khớp nhanh (thập niên 1980).* So khớp đầy đủ hai trình tự quá chậm với cơ sở dữ liệu lớn. FASTA và BLAST chỉ tìm các đoạn k ký tự trùng nhau ở cả hai trình tự (**seed**, "hạt mầm"), rồi mới mở rộng quanh đó. BLAST dùng k khoảng 11 với DNA, 3 với protein.
2. *Giải trình tự bằng lai hóa (cuối thập niên 1980).* Chip cho biết trình tự chứa những đoạn k nào, từ đó dựng lại trình tự. Pevzner (1989) và Idury–Waterman (1995) cho thấy đó là bài toán tìm đường trong đồ thị de Bruijn (tên lấy từ de Bruijn, 1946, nghiên cứu các dãy chứa mọi chuỗi dài k). Từ đây có cách ghép genome của SPAdes.
3. *Thống kê chuỗi.* Đếm tần suất n-gram (Shannon, 1948) được sinh tin học dùng lại để so sánh genome, phân loại loài, như Mash.

Tham số k quyết định bốn thứ cùng lúc:

| | k nhỏ | k lớn |
|---|---|---|
| Đặc hiệu | 4^k ít, nhiều chỗ trùng ngẫu nhiên | gần như mỗi k-mer chỉ có một vị trí |
| Vùng lặp | đồ thị rối | tách được lặp ngắn |
| Lỗi đọc | chịu lỗi tốt, cần phủ ít | một base sai hỏng k k-mer, cần phủ cao |
| Nối reads | dễ nối, ít contig | cần read chồng ≥ k−1, dễ đứt thành nhiều contig |

Ước lượng thô: genome 5 triệu bp mà 4^12 ≈ 16 triệu, nên k từ 12–13 trở lên mới bắt đầu có k-mer gần như duy nhất; thực tế dùng khoảng 21–31 để chừa dư địa cho lặp và lỗi (ước lượng của tôi, không phải quy tắc chuẩn). Không có k tốt cho mọi tình huống nên SPAdes thử nhiều k, còn Mash cho chọn k và kích thước bản phác.

**Seed (hạt mầm).** Một đoạn k ký tự liền nhau trùng hệt ở hai trình tự, dùng làm điểm xuất phát để tìm cặp giống nhau. **Vì sao k lớn bỏ sót:** seed chỉ tính khi k ký tự liền nhau đều khớp, nên hai trình tự giống nhau nhiều nhưng có đột biến rải rác có thể không còn đoạn liền nào đủ dài. Ví dụ `ATGCATGCATGC` và `ATGGATGGATGG` (12 ký tự, khác nhau ở vị trí 4, 8, 12, giống 75%): đoạn trùng liền dài nhất chỉ 3 ký tự (`ATG`). Với k = 3 có 3 seed, với k = 4 không có seed nào, nên cặp này bị bỏ qua. Ước lượng thô, nếu mỗi vị trí giống nhau với xác suất p và độc lập: một vị trí cho seed với xác suất p^k; p = 0,8 thì k = 4 cho khoảng 0,41, k = 11 cho 0,086, k = 21 cho 0,009. Giả định độc lập là đơn giản hóa, đột biến thật thường dồn cụm. Vì vậy với protein cùng họ nhưng xa nhau (giống 30–40%) BLAST phải dùng k = 3, còn DNA giống nhau cao thì k = 11 trở lên là đủ và nhanh hơn. Hệ quả: k lớn đổi độ nhạy lấy tốc độ và độ đặc hiệu; một đột biến đơn cũng làm hỏng k k-mer chứa nó.

**WGS (whole genome sequencing, giải trình tự toàn bộ genome).** Đọc DNA của cả genome (nhiễm sắc thể và plasmid) bằng phương pháp shotgun, thay vì chỉ đọc vài gene riêng lẻ. Dữ liệu của đồ án đến từ WGS. EUCAST có tiểu ban WGS (xem mục EUCAST).

**Đếm k-mer (k-mer counting).** Trượt một cửa sổ dài k dọc từng contig, mỗi lần một base, và ghi mỗi k-mer xuất hiện bao nhiêu lần. Cửa sổ chỉ trượt trong từng contig, không vắt qua ranh giới hai contig. Ví dụ k = 3, đoạn `ATGATG` cho ATG = 2, TGA = 1, GAT = 1. Làm cho nhiều genome rồi xếp thành bảng (mỗi hàng một genome, mỗi cột một k-mer, mỗi ô là số lần đếm) thì một genome khoảng 5 triệu base trở thành một vector số có độ dài cố định, đưa thẳng vào mô hình học máy mà không cần chú giải gene. Ví dụ trong một bài báo: 1.667 genome *Klebsiella*, đếm 10-mer, được 524.800 cột.

**Canonical k-mer.** DNA có hai mạch bổ sung nhau, nên một đoạn ở mạch này ứng với đoạn **đảo ngược bổ sung** (reverse complement) ở mạch kia (ví dụ `ATGC` ↔ `GCAT`); đó là cùng một đoạn vật lý đọc từ hai phía. Khi đếm k-mer, hai dạng này được gộp làm một, thường lấy dạng nhỏ hơn theo thứ tự bảng chữ cái, gọi là canonical k-mer. Gộp như vậy gần một nửa số k-mer khả dĩ.

**Vector đếm k-mer so với gene đã chú giải.** Bảng đếm k-mer chỉ giữ tần số nên **mất** thứ tự (hai genome cùng tập k-mer và số đếm nhưng sắp xếp khác cho vector giống hệt), vị trí (nhiễm sắc thể hay plasmid, contig nào, cạnh gene nào) và danh tính (không còn khái niệm "đây là blaKPC"; gene chỉ còn là vài trăm cột bị cộng thêm). Nhưng không mất hoàn toàn: nếu isolate có gene X thì các k-mer của X vẫn xuất hiện nên mô hình vẫn học được, và có thể truy ngược cột quan trọng về gene sau khi huấn luyện; số lần đếm còn giữ số bản sao; thành phần k-mer phản ánh dòng (Mash dựa trên ý này). Với k nhỏ, tín hiệu gene bị loãng: genome 5 triệu base có 524.800 loại 10-mer nên trung bình mỗi 10-mer đã xuất hiện khoảng 9–10 lần do ngẫu nhiên, trong khi một gene 1.000 base chỉ cộng thêm khoảng 1 vào mỗi k-mer của nó (ước lượng của tôi). Số cột (524.800) lại lớn hơn số mẫu (khoảng 1.600) rất nhiều nên dễ quá khớp. Với k = 21–31 tín hiệu rõ hơn nhưng số cột nhiều hơn. Đồ án chọn gene và biến thể đã chú giải (AMRFinder, Panaroo) vì giữ danh tính gene (dễ diễn giải, gắn với cơ chế), giữ cấu trúc vị trí (G1 dùng cạnh giữa các gene trên cùng contig) và ít cột hơn nhiều (246 locus so với 524.800 k-mer); cái giá là bỏ sót những gì AMRFinder không có trong danh mục.

**Các cách xử lý k-mer để đưa vào mô hình (ngoài đếm tần suất).** Bảng đếm k-mer rất nhiều cột và thưa, nên có nhiều hướng biến đổi. Tổng hợp từ tìm kiếm tài liệu (11/2026), chỉ đọc phần tóm tắt, chưa đọc kỹ từng bài; các nghiên cứu khác nhau về loài, thuốc và mô hình nên không so sánh trực tiếp được.
- *Biến đổi bảng đếm:* dùng tần suất tương đối hoặc có/không (nhị phân) thay cho số đếm thô; lọc bỏ k-mer quá hiếm vì lỗi giải trình tự tạo ra nhiều k-mer hiếm, khó học (Vector representation of DNA using LSH, bioRxiv, https://www.biorxiv.org/content/10.1101/726729.full.pdf). Việc dùng nhị phân là hiểu biết chung của tôi, tài liệu tìm được không nói trực tiếp.
- *Chọn lọc đặc trưng:* chỉ giữ một phần nhỏ k-mer quan trọng. Với *Acinetobacter baumannii*, mô hình chỉ dùng vài k-mer được chọn cho kết quả tốt hơn và rẻ hơn trong nhiều trường hợp (https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10808480/). Set covering machine tìm tập k-mer ngắn gọn nhất vẫn dự đoán đúng kiểu hình (*Actinobacillus pleuropneumoniae*, https://www.ncbi.nlm.nih.gov/pmc/articles/PMC7016212/).
- *Nén chiều bằng băm hoặc chiếu ngẫu nhiên:* feature hashing gom nhiều k-mer vào số "thùng" cố định, chấp nhận va chạm; chiếu ngẫu nhiên đưa vector tần suất k-mer xuống chiều thấp (BioSequence2Vec, https://arxiv.org/abs/2304.00291v1). Cùng ý với "băm đặc trưng" ở phần học máy cơ bản.
- *Kernel:* spectrum kernel coi mỗi trình tự là vector đếm k-mer và lấy tích vô hướng làm độ tương tự, không cần dựng bảng nhiều chiều; có biến thể cho phép k-mer lệch tối đa m ký tự (mismatch kernel) (https://arxiv.org/pdf/q-bio/0510032).
- *Embedding học được:* kiểu word2vec, mỗi k-mer thành một vector ngắn; bảng tra có thể rất lớn vì có quá nhiều k-mer (https://arxiv.org/html/2411.02125v1).
- *K-mer làm token cho mô hình chuỗi:* DNABERT dùng k-mer làm token, DNABERT-2 thay bằng BPE và báo BPE tốt hơn trung bình, rẻ hơn nhiều lần (https://arxiv.org/html/2306.15006v2); nhưng một nghiên cứu về barcode thấy k-mer tốt hơn BPE ở mọi cấu hình vì BPE cắt rất khác nhau cho hai chuỗi chỉ lệch vài base (BarcodeBERT, https://arxiv.org/pdf/2311.02401). Kết quả phụ thuộc bài toán, chưa có kết luận chung.
- *Đổi bảng chữ cái, k-mer amino acid (oligopeptide):* dùng k-mer trên protein thay vì DNA; một nghiên cứu báo dễ diễn giải hơn và độ chính xác bằng hoặc hơn k-mer nucleotide (https://pmc.ncbi.nlm.nih.gov/articles/PMC7694136). Kết hợp k-mer amino acid với MLST, marker kháng thuốc và chỉ số chất lượng cải thiện độ chính xác cân bằng (https://frontiersin.org/journals/microbiology/articles/10.3389/fmicb.2023.1320312/text). Một nghiên cứu với *S. pneumoniae* so k-mer nucleotide, k-mer amino acid, SNP và các tổ hợp (https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11731958/).

**Đồ thị de Bruijn.** Cấu trúc dữ liệu mà nhiều phần mềm ghép genome dùng. Mỗi đoạn đọc được cắt thành các đoạn ngắn k nucleotide (**k-mer**); hai k-mer chồng lên nhau (khác nhau một nucleotide ở đầu và cuối) được nối bằng một cạnh, và contig được đọc ra bằng cách đi dọc theo đường trong đồ thị. Đây không phải đồ thị gene của G1.

**SPAdes.** Phần mềm ghép genome mã nguồn mở **độc lập** (St. Petersburg genome Assembler, do Algorithmic Biology Lab phát triển), không phải dịch vụ của PATRIC; PATRIC chỉ đóng gói nó thành một dịch vụ web để người dùng khỏi cài. SPAdes dùng đồ thị de Bruijn, thử nhiều giá trị k rồi kết hợp kết quả. Đã dùng để ghép genome của bộ dữ liệu (trong bài báo gốc, câu "SPAdes20" có số 20 là số thứ tự tài liệu tham khảo, không phải phiên bản). Dấu vết trong dữ liệu: tiêu đề contig dạng `NODE_1_length_702824_cov_77.3174` là kiểu đặt tên của SPAdes, gồm số thứ tự, độ dài và độ phủ trung bình (cov).

**PATRIC.** Cơ sở dữ liệu và nền tảng phân tích vi khuẩn gây bệnh (Pathosystems Resource Integration Center), lưu genome cùng dữ liệu kháng sinh đồ (MIC) của từng isolate và cung cấp các dịch vụ chạy công cụ trực tuyến, trong đó có dịch vụ ghép genome. Phần `573.12858` trong tên contig là mã genome của PATRIC (573 là mã taxon của *K. pneumoniae*). Về sau PATRIC được gộp với IRD (Influenza Research Database) và ViPR (Virus Pathogen Resource) thành **BV-BRC** (Bacterial and Viral Bioinformatics Resource Center), khoảng năm 2022. Điểm gộp này và mã taxon 573 tôi nhớ từ kiến thức chung, chưa kiểm tra với nguồn.

**Gene và protein.** Gene là đoạn DNA mang mã của một protein. Mỗi isolate có khoảng 5.000 protein. Mô hình làm việc ở mức protein.

**Chiều phiên mã (strand).** DNA có hai mạch bắt cặp với nhau, chạy ngược chiều. Gene nằm trên mạch nào thì được đọc theo chiều của mạch đó: mạch **+** đọc từ tọa độ nhỏ sang tọa độ lớn (trái sang phải), mạch **−** đọc từ tọa độ lớn sang nhỏ (phải sang trái). Cột `strand` (+/−) trong file `.gff3`/`.tsv` của Bakta ghi gene nằm trên mạch nào. Hai gene kề nhau cùng chiều thường được bật/tắt cùng nhau. Hai gene ngược chiều thì gần như chắc chắn không cùng operon. Ví dụ: `A(+) B(+) C(−)` thì A và B có thể cùng operon, còn C thì không.

**Khoảng trống giữa hai gene (intergenic gap).** Số base DNA nằm **giữa** đầu cuối của gene trước và đầu đầu của gene sau, tức vùng không mã hóa protein. Công thức trong code: `gap = start(gene sau) − end(gene trước) − 1`. Ví dụ: gene A ở 1.000–1.900, gene B ở 1.951–2.800 thì gap = 1.951 − 1.900 − 1 = 50 bp. Hai gene chồng lên nhau (thường gặp trong operon, chồng vài base) cho gap âm. Gene cùng operon thường cách nhau rất ngắn (dưới khoảng 50–100 bp). Gap vài trăm bp trở lên thường chứa promoter riêng, tức gene sau được bật độc lập. Ngưỡng ≤ 200 bp trong prior (`--operon-gap`) là quy ước, chưa tối ưu. Đừng nhầm với "khoảng cách theo vị trí" (đếm số gene, như k = 3 của cạnh G1).

**Operon.** Khái niệm sinh học: một đoạn DNA liền mạch gồm một hoặc nhiều gene cùng chiều, dùng chung một promoter và được phiên mã thành một mRNA, nên các gene trong đó được bật và tắt cùng nhau. Không có gene của đơn vị phiên mã khác xen giữa. Operon thật chỉ xác định được bằng thực nghiệm (hoặc dự đoán từ promoter và terminator); dự án không làm vậy mà dùng một quy tắc xấp xỉ, xem mục "Chuỗi kiểu operon" bên dưới.

**Promoter.** Đoạn DNA ngay trước gene, quyết định gene được bật mạnh hay yếu. Phần tử IS chèn vào trước một gene có thể mang promoter mạnh, làm gene kháng thuốc biểu hiện nhiều hơn.

**Family (họ protein).** Nhóm protein giống nhau ở các isolate khác nhau, coi là "cùng một gene". Trong đồ án, family lấy từ Panaroo trên train.

**Panaroo.** Công cụ gom gene của nhiều genome thành các family (pangenome).

**Reference của family.** Một trình tự đại diện cho family, dùng để so sánh và tìm biến thể. Đây là quy ước so sánh, không phải phiên bản "nhạy" hay "gốc".

**Biến thể (variant).** Chỗ khác nhau giữa protein của một isolate và reference của family, ví dụ thay một amino acid hoặc mất một đoạn.

**Đột biến điểm (point mutation).** Biến thể ở một vị trí, ví dụ gyrA_S83I là amino acid thứ 83 của gyrA đổi từ S sang I, gây kháng quinolone.

**Locus (số nhiều: loci).** Một "vị trí có tên" trên genome mà ta muốn hỏi isolate có gì ở đó. Locus có thể là cả một gene (ví dụ blaKPC: có hay không), hoặc một vị trí cụ thể bên trong gene (ví dụ gyrA ở amino acid 83: là S nguyên bản hay đã đổi thành I). Hình dung: genome là cuốn sách, locus là "trang 83 của chương gyrA". Hai isolate có thể có cùng danh sách locus nhưng khác **trạng thái** ở từng locus. "Tập locus" là danh sách ~246 locus được chọn trên train (gene AMRFinder + đột biến điểm); mỗi isolate được mô tả bằng một vector 0/1 cho biết từng locus có hay không. Khác với "node" trong đồ thị G1: node là một gene cụ thể của một isolate cùng bối cảnh quanh nó, còn locus chỉ là câu hỏi "có/không" và không có cạnh.

**Vector trạng thái locus.** Dãy 246 số 0/1 của một isolate (có gene/đột biến ở locus đó hay không). Đầu vào duy nhất của mô hình 1d; không có trình tự, vị trí trên contig hay family nào khác.

**Allele.** Một phiên bản cụ thể của gene, ví dụ blaKPC-2 và blaKPC-3 là hai allele của KPC. Trong đồ án, allele chỉ lấy khi AMRFinder xác định chính xác 100%.

**Bakta.** Công cụ chú thích genome: tìm gene và đặt tên/mô tả chức năng. Cờ phần tử di động trong G1 tìm từ khóa trên mô tả của Bakta.

**Các định dạng file genome (FASTA, GFF3, ...).** Tất cả đều là **văn bản thuần (ASCII), mỗi dòng đọc được bằng mắt**; khác nhau ở *thứ được lưu* (DNA hay protein, đoạn nào của genome) và ở *cách tổ chức* (chuỗi thuần hay bảng tọa độ). Bảng dưới lấy ví dụ từ isolate `573.12858`.

| Đuôi | Là gì | Lưu cái gì | Ví dụ nội dung | Đồ án dùng để |
|---|---|---|---|---|
| `.fna` | FASTA nucleotide (**f**asta **n**ucleic **a**cid) | Trình tự **DNA** của contig (cả genome ghép được) | `>573.12858.con.0001 ...` rồi `ggtcccacctgacc...` | Đầu vào của Bakta và AMRFinder (`-n contigs.fna`) |
| `.ffn` | FASTA nucleotide của **f**eature | DNA của **từng gene/RNA** đã cắt ra khỏi contig (CDS, rRNA, tRNA...) | `>EKIOPC_00001 5S ribosomal RNA` rồi `GGTCCC...` | Phân tích trên mức nucleotide của CDS (sự kiện nucleotide, SNP đồng nghĩa) |
| `.faa` | FASTA **a**mino **a**cid | Trình tự **protein** (dịch từ CDS) | `>EKIOPC_00002 Lipoprotein` rồi `MKKYLIVALL...` | Protein cho Panaroo, BLASTp, CNN; mỗi protein = một dòng trong inventory |
| `.gff` / `.gff3` | General Feature Format, bản 3 | **Bảng tọa độ và chú thích**, không chứa trình tự (trừ khi nối thêm phần FASTA ở cuối) | `contig_1  Pyrodigal  CDS  505  726  .  -  0  ID=...;product=Lipoprotein` | Biết gene nào nằm ở đâu, chiều nào, kề gene nào → dựng cạnh đồ thị; đầu vào Panaroo |
| `.gbff` / `.embl` | GenBank / EMBL | Trình tự **và** chú thích trong một file, định dạng cổ điển của NCBI/EBI | `LOCUS ...`, `FEATURES`, `ORIGIN` | Không dùng; Bakta xuất để nộp NCBI/EBI |
| `.tsv` | Bảng tab | Một dòng mỗi feature, cột phẳng | cột contig, loại, start, stop, strand, gene, product | Đọc nhanh trong bảng tính |
| `.json` | Cấu trúc lồng nhau | Toàn bộ kết quả Bakta (đầy đủ nhất) | | Không dùng |

`.gff` và `.gff3` là cùng họ; `.gff3` ghi rõ là phiên bản 3 (dòng đầu `##gff-version 3`), phiên bản duy nhất còn dùng. Trong đồ án chúng giống nhau.

**Cấu trúc FASTA (`.fna`, `.ffn`, `.faa`).** Mỗi bản ghi gồm một dòng tiêu đề bắt đầu bằng `>` (tên + mô tả), theo sau là trình tự được ngắt dòng (thường 60-80 ký tự). Ba đuôi chỉ khác **bảng chữ cái**: `.fna`/`.ffn` dùng 4 base `ACGT` (DNA, 1 ký tự = 1 nucleotide), `.faa` dùng 20 chữ cái amino acid (1 ký tự = 1 amino acid, 3 nucleotide cho 1 amino acid theo bảng mã di truyền). FASTA không có tọa độ, chiều, hay chú thích có cấu trúc; chỉ có tên và trình tự.

**Cấu trúc GFF3.** Bảng 9 cột ngăn bằng tab, một dòng mỗi feature: `seqid` (contig), `source` (công cụ gọi, ví dụ Pyrodigal), `type` (CDS, rRNA, tRNA...), `start`, `end` (tọa độ 1-based, gồm cả hai đầu), `score`, `strand` (+/−), `phase` (0/1/2, khung đọc của CDS) và `attributes` (cặp `khóa=giá trị` ngăn bằng `;`: `ID`, `product`, `gene`, `Dbxref`). Dòng bắt đầu `#` là chú thích (phiên bản Bakta, database). GFF3 chỉ chứa *vị trí và mô tả*, không chứa chuỗi base hay amino acid.

**Vì sao phải chia nhiều file.** Ba loại dữ liệu khác nhau về bản chất, và mỗi công cụ chỉ cần một loại:
- **Trình tự** (chuỗi ký tự) và **chú thích** (bảng tọa độ) có cấu trúc khác nhau. Nhét chung thì file khó đọc bằng công cụ chung; tách ra thì BLAST chỉ cần FASTA, còn trình duyệt genome chỉ cần GFF.
- **DNA và protein** là hai bảng chữ cái khác nhau. BLASTp, CNN trên protein, Panaroo cần `.faa`; AMRFinder chế độ nucleotide và phân tích SNP đồng nghĩa cần DNA (`.fna`/`.ffn`).
- **Contig** (`.fna`) là bản gốc, còn `.ffn`/`.faa` là **suy ra** từ contig + tọa độ trong `.gff3`: cắt đoạn `start..end`, đảo bù nếu strand `−`, rồi dịch mã (`.faa`). Vì vậy `.gff3` là cầu nối: nhờ tọa độ mà gene nằm cạnh gene nào, và mới nối được lời gọi AMRFinder (theo vị trí trên contig) sang protein.
- Kích thước (isolate `573.12858`, 5.095 CDS): `.faa` 1,9 MB, `.ffn` 5,1 MB, `.fna` 5,6 MB (~5,5 triệu base), `.gff3` 7,5 MB. GFF3 lớn nhất vì mỗi dòng mang cả chuỗi chú thích (`Dbxref` tới UniRef, KEGG, COG...); protein nhỏ nhất vì 3 base chỉ còn 1 ký tự.

**Hai bản `.fna` của một isolate.** (1) **Contig thô** do bước ghép genome tạo ra, dùng làm đầu vào: `/media/data/biodataset/KlebsiellaPneumoniae/raw_data/<sample_id>.fna` (1.670 file, tiêu đề dạng `>573.12858.con.0001 NODE_1_length_702824_cov_77.3174 ...`). (2) **Bản Bakta ghi lại** trong thư mục kết quả `/media/data3/users/nguyendp/raw_data/results_bakta/<sample_id>/` cùng `.faa`, `.ffn`, `.gff3`, `.gbff`, `.embl`, `.tsv`, `.json`... Bakta đặt lại tên contig (ví dụ `contig_1`); `.gff3` của Bakta dùng tên này. Khi đối chiếu với kết quả AMRFinder (dùng tên contig gốc) phải nối theo trình tự giống hệt, như `link_amrfinder.py` làm.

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

**Porin (OmpK35, OmpK36).** "Cổng" trên màng ngoài (đặc trưng của vi khuẩn Gram âm) cho thuốc đi vào tế bào. Đột biến làm mất porin giúp vi khuẩn kháng carbapenem kể cả khi không có carbapenemase, nhất là khi đi kèm ESBL/AmpC.

**Bơm đẩy (efflux pump).** Protein bơm thuốc ra khỏi tế bào, ví dụ oqxAB, acrAB. Thường gây kháng nhẹ với nhiều nhóm thuốc.

**Gene kháng thuốc nội tại (intrinsic).** Gene kháng thuốc thuộc bộ gene lõi của loài, truyền dọc theo dòng dõi chứ không nhận từ ngoài. Dấu hiệu: (1) có ở gần như mọi isolate của loài (tần suất ≥ ~90%); (2) nằm trên nhiễm sắc thể, cùng bối cảnh gene lân cận ở mọi isolate; (3) không có phần tử di động (transposase, IS) bao quanh, trong đồ án gene nội tại có MGE trong 3 gene lân cận ~0% (xem mục 3); (4) cây phát sinh gene khớp với cây phát sinh loài; (5) tài liệu chuẩn (EUCAST, CARD) ghi nhận là nội tại của loài. Tần suất cao chỉ là dấu hiệu gián tiếp; dấu hiệu (3) kiểm chứng được trực tiếp trên dữ liệu. Tính nội tại là của loài đang nghiên cứu: emrD có ở 100% isolate *K. pneumoniae* của đồ án nên là gene nội tại ở đây, không cần nói tới cả họ Enterobacteriaceae.

**Gene kháng thuốc mắc phải (acquired).** Gene nhận từ bên ngoài, thường qua plasmid, transposon hoặc phần tử di động khác, nên chỉ có ở một số isolate. Ví dụ: blaKPC, blaCTX-M, blaNDM, aac(3), sul1, tet(A).

**Một tên gene, hai thân phận (allele).** Cùng tên gene nhưng allele khác nhau có thể là nội tại hoặc mắc phải, nên tên gene một mình chưa đủ kết luận. blaSHV: SHV-1, SHV-11, SHV-28 là allele nội tại trên nhiễm sắc thể, chỉ phá penicillin; SHV-12, SHV-5, SHV-7 là allele ESBL, hay nằm trên plasmid, làm kháng cephalosporin thế hệ 3. Một isolate có thể mang cả hai (SHV-11 trên nhiễm sắc thể và SHV-12 trên plasmid). Trong đồ án mọi allele SHV nằm chung một family, nên tên family không cho biết isolate mang loại nào. Tương tự fosA: *K. pneumoniae* có sẵn một bản trên nhiễm sắc thể (allele fosA5, fosA9, fosA10 trong dữ liệu), còn fosA3 hay gặp trên plasmid ở *E. coli* là bản mắc phải. Số lần gọi trong `amrfinder_exact_links.tsv` (26/11/2026, đếm theo protein, không theo isolate): SHV-28 636, SHV-12 291, SHV-11 283, SHV-1 186, SHV-5 28, SHV-7 18.

**Chức năng bốn gene nội tại hay gặp (mỗi gene một câu).**
- **emrD:** bơm đẩy thuộc họ MFS trên nhiễm sắc thể, đẩy một số hợp chất độc ra khỏi tế bào (kháng thuốc mức thấp, không gây kháng riêng lẻ).
- **oqxA:** thành phần nối (membrane fusion protein) của bơm đa thuốc OqxAB, ghép bơm với kênh ngoài màng.
- **oqxB:** thành phần vận chuyển trên màng trong của bơm OqxAB, bơm quinolone, nitrofurantoin, chloramphenicol ra ngoài và gây kháng mức thấp.
- **fosA:** enzyme gắn glutathione vào fosfomycin làm thuốc mất tác dụng (fosfomycin không nằm trong 20 thuốc của đồ án).

**Hai con số "family" khác nhau.** Đồ án có **16.107 family** (mọi gene của mọi isolate train, gồm cả gene thường) và **16.200 node** khi cộng 93 node đột biến điểm `pm:*`. Chỉ **61 family** (không tính đột biến điểm) được AMRFinder gọi là gene kháng thuốc ở ít nhất một isolate train; seed mở rộng chỉ lấy từ 61 family này. Trong 61 family có 6 family xuất hiện ở trên 90% isolate train (1.142 isolate): emrD 100%, blaSHV 98%, oqxB 98%, oqxA 98%, fosA 93% và family 0 100% (family 0 không phải gene, xem mục 11).

**Enzyme biến đổi aminoglycoside.** Gắn thêm nhóm hóa học vào aminoglycoside để thuốc mất tác dụng. Tên theo kiểu aac (acetyl), aph (phosphate), ant/aad (nucleotide), ví dụ aac(6')-Ib, aac(3)-IIe.

**16S methylase (armA, rmt).** Biến đổi đích của aminoglycoside trên ribosome, gây kháng rất mạnh với cả nhóm.

**AMRFinder (AMRFinderPlus, NCBI).** Công cụ quét genome, so với thư viện các gene và đột biến kháng thuốc đã biết. Kết quả là một bảng, mỗi dòng là một lần phát hiện. Đồ án này dùng cơ sở dữ liệu đi kèm công cụ AMRFinderPlus làm nguồn gene kháng thuốc duy nhất (không dùng CARD).

**CARD (Comprehensive Antibiotic Resistance Database).** Cơ sở dữ liệu kháng thuốc do Đại học McMaster (Canada) duy trì, được chuyên gia rà soát. Mỗi gene hoặc đột biến kháng thuốc là một mục trong ontology ARO (Antibiotic Resistance Ontology), ghi kèm trình tự tham chiếu, cơ chế kháng (bơm đẩy, bất hoạt thuốc, biến đổi đích, giảm thấm...), nhóm thuốc bị ảnh hưởng và loài mang gene. Công cụ đi kèm là RGI (Resistance Gene Identifier); ABRicate cũng có thể quét genome với bộ dữ liệu CARD. CARD và AMRFinder là hai nguồn gọi AMR độc lập, tên gene và phạm vi không trùng hoàn toàn. Trong đồ án: **cơ sở dữ liệu gene kháng thuốc được dùng là cơ sở dữ liệu đi kèm công cụ AMRFinderPlus (NCBI)**, không phải CARD; CARD chỉ có trong dữ liệu kế thừa (kết quả ABRicate CARD của `nguyendp/raw_data/`, không dùng làm nguồn chính) và làm tài liệu tham chiếu khi xác định gene nội tại (xem mục Gene kháng thuốc nội tại).

**ORF (open reading frame, khung đọc mở).** Đoạn DNA có thể được dịch thành protein: bắt đầu bằng mã khởi đầu (thường ATG), đọc từng bộ ba nucleotide liên tiếp và kết thúc ở mã dừng. Trong genome vi khuẩn, gần như mọi ORF dài đủ mức là một gene mã hóa protein, nên "tìm gene" thực chất là tìm ORF thật trong contig. Genome thô chỉ là chuỗi A/T/G/C liền mạch, chưa có chỗ nào ghi "ở đây là một gene".

**Prodigal.** Công cụ dự đoán gene (gene finder) cho vi khuẩn và archaea, không cần dữ liệu huấn luyện sẵn: tự học đặc điểm của chính genome đang xét (thành phần GC, vị trí gắn ribosome...) rồi quyết định ORF nào là gene thật. Đầu vào là contig, đầu ra là danh sách gene với vị trí và trình tự protein. Là bước tìm gene trước khi so với cơ sở dữ liệu kháng thuốc. Mô tả theo kiến thức chung, chưa đối chiếu tài liệu.

**RGI (Resistance Gene Identifier).** Công cụ chính thức của CARD để gọi gene kháng thuốc từ contig. Quy trình: Prodigal tìm ORF, dịch ra protein, so với CARD bằng BLAST hoặc DIAMOND, rồi xếp mỗi lần khớp vào hạng Perfect (trùng hệt trình tự tham chiếu), Strict (vượt ngưỡng bit-score của gene đó) hoặc Loose (giống ở mức thấp, chỉ là ứng viên). RGI còn có mô hình biến thể để gọi **đột biến điểm** như gyrA, parC. Khác với AMRFinderPlus (cơ sở dữ liệu NCBI) mà đồ án dùng; hai công cụ độc lập, kết quả không trùng hoàn toàn. Mô tả theo kiến thức chung, chưa đối chiếu tài liệu.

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

**Plasmid.** Vòng DNA nhỏ nằm ngoài nhiễm sắc thể, tự sao chép, truyền ngang giữa các tế bào qua tiếp hợp. Phần lớn gene kháng thuốc **mắc phải** của *K. pneumoniae* nằm trên plasmid.

**Ngữ cảnh gene (gene context).** Các gene nằm kề một gene trên cùng contig. Trong G1, ngữ cảnh được biểu diễn bằng cạnh "hai gene kề nhau trong vòng 3 gene" của đồ thị to, chứ không bằng đặc trưng riêng.

**Đồng định vị với MGE (co-localization).** Gene kháng thuốc nằm gần một MGE. Đo trên bộ dữ liệu này: gene AMR **mắc phải** có MGE trong vòng 3 gene ở **84%** trường hợp, so với nền **12,6%**; gene nội tại và đột biến điểm gần như 0%.

**Vì sao ngữ cảnh có thể quan trọng.** Cùng một gene bla, nếu phía trước có IS mang promoter mạnh (ví dụ ISEcp1 trước blaCTX-M) thì biểu hiện cao và kháng mạnh; ở vị trí khác có thể yếu hoặc gần như im lặng. Đây là một cách giải thích **bất đồng kiểu gene – kiểu hình**, tức isolate mang gene mà vẫn nhạy. Ý này đến từ **dịch tễ học phân tử và gen học vi khuẩn**, không phải từ học máy. Trong đồ án, hướng "đưa đặc trưng MGE vào mô hình" **chưa được kiểm chứng**: mới có thống kê mô tả ở trên, chưa đo được nó có tách được nhóm ME còn lại hay không.

---

---

## 4. MIC, nhãn và chỉ số lâm sàng

**Kháng sinh đồ (antibiogram, AST).** Xét nghiệm thử một chủng vi khuẩn với nhiều kháng sinh để biết thuốc nào ức chế hoặc diệt được nó. Kết quả mỗi thuốc là MIC, sau đó quy ra nhãn S/I/R theo ngưỡng. Đây là nguồn nhãn của đồ án (20 thuốc mỗi isolate), và PATRIC lưu kèm genome nên mới ghép được genome với nhãn.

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

**FDA.** Cục Quản lý Thực phẩm và Dược phẩm Hoa Kỳ (U.S. Food and Drug Administration). Cấp phép thiết bị xét nghiệm kháng sinh đồ (AST) bán ở Mỹ; hướng dẫn 2009 đặt ngưỡng chấp nhận: ME < 3%, VME xét bằng khoảng tin cậy 95% (cận trên ≤ 7,5%, cận dưới ≤ 1,5%). Ngưỡng này dành cho thiết bị kiểu hình, các bài dự đoán từ genome mượn làm mục tiêu.

**EUCAST.** Ủy ban châu Âu về xét nghiệm kháng sinh đồ, ban hành ngưỡng S/I/R của châu Âu (khác CLSI) và ECOFF. Báo cáo 2017 của tiểu ban WGS: chưa đủ bằng chứng để dùng genome thay kháng sinh đồ.

**ECOFF.** Ngưỡng dịch tễ: MIC cao nhất của quần thể "hoang dại" (không có cơ chế kháng mắc phải). Khác ngưỡng lâm sàng: phân biệt có/không cơ chế, không phải điều trị được hay không.

**ISO 20776-2.** Chuẩn quốc tế đánh giá hiệu năng xét nghiệm AST so với vi pha loãng trong canh thang; bản 2021 ưu tiên EA và độ lệch, không lấy CA làm tiêu chí chính.

**CA (categorical agreement).** Tỉ lệ isolate mà lớp S/I/R dự đoán trùng lớp thật.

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

## 8. Kiến trúc và tên cấu hình

Sơ đồ và tên đầy đủ: [03, mục 1 và 5](03_MO_HINH_DANH_GIA.md).

**Encoder protein.** Biến 5 loại thông tin của mỗi protein (vector biến thể, embedding chuỗi, 12 cờ chất lượng, family, allele) thành một vector 64 chiều. Dùng chung cho mọi protein.

**Nhánh tập (set branch).** Coi chủng là một **tập** protein, không quan tâm vị trí. Mô hình nền để so sánh.

**Nhánh đồ thị.** Truyền tin trên đồ thị của chủng rồi **sửa vector node**, không tạo vector riêng. Hiện dùng G1 (gene nằm cạnh nhau trên DNA, cách nhau ≤ 3 gene).

**Đặc trưng cạnh G1 (4):** cách nhau mấy gene; khoảng trống DNA (log bp); có cùng chiều phiên mã không; gene nào đứng trước trên contig.

**Đặc trưng node (22):** khoảng cách tới hai mép contig (2); lớp AMRFinder (11); phân lớp carbapenem/cephalosporin (2); là đột biến điểm (1); chống stress, độc lực (2); MGE: integrase, transposase/IS, recombinase, tiếp hợp (4). Các cờ không loại trừ nhau; 76% node không có cờ AMR hay MGE nào.

**Ba chế độ cạnh (đối chứng).** *Cạnh thật*: gene thật sự kề nhau. *Cạnh xáo trộn*: giữ khung cạnh nhưng hoán vị vector gene trong chủng. *Không cạnh*: bỏ hết cạnh, các lớp vẫn chạy với cùng số tham số. Cạnh thật chỉ có ích khi tốt hơn **cả** hai.

**Hai cách ghép.** *Thay thế*: u = c, vector gốc mất (đã bị bỏ: làm mịn quá mức). *Cổng*: u = h + σ(W[h‖c]) ⊙ proj(c), vector gốc được giữ, bối cảnh chỉ cộng thêm.

**Gộp theo thuốc (attention pooling).** Mỗi thuốc có một "câu hỏi" riêng, chấm điểm mọi node rồi lấy trung bình có trọng số, ra 20 vector cho mỗi chủng.

**DropNode.** Lúc học, giấu ngẫu nhiên một tỉ lệ node của mỗi chủng (0,2 = 20%) để mô hình không dựa vào một node duy nhất; lúc dự đoán không giấu. Luôn giữ ít nhất 1 node.

**Đầu ra theo nấc (bins).** Thay vì một phân phối Normal, mô hình cho **xác suất của từng nấc pha loãng** của thuốc. Nhãn kiểm duyệt là tổng xác suất của các nấc tương ứng. Lợi: MIC có thể có hai đỉnh, Normal một đỉnh không biểu diễn được.

**Đồ thị to (đồ thị chung + mặt nạ).** Một đồ thị dùng cho mọi chủng: tập node và tập cạnh cố định, đánh số một lần; mỗi chủng chỉ **bật** phần của mình. Node là family (không phải protein, vì mỗi protein chỉ thuộc một chủng), nên cùng một gene luôn có cùng số hiệu node ở mọi chủng.

**Cạnh lạ.** Cạnh của chủng validation/test mà hai family chưa từng kề nhau ở train (1% cạnh validation). Vẫn dùng bình thường, vì mô hình không học tham số riêng cho từng cạnh.

**Tập node T0–T3 (prior sinh học, không dùng nhãn).** T0 = gene AMRFinder gọi + đột biến điểm; T0c = T0 + 44 gene chọn tay; **T1** = T0c + gene cùng cụm phiên mã; T2, T3 = T1 + gene cách ≤ 5 kb, ≤ 15 kb. Trung vị 15/66/71/78/83 node mỗi chủng. T1 là tập đang dùng.

**Node đột biến điểm (`pm:`).** Một node cho mỗi đột biến cụ thể, ví dụ `pm:gyrA_S83I`. Cần vì gene như gyrA có ở mọi chủng: biết "có gyrA" không giúp gì, thông tin nằm ở chỗ gyrA có bị đột biến không. Hình dung gyrA là ổ khóa mà thuốc tra vào: chủng nào cũng có ổ khóa, nhưng nếu mảnh ở vị trí 83 bị thay thì chìa không vừa nữa. Không có cạnh (đột biến nằm bên trong một gene, không có hàng xóm trên DNA).

**Family số 0.** Chỗ giữ tạm cho protein chưa gán được family. Không phải một gene, nên bị loại khi dùng family làm node.

**Mặt nạ node theo thuốc; núm mở mềm.** *Lọc cứng*: xóa hẳn node ngoài tập T. *Mặt nạ theo thuốc*: mỗi thuốc được quy định trước tập node nó nhìn. *Núm mở mềm (cổng)*: giữ mọi node, nhân mỗi node với một số 0–1 học được, khởi tạo theo tầng prior, kèm **phí mở cổng** (phạt cộng vào loss theo độ mở) để mô hình chỉ mở node khi đáng. Cả ba đều đã thử và chỉ hòa mốc.

**M0.** Mốc đơn giản nhất: đoán theo phân bố MIC train của từng thuốc, không nhìn genome.

**STRING.** Cơ sở dữ liệu tương tác protein–protein; nhánh STRING cũ đã bỏ vì không chứa carbapenemase và cạnh gần như cố định.

**Cạnh cố định so với cạnh học được.** *Cố định*: quyết định trước khi học, từ nguồn ngoài hay quy tắc (STRING, G1, đồ thị 20 thuốc); trong dự án chúng gần như giống nhau ở mọi chủng nên truyền tin không phân biệt được chủng. *Học được*: mô hình tự học cặp node nào ảnh hưởng lẫn nhau; cấu trúc tương tác chung, còn trạng thái node khác nhau theo chủng.

---

## 9. Đánh giá và thống kê

**NLL (negative log-likelihood).** Đo mô hình đặt bao nhiêu xác suất vào nhãn thật; thấp hơn là tốt hơn. Phạt cả đoán sai lẫn tự tin quá mức.

**Macro / micro.** Macro: trung bình trong từng thuốc rồi trung bình đều 20 thuốc (thuốc nào cũng quan trọng như nhau). Micro: trung bình trên mọi cặp. **Chỉ số chính là macro.**

**NLL theo khoảng.** Nhãn exact z được tính như khoảng (z−1, z]. Bắt buộc khi so đầu ra theo nấc với đầu ra Normal, vì mật độ xác suất và xác suất không so trực tiếp được.

**Cặp chủng–thuốc.** Một ô trong bảng 1.630 × 20.

**Nhãn kiểm duyệt (censored).** Nhãn chỉ nói MIC nằm về một phía của giới hạn đo (`> 8`, `≤ 1`), không nói giá trị chính xác. Chiếm phần lớn dữ liệu.

**Độ lệch chuẩn giữa seed.** Kết quả đổi bao nhiêu khi chỉ đổi seed: khoảng 0,03–0,07, lớn hơn phần lớn khác biệt giữa các cấu hình. Vì vậy mọi kết luận cần 3 seed và nhiều fold.

**Paired bootstrap.** Lấy mẫu lại các chủng có hoàn lại nhiều lần, mỗi lần tính hiệu hai cấu hình **trên cùng các chủng**, cho khoảng tin cậy của hiệu. Chỉ phản ánh nhiễu do chọn chủng, **không** gồm nhiễu seed.

**Khoảng tin cậy 95%.** Nếu khoảng chứa 0 thì chưa phân biệt được hai cấu hình.

**AUC.** Đo khả năng **xếp hạng**: lấy ngẫu nhiên một chủng kháng và một chủng nhạy, AUC là xác suất mô hình cho chủng kháng điểm cao hơn. 0,5 là tung đồng xu. AUC không phụ thuộc vạch gọi R/S, nên dùng để phân biệt "mô hình phân biệt tốt hơn" với "chỉ dời vạch".

**Điểm cắt (vạch gọi kháng).** Hạ vạch thì VME giảm, ME tăng; nâng vạch thì ngược lại. Giống chỉnh độ nhạy chuông báo cháy: càng nhạy càng ít bỏ sót, nhưng càng hay kêu nhầm lúc nấu ăn.

**Chọn chéo fold.** Chọn một tham số sau huấn luyện (ví dụ vạch gọi kháng) trên dự đoán validation của 4 fold, rồi áp lên fold thứ 5, lần lượt cho cả 5 fold. Không chọn trên train, vì mô hình đã thuộc train.

**Fold trong (nested CV).** Chặt hơn: chỉ dùng phần train của một fold để chọn, chia tiếp phần đó thành các fold nhỏ hơn. Cần khi thứ được chọn là một quyết định thiết kế, không chỉ một ngưỡng.

**Xáo trộn đầu vào (input ablation).** Giữ nguyên mô hình đã học, làm hỏng một loại đầu vào **lúc dự đoán** rồi đo chỉ số tệ đi bao nhiêu. Đo **mức mô hình dựa vào** đầu vào đó; **không** đo thông tin còn thiếu, và không cho biết nếu huấn luyện lại mà không có nó thì mô hình bù được bao nhiêu.

**Cộng tính so với thay thế nhau.** Khi làm hỏng hai đầu vào: nếu tổn thất khi hỏng cả hai **bằng tổng** hai tổn thất riêng thì hai đầu vào bổ sung cho nhau. Nếu **lớn hơn tổng** thì chúng thay thế nhau (mất cái này, cái kia bù được). Đo được: vector biến thể và node `pm:` cộng tính (0,048 + 0,012 = 0,060); các khối **trong** vector biến thể thì thay thế nhau.

**Độ thuần khiết (purity).** Kiểm một đặc trưng có xác định được đặc trưng khác không: nhóm theo cái thứ nhất, mỗi nhóm đoán theo giá trị đa số của cái thứ hai, tính tỉ lệ đúng. Bằng 1,000 nghĩa là thông tin **trùng lặp hoàn toàn**. Phải so với mốc đoán theo đa số.

**Đối chứng xáo trộn (permutation control).** Chạy lại đúng cấu hình nhưng với thông tin **sai** (hồ sơ, láng giềng, nhóm thuốc bị hoán vị giữa các chủng). Cùng số tham số, nên nếu cấu hình mới chỉ thắng nhờ thêm tham số thì đối chứng cũng thắng. Kết quả chỉ được tính khi đối chứng gần như không cải thiện.

**Ngưỡng đặt trước (pre-registered).** Viết điều kiện "đạt / dừng" ra giấy **trước khi xem số**. Nhận định rút ra sau khi thấy số phải ghi rõ là phân tích bổ sung.

**Kết quả âm.** Thí nghiệm cho thấy ý tưởng không giúp. Vẫn có giá trị khi có đối chứng đầy đủ, và vẫn phải báo cáo.

**Lượt giả (pseudo-run).** Thư mục có cùng định dạng với một lượt huấn luyện (`predictions.tsv`, `probs.tsv`) nhưng do script tính lại từ dự đoán có sẵn, để dùng chung các script báo cáo.

---

## 10. Phân tích lỗi và hồ sơ cơ chế

**Yếu tố cần nhưng chưa đủ.** Lời gọi AMRFinder khớp thuốc nhưng một mình không gây kháng: mất porin ompK35 (cần thêm enzyme), đột biến vùng khởi động blaSHV, gene nội tại oqxAB, chỉ một trong hai gene của thuốc phối hợp (sul mà không có dfrA), enzyme yếu với thuốc đó (aac(6')-Ib với amikacin). Đây là phần lớn trường hợp "chủng nhạy mà mang gene kháng".

**Lối tắt theo dòng.** Mô hình dùng dấu hiệu của dòng (ST, gene nền, số gene kháng nhóm khác) thay cho cơ chế thật. Giống đoán một người hút thuốc vì cả nhà người đó hút: thường đúng, nhưng sai với người không hút. Trên dòng mới, lối tắt này dễ sai.

**Hướng lỗi.** Tỉ lệ giữa số lỗi R→S (VME) và S→R (ME) **tính bằng số tuyệt đối**. Cùng một số lỗi, thuốc có ít chủng nhạy sẽ có ME rất cao.

**Hồ sơ cơ chế (của một cặp chủng–thuốc).** Tập gene và đột biến AMRFinder **liên quan tới đúng thuốc đó** mà chủng mang, gộp thành một "nhãn dán". Ví dụ với TMP/SMX: chủng A có `dfrA12 + sul1`, chủng B chỉ có `sul1`, chủng C không có gì. Hai chủng cùng hồ sơ khi mang đúng cùng tập gene đó.

**Bảng tra theo hồ sơ.** Với mỗi thuốc, đếm trong các chủng **của 4 fold còn lại** xem mỗi hồ sơ có bao nhiêu chủng kháng, bao nhiêu nhạy; lấy tỉ lệ đó làm xác suất kháng cho chủng mới cùng hồ sơ. Hồ sơ có dưới 3 chủng ở fold khác là **hồ sơ hiếm**, bảng không trả lời được. Bảng chỉ cho xác suất, **không cho MIC**, nên không tính được NLL. Dùng làm thước đo "nếu chỉ biết gene khớp thuốc thì đoán được tới đâu".

**Ngân sách lỗi.** Chia các lỗi còn lại thành ô theo nguyên nhân, để biết phần nào sửa được: hồ sơ ≥ 90% kháng thì dữ liệu gene không phân biệt được; hồ sơ < 50% kháng thì bảng tra đã đoán đúng mà mô hình sai, nên còn sửa được.

**Kho tra (store).** Các chủng train (hồ sơ + MIC đã biết) được giữ để tra lúc dự đoán. Kho của fold g không chứa fold g. Lúc chạy test: kho = toàn bộ train + validation.

**Mã hóa đích (target encoding).** Biến một đặc trưng hạng mục thành tỉ lệ nhãn của hạng mục đó. Dễ rò rỉ: phải đếm chỉ trên train của từng fold, không bao giờ trên chủng đang chấm.

---

## 11. Ý tưởng mượn từ lĩnh vực khác

**Recommender (hệ gợi ý).** Điền ma trận user × item. Ở đây: chủng là user, thuốc là item, MIC là rating. Mô hình hiện tại đã là một recommender **dựa trên nội dung** (hai tháp: tháp genome và tháp thuốc). Lưu ý: ma trận MIC gần như đầy (97% ô có nhãn), nên lý do chính để dùng matrix completion không đúng với bộ dữ liệu này; cái khó thật là chủng test hoàn toàn mới (**cold-start**) và nhãn bị kiểm duyệt nặng.

**Wide & Deep, DIN, SIM, MMoE/PLE (quảng cáo, gợi ý).** Nhớ tổ hợp đặc trưng thưa cộng với khái quát hóa; gene nào quan trọng tùy thuốc; nhiều "chuyên gia" với cổng chọn theo nhiệm vụ. Đã thử các bản tương ứng (nhánh locus, attention kiểu DIN, độ lệch lớp gene × thuốc): đều không hơn mốc.

**Fi-GNN, AutoInt, DCN-V2 (tương tác đặc trưng).** Mỗi đặc trưng là một node, mô hình tự học cặp nào ảnh hưởng lẫn nhau. Là nền của hướng "đồ thị tương tác học được" ([05, mục 2](05_HUONG_TIEP_THEO.md)). Bài gốc chạy trên dữ liệu hàng chục triệu chiều, không phải ~1.100 mẫu.

**ML-GCN, A-GCN (phân loại ảnh đa nhãn).** Dựng đồ thị trên các nhãn để nhãn liên quan chia sẻ thông tin; A-GCN tự học đồ thị đó. Đã thử cho 20 thuốc: đồ thị đúng ngang đồ thị hoán vị.

**MIL (multiple instance learning), từ giải phẫu bệnh số.** Một ảnh lớn cắt thành nhiều mảnh nhưng chỉ có một nhãn. Tương ứng: genome là "túi" 5.000 protein, chỉ vài gene quyết định.

**Seesaw / negative transfer.** Trong học đa nhiệm: nhiệm vụ này tốt lên thì nhiệm vụ kia tệ đi. Quan sát được nhiều lần ở đây (cạnh thật hại carbapenem nhưng giúp aminoglycoside; tập node tốt cho aminoglycoside lại xấu cho cephalosporin).

**V-REx / GroupDRO / IRM (tổng quát hóa ngoài phân phối).** Ép mô hình làm tốt đều trên mọi "môi trường" (ở đây là dòng vi khuẩn), để học cơ chế thay vì dấu vết dòng. Tài liệu cho thấy ERM tinh chỉnh kỹ thường đã ngang các phương pháp này.

**Truy hồi (retrieval): TabR, ModernNCA, kNN-KD.** Mô hình tra láng giềng trong một kho lúc dự đoán. Nguyên tắc rút ra: truy hồi **lúc huấn luyện phải giống lúc triển khai**, nên khi muốn tổng quát hóa sang dòng mới thì phải che cả nhóm dòng của chính mẫu đang học.

**RCA+ (Root Conflict Analysis, TRIZ).** Phân tích nguyên nhân có đánh dấu nguyên nhân **vừa có lợi vừa có hại** (mâu thuẫn). Mâu thuẫn được giải bằng cách **tách** (theo điều kiện, thời gian, không gian), không bằng cách bỏ nguyên nhân. Dùng khi phân tích "lọc node giúp nhóm thuốc này, hại nhóm kia".

**Phân tích sống còn, kinh tế lượng.** Nguồn gốc của likelihood có kiểm duyệt (nhãn `> x`, `≤ x`), thứ dự án dùng làm hàm mất mát.

---

## 12. Vài lưu ý hay nhầm

**`Protein id` = NA trong kết quả AMRFinder.** Cột này trống ở mọi dòng, vì AMRFinder chạy trên DNA của contig, không kèm danh sách protein. Nó chỉ biết lời gọi nằm ở contig nào, từ base nào đến base nào; muốn biết thuộc protein nào thì phải nối theo vị trí.

**Nối chính xác và nối chồng lấn.** *Chính xác*: tọa độ phải trùng đúng tọa độ gene; an toàn nhưng hỏng khi AMRFinder báo đoạn gióng ngắn hoặc dài hơn (parC 0%, ompK35 1%). *Chồng lấn*: chọn gene phủ lên đoạn AMRFinder nhiều base nhất; nối được hầu hết đột biến điểm. Hình dung: nối chính xác đòi hai cây thước dài bằng nhau và khớp mép; nối chồng lấn chỉ hỏi cây thước nào đè lên nhiều nhất.

**Method của AMRFinder.** `EXACTX` trùng 100% protein tham chiếu; `ALLELEX` trùng 100% một allele đã đặt tên; `BLASTX` giống nhưng không trùng hẳn; `PARTIALX`, `PARTIAL_CONTIG_ENDX` chỉ khớp một phần hoặc bị cắt ở mép contig (có thể do lắp ráp chứ không phải gene hỏng); `INTERNAL_STOP` có codon dừng sớm; `POINTX` / `POINTN` là đột biến tìm bằng gióng protein / gióng DNA.

**POINT và POINT_DISRUPT.** `POINT`: thay đổi cụ thể có trong danh mục (gyrA_S83I). `POINT_DISRUPT`: gene bị phá (codon dừng sớm, lệch khung), ví dụ `ompK35_E42RfsTer47`.

**Danh mục đột biến.** AMRFinder chỉ gọi đột biến **có trong danh mục** (với *K. pneumoniae*: 124 đột biến protein trên 26 gene và 1 đột biến DNA). Đột biến mới không được gọi.

**Lỗi lấy đột biến điểm (đã sửa 18/11/2026).** Node `pm:` từng được lấy từ bảng nối chính xác, vốn thiếu phần lớn lời gọi POINT, nên nhiều chủng mang đột biến bị tính là không mang. Nay đọc thẳng từ file `*_amr.txt` gốc.

**Chuỗi kiểu operon (quy tắc xấp xỉ của dự án).** Từ một gene AMR, đi từng bước sang gene kề trên cùng contig; chỉ nhận gene **cùng chiều** và cách gene trước ≤ 200 bp; dừng ở bước đầu tiên vi phạm, hoặc sau 6 bước, hoặc hết contig. Đây là heuristic theo chiều và khoảng cách, **không** phải dự đoán operon thật: ngưỡng chọn trước, chưa đối chiếu với operon đã biết. Gene AMR trên plasmid hay transposon thường đứng cạnh nhau mà không cùng operon.

**Seed mở rộng.** Gene AMR dùng làm điểm xuất phát để kéo thêm gene lân cận vào tập node. Chỉ gene AMR không phải đột biến điểm và có family ở ≤ 90% chủng train mới được làm seed; gene nội tại (blaSHV, fosA, oqxAB, emrD) bị loại vì sẽ kéo cùng một nhóm gene lõi vào mọi chủng. Đã kiểm: bỏ ngưỡng thì phần node thêm vào gần như giống nhau giữa các chủng (Jaccard 0,64–0,71), nên không giúp phân biệt.

---
## 13. Mã hóa trình tự DNA cho mô hình học máy

Mạng nơ-ron không đọc được chữ A/C/G/T, nên trình tự phải đổi thành số. Cách đổi quyết định mô hình nhìn thấy thông tin gì. Ví dụ dưới đây dùng chuỗi **ACGGA**.

**One-hot theo từng nucleotide.** Mỗi nucleotide là một hàng, 4 cột A, C, G, T, mỗi hàng đúng một số 1. Chuỗi n nucleotide thành ma trận (n × 4). **Không mất thông tin**: số lần xuất hiện và vị trí của từng nucleotide đều giữ nguyên, dựng lại được chuỗi gốc. Ví dụ A xuất hiện hai lần thì hai hàng khác nhau có số 1 ở cột A. Khác với đếm k-mer, là cách mới mất thứ tự và vị trí. Số hàng của ma trận chính là **độ dài chuỗi**, không phải số gene.

**Độ dài đầu vào cố định và đệm (padding).** Nhiều mạng (CNN, transformer) cần mọi mẫu cùng độ dài. Chuỗi ngắn hơn được **đệm** bằng ký tự N, chuỗi dài hơn bị **cắt**. Hệ quả: ma trận có thể chứa nhiều hàng đệm không mang thông tin. Khi ghép nhiều đoạn (ví dụ nhiều gene) vào một ma trận, cần chú ý ranh giới giữa các đoạn, thứ tự đoạn (thường tùy ý) và việc mất vị trí gốc trên genome.

**Ký tự N (không rõ, hoặc chỗ đệm).** Hai cách thường gặp: mã hóa N thành hàng toàn 0 `[0, 0, 0, 0]` (vẫn 4 cột), hoặc thêm cột thứ 5 riêng cho N để phân biệt "đệm" với "không biết", nhưng tốn thêm một kênh.

