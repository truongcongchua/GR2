# Báo cáo kỹ thuật phần 2: biến genome thành graph và vector AMR

> **Đối chiếu T2-v2 ngày 28/10/2026:** Báo cáo này mô tả biểu diễn hiện có gồm graph ba đặc trưng và vector AMR. [Kế hoạch cập nhật](../../docs/KE_HOACH_DO_AN.md) yêu cầu bổ sung allele/biến thể/porin theo isolate, mask chất lượng, graph prior có score và baseline cùng thông tin; các đầu ra được mô tả ở đây chưa tự đáp ứng những yêu cầu đó. Số liệu và mô tả triển khai dưới đây được giữ theo thời điểm khảo sát.

Tài liệu dành cho người mới: giải thích bằng ví dụ trước, sau đó mới đến công thức và code. Đối chiếu trực tiếp mã nguồn và kết quả trong dự án ngày **28/10/2026**. Các số liệu tiến độ là ảnh chụp tại thời điểm đọc, không tự cập nhật khi pipeline tiếp tục chạy.

**Phần 2 làm ra dữ liệu để mô hình học: mỗi genome có một graph và một vector AMR. Phần này chưa huấn luyện GCN và chưa chứng minh độ chính xác dự đoán MIC.**

Mọi đường dẫn tương đối bên dưới được tính từ thư mục gốc `/media/data3/users/luongdth/KLEBSIELLA`, trừ các liên kết Markdown. Số dòng code theo bản được đọc ngày 28/10/2026; sau khi sửa code, hãy tìm lại tên hàm hoặc câu lệnh tương ứng.

## 1. Đọc tài liệu này theo thứ tự nào?

1. Đọc mục 2–4 để hiểu bài toán và các từ cơ bản.
2. Đọc mục 5–10 theo luồng xử lý: chọn mẫu → tìm protein → tìm dấu hiệu AMR → mapping → graph → vector.
3. Đọc mục 11–13 để hiểu kết quả đang có và tự kiểm tra bằng lệnh chỉ đọc.
4. Khi viết báo cáo hoặc chuẩn bị bảo vệ, dùng mục 14–17 để tìm code, trình bày phương pháp và tránh kết luận quá mức.

Tài liệu quy định phạm vi đồ án là [kế hoạch đồ án](../../docs/KE_HOACH_DO_AN.md). Hướng dẫn chạy các bước chính là [HUONG_DAN_PHAN_2_GPU.md](../graph_model/HUONG_DAN_PHAN_2_GPU.md). Báo cáo này giải thích cách các bước đó thực sự hoạt động.

## 2. Hình dung toàn bộ công việc bằng một ví dụ

Hãy tưởng tượng một vi khuẩn là một nhà máy:

| Trong ví dụ nhà máy | Trong sinh học hoặc chương trình |
|---|---|
| Cuốn sách hướng dẫn xây nhà máy | Genome, tức toàn bộ thông tin di truyền đang xét |
| Một đoạn hướng dẫn tạo một bộ phận | Gene |
| Bộ phận hoặc chiếc máy được tạo ra | Protein |
| Sổ ghi máy nào thường liên quan đến máy nào | Cơ sở dữ liệu STRING |
| Bản đồ một số máy cùng các đường liên hệ | Graph |
| Phiếu đánh dấu có/không có các dấu hiệu kháng thuốc | Vector AMR |
| Bài kiểm tra xem cần bao nhiêu thuốc để ngăn vi khuẩn phát triển | Phép đo MIC |

Máy tính không đọc một file DNA rồi tự hiểu ngay mọi cơ chế kháng thuốc. Pipeline chia việc thành những bước nhỏ:

```text
Genome DNA của một mẫu
  → Prokka: dự đoán vùng mã hóa và chuỗi protein
  → AMRFinderPlus: báo các dấu hiệu AMR, virulence và nhóm plus
  → Nhánh graph:
      chọn protein thuộc Type AMR/VIRULENCE có Protein id
      → BLASTp đối chiếu với protein STRING
      → chỉ nhận unique_top
      → lấy cạnh STRING giữa các node đã giữ
      → tạo ma trận đặc trưng X và ma trận kề chuẩn hóa
  → Nhánh AMR:
      lấy Element symbol của các hàng Type AMR
      → học danh sách cột từ train
      → mã hóa mỗi mẫu thành dãy 0/1
```

Hai nhánh giữ những thông tin khác nhau. Một dấu hiệu kháng thuốc có thể không vào graph vì không có protein phù hợp với STRING, nhưng vẫn xuất hiện trong vector AMR.

## 3. Các khái niệm cần biết trước

### 3.1. DNA, genome, gene, CDS và protein

DNA có thể hình dung như một dòng chữ dùng các ký tự A, C, G, T. Một đơn vị của dòng chữ gọi là nucleotide; độ dài genome thường được báo bằng bp, viết tắt của base pair. Với DNA hai mạch, hai mạch có các base bắt cặp; trong file ta thường chỉ biểu diễn một chuỗi cho mỗi đoạn.

Gene là một vùng DNA có vai trò sinh học. Không phải gene nào cũng tạo protein. **CDS**, viết tắt của coding sequence, là phần trình tự mã hóa protein. Chương trình dự đoán CDS rồi dịch trình tự đó thành chuỗi amino acid, tức các đơn vị tạo nên protein. Vì vậy file protein có bảng chữ cái khác file DNA.

Ví dụ: `GENOME_00747` là ID do quá trình annotation gán cho một protein trong một mẫu. Nó không tự nói protein làm nhiệm vụ gì. Khi tìm ở mẫu khác phải dùng cả `sample_id` và `protein_id`, vì các mẫu có thể dùng lại cùng kiểu tên `GENOME_...`.

### 3.2. Assembly và contig

Máy giải trình tự thường cho nhiều mảnh DNA. Assembly là kết quả ghép các mảnh; mỗi đoạn ghép liên tục gọi là contig. Hình dung cuốn sách bị xé: một contig giống một đoạn trang đã ghép được, chưa chắc là cả cuốn.

Nhiều contig có thể khiến gene bị đứt tại mép đoạn. Tuy nhiên, chỉ đếm contig không đủ để khẳng định mẫu sai hoặc phải loại.

N50 là một cách mô tả độ dài các đoạn: xếp contig dài đến ngắn, cộng dồn đến khi đạt ít nhất nửa tổng chiều dài; độ dài contig tại mốc đó là N50. Ví dụ các đoạn dài 8, 5, 3, 2 có tổng 18; cộng 8 rồi 5 được 13 ≥ 9, nên N50 = 5. N50 không phải chiều dài trung bình, cũng không tự xác nhận assembly đúng.

### 3.3. AMR, virulence, genotype và phenotype

AMR là antimicrobial resistance, tức khả năng kháng chất kháng vi sinh vật. Trong pipeline này, thông tin AMR là các dấu hiệu trình tự được công cụ báo, gồm gene và một số biến thể.

Virulence là những yếu tố liên quan đến khả năng gây bệnh. Khả năng gây bệnh và kháng thuốc là hai khái niệm khác nhau; code có thể chọn cả hai loại làm node nhưng vector chỉ dùng `Type=AMR`.

Genotype là thông tin di truyền. Phenotype là đặc điểm quan sát hoặc đo được, ví dụ kết quả MIC. Có một gene không đảm bảo gene được biểu hiện đủ mạnh để tạo kiểu hình kháng thuốc; AMRFinderPlus không trực tiếp dự đoán MIC. Đây cũng là giới hạn được [NCBI nêu trong hướng dẫn diễn giải](https://github.com/ncbi/amr/wiki/Interpreting-results).

### 3.4. MIC và log2 chỉ liên quan thế nào ở phần này?

MIC là nồng độ kháng sinh tối thiểu ức chế sự phát triển của vi khuẩn trong điều kiện phép thử. Một genome có thể đi với nhiều thuốc và nhiều giá trị MIC.

Thang log2 biến 1, 2, 4, 8 thành 0, 1, 2, 3. Mỗi bước tăng 1 tương ứng nhân đôi nồng độ. Các phép đo dạng `<=1` hay `>8` chỉ cho biết một giới hạn, không phải giá trị chính xác. Quy tắc xử lý nằm ở [đặc tả MIC](../../docs/DAC_TA_DU_DOAN_MIC.md).

Phần 2 chủ yếu tạo đặc trưng từ genome. Không dùng MIC để quyết định cạnh STRING hay tính đặc trưng node. File `mic_loss.py` thuộc phần mô hình/loss ở bước sau, không phải thuật toán dựng graph.

### 3.5. Những từ kỹ thuật trong file

| Từ | Cách hiểu |
|---|---|
| Pipeline | Chuỗi bước, đầu ra bước trước trở thành đầu vào bước sau |
| Cohort | Danh sách mẫu được xét trong một lượt phân tích |
| Annotation | Ghi chú vị trí hoặc chức năng lên trình tự; cần phân biệt hai việc này |
| Reference | Trình tự hoặc dữ liệu tham chiếu để đối chiếu |
| Hit | Một kết quả khớp mà công cụ tìm được |
| Mapping | Ghép một đối tượng của bộ dữ liệu này với ID ở bộ khác |
| Feature | Một con số mô tả đối tượng để mô hình sử dụng |
| Vector | Danh sách số có thứ tự |
| Matrix, ma trận | Bảng số gồm hàng và cột |
| Tensor | Dạng lưu bảng số nhiều chiều; vector và ma trận là các trường hợp đơn giản |
| QC | Quality control: kiểm tra chất lượng |
| Metadata | Thông tin mô tả cách tạo dữ liệu: nguồn, cấu hình, phiên bản |
| Snapshot | Bản chụp kết quả đã có tại một thời điểm |
| Eligibility | Quyết định mẫu có được dùng cho mục đích cụ thể hay không |
| Pending | Chưa chốt; không đồng nghĩa thành công, thất bại hay bị loại |

## 4. Công cụ và phần cứng: mỗi thứ làm công việc gì?

| Công cụ | Vai trò thực tế trong dự án | Nơi kiểm tra |
|---|---|---|
| Python | Đọc bảng, kiểm tra ID, gọi các chương trình khác và tổ chức đầu ra | Các file trong `mic_gnn/scripts/`, `mic_gnn/graph_model/` |
| Kleborate 3.1.3 theo hồ sơ dự án | Định loài và lấy thống kê/cảnh báo assembly; chạy AMR/porin ở pilot là phân tích riêng | `genome_processing/env_kleborate/`, `species_all/` |
| Prokka 1.14.6 theo hồ sơ dự án | Dự đoán CDS/protein với `--noanno` | `genome_processing/env_core/`, `full/<id>/prokka.log` |
| Prodigal | Thành phần dự đoán gene mã hóa protein được Prokka gọi; log mẫu minh họa ghi 2.6.3 | Tìm `prodigal` trong `prokka.log` |
| AMRFinderPlus 4.2.7 theo hồ sơ dự án | Phát hiện dấu hiệu AMR và các nhóm bổ sung đã bật | `genome_processing/env_amr/`, `full/<id>/amrfinder.log` |
| Database AMRFinder `2026-08-07.1` | Bộ tham chiếu đã ghim cho lượt phân tích | `genome_processing/db/amrfinder/2026-08-07.1/` |
| BLASTp 2.17.0+ trong metadata snapshot | So sánh protein query với protein STRING | `graph_model/completed_snapshot/mapping/metadata.json` |
| STRING v12.0, tập tham chiếu có tiền tố `272620` | Cung cấp chuỗi, độ dài protein và liên hệ giữa protein | Các đường dẫn ở mục 8 |
| PyTorch/CUDA | Tính ma trận graph trên GPU rồi lưu tensor trên CPU | `build_graphs_gpu.py`; metadata snapshot ghi RTX 2080 Ti |
| SHA-256 | Tạo dấu kiểm tra nội dung file để phát hiện file thay đổi | `database_sha256.tsv`, manifest, `status.json` |

CPU xử lý các việc annotation, AMRFinderPlus, BLAST và xuất vector. GPU xử lý các phép toán tensor trong bước dựng graph. Việc đọc file, duyệt cạnh và tổ chức dữ liệu của bước dựng graph vẫn có phần chạy trên CPU. Vì thế, “phần 2 chạy GPU” không có nghĩa mọi công cụ đều dùng GPU hoặc GPU luôn bận.

Môi trường `gr2` dành cho code Python/PyTorch, còn các công cụ sinh tin học nằm trong môi trường riêng. Xem [môi trường gr2](../../docs/MOI_TRUONG_GR2.md). Code hiện tại dựng graph bằng PyTorch trực tiếp; không cần suy rằng dự án dùng PyTorch Geometric.

## 5. Bước chọn mẫu và bảo đảm đúng dữ liệu

### 5.1. Hiện tại chương trình lấy danh sách mẫu ở đâu?

File quyết định cohort chạy hiện tại là:

```text
mic_gnn/data/splits/exploratory_species_qc_seed42/genome_splits.tsv
```

Trong [cohort_selection.py](../scripts/cohort_selection.py), đọc dòng **5–18**: kiểm tra cột, ID rỗng/trùng và tên tập hợp lệ. Đọc dòng **20–25**: lấy đúng các mẫu này từ bảng assembly, báo lỗi nếu thiếu hoặc lặp.

`genome_full_analysis.py` dòng **8–11** đọc bảng assembly, bảng loài, kiểm tra bảng loài phủ đủ manifest rồi mới lọc cohort. Như vậy `full/` là tên thư mục lịch sử; danh sách thực chạy hiện tại là danh sách trong split, không đơn giản là mọi thư mục có trong `full/`.

Tại thời điểm kiểm tra, nguồn có 1.667 genome; 31 mẫu bị đánh dấu loại theo loài, còn 1.636 mẫu trong split thăm dò. Trong 31 mẫu: 27 ngoài loài, 2 khớp loài yếu, 2 chưa rõ loài. **1.636 chưa phải số mẫu cuối qua QC assembly.** Nguồn: [species_qc_summary.json](../genome_processing/species_qc_summary.json).

### 5.2. QC liên quan thế nào đến phần 2?

[genome_assembly_qc.py](../scripts/genome_assembly_qc.py) dòng **23–44** đọc FASTA, tính độ dài, contig, N50, base N và checksum; dòng **46–50** tạo `assembly_metrics.tsv`. Đây là công việc mô tả chất lượng, không phải quyết định sinh học cuối cùng.

[genome_species_all.py](../scripts/genome_species_all.py) dòng **8–20** chia lô và gọi Kleborate với hai module `enterobacterales__species,general__contig_stats`. [genome_collect_species.py](../scripts/genome_collect_species.py) dòng **14–25** kiểm tra ID trước khi hợp nhất kết quả. [apply_species_qc.py](../scripts/apply_species_qc.py) dòng **45–56** quy định loại theo loài, dòng **89–112** tổng hợp cảnh báo assembly và thống kê.

Các file cần đọc:

- `genome_processing/assembly_metrics.tsv`: số đo assembly theo mẫu.
- `genome_processing/species_all/species_and_qc.tsv`: kết quả loài và cảnh báo Kleborate.
- `genome_processing/species_assembly_review.tsv`: trạng thái rà soát/loại theo loài.
- `genome_processing/QC_POLICY.md`: ý nghĩa ngưỡng và quyết định còn chờ.

Đừng hiểu “có cảnh báo” là “đã bị loại”. Ví dụ, `contigs_gt_1000_review_only` là dấu nhắc xem xét, không phải quyết định loại tự động.

### 5.3. SHA-256 và tái lập kết quả

SHA-256 giống dấu vân tay của **nội dung file**: cùng nội dung cho cùng dấu kiểm tra. Trong `genome_full_analysis.py` dòng **14–21**, chương trình kiểm tra kích thước và SHA của các file database theo `database_sha256.tsv`; dòng **37–40** kiểm tra genome trước khi xử lý một mẫu mới.

Lợi ích: tránh việc dùng database hoặc file genome đã thay đổi mà không biết. Giới hạn: SHA khác nhau không chứng minh hai genome khác nhau về sinh học; chỉ đổi header FASTA cũng có thể làm SHA đổi. Ngoài ra, nhánh tái sử dụng `status.json` ở dòng **25–28** trả về trước bước kiểm tra lại genome của mẫu đó, nên trạng thái thành công cũ vẫn cần gắn với đúng nguồn đã tạo ra nó.

### 5.4. Vì sao phải biết train, validation và test ngay từ phần 2?

Train là tập để học; validation là tập phát triển/chọn cấu hình; test là tập dành để đánh giá cuối. Các cặp thuốc của cùng genome phải đi cùng tập. Genome quá giống nhau cũng cần nhóm cùng nhau, tránh trường hợp mô hình đã thấy một bản gần như giống hệt đề thi.

Các nhóm Mash đang có dùng k=21, sketch=10.000 và ngưỡng 0,001 theo hồ sơ dự án. Có thể hiểu k-mer là đoạn DNA dài k ký tự; sketch là bản tóm tắt giúp so sánh nhanh. [genome_mash_groups.py](../scripts/genome_mash_groups.py) dòng **14–26** lấy các cặp gần nhau rồi hợp thành nhóm liên thông.

Nhóm liên thông cho phép nối dây chuyền: A gần B, B gần C thì cả ba có thể chung nhóm dù A không gần C theo cùng ngưỡng. Nhóm này không chứng minh các mẫu thuộc cùng một dòng sinh học. Chi tiết cách chia nằm ở [hướng dẫn chia dữ liệu](../../docs/HUONG_DAN_CHIA_DU_LIEU.md).

Split hiện tại mang tên `exploratory` vì còn thăm dò. Nó có 1.144 train, 164 validation, 328 test; đây là phân bố trong file hiện tại, không phải cam kết về tập đánh giá cuối.

## 6. Bước Prokka: từ DNA đến danh sách protein

### 6.1. Ý tưởng dễ hiểu

Giả sử DNA là cuốn sách chưa có dấu phân đoạn rõ ràng. Prokka tìm các đoạn có vẻ là hướng dẫn tạo protein, ghi vị trí và xuất chuỗi protein dự đoán. Phải tìm được những “đoạn hướng dẫn” này trước khi đối chiếu protein với STRING.

Code cần đọc: [genome_full_analysis.py](../scripts/genome_full_analysis.py) dòng **42–46**. Câu lệnh có cấu trúc:

```bash
prokka --noanno --outdir <thu_muc_mau>/prokka --prefix annotation \
  --locustag GENOME --cpus 2 --kingdom Bacteria <genome_fasta>
```

| Tùy chọn | Nghĩa trong lượt chạy |
|---|---|
| `--noanno` | Với CDS, bỏ bước gán chú giải chức năng thông thường; vẫn tạo vùng mã hóa và chuỗi protein |
| `--outdir` | Thư mục đầu ra của một mẫu |
| `--prefix annotation` | Các file sinh ra bắt đầu bằng `annotation` |
| `--locustag GENOME` | Tiền tố ID gene/protein |
| `--cpus 2` | Cấu hình 2 CPU cho công cụ |
| `--kingdom Bacteria` | Đầu vào thuộc vi khuẩn |

Ý nghĩa `--noanno` có thể kiểm tra trong [mã nguồn Prokka](https://github.com/tseemann/prokka/blob/master/bin/prokka). Kết quả không phải một bản chú giải đầy đủ chức năng của tất cả protein. Trong file thực tế, header có dạng `>GENOME_00002 unannotated protein`.

### 6.2. Các file đầu ra phải hiểu

Tại `mic_gnn/genome_processing/full/<sample_id>/prokka/`:

| File | Nội dung | Dùng vào đâu? |
|---|---|---|
| `annotation.faa` | FASTA amino acid; mỗi protein bắt đầu bằng dòng `>ID` | AMRFinder và lấy chuỗi protein cho mapping |
| `annotation.ffn` | Trình tự nucleotide các feature được xuất | Code kiểm tra file tồn tại; mapping hiện đọc `.faa` |
| `annotation.gff` | Bảng tọa độ feature trên contig, có ID và thuộc tính | Nối protein với vị trí trên genome, cung cấp cho AMRFinder |

FASTA là định dạng văn bản: dòng `>` đặt tên, các dòng sau là chuỗi. GFF giống sổ địa chỉ: contig nào, vị trí đầu/cuối, chiều nào, đối tượng có ID gì. Tọa độ GFF dùng mốc bắt đầu từ 1 và bao gồm cả hai đầu.

Ví dụ khi một CDS ở vị trí 44.373–45.233 thì độ dài vùng là `45.233 - 44.373 + 1 = 861 bp`. Đừng lấy số ID `00747` làm tọa độ; ID chỉ là nhãn.

### 6.3. Thành công kỹ thuật chưa phải kiểm chứng sinh học

Dòng **45** chỉ đặt `annotation=success` khi lệnh trả mã 0 và có đủ `.faa`, `.ffn`, `.gff`. Mã 0 là chương trình báo chạy thành công. Nó chưa chứng minh mọi gene đều được tìm đúng hoặc assembly hoàn chỉnh.

Kiểm tra sâu hơn về ID/tọa độ được thực hiện khi tổng hợp QC, xem mục 12. Các số thời gian và mã thoát nằm trong `status.json`; log chi tiết ở `prokka.log`.

## 7. Bước AMRFinderPlus: tìm dấu hiệu kháng thuốc

### 7.1. Công cụ làm gì và đầu vào là gì?

AMRFinderPlus đối chiếu đầu vào với bộ tham chiếu về AMR và một số nhóm liên quan. Công cụ có thể sử dụng khớp trình tự và mô hình họ protein HMM. HMM có thể hình dung là bộ nhận dạng “mẫu chung của một họ”, thay vì chỉ so với một bản protein cụ thể. Nguồn giới thiệu chính thức: [NCBI AMRFinderPlus](https://www.ncbi.nlm.nih.gov/pathogens/antimicrobial-resistance/AMRFinder/).

Code cần đọc: `genome_full_analysis.py` dòng **47–52**:

```bash
amrfinder -n <genome_fasta> -p <annotation.faa> -g <annotation.gff> \
  --annotation_format prokka --database <db_da_ghim> \
  --plus --threads 2 -o <amrfinder.tsv> -O Klebsiella_pneumoniae
```

`-n` là DNA assembly gốc; `-p` là protein; `-g` giúp nối protein với tọa độ DNA. Dùng cả ba giúp kết hợp bằng chứng từ protein và nucleotide. `--plus` mở rộng phạm vi các nhóm được tìm, không có nghĩa mọi hàng đầu ra đều là gene kháng kháng sinh. `-O` bật xử lý theo sinh vật, trong đó có tìm các đột biến đã biết thuộc phạm vi hỗ trợ. Xem [hướng dẫn chạy của NCBI](https://github.com/ncbi/amr/wiki/Running-AMRFinderPlus).

Trong code, `-O Klebsiella_pneumoniae` chỉ được thêm khi điều kiện loài ở dòng **47–50** thỏa mãn. Danh sách hỗ trợ trong code có một số thành viên phức hợp K. pneumoniae; điều này không thay thế chính sách cohort hiện tại chỉ giữ K. pneumoniae khớp mạnh. Xem giá trị thực dùng ở `amrfinder_organism` trong `status.json`.

### 7.2. Đọc một hàng kết quả thật

Trong mẫu `573.12858`, file `full/573.12858/amrfinder.tsv` có hàng:

```text
Protein id:                 GENOME_00747
Element symbol:             blaSHV-11
Type:                       AMR
Scope:                      core
Method:                     ALLELEP
Contig id:                  573.12858.con.0002
Start / Stop:               44373 / 45233
% Coverage of reference:    100.00
% Identity to reference:    100.00
```

Đọc bằng lời: công cụ báo protein này khớp allele protein trong tham chiếu; hàng báo ký hiệu `blaSHV-11`, có vị trí trên contig và độ phủ/đồng nhất 100% theo tham chiếu đang xét. Đây là bằng chứng trình tự; chưa suy ra được MIC cụ thể của từng thuốc.

| Cột | Câu hỏi mà cột trả lời |
|---|---|
| `Protein id` | Có nối được lời gọi này với protein Prokka không? |
| `Element symbol` | Ký hiệu cụ thể được báo là gì? |
| `Type` | AMR, VIRULENCE, STRESS hay loại khác? |
| `Scope` | Thuộc nhóm core hay plus? |
| `Method` | Công cụ phát hiện bằng cách nào? |
| `Contig id`, `Start`, `Stop`, `Strand` | Bằng chứng nằm ở đâu trên assembly? |
| `% Coverage of reference` | Phần trăm chiều dài tham chiếu được bao phủ |
| `% Identity to reference` | Mức giống nhau ở các vị trí căn chỉnh được báo |
| `Closest reference accession` | Mã tham chiếu để truy ngược |

Các nhãn phương pháp cần tra theo phiên bản, không tự đoán từ phần trăm. Ví dụ `HMM` và `ALLELEP` không diễn đạt cùng loại bằng chứng. NCBI hướng dẫn đọc phối hợp phương pháp, độ đồng nhất và độ đầy đủ của hit trong [tài liệu diễn giải](https://github.com/ncbi/amr/wiki/Interpreting-results).

Trong chính mẫu này còn có `arsC`, `Type=STRESS`, `Scope=plus`, `Method=HMM`, identity 79,14%. Hàng đó minh họa hai điều: `--plus` đưa thêm loại thông tin khác; identity dưới 90% không tự làm một hit HMM trở thành lỗi. Ngưỡng 90% mapping STRING ở bước sau là quy tắc khác.

### 7.3. “Không phát hiện” khác “không có” thế nào?

Nếu chương trình chạy thành công nhưng không báo ký hiệu A, diễn đạt đúng là **không có lời gọi A được báo trong cấu hình và dữ liệu đã dùng**. Có thể còn giới hạn do database, chất lượng assembly hoặc tiêu chí nhận dạng.

Nếu chương trình lỗi hoặc chưa chạy thì chưa có kết luận về A. Không được biến tình trạng đó thành vector toàn 0. Đó là lý do bước dựng graph kiểm tra cả annotation và AMRFinder thành công trước khi xuất các lời gọi AMR.

## 8. Bước mapping: đổi từ ID protein mẫu sang ID STRING

### 8.1. Tại sao phải đổi ID?

Prokka đặt ID kiểu `GENOME_00747`, còn STRING dùng ID như `272620.KPN_01607`. Hai hệ thống không dùng chung tên. Muốn tra cạnh STRING, phải tìm protein STRING tương ứng với protein của mẫu.

[pilot_mapping.py](../graph_model/pilot_mapping.py) là script mapping đang dùng. Tên có chữ `pilot` là tên lịch sử; giao diện hiện tại nhận `--source full` hoặc `--completed-snapshot`, không nhận `--source pilot`.

Ba đầu vào STRING được cấu hình:

```text
/media/data3/biodataset/Kp_MCG78578/AccessoryData/272620.protein.sequences.v12.0.fa
/media/data3/biodataset/Kp_MCG78578/AccessoryData/272620.protein.info.v12.0.txt
/media/data3/biodataset/Kp_MCG78578/InteractionData/272620.protein.links.v12.0.txt
```

File đầu chứa chuỗi để BLAST; file thứ hai có thông tin/độ dài protein; file cuối chứa cạnh và điểm liên hệ. Đây là chuyển thông tin từ tập tham chiếu cố định sang mẫu dựa trên tương đồng chuỗi, không phải đo tương tác trực tiếp trên từng isolate.

### 8.2. Chương trình chọn những protein nào?

Đọc `pilot_mapping.py` dòng **95–107**, đặc biệt dòng **99**:

```python
proteins = {r['Protein id'] for r in rows
            if r['Type'].upper() in {'AMR', 'VIRULENCE'}
            and r['Protein id'] not in ('', 'NA')}
```

Chỉ lấy protein được AMRFinder báo thuộc hai Type này và có ID phù hợp. Nhiều hàng AMRFinder cùng ID chỉ sinh một query vì code dùng tập hợp `set`. Sau đó chương trình kiểm tra ID thật sự có trong `.faa`; thiếu ID sẽ báo lỗi.

Vì thế mẫu có hàng nghìn protein dự đoán nhưng chỉ vài chục protein được đem mapping là điều phù hợp thiết kế. **Đây không phải graph của toàn bộ hệ protein.** Các hit chỉ ở nucleotide không có Protein id hợp lệ có thể đóng góp vector AMR nhưng không thành query của nhánh này.

### 8.3. BLASTp và các ngưỡng có nghĩa gì?

BLASTp tìm vùng giống nhau giữa hai chuỗi protein. Query là protein cần tìm; subject là protein tham chiếu trong STRING. Một HSP là một đoạn căn chỉnh cục bộ được BLAST báo.

Code dòng **110–113** tạo cơ sở BLAST và chạy tìm kiếm. Dòng **117–121** tính độ phủ và lọc. Ngưỡng mặc định:

| Điều kiện | Giá trị | Ý nghĩa |
|---|---|---|
| Identity | ≥90% | Ít nhất 90% vị trí trong phần căn chỉnh giống nhau theo kết quả BLAST |
| Query coverage | ≥80% | Đoạn căn chỉnh phủ phần lớn protein của mẫu |
| Subject coverage | ≥80% | Đoạn căn chỉnh cũng phủ phần lớn protein tham chiếu |
| E-value | ≤1e-10 | Lọc kết quả có mức trùng ngẫu nhiên kỳ vọng rất thấp theo mô hình tìm kiếm BLAST |
| Xếp hạng | Bit score cao nhất | Chọn khớp mạnh nhất trong số các ứng viên qua lọc |

Ví dụ query dài 300 amino acid, căn chỉnh phủ 270 thì query coverage là 90%. Nếu subject dài 600, cùng đoạn 270 chỉ phủ 45%, nên bị loại bởi subject coverage. Cần cả hai ngưỡng để giảm nhận nhầm trường hợp chỉ giống một đoạn nhỏ.

Công thức đúng theo code:

```text
query_coverage = 100 × (|qend − qstart| + 1) / qlen
subject_coverage = 100 × (|send − sstart| + 1) / slen
```

E-value không phải xác suất hai protein có cùng chức năng; giá trị `0.0` trong file là cách biểu diễn của kết quả cực nhỏ, không phải bằng chứng về xác suất bằng 0. Bit score là điểm căn chỉnh đã chuẩn hóa; ở bước này điểm cao hơn được xếp trước. Định nghĩa thống kê tham khảo [BLAST glossary của NCBI](https://www.ncbi.nlm.nih.gov/books/NBK62051/).

**Quan trọng:** code lọc từng HSP, không cộng nhiều đoạn HSP để đạt coverage. Dòng **126–131** giữ một HSP qua ngưỡng tốt nhất cho mỗi subject, rồi mới so các subject.

### 8.4. Ba trạng thái mapping

| `status` | Nghĩa | Bước dựng graph làm gì? |
|---|---|---|
| `unique_top` | Một subject duy nhất có bit score cao nhất trong các ứng viên qua lọc | Nhận ID STRING làm node |
| `tied_top` | Nhiều subject cùng bit score cao nhất | Loại khỏi node để tránh chọn tùy ý |
| `unmapped` | Không có ứng viên qua đủ các ngưỡng | Không tạo node từ protein đó |

Code quyết định ở dòng **132–137**. `unique_top` không có nghĩa chỉ có một hit qua lọc: có thể có nhiều hit nhưng chỉ một hit đứng đầu. Nó cũng chưa chứng minh quan hệ tương ứng chức năng hoàn hảo, đặc biệt khi có paralog, tức các protein cùng nguồn gốc nhân bản trong một hệ gene.

Với `tied_top`, một query có thể tạo nhiều hàng `mapping.tsv`. Vì vậy đếm hàng không luôn bằng đếm protein. Khi tính tỷ lệ mapping, phải đếm theo cặp `(sample_id, protein_id)`.

### 8.5. Đầu ra mapping đọc theo thứ tự nào?

Tại `graph_model/completed_snapshot/mapping/` hiện có:

1. `metadata.json`: xác nhận số mẫu, ngưỡng, nguồn, BLAST version và SHA file STRING.
2. `samples.tsv`: toàn bộ mẫu thành công được đưa vào lượt này, kể cả không có query; dùng làm danh mục mẫu.
3. `mapping.tsv`: xem trạng thái theo protein và các cột identity/coverage/score.
4. `queries.faa`: chuỗi protein đã gửi BLAST; tên query được đổi thành `q0000000...` trong lượt này.
5. `blast.tsv`: kết quả BLAST trước bộ lọc identity/coverage của Python; file không có header, thứ tự cột ở dòng **113**.

Ví dụ thật: `573.12858 / GENOME_00747` → `272620.KPN_01607`, unique_top, identity 100%, hai coverage 100%, bit score 580. Một protein khác `GENOME_04112` là unmapped; chỉ từ trạng thái đó không thể kết luận protein không tồn tại hoặc không liên quan AMR.

## 9. Bước dựng graph: tạo bản đồ protein cho từng genome

### 9.1. Node và cạnh thực sự đại diện cái gì?

Graph là tập điểm và đường nối: điểm là node, đường là edge. Trong dự án, node được biểu diễn bằng **ID STRING duy nhất trong từng mẫu**; cạnh lấy từ file STRING khi hai đầu cùng nằm trong tập node của mẫu.

STRING mô tả liên hệ chức năng giữa protein; một liên hệ không nhất thiết là hai protein chạm trực tiếp. Điểm combined score biểu diễn độ tin cậy của liên hệ, không phải độ mạnh tác động gây kháng thuốc. Xem [giải thích chính thức của STRING](https://string-db.org/help/scores/).

Đọc [build_graphs_gpu.py](../graph_model/build_graphs_gpu.py) dòng **38–46**:

```python
if row['status'] == 'unique_top':
    nodes[sid].add(row['string_id'])
```

Vì dùng `set`, **hai protein của cùng mẫu map vào cùng STRING ID sẽ gộp thành một node**. Đây là khác biệt quan trọng giữa số protein map được và số node. Metadata mapping nói giữ các ánh xạ protein; bước dựng graph sau đó vẫn gộp theo STRING ID.

Ví dụ đã thấy trong snapshot: mẫu `573.13625`, hai protein `GENOME_01418`, `GENOME_03366` cùng map `272620.KPN_04759`; graph giữ một node cho ID đó. Vì vậy có 5.032 protein unique_top nhưng tổng cộng 5.031 node qua các graph.

### 9.2. Cách lấy cạnh và ngưỡng score

Dòng **62–72** đọc file links, bỏ liên hệ tự nối trong file nguồn, chuẩn hóa cặp vô hướng bằng cách sắp xếp hai ID và gộp cạnh lặp. Nếu cùng một cặp có điểm mâu thuẫn, chương trình báo lỗi.

`--min-score` mặc định **0** trên thang file 0–1000. Nghĩa là nhận mọi cạnh **đã tồn tại trong file links** và qua điều kiện này. Nó không tự nối mọi cặp protein và không thêm các protein trung gian chưa được chọn.

Dòng **89–90** lấy các cạnh có cả hai đầu nằm trong mẫu. Đây là graph con cảm sinh từ tập node đã chọn: giữ nguyên các liên hệ nguồn giữa các node đó. Nếu A nối với B qua protein C trong mạng tham chiếu nhưng C không được chọn, code không tự thêm C hoặc biến đường A–C–B thành cạnh A–B.

Graph vô hướng nghĩa là A–B và B–A là cùng một liên hệ. File tóm tắt đếm cạnh đó một lần; ma trận kề có cả hai ô đối xứng.

### 9.3. Ba đặc trưng node được tính thế nào?

Dòng **92–102** tạo hai bảng: `adjacency` ghi có cạnh hay không, `scores` ghi điểm STRING. Sau đó tính:

| Đặc trưng | Công thức/cách lấy | Cách hiểu |
|---|---|---|
| Degree | Tổng hàng trong ma trận kề 0/1 | Node có bao nhiêu hàng xóm trong graph của mẫu |
| Mean combined score | Tổng điểm các cạnh kề / degree | Độ tin cậy liên hệ trung bình với các hàng xóm đang giữ |
| STRING protein size | `protein_size` trong file STRING info | Chiều dài protein tham chiếu, theo amino acid |

**Độ dài ở đây là của protein STRING, không phải độ dài query Prokka.** Degree và score trung bình tính trong graph nhỏ của mẫu, không phải trên toàn mạng STRING.

Nếu một node không có cạnh, degree = 0, tổng score = 0. Code dùng `degree.clamp_min(1)` cho mẫu số nên mean score = 0 thay vì chia cho 0.

Ví dụ minh họa: có A–B điểm 800, B–C điểm 600; độ dài tham chiếu A=100, B=200, C=150. Khi đó:

```text
X = [ [1, 800, 100],
      [2, 700, 200],
      [1, 600, 150] ]
```

Mỗi hàng là một node, ba cột có đúng thứ tự trong metadata. Đây là ma trận `x` kích thước `n × 3`.

Các đặc trưng đang ở thang rất khác nhau: degree vài đơn vị, score hàng trăm, size cũng hàng trăm. Code dựng graph chưa fit scaler đặc trưng. Nếu bước mô hình chuẩn hóa X, scaler phải học từ train rồi dùng nguyên cho validation/test. Đừng nhầm việc chuẩn hóa ma trận kề dưới đây là đã chuẩn hóa ba cột X.

### 9.4. Ma trận kề, self-loop và chuẩn hóa

Ma trận kề A là bảng `n × n`. Ô A[i,j]=1 nếu có cạnh, ngược lại 0. Với ví dụ A–B–C:

```text
A = [ [0, 1, 0],
      [1, 0, 1],
      [0, 1, 0] ]
```

Self-loop là một liên hệ từ node về chính nó, được thêm để khi gom thông tin node vẫn giữ thông tin bản thân. Code dòng **103–105** thực hiện:

```text
A_tilde = A + I
D_tilde[i,i] = tổng hàng i của A_tilde
A_hat = D_tilde^(-1/2) × A_tilde × D_tilde^(-1/2)
```

I là ma trận có số 1 trên đường chéo và 0 ở chỗ khác. `D_tilde^(-1/2)` có thể hiểu là lấy `1 / căn bậc hai` của số liên hệ sau khi thêm self-loop. Code `rsqrt()` chính là thao tác đó.

Mục đích là điều chỉnh ảnh hưởng theo số liên hệ ở hai đầu cạnh. Nó giúp bước gom thông tin dùng một quy tắc chuẩn hóa thay vì để node nhiều liên hệ tự động tạo tổng quá lớn. Đây là dạng chuẩn hóa dùng trong GCN của [Kipf và Welling](https://arxiv.org/abs/1609.02907).

Trong ví dụ, số liên hệ sau thêm self-loop là 2, 3, 2. Các ô A_hat gồm: đường chéo 1/2, 1/3, 1/2; ô A–B và B–C bằng `1/sqrt(6)` ≈ 0,4082. A_hat không còn chỉ chứa 0 và 1 và tổng hàng không nhất thiết bằng 1.

**Combined score không được dùng làm trọng số trong A trước chuẩn hóa.** Score 800 hay 600 đều tạo A[i,j]=1. Score chỉ góp vào feature mean score và được giữ trong danh sách cạnh `edges`. Self-loop tính toán không được cộng vào cột `edges` hay degree gốc trong `graph_summary.tsv`.

### 9.5. Graph rỗng khác node cô lập

Node cô lập là node đã có nhưng không nối node khác. Sau thêm self-loop, nó vẫn giữ thông tin bản thân. Graph có 5 node và 0 cạnh vẫn là graph có node, không rỗng.

Graph rỗng là **không có node**. Code vẫn lưu nó với `x` có hình dạng `(0,3)` và `adj` có hình dạng `(0,0)`, đồng thời `graph_empty=1`. Việc lưu thành công không có nghĩa GCN/pooling ở bước sau tự xử lý được: cần quy tắc rõ ràng và áp đồng bộ cho mọi mô hình trước thực nghiệm.

### 9.6. Trong graphs.pt có gì?

Dòng **106–109** lưu một dictionary theo `sample_id`:

```python
graphs[sample_id] = {
    'node_ids': [...],    # ID STRING theo thứ tự đã sắp xếp
    'x': ...,            # tensor n × 3, đặc trưng node thô
    'adj': ...,          # tensor n × n, ma trận kề ĐÃ chuẩn hóa/có self-loop
    'edges': [...],      # mỗi phần tử là (chỉ_số_i, chỉ_số_j, score)
}
```

Thứ tự hàng X và hàng/cột adj cùng theo `node_ids`. Các chỉ số cạnh bắt đầu từ 0 và là chỉ số trong danh sách, không phải ID protein. Tensor tính trên GPU rồi `.cpu()` trước khi lưu nên có thể nạp kết quả lên CPU.

Code hiện dùng ma trận đặc, tức lưu mọi ô, kể cả ô 0. Bộ nhớ ma trận tăng theo n²; snapshot này graph rất nhỏ nên không thể từ đó suy ra cách làm sẽ phù hợp mọi graph lớn.

GCN ở phần 3 sẽ học từ X và A_hat. **Việc dựng các ma trận này chưa học trọng số mô hình và chưa tối ưu theo MIC.** `node_ids` có trong file để truy vết, nhưng ba cột X hiện không chứa mã hóa trực tiếp danh tính gene. Nếu code mô hình sau chỉ đọc X/adj, hai graph có cấu trúc và feature giống nhau có thể khó phân biệt về danh tính gene; cần nêu giới hạn biểu diễn này.

## 10. Bước tạo vector AMR: phiếu đánh dấu theo từng mẫu

### 10.1. Lấy từ đâu và giữ thông tin nào?

Trong `build_graphs_gpu.py` dòng **73–82**, chương trình mở lại kết quả AMRFinder của từng mẫu thành công và lấy tập `Element symbol` với **Type chính xác là AMR**. Danh sách xuất ở `graphs/amr_calls.tsv` dòng **110–113**.

Nó không đòi lời gọi đó map được STRING, không đòi có cạnh và không chỉ lấy các protein làm node. Đây là lý do nhánh AMR có thể giữ thông tin nhánh graph đã bỏ qua. Ngược lại, `Type=VIRULENCE` có thể được chọn cho graph nhưng không được lấy vào vector AMR này.

Một cột không nhất thiết là một gene nguyên vẹn: ký hiệu có thể là allele hay biến thể, ví dụ `gyrA_S83I` hoặc `ompK35_K185Ter` trong từ điển hiện có. Vì thế tên chính xác cho báo cáo là **vector nhị phân các ký hiệu AMR được báo**, thay vì khẳng định mọi cột đều là một gene độc lập.

### 10.2. Tại sao danh sách cột chỉ học từ train?

Hình dung trước khi làm bài thi, ta chỉ được xây từ điển bằng sách học. Không được lén xem đề thi để thêm từ vào tài liệu huấn luyện. Trong code, tập train xác định những ký hiệu nào trở thành cột; validation và test chỉ được biến đổi theo cùng danh sách cột đó.

Đọc [build_amr_vectors.py](../graph_model/build_amr_vectors.py): dòng **21–40** kiểm tra mẫu và split; dòng **44–52** gom calls, chọn mẫu train và tạo vocabulary; dòng **55–66** ghi vector, ký hiệu chưa thấy và từ điển.

```python
vocabulary = sorted(set().union(*(calls[sid] for sid in train)))
```

`sorted` giữ thứ tự cột ổn định. Kết quả là multi-hot: nhiều vị trí có thể cùng bằng 1, không phải one-hot chỉ cho phép một vị trí bằng 1.

Ví dụ minh họa, train chỉ có ký hiệu A và B:

| Mẫu | Split | Công cụ báo | Vector theo cột [A, B] | File unseen ghi |
|---|---|---|---|---|
| G1 | train | A | [1, 0] | Không có |
| G2 | train | B | [0, 1] | Không có |
| G3 | validation | A, C | [1, 0] | G3, validation, C |

C không được âm thầm thêm làm cột. G3 vẫn giữ thông tin A nhưng vector không mã hóa được C; phần chưa mã hóa được phải xem ở `unseen_symbols.tsv`.

### 10.3. Số 0 và số 1 thật sự nói gì?

- 1: AMRFinder đã báo ký hiệu này cho mẫu.
- 0: không có lời gọi ký hiệu này trong kết quả được mã hóa; không bảo đảm gene chắc chắn vắng mặt về sinh học.

Vector không đếm số bản sao, không đo mức biểu hiện gene, không giữ toàn bộ coverage/identity và không tự mã hóa sức ảnh hưởng lên từng thuốc. Khi có nhiều hàng cùng ký hiệu, code dùng tập hợp nên vẫn là 1. Những cách viết allele/họ gene khác nhau cũng không tự được gộp nếu chuỗi ký hiệu khác nhau.

Chương trình yêu cầu mọi mẫu graph có trong split; split có thể chứa nhiều mẫu hơn graph, phù hợp khi xử lý snapshot. Từ điển khi đó chỉ học từ **mẫu train đã có trong graph snapshot**, chưa phải toàn bộ train của cohort.

### 10.4. Ba file phải đi cùng nhau

| File | Cách sử dụng |
|---|---|
| `amr_vectors.tsv` | Mỗi hàng một mẫu, cột đầu ID, các cột còn lại 0/1 |
| `feature_dictionary.json` | Danh sách/thứ tự feature, số mẫu train và nguồn split |
| `unseen_symbols.tsv` | Những ký hiệu ngoài từ điển theo mẫu và split |

Khi huấn luyện rồi dự đoán mẫu mới, phải dùng đúng danh sách và thứ tự feature đã lưu. Tự tạo lại từ điển cho mẫu mới sẽ làm ý nghĩa các vị trí thay đổi. Ví dụ vị trí 5 lúc train là A nhưng lúc dự đoán là B thì mô hình đọc sai dữ liệu dù kích thước vector vẫn khớp.

## 11. Kết quả đã có tại thời điểm viết và cách diễn giải

### 11.1. Phân biệt tiến độ đang chạy và snapshot đã cố định

Lúc **15:30 ngày 28/10/2026, UTC+7**, đọc `status.json` trong cohort đã chọn thấy **832/1.636 mẫu** có cả `annotation=success` và `amrfinder=success`. Đây là số file trạng thái thành công tại lúc đọc; tiến trình có thể đang xử lý thêm mẫu chưa ghi trạng thái.

Snapshot graph đã được chụp trước đó ở **778 mẫu**. Nó không tự có thêm graph khi annotation hoàn thành mẫu mới. Bởi vậy 832 trạng thái thành công và 778 graph không mâu thuẫn.

Các thư mục `graph_model/mapping_full/`, `graphs_full/`, `amr_vectors_full/` chưa tồn tại tại lần kiểm tra này. Không lấy số liệu snapshot để ghi “đã hoàn thành toàn bộ phần 2”.

### 11.2. Bảng kết quả snapshot thực tế

Nguồn: `completed_snapshot/mapping/metadata.json`, `mapping.tsv`, `graphs/graph_summary.tsv`, `graphs/amr_calls.tsv` và `amr_vectors/feature_dictionary.json`.

| Chỉ tiêu | Giá trị snapshot | Ý nghĩa đúng |
|---|---:|---|
| Mẫu đã đưa vào mapping/graph | 778 | Tập mẫu hoàn thành trước thời điểm chụp |
| Phân bố train / validation / test trong snapshot | 515 / 75 / 188 | Không giữ nguyên tỷ lệ toàn cohort vì snapshot lấy theo tiến độ |
| Protein được chọn làm query | 9.955 | Protein AMR/VIRULENCE có ID, không phải mọi protein dự đoán |
| Protein unique_top | 5.032 | Map duy nhất ở vị trí điểm cao nhất sau lọc |
| Protein unmapped | 4.923 | Không có ứng viên qua đủ ngưỡng |
| Protein tied_top | 0 | Không thấy đồng điểm cao nhất trong snapshot này |
| Tỷ lệ unique_top theo protein | 50,55% | 5.032 / 9.955 × 100%; chưa đại diện toàn cohort |
| Tổng node qua mọi graph | 5.031 | Có một trường hợp hai protein gộp cùng ID trong cùng mẫu |
| Node mỗi graph: min / trung vị / max | 2 / 7 / 9 | Graph nhỏ, được chọn lọc mạnh |
| Tổng cạnh vô hướng qua các graph | 3.636 | Cộng số cạnh từng mẫu; không phải số cạnh khác nhau trong toàn STRING |
| Cạnh mỗi graph: min / trung vị / max | 0 / 6 / 12 | Có mẫu không có cạnh sinh học được giữ |
| Graph rỗng | 0 | Mọi graph snapshot đều có ít nhất một node |
| Graph không có cạnh | 10 | Vẫn có node; không đồng nghĩa graph rỗng |
| Tổng node cô lập qua các graph | 1.280 | Tính trước thêm self-loop |
| Cặp mẫu–ký hiệu AMR được xuất | 11.897 | Đã khử lặp cùng ký hiệu trong một mẫu |
| Ký hiệu AMR khác nhau toàn snapshot | 255 | Gồm cả ký hiệu chỉ có ngoài train |
| Đặc trưng AMR trong từ điển train snapshot | 197 | Học từ 515 mẫu train hiện có |
| Ký hiệu khác nhau ngoài từ điển | 58 | Chưa gặp trong train snapshot |
| Hàng trong unseen | 116 | 20 hàng validation, 96 hàng test; không phải 116 gene khác nhau |
| Số mẫu có ít nhất một ký hiệu unseen | 79 | Số mẫu bị thiếu một phần biểu diễn theo từ điển hiện tại |

Trung vị là giá trị ở giữa sau khi sắp xếp, giúp thấy mẫu điển hình mà ít bị một vài mẫu cực trị kéo lệch. Tỷ lệ 50,55% là **micro theo protein**, nghĩa là cộng mọi protein rồi chia; nếu tính tỷ lệ riêng từng mẫu rồi lấy trung bình sẽ ra cách tóm tắt khác.

### 11.3. Theo dõi một mẫu xuyên suốt pipeline

Với `573.12858`:

1. Mở `full/573.12858/status.json`: annotation và AMRFinder thành công, loài K. pneumoniae, match strong; eligibility vẫn pending.
2. Mở `prokka/annotation.faa`: tìm `GENOME_00747` để đọc chuỗi protein.
3. Mở `amrfinder.tsv`: thấy ký hiệu `blaSHV-11`, Type AMR và tọa độ.
4. Mở `completed_snapshot/mapping/mapping.tsv`: protein này map `272620.KPN_01607` với unique_top.
5. Mở `completed_snapshot/graphs/graph_summary.tsv`: mẫu có 5 node, 1 cạnh, 3 node cô lập, 5 protein unique_top, 10 protein unmapped, graph_empty=0.
6. Mở `completed_snapshot/graphs/graphs.pt`: mẫu có X hình dạng 5×3 và adj 5×5.
7. Mở `completed_snapshot/amr_vectors/amr_vectors.tsv`: tìm đúng hàng ID để xem ký hiệu AMR nào được mã hóa 1 trong 197 cột train.

Đường truy vết này giúp giải thích vì sao từ một genome có nhiều protein lại tạo graph rất nhỏ và vector AMR rộng hơn nhiều.

### 11.4. Có thể kết luận gì từ các số này?

Có thể nói quy trình đã chạy được annotation/AMR trên một phần cohort, đã đổi được một phần protein sang ID STRING và đã xuất graph/vector kiểm tra được. Có thể nhận xét biểu diễn graph đang rất nhỏ và khoảng một nửa protein được chọn chưa map qua bộ lọc hiện tại.

**Chưa thể nói** GCN dự đoán tốt, thêm AMR cải thiện MIC, mọi graph sau này đều không rỗng hoặc tỷ lệ mapping toàn cohort sẽ là 50,55%. Các nhận định hiệu năng phải chờ thí nghiệm phần 3–4 với dữ liệu và split đã chốt.

Snapshot lấy những mẫu hoàn thành trước, không phải mẫu ngẫu nhiên hay cohort đại diện được thiết kế. Không dùng nó thay thế đánh giá chính. Việc đã tổng hợp ký hiệu ở tập mang nhãn test hiện tại cần được lưu trong lịch sử phát triển; nếu các quan sát này ảnh hưởng quyết định thiết kế, không nên mô tả tập đó là hoàn toàn chưa được xem khi báo cáo đánh giá cuối.

## 12. Đọc QC và nhận diện vấn đề trong kết quả

### 12.1. Các bảng tổng hợp sau annotation

[genome_finalize_full.py](../scripts/genome_finalize_full.py) tổng hợp, không dựng graph. Code quan trọng:

| Dòng | Việc cần đọc |
|---|---|
| 18–37 | Kiểm tra trạng thái, lấy ID `.faa` và CDS trong GFF, kiểm tra khớp ID |
| 43–56 | Kiểm tra tọa độ và gắn cờ từng hit AMRFinder |
| 59–68 | Kết hợp cờ genome và giữ eligibility pending |
| 69–79 | Xuất bảng porin, genome QC, MIC-pair QC và JSON tóm tắt |

Các đầu ra nằm ở `genome_processing/full/` khi bước tổng hợp đã chạy:

| File | Cách đọc/phân tích |
|---|---|
| `summary.tsv` | Mỗi mẫu có annotation/AMRFinder thành công hay không; phải đối chiếu ID cohort |
| `genome_qc.tsv` | Cột `review_reasons` giải thích vì sao cần xem; `candidate_pending_final_qc` vẫn chưa là phê duyệt train |
| `protein_coordinates.tsv` | Truy vị trí protein về contig, start, stop và strand |
| `amrfinder_review.tsv` | Lọc `review_flags` rồi xem lại hit cụ thể trong nguồn |
| `porin_summary.tsv` | Đọc trạng thái reported/no_reported/not_screened cùng trường interpretation |
| `mic_pair_qc.tsv` | Nối chất lượng genome với từng cặp MIC; file có thể chứa cả mẫu ngoài cohort với QC unknown |
| `qc_summary.json` | Đếm nhóm cần rà soát; không dùng riêng file này để chốt mẫu |

`summary.tsv` được ghi sau khi tác vụ phân tích các mẫu trả về; bản thân nó có thể có mẫu lỗi. `qc_summary.json` cũng có thể tổng hợp mẫu cần rà soát. Chỉ thấy file tồn tại chưa đủ khẳng định cả cohort thành công.

### 12.2. Hiểu đúng các cờ hit

| Cờ | Cần xem gì? | Không tự kết luận gì? |
|---|---|---|
| `within_30bp_contig_end` | Hit gần đầu/cuối đoạn; xem có cắt cụt hoặc thiếu trình tự không | Không tự khẳng định protein mất chức năng |
| `coverage_lt_90_percent` | Đối chiếu độ phủ, phương pháp và chiều dài | Không tự loại mọi hit |
| `identity_lt_90_percent` | Đọc phương pháp, họ gene và bằng chứng tham chiếu | Không áp ngưỡng BLAST mapping vào mọi hit AMRFinder |
| `protein_id_not_in_prokka` | Kiểm tra ID, file nguồn và cách nối annotation | Không thay bằng “không có gene” |
| `protein_coordinate_differs_from_cds` | Đối chiếu tọa độ báo và CDS gốc | Không âm thầm sửa cho khớp |
| `missing_coordinate`, `invalid_coordinate` | Kiểm tra định dạng và giới hạn contig | Không coi hit là bằng chứng vị trí đã được xác thực |

Các cờ có thể chồng nhau: một hit vừa gần mép vừa coverage thấp. Không cộng số cờ rồi gọi đó là số hit lỗi khác nhau. Tương tự `no_reported_variant` trong bảng porin chỉ nói công cụ không báo biến thể trong lượt quét, không chứng minh gene vắng mặt hoặc protein hoạt động bình thường.

### 12.3. Phân tích mapping và graph nên hỏi những câu nào?

- Tỷ lệ map tính trên protein được chọn hay trên mọi protein? Trong dự án là protein được chọn.
- Mẫu map ít có đồng thời nhiều contig, nhiều hit cắt cụt hay không? Đây là liên hệ cần kiểm tra, chưa phải quan hệ nhân quả.
- Các ký hiệu AMR nào thường không vào graph nhưng còn ở vector? Cần nối mapping với `.faa`/AMRFinder theo ID mẫu và protein để trả lời.
- Mẫu nào có graph rỗng, không cạnh hoặc nhiều node cô lập? Ba loại này phải báo riêng.
- Kích thước graph, tỷ lệ mapping và số ký hiệu AMR có khác theo split không? Trước hết xem trên train/validation để phát triển; giữ nguyên quy tắc trước đánh giá cuối.
- Các graph giống nhau nhiều đến đâu? Graph tham chiếu với ba feature đơn giản có thể bỏ mất khác biệt sinh học; số node lớn hơn không tự chứng minh đầu vào tốt hơn.

Các thống kê này đánh giá chất lượng biểu diễn và khả năng truy vết. Chúng chưa thay thế MAE/NLL ở phần dự đoán.

## 13. Lệnh chỉ đọc để tự xem kết quả, không cần chờ chạy xong

Chạy từ thư mục gốc dự án. Những lệnh dưới đây đọc kết quả hiện có, không khởi động lại annotation/mapping.

### 13.1. Xem log và trạng thái một mẫu

```bash
tail -n 20 mic_gnn/genome_processing/selected_cohort_run.log
tail -n 20 mic_gnn/graph_model/completed_snapshot.log
cat mic_gnn/genome_processing/full/573.12858/status.json
head -n 5 mic_gnn/graph_model/completed_snapshot/graphs/graph_summary.tsv
cat mic_gnn/graph_model/completed_snapshot/graphs/metadata.json
```

Trong IDE có tab `genome_processing/completed_snapshot.log`, nhưng tại lúc kiểm tra file đó không có trên đĩa. File snapshot log đã xác nhận tồn tại là `graph_model/completed_snapshot.log`; tab IDE có thể giữ một đường dẫn cũ. Luôn kiểm tra đường dẫn đầy đủ.

### 13.2. Đếm tiến độ đúng cohort, không chỉ đếm file

```bash
python - <<'PY'
import csv, json
from collections import Counter
from pathlib import Path
root = Path('mic_gnn')
with (root/'data/splits/exploratory_species_qc_seed42/genome_splits.tsv').open() as f:
    ids = {r['sample_id'] for r in csv.DictReader(f, delimiter='\t')}
counts = Counter()
for sid in ids:
    p = root/'genome_processing/full'/sid/'status.json'
    if not p.exists():
        counts['chua_co_status'] += 1
        continue
    try:
        r = json.loads(p.read_text())
    except (OSError, json.JSONDecodeError):
        counts['status_khong_doc_duoc'] += 1
        continue
    if r.get('annotation') == 'success' and r.get('amrfinder') == 'success':
        counts['ca_hai_thanh_cong'] += 1
    else:
        counts['co_status_nhung_chua_thanh_cong'] += 1
print('So mau trong cohort:', len(ids))
print(dict(counts))
PY
```

`chua_co_status` có thể là chưa chạy hoặc đang chạy; không tự gọi đó là mẫu lỗi. Đếm mọi thư mục `full/` có thể lẫn mẫu cũ ngoài cohort.

### 13.3. Tính lại tỷ lệ mapping và phân bố graph

```bash
python - <<'PY'
import csv, statistics
from collections import defaultdict
from pathlib import Path
root = Path('mic_gnn/graph_model/completed_snapshot')
groups = defaultdict(set)
with (root/'mapping/mapping.tsv').open() as f:
    for r in csv.DictReader(f, delimiter='\t'):
        groups[r['status']].add((r['sample_id'], r['protein_id']))
total = len(set().union(*groups.values()))
print('Protein theo trang thai:', {k: len(v) for k, v in groups.items()})
print('Tong protein query:', total)
print('Unique-top (%):', round(100*len(groups['unique_top'])/total, 2) if total else None)
with (root/'graphs/graph_summary.tsv').open() as f:
    rows = list(csv.DictReader(f, delimiter='\t'))
print('So graph:', len(rows))
print('Graph rong:', sum(int(r['graph_empty']) for r in rows))
print('Graph khong canh:', sum(int(r['edges']) == 0 for r in rows))
for column in ['mapped_nodes', 'edges', 'isolated_nodes']:
    values = [int(r[column]) for r in rows]
    if values:
        print(column, 'min/median/max:', min(values), statistics.median(values), max(values))
PY
```

### 13.4. Nạp một graph để hiểu tensor

Lệnh dùng môi trường `gr2` có PyTorch và đọc artifact của dự án:

```bash
/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python - <<'PY'
import torch
p = 'mic_gnn/graph_model/completed_snapshot/graphs/graphs.pt'
graphs = torch.load(p, map_location='cpu', weights_only=True)
g = graphs['573.12858']
print('Node STRING:', g['node_ids'])
print('X shape:', tuple(g['x'].shape))
print('X [degree, mean_score, STRING_size]:\n', g['x'])
print('Adj shape:', tuple(g['adj'].shape))
print('Adj da chuan hoa, co self-loop:\n', g['adj'])
print('Canh goc [i, j, score]:', g['edges'])
PY
```

Đừng tính `adj.sum(1)` rồi gọi đó là degree gốc: `adj` đã chuẩn hóa. Degree gốc có trong cột đầu `x`. Đừng thêm self-loop và chuẩn hóa lần nữa trong model nếu model nhận trực tiếp `adj` này.

### 13.5. Đọc bảng AMR mà không bị ngợp bởi hàng trăm cột

```bash
python - <<'PY'
import csv, json
from pathlib import Path
p = Path('mic_gnn/graph_model/completed_snapshot/amr_vectors')
d = json.loads((p/'feature_dictionary.json').read_text())
print('So feature:', len(d['features']))
print('So train da dung:', d['training_samples'])
with (p/'amr_vectors.tsv').open() as f:
    for r in csv.DictReader(f, delimiter='\t'):
        if r['sample_id'] == '573.12858':
            print('Ky hieu duoc ma hoa 1:', [k for k in d['features'] if r[k] == '1'])
            break
with (p/'unseen_symbols.tsv').open() as f:
    unseen = list(csv.DictReader(f, delimiter='\t'))
print('So hang unseen:', len(unseen))
print('So ky hieu unseen:', len({r['element_symbol'] for r in unseen}))
print('So mau co unseen:', len({r['sample_id'] for r in unseen}))
PY
```

## 14. Điều phối chạy: đọc log nào, code nào?

### 14.1. Luồng annotation hiện tại

[genome_continue.py](../scripts/genome_continue.py) hiện chỉ có 9 dòng: gọi tuần tự `genome_collect_species.py`, `genome_full_analysis.py`, `genome_finalize_full.py` bằng `subprocess.run(..., check=True)`. Nếu một script trả mã lỗi, chuỗi dừng.

Một số README cũ nói supervisor chờ pilot, có timeout hoặc ghi execution policy; **đó không phải hành vi của bản `genome_continue.py` hiện tại**. Khi mô tả kỹ thuật phải dựa vào code đang có.

`genome_full_analysis.py` dòng **55–59** dùng 4 worker để xử lý các mẫu, mỗi lệnh công cụ cấu hình 2 thread/CPU. Worker ở đây là một tác vụ điều phối chạy mẫu, không phải một mô hình học máy. Thời gian chạy còn phụ thuộc disk, database và cạnh tranh tài nguyên, không thể chỉ nhân số CPU để suy tốc độ.

Trạng thái được ghi qua file tạm rồi thay tên ở dòng **30–31**, giảm nguy cơ đọc một JSON ghi dở. Dòng **25–28** bỏ qua mẫu đã có `status.json`, kể cả trạng thái lỗi; vì vậy chạy lại supervisor không tự sửa mọi mẫu lỗi. Dòng **43** cũng chặn dùng lại thư mục Prokka dang dở mà chưa rà soát.

### 14.2. Luồng snapshot hiện có

[run_completed_snapshot.py](../graph_model/run_completed_snapshot.py) dòng **8–18** tạo thư mục snapshot mới, chạy mapping với `--completed-snapshot` rồi dựng graph CUDA. **Script này không gọi `build_amr_vectors.py`.** Bảng AMR snapshot đang có là sản phẩm riêng đã tồn tại trên đĩa, với nguồn/từ điển được mô tả trong README và JSON của nó; không mô tả nhầm là bước tự động của script snapshot.

Snapshot chỉ nhận mẫu có cả hai trạng thái thành công, theo `pilot_mapping.py` dòng **53–67**. Nó không chờ cả cohort hoàn thành.

### 14.3. Luồng chờ annotation rồi chạy toàn cohort

[run_after_annotation.py](../graph_model/run_after_annotation.py) nhận PID của `genome_continue.py`. Dòng **40–54** kiểm tra PID, khóa để hạn chế chạy trùng, kiểm tra thư mục đầu ra và ghi hash split. Dòng **55–78** chờ tiến trình kết thúc, kiểm tra split không đổi, summary/QC có đủ mẫu, tất cả trạng thái thành công và CUDA dùng được. Dòng **79–91** gọi mapping → graph → AMR.

Việc một tiến trình kết thúc chưa chứng minh công việc thành công; do đó script phải kiểm tra đầu ra. Đây là cơ chế điều phối, không phải một kỹ thuật dự đoán MIC.

Khi hoàn tất, kết quả dự kiến ở `mapping_full/`, `graphs_full/`, `amr_vectors_full/`. Các script yêu cầu thư mục output mới để tránh ghi lẫn nhiều lượt. Không cần chạy lại các lệnh đó chỉ để đọc báo cáo khi một lượt đang chạy.

## 15. Bản đồ code: đọc những đoạn nào trước?

Các liên kết mở file; cột “dòng” chỉ đoạn cần tập trung theo phiên bản đã đối chiếu.

| Thứ tự | File | Dòng | Mục đích đọc |
|---:|---|---|---|
| 1 | [cohort_selection.py](../scripts/cohort_selection.py) | 5–25 | Cohort thật lấy từ đâu, kiểm tra mẫu thế nào |
| 2 | [genome_continue.py](../scripts/genome_continue.py) | 7–9 | Ba script annotation/QC được gọi theo thứ tự nào |
| 3 | [genome_full_analysis.py](../scripts/genome_full_analysis.py) | 6–21 | Đường dẫn công cụ, DB và checksum |
| 4 | [genome_full_analysis.py](../scripts/genome_full_analysis.py) | 23–35 | Tái sử dụng trạng thái, ghi log, đo thời gian, mã thoát |
| 5 | [genome_full_analysis.py](../scripts/genome_full_analysis.py) | 37–52 | Lệnh Prokka và AMRFinder, điều kiện tùy chọn loài |
| 6 | [genome_finalize_full.py](../scripts/genome_finalize_full.py) | 18–79 | QC protein, hit, genome và cặp MIC |
| 7 | [pilot_mapping.py](../graph_model/pilot_mapping.py) | 53–92 | Chọn snapshot/full và lưu inventory |
| 8 | [pilot_mapping.py](../graph_model/pilot_mapping.py) | 95–107 | Chọn protein AMR/VIRULENCE và lấy chuỗi |
| 9 | [pilot_mapping.py](../graph_model/pilot_mapping.py) | 110–138 | BLAST, ngưỡng, HSP, tie và metadata |
| 10 | [build_graphs_gpu.py](../graph_model/build_graphs_gpu.py) | 38–72 | Node duy nhất theo STRING ID, độ dài và cạnh |
| 11 | [build_graphs_gpu.py](../graph_model/build_graphs_gpu.py) | 73–82 | Lấy lại AMR calls độc lập với mapping |
| 12 | [build_graphs_gpu.py](../graph_model/build_graphs_gpu.py) | 89–114 | Feature, self-loop, chuẩn hóa, lưu tensor và summary |
| 13 | [build_amr_vectors.py](../graph_model/build_amr_vectors.py) | 21–66 | Kiểm tra split, fit từ điển train, mã hóa và unseen |
| 14 | [run_after_annotation.py](../graph_model/run_after_annotation.py) | 40–91 | Điều kiện chạy tiếp và ba bước đầu ra toàn cohort |

Không cần đọc mọi file trong `env_core/`, `env_amr/`, `env_kleborate/`: đó chủ yếu là môi trường cài công cụ và thư viện. Trước tiên đọc code điều phối của dự án, rồi tra tài liệu công cụ khi cần hiểu thuật toán nội bộ.

## 16. Cách viết phần phương pháp và kết quả vào báo cáo chính

### 16.1. Đoạn mô tả phương pháp có thể dùng làm bản nháp

> Mỗi genome được xử lý bằng Prokka ở chế độ `--noanno` để thu các vùng mã hóa và trình tự protein dự đoán. AMRFinderPlus được chạy kết hợp DNA, protein và GFF với database ghim phiên bản, bật `--plus` và tùy chọn sinh vật khi điều kiện định loài thỏa mãn. Các protein có ID được báo thuộc Type AMR hoặc VIRULENCE được đối chiếu với tập protein STRING v12.0 bằng BLASTp. Ứng viên phải đạt identity ≥90%, độ phủ cả query và subject ≥80% trên một HSP và E-value ≤1e-10. Với mỗi query, chỉ ánh xạ có một subject đạt bit score cao nhất được dùng để dựng node; trường hợp đồng điểm bị loại khỏi graph.

> Trong từng genome, các ánh xạ được gộp theo STRING ID. Các cạnh vô hướng lấy từ file STRING khi cả hai đầu có trong tập node và đạt ngưỡng combined score đã cấu hình; lượt hiện tại dùng ngưỡng 0. Mỗi node có ba đặc trưng: degree nội bộ, combined score trung bình nội bộ và chiều dài protein STRING tham chiếu. Ma trận kề nhị phân được thêm self-loop và chuẩn hóa đối xứng. Ngoài graph, các ký hiệu Type AMR được mã hóa multi-hot theo từ điển chỉ xây từ mẫu train; ký hiệu ngoài từ điển được ghi riêng. Mẫu chưa chạy hoặc chạy lỗi không được coi là không có dấu hiệu AMR.

Đoạn trên mô tả code hiện tại, không khẳng định chính sách đã được tối ưu hoặc QC đã chốt. Phải ghi kèm phiên bản công cụ, nguồn tham chiếu, hash/split và những thay đổi nếu chạy lượt mới.

### 16.2. Đoạn kết quả tạm có thể dùng làm bản nháp

> Tại snapshot 778 genome đã xử lý thành công, 9.955 protein được chọn cho mapping; 5.032 protein đạt unique_top (50,55%), 4.923 không có ánh xạ qua ngưỡng và không có trường hợp tied_top. Sau gộp theo STRING ID trong từng genome, tổng số node là 5.031. Các graph có trung vị 7 node và 6 cạnh; không có graph rỗng, nhưng 10 graph không có cạnh. Từ điển AMR tạm được xây từ 515 mẫu train trong snapshot, gồm 197 ký hiệu. Có 58 ký hiệu khác nhau ngoài từ điển, xuất hiện ở 79 mẫu validation/test. Đây là kết quả kỹ thuật trên snapshot theo tiến độ; chưa phải kết quả toàn cohort và chưa đánh giá hiệu năng dự đoán MIC.

Khi toàn cohort hoàn thành, thay số liệu bằng các bảng của lượt đã chốt, không ghép số genome của lượt mới với từ điển và tỷ lệ mapping của snapshot cũ.

### 16.3. Những giới hạn cần thảo luận

1. Phụ thuộc chất lượng assembly và độ đầy đủ của database; không phát hiện không đồng nghĩa không có về sinh học.
2. Chuyển thông tin STRING qua tương đồng chuỗi với tập tham chiếu cố định; unique_top chưa giải quyết mọi paralog hay tương đương chức năng.
3. Chỉ chọn protein AMR/VIRULENCE có ID và map được; graph bỏ qua phần lớn hệ protein và có thể thiếu các yếu tố quan trọng không map được.
4. Gộp nhiều protein cùng STRING ID làm mất thông tin số bản sao trong graph; vector nhị phân cũng không đếm bản sao.
5. Độ dài node lấy từ tham chiếu; biểu diễn không giữ toàn bộ trình tự, mọi biến thể hay mức biểu hiện gene.
6. Cạnh là liên hệ tham chiếu; code không dùng combined score làm trọng số kề. Ngưỡng score 0 giữ cả cạnh độ tin cậy thấp có trong file.
7. Từ điển train hữu hạn khiến một số dấu hiệu ở mẫu khác không được mã hóa. Cần báo unseen và giữ quy tắc xử lý cố định.
8. QC assembly, split và cách xử lý graph rỗng còn cần chốt trước thực nghiệm chính. Thành công kỹ thuật không bằng đủ điều kiện nghiên cứu cuối.
9. Snapshot theo tiến độ không phải cohort đại diện. Hiệu quả bổ sung AMR chỉ được kết luận từ so sánh mô hình có kiểm soát ở bước sau.

## 17. Các câu hỏi thường gặp khi trình bày

**Vì sao cần graph khi đã có danh sách gene?** Graph cung cấp cấu trúc liên hệ giữa các protein được chọn. Vector giữ danh sách dấu hiệu. Hai cách biểu diễn có thể bổ sung nhau; có bổ sung hiệu quả hay không phải đo bằng thí nghiệm.

**Vì sao có AMRFinder rồi vẫn phải dùng BLAST?** AMRFinder nhận dạng dấu hiệu theo hệ tham chiếu của nó. BLAST ở bước mapping giúp đổi protein của mẫu sang ID STRING để tra mạng liên hệ. Hai bước có mục đích và ngưỡng riêng.

**Graph có chứa mọi gene kháng thuốc không?** Không. Nó chỉ có node từ protein đủ điều kiện mapping. Vector AMR được tạo từ calls rộng hơn nhánh graph, nhưng vẫn giới hạn trong phạm vi công cụ/database.

**5.032 protein map được mà chỉ có 5.031 node có phải lỗi đếm?** Không: có hai protein cùng một mẫu map về cùng STRING ID, được gộp thành một node theo code hiện tại.

**Không có graph rỗng có nghĩa mọi mẫu đều tốt?** Không. Graph không rỗng chỉ nói có node. Mẫu có thể còn cảnh báo assembly, ít thông tin hoặc biểu diễn quá giống các mẫu khác.

**197 cột AMR có phải 197 thuốc không?** Không. Mỗi cột là một ký hiệu AMR trong từ điển train. Cột thuốc và nhãn MIC thuộc dữ liệu/mô hình ở bước khác.

**Phần này có phải học sâu chưa?** Phép tính tensor trên GPU chưa đồng nghĩa học sâu. Phần 2 tạo đầu vào cố định; phần 3 mới huấn luyện trọng số GCN bằng dữ liệu MIC.

**Báo cáo được gì khi chương trình chưa xong?** Có thể mô tả đầy đủ phương pháp, công cụ, dòng code, cấu trúc đầu ra, kiểm tra chất lượng và kết quả snapshot. Chỉ cần gắn rõ mốc thời gian và không viết các kết quả chưa có như đã hoàn thành.

## 18. Nguồn đối chiếu

Nguồn chính của các chi tiết triển khai và số liệu là code/đầu ra trong dự án đã liên kết ở từng mục. Các tài liệu bên ngoài dùng để đối chiếu khái niệm:

- [Prokka: repository chính thức](https://github.com/tseemann/prokka) và [mã nguồn](https://github.com/tseemann/prokka/blob/master/bin/prokka): annotation và tùy chọn `--noanno`.
- [NCBI AMRFinderPlus](https://www.ncbi.nlm.nih.gov/pathogens/antimicrobial-resistance/AMRFinder/), [cách chạy](https://github.com/ncbi/amr/wiki/Running-AMRFinderPlus), [cách diễn giải](https://github.com/ncbi/amr/wiki/Interpreting-results): phạm vi công cụ, đầu vào và giới hạn genotype–phenotype.
- [BLAST glossary, NCBI](https://www.ncbi.nlm.nih.gov/books/NBK62051/): thuật ngữ căn chỉnh, bit score và E-value. Lệnh và công thức coverage trong báo cáo được kiểm chứng trực tiếp từ code dự án.
- [STRING: giải thích mạng và điểm](https://string-db.org/help/scores/): ý nghĩa liên hệ và combined score. Dự án dùng dữ liệu v12.0 trong file cục bộ; không suy rằng mọi khả năng trên website hiện tại đều có trong file này.
- [Kipf & Welling, Semi-Supervised Classification with Graph Convolutional Networks](https://arxiv.org/abs/1609.02907): cơ sở cho dạng chuẩn hóa ma trận kề của GCN.

Khi trích dẫn vào báo cáo học thuật chính thức, lưu phiên bản bài báo/công cụ và ngày truy cập thích hợp. Hướng dẫn web có thể thay đổi; metadata và cấu hình của lượt chạy mới là bằng chứng về thứ thực sự được sử dụng.
