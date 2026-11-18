> **Đổi phạm vi 11/11/2026:** đồ án chuyển từ chỉ meropenem sang **toàn bộ 20 kháng sinh**. Các chỗ “bài toán chính là MIC meropenem”, “cohort meropenem” và “danh tính kháng sinh không cần cho bài toán meropenem” trong bản này đã hết hiệu lực; xem [kế hoạch hiện hành](KE_HOACH_DO_AN.md).

> **Bản lưu để tra cứu:** Nội dung chi tiết trước khi rút gọn ngày 06/11/2026. Một số trạng thái trong bản này đã cũ; dùng [kế hoạch hiện hành](KE_HOACH_DO_AN.md) để theo dõi công việc.

# Kế hoạch đồ án theo T2-v2: dự đoán MIC meropenem trên dòng K. pneumoniae chưa gặp

> **Khóa cohort 05/11/2026:** Người nghiên cứu chốt 1.630 genome sau loại 31 mẫu theo loài và 6 mẫu 2LV/3LV; giữ các cờ assembly hiện có. Xem [biên bản](../mic_gnn/genome_processing/cohort_lock_2026-11-05.json). Các nhận xét bên dưới về QC chưa khóa mô tả trạng thái trước quyết định này; nhóm lineage và split cuối vẫn chưa khóa.

Cập nhật ngày **05/11/2026**, đối chiếu với [T2-v2.md](../T2-v2.md), code và đầu ra hiện có. Tài liệu này thay thế hướng cũ “GCN + vector AMR”; các mục tiến độ phân biệt kết quả thăm dò đã đạt với công việc còn lại.

> **Quyết định triển khai 05/11/2026:** dùng [kiến trúc M6 làm baseline graph khởi đầu](../baselines/M6.md), tái sử dụng graph/FAA/AMR/VF; baseline composition dùng thành phần amino acid và độ dài. Phiên bản thăm dò [biến thể v2](../baselines/VARIANT_FEATURES.md) thay feature node bằng event có vị trí và descriptor, không dùng ESM. Không chạy lại xử lý sinh học trong hai bước này. Pipeline v2 chưa bao phủ toàn inventory; panel porin/mask và split giữ riêng dòng chưa hoàn chỉnh. M4 cùng các mô hình khác vẫn là đối chứng cần làm khi đánh giá phương pháp.

### Tiến độ mới nhất và việc tiếp theo

- **Đã làm:** cache v2 từ 105.431 bản ghi trình tự, reference/từ điển/scaler fit trên train; mã hóa AA substitution/indel, SNV nucleotide và indel nucleotide nguyên codon khi CDS và alignment đủ điều kiện. Có node OmpK35/OmpK36 theo annotation, mask và chỉ báo thiếu đoạn đầu/cuối; trường hợp không quan sát được không bị coi là vắng mặt. Đã train CPU và GPU ba seed trên split thăm dò, chỉ báo validation cho v2; 9 kiểm thử pipeline/model đạt.
- **Kết quả GPU validation:** 164 mẫu, trong đó 13 exact; trung bình seed 42–44: NLL 0,402, MAE exact 1,920 log2 và EA exact 28,2%. Seed 44 có NLL thấp nhất (0,388). Đây là kết quả thăm dò, không chứng minh cải thiện hay khả năng tổng quát hóa sang dòng chưa gặp. Chi tiết, cấu hình và checkpoint: [VARIANT_FEATURES.md](../baselines/VARIANT_FEATURES.md) và [summary.json](../baselines/m6_variants_v2_gpu_seed42_44/summary.json).
- **Còn thiếu:** xác thực allele/family, porin và trạng thái chức năng/cắt cụt với bằng chứng nucleotide và chất lượng assembly; v2 không phát hiện frameshift, không thay variant caller từ reads. Hoàn tất QC và split giữ riêng dòng; triển khai M0–M5, các ablation và feature parity trên cùng cohort. Sau khi khóa thiết kế, đánh giá held-out theo kế hoạch. Accuracy/F1 S/R hay S/I/R cần breakpoint và quy tắc xử lý nhãn censored được xác định trước.

## 1. Đề tài và câu hỏi nghiên cứu

**Tên đề tài:** Nghiên cứu biểu diễn mạng tương tác protein có xét biến thể di truyền theo từng chủng nhằm cải thiện dự đoán MIC meropenem trên các dòng *Klebsiella pneumoniae* chưa gặp.

**Câu hỏi chính:** Khi dự đoán MIC meropenem cho một chủng thuộc dòng di truyền không xuất hiện trong train, trạng thái gene/protein của chủng kết hợp với mạng liên hệ sinh học có mang lại giá trị bổ sung so với đặc trưng gene/allele và graph có trọng số cố định không?

| Câu hỏi | Điều phải kiểm chứng | Đối chứng quyết định |
|---|---|---|
| RQ1 — Biểu diễn | Lợi ích của allele/biến thể và cách kết hợp các protein | ARG-only; gene/allele XGBoost; MLP/DeepSets cùng feature; ablation bỏ biến thể |
| RQ2 — Topology | Các cạnh sinh học hữu ích ngoài thống kê bậc node | STRING thật so với nhiều graph rewired bảo toàn degree, cùng kiến trúc và feature |
| RQ3 — Tổng quát hóa | Lợi ích còn tồn tại khi gặp dòng chưa học | Đánh giá ghép cặp trên split giữ riêng dòng MLST/core-genome; báo từng dòng và độ bất định |

RQ2 và RQ3 là trọng tâm. Cải thiện so với ARG-only chưa đủ để kết luận graph hữu ích; split chống gần trùng chưa đủ để kết luận tổng quát hóa sang dòng chưa gặp.

Luồng phương pháp: genome → trạng thái gene/allele/biến thể và protein theo isolate → node encoder → graph sinh học tham chiếu → message passing có trọng số phụ thuộc trạng thái isolate → pooling → dự đoán log₂(MIC).

## 2. Phạm vi và các quyết định cần khóa

### 2.1. Dữ liệu và phạm vi chính

- **Bài toán chính là MIC meropenem**, theo câu hỏi T2-v2. Dùng toàn bộ genome có MIC meropenem đủ điều kiện sau QC, không lấy các mẫu chạy xong trước làm cohort nghiên cứu.
- Nguồn `/media/data/biodataset/KlebsiellaPneumoniae/` có 1.667 genome, 32.313 cặp genome–thuốc và 20 thuốc. Giữ bảng MIC đã chuẩn hóa của tất cả thuốc để tái sử dụng; huấn luyện đa thuốc là mở rộng, không phải thiết kế chính.
- Trước QC, meropenem có **1.660 quan sát: 170 không mang dấu giới hạn và 1.490 có giới hạn đo**; 7 genome thiếu dòng meropenem. Đây là số liệu [giai đoạn 1](../mic_gnn/reports/bao_cao_giai_doan_1.md), chưa phải cỡ mẫu cuối.
- [Tóm tắt QC](../mic_gnn/genome_processing/species_qc_summary.json) ghi 31 genome bị loại theo loài/mức khớp và sáu mẫu `2LV/3LV` bị loại theo quyết định của người nghiên cứu; còn 1.630 genome đủ điều kiện. Không đồng nhất số genome này với số mẫu meropenem đủ điều kiện cuối.
- Một cohort độc lập không trùng isolate và một kháng sinh liên quan, chẳng hạn imipenem, là hai hướng mở rộng khi đủ dữ liệu/tài nguyên. Nếu chưa làm, ghi rõ giới hạn kết luận của một cohort meropenem.

### 2.2. Nguyên tắc phương pháp

1. Dùng một graph tham chiếu với định danh node thống nhất. Isolate khác nhau có trạng thái presence/absence/unknown và allele/biến thể khác nhau; các trạng thái này điều kiện hóa truyền tin.
2. Triển khai một kiến trúc cạnh phụ thuộc trạng thái isolate và các đối chứng bắt buộc. GCN hiện có là điểm khởi đầu kỹ thuật, chưa phải phương pháp đề xuất.
3. MLST/core-genome dùng để chia tập và phân tích; không đưa ST, mã mẫu, MIC, S/I/R hoặc Predicted MIC cũ vào feature.
4. STRING cung cấp liên hệ chức năng trực tiếp/gián tiếp. Score là độ tin cậy bằng chứng; gate học được không phải cường độ tương tác vật lý hay bằng chứng nhân quả.
5. Giữ MIC có giới hạn đo để học bằng censored likelihood; không thay cận bằng MIC chính xác. Fit mọi preprocessing học từ dữ liệu trên train; chọn cấu hình bằng validation.

## 3. Năm phần công việc

### Phần 1 — Hoàn thiện cohort và đánh giá theo dòng di truyền

> **Cập nhật tiến độ:** Đã loại 31 mẫu theo loài và sáu mẫu `2LV/3LV` theo quyết định của người nghiên cứu; còn 1.630 genome, kể cả mẫu được giữ có cờ assembly. MLST gốc chạy trên 1.636 mẫu trước khi loại sáu mẫu. Các mô tả `pending` bên dưới là trạng thái tại thời điểm lập kế hoạch. Kiểm chứng nhóm và split cuối vẫn cần thực hiện.

> **Quy tắc lineage hiện tại:** 1.577 mẫu ST chính xác và 52 mẫu `-1LV` có nhóm cho phân tích chính; mẫu `-1LV` được nhóm với ST gần nhất để tránh rò rỉ, giữ nguyên kết quả MLST gốc. Một mẫu `NA` vẫn thuộc cohort nhưng nằm ngoài phân tích chính về dòng chưa gặp. Sáu mẫu `-2LV/-3LV` đã bị loại khỏi cohort. Xem `mic_gnn/genome_processing/lineage_mlst/lineage_grouping_policy.tsv`.

**Giữ lại:** manifest/checksum, bảng MIC gốc/cận log₂, quy tắc đơn vị, thống kê assembly, QC loài và nhóm Mash thăm dò. Không cần làm lại đối chiếu nguồn/parse MIC nếu nguồn và quy tắc không đổi.

**Cần bổ sung/hoàn tất:**

1. Chốt QC assembly, eligibility và lý do giữ/loại theo genome/cặp MIC; thống kê meropenem exact/censored sau QC. Cảnh báo không tự động là quyết định loại; không loại mẫu chỉ vì MIC hiếm hay nhãn I.
2. **Định dòng đã thực hiện:** Kleborate 3.1.3, module `klebsiella_pneumo_complex__mlst`, chạy trên 1.636 mẫu sau lọc loài, trước quyết định loại sáu mẫu. MLST đối chiếu allele của 7 gene để gán ST; dùng ST làm ràng buộc chia tập để đánh giá dòng chưa gặp. Giữ kết quả gốc, trạng thái gọi và allele chưa biết; bước còn lại là kiểm chứng nhóm trên cohort đã khóa. Xem [metadata MLST](../mic_gnn/genome_processing/lineage_mlst/run_metadata.json).
3. Kiểm chứng nhóm gần trùng và cặp ranh giới. [Mash hiện có](../mic_gnn/genome_processing/mash_summary.json) là single-linkage thăm dò, nhóm lớn nhất 559 mẫu; không mặc định nhóm Mash là một dòng sinh học hoặc tách nhóm lớn tùy ý để đạt tỷ lệ split.
4. Tạo hai chế độ chia tập thành hai thí nghiệm riêng:

| Chế độ | Ràng buộc | Ý nghĩa |
|---|---|---|
| A — Chống gần trùng | Cả nhóm gần trùng cùng tập; ST có thể xuất hiện ở nhiều tập | Mốc dự đoán isolate mới trong cohort |
| B — Giữ riêng dòng, **đánh giá chính** | Toàn bộ ST/nhóm core-genome cùng tập; đồng thời giữ nhóm gần trùng cùng tập | Dự đoán dòng không xuất hiện trong train |

Với B, gộp các ràng buộc “cùng dòng” và “gần trùng” thành các thành phần không được tách. Khi ràng buộc nối nhiều ST, giữ cả thành phần cùng tập và báo mất cân bằng. ST chưa xác định không được coi mỗi mẫu là một dòng mới: dùng core-genome nếu có, hoặc để ngoài phân tích unseen-ST chính và báo riêng.

5. Tỷ lệ mục tiêu 70/10/20 nếu cấu trúc nhóm cho phép; validation của B cũng giữ riêng dòng so với train. Giữ các nhóm chứa mẫu đã dùng phát triển/pilot khỏi test. Nếu nhóm quá lớn làm split không khả thi, điều chỉnh thiết kế trước huấn luyện và công bố giới hạn, không chia nhỏ nhóm để làm đẹp tỷ lệ. Khi đủ nhóm, bổ sung ba lượt giữ riêng dòng/outer folds, với validation theo dòng trong từng lượt; một split duy nhất có giới hạn về độ nhạy theo dòng bị giữ lại.
6. Kiểm tra số dòng và exact/censored từng tập trước khi khóa. Không chọn split theo điểm mô hình trên test. Lưu danh sách mẫu/nhóm, seed, SHA-256 và báo cáo không giao dòng/nhóm gần trùng. Script chia nhóm hiện tại cần mở rộng ràng buộc dòng; đổi tên thư mục `exploratory` không tạo được split hợp lệ.

**Đầu ra:** cohort meropenem cuối; `lineage_assignments.tsv`; bảng nhóm chốt; split A/B và metadata; thống kê genome/dòng/exact/censored; kiểm tra không rò rỉ nhóm/dòng.

### Phần 2 — Đặc trưng protein có xét biến thể và biological graph prior

> **Tiến độ inventory 05/11/2026:** Đã tạo [inventory theo từng protein](../mic_gnn/protein_inventory/README.md) từ Bakta của Nguyên và mapping AMR/VF của HuyDD cho 1.630 isolate trong cohort đã khóa: 8.451.484 protein, gồm 8.316.862 protein chưa được chọn mapping, 104.202 có hit và 30.420 được chọn nhưng không có hit. Không gộp bản sao theo STRING ID; số bản ghi không đo plasmid copy number. Mỗi bản ghi có FAA, CDS, tọa độ, annotation và quality mask; các cờ assembly được giữ theo quyết định khóa cohort.
>
> Đã nối 45.473/56.453 lời gọi AMRFinder với 44.605 protein bằng đối chiếu contig và tọa độ bảo thủ; trong số lời gọi đã nối có 6.154 `ALLELEX`. Còn 10.980 lời gọi chưa nối theo quy tắc này. Provenance so sánh biến thể v2 hiện có cho 105.075 protein trong inventory, dùng reference theo STRING node hoặc porin từ train, không phải reference family đã xác nhận. Family và allele trong inventory vẫn `unresolved`; bằng chứng AMRFinder được giữ ở bảng liên kết riêng. Cần xác định family/allele và so sánh theo reference family, bổ sung mask/kiểm chứng, xử lý các lời gọi chưa nối và báo coverage trước khi coi phần này hoàn tất.

**Giữ lại:** Prokka `.faa/.ffn/.gff`, AMRFinderPlus calls, tọa độ/trạng thái chạy và mapping có provenance hợp lệ; vector AMR cho baseline ARG-only. Chỉ chạy lại mẫu lỗi, thiếu hoặc không khớp checksum/cấu hình. Graph ba feature hiện tại giữ làm baseline lịch sử; T2-v2 cần bộ đầu vào mới.

#### 2.1. Không gian node và phạm vi sinh học

- Xây panel bằng cơ sở dữ liệu và công cụ có sẵn, không yêu cầu tự lập danh sách gene bằng kiến thức chuyên gia: dùng danh mục tham chiếu có phiên bản của AMRFinderPlus cho dấu hiệu kháng thuốc, Kleborate cho carbapenemase và OmpK35/OmpK36 trong phạm vi loài được công cụ hỗ trợ; dùng annotation/STRING để tìm protein và ngữ cảnh lân cận. Danh mục tham chiếu bên ngoài được chốt độc lập với nhãn và mẫu cohort; kết quả chạy tool trên cohort là các quan sát, không tự biến thành panel ngoài cố định. Ghi nguồn, phiên bản, phạm vi loài, ID tham chiếu, các mục không map được và giới hạn bao phủ. Chốt và công bố quy tắc mở rộng STRING; công cụ không tự bảo đảm danh mục đầy đủ hay chứng minh chức năng. Không chỉ dùng hit `Type=AMR/VIRULENCE` map được như hiện tại.
- Dùng định danh gene/ortholog ổn định giữa isolate. Mapping nhiều protein vào cùng một node là khả năng của bước đối chiếu với protein tham chiếu, không có nghĩa STRING gộp nhiều locus của isolate vào một entry. Snapshot thăm dò đã có một nhóm: isolate `573.13625`, protein `GENOME_01418` và `GENOME_03366` cùng `272620.KPN_04759` theo `unique_top`; chưa kết luận đó là bản sao sinh học thực sự. Lưu từng mapping và chất lượng, đánh dấu mơ hồ; chỉ gộp theo quy tắc có công bố, không mất allele hoặc provenance. Số CDS trong assembly không phải số bản sao plasmid; không suy plasmid copy number khi thiếu bằng chứng reads/độ phủ.
- Tạo và lưu vector phụ theo isolate trong bước chuẩn bị dữ liệu, song song với graph, từ ARG/allele không biểu diễn được trên graph; giữ trạng thái unknown và provenance. Trong GNN, ghép vector phụ với biểu diễn graph sau pooling, trước prediction head. Baseline phi đồ thị nhận vector genotype từ cùng nguồn, gồm cả thông tin biểu diễn trên node và vector phụ; cùng quy tắc split/fit, không cấp thông tin di truyền riêng cho proposed model. Báo tỷ lệ unmapped và mẫu số. Vector AMR hiện có là mốc tham khảo, chưa mặc định đáp ứng hợp đồng này.
- Panel cố định từ nguồn ngoài dùng chung được giữa split. Orthogroup/từ điển/lọc feature học từ cohort phải fit trên train rồi áp quy tắc unknown cho validation/test, không học lại từ test.

#### Định danh protein theo gene family và mapping STRING

> **Kết quả membership thăm dò 06/11/2026:** Panaroo 1.8.1 chạy trên 1.142 isolate train của split thăm dò đã lọc cohort, tạo 16.106 family và gán 5.858.301/5.892.753 protein inventory train; 34.452 protein chưa có membership. Có thêm 19.009 ID Panaroo không khớp inventory, được ghi riêng và không đồng nghĩa với số protein inventory chưa gán. Family là hợp các nhóm trong toàn tập train, không phải số gene trong mỗi isolate. Xem [kết quả và giới hạn](../mic_gnn/gene_family/README.md#membership-panaroo-train-seed-42). Validation/test chưa tham gia xây pangenome và chưa được gán family; graph/GNN mới chưa nối. Khi khóa split cuối phải xây lại trên train tương ứng.

- Mỗi protein được định danh trong isolate bằng `(sample_id, protein_id)`. `family_id` là nhãn pangenome liên kết các protein giữa isolate, có phạm vi theo phiên bản pangenome và split; `string_ids` và chất lượng mapping chỉ là thuộc tính để nối với biological graph prior. Không gộp protein hoặc bản sao chỉ vì có chung family hay STRING ID.
- Với mỗi split hoặc outer fold, dùng GFF Bakta của **train** để xây pangenome, ví dụ Panaroo, rồi đối chiếu thành viên cluster với protein inventory và đóng băng membership/reference. Lưu danh sách và hash GFF, split, phiên bản và cấu hình; không dùng validation/test để xây hay cập nhật family/reference. Protein validation/test được gán bằng so khớp với reference train cố định; gán mơ hồ hoặc không đủ bằng chứng được đánh dấu tương ứng.
- Giữ mọi protein inventory, kể cả protein không thuộc membership, không map STRING, annotation không hợp lệ với Panaroo hoặc family chưa biết. Mỗi protein giữ trình tự và đặc trưng từ trình tự của chính nó, cùng mask family chưa biết; không thay tất cả protein mới bằng một vector chung. Đặc trưng thành phần amino acid hiện là encoder đơn giản và có thể trùng với chuỗi khác thứ tự; cần đánh giá encoder giàu thông tin hơn nếu nhiệm vụ đòi hỏi.
- Panaroo có thể gộp annotation, tìm lại gene hoặc loại gene không hợp lệ; các ID không đối chiếu được được lưu riêng để rà soát, không được coi là protein vắng mặt. Phép BLASTp dùng để gán family là tương đồng trình tự, không tự xác nhận orthology hoặc chức năng; công bố ngưỡng và đánh giá gán sai, paralog và gene phân mảnh.
- Đầu ra family là dữ liệu chuẩn bị, chưa mặc định thay graph pilot. Graph mới phải giữ node protein riêng, xác định quy tắc chiếu cạnh STRING khi mapping nhiều-một/một-nhiều và dùng đặc trưng trình tự cùng mask family. Tài liệu và lệnh thực hiện: [gene_family/README.md](../mic_gnn/gene_family/README.md).

#### 2.2. Trạng thái theo từng isolate

| Nhóm feature | Cách xây dựng tối thiểu | Điểm cần phân biệt |
|---|---|---|
| Trạng thái gene | Có / không phát hiện sau tìm kiếm hợp lệ / chưa xác định; quality mask | Lỗi pipeline, mapping mơ hồ hay assembly đứt không đồng nghĩa vắng gene |
| Allele/biến thể và trạng thái protein | Allele theo DB; thay thế amino acid, insertion/deletion, độ dài/coverage so với reference và dấu hiệu cắt cụt khi đủ bằng chứng; áp dụng cùng schema cho các protein, bao gồm OmpK35/OmpK36 | Phải có đường mã hóa allele chưa gặp, không chỉ one-hot allele đã biết; không suy mất chức năng chỉ từ protein ngắn, sát mép contig hoặc thiếu hit AMR |
| Mô tả trình tự | Vị trí/loại thay đổi và mô tả cố định từ protein của isolate | Độ dài protein STRING tham chiếu không thay thế protein của isolate |
| Chất lượng phát hiện | Coverage, identity, mép contig, trạng thái unresolved | Giữ mask/provenance; kiểm tra độ nhạy để tránh chủ yếu học chất lượng assembly |

AMRFinderPlus nhận dạng trong phạm vi DB; cần bổ sung bước allele/alignment và kiểm chứng trạng thái protein, bao gồm OmpK35/OmpK36, trên cohort chính; không mặc định `Element symbol` chứa mọi biến thể. Tái dùng công cụ có sẵn, không bắt buộc tự viết bộ gọi biến thể toàn genome. Suy luận frameshift/stop cần bằng chứng nucleotide và kiểm tra assembly. Protein embedding lớn là mở rộng; nếu thử, cấp cùng embedding cho baseline phi đồ thị và lưu nguồn/phiên bản.

**Kiểm chứng dữ liệu cho OmpK35/OmpK36:** Hai protein tạo kênh trên màng ngoài này được biểu diễn bằng các node trong panel và dùng cùng schema đặc trưng như các protein khác: trạng thái phát hiện, allele/biến thể, độ dài/coverage và mask chất lượng. Porin không phải nhóm đặc trưng node độc lập; việc nêu riêng OmpK35/OmpK36 ở đây là yêu cầu kiểm chứng trong bước chuẩn bị dữ liệu. Chỉ tìm thấy tên protein chưa đủ: cần biết trình tự còn nguyên hay có biến thể/cắt cụt, với bằng chứng và độ tin cậy tương ứng. Ưu tiên tận dụng kết quả công cụ hiện có nếu đã đủ thông tin; chỉ bổ sung công cụ hoặc alignment khi thiếu, không yêu cầu người làm tự tìm thủ công hay tự xây công cụ riêng. Không mặc định hai protein có trọng số cao hơn trong mô hình; giá trị bổ sung của thông tin trạng thái OmpK35/OmpK36 cần được kiểm tra bằng thí nghiệm/ablation. Không suy mất chức năng hay kháng meropenem chỉ từ một thay đổi trình tự.

**Tiến độ trạng thái gene:** `mic_gnn/gene_status/` có bước thăm dò đọc kết quả AMRFinderPlus, xuất ba trạng thái, quality mask và provenance; xem README tại đó để biết cách chạy và giới hạn. Panel hiện chỉ bao phủ `blaKPC`, `blaNDM`, `blaVIM`, `blaIMP` và allele `blaOXA-48`, chưa là panel sinh học cuối và chưa xác định trạng thái porin. `not_detected` chỉ nghĩa là không có tên tương ứng được công cụ báo trong một lượt tìm kiếm hợp lệ, không chứng minh gene vắng mặt. Cần mở rộng panel, xử lý assembly đứt và kiểm chứng quy tắc trước khi dùng làm feature nghiên cứu chính.

#### 2.3. Graph tham chiếu và hợp đồng dữ liệu

- Tạo `G_ref=(V,E,S)` từ STRING, lưu phiên bản/loài tham chiếu, evidence channels sẵn có và ngưỡng score. Chọn ngưỡng bằng căn cứ ngoài hoặc train/validation rồi khóa trước test; không mặc định ngưỡng 0 hiện tại là lựa chọn cuối.
- Lưu cạnh thưa, score chuẩn hóa, node IDs và `X_i` theo cùng thứ tự node cho các isolate. Chốt quy tắc copy, node cô lập, mapping mơ hồ và unknown. Gene vắng mặt được mask khỏi truyền tin/pooling; unknown có trạng thái riêng.
- Feature chính chứa genotype/protein isolate. Degree và điểm STRING trung bình là thông tin topology, không trộn sẵn vào genotype khi kiểm tra vai trò cạnh; nếu thử thì làm ablation riêng, tính lại cho graph rewired.
- Trường hợp không có node dùng được cần biểu diễn rỗng/missing thống nhất trên cùng cohort cho mọi đối chứng. Không loại âm thầm mẫu khó chỉ ở GNN. Tập mapping chất lượng cao chỉ là phân tích phụ, với cùng danh sách mẫu giữa các mô hình.

**Đầu ra:** panel node; bảng gene/allele/variant và mask; `G_ref` với score; `X_i`; vector phi đồ thị cùng thông tin; báo cáo coverage, porin, unknown/unmapped và QC theo split/dòng. Trước toàn cohort, kiểm tra trên pilot rằng allele/porin khác nhau thực sự tạo feature khác nhau.

#### 2.4. Danh mục đặc trưng đầu vào: node, cạnh và toàn mẫu

**Bổ sung ngày 05/11/2026.** Đây là danh mục các lựa chọn từ bản gợi ý, không phải yêu cầu dùng tất cả và không có nghĩa tất cả đã triển khai. Bộ chính vẫn theo mục 2.1–2.3; các nhóm mở rộng chỉ giữ khi thí nghiệm thêm/bớt từng nhóm cho thấy có ích trên validation. Quyết định baseline kế thừa ngày 05/11 ở đầu tài liệu vẫn được giữ nguyên, không chạy lại xử lý sinh học chỉ để hoàn thành danh mục này.

**Vị trí trong pipeline:** genome → QC/Prokka và nhận diện gene → đối chiếu protein/gọi allele, biến thể → tạo vector node và mask → ghép cạnh/thuộc tính cạnh → GNN → pooling (tổng hợp các node thành vector của mẫu) → ghép vector phụ của toàn mẫu → đầu dự đoán MIC.

- **Node:** hồ sơ của một gene/protein ở một mẫu; đặc trưng đưa vào node encoder trước truyền tin. ID protein có thể lưu riêng rồi tra embedding và ghép tại encoder.
- **Cạnh:** thông tin về quan hệ giữa hai node; dùng trong xử lý cạnh, gate hoặc trọng số truyền tin. Có cạnh và có thuộc tính cạnh là hai việc khác nhau; phải ghi rõ mô hình thực sự đọc cột nào.
- **Toàn mẫu:** vector mô tả isolate, ghép sau pooling và trước đầu dự đoán; không tự lặp vector này lên mọi node.
- **Mask:** đi kèm dữ liệu để phân biệt quan sát hợp lệ, không phát hiện và chưa xác định; có thể vừa được encoder đọc vừa điều khiển truyền tin/pooling theo quy tắc đã chốt. Không dùng số 0 thay cho mọi kiểu thiếu dữ liệu.

Các cách mã hóa dưới đây là lựa chọn thiết kế; kích thước cuối, chuẩn hóa, quy tắc thiếu dữ liệu và nguồn/phiên bản phải được khóa trong schema trước đánh giá test. “Chưa chốt” nghĩa là chưa được đặc tả thành đầu vào chính, không khẳng định chưa có bất kỳ file nguồn nào.

##### 2.4.1. Đặc trưng gắn vào node

Tất cả các hàng này được chuẩn bị trước huấn luyện và đưa vào node encoder, trừ embedding ID được học trên train và encoder trình tự theo vị trí cần kiến trúc bổ sung.

| Đặc trưng và ý nghĩa dễ hiểu | Nguồn/bước tạo | Cách biểu diễn dự kiến | Trạng thái và mức ưu tiên |
|---|---|---|---|
| Danh tính gene/protein: node này là protein nào | Panel tham chiếu, mapping/ortholog | ID tra embedding hoặc one-hot; ID không phải số đo lớn/nhỏ; có unknown | Bộ chính; baseline M6 kế thừa dùng embedding ID 8 chiều |
| Trạng thái gene: có, không phát hiện, chưa xác định | Tìm gene hợp lệ và kiểm tra QC | One-hot ba trạng thái và mask; không phát hiện chưa chứng minh vắng sinh học | Bộ chính; mới có panel thăm dò, baseline kế thừa chưa có mask sinh học đầy đủ |
| Allele: phiên bản trình tự của gene | Công cụ gọi allele/DB có phiên bản | ID/embedding hoặc one-hot có unknown, đi cùng mô tả trình tự cho allele chưa gặp | Bộ chính; chưa hoàn chỉnh toàn cohort |
| Độ giống tham chiếu và số thay thế amino acid | Căn chỉnh protein mẫu với tham chiếu tương ứng | Identity 0–1; số thay thế và/hoặc tỷ lệ theo vùng căn chỉnh; lưu phạm vi đối chiếu | Bộ chính về biến thể; kết quả mapping không tự thay thế bộ gọi biến thể |
| Vị trí và loại thay thế amino acid | Căn chỉnh theo hệ tọa độ tham chiếu | Amino acid gốc/mới; vị trí chuẩn hóa hoặc vector theo vị trí/domain, kèm mask vùng quan sát | Bộ chính về biến thể; cần khóa schema, chưa mã hóa tường minh trong baseline kế thừa |
| Chèn/xóa (indel) | Căn chỉnh protein; DNA khi cần xác minh | Số lượng, độ dài, vị trí chèn/xóa; mask bằng chứng | Bộ chính; chưa hoàn chỉnh |
| Biến thể đồng nghĩa/không đồng nghĩa, frameshift/stop | Đối chiếu DNA vùng mã hóa và khung đọc | Loại biến thể, vị trí, số lượng và cờ bằng chứng | Không đồng nghĩa có thể thể hiện qua thay đổi protein; mở rộng nucleotide khi đủ dữ liệu. Không suy biến thể đồng nghĩa từ protein |
| Độ dài protein của mẫu, coverage và trạng thái cắt cụt | `.faa`, căn chỉnh và kiểm tra DNA/assembly | Số amino acid, tỷ lệ độ dài; coverage tham chiếu và query tách riêng; cắt cụt có/không thấy dấu hiệu/unknown | Bộ chính; protein ngắn hoặc coverage thấp chưa đủ kết luận mất chức năng |
| Chất lượng phát hiện/mapping | Kết quả tìm gene, căn chỉnh, `.gff` và QC | Coverage, identity, khoảng cách tới mép contig, cờ partial/mơ hồ và quality mask | Bộ chính; kiểm tra độ nhạy khi bỏ nhóm chất lượng để tránh học lỗi assembly |
| ESM-2 mean pooling: vector tóm tắt chuỗi protein | ESM-2 trên protein mẫu; trung bình vector các amino acid hợp lệ, bỏ padding/token đặc biệt | Vector cố định; lưu checkpoint, layer, pooling và cách gộp nhiều protein vào node | Có thí nghiệm kế thừa ESM-2 t6 8M, 320 chiều; composition và v2 hiện tại không dùng ESM; cần kiểm tra provenance/pooling khi so sánh |
| CLS/sequence representation hoặc max pooling | Cùng mô hình trình tự, nếu checkpoint hỗ trợ | Vector token đại diện hoặc giá trị lớn nhất theo từng chiều | Mở rộng để so sánh với mean pooling; chưa chốt |
| Embedding từng amino acid | Mô hình trình tự | Ma trận chiều dài chuỗi × số chiều; cần encoder theo vị trí rồi tổng hợp thành node | Mở rộng tốn bộ nhớ; không ghép trực tiếp vào vector node cố định |
| Chênh lệch embedding allele–tham chiếu | Embedding hai chuỗi, cùng quy trình | Vector hiệu ở mức protein; nếu so theo vị trí phải căn chỉnh và mask đúng | Mở rộng; không thay thế biến thể tường minh |
| Thành phần amino acid | Đếm từ `.faa` | Vector tỷ lệ 20 amino acid | Bổ sung đơn giản nên thử sau bộ chính; chưa chốt |
| Thành phần dipeptide/tripeptide: các đoạn 2/3 amino acid | Đếm các đoạn ngắn từ `.faa` | Vector tần suất, có thể rất nhiều chiều; lọc/giảm chiều chỉ fit train | Mở rộng sau thành phần 20 amino acid |
| Tính chất hóa lý: điện tích, độ kỵ nước, pI, aromaticity | Tính từ chuỗi protein bằng công cụ ghim phiên bản | Các số liên tục được chuẩn hóa trên train | Mở rộng; chưa chốt |
| Họ protein/orthogroup | DB ngoài hoặc clustering protein | ID/embedding hoặc multi-hot; từ điển học từ cohort chỉ fit train | Định danh ổn định đã có trong kế hoạch; mã hóa họ protein riêng là mở rộng |
| Domain và tổ chức domain | Annotation domain | Multi-hot domain; số lượng, vị trí và thứ tự domain | Mở rộng chức năng; chưa chốt |
| Chức năng, enzyme class, pathway | Annotation có nguồn/phiên bản | Multi-hot/embedding các nhãn; có unknown và cờ chất lượng | Mở rộng; annotation thiếu không coi là không có chức năng |
| Vị trí trong tế bào, đoạn xuyên màng, signal peptide | Công cụ dự đoán trên chuỗi | Nhãn/xác suất, số đoạn xuyên màng, vị trí tín hiệu và mask | Mở rộng; phân biệt dự đoán với quan sát thực nghiệm |
| Cấu trúc protein, vị trí hoạt động/motif | Dữ liệu cấu trúc hoặc mô hình dự đoán, annotation motif | Embedding cấu trúc, cờ motif/active-site và độ tin cậy | Mở rộng tốn tài nguyên; chưa chốt |
| Độ bảo tồn và điểm dự đoán ảnh hưởng đột biến | Căn chỉnh nhiều chuỗi/mô hình tác động biến thể | Điểm theo vị trí hoặc thống kê tổng hợp, kèm nguồn và mask | Mở rộng; điểm tác động chức năng không đồng nghĩa tác động MIC |
| Số bản sao gene/locus | Mapping từng locus và kiểm tra assembly; reads/độ phủ nếu cần | Số locus có bằng chứng và trạng thái unknown | Quy tắc copy đã được yêu cầu; feature đếm riêng chưa chốt. Không suy số bản sao plasmid từ số CDS |
| Vị trí gene và chiều gene | `.gff` của mẫu | Tọa độ cục bộ trên contig, strand và mask; không coi tọa độ contig khác nhau là cùng hệ quy chiếu | Mở rộng bối cảnh; thường dùng tạo đặc trưng cạnh hơn là đưa tọa độ thô vào node |
| Các gene lân cận, operon | `.gff`, mapping gene family, công cụ dự đoán operon | Vector họ gene hai bên, membership/embedding operon và cờ tin cậy | Mở rộng; thứ tự gene gần nhau chưa chứng minh cùng operon |
| Plasmid/chromosome và yếu tố di động | Công cụ phân loại replicon, integron/transposon/insertion sequence | Nhãn/multi-hot, khoảng cách đến yếu tố và unknown | Mở rộng khi đủ bằng chứng; không mặc định mọi contig là chromosome |
| Promoter/vùng điều hòa | DNA quanh gene và quy tắc hướng/ranh giới | Motif hoặc embedding vùng điều hòa, khoảng cách và mask | Mở rộng ngoài vùng mã hóa; chưa chốt |
| GC và cách dùng codon | `.ffn`/DNA vùng mã hóa | Tỷ lệ GC, vector tần suất codon | Mở rộng; cần DNA, không tính codon usage từ protein |
| Annotation AMR/VF, cơ chế kháng và đột biến đã biết | AMRFinderPlus/VFDB hoặc nguồn đã khóa | Multi-hot/embedding cơ chế, family/allele, confidence nếu nguồn cung cấp | AMR đã là nguồn của thiết kế; gắn nhãn vào node là lựa chọn riêng. Baseline hiện ghép AMR/VF ở cấp toàn mẫu |
| Biểu hiện gene, lượng protein, đáp ứng stress/có thuốc | RNA-seq/proteomics phù hợp từng mẫu và điều kiện | Giá trị chuẩn hóa, chênh lệch điều kiện và mask | Chỉ mở rộng khi có dữ liệu đo phù hợp; không tự suy thành số đo từ genome |
| Degree, điểm STRING trung bình, chiều dài tham chiếu | Graph đang xét và STRING info | Ba số như graph lịch sử | Chỉ baseline lịch sử/ablation riêng; degree và mean score phải tính lại khi rewired, chiều dài tham chiếu không thay độ dài protein mẫu |

Gene presence/absence ở cấp họ gene có thể biểu diễn bằng trạng thái node nếu dùng panel cố định; vector presence/absence toàn bộ họ gene thuộc cấp toàn mẫu ở mục 2.4.3. Không cần sao chép nguyên vector toàn genome lên từng node. OmpK35/OmpK36 là các protein cần kiểm chứng, không phải loại feature mới.

##### 2.4.2. Đặc trưng gắn vào cạnh và các lựa chọn tạo cạnh

Một số hàng dưới đây vừa có thể dùng chọn cặp node để nối, vừa tạo thuộc tính cho cạnh đó. Nếu thêm loại cạnh mới thì đây là thay đổi topology, cần thí nghiệm riêng; không tự ghép mọi loại vào graph STRING chính.

| Đặc trưng và ý nghĩa dễ hiểu | Nguồn/bước tạo | Cách biểu diễn và vị trí trong model | Trạng thái và mức ưu tiên |
|---|---|---|---|
| STRING combined score: độ tin cậy tổng hợp của liên hệ chức năng | File STRING links | Chia 1.000 nếu nguồn dùng thang 0–1.000; dùng trong gate/trọng số truyền tin | Bộ chính; baseline kế thừa dùng score chuẩn hóa |
| Điểm từng kênh STRING: neighborhood, fusion, co-occurrence, co-expression, experiments, databases, text mining | File STRING có các cột bằng chứng | Vector điểm chuẩn hóa đưa vào edge encoder/gate; lưu đúng tên và thứ tự cột | Kế hoạch yêu cầu lưu; baseline M6 kế thừa mô tả đầu vào STRING 8 kênh, cần đọc schema nguồn để biết từng cột, không mặc định là 8 nguồn độc lập |
| Bằng chứng trực tiếp/chuyển từ loài khác; số lượng/đa dạng kênh hỗ trợ | File nguồn có hỗ trợ provenance và điểm từng kênh | Cờ categorical hoặc số kênh có hỗ trợ theo quy tắc đã chốt | Mở rộng khi nguồn phân biệt được; không tự gán bằng chứng trực tiếp |
| Sequence identity và coverage giữa hai protein | Căn chỉnh cặp protein | Identity, coverage hai chiều 0–1; đưa vào cạnh tương đồng | Mở rộng graph tương đồng; khác với identity/coverage node–tham chiếu ở mục 2.4.1 |
| Alignment score, E-value, tỷ lệ độ dài | Căn chỉnh cặp protein | Score, E-value biến đổi log có floor, tỷ lệ độ dài | Mở rộng cạnh tương đồng; khóa chuẩn hóa trên train |
| Cosine similarity, khoảng cách Euclidean của ESM-2 | Embedding protein | Số liên tục; có thể dùng chọn cạnh và làm thuộc tính cạnh | Mở rộng graph tương đồng; không gọi là tương tác vật lý |
| Thứ hạng k-nearest neighbors và chọn nhau hai chiều | Tìm hàng xóm trên embedding | Rank chuẩn hóa, cờ reciprocal; khóa k và quy tắc đối xứng | Mở rộng; xác định rõ tìm hàng xóm trong từng graph hay trên tập tham chiếu |
| Mức giống domain | Annotation domain hai protein | Điểm giống nhau theo quy tắc công bố | Mở rộng cạnh tương đồng |
| Nằm cạnh nhau và khoảng cách gene | `.gff`, hai gene cùng contig/replicon đã xác định | Cờ adjacency; khoảng cách bp hoặc số gene xen giữa, có thể log/chuẩn hóa | Mở rộng graph bối cảnh; không tính khoảng cách xuyên hai contig chưa nối được |
| Cùng/ngược chiều, cùng operon, cùng plasmid/replicon | `.gff` và annotation có bằng chứng | Cờ/nhãn quan hệ và unknown đưa vào cạnh bối cảnh | Mở rộng; contig và plasmid không đồng nghĩa |
| Bảo tồn thứ tự gene giữa các mẫu | So sánh neighborhood đã đối chiếu | Điểm bảo tồn thứ tự và mức bao phủ | Mở rộng; mọi thống kê học từ cohort chỉ fit train |
| Đồng xuất hiện/đồng mất, tương quan allele, mutual information | Ma trận gene/allele của các mẫu train | Điểm quan hệ và quy tắc chọn cạnh khóa trước test | Mở rộng; kiểm soát lineage/plasmid chung, không dùng nhãn hoặc thống kê test |
| Loại liên hệ: vật lý/chức năng, cùng phức hợp/pathway, bảo tồn liên loài | Nguồn annotation/PPI có phân biệt loại bằng chứng | One-hot/multi-hot/embedding loại cạnh, confidence và provenance | Mở rộng; STRING chức năng không tự chứng minh tương tác vật lý |
| Hướng điều hòa và dấu tác động dương/âm | Nguồn điều hòa có bằng chứng | Cạnh có hướng, nhãn dấu và unknown | Chỉ khi có nguồn hỗ trợ; không suy hướng/dấu từ combined score |
| Tương tác dự đoán từ cấu trúc protein | Mô hình cấu trúc cặp protein có kiểm chứng | Confidence và thuộc tính dự đoán của cạnh | Mở rộng tốn tài nguyên; không đồng nhất với tương tác đã đo |

STRING score biểu thị độ tin cậy của liên hệ, không phải mức gây kháng hoặc cường độ tương tác vật lý. Kênh STRING neighborhood là bằng chứng do STRING cung cấp; khác với khoảng cách gene tính trực tiếp trên genome của mẫu.

**Không xếp vào feature đầu vào chuẩn bị sẵn:** gate/attention coefficient, similarity tính lại từ hidden states và neural edge encoder đều là đại lượng/cơ chế học trong model. Embedding loại cạnh là tham số học từ nhãn loại cạnh đầu vào. Nếu thử các cơ chế này, mô tả ở phần kiến trúc và so sánh riêng; không ghi là bằng chứng sinh học đo được. Gate hiện có ở mục 3.1 không phải một hàng feature mới.

##### 2.4.3. Đặc trưng cấp toàn mẫu và thông tin tại đầu dự đoán

| Đặc trưng | Nguồn/bước tạo | Biểu diễn và vị trí trong model | Trạng thái và mức ưu tiên |
|---|---|---|---|
| Vector gene/allele/variant phụ, gồm thông tin không map được | Calls và bảng genotype cùng nguồn với node | Multi-hot/số liên tục và mask; ghép sau pooling, trước MIC head | Bộ chính theo mục 2.1; vector AMR cũ chưa tự đáp ứng đủ hợp đồng này |
| Presence AMR và VF | AMRFinderPlus/VFDB kế thừa | Vector theo từ điển train, ghép sau pooling | Baseline M6 ngày 05/11 đã chọn dùng; chưa thay được mask sinh học đầy đủ |
| Presence/absence họ gene toàn genome | Pan-genome/orthogroup | Vector theo họ gene và unknown; ghép sau pooling | Mở rộng; có thể dùng cho baseline phi graph, từ điển/lọc fit train |
| Tỷ lệ core/accessory; số protein theo chức năng | Ma trận họ gene/annotation | Các số tỷ lệ/đếm, ghép sau pooling | Mở rộng; định nghĩa core/accessory học từ cohort phải fit train |
| Kích thước genome, số contig/CDS, GC và thống kê assembly | FASTA, Prokka, QC | Vector thống kê, ghép sau pooling nếu thực sự thử | Trước hết dùng QC/phân tích; chưa đưa mặc định vào head vì có thể học chất lượng assembly |
| Thống kê plasmid/replicon | Phân tích replicon có bằng chứng | Nhãn/đếm và unknown, ghép sau pooling | Mở rộng; không khẳng định số plasmid đầy đủ từ assembly phân mảnh |
| Tóm tắt toàn proteome | Embedding các protein của mẫu | Vector tổng hợp, ghép sau pooling hoặc làm baseline không cạnh | Mở rộng; cấp cùng thông tin cho các đối chứng phù hợp |
| Danh tính kháng sinh | Metadata thuốc | One-hot/embedding ghép tại MIC head | Không cần cho bài toán meropenem; chỉ thêm khi mở rộng đa thuốc cho mọi đối chứng |
| Lineage/ST/core-genome và mã isolate | Định dòng/manifest | Dùng chia tập, truy vết, phân tích sai số; không đưa vào node/cạnh/head | Loại khỏi feature dự đoán theo nguyên tắc kế hoạch |

Vector do **pooling GNN** tạo ra là biểu diễn học được của graph, không phải feature genome chuẩn bị sẵn. MIC, cận đo, S/I/R và dự đoán MIC cũ là nhãn/metadata đánh giá, không phải đầu vào. K-mer toàn genome thuộc baseline phi graph nếu thử, không tự coi là node/edge feature.

##### 2.4.4. Thứ tự triển khai và hợp đồng lưu trữ

1. **Baseline đã chạy:** composition dùng ID protein, STRING channels và AMR/VF theo [M6.md](../baselines/M6.md); biến thể v2 bổ sung event và porin theo [VARIANT_FEATURES.md](../baselines/VARIANT_FEATURES.md). Hai cấu hình này không dùng ESM.
2. **Bộ chính đầy đủ:** hoàn thiện panel, trạng thái gene/mask, allele/biến thể, độ dài protein mẫu, coverage và bằng chứng cắt cụt; kiểm chứng OmpK35/OmpK36 và vector phụ. Áp dụng split/preprocessing như mục 1–3.
3. **So sánh đặc trưng:** dùng composition đã chạy làm mốc; thử thêm tính chất hóa lý/domain nếu có dữ liệu đáng tin. Nếu so sánh ESM-2, dùng cùng cohort/split và đối chứng, kiểm tra provenance và không quy khác biệt do đồng thời đổi nhiều thành phần.
4. **Mở rộng cạnh:** so combined score với từng kênh bằng chứng trên cùng topology; graph tương đồng và graph bối cảnh là thí nghiệm topology riêng sau các đối chứng bắt buộc. Không thay đồng thời node features và topology rồi quy toàn bộ cải thiện cho cạnh.
5. **Nhóm tốn tài nguyên/thiếu dữ liệu:** cấu trúc, per-residue, điều hòa, biểu hiện và proteomics chỉ làm khi đủ nguồn và thời gian. Nếu muốn kiểm tra giảm phụ thuộc DB AMR, cần nhánh không dùng annotation AMR với phạm vi/panel được mô tả rõ; chỉ thêm ESM-2 không khiến thiết kế hiện tại độc lập DB AMR.

Mỗi cấu hình lưu bảng schema gồm: **tên cột → node/cạnh/toàn mẫu/mask → ý nghĩa và đơn vị → nguồn/phiên bản → bước tạo → cách mã hóa/số chiều → quy tắc unknown → vị trí model sử dụng → trạng thái có sẵn/cần tạo → bắt buộc/mở rộng**. Với cạnh lưu riêng tên/loại quan hệ và thứ tự các kênh; với node lưu quy tắc gộp locus/allele. Tách provenance dùng truy vết khỏi các cột thực sự được model đọc. Kiểm tra schema trên dữ liệu đầu vào thực tế, không chỉ dựa vào tên file.

Mọi scaler, từ điển, giảm chiều, thống kê đồng xuất hiện và bước chọn feature học từ dữ liệu phải fit trên train; validation chọn nhóm feature, test chỉ đánh giá sau khi khóa. Khi thêm nhóm thông tin vào GNN phải cấp cùng nguồn thông tin cho các baseline phi graph theo mục 3.3. Không dùng MIC test để chọn node, tạo cạnh hoặc chọn feature.

### Phần 3 — Phương pháp đề xuất và các đối chứng

#### 3.1. Kiến trúc có cạnh phụ thuộc trạng thái isolate

Node encoder tạo `h_v^(i,0)=Encoder(x_v^(i), id_v)` từ feature protein `v` trong isolate `i`. `id_v` là định danh protein trong panel, không phải ID isolate hay lineage; embedding học được chỉ học trên train.

Với cạnh tham chiếu `(u,v)`, thử cơ chế:

```text
alpha_uv^(i,l) = sigmoid(MLP_gate([h_u^(i,l), h_v^(i,l), s_uv]))
w_uv^(i,l)     = s_uv * alpha_uv^(i,l) * active_u^(i) * active_v^(i)
h_v^(i,l+1)    = Update(h_v^(i,l), Aggregate_u(w_uv^(i,l) * Message(h_u^(i,l))))
z_i           = MaskedPooling({h_v^(i,L)})
(mu_i,sigma_i)= MICHead(concat(z_i, shared_genotype_vector_i))
```

`s_uv` là confidence score đã chuẩn hóa; mask theo Phần 2, không tự đổi unknown thành absent. Lưu cách chuẩn hóa trọng số, self-loop/residual và số lớp. Nếu diễn giải gate trên cạnh vô hướng, dùng hàm đối xứng theo hai đầu node; nếu truyền tin có hướng thì ghi rõ.

Head trả `mu,sigma` cho Normal trên log₂(MIC), với scale dương và scale floor đã khóa. `2**mu` là dự đoán điểm MIC theo trung vị dưới giả định log-normal. Bài toán meropenem không cần drug ID; nếu mở rộng đa thuốc, mọi đối chứng nhận cùng thông tin thuốc.

Ba thành phần cần kiểm chứng riêng là **biến thể trong node, cạnh sinh học và gate theo isolate**. Gate gần với attention/message passing đã có; công thức tự nó chưa chứng minh tính mới.

#### 3.2. Ma trận mô hình bắt buộc

| Mã | Mô hình | Đầu vào/cách xử lý | Vai trò |
|---|---|---|---|
| M0 | Phân phối MIC không dùng genome | Học `mu,sigma` từ train bằng cùng censored likelihood | Mốc khi nhiều nhãn chỉ là cận |
| M1 | XGBoost + ARG | Presence/absence dấu hiệu AMR | Baseline gene kháng thuốc đơn giản |
| M2 | XGBoost + gene/allele/variant | Vector hóa `X_i`, mask và vector phụ | Baseline phi đồ thị mạnh, cùng thông tin genotype |
| M3 | MLP/DeepSets không cạnh | Cùng `X_i`, node IDs, mask và vector phụ | Tách giá trị cạnh khỏi encoder/pooling |
| M4 | GCN/MPNN với STRING cố định | Cùng feature/cạnh/score; trọng số không phụ thuộc isolate ngoài mask presence | Tách giá trị gate khỏi graph tĩnh |
| M5 | MPNN có gate, graph rewired | Giống M6, thay cạnh bằng graph ngẫu nhiên bảo toàn degree | Kiểm tra topology sinh học |
| M6 | MPNN có gate, STRING thật | Kiến trúc 3.1 với feature variant-aware | Phương pháp đề xuất |

Đối chứng trực tiếp cho gate dùng backbone, encoder, pooling và head giống M6, chỉ thay gate bằng trọng số cố định. GCN cũ ba feature có thể báo thêm, nhưng không thay được M4 có cùng nguồn feature.

Thêm hai ablation tối thiểu: **M6 bỏ allele/biến thể**, giữ presence/mask và feature còn lại; **gate chỉ phụ thuộc cạnh tham chiếu**, dùng MLP tương ứng để kiểm tra lợi ích tăng tham số mà không điều kiện hóa isolate. Đối chiếu ablation biến thể trên mô hình phi đồ thị khi kết luận về genotype. Hoàn thành các đối chứng này trước khi thử thêm họ GNN.

#### 3.3. Feature parity và loss

- M2–M6 tiếp cận cùng thông tin genotype/protein/mask/vector phụ: flatten theo panel cho XGBoost/MLP, hoặc set encoder cho DeepSets. Không cho M6 sequence/embedding trong khi baseline chỉ có binary ARG. M1 cố ý ít thông tin hơn, chỉ đo mức cải thiện từ bổ sung genotype.
- Giữ cùng cohort, đích, split, quy tắc unknown và ngân sách tuning. Báo số tham số/thời gian; đối chứng gate dùng backbone tương ứng. Topology là biến thực nghiệm, không cấp riêng feature sinh học cho một bên.
- Với Normal trên log₂(MIC): exact dùng mật độ, cận trên/dưới dùng CDF/survival, khoảng dùng chênh CDF ổn định số. Tái dùng `mic_gnn/graph_model/mic_loss.py` sau kiểm tra schema và gradient. Không tạo pseudo-label từ cận để huấn luyện riêng baseline.
- XGBoost cần objective có xét censoring: chẳng hạn tối ưu `mu` bằng censored Normal NLL với một scale dương chung giữa các mẫu, ước lượng trên train. Lưu cách học scale và kiểm tra gradient; hồi quy bình phương mặc định không giải quyết censoring. Neural head có thể dự đoán scale theo mẫu; báo khác biệt và thêm đối chứng scale cố định chung để tách ảnh hưởng biểu diễn khỏi độ linh hoạt của head khi so NLL.

**Đầu ra:** code/config M0–M6 và ablation; dự đoán validation; bảng parity/tham số/ngân sách; checkpoint kèm preprocessing, schema node và graph. Kiểm tra không có feature nhãn/lineage/ID isolate, allele khác tạo feature tương ứng khác, và gate có thể thay đổi theo trạng thái node.

### Phần 4 — Thực nghiệm và trả lời RQ

#### 4.1. Trình tự và ngân sách

1. Kiểm tra pipeline/mask/loss/gradient trên pilot; pilot phục vụ phát triển.
2. Khóa cohort, split B, feature schema, metric và các cặp so sánh chính trước khi chấm test. Chọn cấu hình/checkpoint bằng validation giữ riêng dòng. Split A là tham khảo, không thay kết quả RQ3.
3. Mỗi mô hình stochastic chạy seed 42, 43, 44; báo từng seed và mean ± SD. Ngân sách ban đầu tối đa **10 cấu hình mỗi họ mô hình**, cùng giới hạn tài nguyên/thời gian được ghi lại; chọn bằng validation NLL. Nếu chạy outer folds, mọi chọn cấu hình nằm trong train/validation của từng fold.
4. M5 dùng **ít nhất 5 graph rewired độc lập**, mỗi graph chạy cùng các seed huấn luyện. Đổi cạnh bảo toàn degree trên cùng panel, cấm self-edge/cạnh trùng; lưu seed, số swap, mức thay đổi cạnh và kiểm tra degree. Với isolate mask, báo degree hiệu dụng sau mask: bảo toàn degree của prior không đảm bảo bảo toàn degree mọi graph con.
5. Với graph có score, cố định cách gán lại score và bảo toàn phân bố score toàn graph; không tuyên bố bảo toàn weighted degree. Thêm so sánh thật/rewired không trọng số nếu cần tách score khỏi topology. Không mang feature topology tính từ graph thật sang graph rewired.

#### 4.2. Chỉ số và giới hạn nhãn

T2-v2 ưu tiên MAE log₂ và essential agreement (EA). Do gần 90% quan sát meropenem trước QC là censored, **báo đồng thời sai số trên exact và NLL toàn tập**, không tạo MAE giả cho toàn cohort.

| Phạm vi | Chỉ số | Cách diễn giải |
|---|---|---|
| MIC không mang dấu | MAE log₂, EA (`abs(mu-y) <= 1`); RMSE/bias; số mẫu/dòng | Chỉ số chính về dự đoán điểm trên phần có giá trị được báo, không đại diện chắc chắn phần censored |
| Toàn bộ exact + censored | NLL cùng schema/đơn vị, tách loại quan sát | Chỉ số chính bổ sung toàn cohort; dùng chọn checkpoint trên validation |
| Riêng censored | NLL, tỷ lệ phù hợp cận và khoảng cách vi phạm cận | Phù hợp cận không chứng minh gần MIC thật; không gọi là EA |
| Theo dòng | MAE/EA khi có exact; NLL; số mẫu/loại quan sát | Báo trung bình theo isolate và macro theo dòng đủ điều kiện; liệt kê dòng không tính được metric |
| S/I/R phụ | Categorical agreement, VME/ME và mẫu số; lớp I/chưa xác định riêng | Chỉ tính khi nhãn tham chiếu được xác định và breakpoint phù hợp |

Trước khi tính S/I/R, chọn và lưu nguồn/phiên bản breakpoint, loài, thuốc và điều kiện áp dụng từ tài liệu chính thức. VME là dự đoán S trong số mẫu tham chiếu R; ME là dự đoán R trong số mẫu tham chiếu S. Không gộp I tùy ý. Với MIC dạng khoảng, chỉ gán lớp khi cả khoảng thuộc một lớp; báo tỷ lệ không gán được, không dùng bước này lọc train MIC.

Nếu test có ít exact hoặc ít dòng độc lập, báo cỡ mẫu và khoảng bất định rộng/không ước lượng được. Có thể bổ sung outer folds định trước hoặc cohort độc lập; không thay cận thành điểm để tăng số mẫu MAE. Chọn mô hình bằng NLL được nêu rõ vì mục tiêu học sử dụng cả dữ liệu censored; MAE/EA vẫn là bằng chứng riêng bắt buộc của T2-v2.

#### 4.3. So sánh ghép cặp và kết luận

- Cặp chính: M6–M2/M3 cho RQ1; M6–M4 và ablation cho gate; M6–M5 cho RQ2; tất cả trên B và đối chiếu A cho RQ3. Chốt cặp chính trước khi xem test.
- Tính chênh lệch metric trên **cùng mẫu test**, bootstrap theo dòng/thành phần độc lập dùng chia tập, giữ mọi isolate cùng nhóm đi cùng nhau; báo khoảng tin cậy 95% khi đủ nhóm. Nếu có outer folds, dùng dự đoán held-out và giữ cấu trúc nhóm khi tổng hợp. Seed huấn luyện và rewiring là nguồn biến thiên riêng, không coi lượt chạy là isolate độc lập để tăng cỡ mẫu.
- Báo độ lớn cải thiện, độ bất định và phân bố exact/censored, không chỉ một điểm trung bình/p-value. RQ2 phải so phân bố nhiều graph rewired, không chọn graph ngẫu nhiên kém nhất.
- Xuất bảng M0–M6 theo split, bảng ablation, bảng từng dòng/cơ chế đủ dữ liệu, predicted–observed trên exact và lỗi theo censoring/porin/carbapenemase/mapping.
- Phân tích nhóm cùng gene nhưng khác allele/porin nếu đủ mẫu. Gate/feature importance hỗ trợ diễn giải, không tự chứng minh tương tác vật lý, phối hợp nhân quả hay cơ chế mới.

**Tiêu chí trả lời:** M6 hơn ARG-only nhưng không hơn M2/M3 chưa chứng minh giá trị graph. Không hơn rewired chưa chứng minh topology sinh học hữu ích. Lợi ích chỉ ở A chưa chứng minh cải thiện trên dòng chưa gặp. Kết quả âm hoặc chưa đủ độ chắc chắn phải được báo đầy đủ.

### Phần 5 — Đóng gói, tái lập và báo cáo

- CLI nhận genome mới → QC/annotation/allele/porin theo cấu hình khóa → `X_i`/mask/graph prior → MIC meropenem. Không fit lại scaler/từ điển. Xuất log₂(MIC), MIC mg/L và trạng thái QC/unknown; khoảng dự đoán chỉ xuất khi đã nêu giả định và kiểm tra hiệu chỉnh bằng validation.
- Nạp checkpoint và chạy từ genome trên một mẫu held-out, đối chiếu với pipeline đánh giá; không dùng bước kiểm tra sau khi mở test để tinh chỉnh mô hình.
- Lưu code/config, checksum nguồn/reference, panel, lineage/split, preprocessing, checkpoint, seed, rewired graph và dự đoán từng mẫu. Bảng dự đoán giữ nhãn/cận gốc, `mu,sigma`, model/run/split và lineage để phân tích; lineage không trở thành feature.
- Báo cáo theo RQ1–RQ3, mô tả censoring, parity, chống leakage, đối chứng topology và giới hạn tổng quát hóa. Đọc nguồn gốc các công trình gần được nêu trong T2-v2, lập bảng khác biệt phương pháp/đánh giá; không nhận “gene interaction + variant-aware MIC” hay gate attention là mới chỉ từ tên kiến trúc.
- Bàn giao README, checkpoint, bảng kết quả, slide và ví dụ CLI. Một cohort meropenem chỉ hỗ trợ kết luận trong phạm vi đã đánh giá; cohort độc lập/thuốc liên quan chưa làm phải ghi rõ. Không yêu cầu giao diện web.

## 4. Phần 1 và 2 có cần làm thêm không?

**Có. Cần bổ sung split theo dòng và feature theo biến thể; phần chuẩn hóa MIC, annotation và AMR hợp lệ vẫn tái sử dụng được.**

| Hạng mục | Trạng thái hiện có | Việc cần làm trước thực nghiệm chính |
|---|---|---|
| Ghép genome–MIC, parse cận, provenance | Đã có bảng 20 thuốc | Giữ; chốt cohort meropenem sau QC và cập nhật thống kê |
| QC loài/assembly | 31 quyết định loại theo loài; còn chờ QC assembly | Hoàn tất review/eligibility, lý do giữ/loại |
| Nhóm và split | Mash và split `exploratory` | Kiểm chứng nhóm; thêm MLST/core-genome và split B giữ riêng dòng |
| Prokka/AMRFinderPlus | Có pipeline và đầu ra đang tích lũy | Kiểm tra provenance, hoàn tất mẫu cần dùng; không chạy lại toàn bộ vô điều kiện |
| Allele/variant/porin | v2 có event vị trí và node porin theo annotation cho protein đã chọn, chưa là panel toàn inventory | Xác thực family/allele và porin, mở rộng coverage, quality mask và xử lý allele chưa gặp |
| Node | Chủ yếu AMR/VIRULENCE map được | Chốt panel porin/ngữ cảnh, ortholog/copy/unknown và ARG ngoài graph |
| Graph/feature | M6 thăm dò dùng score STRING, feature protein isolate và event v2; graph cũ giữ làm mốc | Hoàn thiện panel và mask, kiểm chứng graph prior và chạy đối chứng cùng feature |
| Baseline/preprocessing | Vector AMR nhị phân | Vector cùng thông tin với `X_i`; fit trên train từng split/fold |

Ưu tiên: **QC và lineage → khóa split → kiểm chứng allele/porin trên pilot → đầu vào đầy đủ cùng baseline phi đồ thị → huấn luyện/đối chứng graph**. Lineage và kiểm chứng feature có thể làm độc lập; preprocessing học từ dữ liệu phải theo split đã khóa.

## 5. Lịch thực hiện gợi ý

Khung **10–12 tuần kể từ lúc bắt đầu bổ sung**, điều chỉnh theo QC/annotation và tài nguyên. Đo thời gian trên lô đại diện trước khi cam kết lịch toàn cohort.

| Thời gian | Công việc | Mốc kiểm tra |
|---|---|---|
| Tuần 1–2 | QC, lineage, nhóm và split A/B | Cohort và báo cáo không rò rỉ |
| Tuần 3–4 | Panel, allele/porin, `X_i`, mask, graph | Pilot hợp lệ và đầu vào cohort |
| Tuần 5–6 | M0–M4/M6, ablation, loss XGBoost | Train/validation, parity và ngân sách khóa |
| Tuần 7–8 | Nhiều seed, rewired, held-out | Dự đoán ghép cặp, metric/độ bất định |
| Tuần 9–10 | Lỗi, CLI, báo cáo/slide | Bộ kết quả và ví dụ tái lập |
| Tuần 11–12 nếu có | Outer folds bổ sung/cohort độc lập/thuốc liên quan | Kiểm chứng mở rộng hoặc ghi rõ chưa làm |

Thiếu thời gian thì giảm tuning, embedding lớn, số thuốc và cohort mở rộng trước. Không bỏ baseline cùng feature, nhiều rewired graph, split theo dòng hoặc xử lý censoring rồi giữ nguyên tuyên bố T2-v2. Nếu không hoàn thành phần cốt lõi, thu hẹp câu hỏi/kết luận tương ứng.

## 6. Tiêu chí hoàn thành và tái sử dụng dự án

- Cohort meropenem đã QC, có lineage/split khóa; không giao dòng/nhóm gần trùng trong đánh giá chính.
- Feature theo isolate phản ánh allele/biến thể/porin, có mask chất lượng và thống kê unknown/mapping.
- Có gate theo isolate, baseline phi đồ thị cùng thông tin, graph tĩnh, nhiều rewired graph và ablation.
- Có kết quả held-out ghép cặp; MAE/EA trên exact, NLL toàn tập, S/I/R khi hợp lệ và giới hạn thống kê rõ ràng.
- Có code/config/reference/checkpoint/predictions để chạy lại, README, CLI, báo cáo và slide. Không bắt buộc phương pháp đề xuất phải thắng.

`mic_gnn/scripts/` và `genome_processing/` cung cấp sinh tin học; `mic_gnn/graph_model/` cung cấp mapping, graph baseline và censored loss; `amr_experiments/` có pilot AMR để tham khảo đối chứng. Thay đường dẫn/checkpoint cố định và phụ thuộc split exploratory bằng cấu hình nghiên cứu chính; không cần tổ chức lại toàn bộ thư mục.

[Đặc tả MIC](DAC_TA_DU_DOAN_MIC.md) tiếp tục dùng cho parse/censoring/provenance. Lựa chọn đa thuốc là chính và split chỉ theo nhóm gần trùng trong bản cũ không còn là thiết kế chính: áp dụng phạm vi meropenem và split theo dòng của kế hoạch này. [Hướng dẫn chia dữ liệu](HUONG_DAN_CHIA_DU_LIEU.md) mô tả công cụ cũ cần mở rộng. [Báo cáo kỹ thuật phần 2](BAO_CAO_KY_THUAT_PHAN_2_CHI_TIET.md) mô tả biểu diễn cũ, không chứng minh feature variant-aware đã sẵn sàng. [Hướng dẫn dọn cũ](DON_DEP_THEO_KE_HOACH_MOI.md) chỉ dùng tham khảo; không xóa đầu ra/reference phục vụ T2-v2 dựa vào phạm vi cũ.
