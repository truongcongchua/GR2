# Bốn phép thử encoder protein — train/validation thăm dò

Đã chạy đầy đủ E1–E4 với ba seed 42/43/44, cùng cohort đích, cùng censored Normal NLL và quy tắc chọn checkpoint bằng validation NLL. Không đọc inventory test, không tạo dự đoán test. Đây là split thăm dò kế thừa, chưa phải đánh giá giữ riêng lineage.

| Phép thử | Đầu vào và mô hình |
|---|---|
| E1 | Protein đã map STRING; family Panaroo/allele exact đã kiểm chứng bằng AMRFinder, biến thể theo reference family và quality mask; DeepSets |
| E2 | E1 + embedding CNN từ chuỗi amino acid, dùng chung trọng số cho mọi protein |
| E3 | E2 + tất cả protein còn lại trong inventory; cùng encoder và DeepSets |
| E4 | Cùng toàn bộ đầu vào E3; bật truyền tin trên cạnh STRING chiếu xuống từng protein |

E1/E2 chỉ gồm protein có mapping STRING được chấp nhận trong nguồn kế thừa. E3/E4 giữ cả protein đã tìm nhưng không có hit và protein chưa từng được gửi đi mapping; hai trạng thái có mask và nhóm pooling riêng. Không gộp protein chỉ vì chung family hoặc STRING ID.

| Cấu hình | NLL validation ↓ (mean ± SD seed) | MAE log₂ exact ↓ | EA exact ↑ |
|---|---:|---:|---:|
| E1 | 0.7907 ± 0.0162 | 3.115 | 7.7% |
| E2 | 0.7824 ± 0.0129 | 3.371 | 7.7% |
| E3 | 0.7912 ± 0.0322 | 4.775 | 7.7% |
| E4 | 0.7928 ± 0.0414 | 6.281 | 2.6% |

Validation: 164 isolate; 13 MIC exact. MAE/EA chỉ tính trên exact; các nhãn còn lại được đánh giá bằng likelihood theo cận đo. SD giữa seed không phải khoảng tin cậy trên quần thể.

| Thay đổi | ΔNLL sau − trước ↓ | Bootstrap theo nhóm lineage, khoảng 95% |
|---|---:|---:|
| E1 → E2 | -0.0083 | [-0.0129, -0.0011] |
| E2 → E3 | +0.0088 | [-0.0171, +0.0847] |
| E3 → E4 | +0.0016 | [-0.0595, +0.0187] |

Bootstrap mô tả dùng trung bình loss của ba seed theo isolate rồi lấy mẫu lại 19 nhóm lineage validation, 3.000 lần, seed 42. Khoảng chưa hiệu chỉnh cho ba so sánh, không phản ánh đầy đủ biến thiên khi huấn luyện lại hoặc ảnh hưởng của việc chọn checkpoint trên chính validation. Vì vậy, khoảng không chứa 0 cũng chưa xác nhận cải thiện trên dữ liệu độc lập.

Trong validation có 119 isolate thuộc nhóm lineage có trong train và 45 isolate thuộc nhóm chưa có trong train; preprocessing cũng dùng các genome train không có nhãn MIC. Không suy kết quả chung là hiệu năng trên dòng mới.

## Dữ liệu và kiến trúc

Train inventory: 5,892,753 protein, 72,732 có mapping kế thừa; validation: 873,953 protein, 10,613 có mapping. Coverage theo mẫu nằm ở `../../exploratory_seed42/coverage.tsv` (đường dẫn thực theo thư mục inputs của lệnh chạy).

Family được xây bằng Panaroo chỉ trên 1.142 genome train của split này. Protein held-out được gán bằng exact AA sequence với thành viên train hoặc BLASTp vào modal reference family train (identity ≥90%, coverage hai phía ≥80%); đồng điểm giữa family là ambiguous. Family là nhóm tương đồng, không tự chứng minh orthology. Allele chỉ nhận ALLELEX với identity và reference coverage 100%; allele mới dùng unknown embedding cùng trình tự và mask.

Reference family là CDS hợp lệ phổ biến nhất trong train, một phiếu cho mỗi isolate/CDS; reference không mặc định là wild type. AA substitution/codon indel và nucleotide SNV được tính lại; SNP đồng nghĩa được giữ. Chỉ xuất vị trí khi alignment tối ưu duy nhất, identity/coverage đủ ngưỡng; reference thiếu, alignment yếu/mơ hồ hoặc protein quá 4.000 AA giữ trạng thái unknown. Không suy frameshift hay mất chức năng.

Variant encoder dùng 128 ô signed hashing của family/loại/vị trí chính xác/ref/alt, cùng histogram vị trí và descriptor; có thể va chạm hash. Bảng event đầy đủ vẫn lưu riêng để truy vết. Scaler fit trên protein train; không fit trên validation.

CNN gồm ba lớp Conv1D, kernel 5, dilation 1/2/4, width 64; mean và max pooling tạo 128 chiều. Học masked-residue tự giám sát trên tối đa 60.000 trình tự train duy nhất, 3 epoch, crop 512 trong pretraining; không dùng MIC. Sau đó đóng băng cùng checkpoint cho E2–E4. Khi tính embedding, mọi residue đều được dùng; protein dài xử lý theo chunk có context chồng lấp 14 residue. CNN nhỏ được tự pretrain trên tập train, không dùng ESM hoặc trọng số pretrained từ ngoài.

Node encoder ghép family/allele embedding, variant, quality mask và CNN embedding. DeepSets có hai lớp residual độc lập từng node; E4 dùng cùng các lớp đó và thêm thông điệp có gate đối xứng trên cạnh STRING. Mean pooling riêng bốn trạng thái mapping kèm log số protein mỗi nhóm, rồi head dự đoán mu/sigma. Số annotation không được gọi là plasmid copy number. Protein không có cạnh vẫn đi qua residual và pooling.

## Giới hạn

- Kết quả chỉ áp dụng split thăm dò này và CNN/cách mã hóa event đã thử; chưa chứng minh lợi ích của mọi protein encoder hoặc ESM.
- Protein chưa được chọn mapping có thể tồn tại quan hệ STRING chưa được tìm; E4 chỉ dùng topology đã có, chủ yếu trong panel AMR/VF.
- E3→E4 kiểm tra toàn bộ cơ chế truyền tin/gate trên STRING hiện có. Chưa so graph rewired hoặc gate cố định; cải thiện chưa chứng minh riêng topology sinh học hay loại trừ lợi ích tăng năng lực mô hình.
- Trạng thái assembly và nhóm mapping có thể mang tín hiệu kỹ thuật; cần kiểm tra trên split lineage độc lập trước diễn giải sinh học.
- Pretraining dùng một seed encoder cố định; ba seed chỉ thay huấn luyện MIC head/node encoder, không đo biến thiên của pretraining.
- Muốn kết luận trên dòng chưa gặp phải khóa split lineage, xây lại family/reference/CNN/scaler trên train mới và chạy lại cả bốn cấu hình.

Các tệp `comparison.tsv`, `paired_effects.json`, `inputs_manifest.json`, `cohort.json`, `sequence_scaler.json`, `E*/seed*/history.tsv`, `predictions.tsv`, `results.json` và `best.pt` lưu cấu hình, nguồn, loss, dự đoán và checkpoint. Mỗi checkpoint được nạp lại để kiểm tra dự đoán.

## Mốc M6 cũ

M6 biến thể v2 trước đó đạt NLL trung bình 0.402, MAE exact 1.920 và EA exact 28.2% trên cùng 164 mẫu và cùng cận nhãn validation. Các cấu hình E1–E4 trong lượt mới đều có NLL trung bình cao hơn mốc này. M6 cũ dùng vector AMR/VF phụ và cách biểu diễn, pooling, kiến trúc khác; đây không phải ablation một thành phần và không xác định nguyên nhân chênh lệch.
