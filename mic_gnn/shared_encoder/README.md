# Bốn phép thử encoder dùng chung cho protein

## Thử nghiệm hai nhánh song song

`dual_model.py` triển khai encoder protein dùng chung, pooling mean + max + log số record trước GNN cho toàn inventory và một nhánh STRING riêng trên protein map, kể cả node không có cạnh. Nhánh graph dùng hai `GatedLayer` residual, dropout 0,2 và pooling mean + max. Mẫu không có protein map dùng vector rỗng học được và mask thiếu. Các bản sao protein không bị gộp; trạng thái mapping không được đưa vào encoder hoặc nhánh tập. Hai vector nhánh được chiếu về width 64 và LayerNorm trước head. CNN, family/allele/biến thể/mask dùng lại đầu vào train/validation đã kiểm toán; lượt này chưa bổ sung vector AMR/VF riêng.

`dual_train.py` huấn luyện bốn cấu hình trên cùng cohort, seed, loss và ngân sách: A chỉ nhánh tập, B chỉ nhánh STRING có cạnh, C cả hai nhánh nhưng tắt cạnh, D cả hai nhánh có cạnh. C và D có cùng kiến trúc và tham số, chỉ khác bật truyền tin; so sánh C–D vẫn chịu biến thiên của tối ưu hóa và chọn checkpoint. A và B dùng cùng kiến trúc head nhưng chặn nhánh tương ứng. Các giá trị validation là thăm dò, split chưa giữ riêng lineage; không dùng test thăm dò đã xem để chỉnh model. Manifest ghi hash đầu vào và mã; checkpoint chọn bằng validation NLL.

```bash
/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python -u mic_gnn/shared_encoder/dual_train.py \
  --inputs mic_gnn/shared_encoder/exploratory_seed42 \
  --output mic_gnn/shared_encoder/runs/dual_exploratory_seed42 --device cpu
```

Đầu ra gồm checkpoint, dự đoán train/validation, NLL theo dạng nhãn, MAE/EA trên exact và lịch sử huấn luyện. Tham số mặc định và quy tắc resume giống lượt E1–E4. Khi kết thúc, `summary.json` tổng hợp ba seed; `dual_report.py` kiểm tra đủ 12 lượt, cùng cohort và NLL tính lại, rồi tạo báo cáo và cập nhật khối kết quả trong kế hoạch. Log tại `mic_gnn/shared_encoder/dual_train.log`. Nếu chạy thủ công: `python mic_gnn/shared_encoder/dual_report.py --run mic_gnn/shared_encoder/runs/dual_exploratory_seed42`.

Pipeline này thực hiện bốn cấu hình kiểm soát, mỗi cấu hình ba seed MIC 42/43/44:

| Mã | Protein | Trình tự | Mô hình |
|---|---|---|---|
| E1 | Có mapping STRING kế thừa | Không dùng CNN | DeepSets: family/verified allele + AA/CDS variants + quality masks |
| E2 | Như E1 | CNN dùng chung | DeepSets |
| E3 | Toàn inventory train/validation | Cùng CNN của E2 | DeepSets |
| E4 | Như E3 | Cùng CNN của E2 | GNN trên các cạnh STRING hiện có |

E1→E2 đo giá trị embedding chuỗi trong tập mapped; E2→E3 đo giá trị thêm protein còn lại; E3→E4 đo giá trị truyền tin trên cùng thông tin. Dùng cùng censoring loss, cohort nhãn, head/pooling, scaler train và ngân sách train. DeepSets giữ hai lớp residual độc lập từng node; GNN bật message/gate trong cùng backbone. Không diễn giải các phép so sánh này thành tác động nhân quả.

Lượt huấn luyện dùng **split thăm dò đã lọc cohort**, 1.142 genome train và 164 validation; chỉ genome có nhãn meropenem hợp lệ tham gia tối ưu MIC. (Lượt này chạy trước khi đồ án chuyển sang 20 kháng sinh ngày 11/11/2026; `dual_train.py` hiện vẫn lọc `antibiotic_id == 'meropenem'` và cần chuyển sang head đa thuốc theo [kế hoạch](../../docs/KE_HOACH_DO_AN.md#mở-rộng-mô-hình-sang-20-kháng-sinh).) Các genome train không có nhãn vẫn có thể tham gia preprocessing tự giám sát. Test không tham gia tạo đầu vào hay chọn checkpoint trong lượt huấn luyện. Split chưa giữ riêng lineage; không gọi đây là kết quả cuối trên dòng mới. Khi thay split, phải xây lại Panaroo và toàn bộ đầu vào. Chạy đa thuốc (20 kháng sinh) nằm ở [../multidrug/](../multidrug/README.md); toàn bộ kết quả ở thư mục này là lịch sử chỉ meropenem.

Mỗi protein vẫn là một annotation record riêng. `mapped_existing`, `selected_unmapped`, `not_submitted_existing_selection` và `selected_no_mapping_record` được giữ riêng; protein chưa được gửi đi mapping không được gọi là BLAST/STRING no-hit. E3/E4 sử dụng cả các protein chưa được gửi đi mapping, không chỉ nhóm đã tìm nhưng không có hit.

## Các bước chạy

Chạy từ gốc repository bằng môi trường `gr2` có PyTorch CUDA và Biopython; cần `blastp`/`makeblastdb` trong PATH. Dùng thư mục dữ liệu mới nếu đổi input/config. Các lệnh sau mô tả lượt mặc định:

```bash
/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python -u mic_gnn/shared_encoder/prepare.py \
  --stage corpus --output mic_gnn/shared_encoder/exploratory_seed42

/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python -u mic_gnn/shared_encoder/prepare.py \
  --stage families --output mic_gnn/shared_encoder/exploratory_seed42

/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python -u mic_gnn/shared_encoder/sequence.py \
  --output mic_gnn/shared_encoder/exploratory_seed42

/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python -u mic_gnn/shared_encoder/features.py \
  --output mic_gnn/shared_encoder/exploratory_seed42

/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python mic_gnn/shared_encoder/audit_inputs.py \
  --inputs mic_gnn/shared_encoder/exploratory_seed42

/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python -u mic_gnn/shared_encoder/train.py \
  --inputs mic_gnn/shared_encoder/exploratory_seed42 \
  --output mic_gnn/shared_encoder/runs/exploratory_seed42

/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python mic_gnn/shared_encoder/report.py \
  --inputs mic_gnn/shared_encoder/exploratory_seed42 \
  --run mic_gnn/shared_encoder/runs/exploratory_seed42
```

`families` và `sequence` độc lập sau khi `corpus` hoàn tất. Bước feature chỉ cần family; training cần cả feature và CNN embedding. `train.py` tiếp tục các seed đã hoàn tất chỉ khi manifest input/config khớp. Seed đang dở được khởi tạo lại từ đầu; không resume optimizer giữa epoch. Metadata của từng bước ghi provenance, các nguồn có hash và trạng thái unknown. Thư mục `samples` giữ ID protein theo isolate; `protein_graphs.pt` giữ thứ tự đó, family/allele, sequence/CDS-variant indices, quality mask, trạng thái mapping và cạnh. `family_variant_events.tsv.gz` nối theo variant index để truy vết sự kiện từng protein.

## Các lựa chọn đã chốt trước khi xem MIC validation

- Family: Panaroo train membership; thiếu membership thì exact AA match với thành viên train hoặc BLASTp vào modal reference family train (identity ≥90%, query/subject coverage ≥80%, E-value ≤1e-10). Giữ toàn bộ family đồng điểm là ambiguous thay vì chọn tùy tiện. Exact sequences thuộc nhiều train family cũng là ambiguous khi gán ngoài membership.
- Allele: chỉ lời gọi AMRFinder `ALLELEX`, coverage/identity 100%, có liên kết tọa độ đã kiểm chứng. Từ điển allele chỉ train; allele mới/mơ hồ có mask, đồng thời giữ chuỗi protein. Family Panaroo không đồng nghĩa allele đã xác thực.
- Reference: modal translation-verified train CDS, mỗi isolate/CDS một phiếu; hòa thì SHA256. Reference là quy ước so sánh, không phải wild type hay allele nhạy.
- Biến thể: dùng thuật toán v2 để tính lại theo family. Unique global alignment, identity và coverage hai phía ≥80%, protein ≤4.000 AA mới xuất event có vị trí. Giữ AA substitution/indel, nucleotide SNV kể cả đồng nghĩa và indel nguyên codon. Reference/alignment không đủ thì unknown. Không gọi frameshift hay regulatory variants.
- Mã hóa event: signed hash cố định 128 chiều có family/loại/vị trí/ref/alt, cùng thống kê vị trí 6 loại × 8 bin và ref/alt AA/NT; có va chạm hash. Event chi tiết lưu riêng. Hash event không thay thế encoder trình tự.
- CNN: 3 Conv1D, kernel 5, dilation 1/2/4, width 64; masked-residue self-supervision tối đa 60.000 trình tự train duy nhất, 3 epoch, seed 42. Đây là CNN tự huấn luyện, không dùng trọng số pretrained bên ngoài. CNN đóng băng chung cho E2–E4; embedding 128 chiều mean+max. Crop 512 chỉ dùng khi pretrain; inference dùng toàn chuỗi, chunk 1.024 có context 14 residue để không bỏ protein dài.
- Graph: chiếu mỗi cạnh STRING lên mọi cặp protein vật lý ở hai endpoint; không gộp bản sao; bỏ self edge; kênh cạnh trùng kết hợp bằng max. Không tạo cạnh giả cho protein chưa map. Encoder, residual và pooling vẫn sử dụng các protein cô lập.
- Pooling: mean riêng bốn trạng thái mapping, kèm log số annotation mỗi nhóm; head Normal `mu,sigma` trên log₂(MIC), scale floor 0,1. Số annotation không đo plasmid copy number.
- Train MIC: width 64, 2 residual layers, batch 16, AdamW lr 0,001/weight decay 0,0001, tối đa 120 epoch/patience 20; chọn checkpoint bằng validation NLL. NLL theo censoring dùng chung `mic_loss.py`. Không chọn cấu hình theo test.

## Kiểm thử

```bash
/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python -m unittest discover \
  -s mic_gnn/shared_encoder -p 'test_*.py' -v
```

Kiểm tra SNP đồng nghĩa, unknown reference/alignment yếu, mã hóa vị trí/family khác nhau, giữ bản sao khi chiếu cạnh, CNN nhạy thứ tự và chunk giữ toàn chuỗi, invariance theo padding/batching, mẫu rỗng, tắt sequence/edges đúng chức năng và gradient qua gate. `report.py` kiểm tra cohort/cận nhãn giống nhau trong cả 12 lượt, NLL tính lại từ dự đoán và không xuất test.

## Đánh giá test thăm dò đã được yêu cầu

`holdout.py` chuẩn bị test trong một thư mục riêng, dùng family reference/vocabulary, CNN và scaler đã cố định từ train; không fit trên test. Trước khi đọc nhãn test, pipeline tái lập toàn bộ đặc trưng của bốn isolate validation, kiểm tra dự đoán của cả 12 checkpoint với kết quả đã lưu, rồi tạo dự đoán cho mọi genome test. Xếp hạng theo NLL test đã được ghi trước vào `evaluation_protocol.json`. Test được dùng để xếp hạng không còn là đánh giá độc lập cho cấu hình được chọn.

Ví dụ chạy lại trong **thư mục đầu ra mới**:

```bash
SHARED_ENCODER_PY=/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python
$SHARED_ENCODER_PY mic_gnn/shared_encoder/holdout.py --stage collect --output mic_gnn/shared_encoder/holdout_new
$SHARED_ENCODER_PY mic_gnn/shared_encoder/holdout.py --stage families --threads 8 --output mic_gnn/shared_encoder/holdout_new
$SHARED_ENCODER_PY mic_gnn/shared_encoder/holdout.py --stage features --output mic_gnn/shared_encoder/holdout_new
$SHARED_ENCODER_PY mic_gnn/shared_encoder/holdout.py --stage evaluate --output mic_gnn/shared_encoder/holdout_new
$SHARED_ENCODER_PY mic_gnn/shared_encoder/holdout_report.py --output mic_gnn/shared_encoder/holdout_new
```

`collection_audit.json` ghi hash inventory và mạng theo mẫu; `features_audit.json` ghi kiểm chứng so với validation; `frozen_evaluation_manifest.json` ghi hash checkpoint, protocol và đầu vào test trước khi đọc nhãn. Cần bộ test độc lập theo lineage cho kết luận cuối.
