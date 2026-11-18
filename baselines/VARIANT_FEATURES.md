# M6 với biến thể có vị trí, không ESM

Mục tiêu: khắc phục việc thành phần amino acid không giữ thứ tự/vị trí và không biểu diễn SNP đồng nghĩa. Dùng FAA/FFN Bakta, bảng node và graph đã có; không chạy lại annotation hoặc variant caller trên reads.

## Đặc trưng mới

- Mỗi STRING node có một reference được chọn chỉ từ train: CDS hợp lệ phổ biến nhất theo isolate, tie-break bằng SHA-256. Nếu không có CDS được xác thực bản dịch, dùng protein train làm reference. Reference được lưu và cố định cho validation/mẫu mới. Đây là reference quy ước, không khẳng định allele nhạy thuốc hay wild type.
- Kiểm tra CDS đọc đúng khung, không có base không chuẩn và dịch theo bảng mã vi khuẩn 11 khớp FAA (xử lý codon khởi đầu thay thế). CDS không đạt được đánh dấu chưa xác thực; không tự coi không có biến thể.
- Alignment protein toàn cục bằng Biopython 1.86, match 2, mismatch -1, gap-open -5, gap-extend -0,5. Có nhiều alignment tối ưu thì vị trí chưa xác định: giữ các descriptor tổng hợp và mask, không xuất tọa độ như một variant call chắc chắn.
- Event có ID node, vị trí tham chiếu và loại thay đổi: thay amino acid, insertion/deletion amino acid; SNV nucleotide và insertion/deletion nucleotide theo codon có correspondence được xác định bởi alignment protein và CDS đã xác thực. SNP đồng nghĩa tạo event nucleotide dù FAA không đổi. Insertion có anchor và offset để giữ thứ tự residue/base chèn. Các nucleotide indel này chỉ biểu diễn indel nguyên codon suy ra từ alignment protein, không phát hiện frameshift.
- Toàn bộ token event trong train tạo từ điển; model học embedding event 32 chiều. Event mới dùng unknown ID kết hợp encoder descriptor loại/vị trí/residue/base; không học thêm từ điển từ validation/test. Đây là embedding học từ train, không phải ESM hoặc protein pretrained model. Không bảo đảm dự đoán được hiệu ứng của một biến thể chưa gặp.
- 18 descriptor mỗi node: observed, reference available, CDS translation verified, alignment unambiguous; tỷ lệ độ dài, coverage, identity; tỷ lệ thay thế/chèn/xóa; khoảng thiếu đầu/cuối so reference và hai chỉ báo thiếu đầu/cuối khi alignment duy nhất; tỷ lệ residue không chuẩn, log độ dài, log số protein map, stop nội bộ quan sát được. Hai chỉ báo thiếu đầu/cuối phải đọc cùng mask observed/reference/alignment; chúng không xác nhận cắt cụt chức năng.
- Nếu nhiều protein cùng node, giữ provenance từng protein, lấy trung bình descriptor và hợp các event. Số protein được annotation không phải plasmid copy number.
- OmpK35/OmpK36 được lấy từ nhãn `porin OmpK35/OmpK36` trong FAA Bakta, dùng cùng schema/reference. Hai node riêng `BAKTA:OmpK35/36` được thêm không có cạnh, sử dụng residual/pooling; không tạo cạnh sinh học giả khi chưa xác thực mapping. Thiếu nhãn là unknown, không khẳng định gene vắng mặt.

Gate M6, cạnh STRING gốc, vector phụ AMR/VF, loss và split giữ nguyên về phương pháp. Số node tăng tối đa hai do thêm node porin; không còn thành phần amino acid hay ESM làm đặc trưng node trong phiên bản này.

## Tạo cache và train

Chạy từ thư mục gốc dự án. Cache v2 hiện đã có tại `baselines/m6_variant_features_v2/inputs.pt`; chỉ chạy bước tạo cache khi cần tạo lại, với một thư mục đầu ra **chưa tồn tại**. Các đường dẫn nguồn mặc định phụ thuộc môi trường hiện tại.

```bash
/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python -u baselines/build_variant_inputs.py \
  --output baselines/m6_variant_features_v2_rebuild
```

Train trên GPU với cache v2 hiện có (thư mục output cũng phải chưa tồn tại):

```bash
/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python -u baselines/run_m6.py \
  --inputs-cache baselines/m6_variant_features_v2/inputs.pt \
  --device cuda:0 --train-validation-only --seeds 42 43 44 \
  --output baselines/m6_variants_v2_gpu_new
```

Kiểm tra GPU bằng `nvidia-smi` và `python -c 'import torch; print(torch.cuda.is_available())'` trong môi trường `gr2`. Nếu thiếu bộ nhớ GPU có thể thử `--batch-size 16`; thay batch size có thể làm kết quả khác. Mặc định dùng batch 32, tối đa 120 epoch, patience 20 và learning rate 0,001. Dùng `--device cpu` nếu cần chạy CPU.

`build_variant_inputs.py` dùng split/cohort từ cache baseline gốc; ghi reference, hash nguồn, event/provenance từng protein, schema và cache tensor. Việc fit reference/từ điển/normalization chỉ dùng train. Chạy training ba seed mặc định; lựa chọn checkpoint bằng validation NLL. Không đánh giá lại test trong lượt này.

Nạp checkpoint mới bằng `predict_m6.py`, truyền `--inputs baselines/m6_variant_features_v2/inputs.pt`. Checkpoint được kiểm tra từ điển event, reference hash, feature schema và normalization trước suy luận. Cache và checkpoint trong `m6_variant_features` và `m6_variants_trainval_seed42_44` thuộc schema cũ, không dùng lẫn với v2; phải huấn luyện lại để đánh giá v2.

Kiểm tra:

```bash
/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python -m unittest discover -s baselines -p 'test*py' -v
```

Bao gồm: hai protein cùng thành phần nhưng đảo vị trí tạo event khác; SNP đồng nghĩa; CDS/bản dịch không khớp; indel codon, thiếu đoạn cuối và alignment mơ hồ; event encoder có gradient và batching giữ kết quả.

## Kết quả validation v2

Lần chạy [GPU seed 42–44](m6_variants_v2_gpu_seed42_44/summary.json) dùng `cuda:0`, batch 32, cache v2 và chỉ đánh giá train/validation. Mỗi seed chọn checkpoint theo validation NLL. Có 164 mẫu validation, trong đó 13 mẫu có MIC exact; 151 mẫu còn lại là censored. Mũi tên chỉ hướng tốt hơn, không biểu thị thay đổi so với baseline.

| Seed | NLL ↓ | MAE log2 exact ↓ | EA exact ↑ |
|---|---:|---:|---:|
| 42 | 0,403 | 1,979 | 23,1% |
| 43 | 0,414 | 2,112 | 30,8% |
| 44 | 0,388 | 1,669 | 30,8% |
| Trung bình | 0,402 | 1,920 | 28,2% |

- NLL là negative log-likelihood trung bình của phân phối dự đoán trên cả nhãn exact và censored; thấp hơn tốt hơn khi so sánh trên cùng dữ liệu và cách tính. NLL không phải accuracy.
- MAE log2 là sai lệch tuyệt đối trung bình giữa `mu` và MIC exact trên thang log2. MAE 1,920 tương ứng bội số sai lệch điển hình theo trung bình hình học khoảng 2^1,920 = 3,8, không có nghĩa mọi mẫu đều sai 3,8 lần.
- EA là tỷ lệ nhãn exact có sai lệch `|mu - log2(MIC)| ≤ 1`, tức dự đoán nằm trong khoảng từ một nửa đến hai lần MIC thực. Với 13 mẫu, một mẫu tương ứng khoảng 7,7 điểm phần trăm.
- `censored_bound_agreement` khoảng 95,4% cho cả ba seed: tỷ lệ dự đoán điểm `mu` thuộc miền phù hợp cận trên/cận dưới của nhãn censored. Chỉ số này không đo khoảng cách tới MIC thực; nó không phải accuracy S/R.

Seed 44 có NLL validation thấp nhất trong lần GPU và có thể là checkpoint ứng viên, không phải chứng minh tổng quát hóa. Lần [CPU v2](m6_variants_v2_trainval_seed42_44/summary.json) đạt trung bình NLL 0,392, MAE 1,847 và EA 28,2%; không thể quy chênh lệch này riêng cho thiết bị. Kết quả thăm dò, số nhãn exact nhỏ, và chưa đánh giá test cho v2; chưa kết luận đặc trưng mới cải thiện dự đoán.

Accuracy/F1 chưa được tính vì mô hình dự đoán MIC liên tục. Muốn tính cần xác định thuốc, tiêu chuẩn và phiên bản breakpoint, nhãn S/R hay S/I/R, cách xử lý nhóm trung gian và các khoảng censored cắt qua breakpoint. Một số nhãn censored vẫn phân loại được nếu toàn bộ khoảng nằm trong một nhóm. Không chọn breakpoint theo kết quả test.

## Giới hạn diễn giải

Đây là biến thể tương đối trong các CDS/protein đã được chọn, chưa phải bộ SNP/indel toàn genome từ reads. Không bao phủ vùng điều hòa/intergenic. Không kết luận frameshift, mất chức năng hay cắt cụt sinh học chỉ từ protein ngắn, terminal gap hoặc missing hit. Dữ liệu chưa xác thực giữ mask unknown. Việc thêm porin dựa trên annotation không thay thế một lượt xác thực porin chuyên biệt.

Không thể mặc định đặc trưng mới cải thiện MIC; cần đánh giá trên train/validation và báo cả nhãn exact/censored. Không dùng khoảng cách từ mu đến cận để khẳng định dự đoán censored sai hoặc ép dự đoán gần cận.

Tài liệu thuật toán alignment: [Biopython PairwiseAligner](https://biopython.org/docs/1.86/Tutorial/chapter_pairwise.html).
