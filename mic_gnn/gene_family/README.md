# Định danh protein theo family train

Pipeline thử nghiệm `build.py` giữ một dòng cho mỗi `(sample_id, protein_id)`, với `family_id` dùng chung giữa isolate và `string_ids` chỉ là thuộc tính mapping. Không gộp bản sao protein có cùng STRING ID hay cùng family. Không sửa inventory hoặc graph pilot đã công bố.

## Đầu vào và cách chạy

Cần xây pangenome **chỉ từ isolate train của đúng split** (ví dụ Panaroo), sau đó chuyển kết quả thành TSV `sample_id`, `protein_id`, `family_id`: mỗi dòng là một protein inventory được gán vào một cluster train, ID protein phải khớp chính xác inventory. Panaroo có thể tìm lại gene hoặc gộp annotation: không được tự giả định mọi ID của nó là ID inventory; phải đối chiếu và lưu bằng chứng chuyển đổi, chỉ đưa vào TSV các protein ghép được. Không dùng validation/test khi xây pangenome hoặc reference. Script kiểm tra thành viên đều thuộc train và tồn tại trong inventory, nhưng **không thể tự xác minh pangenome đầu vào thực sự chỉ dùng train**. Lưu lệnh, phiên bản, danh sách và hash GFF đầu vào cùng membership để kiểm toán. Family ID chỉ có nghĩa trong phiên bản pangenome/split cụ thể.

```bash
python mic_gnn/gene_family/build.py \
  --splits mic_gnn/data/splits/exploratory_locked_cohort_seed42/genome_splits.tsv \
  --inventory mic_gnn/protein_inventory/inventory_v1 \
  --train-membership /path/to/train_family_membership.tsv \
  --output /path/to/new_family_run
```

Cần BLAST+ (`blastp`, `makeblastdb`). Split và inventory phải tương ứng; script yêu cầu file inventory cho từng isolate trong split. Chạy lại độc lập cho từng split/fold. Split nêu trên là thăm dò, không tự trở thành split nghiên cứu đã khóa. Đầu ra lưu hash split, membership, reference và phiên bản BLAST; cũng cần lưu provenance pangenome và inventory riêng. Script hiện thực hiện BLAST theo từng isolate và có thể cần nhiều thời gian/bộ nhớ trên toàn cohort; thử pilot và dự trù tài nguyên trước.

## Diễn giải

Reference gồm các chuỗi của thành viên train, khử trùng lặp trong từng family. Thành viên train giữ family pangenome; protein còn lại được so bằng BLASTp với reference cố định, mặc định identity ≥90%, coverage cả query và subject ≥80% trên một HSP, E-value ≤1e-10. Family có bit score cao nhất được chọn; đồng điểm giữa family là `ambiguous`, không gán. Ngưỡng là lựa chọn thăm dò, không chứng minh orthology hay chức năng, và có thể bỏ sót gene phân mảnh. Kết quả `unknown` hoặc `ambiguous` không có family ID, không có nghĩa gene vắng mặt. STRING không tham gia gán family.

`protein_families.tsv.gz` chứa trình tự từng protein và `sequence_features`: 20 tỷ lệ amino acid cùng tỷ lệ ký tự khác, là encoder trình tự đơn giản, cố định, không fit trên test. Protein chưa biết family không bị thay bằng một vector family chung. Encoder thành phần có thể tạo vector giống nhau cho các chuỗi khác nhau; cần encoder giàu thông tin hơn nếu cần phân biệt thứ tự hoặc biến thể. Dữ liệu này là đầu vào chuẩn bị cho mô hình, **chưa được nối vào graph/GNN hiện tại**, chưa train hoặc đánh giá MIC. Cần xây graph theo protein, quyết định cách chiếu cạnh STRING khi mapping nhiều-một/một-nhiều, và dùng mask family chưa biết cùng feature trình tự trước khi tuyên bố pipeline GNN hoàn chỉnh.

Kiểm tra: `python -m unittest discover -s mic_gnn/gene_family -v`.

## Chuẩn bị cho split thăm dò trên cohort đã khóa

[Split thăm dò đã lọc cohort](../data/splits/exploratory_locked_cohort_seed42/run_metadata.json) giữ nguyên phân công cũ sau khi bỏ sáu mẫu bị loại: 1.142 train, 164 validation, 324 test. Đây không phải split đánh giá cuối theo lineage. Khi có split cuối phải xây lại Panaroo, membership và reference từ train mới.

Sau khi chạy Panaroo với đúng các GFF train và lưu manifest cùng hash đầu vào, chuyển `gene_presence_absence_roary.csv`:

```bash
python mic_gnn/gene_family/import_panaroo.py \
  --presence /path/to/panaroo/gene_presence_absence_roary.csv \
  --splits mic_gnn/data/splits/exploratory_locked_cohort_seed42/genome_splits.tsv \
  --inventory mic_gnn/protein_inventory/inventory_v1 \
  --output /path/to/new_membership
```

Script yêu cầu các cột sample trong Panaroo khớp chính xác tập train, chỉ chấp nhận ID protein khớp inventory, ghi ID không khớp vào `unmatched.tsv` và từ chối một protein xuất hiện nhiều lần. Danh sách cột khớp không chứng minh provenance GFF; cần kiểm tra manifest/hash độc lập. Bảng đầu ra `train_membership.tsv` dùng với `build.py`.

### Membership Panaroo train seed 42

Ngày 05/11/2026 đã chạy thử hai train GFF: Panaroo cần `--remove-invalid-genes` với dữ liệu Bakta hiện tại. Lượt thử tạo 5.035 family; importer nối 9.600 protein, ghi 13 ID không khớp và có 10.300 protein inventory ở hai mẫu. Không suy 700 protein chưa khớp là vắng gene; cần giữ inventory và xử lý trình tự. Log thử lưu tại `panaroo_smoke_train2_filtered.log`.

Lượt đầy đủ dùng `run_train_panaroo.py` với split thăm dò đã lọc, 1.142 mẫu train, Panaroo 1.8.1, `--clean-mode strict --remove-invalid-genes`, bốn luồng. Script kiểm tra hash từng GFF với inventory và lưu `gff_manifest.tsv`, metadata; validation/test không tham gia xây pangenome. Panaroo và bước import đã hoàn thành thành công; xem [metadata](panaroo_exploratory_train_seed42/run_metadata.json), [summary](panaroo_exploratory_train_seed42/membership/summary.json) và log `panaroo_exploratory_train_seed42.log`, `panaroo_exploratory_import.log`.

Membership có **16.106 family** và **5.858.301 protein train khớp inventory**, trên tổng **5.892.753 protein inventory train**; 34.452 protein inventory train chưa có membership. Ngoài ra có **19.009 ID do Panaroo báo không khớp inventory**, ghi tại [unmatched.tsv](panaroo_exploratory_train_seed42/membership/unmatched.tsv); số này không phải số protein inventory chưa được gán và không thể cộng hai số như các nhóm độc lập. Membership ở [train_membership.tsv](panaroo_exploratory_train_seed42/membership/train_membership.tsv). Protein không được import vẫn được giữ trong inventory; chưa có membership không chứng minh gene vắng mặt.

16.106 là số family khác nhau trong pangenome của **toàn bộ 1.142 isolate train**, không phải số family trong mỗi isolate: các isolate có family chung và family chỉ xuất hiện ở một phần cohort. Số family là kết quả phân cụm, không tự chứng minh từng family là ortholog chính xác; phân mảnh, annotation và paralog cần được rà soát.

Validation (164 isolate) và test (324 isolate) được giữ ngoài bước xây pangenome để tránh sử dụng thông tin từ chúng khi xác định family/reference. Bước tiếp theo là cố định reference train và gán từng protein validation/test vào family bằng so khớp; không đủ bằng chứng hoặc đồng điểm giữa family thì giữ trình tự và feature protein cùng trạng thái unknown/ambiguous. Bước gán này và tích hợp vào graph/GNN **chưa thực hiện**. Đây là split thăm dò, không phải split cuối theo lineage; khi đổi split/fold, xây lại pangenome và reference chỉ từ train mới.
