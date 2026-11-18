# Chia dữ liệu theo nhóm genome

> **Phạm vi cập nhật 28/10/2026:** Công cụ dưới đây chia theo bảng nhóm được cung cấp. Theo [kế hoạch T2-v2](KE_HOACH_DO_AN.md), đánh giá chính cần bảng nhóm kết hợp ràng buộc lineage MLST/core-genome và gần trùng, đồng thời kiểm tra không giao lineage giữa các tập. Nhóm Mash hoặc cờ `--groups-finalized` riêng lẻ không chứng minh đã giữ riêng dòng. Hiện có **hai split thăm dò chạy song song, không đè nhau**: split tránh mẫu gần trùng (nhóm Mash, `exploratory_species_qc_seed42`) và split giữ riêng dòng theo ST MLST (`exploratory_lineage_st_seed42`, mục [Giữ riêng dòng theo ST](#giữ-riêng-dòng-theo-st-mlst)). Cả hai vẫn là `exploratory_not_final`; kết hợp ràng buộc Mash và ST trong cùng một bảng nhóm chưa được thực hiện.

Script: `mic_gnn/scripts/split_grouped_mic.py`. Script tạo nhiều cách chia nguyên nhóm, giữ các nhóm chứa mẫu pilot khỏi test, rồi chọn cách có điểm thấp nhất. Điểm là tổng bình phương độ lệch so với 70/10/20 của **tỷ lệ genome** và **tỷ lệ cặp MIC**, hai loại được tính trọng số bằng nhau. Chỉ dùng số lượng, không dùng giá trị MIC hoặc điểm mô hình để chọn. Các genome không có cặp MIC hợp lệ bị bỏ khỏi split và liệt kê trong metadata.

Đây là tìm kiếm ngẫu nhiên, không đảm bảo nghiệm tốt nhất. Nhóm lớn có thể khiến tỷ lệ lệch hoặc một số thuốc có ít mẫu trong một tập. Số cặp theo thuốc và kiểu quan sát được báo để rà soát, nhưng không tham gia điểm tối ưu. Không thử nhiều lần rồi chọn theo điểm mô hình trên test.

## Chạy thử trên GPU

Chạy từ thư mục gốc dự án. Server đã có PyTorch/CUDA trong môi trường `gr2`. Chọn một thư mục output **chưa tồn tại**:

```bash
cd /media/data3/users/luongdth/KLEBSIELLA
/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python mic_gnn/scripts/split_grouped_mic.py \
  --exploratory --device cuda:0 --seed 42 \
  --candidates 100000 --batch-size 2048 \
  --output mic_gnn/data/splits/exploratory_seed42
```

`--exploratory` cho phép dùng các genome/cặp còn `pending` nếu đã qua kiểm tra trước QC. Nhóm Mash hiện cũng chưa chốt. Vì vậy đây **chỉ là bản thử**, không được dùng làm split đánh giá cuối. Script ghi `exploratory_not_final` trong metadata. Bước này dùng một ít GPU, nhưng không huấn luyện mô hình; chạy CPU với `--device cpu` cũng được và có thể phù hợp hơn nếu GPU đang bận.

## Giữ riêng dòng theo ST (MLST)

Split này dùng cùng script và cùng thuật toán tìm kiếm, chỉ khác bảng nhóm: `group_id` là **ST** thay vì nhóm Mash. Cách chia này trả lời câu hỏi "mô hình có tổng quát hóa sang dòng chưa gặp không", còn split Mash chỉ chặn các bản sao gần như giống hệt (ngưỡng 0,001, có thể vẫn để cùng ST ở cả train và test).

**Bảng nhóm.** `mic_gnn/scripts/make_lineage_st_groups.py` đọc `genome_processing/lineage_mlst/lineage_grouping_policy.tsv` và ghi `genome_processing/lineage_mlst/st_groups_for_split.tsv` (1.667 ID của manifest). Theo quy tắc nhóm đã thống nhất, mẫu `-1LV` được gộp với ST gần nhất; mẫu không có nhóm (không gọi được ST: 573.14412, hoặc ngoài cohort đã khóa) tự thành nhóm riêng. Script không ghi đè file đã có.

```bash
cd /media/data3/users/luongdth/KLEBSIELLA
python mic_gnn/scripts/make_lineage_st_groups.py
/media/data3/users/luongdth/anaconda3/envs/gr1/bin/python mic_gnn/scripts/split_grouped_mic.py \
  --exploratory --device cuda --seed 42 \
  --groups mic_gnn/genome_processing/lineage_mlst/st_groups_for_split.tsv \
  --output mic_gnn/data/splits/exploratory_lineage_st_seed42
```

Môi trường `gr1` và `gr2` đều có PyTorch/CUDA; lượt chạy này dùng `gr1`.

**Kết quả** nằm tại `mic_gnn/data/splits/exploratory_lineage_st_seed42/` (các file giống mục [Các file được tạo](#các-file-được-tạo)), seed 42, tìm 100.000 ứng viên:

| Tập | Genome | Cặp MIC | Số nhóm ST | Số thuốc có mẫu |
|---|---|---|---|---|
| train | 1.140 | 22.107 | 45 | 20 |
| validation | 163 | 3.155 | 8 | 20 |
| test | 327 | 6.336 | 96 | 20 |

Tỷ lệ genome 69,9/10,0/20,1% và tỷ lệ cặp MIC 70,0/10,0/20,1%. Đã kiểm tra `genome_splits.tsv`: không ST nào xuất hiện ở hơn một tập.

**Giới hạn cần đọc cùng kết quả:**

- ST307 (575 genome) và ST258 (401 genome) cùng nằm trong train, chiếm khoảng 86% train và 60% toàn cohort; hai dòng này quá lớn để vào test. Test vì thế gồm chủ yếu các dòng nhỏ (ví dụ ST280, ST13); validation gồm 8 ST, trong đó ST16 (87) và ST15 (55) chiếm phần lớn.
- Chưa kiểm tra phân bố carbapenemase và nhãn MIC giữa các tập. ST258 thường mang KPC và nằm toàn bộ ở train, nên test có thể có rất ít mẫu carbapenemase dương; cần kiểm tra trước khi huấn luyện hoặc diễn giải kết quả.
- Điểm tối ưu chỉ dựa trên số genome và số cặp MIC, không dùng nhãn. Chưa thử seed khác; nếu thử thì chọn theo tiêu chí phân bố đã định trước, không theo điểm mô hình trên test.
- Nhóm pilot vẫn bị loại khỏi test theo ST của chúng; script tính nhóm pilot theo `group_id` của bảng đang dùng.
- Trong `run_metadata.json`, SHA-256 bảng nhóm được ghi dưới đường dẫn tạm của lượt chạy; nội dung file đó giống hệt `st_groups_for_split.tsv` hiện lưu trong repo.
- Split vẫn là `exploratory_not_final`: nhóm ST chưa được khóa chính thức và chưa kết hợp với ràng buộc gần trùng. Khi huấn luyện trên split này, phải xây lại gene family/reference từ train mới (xem [kế hoạch](KE_HOACH_DO_AN.md)).

## Chạy sau khi chốt QC và nhóm

Cập nhật manifest và bảng MIC với `genome_eligible`/`eligible_mic` là `true` hoặc `false`, thay cho `pending`. Chốt bảng nhóm cho toàn bộ ID trong manifest, bao gồm cả mẫu pilot; mỗi ID xuất hiện đúng một lần với `group_id` không rỗng. Dùng đường dẫn bảng nhóm đã chốt trong `--groups`, và xác nhận rằng nó đã được rà soát bằng `--groups-finalized`:

```bash
/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python mic_gnn/scripts/split_grouped_mic.py \
  --groups /DUONG_DAN/DEN/NHOM_DA_CHOT.tsv --groups-finalized \
  --device cuda:0 --seed 42 --candidates 100000 --batch-size 2048 \
  --output mic_gnn/data/splits/final_seed42
```

Thay đường dẫn nhóm bằng file đã chốt. `--groups-finalized` là xác nhận của người chạy, không tự chứng minh tính đúng đắn của nhóm. Script từ chối trạng thái QC đang chờ trong chế độ này. Với split giữ riêng dòng, bảng nhóm đã chốt nên kết hợp ST và nhóm gần trùng. Rà soát `split_summary.tsv` và `drug_summary.tsv`, xác định có đủ mẫu cho các thuốc cần đánh giá, rồi khóa split trước khi huấn luyện/đánh giá test.

## Các file được tạo

- `genome_splits.tsv`: tập và nhóm của từng genome có ít nhất một MIC hợp lệ.
- `group_splits.tsv`: tập, kích thước genome/cặp và cờ nhóm pilot.
- `mic_splits.tsv`: tập của từng khóa genome–thuốc; ghép lại với `mic_targets.tsv` để lấy MIC.
- `split_summary.tsv`: số genome, cặp, nhóm và số thuốc trong từng tập.
- `drug_summary.tsv`: số cặp theo thuốc và tập, kể cả các ô bằng 0.
- `observation_summary.tsv`: số cặp exact/censored theo tập.
- `run_metadata.json`: trạng thái thử/chờ chốt, seed, thiết bị, số ứng viên, điểm và SHA-256 của từng file đầu vào; danh sách genome không có MIC đủ điều kiện.

Script từ chối ghi đè thư mục đã có. Cùng đầu vào, seed, thiết bị, phiên bản PyTorch và batch size cho kết quả lặp lại trong cùng môi trường; CPU và GPU hoặc batch size khác có thể sinh ứng viên khác. Kiểm tra lại mọi nhóm, đặc biệt nhóm pilot và các nhóm quá lớn, trước khi coi split là chính thức.
