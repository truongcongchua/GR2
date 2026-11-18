# shared_encoder: đặc trưng protein, E1–E4 và hai nhánh A–D

Phương pháp: [tài liệu 02, mục 5](../../docs/02_XU_LY_GENOME_DAC_TRUNG.md#5-đặc-trưng-của-từng-protein-đầu-vào-encoder); kết quả: [tài liệu 03, mục 5.1](../../docs/03_MO_HINH_KET_QUA.md#51-giai-đoạn-chỉ-meropenem-lịch-sử-trước-11112026). Phần huấn luyện ở đây **chỉ dùng nhãn meropenem** (lịch sử); đầu vào `exploratory_seed42/` vẫn được mô hình đa thuốc dùng.

## Tạo đầu vào

```bash
PY=/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python     # cần Biopython và blastp/makeblastdb trong PATH
$PY -u mic_gnn/shared_encoder/prepare.py --stage corpus   --output mic_gnn/shared_encoder/exploratory_seed42
$PY -u mic_gnn/shared_encoder/prepare.py --stage families --output mic_gnn/shared_encoder/exploratory_seed42
$PY -u mic_gnn/shared_encoder/sequence.py --output mic_gnn/shared_encoder/exploratory_seed42
$PY -u mic_gnn/shared_encoder/features.py --output mic_gnn/shared_encoder/exploratory_seed42
$PY mic_gnn/shared_encoder/audit_inputs.py --inputs mic_gnn/shared_encoder/exploratory_seed42
```

`families` và `sequence` độc lập sau `corpus`. Đầu ra chính: `protein_graphs.pt` (family, allele, biến thể, chất lượng, cạnh STRING mỗi isolate), `samples/<id>.pt` (thứ tự `protein_ids`), `corpus.pt` (`family_names`), `sequence_embeddings.npy` (không nằm trong git).

Lựa chọn đã chốt trước khi xem validation:
- **Family:** membership Panaroo; thiếu thì khớp chính xác aa với thành viên train hoặc BLASTp vào reference train (≥ 90% / ≥ 80% / 1e-10); đồng điểm là ambiguous.
- **Allele:** chỉ lời gọi AMRFinder `ALLELEX`, coverage và identity 100%, có liên kết tọa độ; từ điển chỉ train.
- **Reference:** CDS train đã xác thực dịch phổ biến nhất (hòa thì SHA-256); là quy ước so sánh, không phải wild type.
- **Biến thể:** alignment toàn cục duy nhất, identity và coverage ≥ 80%, protein ≤ 4.000 aa; event aa, SNV nucleotide kể cả đồng nghĩa, indel nguyên codon; signed hash 128 chiều + thống kê vị trí.
- **CNN:** 3 Conv1D (kernel 5, dilation 1/2/4, width 64), tự giám sát che aa trên ≤ 60.000 chuỗi train duy nhất, 3 epoch, seed 42, rồi đóng băng; embedding 128 = mean ‖ max.
- **Cạnh STRING:** chiếu lên mọi cặp protein vật lý ở hai đầu, không gộp bản sao, kênh trùng lấy max.

## Huấn luyện (meropenem, lịch sử)

```bash
$PY -u mic_gnn/shared_encoder/train.py --inputs mic_gnn/shared_encoder/exploratory_seed42 --output mic_gnn/shared_encoder/runs/<moi>        # E1–E4
$PY mic_gnn/shared_encoder/report.py --inputs mic_gnn/shared_encoder/exploratory_seed42 --run mic_gnn/shared_encoder/runs/<moi>
$PY -u mic_gnn/shared_encoder/dual_train.py --inputs mic_gnn/shared_encoder/exploratory_seed42 --output mic_gnn/shared_encoder/runs/<moi> --device cpu   # A–D
$PY mic_gnn/shared_encoder/dual_report.py --run mic_gnn/shared_encoder/runs/<moi>
$PY -m unittest discover -s mic_gnn/shared_encoder -p 'test_*.py' -v
```

`dual_train.py` vẫn lọc `antibiotic_id == 'meropenem'`. Báo cáo: `runs/exploratory_seed42/REPORT.md`, `runs/dual_exploratory_seed42/REPORT.md`.

**Test thăm dò** (`holdout.py --stage collect|families|features|evaluate`, rồi `holdout_report.py`, thư mục đầu ra mới) dùng reference, CNN, scaler cố định từ train và ghi hash checkpoint trước khi đọc nhãn test. Kết quả `holdout_exploratory_seed42/REPORT.md` đã được xem, nên test này không còn độc lập.
