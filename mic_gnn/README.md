# mic_gnn: dữ liệu, xử lý genome và mô hình

Giải thích phương pháp: [01](../docs/01_BAI_TOAN_DU_LIEU.md), [02](../docs/02_XU_LY_GENOME_DAC_TRUNG.md), [03](../docs/03_MO_HINH_DANH_GIA.md). README này chỉ ghi file và lệnh của `data/` và `scripts/`.

## Dữ liệu (`data/`)

| File | Nội dung |
|---|---|
| `manifests/sample_manifest.tsv` | Một dòng/genome: đường dẫn, SHA-256, `genome_eligible`, lý do loại |
| `targets/mic_targets.tsv` | Một dòng/cặp genome–thuốc: MIC gốc, kiểu quan sát, cận log₂, `eligible_mic` |
| `targets/antibiotic_catalog.tsv`, `mic_target_rules.json` | Danh mục 20 thuốc, quy tắc parse và thuốc phối hợp |
| `targets/mic_preprocessing_rules.md` | Quy tắc tiền xử lý chi tiết |
| `targets/sir_labels.tsv`, `sir_breakpoints.tsv` | Nhãn S/I/R có sẵn, ngưỡng CLSI 2017 (cho VME/ME) |
| `targets/mic_target_conflicts.tsv` | Cặp trùng khóa (hiện chỉ có header) |
| `sources/source_table_S3.xlsx`, `previous_meropenem_I.tsv` | Bảng S3 nguồn để đối chiếu; 115 ID meropenem I của hướng cũ |
| `splits/<tên>/` | Các split (xem tài liệu 01, mục 5) |

`pre_qc_target_eligible=true` chỉ nghĩa là đã ghép genome và parse được. `log2_mic` chỉ có ở exact; nhãn có dấu dùng `log2_lower`/`log2_upper` (`-inf`/`inf` là không giới hạn).

## Lệnh

```bash
python mic_gnn/scripts/build_mic_targets.py       # tạo nhãn; cần openpyxl; đọc ~9 GB genome để tính hash
python mic_gnn/scripts/validate_mic_targets.py
python mic_gnn/scripts/build_sir_labels.py         # nhãn S/I/R từ /media/data/biodataset/KlebsiellaPneumoniae/Labels/
python mic_gnn/scripts/make_lineage_st_groups.py   # bảng nhóm ST cho split giữ riêng dòng
/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python mic_gnn/scripts/split_grouped_mic.py \
    --exploratory --device cuda:0 --seed 42 --candidates 100000 --batch-size 2048 \
    --output mic_gnn/data/splits/<thu_muc_moi>   # thêm --groups <bảng nhóm> để chia theo ST
```

`build_mic_targets.py` dừng nếu `data_map.csv`/S3 đổi hash và từ chối ghi đè manifest đã có quyết định QC. `split_grouped_mic.py` không ghi đè thư mục đã có; chế độ cuối cần `--groups <bảng đã chốt> --groups-finalized`.

Script `genome_*` trong `scripts/` thuộc bước xử lý genome: xem [genome_processing](genome_processing/README.md).
