# gene_status: trạng thái gene carbapenemase (thăm dò)

`build_gene_status.py` dựng bảng isolate × gene từ kết quả AMRFinderPlus cho panel nhỏ `blaKPC`, `blaNDM`, `blaVIM`, `blaIMP` và allele `blaOXA-48` (chưa phủ cả họ OXA-48, porin hay panel cuối).

- `present`: có hit khớp panel, không partial, cách mép contig ≥ 100 bp.
- `unknown`: chỉ có hit partial, sát mép, tọa độ lỗi, hoặc mẫu thiếu dữ liệu/không qua QC.
- `not_detected`: chạy hợp lệ, không có hit. `quality_mask` = 1 cho `present`/`not_detected`, 0 cho `unknown`.

```bash
python mic_gnn/gene_status/build_gene_status.py --output mic_gnn/gene_status/<run_moi> --device cpu
```

Đầu ra: `panel.tsv`, `gene_states.tsv`, `evidence.tsv`, `sample_summary.tsv`, `metadata.json`. Kết quả hiện có: `run_20261029/`.
