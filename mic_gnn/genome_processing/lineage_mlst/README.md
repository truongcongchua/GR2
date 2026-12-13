# lineage_mlst: gán dòng MLST

Kleborate 3.1.3, module `klebsiella_pneumo_complex__mlst`, chạy trên 1.636 genome (không dùng GPU). Sau đó loại 6 mẫu `2LV/3LV` (`573.13072`, `573.13273`, `573.13325`, `573.13804`, `573.13835`, `573.13916`), còn 1.630.

| File | Nội dung |
|---|---|
| `lineage_assignments.tsv` | Một dòng/mẫu; `st` và 7 allele giữ nguyên kết quả công cụ. `call_status`: `exact_st`, `closest_profile` (ví dụ `ST307-1LV`, **không** phải ST307 chính xác), `no_call` |
| `lineage_review.tsv` | 59 mẫu `closest_profile`/`no_call` để rà soát |
| `lineage_grouping_policy.tsv`, `lineage_grouping_summary.json` | Nhãn nhóm dùng để chia tập: 1.577 exact giữ ST; 52 mẫu `-1LV` gộp với ST gần nhất; `573.14412` (không gọi được ST, assembly phân mảnh) tự thành nhóm |
| `st_groups_for_split.tsv` | Bảng nhóm cho `split_grouped_mic.py --groups` |
| `run_metadata.json`, `batches/` | Phiên bản, hash database, kết quả gốc từng lô |

```bash
python mic_gnn/scripts/run_lineage_mlst.py          # tái dùng lô đã hoàn chỉnh
python mic_gnn/scripts/prepare_lineage_groups.py
python mic_gnn/scripts/make_lineage_st_groups.py    # không ghi đè file đã có
```
