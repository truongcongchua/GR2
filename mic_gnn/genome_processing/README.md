# genome_processing: QC, định loài, Mash, MLST

Phương pháp và số liệu: [tài liệu 01, mục 4](../../docs/01_BAI_TOAN_DU_LIEU.md#4-qc-genome-và-cohort).

## Kết quả (bảng nhỏ nằm trong git)

| File | Nội dung |
|---|---|
| `assembly_metrics.tsv`, `assembly_summary.json` | Chiều dài, số contig, N50, số N, hash của 1.667 genome |
| `species_all/species_and_qc.tsv` | Kleborate 3.1.3: loài, mức khớp, cảnh báo |
| `species_assembly_review.tsv`, `species_qc_summary.json` | Quyết định loài (`excluded`/`in_scope`) và cờ assembly |
| `cohort_lock_2026-11-05.json` | Quyết định khóa cohort 1.630 genome |
| `mash_pairs_le_0.001.tsv`, `mash_provisional_groups.tsv`, `mash_summary.json` | Cặp gần trùng và nhóm Mash |
| `identical_contig_sets.tsv` | Kiểm tra trùng tập contig (không có) |
| `lineage_mlst/` | MLST (xem [README](lineage_mlst/README.md)) |
| `pilot_selection.tsv`, `qc_extremes.tsv` | 30 mẫu pilot và 6 mẫu cực trị để rà soát |
| `database_sha256.tsv`, `execution_policy.json`, `env_*_explicit.txt` | Phiên bản database, cấu hình chạy, danh sách gói môi trường |

Môi trường công cụ (`env_core`, `env_amr`, `env_kleborate`), database (`db/`), annotation (`annotation_amr/`) không nằm trong git.

## Script (`mic_gnn/scripts/`)

| Script | Việc |
|---|---|
| `genome_assembly_qc.py` | Đo assembly. **Chưa chạy lại nguyên trạng**: còn trỏ `genome_metadata.tsv` và ghi đè bảng cũ |
| `genome_species_all.py`, `genome_collect_species.py` | Kleborate theo lô ≤ 100 mẫu, gom kết quả |
| `apply_species_qc.py` | Đánh dấu loại theo loài, ghi cờ assembly (ghi vào bảng, không chạy lại khi đang sửa QC tay) |
| `genome_mash_groups.py`, `genome_identical_sequences.py` | Nhóm Mash liên thông, trùng tập contig |
| `run_lineage_mlst.py`, `prepare_lineage_groups.py` | MLST và bảng nhóm dòng |
| `genome_continue.py`, `genome_pilot_*.py`, `genome_full_analysis.py`, `resume_annotation_amr.py` | Lượt Prokka + AMRFinderPlus "phần 2" (lịch sử) |

## Chính sách QC

- Chỉ *K. pneumoniae* `strong` được xét tiếp; `weak`, `unknown`, loài khác bị đánh dấu loại, không xóa file hay dòng MIC.
- Cờ assembly (N50 < 10 kb, > 1.000 contig, kích thước ngoài khoảng, base mơ hồ) là cờ rà soát, không tự loại.
- Chỉ kết luận "không phát hiện" khi công cụ và database đúng phiên bản chạy thành công trên đầu vào đủ chất lượng. Lời gọi AMRFinder sát mép contig (≤ 30 bp) hoặc coverage < 90% cần xem kỹ.
- SHA-256 giống nhau chỉ chứng minh file trùng; khác hash không chứng minh hai genome độc lập.
