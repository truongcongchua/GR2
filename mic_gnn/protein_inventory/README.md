# protein_inventory: danh sách protein theo isolate

Phương pháp: [tài liệu 02, mục 2](../../docs/02_XU_LY_GENOME_DAC_TRUNG.md#2-protein-và-nối-kết-quả-amrfinder).

Một dòng mỗi protein Bakta (v1.12.0, database v6.0) của 1.630 isolate: **8.451.484 protein**. Khóa `(sample_id, protein_id)`; không gộp protein cùng STRING ID; số bản ghi không phải số bản sao plasmid.

| Đầu ra (`inventory_v1/`, không nằm trong git) | Nội dung |
|---|---|
| `samples/<id>.tsv.gz` | Trình tự aa, CDS, contig, tọa độ 1-based, strand, `gene_annotation`, `product`, trạng thái mapping STRING, liên kết biến thể v2, `quality_mask` |
| `manifest.tsv`, `metadata.json` | Số lượng, SHA-256 nguồn, hash bảng QC |
| `amrfinder_exact_links.tsv` | 45.473 lời gọi AMRFinder nối chính xác với 44.605 protein (contig giống hệt, tọa độ khớp hoặc chỉ khác codon kết thúc, cùng strand). 10.980 lời gọi không nối được |

Lưu ý:
- `gene_family`, `known_allele` trong inventory để trống (`unresolved`); family nằm ở [gene_family](../gene_family/README.md).
- Bảng nối chỉ có 2.597 dòng đột biến điểm; đọc đột biến điểm từ file AMRFinder thô `huydd/amrfinder_result_rawdata/result-txt/<id>_amr.txt`.
- Trạng thái mapping (`mapped_existing`, `selected_unmapped`, `selected_no_mapping_record`, `not_submitted_existing_selection`) kế thừa HuyDD; không có hit không chứng minh gene vắng mặt.

```bash
python mic_gnn/protein_inventory/build_inventory.py --output mic_gnn/protein_inventory/inventory_new
python mic_gnn/protein_inventory/link_amrfinder.py --output <thu_muc_moi>     # hỗ trợ --offset/--limit để chia lô
python mic_gnn/protein_inventory/merge_amrfinder.py ...                        # gộp 8 lô; thư mục đích phải chưa có đầu ra
```
