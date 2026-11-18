# Inventory protein theo từng isolate

`build_inventory.py` tạo một dòng cho mỗi protein trong FAA Bakta của Nguyên, cho các mẫu có `genome_eligible=true` trong `species_assembly_review.tsv`. Cohort 1.630 mẫu đã được người nghiên cứu khóa ngày 05/11/2026; các cờ assembly hiện có vẫn được giữ. Quyết định này không khóa nhóm lineage hoặc split; xem [biên bản](../genome_processing/cohort_lock_2026-11-05.json). File nén `inventory_v1/samples/<sample_id>.tsv.gz` chứa trình tự amino acid, CDS, tọa độ GFF 1-based inclusive, strand, annotation, trạng thái mapping, quality mask và liên kết tới các kết quả biến thể có sẵn. ID duy nhất là cặp `(sample_id, protein_id)`; không gộp khi cùng STRING ID.

Kết quả `inventory_v1`: 1.630 isolate và 8.451.484 protein; 8.316.862 `not_submitted_existing_selection`, 104.202 `mapped_existing` và 30.420 `selected_unmapped`. Có 105.075 protein nối được provenance biến thể v2; không có protein FAA nào thiếu CDS FFN hoặc CDS GFF, và không có CDS GFF thiếu FAA theo manifest. Các số này không thay thế QC assembly.

`manifest.tsv` chứa số lượng và SHA-256 của các nguồn từng mẫu; `metadata.json` ghi nguồn, hash bảng QC và kết quả biến thể. Tệp mẫu thiếu một nguồn bắt buộc hoặc có protein FAA không khớp ID CDS GFF sẽ làm chương trình dừng; số CDS GFF không có FAA được báo trong manifest. FAA/FFN/GFF lấy từ Bakta v1.12.0/database v6.0; thông tin phiên bản gốc nằm trong GFF của từng mẫu. Các nguồn ở đường dẫn ngoài repository, vì vậy bản inventory nén lưu cả trình tự và tọa độ.

Trạng thái mapping kế thừa kết quả HuyDD cho tập AMR/VF đã chọn: `not_submitted_existing_selection`, `selected_unmapped`, `selected_no_mapping_record`, `mapped_existing`. Mapping này không phải kết quả tìm STRING cho toàn bộ protein, không áp ngưỡng mới và không chứng minh tương đương chức năng. `mapping_details` giữ các dòng hit gốc; việc không có hit không chứng minh gene vắng mặt.

`gene_annotation` là gene symbol Bakta, không tự suy thành family hay allele; `gene_family` và `known_allele` để trống với trạng thái `unresolved`. Kết quả AMRFinder/VFDB của HuyDD có tọa độ trên tên contig khác Bakta, do đó cần đối chiếu trình tự contig trước khi nối theo vị trí. Bảng liên kết AMRFinder bên dưới đã đối chiếu contig cho các lời gọi đủ điều kiện; việc phân loại family và gán allele vào schema inventory vẫn chưa hoàn tất. Đây là thiếu sót có chủ ý về bằng chứng, không biểu thị không có family/allele.

Chỉ các protein đã có trong `baselines/m6_variant_features_v2/sequence_provenance.tsv` mới được gắn `existing_node_comparison`. Event chi tiết nối bằng `(sample_id, protein_id, node)` với `baselines/m6_variant_features_v2/variant_events.tsv`; reference tương ứng nằm trong `references.json`. Reference hiện theo STRING node hoặc porin và lấy từ train, không phải reference family được xác nhận. `not_computed` không có nghĩa là không có biến thể. Không có event cũng không chứng minh chuỗi giống reference nếu alignment không rõ hoặc reference không có. Nguồn FAA/FFN được kiểm tra hash khớp với nguồn tính variant trước khi nối.

`quality_mask` gồm các cờ kiểm tra đơn giản và trạng thái kiểm tra của pipeline variant hiện có; rỗng không có nghĩa đạt QC toàn diện. `near_contig_edge_30bp` là cờ rà soát, không chứng minh truncation. Translation và alignment chưa kiểm tra được ghi `unknown`. Protein được annotation nhiều lần là các bản ghi riêng, **không phải phép đo plasmid copy number**.

Chạy lại vào thư mục mới:

```bash
python mic_gnn/protein_inventory/build_inventory.py --output mic_gnn/protein_inventory/inventory_new
```

Sau khi đối chiếu, `amrfinder_exact_links.tsv` có 45.473 lời gọi trên 44.605 protein thuộc 1.630 isolate, trong đó 6.154 lời gọi có phương pháp `ALLELEX`. Có 10.980 lời gọi không nối được theo quy tắc bảo thủ và cần rà soát; lời gọi gốc vẫn nằm trong nguồn AMRFinder. Đây là bảng bổ sung nối `(sample_id, protein_id)` với lời gọi AMRFinder, bao gồm `element_symbol`, phương pháp và reference. Liên kết yêu cầu contig assembly gốc và Bakta có trình tự giống hệt và duy nhất, tọa độ CDS khớp chính xác hoặc chỉ khác một codon kết thúc đã kiểm chứng, cùng strand. Các phương pháp như `ALLELEX` cung cấp bằng chứng allele ở mức lời gọi AMRFinder; không tự gán mọi `element_symbol` thành allele. Bảng này có thể có nhiều lời gọi trên một protein; không có dòng nối không chứng minh không có AMR. Nguồn và hash nằm ở `amrfinder_link_sources.tsv`. Các liên kết này không thay thế bước xác định family và so sánh với reference family cho toàn bộ inventory.

Có thể tạo lại bảng nối vào thư mục mới bằng `python mic_gnn/protein_inventory/link_amrfinder.py --output <thu_muc_moi>`. Script hỗ trợ `--offset` và `--limit` để chia lô; [merge_amrfinder.py](merge_amrfinder.py) hợp nhất tám lô theo cấu hình đã dùng cho `inventory_v1`. Hai script hợp nhất kiểm tra đủ cohort và hash QC, và yêu cầu thư mục đích tương ứng chưa có các tệp đầu ra.

## Family theo split

Pipeline gán family độc lập STRING và giữ feature trình tự từng protein: [gene_family/README.md](../gene_family/README.md). Đây là bước chuẩn bị thử nghiệm; inventory v1 và graph pilot hiện chưa được cập nhật bằng kết quả family, và cần pangenome xây riêng trên train trước khi chạy trên cohort.
