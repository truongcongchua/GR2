# Tham khảo

Tài liệu nền, không thuộc luồng chính ([README](../../README.md) → [01](../01_BAI_TOAN_DU_LIEU.md) → [02](../02_XU_LY_GENOME_DAC_TRUNG.md) → [03](../03_MO_HINH_DANH_GIA.md) → [04](../04_KET_QUA.md) → [05](../05_HUONG_TIEP_THEO.md)).

| File | Nội dung |
|---|---|
| [huong_do_thi_AMR_klebsiella.md](huong_do_thi_AMR_klebsiella.md) | Tra cứu tài liệu đợt 1 (2/12/2026): bốn hướng đồ thị AMR, bằng chứng ngoài cho từng hướng |
| [do_thi_thay_G1_AMR.md](do_thi_thay_G1_AMR.md) | Tra cứu tài liệu đợt 2 (2/12/2026): ba ứng viên thay G1 |
| [ghi_chu_goc/](ghi_chu_goc/) | Ghi chú thô (tiếng Anh) của hai báo cáo trên, kèm đầy đủ đường dẫn nguồn |
| [nghi_van_cnn_10mer.md](nghi_van_cnn_10mer.md) | Nghi vấn về CNN trên bảng 10-mer của Ryu 2024 và danh sách phép kiểm đề xuất (chưa chạy) |
| [do_do_xep_hang_node.md](do_do_xep_hang_node.md) | Các độ đo xếp hạng node protein A–F (Idea 9) |
| [de_xuat_goc_T2.md](de_xuat_goc_T2.md) | Đề xuất đồ án bản đầu (chỉ meropenem), giữ để đối chiếu phạm vi |
| [papers/](papers/) | PDF: Ryu 2024 và một tài liệu GNN tham khảo |

**Quy ước độ tin cậy trong hai báo cáo tra cứu:** **[ĐÃ XÁC MINH]** = đã mở và đọc trang nguồn; **[ĐOẠN TRÍCH]** = chỉ thấy trong kết quả tìm kiếm, con số chưa kiểm; **[SUY LUẬN]** = lập luận của người tổng hợp, không có nguồn. Mỗi chủ đề chỉ tìm khoảng 15–20 lần, nên "không tìm thấy" không chứng minh một hướng thất bại.

**Kết luận chung của hai báo cáo:** không ứng viên nào có tiền lệ công bố trực tiếp cho dự đoán MIC ở *K. pneumoniae* với allele hoặc dòng chưa gặp, và không bài genome-GNN AMR nào báo cáo đối chứng "không cạnh" hay "cạnh xáo trộn". Các nguồn hay được trích lại:

| Nguồn | Dùng để nói gì |
|---|---|
| Nguyen 2018 (Sci Rep), trích lại trong Ryu 2024 | Mốc XGBoost trên **cùng bộ dữ liệu**: EA 92%, VME 3,1%, ME 3,7% (10 fold ngẫu nhiên) |
| Brinda 2020 (Nat Microbiol) | Dự đoán theo láng giềng genome được chấp nhận, nhưng dựa vào tương quan cấu trúc quần thể; bỏ phiếu trắng khi không có họ hàng gần |
| Lüftinger 2021 (PMC7917081) | CV ngẫu nhiên lạc quan hơn CV theo Mash trung bình 4,45 điểm; fold Mash vẫn chưa loại hết lạc quan |
| Fistarol (PMC12708672) | Đặc trưng nội dung gene chịu được giữ ngoài cả nhánh (macro-F1 0,875–0,904) tốt hơn hẳn SNP (0,557–0,638) |
| Yu, Wheeler, Barquist 2025 (PLOS Biol) | Thiết kế gắn kháng thuốc với phát sinh loài làm AUC tụt mạnh; thêm dữ liệu không chữa được |
| Lam 2021 (Kleborate, PMC8263825) | Phân loại cơ chế đã chạy thật; KPC/NDM đạt MIC cao kể cả porin hoang dã, OXA/VIM cần mất porin |
| AMRFinderPlus wiki | Cây gene có `parent_node_id`; allele lạ **đã** được tự động lùi về nút cha |
| Tsang 2024 | 37 allele SHV được phân loại lại (21 về hoang dã): SHV phải xét ở mức allele, không phải mức họ |
| HGAT-AMR (PMC8575050) | GNN phân cấp gần nhất (lao): chỉ thắng hồi quy logistic ở 2/4 thuốc |
| Pataki 2020 (PMC7490380) | Hồi quy tuyến tính trên 4 đặc trưng quinolone đạt R² 0,918 so với 0,932 của rừng ngẫu nhiên |
| Marcusson 2009 | parC S80I một mình không đổi MIC, nhưng trên nền gyrA thì nâng hơn 40 lần (tương tác thật) |
| Tran & Klau 2025 | Trên GDSC/DepMap, mô hình đa-omics và đồ thị gần như không hơn mốc đơn giản; nhãn IC50 nhiễu giới hạn mức cải thiện |
| DomainBed, Group DRO, TableShift, TabR/ModernNCA | ERM tinh chỉnh kỹ đã ngang các phương pháp tổng quát hóa miền; truy hồi mất lợi thế khi phân phối dịch chuyển |
