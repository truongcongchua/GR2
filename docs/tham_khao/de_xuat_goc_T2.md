> **Ghi chú 11/11/2026:** đây là đề xuất đề tài ban đầu, giữ nguyên để tra cứu. Đồ án hiện mở rộng từ meropenem sang **toàn bộ 20 kháng sinh** của bộ dữ liệu; câu hỏi về mạng protein theo từng chủng và đánh giá trên dòng chưa gặp vẫn giữ. Xem [tài liệu luồng chính](../../README.md#đọc-theo-thứ-tự).

Research question mạnh nhất mình đề xuất: T2-v2

Does Isolate-Specific, Variant-Aware Protein Interaction Modeling Improve Cross-Lineage Meropenem MIC Prediction in Klebsiella pneumoniae?

Tên tiếng Việt: Nghiên cứu biểu diễn mạng tương tác protein có xét biến thể di truyền theo từng chủng nhằm cải thiện dự đoán MIC meropenem trên các dòng Klebsiella pneumoniae chưa gặp.

Đây là phiên bản nâng cấp của T2. Nó khác với đề tài “Sử dụng GCN dự đoán MIC dựa trên PPI” trong báo cáo trước.

Câu hỏi nghiên cứu chính

Khi dự đoán MIC của meropenem cho một chủng K. pneumoniae thuộc dòng di truyền chưa gặp, liệu việc kết hợp trạng thái gene/protein đặc thù của chủng với mạng tương tác protein có cải thiện khả năng tổng quát hóa so với các mô hình chỉ dùng ARG, biến thể gene hoặc topology PPI cố định?

Mình chọn formulation này vì nó kết hợp ba vấn đề có cơ sở nghiên cứu:

- Genomic variation: Các chủng có thể mang cùng gene kháng thuốc nhưng khác về allele, cấu trúc porin hoặc yếu tố di truyền khác.

- Biological interactions: Mức kháng có thể phụ thuộc vào sự phối hợp của nhiều yếu tố di truyền, không chỉ sự hiện diện của từng gene.

- Generalization: Mô hình học được các quan hệ có ý nghĩa sinh học có thể tổng quát hóa tốt hơn mô hình ghi nhớ các kiểu gene gắn với dòng vi khuẩn.

Chẳng hạn, nghiên cứu proteogenomics năm 2025 đã quan sát thấy sự kết hợp giữa số bản sao plasmid mang blaOXA-48 tăng và mất OmpK36 có thể góp phần tạo MIC carbapenem cao ở K. pneumoniae.

PubMed

Đây là động cơ sinh học, không phải bằng chứng rằng GNN hoặc mạng STRING có thể học được đúng tương tác đó.

3. Tính mới thực sự nằm ở đâu?

Đầu tiên phải đối chiếu với hai paper rất gần.

Paper Đã làm gì? T2-v2 cần làm khác

GeneBac (2024) Dùng trình tự DNA và tương tác gene; dự đoán MIC, nghiên cứu cả biến thể chưa gặp.

bioRxiv Không thể nhận “gene interaction + variant-aware MIC” là mới. Phải chứng minh thiết kế biological prior cụ thể và đánh giá khác biệt với GeneBac.

Vijayakumar & Ramaiah (2026) Phân tích 350 genome K. pneumoniae, phát hiện các gene, biến thể porin liên quan đến kháng meropenem.

Frontiers Không thể nhận các kết hợp carbapenemase–porin là phát hiện mới chỉ từ feature importance. Phải kiểm chứng giá trị dự đoán bổ sung của representation.

Vì vậy, T2-v2 chỉ có novelty tương đối mạnh nếu đóng góp ở cách mô hình hóa thông tin tương tác theo từng isolate và chứng minh được giá trị bổ sung của nó.

Điểm khác biệt quan trọng: Không sử dụng PPI graph như một tập cạnh cố định mà mặc nhiên coi mọi tương tác có vai trò như nhau ở tất cả các chủng.

Thay vào đó, có thể nghiên cứu mô hình dùng một đồ thị tham chiếu sinh học, rồi cho thông tin biến thể của từng chủng điều kiện hóa quá trình truyền thông tin trên các cạnh.

Phương pháp AI có thể đề xuất

Genome của từng isolate

Gene presence / absence, allele, variant, protein features

Isolate-Specific Node Encoder

Biểu diễn protein của từng chủng

Biological Graph Prior

STRING associations và evidence scores

Variant-Conditioned Graph Message Passing

Điều kiện hóa mức ảnh hưởng của cạnh theo trạng thái các node trong isolate

Graph Pooling + MIC Prediction Head

Dự đoán các mức log₂(MIC)

Có thể xây dựng một phiên bản thử nghiệm:

\[

\alpha_{uv}^{(i)}

=

\sigma\left(

f_\theta(h_u^{(i)},h_v^{(i)},s_{uv})

\right)

\]

Trong đó:

- \(h_u^{(i)}\) là đặc trưng của protein \(u\) trong isolate \(i\).

- \(s_{uv}\) là độ tin cậy của quan hệ protein \(u,v\).

- \(\alpha_{uv}^{(i)}\) là trọng số truyền thông tin phụ thuộc vào trạng thái của isolate.

Công thức này là một đề xuất kiến trúc để thử nghiệm, không phải một thuật toán được chứng minh là mới. Về bản chất, việc điều kiện hóa cạnh có quan hệ rất gần với attention/message-passing GNN đã có. Novelty chỉ hình thành nếu bạn có cơ chế sử dụng thông tin biến thể và biological prior khác biệt, được xác minh qua đối chứng.

Ngoài ra, STRING cung cấp cả quan hệ chức năng trực tiếp và gián tiếp; confidence score không biểu diễn cường độ tương tác hay mức thay đổi hoạt tính protein.

STRING Help

Do đó, trọng số học được cũng không được diễn giải thành tương tác vật lý thực tế của chủng nếu chưa có bằng chứng thực nghiệm.

4. Ba research questions cho đề cương

Research question Giả thuyết cần kiểm chứng Bằng chứng cần có

RQ1 — Representation: Variant-aware graph có giúp hơn gene/allele features thông thường không? Tương tác giữa các yếu tố biến đổi bổ sung thông tin cho MIC So sánh XGBoost, MLP, GNN dùng cùng thông tin gene/allele

RQ2 — Topology: Biological PPI topology có giá trị thực sự không? Cạnh sinh học hữu ích hơn cạnh ngẫu nhiên có bảo toàn degree Real graph vs rewired graph, kiểm chứng nhiều lần

RQ3 — Generalization: Lợi ích đó có còn trên unseen lineages không? Biological prior giúp mô hình ít lệ thuộc vào lineage-specific correlations MLST/core-genome group-held-out, paired evaluation

Mình xem RQ2 + RQ3 là phần cốt lõi. RQ1 hỗ trợ kiểm tra phương pháp.

Nếu ba câu hỏi này cho kết quả có ý nghĩa, bạn có thể có một bài nghiên cứu về biological representation learning for robust MIC prediction, chứ không đơn thuần là triển khai GCN.

Nhưng nếu node features đã đủ dự đoán MIC và PPI không mang thêm thông tin, mô hình phức tạp hơn không được coi là có đóng góp tốt hơn.

5. Thiết kế thực nghiệm để thuyết phục phản biện

Với đề tài này, chỉ so sánh XGBoost với GCN là chưa đủ.

Model Mục đích

XGBoost + ARG Baseline trên gene kháng thuốc

XGBoost + gene/allele features Kiểm tra lợi ích từ bổ sung genotype

MLP/DeepSets cùng node features Đối chứng không sử dụng cạnh

GCN + static STRING graph Đối chứng graph không điều kiện hóa biến thể

GNN + degree-preserving rewired graph Kiểm soát ảnh hưởng thống kê của topology

GNN + variant-conditioned edges Phương pháp đề xuất

Cần giữ train/test split, nguồn feature và ngân sách tuning tương đương. Đánh giá chính nên dùng MIC MAE trên log₂, essential agreement, các lỗi phân loại S/R và kết quả riêng trên từng dòng di truyền.

Vấn đề quan trọng nhất là feature parity: Nếu proposed model được cung cấp protein sequences hoặc alleles nhưng XGBoost chỉ nhận binary ARG, kết quả tốt hơn không chứng minh được đóng góp của graph. Phải xây cả baseline phi đồ thị có quyền truy cập cùng thông tin.

Nên mở rộng tới ít nhất một cohort độc lập không trùng isolate và, nếu dữ liệu cho phép, thêm một kháng sinh liên quan để kiểm tra khả năng khái quát. Chỉ một cohort meropenem có thể đủ cho luận văn nhưng sẽ hạn chế sức thuyết phục của một bài báo.