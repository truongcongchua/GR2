# Các độ đo để xếp hạng node trong isolate

Gợi ý chính: dùng độ đo **có nhãn, chỉ tính trên tập train**, rồi tạo node-set riêng cho từng isolate bằng cách lọc theo điểm đó. Độ đo thuần cấu trúc (degree, PageRank) nên dùng làm đối chứng, không nên dùng làm phương án chính.

## Vì sao độ đo thuần cấu trúc dễ thất bại ở đây

Các thí nghiệm trước của bạn cho thấy cạnh gần như giống nhau ở mọi isolate (46% cạnh STRING có mặt ở ≥ 90% isolate). Vì vậy:

- Một độ đo như "gen có nhiều cạnh nhất" sẽ cho gần như cùng một thứ hạng ở mọi isolate. Top-k khi đó thành một **danh sách cố định**, tương đương chọn đặc trưng toàn cục. Nó không mang thông tin riêng của từng mẫu.
- Một protein có degree cao thường là gen housekeeping nằm trong lõi (core genome), tức là kém thông tin về kháng thuốc. Đây cũng là lý do tài liệu pooling gọi cách chấm điểm chỉ bằng cấu trúc là đơn giản. Các nguồn tôi tìm được nói centrality (degree, PageRank, betweenness) bỏ qua thuộc tính node, còn SAGPool dùng cả đặc trưng lẫn cấu trúc.

Điều kiện cần là điểm phải thay đổi theo isolate hoặc theo thuốc, hoặc ít nhất phải mang thông tin về nhãn.

## Các nhóm độ đo đề xuất

| Nhóm | Độ đo | Thay đổi theo isolate? | Dùng nhãn? | Ghi chú |
|---|---|---|---|---|
| A. Cấu trúc | degree, PageRank, betweenness trên graph của isolate | Ít | Không | Đối chứng "ngây thơ" |
| B. Thống kê, tính trên train | mutual information hoặc χ² của gen có/không với S/I/R hoặc log₂ MIC; hệ số hồi quy L1 | Không điểm, nhưng tập lọc theo isolate (chỉ giữ gen isolate có) | Có | Rẻ, giải thích được, là baseline mạnh |
| C. Mô hình đã train | importance của XGBoost, SHAP trên mô hình tập (set model A) | Có (SHAP theo mẫu) | Có | Hướng pan-genome + XGBoost (Yang & Wu 2022) cho kết quả tốt hơn dùng toàn bộ gen hoặc chỉ gen AMR đã biết |
| D. Học được | attention (set model), gPool/TopKPool, SAGPool | Có | Có (gián tiếp) | Khớp với ý "node nào có attention nhiều nhất" của bạn |
| E. Tính hiếm | tần suất gen trong quần thể (IDF), gen accessory, loại gen lõi | Có (gen nào isolate mang) | Không | Giữ gen biến thiên, loại gen có ở mọi isolate |
| F. Prior sinh học | thuộc danh sách AMR đã biết (CARD, AMRFinder), hoặc cùng operon/gần locus kháng | Có | Không | Gần với "G3 tri thức cơ chế" |

Điểm hợp nhất có thể là `score = a·MI + b·IDF + c·prior`, nhưng nên so từng độ đo riêng trước.

## Ràng buộc cần tuân thủ

1. **Rò rỉ thông tin.** Mọi độ đo dùng nhãn (B, C, D) phải tính **chỉ trên train**, trong từng fold. Nếu tính trên toàn bộ dữ liệu thì validation bị lộ. Bạn đã có split giữ riêng dòng (lineage) nên tính điểm trong train của split đó.
2. **Chọn theo thuốc hay theo cả mô hình.** Điểm B/C tự nhiên là theo từng thuốc, nên graph sẽ khác nhau theo thuốc. Cần quyết định chọn theo từng thuốc hay lấy hợp (union) trên 20 thuốc. Theo quy tắc phạm vi, phải thử trên cả 20 thuốc, kể cả cơ chế không liên quan đến carbapenemase như gentamicin và tetracycline, những thuốc đang kéo VME.
3. **Chọn k.** Quét k ∈ {100, 250, 500, 1000}. Báo cáo cả VME và ME theo yêu cầu của người hướng dẫn.
4. **Xây graph mới.** Cạnh có thể là cạnh cũ giữa các node được giữ, hoặc cạnh học được như ở 1d. Nếu dùng cạnh cũ thì vẫn gặp vấn đề "cạnh hằng số", nên tôi nghiêng về cạnh học được.

## Đề xuất thí nghiệm

Giữ cố định mọi thứ khác (mô hình set-only A, đồ thị hậu xử lý, 20 thuốc) và chỉ đổi độ đo xếp hạng:

1. random-k (chặn dưới) và độ đo A (degree) làm đối chứng;
2. B (MI, train-only);
3. E + F (hiếm + prior);
4. C (SHAP của model A), sau đó D (attention) nếu C cho kết quả tốt.

Kỳ vọng của tôi: B/C thắng A và random rõ ràng. Nếu A xấp xỉ random, điều đó xác nhận chẩn đoán "cạnh hằng số".

Tôi chưa chạy gì. Nếu bạn đồng ý hướng này, tôi sẽ viết một script xếp hạng trong `mic_gnn/multidrug/` (đầu vào là inventory protein của isolate, đầu ra là điểm theo từng độ đo), cùng thí nghiệm sweep k trên cả 20 thuốc. Tôi cũng có thể viết thành file idea riêng như các file "Idea 1a/1d/8". Bạn muốn làm theo hướng nào?

Sources:
- [Structure-Feature based Graph Self-adaptive Pooling](https://arxiv.org/pdf/2002.00848)
- [Pooling in Graph Convolutional Neural Networks](https://arxiv.org/pdf/2004.03519)
- [A Comprehensive Survey on Deep Graph Representation Learning](https://arxiv.org/pdf/2304.05055)
- [TopKPool and SAGPool: Sparse Graph Pooling](https://alessioborgi.github.io/blog/gnn/topkpool-sagpool/)
- [PINE: Pipeline for Important Node Exploration in Attributed Networks](https://arxiv.org/html/2512.07244v1)
- [Graph sparsification survey (arXiv 2402.01242)](https://arxiv.org/html/2402.01242v1)
- [Enhancing predictions of AMR by expanding the resistance gene repertoire using pan-genome feature selection](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9011928/)
- [CVFS: Cross-Validated Feature Selection for AMR biomarkers](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9842539/)