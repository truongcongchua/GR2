# Đồ thị bối cảnh gene (G1)

Đồ thị G1 trong [kế hoạch đồ án](../../docs/KE_HOACH_DO_AN.md#bước-3--xây-mô-hình-và-đối-chứng): mỗi isolate là một đồ thị mà node là protein, cạnh nối các gene kề nhau trên cùng contig. Cạnh không dùng STRING, family, allele hay nhãn, nên không phụ thuộc split.

## Cấu trúc

- Node: mọi protein vật lý của isolate, cùng thứ tự với `shared_encoder/exploratory_seed42/samples/<id>.pt` và `protein_graphs.pt` (đã kiểm tra tập protein ID khớp inventory).
- Cạnh: hai gene trên cùng contig có thứ tự tọa độ cách nhau không quá `k` (mặc định 3), hai chiều. Đặc trưng cạnh: `rank_distance/k`, `log1p(gap_bp)/log(1e4)`, `same_strand`, `source_upstream_of_destination`.
- Đặc trưng node: `left_context/k` và `right_context/k`, cho biết phía mỗi bên còn bao nhiêu láng giềng trên contig (tối đa k). Gene sát đầu hoặc cuối contig có giá trị thấp, để mô hình phân biệt “bối cảnh bị cắt vì assembly” với “không có láng giềng”.
- Chỉ train và validation của split thăm dò; không đọc test.
- **Tài liệu lịch sử (G1 v1, chỉ meropenem).** Từ 11/11/2026 mọi nghiên cứu chạy trên cả 20 kháng sinh; bản G1 v2 và kết quả đa thuốc ở [../multidrug/README.md](../multidrug/README.md). Không dùng số liệu dưới đây để so với kết quả đa thuốc.
- **Chỉ nhãn meropenem** (lượt 11/11/2026, trước khi đồ án chuyển sang 20 kháng sinh). Kết luận dưới đây chưa áp dụng cho thuốc khác; cần chạy lại với head đa thuốc.

## Cách chạy

```bash
PY=/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python
$PY mic_gnn/context_graph/build_context_graph.py --output mic_gnn/context_graph/k3_seed42 -k 3   # khoảng 2 phút, 10 worker
$PY mic_gnn/context_graph/describe_neighbourhoods.py --graphs mic_gnn/context_graph/k3_seed42
$PY -u mic_gnn/context_graph/train_context.py --context mic_gnn/context_graph/k3_seed42 \
    --output mic_gnn/context_graph/runs/g1_k3_seed42 --modes set_only no_edges shuffled real
$PY mic_gnn/context_graph/analyze_runs.py --run mic_gnn/context_graph/runs/g1_k3_seed42
```

Thư mục đầu ra phải mới. `metadata.json` ghi hash nguồn và hash mã dựng đồ thị.

## Bốn cấu hình đối chứng

Cùng encoder, nhánh tập, head, loss, ngân sách (lr 0,001, batch 16, tối đa 120 epoch, patience 20) và seed 42–44. Nhánh thứ hai chạy trên **toàn bộ** protein của isolate, không chỉ protein map STRING.

| Cấu hình (tên trong code) | Nhánh thứ hai | Kiểm tra điều gì |
|---|---|---|
| Chỉ nhánh tập (`set_only`) | Không có | Mốc |
| Không cạnh (`no_edges`) | Có, nhưng mỗi gene xử lý riêng, không truyền tin | Chỉ thêm tham số thì có giúp không |
| Cạnh xáo trộn (`shuffled`) | Có cạnh, nhưng danh tính gene bị hoán vị ngẫu nhiên trong từng isolate | Cấu trúc đồ thị tự nó có giúp không khi láng giềng bị sai |
| Cạnh thật (`real`) | Có cạnh bối cảnh gene thật | Bối cảnh gene thật có ích không |

Kết luận về tác dụng của bối cảnh chỉ lấy từ so sánh **cạnh thật** với **không cạnh** và **cạnh xáo trộn**, không phải với chỉ nhánh tập.

## Kết quả mô tả láng giềng

Xem [neighbourhood_description.json](k3_seed42/neighbourhood_description.json). Trên 1.306 isolate train/validation:

- **Carbapenemase** (KPC/NDM/OXA-48, 464 bản ghi, mỗi isolate một): 99,4% có phần tử di động (`tnp`, `tnpA`, `istB`) trong cửa sổ láng giềng; bối cảnh đầy đủ hai phía ở 90,1%. Chỉ có 40 dạng láng giềng khác nhau, và hai dạng chính (239 và 143 bản ghi) là cùng một cấu trúc `tnpA – tnp – istB – tnp – tnp – DUF305` theo hai chiều ngược nhau.
- **Họ OmpK35 và OmpK36**: bối cảnh là các gene nhiễm sắc thể bảo tồn (OmpK35: `aspC, gloC, asnS, lrp, ycbK, dpaL`; OmpK36: `rcsC, rcsB, rcsD, apbE, ada, alkB`), gần như không có phần tử di động (0,1%).

Diễn giải: G1 thấy được gene kháng thuốc nằm trong transposon, nhưng ở mức gene thì bối cảnh quanh KPC gần như hằng định, nên chỉ đủ để xác nhận có yếu tố di động, không đủ để phân biệt các biến thể transposon khác nhau ở vùng không mã hóa (ví dụ promoter). Với porin, G1 chỉ phát hiện thay đổi khi láng giềng mất hoặc có chèn gene; đột biến điểm trong porin không nằm trong đồ thị này.

## Kết quả validation (3 seed, 164 mẫu, 13 exact)

| Cấu hình | NLL | NLL có carbapenemase | NLL không có |
|---|---|---|---|
| Chỉ nhánh tập | 0,531 ± 0,095 | 1,560 | 0,220 |
| Không cạnh | 0,562 ± 0,077 | 1,791 | 0,191 |
| Cạnh xáo trộn | 0,532 ± 0,101 | 1,675 | 0,187 |
| **Cạnh thật** | **0,528 ± 0,070** | 1,652 | 0,189 |

Cạnh thật chỉ tốt hơn không cạnh; so với chỉ nhánh tập và cạnh xáo trộn thì ngang nhau trong biên độ giữa các seed (0,07–0,10). Chưa có bằng chứng bối cảnh gene thật có ích. Chi tiết và so sánh với đồ thị STRING: [kế hoạch, Bước 3](../../docs/KE_HOACH_DO_AN.md). Số liệu đầy đủ: `runs/g1_k3_seed42/analysis.md`.

## Giới hạn

- Assembly phân mảnh (trung vị 108 contig mỗi genome): gene plasmid thường nằm trên contig ngắn, nên bối cảnh có thể bị cắt.
- Không có phân loại plasmid/chromosome; “cùng contig” chỉ là đại diện.
- Validation 164 mẫu (13 exact), split chưa giữ riêng dòng: kết quả là thăm dò.
