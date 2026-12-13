# 02. Xử lý genome và đặc trưng đầu vào

Cập nhật 13/12/2026. Trước: [01. Bài toán và dữ liệu](01_BAI_TOAN_DU_LIEU.md). Sau: [03. Mô hình và đánh giá](03_MO_HINH_DANH_GIA.md).

## 1. Toàn cảnh

```text
genome (.fna) ──► Bakta: tìm gene, dịch ra protein (8,45 triệu protein, có tọa độ)
                    │
   AMRFinder ───────┤ gene kháng thuốc + đột biến điểm, nối vào protein theo tọa độ
   Panaroo (train) ─┤ gom protein giống nhau giữa các chủng thành "family" (coi như cùng một gene)
                    ▼
   Mỗi protein: vector biến thể · embedding chuỗi (CNN) · cờ chất lượng · family · allele
                    ▼
   Đồ thị trong nhánh đồ thị: hiện là G1 (gene nằm cạnh nhau trên DNA), trên tập node T1
```

Ba nguyên tắc:
1. **Mỗi protein là một bản ghi riêng** theo `(sample_id, protein_id)`.
2. **"Không phát hiện" khác "không có".** Thiếu lời gọi, gene sát mép contig hay gióng hàng mơ hồ đều là *chưa xác định*, có cờ riêng.
3. **Mọi thứ học từ dữ liệu chỉ dùng train** (family, bản tham chiếu, CNN, chuẩn hóa).

## 2. Protein và nối kết quả AMRFinder

- **Chú thích gene:** Bakta v1.12.0 (database v6.0) cho 1.630 mẫu: file protein (`.faa`), DNA từng gene (`.ffn`), bảng tọa độ (`.gff3`).
- **Bảng protein** (`mic_gnn/protein_inventory/`, `build_inventory.py`): **8.451.484 protein**, mỗi dòng một protein, gồm trình tự, contig, tọa độ, chiều, tên gene, mô tả, cờ chất lượng (ví dụ `near_contig_edge_30bp`).
- **Nối AMRFinder vào protein** (`link_amrfinder.py`): 45.473 lời gọi trên 44.605 protein. Quy tắc chặt: contig trùng hệt, tọa độ trùng khít (hoặc chỉ lệch codon kết thúc), cùng chiều. 10.980 lời gọi không nối được vẫn còn trong file gốc.
- **Đột biến điểm luôn đọc từ file gốc `*_amr.txt`** (cột `Subtype` bắt đầu bằng `POINT`), không từ bảng nối, vì bảng nối chỉ giữ được 2.597 dòng đột biến.

## 3. Gene family

Family là nhóm protein giống nhau giữa các chủng, coi là "cùng một gene" (`mic_gnn/gene_family/`).

1. **Panaroo 1.8.1** trên 1.142 chủng train → **16.106 family**.
2. Protein validation/test được gán family bằng BLASTp tới bản tham chiếu của train (giống ≥ 90%, phủ ≥ 80% cả hai phía, E-value ≤ 1e−10).
3. Protein không gán được giữ đặc trưng riêng, family = 0.

**Family 0** không phải một gene mà là "giỏ chưa gán được": 0,5% protein train, 3% protein validation. Phải bỏ nó khi dùng family làm node; nếu giữ, nó nối tới 4.004 family khác.

Tên family ghép tên gene của các thành viên, ví dụ `blaKPC~~~blaKPC2`, hoặc `group_1234` khi không có tên. Đổi split thì phải dựng lại Panaroo và bản tham chiếu.

## 4. Đặc trưng của từng protein

Tạo trong `mic_gnn/shared_encoder/` (`prepare.py`, `sequence.py`, `features.py`), lưu ở `shared_encoder/exploratory_seed42/`.

| Đặc trưng | Nói đơn giản | Kích thước |
|---|---|---|
| **Vector biến thể** | Protein của chủng này khác bản tham chiếu của family ở đâu, kiểu gì | 242 |
| **Embedding chuỗi** | Một CNN đọc chuỗi amino acid (huấn luyện kiểu che 15% chữ rồi đoán lại, chỉ trên train, sau đó đóng băng) | 128 |
| **Cờ chất lượng** | Allele đã xác thực, gần mép contig, dịch mã khớp, gióng hàng rõ ràng… | 12 |
| **Family** | Một vector học được cho mỗi family | học được |
| **Allele** | Một vector học được cho tên allele mà AMRFinder gọi chính xác (ví dụ blaKPC-2) | học được |

Không dùng ESM.

### 4.1. Vector biến thể

**Cách tạo.** Với mỗi protein, lấy **bản tham chiếu** của family của nó (protein phổ biến nhất trong train), gióng hai chuỗi với nhau, rồi liệt kê mọi **chỗ khác nhau**. Mỗi chỗ khác nhau (trong code gọi là "sự kiện") thuộc một trong 6 kiểu:
- thay một amino acid (ví dụ vị trí 83: S → I),
- chèn thêm amino acid,
- mất amino acid,
- thiếu đoạn đầu hoặc đoạn cuối protein,
- codon dừng sớm bên trong protein,
- khác nucleotide trong DNA của gene (kể cả khác mà không đổi amino acid).

Danh sách chỗ khác nhau dài ngắn tùy protein, nên được nén thành **242 con số** chia làm 4 khối:

| Cột | Khối | Chứa gì |
|---|---|---|
| 0–17 | **Tóm tắt** (18 số) | Độ giống, độ phủ, tỉ lệ thay/chèn/mất, thiếu đầu/cuối, có codon dừng sớm, log độ dài… |
| 18–145 | **Ô băm** (128 số) | Mỗi chỗ khác nhau (gồm family, kiểu, vị trí chính xác, chữ cũ, chữ mới) được một hàm băm đổi thành số thứ tự của một trong 128 ô, rồi cộng +1 hoặc −1 vào ô đó. Nhiều chỗ khác nhau có thể rơi chung một ô |
| 146–193 | **Kiểu × vùng** (48 số) | Đếm số chỗ khác nhau theo 6 kiểu × 8 vùng của protein (đầu, …, cuối) |
| 194–241 | **Chữ cũ/chữ mới** (48 số) | Amino acid và nucleotide nào bị thay, thay bằng gì (gộp lại, không theo vị trí) |

Cả vector chia cho căn bậc hai của số chỗ khác nhau, để protein nhiều biến thể không có vector quá lớn.

**Ba hạn chế đã đo** (chi tiết: [04, mục 8](04_KET_QUA.md#8-mô-hình-dùng-gì-bên-trong-gene-2122026)):
1. **Allele bị trùng.** Vector biến thể đã đủ để biết allele nào (độ thuần khiết 1,000), nên đặc trưng allele không thêm gì. Allele chỉ khác 0 ở 0,07% protein.
2. **Ô băm quá chật.** 899.818 kiểu chỗ khác nhau dồn vào 128 ô, trung bình **~7.000 kiểu mỗi ô**, nên vị trí chính xác gần như mất.
3. **Bản tham chiếu có thể là bản kháng.** Ở gyrA và parC, protein phổ biến nhất trong train lại mang đột biến kháng. Kết quả: chủng **mang** đột biến thì **không có** chỗ khác nhau nào ở vị trí đó, còn chủng bình thường lại hiện chỗ khác nhau theo chiều ngược (ví dụ `gyrA_N87D` ở 509 chủng).

Đã thử sửa hạn chế 2 và 3 bằng đặc trưng amino acid tuyệt đối tại các vị trí đã biết (V1): **không cải thiện**, nên giữ cách biểu diễn hiện tại.

**Lỗ hổng family 0.** 148 chủng có gene bla (blaTEM-1, blaCTX-M-15, blaSHV-12, blaOXA-1…) chỉ nằm trên protein family 0, nên mất node trong đồ thị. Chưa thấy ảnh hưởng tới VME β-lactam (1,2% so với 3,4% ở phần còn lại). Nên sửa cho đúng, nhưng không kỳ vọng cải thiện.

### 4.2. Đột biến điểm (node `pm:`)

Gene như gyrA, parC, ompK35/36 có ở gần 100% chủng, nên "có gene" không phân biệt được gì; thông tin nằm ở **đột biến**. Vì vậy mỗi đột biến điểm do AMRFinder gọi được một node riêng, ví dụ `pm:gyrA_S83I` (amino acid 83 của gyrA đổi S → I, gây kháng quinolone). Có **93 node** `pm:` trên 14 gene: đó là các đột biến vừa có trong danh mục AMRFinder (124 đột biến trên 26 gene), vừa xuất hiện ở ít nhất một chủng train.

**Vì sao phải tự nối đột biến vào protein.** AMRFinder chạy trên DNA của contig, nên cột `Protein id` luôn trống; nó chỉ báo contig và tọa độ. Tọa độ của nó là đoạn gióng với protein tham chiếu của chính AMRFinder, thường không trùng tọa độ gene của Bakta (parC: nối chính xác 0%, ompK35 1%). Cách nối dùng được: chọn gene Bakta **chồng lấn nhiều base nhất** với đoạn AMRFinder trên cùng contig. Thử trên 300 chủng: nối được 10/11 gene; mgrB không có gene Bakta nào chồng lấn.

| Gene | Lời gọi (train / mọi file) | Family khi nối chồng lấn | Thuốc liên quan (kỳ vọng sinh học) |
|---|---:|---|---|
| gyrA | 1.696 / 2.141 | `gyrA` | ciprofloxacin, levofloxacin |
| parC | 1.012 / 1.242 | `parC` | ciprofloxacin, levofloxacin |
| ompK35 | 854 / 1.041 | `ompK35~~~ompC` | carbapenem; cephalosporin khi có thêm β-lactamase |
| ompK36 | 353 / 369 | `ompC~~~nmpC~~~ompK36` | như ompK35 |
| ramR | 118 / 185 | `tetR~~~ramR~~~potE` | tetracycline, quinolone (bơm đẩy) |
| mgrB | 38 / 64 | không có gene Bakta | colistin (ngoài 20 thuốc) |
| rpsJ | 16 / 19 | `rpsJ_V57L` | tetracycline |
| blaSHV (vùng khởi động) | 14 / 48 | `blaSHV~~~…` | ampicillin, cephalosporin, pip/tazo |
| crrB, phoQ/phoP, pmrA/B, cirA | ít | khác nhau | ngoài 20 thuốc |

**Đột biến không thấy được:** AMRFinder chỉ gọi đột biến có trong danh mục, nên bỏ sót đột biến mới, gene bị IS chèn vào làm hỏng (hay gặp ở ompK36, mgrB), thay đổi vùng điều hòa ngoài blaSHV, và tăng biểu hiện bơm đẩy. Phần này chỉ còn đến được mô hình qua vector biến thể.

**Tên family không khớp tên gene của AMRFinder** vì hai công cụ đặt tên độc lập: AMRFinder dùng tên trong cơ sở dữ liệu của nó, Panaroo ghép tên Bakta và gộp gene họ hàng gần (crrB nằm trong `baeS~~~ccrB`). Vì vậy phải nối theo vị trí, không theo tên.

### 4.3. Gene AMR có mặt chưa chắc gây kháng

Nhiều chủng nhạy vẫn có lời gọi AMRFinder khớp thuốc. Phần lớn là **yếu tố cần nhưng chưa đủ**:
- Porin ompK35 hỏng (~150 chủng nhạy carbapenem): mất OmpK35 một mình không đủ, thuốc còn vào qua OmpK36.
- Đột biến vùng khởi động blaSHV (C-112A): tăng lượng SHV, không đổi phổ.
- Gene có sẵn ở mọi chủng: oqxA/oqxB (86/88 chủng nhạy ciprofloxacin), blaSHV-1/11, fosA.
- Một nửa của thuốc phối hợp: TMP/SMX cần cả dfrA lẫn sul (558/591 chủng kháng có cả hai; 5/45 chủng nhạy có cả hai).
- Enzyme yếu với thuốc đó: aac(6')-Ib-cr với amikacin (248 chủng nhạy), blaOXA-1 với pip/tazo.
- Gene bị cắt ở đầu contig (`PARTIAL_CONTIG_ENDX`, `PARTIALX`).

Trường hợp lệch thật (enzyme mạnh mà vẫn nhạy) ít hơn: KPC-2 nhạy carbapenem (~24 chủng), ESBL nhạy cefepime/aztreonam (~40).

## 5. Đồ thị

### 5.1. STRING (chỉ giai đoạn meropenem, đã bỏ)

Node là protein có trong STRING, cạnh lấy từ cơ sở dữ liệu tương tác protein. Chỉ ~65 protein mỗi chủng có trong STRING, **không có carbapenemase nào**, và 46% cạnh có ở ≥ 90% chủng. Bỏ vì ở dạng này nó không thể mang thông tin.

### 5.2. G1: gene nằm cạnh nhau trên DNA (đồ thị hiện dùng)

- **Cạnh:** hai gene cùng contig, cách nhau ≤ 3 gene. Đặc trưng cạnh (4): cách mấy gene, khoảng trống DNA (log bp), cùng chiều phiên mã, gene nào đứng trước.
- **Không dùng nhãn, STRING hay family** khi dựng.
- Phiên bản: v1 (mọi protein, ~29.900 cạnh mỗi chủng); v2 (`build_amr_context.py`, chỉ gene trong bán kính 5 gene quanh gene AMR/gene di động, trung vị 566 node, 2.736 cạnh, 22 cờ node).

**Đồ thị to** (`build_big_graph.py` → `big_graph_k3/`), dùng từ 18/11/2026:
- **Node là family** (cộng 93 node `pm:`), không phải protein. Như vậy cùng một gene có cùng số hiệu node ở mọi chủng; mỗi chủng chỉ bật phần node nó có.

  | Cách đặt node | Node chung | Cạnh chung | Mỗi chủng dùng | Cạnh validation chưa thấy ở train |
  |---|---:|---:|---:|---:|
  | Protein | 5.892.753 | không có cạnh chung | 0,09% | 100% |
  | Trình tự giống hệt | 141.511 | 632.918 | 3,6% | 10,4% |
  | **Family** | **16.107** | **78.227** | **32%** | **1,0%** |

- **Cạnh:** tập cạnh chung là mọi cặp family từng nằm cạnh nhau ở chủng train. Mỗi chủng chỉ bật cạnh mà hai gene **thật sự** nằm cạnh nhau trong genome của nó (nếu bật theo "có cả hai đầu" thì cạnh lại gần như giống nhau ở mọi chủng).
- **Nhiều bản cùng family trong một chủng** (~33/5.144 protein): gộp thành một node, lấy trung bình vector và thêm log(1 + số bản). Mọi family AMR thật chỉ có đúng 1 bản mỗi chủng.
- **Cạnh chưa thấy ở train** (1%): giữ như cạnh thường, vì mô hình không học tham số riêng cho từng cạnh.
- **Bỏ family 0.** **Không lọc family hiếm** (lọc ≥ 5 chủng chỉ bỏ < 1% node mỗi chủng nhưng mất gene hiếm mà mạnh như blaFOX-5, blaDHA-1).
- **Node `pm:` không có cạnh** (đột biến nằm bên trong gene, không có hàng xóm trên DNA). Đã thử nối `pm:` vào gene chứa nó (A1): không thắng đối chứng.

### 5.3. Chọn node: tập T1

Mỗi chủng có ~5.000 protein, nhưng chỉ vài gene quyết định kháng thuốc. Tập node được chọn bằng **kiến thức sinh học, không dùng nhãn** (`rank_nodes_prior.py`):

| Tập | Gồm | Node mỗi chủng (trung vị) |
|---|---|---:|
| T0 | Gene AMRFinder gọi + đột biến điểm | 15 |
| T0c | T0 + 44 gene chọn tay (do người viết soạn) | 66 |
| **T1** | T0c + gene cùng cụm phiên mã với gene AMR (cùng chiều, cách nhau ≤ 200 bp, tối đa 6 bước) | **71** (tổng 312–332 node chung) |
| T2 / T3 | T1 + gene cách ≤ 5 kb / ≤ 15 kb | 78 / 83 |

**T1 là tập dùng cho mọi kết quả từ 19/11/2026.** T1 thắng tập ngẫu nhiên cùng kích thước ở 5/5 fold, nên các gene được chọn mang thông tin thật ([04, mục 5](04_KET_QUA.md#5-đồ-thị-to-và-chọn-node-1819112026)).

Đã thử chọn node bằng thông tin tương hỗ (MI) với nhãn: top family khớp cơ chế đã biết ở thuốc có nhãn cân bằng, nhưng MI bằng 0 với gene có ở mọi chủng (gyrA, ompK) và dễ chọn dấu hiệu dòng. Không dùng tiếp.

## 6. Đặc trưng thuốc

`multidrug/build_drug_features.py` → `drug_features.npz`:

| Biểu diễn | Kích thước | Ghi chú |
|---|---|---|
| One-hot thuốc | 20 | **Đang dùng** |
| One-hot nhóm thuốc | 7 | carbapenem; cephalosporin; penicillin ± chất ức chế; monobactam; aminoglycoside; quinolone; khác (tetracycline, TMP/SMX, nitrofurantoin) |
| Fingerprint Morgan | 1.024 | Từ SMILES PubChem; kết quả không nhất quán, không dùng |

## 7. Lệnh chạy chính

```bash
PY=/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python
python mic_gnn/protein_inventory/build_inventory.py --output mic_gnn/protein_inventory/inventory_new
python mic_gnn/protein_inventory/link_amrfinder.py --output <thu_muc_moi>
$PY -u mic_gnn/shared_encoder/prepare.py --stage corpus   --output mic_gnn/shared_encoder/exploratory_seed42
$PY -u mic_gnn/shared_encoder/prepare.py --stage families --output mic_gnn/shared_encoder/exploratory_seed42
$PY -u mic_gnn/shared_encoder/sequence.py --output mic_gnn/shared_encoder/exploratory_seed42
$PY -u mic_gnn/shared_encoder/features.py --output mic_gnn/shared_encoder/exploratory_seed42
$PY mic_gnn/multidrug/build_big_graph.py                                                         # đồ thị to
$PY mic_gnn/multidrug/rank_nodes_prior.py --workers 10 --output mic_gnn/multidrug/runs/rank_prior_v2   # tập T, ~10 phút
```

Chi tiết từng bước nằm trong README cạnh code ([protein_inventory](../mic_gnn/protein_inventory/README.md), [gene_family](../mic_gnn/gene_family/README.md), [shared_encoder](../mic_gnn/shared_encoder/README.md), [context_graph](../mic_gnn/context_graph/README.md), [multidrug](../mic_gnn/multidrug/README.md)).
