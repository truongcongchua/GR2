# 9. Xếp hạng node trong isolate: mutual information (độ đo B) và prior sinh học (độ đo F), chọn top-k

Cập nhật: **18/11/2026**. Tổng quan sáu nhóm độ đo A–F và tài liệu tham khảo ở [Độ đo xếp hạng node protein](Độ%20đo%20xếp%20hạng%20node%20protein.md); file này ghi phần đã chạy cho độ đo B (mục 1–5) và F (mục 6).

## Tóm tắt

- **Ý tưởng:** mỗi isolate có khoảng 5.000 protein. Chấm điểm từng family bằng mutual information (MI) với nhãn R/S rồi giữ top-k family mà isolate mang, sau đó dựng đồ thị mới trên các node này.
- **Đã làm:** script xếp hạng và hai kiểm tra rẻ, **chưa huấn luyện mô hình nào**. Chưa có số VME/ME nên chưa biết ranking có giúp dự đoán không.
- **Kết quả kiểm tra:**
  1. Top family theo thuốc khớp cơ chế đã biết ở các thuốc có nhãn cân bằng (gentamicin: aac3IId/aac3IIe; carbapenem: blaKPC và tnp/IS đi kèm; tetracycline: tetA/tetRA; trimethoprim–sulfamethoxazole: intI1, sul1/dfrA).
  2. Tập top-k khác nhau giữa các isolate (Jaccard 0,2–0,3), nên không phải danh sách cố định như degree.
  3. **Top-k giàu AMR/MGE hơn nền nhưng AMR vẫn rất ít** (mục 3.2): ở k = 100–500, chỉ 0,5–1,0% top-k là gene AMR (nền 0,2%), MGE 9–16% (nền 2–2,5%). Thu hồi gene AMR của isolate chỉ 5–31%.
  4. **Điểm mù đã xác nhận** (mục 3.3): gyrA, parC, ompK36, ompK35 có mặt ở 100% isolate và trường `allele` chỉ có một giá trị, nên MI trên presence/absence hoặc allele bằng 0 cho đúng các cơ chế quinolone và porin.
- **Chưa giải quyết:** thuốc có nhãn lệch vẫn chi phối điểm gộp (mục 3.1).
- **Cập nhật v2 (16/11/2026, vẫn chưa huấn luyện):** đã thêm 93 node đột biến điểm và chế độ chọn "top-kd từng thuốc rồi hợp" (mục 5). Đột biến điểm hoạt động: `parC_S80I` (NMI 0,52) và `gyrA_S83I` (0,45) đứng đầu ciprofloxacin, được giữ ở 100% isolate mang chúng. Nhưng cũng chính chúng xếp hạng cao ở các thuốc β-lactam (0,33–0,40), nhiều khả năng là dấu hiệu dòng chứ không phải cơ chế (mục 5.3). Kết quả v1 (chỉ family, chế độ max) giữ ở `runs/rank_mi_v1/`.
- **Độ đo F, prior sinh học (18/11/2026, chưa huấn luyện):** chọn gene AMRFinder gọi, gene curated, gene cùng operon hoặc gần locus kháng (mục 6). Tập nhỏ (71–83 node mỗi isolate), không dùng nhãn. Bắt đúng cơ chế đã biết ở carbapenem, gentamicin, tetracycline, quinolone, nhưng trượt top-1 MI ở amikacin, ampicillin, ceftazidime, aztreonam, nitrofurantoin; chỉ 12,5% node MI nằm trong tập prior rộng nhất.

## 1. Thiết kế

| Mục | Lựa chọn |
|---|---|
| Node | family (16.107 family; `graph['family']`) |
| Nhãn | S/R từ `sir_labels.tsv`, bỏ nhóm I (cùng nhãn dùng cho VME/ME) |
| Dữ liệu tính điểm | **chỉ 1.142 isolate train** của split `exploratory_species_qc_seed42`; validation chỉ dùng điểm đã tính |
| Điểm theo thuốc | NMI = MI(family có mặt; R) / H(nhãn thuốc đó). Bỏ family mà số isolate mang hoặc không mang < 5 (`--min-support`) |
| Điểm gộp | max NMI trên các thuốc có lớp thiểu số ≥ 30 isolate train (`--min-minority`) |
| Chọn node | mỗi isolate: các family nó mang, điểm > 0, sắp giảm dần, lấy top-k, k ∈ {100, 250, 500, 1000} |

File: [rank_nodes_mi.py](mic_gnn/multidrug/rank_nodes_mi.py) (xếp hạng), [check_mi_ranking.py](mic_gnn/multidrug/check_mi_ranking.py) (kiểm tra). Đầu ra ở `mic_gnn/multidrug/runs/rank_mi/` (`mi.npz`, `selected_k*.pt`, `report.md`, `check.md`).

```bash
PY=/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python
$PY mic_gnn/multidrug/rank_nodes_mi.py          # vài giây
$PY mic_gnn/multidrug/check_mi_ranking.py
```

## 2. Số liệu của bước xếp hạng

- Trung vị mỗi isolate chỉ có **1.328 family có điểm > 0** (trong khoảng 5.000 protein): gen lõi có MI = 0, family quá hiếm bị loại bởi `--min-support`. Hệ quả: k = 1000 gần như không lọc gì (chỉ 1% isolate có ít hơn 1000), nên chỉ k = 100, 250, 500 là thử nghiệm thật.
- Jaccard trung bình giữa tập top-k của hai isolate train: 0,30–0,33 (k ≤ 500); giữa isolate validation và isolate train: 0,21–0,24.
- Số isolate lớp thiểu số theo thuốc (train): ampicillin 3, nitrofurantoin 26 (hai thuốc này bị loại khỏi điểm gộp); ceftriaxone 36, cefuroxime 39, ampicillin–sulbactam 41, cefazolin 42, ceftazidime 58, ciprofloxacin 77 (vẫn được dùng); các thuốc còn lại từ 89 trở lên.

## 3. Ba vấn đề phát hiện

### 3.1 Thuốc có nhãn lệch làm điểm gộp không đáng tin (chưa giải quyết hết)

NMI = MI/H(nhãn). Khi gần như mọi isolate cùng một nhãn, H nhỏ và chỉ vài isolate nhạy quyết định điểm, nên bất kỳ family nào tình cờ đi cùng nhóm nhạy đều có NMI cao. Nhóm nhạy thường là một dòng riêng, nên điểm phản ánh dấu hiệu dòng. Điểm gộp là max trên thuốc, nên các giá trị này lấn át thuốc cân bằng hơn.

Đã làm: ngưỡng `--min-minority 30`. Nó chỉ loại ampicillin và nitrofurantoin. Các thuốc có 36–58 isolate nhạy (ceftriaxone, cefuroxime, cefazolin…) vẫn còn và vẫn cho các family vô danh (`group_5175`, `group_2016`, `group_1633`, `group_1693`) với NMI 0,27–0,36 ở nhiều thuốc β-lactam. Một số có thể là tín hiệu thật (`group_5175` đi cùng `xerD~~~intI1` ở trimethoprim–sulfamethoxazole, cùng một integron), nhưng chưa có bằng chứng để phân biệt với dấu hiệu dòng.

Hướng tiếp: nâng ngưỡng (ví dụ 100), hoặc thay max bằng điểm hạng theo thuốc, hoặc ghép top-k mỗi thuốc rồi hợp lại. Ba cách này cần so sánh, chưa chọn.

### 3.2 Top-k chưa chắc chọn đúng loại gene (bằng cờ AMRFinder/MGE)

AMR = family có protein mang cờ AMRFinder (không tính đột biến điểm); MGE = cờ transposase/integrase/recombinase/tiếp hợp theo chú thích Bakta. Cờ lấy từ đồ thị ngữ cảnh `ctx_r5_seed42`. "Nền" là tỉ lệ trong toàn bộ family mà isolate mang.

| split | k | % top-k là AMR | nền AMR | thu hồi AMR | % top-k là MGE | nền MGE |
|---|---|---|---|---|---|---|
| train | 100 | 0,9% | 0,2% | 7,5% | 12,2% | 2,1% |
| train | 250 | 1,0% | 0,2% | 20,0% | 10,3% | 2,1% |
| train | 500 | 0,8% | 0,2% | 31,2% | 9,4% | 2,1% |
| validation | 100 | 0,5% | 0,2% | 4,8% | 16,4% | 2,5% |
| validation | 250 | 0,5% | 0,2% | 12,7% | 13,2% | 2,5% |
| validation | 500 | 0,5% | 0,2% | 25,2% | 11,2% | 2,5% |

Đọc kết quả:
- Top-k giàu hơn nền khoảng 3–5 lần về cả AMR lẫn MGE, nên ranking không ngẫu nhiên.
- Nhưng về giá trị tuyệt đối, **hơn 85% top-k không phải AMR cũng không phải MGE**, và thu hồi AMR thấp. Ranking chủ yếu chọn family không được gắn cờ (gồm family vô danh).
- Thu hồi AMR thấp một phần là bình thường: nhiều gene AMR có mặt ở mọi isolate (ví dụ gene nội tại như blaSHV, oqxAB, fosA) nên MI = 0. Tôi **chưa tách** phần này ra, nên chưa kết luận được bao nhiêu phần thu hồi thấp là do MI bỏ sót.

### 3.3 Điểm mù: cơ chế do đột biến điểm trên gene lõi

| family | thuốc | % isolate train mang | số allele | NMI(có/không) | NMI(allele) |
|---|---|---|---|---|---|
| gyrA | ciprofloxacin | 100% | 1 | 0,000 | 0,000 |
| parC | ciprofloxacin | 100% | 1 | 0,000 | 0,000 |
| ompC~~~nmpC~~~ompK36 | meropenem | 100% | 1 | 0,001 | 0,001 |
| ompK35~~~ompC | ceftazidime | 100% | 1 | 0,000 | 0,000 |

Kiểm tra thêm: gyrA có 75 giá trị `variant` khác nhau, nhưng AMRFinder gọi đột biến cụ thể (train: parC_S80I 933 isolate, gyrA_S83I 882, gyrA_D87N 626, gyrA_S83F 128…). Vậy thông tin có trong dữ liệu, chỉ là không nằm ở presence/absence hay `allele`. MI trên family sẽ **loại hoàn toàn** các gene này khỏi mọi top-k, ngay cả khi k lớn, vì điểm của chúng bằng 0.

Hướng tiếp: thêm đột biến điểm từ AMRFinder (`load_point_mutations` trong `data.py` đã có sẵn) làm node ứng viên riêng, tính MI trên chúng, và luôn xét chúng cùng family. Chưa làm.

## 5. Cập nhật v2: ghép top-kd từng thuốc + node đột biến điểm (16/11/2026)

Các mục 2–3 ở trên là kết quả v1 (chỉ family, điểm gộp bằng max), lưu ở `runs/rank_mi_v1/`. V2 ghi ở `runs/rank_mi/` (`report.md`, `check.md`, `mi.npz`, `node_names.json`, `selected_max_k{100,250,500}.pt`, `selected_union_kd{10,25,50}.pt`).

### 5.1 Thay đổi

- **Node đột biến điểm:** 93 đột biến AMRFinder (`Subtype` bắt đầu bằng `POINT`), từ vựng lấy chỉ trên train, id nối tiếp sau 16.107 family (tên có tiền tố `pm:`). Chúng cạnh tranh điểm với family như mọi node khác.
- **Chế độ `union`:** với mỗi isolate và mỗi thuốc tham gia (18 thuốc; ampicillin và nitrofurantoin bị loại vì lớp thiểu số < 30), lấy kd node isolate mang có NMI cao nhất (bỏ node NMI ≤ 0,02), rồi hợp các danh sách. Thuốc nhãn lệch chỉ dùng được tối đa kd chỗ, không lấn át thuốc khác. Chế độ `max` cũ vẫn giữ để so sánh.
- Việc chọn vẫn là **theo từng isolate**: isolate chỉ giữ node nó mang. Bảng điểm (node × thuốc) tính một lần từ train và chung cho mọi isolate.

### 5.2 Kích thước và độ đa dạng

| chế độ | trung vị kích thước | Jaccard 2 isolate train | Jaccard val–train | % node là đột biến điểm |
|---|---|---|---|---|
| max k = 100 | 100 | 0,329 | 0,238 | 1,6% |
| max k = 500 | 500 | 0,312 | 0,215 | 0,6% |
| union kd = 10 | 82 (p10–p90: 76–90) | 0,314 | 0,244 | 2,7% |
| union kd = 25 | 173 (155–187) | 0,331 | 0,257 | 1,6% |
| union kd = 50 | 298 (258–347) | 0,338 | 0,274 | 1,0% |

Kích thước tập `union` nhỏ hơn 18·kd vì các thuốc dùng chung nhiều node (carbapenem, cephalosporin). Khi so với random-k phải dùng **cùng kích thước tập của từng isolate**, không dùng cùng kd.

### 5.3 Đột biến điểm

| đột biến | isolate mang | giữ ở max k=100 | max k=500 | union kd=10 | union kd=50 | NMI cao nhất (thuốc) |
|---|---|---|---|---|---|---|
| gyrA_S83I | 997 | 61% | 100% | 100% | 100% | 0,45 (ciprofloxacin) |
| gyrA_D87N | 730 | 8% | 100% | 26% | 100% | 0,25 (levofloxacin) |
| parC_S80I | 1.048 | 100% | 100% | 100% | 100% | 0,53 (levofloxacin) |
| gyrA_S83F | 128 | 0% | 30% | 0% | 0% | 0,06 (meropenem) |
| parC_E84K | 80 | 0% | 0% | 0% | 0% | 0,05 (gentamicin) |
| ompK35_E42RfsTer47 | 386 | 100% | 100% | 100% | 100% | 0,48 (amikacin) |

Nhận xét:
- **Thành công:** `parC_S80I`, `gyrA_S83I` và `gyrA_D87N` giờ được giữ, trong khi ở v1 gyrA/parC bị loại hoàn toàn.
- **Cảnh báo dấu hiệu dòng:** `parC_S80I` và `gyrA_S83I` cũng đứng đầu ở cefazolin, ceftriaxone, cefuroxime (NMI 0,32–0,40), những thuốc không liên quan quinolone. Cách giải thích hợp lý nhất là các đột biến này đi cùng một dòng kháng cả quinolone lẫn β-lactam (mục 2.3 của [Idea 8](Idea%208%20-%20Tong%20quat%20hoa%20sang%20dong%20chua%20gap.md): ST258 chiếm 103/164 isolate validation). Đây là suy luận, chưa kiểm chứng bằng phân tầng theo ST.
- **`ompK35_E42RfsTer47`** được giữ ở 100% nhưng Idea 8 đã ghi đây là dấu hiệu dòng ST258 (có ở 100% nhóm đó, 0–2% nhóm đối chứng). Nó ở top vì lý do dòng, không vì cơ chế.
- **Bị loại:** `gyrA_S83F` và `parC_E84K` rơi khỏi mọi tập (NMI chỉ 0,05–0,06). Hai đột biến này có mặt ở 128 và 80 isolate, và có thể thừa khi isolate đã có đột biến khác ở cùng gen; tôi chưa kiểm tra.

### 5.4 Kiểm tra AMR/MGE cho tập chọn mới (chỉ tính family, bỏ đột biến điểm)

| split | tập chọn | % top-k là AMR | thu hồi AMR | % top-k là MGE |
|---|---|---|---|---|
| train | max k=100 | 0,9% | 7,4% | 12,3% |
| train | max k=500 | 0,8% | 30,7% | 9,4% |
| train | union kd=10 | 5,0% | 31,7% | 15,8% |
| train | union kd=50 | 1,6% | 37,1% | 12,2% |
| validation | max k=100 | 0,5% | 4,8% | 16,2% |
| validation | union kd=10 | 3,5% | 26,1% | 15,7% |
| validation | union kd=50 | 1,0% | 26,5% | 11,9% |

(Nền: AMR 0,2%, MGE 2,1–2,5%.) `union` chọn đúng gene AMR hơn `max` ở cùng kích thước: kd = 10 (82 node) thu hồi 31,7% gene AMR train, so với 30,7% của `max` k = 500 (500 node). Phần lớn tập chọn vẫn là family không gắn cờ. Nhớ rằng thu hồi bị kéo thấp bởi gene AMR có mặt ở mọi isolate (MI = 0).

## 6. Độ đo F: prior sinh học (16–18/11/2026, chưa huấn luyện)

### 6.1 Ý tưởng

Chọn node bằng **kiến thức đã biết**, không dùng nhãn: gene đã được công nhận là gene kháng thuốc, cộng các gene nằm cùng operon hoặc gần nó trên DNA. Vì không dùng nhãn nên không có nguy cơ rò rỉ, và không bị dấu hiệu dòng chi phối như MI (mục 3.1). Đổi lại, prior không tìm được cơ chế mới.

### 6.2 Cách chọn: năm tập lồng nhau

| Tập | Gồm | Node chung (cả cohort) | Trung vị/isolate | Jaccard 2 isolate train |
|---|---|---|---|---|
| T0 | Protein AMRFinder gọi là AMR (type AMR) + node đột biến điểm `pm:` | 165 | 15 | 0,45 |
| T0c | T0 + family khớp danh sách curated (44 ký hiệu gene, khớp 60 family) | 214 | 66 | 0,79 |
| T1 | T0c + gene cùng operon với seed | 332 | 71 | 0,72 |
| T2 | T1 + mọi gene cách seed ≤ 5 kb | 808 | 78 | 0,65 |
| T3 | T1 + mọi gene cách seed ≤ 15 kb | 1.649 | 83 | 0,59 |

T3 xây từ T1 với cửa sổ rộng hơn T2, nên T3 chứa T2. Không có isolate nào rỗng.

Quy tắc:
- **Danh sách AMR:** bảng nối `mic_gnn/protein_inventory/inventory_v1/amrfinder_exact_links.tsv` (lời gọi AMRFinder đã nối chính xác với protein Bakta). **CARD không dùng**: máy không có bản CARD local và không có RGI.
- **Danh sách curated** (`CURATED` trong script): gene điều hòa, porin, efflux, đích thuốc như acrAB, ramA/ramR, marRAB, soxRS, ompK35/36, phoPQ, pmrAB, mgrB, crrAB, gyrA/parC. Danh sách do người viết soạn tay, là **giả định**, không phải danh sách chuẩn.
- **Operon:** cùng contig, cùng strand, chuỗi gene liền nhau với khoảng cách ≤ 200 bp, tối đa 6 bước mỗi phía (`--operon-gap`, `--operon-hops`).
- **Seed mở rộng:** chỉ protein AMR không phải đột biến điểm và có family ở ≤ 90% isolate train (`--expand-max-freq`, tính theo tần suất, không dùng nhãn). Gene nội tại (blaSHV, fosA, oqxAB) bị loại khỏi seed vì sẽ kéo cùng một nhóm gene lõi vào mọi isolate. Trung vị 6 seed mỗi isolate; 55/1.306 isolate không có seed nào.
- **Đột biến điểm:** đọc từ file AMRFinder gốc `*_amr.txt` (Subtype bắt đầu bằng `POINT`), cùng từ vựng `pm:` với mục 5.

File: [rank_nodes_prior.py](mic_gnn/multidrug/rank_nodes_prior.py). Đầu ra ở `mic_gnn/multidrug/runs/rank_prior_v2/` (`selected_{T0,T0c,T1,T2,T3}.pt` theo cùng không gian id với `runs/rank_mi/node_names.json`, `per_isolate.tsv`, `report.md`). Bản `runs/rank_prior/` (v1) có lỗi, xem 6.4.

```bash
$PY mic_gnn/multidrug/rank_nodes_prior.py --workers 10 --output mic_gnn/multidrug/runs/rank_prior_v2   # ~10 phút, nghẽn đọc đĩa; GPU không giúp
```

### 6.3 So với MI (mục 5)

Với mỗi thuốc, lấy 10 node NMI cao nhất (train) và tính tỉ lệ isolate **mang node đó** mà node nằm trong tập prior.

| Nhóm thuốc | Top-1 MI nằm trong T3 | Cả top-10 nằm trong T3 |
|---|---|---|
| meropenem, imipenem, piperacillin–tazobactam, cefoxitin (blaKPC + transposon) | 94–100% | 96% |
| gentamicin (aac3IId/IIe), tetracycline (tetA/tetRA), cefepime | 99–100% | 31–62% |
| ciprofloxacin, levofloxacin, cefazolin, ceftriaxone, cefuroxime, ampicillin–sulbactam (top-1 = `pm:parC_S80I`) | 100% | 20–45% |
| trimethoprim–sulfamethoxazole | 44% | 81% |
| tobramycin | 25% | 14% |
| amikacin, ampicillin, ceftazidime, aztreonam, nitrofurantoin | 0% | 0–20% |

Chỉ 12,5% node trong tập MI union kd = 25 nằm trong T3 (8,2% với T1).

Đọc kết quả:
- Prior bắt đúng cơ chế đã biết khi MI cũng tìm ra nó (carbapenemase, aminoglycoside, tetracycline, quinolone).
- Ở các thuốc prior trượt, node top của MI là family `group_*` chưa có tên. Đó có thể là tín hiệu thật mà AMRFinder không biết, hoặc dấu hiệu dòng (mục 5.3). Chưa huấn luyện nên chưa phân biệt được.
- T0c, T1 rất giống nhau giữa các isolate (Jaccard 0,72–0,79), vì phần lớn là gene nội tại và gene curated có ở mọi chủng. Chỉ khoảng 6 seed mỗi isolate tạo ra khác biệt.

### 6.4 Lỗi đã sửa: lấy đột biến điểm từ bảng nối

Bản v1 (16/11) lấy node `pm:` từ `amrfinder_exact_links.tsv`. Bảng này chỉ có 2.597 dòng POINT (quy tắc nối yêu cầu tọa độ khớp tuyệt đối), nên nhiều isolate thật sự mang `parC_S80I`, `gyrA_S83I` bị tính là không mang. Hậu quả: các dòng quinolone và β-lactam có top-1 là đột biến điểm hiện `nan%` hoặc 11%. Bản v2 (18/11) đọc từ `*_amr.txt` gốc như `rank_nodes_mi.py`; kích thước tập tăng nhẹ (T1 69 → 71) và các dòng trên thành 100%.

Hạn chế còn lại: bảng nối bỏ sót khoảng 11.000 lời gọi AMR không nối được, nên T0 hơi thiếu.

## 4. Bước tiếp theo

1. ~~Quyết định cách xử lý 3.1 và thêm node đột biến điểm (3.3).~~ Đã làm ở mục 5; vấn đề dấu hiệu dòng (3.1, 5.3) chưa xử lý: cần phân tầng theo ST hoặc tính MI trong từng dòng.
2. **Kế hoạch đã thống nhất hướng (18/11/2026, chưa chạy): G1 trên đồ thị to.** Chỉ dùng tập node của prior F. Chi tiết ở [tài liệu 03, mục 8](docs/03_MO_HINH_KET_QUA.md#8-việc-tiếp-theo-và-các-ý-tưởng):
   1. G1 đồ thị to (id node chung, gộp protein cùng family trong isolate) trên toàn bộ node làm mốc;
   2. cùng mô hình trên T1 (332 node chung), T2 (808), T3 (1.649); **không lọc tần suất** (chốt 18/11/2026; số "1.309 node chỉ có ở < 10 isolate" là số isolate node **được chọn**, không phải số isolate **mang** family; lọc ≥ 5 isolate mang chỉ bỏ < 1% đỉnh mỗi isolate nhưng mất gene/đột biến hiếm mà mạnh, xem tài liệu 03 mục 8);
   3. sau đó mới cải tiến cơ chế cạnh (cạnh học được).
   - Đỉnh là family (đồ thị chung 16.107 đỉnh, 78.227 cạnh trên train; mỗi isolate dùng ~32%), bỏ family số 0 ("chưa gán"). Cạnh: tập cạnh chung từ train, mỗi isolate chỉ bật cạnh hai gene thật sự kề nhau trong genome của nó.
   - Lọc node trên đồ thị to (tập đỉnh = hợp tập T của isolate train); lọc theo từng isolate là biến thể chạy sau trên tập T tốt nhất.
   - Cạnh lạ (chỉ có ở validation/test, 1,0%): giữ như cạnh bình thường, vì G1 không học tham số riêng cho từng cạnh.
   - Đối chứng: cạnh thật và không cạnh ở mọi lượt; cạnh xáo trộn ở bước 1 và chung kết; tập family ngẫu nhiên cùng kích thước ở bước 2. Điều kiện kết luận: tập prior phải thắng tập ngẫu nhiên cùng kích thước.
   - Bỏ khỏi lưới: so với tập MI và tập locus của Idea 1d (chỉ ghi số cũ làm tham chiếu).
