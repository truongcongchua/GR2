# 02. Xử lý genome, protein và đặc trưng đầu vào

Cập nhật: **18/11/2026**. Tài liệu 2/3 của luồng chính. Trước: [01. Bài toán và dữ liệu](01_BAI_TOAN_DU_LIEU.md). Sau: [03. Mô hình và kết quả](03_MO_HINH_KET_QUA.md).

## 1. Toàn cảnh

```text
genome (.fna) ──► annotation Bakta ──► inventory protein (8,45 triệu protein, có tọa độ)
                                          │
        AMRFinder (gene AMR, đột biến điểm) ─┤── nối chính xác theo contig/tọa độ
        STRING (BLASTp, chỉ protein AMR/VF) ─┤── mapping STRING ID (thuộc tính phụ)
        Panaroo trên train ──► gene family ──┤── family_id dùng chung giữa isolate
                                          ▼
           đặc trưng từng protein: biến thể so với reference · embedding chuỗi CNN · cờ chất lượng · family · allele
                                          ▼
           đồ thị (tùy cấu hình): STRING · G1 bối cảnh gene · tập node đã xếp hạng (Idea 9)
```

Ba nguyên tắc xuyên suốt:
1. **Mỗi protein là một bản ghi riêng** theo khóa `(sample_id, protein_id)`. Không gộp protein chỉ vì cùng family hay cùng STRING ID. Số bản ghi không phải số bản sao plasmid.
2. **"Không phát hiện" khác "vắng mặt".** Thiếu lời gọi, thiếu mapping, gene sát mép contig hay alignment mơ hồ đều là *chưa xác định*, có mask riêng.
3. **Mọi thứ học từ dữ liệu chỉ dùng train** (family, reference, từ điển biến thể, chuẩn hóa, CNN, điểm xếp hạng).

## 2. Annotation và inventory protein

**Annotation:** Bakta v1.12.0 (database v6.0) của nhóm, cho 1.630 mẫu: FAA (protein), FFN (CDS), GFF3 (tọa độ). Lượt xử lý "phần 2" trước đó dùng Prokka 1.14.6 `--noanno` + AMRFinderPlus 4.2.7 (database `2026-08-07.1`) trên pilot và snapshot 778 mẫu; nay chỉ còn là lịch sử.

**Inventory v1** (`mic_gnn/protein_inventory/`, script `build_inventory.py`): một dòng mỗi protein, **8.451.484 protein** của 1.630 isolate; trường chính: trình tự aa, CDS, contig, tọa độ 1-based, strand, `gene_annotation` (ký hiệu gene Bakta), `product`, trạng thái mapping STRING, liên kết biến thể, `quality_mask` (ví dụ `near_contig_edge_30bp`). File nén ở `inventory_v1/samples/<id>.tsv.gz` (không nằm trong git).

**Nối AMRFinder** (`link_amrfinder.py`, `merge_amrfinder.py`) → `inventory_v1/amrfinder_exact_links.tsv`: **45.473 lời gọi trên 44.605 protein** (6.154 `ALLELEX`). Quy tắc bảo thủ: contig gốc và contig Bakta có trình tự giống hệt và duy nhất, tọa độ CDS khớp chính xác (hoặc chỉ khác codon kết thúc), cùng strand. **10.980 lời gọi không nối được** vẫn nằm trong file AMRFinder gốc. Bảng nối chỉ có 2.597 dòng đột biến điểm (POINT), nên **luôn đọc đột biến điểm từ file thô `*_amr.txt`** (cột `Subtype` bắt đầu bằng `POINT`), không từ bảng nối.

## 3. Mapping STRING

STRING v12.0 (taxon 272620) cho liên hệ chức năng giữa protein (8 kênh bằng chứng, `combined_score`). Mapping kế thừa từ HuyDD chỉ áp cho protein AMR/VIRULENCE: BLASTp 2.17.0+ tới chuỗi STRING, ngưỡng thử identity ≥ 90%, coverage ≥ 80% (thư mục `graph_model/pilot_mapping_checked_90_80`). Trạng thái trong inventory: `mapped_existing`, `selected_unmapped`, `selected_no_mapping_record`, `not_submitted_existing_selection` (chưa từng gửi đi, **không** phải no-hit).

Hệ quả đã đo (08/11/2026): trung vị chỉ **65 protein map mỗi isolate** (1,2%), chủ yếu yếu tố độc lực; **mọi** blaKPC/NDM/OXA-48 đều `selected_unmapped`; khoảng 46% cạnh family–family có ở ≥ 90% isolate. STRING ID vì vậy chỉ là thuộc tính để chiếu cạnh, không phải định danh protein.

## 4. Gene family

`mic_gnn/gene_family/`. Family là nhóm gene tương đồng, dùng để nối cùng một gene giữa các isolate.

1. **Panaroo 1.8.1** trên GFF Bakta của **1.142 isolate train** (`--clean-mode strict --remove-invalid-genes`, script `run_train_panaroo.py`) → **16.106 family**, 5.858.301/5.892.753 protein train có membership (`import_panaroo.py`).
2. Cố định reference train (chuỗi thành viên, khử trùng trong family), gán protein validation/test bằng **BLASTp**: identity ≥ 90%, coverage query và subject ≥ 80% trên một HSP, E-value ≤ 1e-10; chọn bit score cao nhất, đồng điểm → `ambiguous` (`build.py`).
3. Protein không gán được giữ trình tự và đặc trưng riêng, family `unknown`.

**Family số 0** (tên rỗng trong `corpus.pt: family_names`) là nhóm "chưa gán được family", không phải một gene: protein validation/test không đạt ngưỡng BLAST ở bước 2, và một ít protein train Panaroo không giữ, đều được gán số 0 làm chỗ giữ tạm. Chiếm 0,5% protein train, 3% protein validation. Phải loại nó khi dùng family làm đỉnh hoặc làm đặc trưng có/không; nếu giữ làm đỉnh đồ thị, nó nối với 4.004 family khác.

Tên family dạng `blaKPC~~~blaKPC2` (ghép tên gene của các thành viên) hoặc `group_1234` (không có tên gene). Khi đổi split, **phải dựng lại** Panaroo và reference từ train mới.

## 5. Đặc trưng của từng protein (đầu vào encoder)

Tạo trong `mic_gnn/shared_encoder/` (`prepare.py --stage corpus|families`, `sequence.py`, `features.py`, `audit_inputs.py`), lưu ở `shared_encoder/exploratory_seed42/` (`protein_graphs.pt`, `samples/<id>.pt`, `corpus.pt`, không nằm trong git):

| Đặc trưng | Cách tạo | Kích thước |
|---|---|---|
| Biến thể so với reference của family | Gióng hàng toàn cục với reference train; sự kiện thay/thêm/xóa aa và sự kiện nucleotide trong CDS (gồm SNP đồng nghĩa), băm vào vector | 128 |
| Embedding chuỗi | CNN tự huấn luyện kiểu che 15% amino acid rồi đoán lại, **chỉ trên chuỗi train**, rồi đóng băng; vector = mean ‖ max theo vị trí | 128 |
| Cờ chất lượng | Allele đã xác thực, gần mép contig, dịch CDS khớp, alignment rõ ràng, … | 12 |
| Family | Embedding học được của `family_id` | học được |
| Allele | Embedding allele AMRFinder (`ALLELEX`) | học được |

Không dùng ESM. Gene lõi gần như luôn có một giá trị `allele` duy nhất (ví dụ gyrA, parC, ompK36 ở 100% isolate), nên thông tin đột biến điểm phải lấy từ AMRFinder POINT (`load_point_mutations` trong `multidrug/data.py`, hoặc node `pm:` của Idea 9).

**Đặc trưng biến thể của baseline M6 v2** (`baselines/build_variant_inputs.py`, cho node STRING): reference mỗi node chọn từ train (CDS hợp lệ phổ biến nhất); gióng hàng Biopython (match 2, mismatch −1, gap-open −5, gap-extend −0,5); event có vị trí; từ điển event train → embedding 32 chiều; 18 descriptor mỗi node (identity, coverage, tỷ lệ thay/chèn/xóa, thiếu đầu/cuối, stop nội bộ, …); thêm hai node porin OmpK35/OmpK36 không có cạnh.

## 6. Đồ thị

### 6.1. Đồ thị STRING theo isolate (M6, E4, nhánh B–D)

Node là STRING ID duy nhất trong isolate (hai protein cùng ID bị gộp ở bản cũ), cạnh lấy từ STRING khi hai đầu cùng có mặt, 8 kênh bằng chứng chia 1.000. Script lịch sử `mic_gnn/graph_model/pilot_mapping.py`, `build_graphs_gpu.py`.

### 6.2. G1: bối cảnh gene

Mỗi isolate một đồ thị, dựng chỉ từ vị trí gene, **không dùng nhãn, STRING hay family**:

- **Cạnh:** hai gene cùng contig, thứ hạng tọa độ cách nhau ≤ k = 3, hai chiều. Đặc trưng cạnh (4): khoảng cách thứ hạng / k, log(khoảng cách bp), cùng strand, nguồn nằm trước đích.
- **Đặc trưng node vị trí (2):** số láng giềng còn lại mỗi phía (tối đa k), để phân biệt "bối cảnh bị cắt ở mép contig" với "không có láng giềng".
- **v1** (`mic_gnn/context_graph/build_context_graph.py`): mọi protein, trung vị ~29.900 cạnh mỗi isolate.
- **v2** (`mic_gnn/multidrug/build_amr_context.py` → `ctx_r5_seed42/`): chỉ giữ gene trong **bán kính 5 gene** quanh hạt giống (gene AMR từ bảng nối AMRFinder và gene phần tử di động), trung vị **566 node, 2.736 cạnh**. Node có 22 cờ: 2 vị trí, 11 lớp AMRFinder (β-lactam, aminoglycoside, quinolone, tetracycline, sulfonamide, trimethoprim, fosfomycin, phenicol, macrolide, efflux/đa thuốc, khác), 2 phân lớp (carbapenem, cephalosporin), đột biến điểm, stress, độc lực, 4 cờ MGE (integrase, transposase/IS, recombinase, tiếp hợp; regex trên chú thích Bakta).

Cờ CARBAPENEM của AMRFinder gồm cả enzyme lẫn porin: train có 428 protein enzyme và 359 protein porin; validation chỉ 37 KPC, 0 porin.

### 6.3. Tập node đã xếp hạng (Idea 9, chưa huấn luyện)

Giảm ~5.000 protein mỗi isolate xuống một tập nhỏ trong **không gian id node chung** (16.107 family, rồi 93 node đột biến điểm `pm:`; `multidrug/runs/rank_mi/node_names.json`). Cùng một gene luôn có cùng id ở mọi isolate; "đồ thị to" là hợp các tập đã chọn trên train.

**Đỉnh đột biến điểm `pm:`.** Một đỉnh cho mỗi đột biến điểm AMRFinder gọi (cột `Subtype` bắt đầu bằng `POINT` trong file thô `*_amr.txt`; từ vựng 93 đột biến lấy trên train), ví dụ `pm:gyrA_S83I` (amino acid 83 của gyrA đổi S → I, gây kháng quinolone). Cần xét vì gyrA, parC, ompK35/36 có ở gần 100% isolate: đỉnh family của chúng luôn bật nên không phân biệt được chủng; thông tin nằm ở đột biến. Đỉnh `pm:` bật khi isolate mang đột biến đó. Trên đồ thị G1, đỉnh `pm:` không có cạnh theo vị trí (đột biến nằm trong gene, không phải gene riêng trên contig); quyết định hiện tại và hướng cải tiến ở [tài liệu 03, mục 8](03_MO_HINH_KET_QUA.md#8-việc-tiếp-theo-và-các-ý-tưởng).

| Độ đo | Script | Ý tưởng | Kích thước mỗi isolate |
|---|---|---|---|
| B: mutual information | `rank_nodes_mi.py` | NMI giữa có/không node và R/S, chỉ trên train; chọn top-kd mỗi thuốc rồi hợp | union kd = 25: trung vị 173 |
| F: prior sinh học | `rank_nodes_prior.py` | Không nhãn: gene AMRFinder (T0), + danh sách curated (T0c), + cùng operon (T1), + vùng ≤ 5 kb (T2) / ≤ 15 kb (T3) | T1: 71; T3: 83 |

Chi tiết, số liệu và hạn chế: [Idea 9](../Idea%209%20-%20Xep%20hang%20node%20theo%20MI.md). Tổng quan các độ đo A–F: [Độ đo xếp hạng node](../Độ%20đo%20xếp%20hạng%20node%20protein.md).

## 7. Đặc trưng thuốc

`mic_gnn/multidrug/build_drug_features.py` → `drug_features.npz` (RDKit chỉ cần khi dựng lại):

| Biểu diễn | Kích thước | Nguồn |
|---|---|---|
| One-hot thuốc | 20 | Danh mục |
| One-hot nhóm thuốc | 7 | Carbapenem (imipenem, meropenem); cephalosporin (cefazolin, cefepime, cefoxitin, ceftazidime, ceftriaxone, cefuroxime); penicillin ± ức chế (ampicillin, ampicillin/sulbactam, piperacillin/tazobactam); monobactam (aztreonam); aminoglycoside (amikacin, gentamicin, tobramycin); fluoroquinolone (ciprofloxacin, levofloxacin); khác (tetracycline, trimethoprim/sulfamethoxazole, nitrofurantoin) |
| Fingerprint Morgan | 1.024 | SMILES PubChem (`drug_smiles.tsv`), bán kính 2, log-count; thuốc phối hợp cộng fingerprint thành phần |
| `molid` | 1.044 | Fingerprint + one-hot |

## 8. Lệnh chạy chính

```bash
PY=/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python
# inventory và nối AMRFinder (đầu ra mới, không ghi đè)
python mic_gnn/protein_inventory/build_inventory.py --output mic_gnn/protein_inventory/inventory_new
python mic_gnn/protein_inventory/link_amrfinder.py --output <thu_muc_moi>
# đặc trưng protein
$PY -u mic_gnn/shared_encoder/prepare.py --stage corpus   --output mic_gnn/shared_encoder/exploratory_seed42
$PY -u mic_gnn/shared_encoder/prepare.py --stage families --output mic_gnn/shared_encoder/exploratory_seed42
$PY -u mic_gnn/shared_encoder/sequence.py --output mic_gnn/shared_encoder/exploratory_seed42
$PY -u mic_gnn/shared_encoder/features.py --output mic_gnn/shared_encoder/exploratory_seed42
# G1 v2 (~3 phút) và xếp hạng node
$PY mic_gnn/multidrug/build_amr_context.py --output mic_gnn/multidrug/ctx_r5_seed42
$PY mic_gnn/multidrug/rank_nodes_mi.py
$PY mic_gnn/multidrug/rank_nodes_prior.py --workers 10 --output mic_gnn/multidrug/runs/rank_prior_v2   # ~10 phút, nghẽn đĩa
```

Lệnh chi tiết, đầu ra và kiểm tra của từng bước nằm trong README cạnh code ([protein_inventory](../mic_gnn/protein_inventory/README.md), [gene_family](../mic_gnn/gene_family/README.md), [shared_encoder](../mic_gnn/shared_encoder/README.md), [context_graph](../mic_gnn/context_graph/README.md), [multidrug](../mic_gnn/multidrug/README.md)).
