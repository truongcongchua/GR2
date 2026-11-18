# Báo cáo tuần 12/11/2026: nội dung slide

Đồ thị bối cảnh gene (G1) và đồ thị giữa các thuốc (ML-GCN) cho dự đoán MIC 20 kháng sinh.

Quy ước trong file:
- **Nội dung slide:** chữ đưa lên slide. Giữ ngắn.
- **Sơ đồ:** cần vẽ gì, gồm những thành phần nào.
- **Lời nói:** giải thích bằng lời khi trình bày, không đưa lên slide.

Thuật ngữ: xem [Từ điển thuật ngữ](TU_DIEN_THUAT_NGU.md).

Mọi số liệu là **validation** của split tránh mẫu gần trùng (`exploratory_species_qc_seed42`): 164 isolate, 3 seed. **Test chưa đọc.**

---

## Slide 1. Tuần này làm gì và kết quả chính

**Nội dung slide**
- Mục tiêu: kiểm tra xem **thêm đồ thị** (khối ② và ⑤ ở sơ đồ kiến trúc) có giúp dự đoán MIC cho cả 20 kháng sinh không.
- Hai loại đồ thị, mỗi loại lấy ý tưởng từ một lĩnh vực khác:
  1. **G1, đồ thị bối cảnh gene** (gene nào nằm cạnh gene nào trên DNA). Bản sửa lấy ý từ mạng xã hội (H2GCN).
  2. **ML-GCN, đồ thị giữa 20 thuốc** (thuốc cùng nhóm chia sẻ thông tin). Ý từ phân loại ảnh đa nhãn.
- Kết quả:
  - Bản sửa G1 **hết làm hại** (trước đó hại nặng nhóm carbapenem), nhưng cạnh thật **vẫn không tốt hơn** cạnh xáo trộn hoặc không cạnh.
  - ML-GCN **không tốt hơn** đồ thị gán sai tên thuốc.
  - Phát hiện phụ: kết luận cũ "fingerprint tốt hơn one-hot" **không đứng vững** khi bỏ G1.

**Sơ đồ:** không cần. Có thể đặt 3 ô màu: xanh = "sửa được lỗi", xám = "chưa có lợi ích", cam = "cần kiểm tra lại".

**Lời nói:** Tuần này là kết quả âm, nhưng là kết quả âm có đối chứng đầy đủ. Mỗi lần thêm đồ thị, em đều chạy kèm một bản "đồ thị sai" để biết phần cải thiện có đến từ cấu trúc đồ thị hay không.

---

## Slide 2. Kiến trúc tổng thể

**Nội dung slide:** chỉ có sơ đồ lớn, kèm một dòng chú thích:
"Một mô hình cho 20 thuốc. Ô xám luôn có. Ô đỏ (G1) và ô xanh (ML-GCN) là hai phần tuần này bật/tắt để thử."

**Sơ đồ 2: kiến trúc tổng thể** (sơ đồ chính của báo cáo; các slide sau phóng to từng khối)

```
 ┌──────────────────────────────── PHÍA GENE (một isolate, ~5.000 protein) ────────────────────────────────┐
 │                                                                                                          │
 │  Mỗi protein p:                                                                                          │
 │  [biến thể so với reference] [embedding chuỗi CNN] [cờ chất lượng] [family] [allele]                     │
 │                         │                                                                                │
 │                         ▼                                                                                │
 │            ① ENCODER PROTEIN (dùng chung) ──► h_p  (vector 64 chiều, mỗi protein một vector)             │
 │                         │                                                                                │
 │          ┌──────────────┴───────────────────────────────┐                                                │
 │          │ ~4.600 protein còn lại                         │ ~566 gene quanh gene AMR / phần tử di động     │
 │          │ giữ nguyên u_p = h_p                           ▼                                                │
 │          │  (= NHÁNH TẬP)                 ╔══ ② NHÁNH ĐỒ THỊ G1 (tùy chọn) ═════════════════╗           │
 │          │                                ║ cộng cờ AMR/MGE → truyền tin 1–2 lớp trên cạnh  ║           │
 │          │                                ║ chế độ cạnh: thật | xáo trộn | không cạnh       ║           │
 │          │                                ║ ghép: THAY THẾ (u=c)  hoặc  CỔNG (u = h + g⊙c)  ║           │
 │          │                                ╚═════════════════════════╤═══════════════════════╝           │
 │          └──────────────────────────┬─────────────────────────────────┘                                  │
 │                                     ▼                                                                    │
 │                 tập vector {u_p} của cả isolate                                                          │
 │                                     ▼                                                                    │
 │            ③ POOLING THEO THUỐC (attention): thuốc d hỏi "protein nào quan trọng với tôi?" ◄── q_d ───┐  │
 │                                     ▼                                                                │  │
 │                 z_{i,d}: 20 vector isolate, mỗi thuốc một vector                                     │  │
 └─────────────────────────────────────┼────────────────────────────────────────────────────────────────┼──┘
                                       │                                                                │
 ┌──────── PHÍA THUỐC (20 thuốc) ──────┼────────────────────────────────────────────────────────────────┼──┐
 │  đặc trưng thuốc: one-hot | fingerprint | cả hai                                                     │  │
 │          ▼                                                                                           │  │
 │  ④ MLP ──► e_d ──► ╔═ ⑤ ML-GCN (tùy chọn): e_d ← e_d + GCN(đồ thị 20 thuốc) ═╗ ──► e_d ─────────────┘  │
 │                    ╚══════════════════════════════════════════════════════════╝        │                │
 └────────────────────────────────────────────────────────────────────────────────────────┼────────────────┘
                                       ▼                                                  │
               ⑥ HEAD dùng chung: MLP([z_{i,d} ‖ e_d]) ◄───────────────────────────────────┘
                                       ▼
               μ_{i,d} = (MIC trung bình train của thuốc d) + Δ ,   σ_{i,d} > 0
                                       ▼
               ⑦ LOSS: NLL có xét cận (nhãn ≤, >, chính xác); trung bình trong từng thuốc rồi qua 20 thuốc
```

Khi vẽ trên slide:
- Ô ①③④⑥⑦ màu xám (luôn có).
- Ô ② màu đỏ, ô ⑤ màu xanh dương, viền nét đứt để thể hiện "bật/tắt được".
- Mũi tên `e_d` tách làm hai: một vào ③ (làm câu hỏi attention q_d), một vào ⑥.
- Đánh số ①–⑦ để các slide sau gọi theo số.

Bản Mermaid (dán vào draw.io, Notion hoặc mermaid.live để có hình nhanh):

```mermaid
flowchart TB
  subgraph GENE["Phía gene: một isolate, ~5.000 protein"]
    IN["Mỗi protein: biến thể · embedding chuỗi · cờ chất lượng · family · allele"] --> ENC["① Encoder protein → h_p"]
    ENC -->|"~4.600 protein còn lại: u = h (nhánh tập)"| SET["Tập vector u_p"]
    ENC -->|"~566 gene quanh AMR/MGE"| G1["② Nhánh đồ thị G1 (tùy chọn)<br/>cạnh: thật / xáo trộn / không cạnh<br/>ghép: thay thế hoặc cổng"]
    G1 --> SET
    SET --> POOL["③ Pooling theo thuốc (attention)"]
    POOL --> Z["z_i,d: 20 vector, mỗi thuốc một"]
  end
  subgraph DRUG["Phía thuốc: 20 thuốc"]
    DF["Đặc trưng thuốc: one-hot / fingerprint / cả hai"] --> DM["④ MLP → e_d"]
    DM --> GCN["⑤ ML-GCN (tùy chọn): e + GCN(đồ thị thuốc)"]
  end
  GCN -->|"câu hỏi q_d"| POOL
  Z --> HEAD["⑥ Head: MLP([z ‖ e])"]
  GCN --> HEAD
  HEAD --> OUT["μ = MIC trung bình train + Δ, σ"]
  OUT --> LOSS["⑦ NLL có xét cận, trung bình theo thuốc"]
  style G1 fill:#fdd,stroke:#c00,stroke-dasharray:5
  style GCN fill:#ddf,stroke:#00c,stroke-dasharray:5
```

**Lời nói:**
- Toàn bộ báo cáo xoay quanh hình này.
- Phần xám là mô hình nền đã có từ trước.
- Tuần này em thử hai phần màu: ô đỏ ở phía gene, ô xanh ở phía thuốc. Mỗi lần chỉ bật một phần, để biết cải thiện (nếu có) đến từ đâu.

---

## Slide 3. Các khối luôn có: encoder, nhánh tập, pooling, thuốc, head

**Nội dung slide** (mỗi khối 1–2 dòng, đánh số như slide 2)

- **① Encoder protein.** Mỗi protein ghép 5 loại thông tin, đi qua một lớp Linear + ReLU, ra vector \(h_p\) 64 chiều. Cùng một encoder cho mọi protein và mọi isolate.
  - Biến thể so với reference của family: hash 128 chiều các đột biến.
  - Embedding chuỗi 128 chiều từ CNN tự huấn luyện trên train, đóng băng.
  - 12 cờ chất lượng (allele đã xác thực, gần mép contig, …).
  - Embedding family (Panaroo, train).
  - Embedding allele (AMRFinder, train).
- **Nhánh tập.** Coi isolate là một **tập** protein, không quan tâm thứ tự hay vị trí: \(u_p = h_p\). Đây là mô hình nền (cấu hình tên `*_set`).
- **③ Pooling theo thuốc.**
  - Attention: mỗi thuốc \(d\) có một câu hỏi \(q_d\) (sinh từ vector thuốc \(e_d\)), chấm điểm từng protein, rồi cộng có trọng số: \(z_{i,d} = \sum_p a_{p,d}\, v_p\). 4 head.
  - Bản đơn giản hơn: mean + max chung cho mọi thuốc (`meanmax_*`).
- **④ Biểu diễn thuốc.** Đặc trưng thuốc qua MLP, ra \(e_d\):
  - One-hot: 20 chiều, chỉ cho biết "đây là thuốc nào".
  - One-hot nhóm thuốc: 7 nhóm.
  - Fingerprint Morgan từ SMILES PubChem: 1.024 chiều, cho biết cấu trúc phân tử.
  - Fingerprint + one-hot (`molid`).
- **⑥ Head dùng chung.** MLP trên \([z_{i,d} \,\|\, e_d]\) cho \(\Delta\) và \(\sigma\); \(\mu = \)MIC trung bình train của thuốc \(d\) \(+\, \Delta\).
- **⑦ Loss.** Nhãn `≤ 4` thì tính xác suất MIC rơi vào \((-\infty, 4]\); nhãn `> 16` thì tính \((16, +\infty)\). Cặp thiếu nhãn bị bỏ qua (mask). Trung bình trong từng thuốc trước, để thuốc nhiều nhãn không lấn át.
- **Huấn luyện:**
  - AdamW, lr 10⁻³, batch 16 isolate, tối đa 120 epoch.
  - Dừng sớm sau 20 epoch không cải thiện macro NLL trên validation.
  - Width 64, cùng ngân sách cho mọi cấu hình.

**Sơ đồ 3: attention theo thuốc** (khối ③ phóng to)
- Một hàng ~10 ô protein (KPC, CTX-M, gyrA, tnpA, gene khác…).
- Ba thuốc ở trên: meropenem, ceftriaxone, ciprofloxacin. Mỗi thuốc nối tới các protein bằng mũi tên có độ dày theo trọng số attention: meropenem nối dày tới KPC, ciprofloxacin nối dày tới gyrA.
- Bên phải: mỗi thuốc ra một vector \(z\) riêng.
- Ghi chú: đây là minh họa ý tưởng, không phải attention đo được.

**Lời nói:**
- Nhánh tập là cách đơn giản nhất: mô hình chỉ biết isolate có những protein nào, không biết protein nào nằm cạnh protein nào.
- Attention theo thuốc giúp mỗi thuốc nhìn vào nhóm gene của riêng nó, thay vì dùng chung một vector cho cả 20 thuốc.

---

## Slide 4. Khối ② nhánh đồ thị G1: bối cảnh gene

**Nội dung slide**
- **Vì sao:** trên DNA, gene kháng thuốc thường nằm cạnh **phần tử di động** (transposon, IS, integron), ví dụ blaKPC nằm trong Tn4401. Bối cảnh này có thể mang thông tin mà riêng việc có/không gene chưa có (promoter từ IS, plasmid…).
- **Dựng đồ thị con G1** cho từng isolate, chỉ từ genome, không dùng nhãn:
  - Hạt giống: gene AMR (AMRFinder) và gene phần tử di động (integrase, transposase/IS, recombinase, tiếp hợp).
  - **Node:** gene trong bán kính 5 gene quanh hạt giống, trên cùng contig. Trung vị 566 trong ~5.157 protein.
  - **Cạnh:** hai gene cách nhau ≤ 3 vị trí trên contig. Trung vị 2.736 cạnh có hướng.
  - **Đặc trưng cạnh (4)**, mô tả quan hệ giữa hai gene kề nhau:
    - Khoảng cách thứ hạng: hai gene cách nhau 1, 2 hay 3 vị trí (chia cho 3).
    - Khoảng cách bp: khoảng trống DNA giữa hai gene (log, 0 nếu chồng lấn).
    - Cùng chiều phiên mã: 1 nếu hai gene cùng đọc theo một hướng.
    - Gene nguồn nằm trước: 1 nếu cạnh đi từ gene ở vị trí nhỏ hơn sang lớn hơn trên contig. Mỗi cặp có hai cạnh ngược chiều, cờ này phân biệt chúng.
  - **Đặc trưng node (22)**:
    - 2 giá trị vị trí: gene này cách đầu trái / đầu phải của contig bao xa (tối đa 5 gene). Dùng để biết bối cảnh có bị cắt cụt vì contig ngắn không.
    - 10 cờ lớp kháng thuốc theo AMRFinder (β-lactam, aminoglycoside, quinolone, tetracycline, sulfonamide, trimethoprim, fosfomycin, phenicol, macrolide, bơm đẩy đa thuốc) + 1 cờ "lớp khác".
    - 2 cờ phân lớp: carbapenem, cephalosporin.
    - 1 cờ đột biến điểm (kháng do đột biến, không phải do gene lạ).
    - 2 cờ khác của AMRFinder: gene chịu stress (kim loại nặng…), gene độc lực.
    - 4 cờ phần tử di động: integrase, transposase/IS, recombinase, gene tiếp hợp.
- **Xử lý trong khối ②:**
  1. **Vào:** \(c^{(0)}_p = h_p + \text{Linear}(\text{cờ node})\).
  2. **Truyền tin** 1–2 lớp. Mỗi cạnh có một cổng học được (tùy hai đầu và đặc trưng cạnh) quyết định nghe láng giềng bao nhiêu. Có residual và LayerNorm. Ra \(c_p\).
  3. **Ghép về tập protein**, một trong hai cách:
     - **Thay thế** (bản đầu): \(u_p = c_p\). Vector gốc mất.
     - **Cổng** (bản sửa): \(u_p = h_p + \sigma(W[h_p\|c_p]) \odot \text{proj}(c_p)\). Vector gốc được giữ.
  4. Protein ngoài đồ thị con giữ \(u_p = h_p\). Sau đó mọi protein đi vào cùng khối ③.
- **Lưu ý:** nhánh đồ thị **không tạo vector riêng** để ghép với nhánh tập; nó **sửa vector** của các gene trong đồ thị con, rồi đưa chung vào pooling.

**Sơ đồ 4a: một đoạn contig thành đồ thị**
- Hàng trên: contig vẽ thành dãy mũi tên gene `tnpR → tnpA → ISKpn7 → blaKPC → ISKpn6 → …`. Tô blaKPC đỏ, gene di động xanh lá, gene khác xám.
- Mũi tên xuống: cùng các gene thành node tròn, mỗi node nối với gene cách ≤ 3 vị trí.
- Vòng nét đứt "bán kính 5 gene" quanh blaKPC.

**Sơ đồ 4b: luồng trong khối ②**

```
h_p ──► (+ Linear(cờ AMR/MGE)) ──► c⁽⁰⁾ ──► [lớp truyền tin 1] ──► [lớp truyền tin 2] ──► c_p ──► GHÉP ──► u_p
                                              ▲ cạnh + đặc trưng cạnh + cổng cạnh             (thay thế / cổng)
```

**Lời nói:** Thầy biết rõ hơn em về sinh học của Tn4401. Phần em đóng góp là cách đưa bối cảnh đó vào mô hình và cách kiểm tra nó có thật sự giúp không.

---

## Slide 5. Ba chế độ cạnh (đối chứng) và tên các cấu hình

**Nội dung slide**
- Muốn biết **cấu trúc DNA thật** có giúp không, phải so với các bản giống hệt nhưng sai cấu trúc. Ba chế độ dùng **cùng node, cùng đặc trưng node, cùng số tham số**, chỉ khác cạnh:

| Chế độ | Cạnh | Mô hình thấy gì | Trả lời câu hỏi |
|---|---|---|---|
| **Cạnh thật** (`real`) | Gene kề nhau trên contig | Bối cảnh thật | — |
| **Cạnh xáo trộn** (`shuffled`) | Giữ nguyên khung cạnh, nhưng vector gene trong đồ thị con bị hoán vị ngẫu nhiên, nên láng giềng là gene bất kỳ trong cùng isolate | Đồ thị cùng hình dạng, bối cảnh sai | Lợi ích có phải do **đúng láng giềng** không? |
| **Không cạnh** (`noedges`) | Bỏ hết cạnh; các lớp vẫn chạy nhưng mỗi gene chỉ tự biến đổi | Cờ AMR/MGE trên từng gene, không có láng giềng | Lợi ích có phải do **truyền tin** không, hay chỉ do cờ node và thêm tham số? |

- **Quy tắc kết luận:** cạnh thật chỉ có ích khi tốt hơn **cả** xáo trộn **và** không cạnh. Nếu chỉ tốt hơn mô hình nền thì có thể do cờ node hoặc do mô hình to hơn.

- **Tên cấu hình** (dùng trong mọi bảng kết quả):

| Tên | ③ Pooling | ② G1 | Cạnh | Ghép | ④ Thuốc | ⑤ ML-GCN |
|---|---|---|---|---|---|---|
| `attn_set` | attention | tắt | — | — | one-hot | tắt |
| `meanmax_set` | mean+max | tắt | — | — | one-hot | tắt |
| `attn_real` / `attn_shuffled` / `attn_noedges` | attention | 2 lớp | thật / xáo trộn / không | thay thế | one-hot | tắt |
| `attn_real_mol` | attention | 2 lớp | thật | thay thế | fingerprint | tắt |
| `gate1_*` | attention | 1 lớp | 3 chế độ | **cổng** | one-hot | tắt |
| `gate2ir_*` | attention | 2 lớp + giữ 20% vector đầu mỗi lớp | 3 chế độ | **cổng** | one-hot | tắt |
| `attn_set_mol` / `attn_set_molid` | attention | tắt | — | — | fingerprint / fingerprint + one-hot | tắt |
| `mlgcn_class` / `mlgcn_shuffled` / `mlgcn_learned` | attention | tắt | — | — | fingerprint + one-hot | theo nhóm / hoán vị / tự học |

**Sơ đồ 5: ba hình nhỏ cạnh nhau**, cùng 6 node (KPC đỏ, tnpA, ISKpn6 xanh lá, 3 gene xám):
1. **Thật:** cạnh nối đúng theo thứ tự trên contig.
2. **Xáo trộn:** cùng các đường cạnh, nhưng nhãn node bị đổi chỗ (KPC giờ nằm cạnh 2 gene xám).
3. **Không cạnh:** 6 node rời, mỗi node có vòng tự lặp nhỏ ("chỉ tự biến đổi").

Dưới cùng ghi quy tắc: "Thật < Xáo trộn **và** Thật < Không cạnh ⇒ cấu trúc DNA có ích".

**Lời nói:**
- Bảng tên cấu hình để thầy đọc được các bảng kết quả phía sau.
- Mỗi tên ghép từ ba phần: cách pooling, nhánh G1 bật thế nào, và biểu diễn thuốc.

---

## Slide 6. Dữ liệu và cách đánh giá

**Nội dung slide**
- 1.630 isolate, 20 thuốc, nhãn đo bằng BD-Phoenix.
- Chia dữ liệu theo nhóm Mash (không để hai genome gần như giống hệt nhau nằm ở hai tập): 1.142 train, **164 validation** (3.161 cặp isolate–thuốc). Test để riêng, chưa dùng.
- Chỉ số chính: **macro NLL**, tính trung bình trong từng thuốc rồi trung bình đều 20 thuốc. Thấp hơn là tốt hơn.
  - Mốc M0 (chỉ đoán theo phân bố MIC train của từng thuốc): 0,844.
- Chỉ số lâm sàng: **VME** và **ME**, theo cách của Ryu và cộng sự (Sci Rep 2024, Table 2):
  - VME = isolate **kháng** bị đoán là **nhạy** / tổng isolate kháng (lỗi nguy hiểm).
  - ME = isolate **nhạy** bị đoán là **kháng** / tổng isolate nhạy.
  - Nhãn S/I/R theo CLSI 2017; bỏ nhóm I. Dự đoán lấy μ làm tròn về nấc pha loãng gần nhất rồi so với ngưỡng.
- Mỗi cấu hình chạy 3 seed (42–44). So hai cấu hình bằng **paired bootstrap**: so trên cùng các isolate, cho khoảng tin cậy 95%.

**Sơ đồ 6a: bảng 2×2 VME/ME**

```
                    Dự đoán S        Dự đoán R
Thật R (kháng)    VME (nguy hiểm)    đúng
Thật S (nhạy)      đúng              ME
```

Tô ô VME màu đỏ.

**Sơ đồ 6b (tùy chọn): trục log₂ MIC**, minh họa nhãn khoảng: một đoạn tô từ 16 đến +∞ cho nhãn `> 16`, một điểm cho nhãn chính xác.

**Lời nói:**
- Hạn chế cần nói rõ: validation chỉ có 164 isolate, và **chênh lệch giữa các seed khoảng 0,03–0,07**. Sai khác nhỏ hơn mức đó coi như chưa phân biệt được.
- Bootstrap chỉ đo nhiễu do chọn isolate, không đo nhiễu do seed. Vì vậy em chỉ tin một cải thiện khi cả 3 seed cùng chiều.

---

## Slide 7. Vấn đề của G1 bản đầu: làm mịn quá mức

**Nội dung slide**
- Bản đầu: sau truyền tin, **thay** vector gốc của gene bằng vector đã trộn với láng giềng.
- Kết quả (tuần trước):
  - Cạnh thật **tệ hơn** không cạnh (macro NLL 0,711 so với 0,671).
  - Phần tệ đi chủ yếu ở carbapenem.
  - **VME carbapenem 81%**: 81% isolate kháng carbapenem bị đoán là nhạy.
- Chẩn đoán:
  - Cosine giữa hai gene kề nhau tăng từ khoảng 0,39 lên **0,75–0,91**, tức các gene gần như giống hệt nhau sau truyền tin.
  - Attention của meropenem trên blaKPC giảm từ 0,067 về **0,000**.
- Nguyên nhân: láng giềng của blaKPC (transposase…) cũng có ở isolate nhạy. Trộn vào thì tín hiệu riêng của blaKPC bị loãng. Trong lý thuyết đồ thị, đây là hiện tượng **dị tính** (heterophily): node kề nhau lại khác nhau.

**Sơ đồ 7: trước và sau truyền tin**
- Bên trái "trước": 4 node màu khác nhau (blaKPC đỏ, tnpA xanh, ISKpn6 xanh, gene khác xám).
- Bên phải "sau 2 lớp": cả 4 node cùng một màu tím nhạt.
- Dưới mỗi bên ghi: "cosine 0,39" → "cosine 0,75–0,91", "attention trên KPC 0,067" → "0,000".

**Lời nói:** Đây là lỗi thiết kế, không phải do G1 vô dụng. Mô hình làm mất chính gene quan trọng nhất. Vì vậy tuần này em sửa đúng điểm này trước khi kết luận gì về G1.

---

## Slide 8. Bản sửa G1: giữ vector gốc, thêm bối cảnh qua cổng

**Nội dung slide**
- Ý tưởng mượn từ **mạng xã hội**: H2GCN (NeurIPS 2020) xử lý đồ thị dị tính bằng cách **tách vector của chính node khỏi vector láng giềng**.
- Công thức:
  \(u = h + \text{cổng} \odot \text{bối cảnh}\), với cổng \(= \sigma(W[h \,\|\, c])\).
  - \(h\): vector gốc của gene, không bao giờ bị thay.
  - \(c\): vector sau truyền tin.
  - Cổng khởi tạo gần đóng (≈ 0,11): ban đầu mô hình gần như bản không có đồ thị, chỉ mở cổng khi bối cảnh có ích. Sau huấn luyện, cổng mở trung bình 0,31–0,38.
- Hai biến thể:
  - `gate1`: 1 lớp truyền tin.
  - `gate2ir`: 2 lớp + initial residual (mỗi lớp giữ lại 20% vector ban đầu).
- Mỗi biến thể chạy đủ **3 chế độ cạnh** ở slide 5.

**Sơ đồ 8: khối cổng** (phóng to phần "ghép" của khối ②)

```
h (vector gốc) ─────────────────────────────┬──► (+) ──► u
     │                                       │     ▲
     └──► Truyền tin qua G1 ──► c ──► proj ──┼──► (×)
                                  │          │     ▲
                                  └──► [h‖c] ──► σ ──► cổng (0…1)
```

Nhấn mạnh đường thẳng của \(h\) đi thẳng tới đầu ra.

**Lời nói:** Khác biệt duy nhất so với bản đầu là đường thẳng của \(h\): vector gốc của blaKPC luôn đi tới pooling, bối cảnh chỉ được cộng thêm.

---

## Slide 9. Kết quả G1 bản sửa

**Nội dung slide: bảng macro NLL (thấp hơn tốt hơn; trung bình ± độ lệch chuẩn, 3 seed)**

| Biến thể | Cạnh thật | Cạnh xáo trộn | Không cạnh |
|---|---:|---:|---:|
| Bản đầu (thay vector gốc) | 0,711 ± 0,017 | 0,660 ± 0,013 | 0,671 ± 0,028 |
| `gate1` | 0,666 ± 0,007 | 0,684 ± 0,018 | 0,653 ± 0,030 |
| `gate2ir` | 0,655 ± 0,013 | 0,651 ± 0,025 | **0,639 ± 0,032** |

Mốc: không dùng G1 (`attn_set`) 0,669; M0 0,844.

- **Sửa được lỗi:**
  - Cosine giữa gene kề nhau còn 0,50–0,55.
  - Carbapenem gần như hết bị hại: so với không cạnh, chênh +0,009 (CI −0,046 đến 0,064); bản đầu là +0,261.
  - **VME carbapenem từ 81% còn 15%.**
- **Cạnh thật vẫn không có ích:** `gate2ir_real` − `gate2ir_noedges` = +0,015 (CI −0,002 đến 0,034). Cạnh thật ngang cạnh xáo trộn.
- **Cải thiện nhỏ đến từ cổng, không từ cạnh:** `gate2ir` không cạnh tốt hơn bản đầu không cạnh 0,032 (CI −0,047 đến −0,016), nhưng seed 44 ngược chiều.

**Sơ đồ 9: biểu đồ cột nhóm**
- Trục x: 3 biến thể (bản đầu, gate1, gate2ir).
- Mỗi nhóm có 3 cột: cạnh thật (đỏ), xáo trộn (xám), không cạnh (xanh), kèm thanh lỗi theo seed.
- Đường ngang nét đứt ở 0,669 (không G1).
- Nhìn vào thấy ngay: ở gate1/gate2ir, cột đỏ không thấp hơn hai cột kia.

**Sơ đồ phụ (nếu có chỗ):** cột nhỏ "VME carbapenem": bản đầu 81% → gate2ir 15% → không G1 12%.

**Lời nói:** Kết luận trung thực là: G1 bây giờ không còn hại, nhưng chưa có bằng chứng nó giúp. Thông tin bối cảnh có thể đã nằm sẵn trong cờ AMRFinder trên từng gene, hoặc 164 isolate validation chưa đủ để thấy.

---

## Slide 10. Ý tưởng ML-GCN: đồ thị giữa 20 thuốc

**Nội dung slide**
- Ý tưởng mượn từ **thị giác máy tính, phân loại ảnh đa nhãn**: ML-GCN (Chen và cộng sự, CVPR 2019). Một ảnh có nhiều nhãn liên quan nhau ("ngựa" và "yên ngựa"), nên dựng đồ thị trên các nhãn.
- Tương ứng: ảnh là isolate, nhãn là 20 thuốc. Thuốc cùng nhóm có cơ chế kháng chung, nên có thể chia sẻ thông tin.
- Cách làm: vector mỗi thuốc đi qua GCN 2 lớp trên đồ thị thuốc, **có residual** (\(e \leftarrow e + \text{GCN}(e)\)) để mỗi thuốc vẫn giữ danh tính riêng.
- Đồ thị thuốc dựng sẵn, không tinh chỉnh:
  - Cạnh 1 giữa hai thuốc cùng nhóm.
  - Cạnh 0,5 giữa các nhóm β-lactam.
  - Nhóm "khác" (tetracycline, TMP-SMX, nitrofurantoin) không nối với nhau.
- Đây là khối ⑤ trong sơ đồ tổng thể. Phía gene **không dùng G1** (khối ② tắt), để mọi khác biệt chỉ đến từ đồ thị thuốc.
- Vector thuốc sau GCN được dùng ở **hai chỗ**: làm câu hỏi attention ở khối ③ và làm đầu vào head ở khối ⑥.
- Đối chứng:
  - Không có đồ thị (`attn_set_molid`).
  - Cùng đồ thị nhưng **hoán vị tên thuốc** (`mlgcn_shuffled`).
  - Đồ thị do mô hình tự học (`mlgcn_learned`).

**Sơ đồ 10a: phép tương tự**, hai hàng song song:
- Hàng trên: ảnh → {người, ngựa, yên ngựa}, có cạnh ngựa–yên ngựa.
- Hàng dưới: genome isolate → {meropenem, imipenem, ceftriaxone, …}, có cạnh meropenem–imipenem.

**Sơ đồ 10b: đồ thị 20 thuốc** (vẽ bằng tay hoặc networkx):
- 20 node tô màu theo 7 nhóm thuốc: carbapenem 2, cephalosporin 6, penicillin + ức chế 3, monobactam 1, aminoglycoside 3, fluoroquinolone 2, khác 3.
- Cạnh đậm trong nhóm; cạnh mảnh giữa các nhóm β-lactam. Nhóm "khác" là 3 node rời.
- Ghi chú: 14/20 thuốc là β-lactam nên khối này rất dày.

**Lời nói:** Bản này "lấy cảm hứng từ ML-GCN" chứ không phải cài đặt y hệt. Bản gốc dùng đồ thị đồng xuất hiện nhãn tính từ dữ liệu. Em không dùng cách đó vì ST258 mang nhiều gene kháng cùng lúc, nên tương quan đồng kháng phản ánh dòng nhiều hơn cơ chế.

---

## Slide 11. Kết quả ML-GCN và phát hiện về biểu diễn thuốc

**Nội dung slide: bảng macro NLL (không dùng G1; 3 seed)**

| Cấu hình | Biểu diễn thuốc | Đồ thị thuốc | macro NLL |
|---|---|---|---:|
| `attn_set` | one-hot | không | **0,669 ± 0,032** |
| `attn_set_mol` | fingerprint | không | 0,762 ± 0,018 |
| `attn_set_molid` | fingerprint + one-hot | không | 0,723 ± 0,070 |
| `mlgcn_class` | fingerprint + one-hot | theo nhóm | 0,709 ± 0,047 |
| `mlgcn_shuffled` | fingerprint + one-hot | hoán vị tên thuốc | 0,705 ± 0,035 |
| `mlgcn_learned` | fingerprint + one-hot | tự học | 0,722 ± 0,029 |

1. **ML-GCN không có ích:**
   - So với không đồ thị: −0,014 (CI −0,035 đến 0,007; seed 44 ngược chiều).
   - Đồ thị đúng so với **đồ thị hoán vị**: +0,004 (CI −0,015 đến 0,023), tức đúng hay sai tên thuốc đều như nhau.
2. **Kết luận cũ cần sửa:**
   - Tuần trước: fingerprint tốt hơn one-hot (0,655 so với 0,711), nhưng đó là khi có G1 bản đầu.
   - Bỏ G1 thì fingerprint **tệ hơn** one-hot (+0,093, CI 0,075–0,110).
   - Khả năng là one-hot tuần trước chỉ "tệ cùng" với G1 bản đầu. **Chưa đưa "fingerprint tốt hơn" vào báo cáo.**

**Sơ đồ 11: biểu đồ cột ngang**
- 6 cột theo thứ tự bảng, đường dọc nét đứt ở 0,669.
- Tô `mlgcn_class` và `mlgcn_shuffled` cùng màu cạnh nhau, chú thích "đúng ≈ sai".

**Lời nói:** Có một chi tiết thú vị nếu thầy hỏi: theo nhóm thuốc, đồ thị đúng tốt hơn ở carbapenem, aminoglycoside, nhóm "khác", nhưng tệ hơn ở cephalosporin, monobactam, fluoroquinolone. Cộng lại thì triệt tiêu. Đối chứng hoán vị cũng không sạch hoàn toàn: vì khối β-lactam rất dày, đồ thị hoán vị vẫn trùng 52/140 cạnh với đồ thị thật.

---

## Slide 12. VME và ME

**Nội dung slide: bảng VME / ME** (validation, trung bình 3 seed; CLSI 2017, bỏ nhóm I; tính theo cặp isolate–thuốc)

| Cấu hình | Tất cả VME | Tất cả ME | Carbapenem VME | Carbapenem ME | Aminoglycoside VME | Aminoglycoside ME |
|---|---:|---:|---:|---:|---:|---:|
| Số cặp R / S | 2.122 | 844 | 69 | 257 | 272 | 54 |
| Không G1, one-hot (`attn_set`) | 11,2% | 11,3% | 12,1% | 2,7% | 10,0% | 5,6% |
| G1 không cạnh (`attn_noedges`) | 9,8% | 13,1% | 27,5% | 3,4% | 9,1% | 6,8% |
| **G1 bản đầu, cạnh thật** (`attn_real`) | 11,2% | 14,8% | **81,2%** | 2,6% | 5,5% | 6,8% |
| G1 gate2ir không cạnh | 9,5% | **8,3%** | **8,7%** | 4,2% | 11,5% | 5,6% |
| G1 gate2ir cạnh thật | 8,5% | 12,8% | 15,0% | 3,5% | 8,0% | 6,2% |
| Không G1, fingerprint + one-hot | 14,1% | 12,8% | 6,8% | 3,0% | 12,9% | 9,9% |
| ML-GCN theo nhóm | 13,8% | 8,5% | 8,7% | 3,1% | 13,0% | 6,2% |
| ML-GCN hoán vị | 9,5% | 14,5% | 29,0% | 2,1% | 7,6% | 8,0% |
| *Tham chiếu: XGBoost, Ryu 2024* | *3,1%* | *3,7%* | | | | |

- **VME carbapenem** cho thấy rõ nhất lỗi của G1 bản đầu (81%) và hiệu quả của bản sửa (15%).
- VME tổng của các cấu hình mạng nơ-ron (8–14%) còn **cao hơn nhiều** con số trong bài (3,1%). Nhưng bài dùng CLSI 2023 trên toàn bộ dữ liệu, nên chỉ để tham chiếu, không so trực tiếp.
- **Thuốc có quá ít isolate R hoặc S ở validation:**
  - amikacin: 6 R → VME từ 0% đến 67% tùy cấu hình.
  - ciprofloxacin: chỉ 11 S.
  - monobactam: chỉ 10 S.
  - Nên chỉ đọc theo nhóm, không đọc theo từng thuốc.

**Sơ đồ 12:** heatmap nhỏ, hàng = cấu hình, cột = nhóm thuốc, màu = VME (trắng → đỏ). Ô "G1 bản đầu × carbapenem" sẽ đỏ đậm nổi bật. Bảng đầy đủ theo từng thuốc để ở phụ lục.

**Lời nói:**
- VME tổng bị chi phối bởi cephalosporin và penicillin, vì hai nhóm này có nhiều cặp kháng nhất (774 và 404 cặp R).
- ME của nhóm "khác" khá cao (17–36%) ở hầu hết cấu hình. Nguyên nhân chủ yếu là **trimethoprim–sulfamethoxazole**: ở seed 42, 84% trong 56 isolate nhạy bị đoán là kháng, cả ở `attn_set` lẫn `gate2ir_real`. Đây là lỗi chung của mô hình, không do đồ thị. Có thể là ngưỡng nằm sát vùng MIC dày đặc hoặc dữ liệu bị cắt; cần xem riêng.

---

## Slide 13. Kết luận và kế hoạch tuần tới

**Nội dung slide**

Kết luận (thăm dò, chỉ validation):
1. Đồ thị bối cảnh gene: bản sửa giữ vector gốc **hết làm hại** (VME carbapenem 81% → 15%), nhưng **cạnh thật chưa tốt hơn** cạnh xáo trộn hay không cạnh.
2. Đồ thị giữa thuốc (ML-GCN): **chưa có ích**; đồ thị đúng và đồ thị hoán vị như nhau.
3. Fingerprint so với one-hot: kết luận cũ **chưa đứng vững**, cần kiểm tra lại.
4. Tín hiệu còn lại: aminoglycoside và nhóm "khác" tốt lên khá đều khi thêm cấu trúc cổng. Gợi ý học **riêng theo nhóm thuốc**.

Hạn chế:
- Validation 164 isolate; nhiễu seed 0,03–0,07 lớn hơn phần lớn sai khác.
- Split Mash chưa giữ riêng dòng (ST258/ST307 ở cả train và validation).
- Tập validation dùng cả để dừng sớm.

Tuần tới (đề xuất, xin ý kiến thầy):
1. Thêm seed (5–10) hoặc CV 5 fold theo nhóm Mash, để phân biệt được sai khác nhỏ.
2. Kiểm tra lại fingerprint so với one-hot trên cấu hình không cạnh.
3. Thử **gate theo thuốc kiểu MMoE** (ý từ quảng cáo/hệ gợi ý): mỗi thuốc tự chọn có dùng nhánh đồ thị hay không.

**Sơ đồ 13 (tùy chọn):** sơ đồ cây quyết định nhỏ.
- "Thêm seed/CV" → "Cạnh thật thắng?"
  - Có → MMoE trên nhánh tập + G1.
  - Không → bỏ truyền tin, chuyển sang MIL/PMA và học theo nhóm thuốc.

**Lời nói:** Em muốn xin ý kiến thầy về ưu tiên: tăng độ tin cậy của đánh giá trước, hay thử thêm ý tưởng trước. Theo em nên làm đánh giá trước, vì hai tuần nay các sai khác đều nằm trong mức nhiễu.

---

## Phụ lục (slide dự phòng, mở khi thầy hỏi)

- **A1. Cách đọc bootstrap:** bảng hiệu macro NLL kèm CI 95% và từng seed. Nguồn: `mic_gnn/multidrug/runs/g1v2_all20_species_qc/bootstrap_gated.txt` và `mic_gnn/multidrug/runs/mlgcn_species_qc/bootstrap.txt`.
- **A2. VME/ME theo từng thuốc:** nguồn `mic_gnn/multidrug/runs/g1v2_all20_species_qc/table2_vme_me.tsv`, cộng bảng mới tính cho ML-GCN. Đánh dấu các thuốc có dưới 10 R hoặc S.
- **A0. Từ điển thuật ngữ:** [TU_DIEN_THUAT_NGU.md](TU_DIEN_THUAT_NGU.md), gồm bảng Class/Subclass AMRFinder và đặc trưng node/cạnh G1.
- **A3. Các ý tưởng từ lĩnh vực khác chưa thử:** MMoE/PLE (quảng cáo), Fi-GNN (CTR), MIL (giải phẫu bệnh số), V-REx (tổng quát hóa ngoài phân phối), recommender cho bảng thuốc tối thiểu. Nguồn: `Idea từ lĩnh vực khác.md`.

## Danh sách sơ đồ cần vẽ

| # | Slide | Sơ đồ | Mức ưu tiên |
|---|---|---|---|
| 2 | Kiến trúc tổng thể | Khối ①–⑦, ô ② đỏ và ⑤ xanh nét đứt (có sẵn bản Mermaid) | **Bắt buộc** |
| 3 | Khối chung | Attention theo thuốc: 3 thuốc nhìn vào các protein khác nhau | Nên có |
| 4a | Nhánh G1 | Contig thành đồ thị, KPC và Tn4401 | **Bắt buộc** |
| 4b | Nhánh G1 | Luồng trong khối ②: cờ node → truyền tin → ghép | Nên có |
| 5 | Ba chế độ cạnh | 3 hình: thật / xáo trộn / không cạnh | **Bắt buộc** |
| 6a | VME/ME | Bảng 2×2 | Tùy chọn |
| 7 | Làm mịn quá mức | Node trước/sau truyền tin cùng màu | **Bắt buộc** |
| 8 | Cổng | Khối \(u = h + \text{cổng}\odot c\) | **Bắt buộc** |
| 9 | Kết quả G1 | Cột nhóm 3×3, đường mốc | **Bắt buộc** |
| 10a | Tương tự ML-GCN | Ảnh–nhãn và isolate–thuốc | Nên có |
| 10b | Đồ thị thuốc | 20 node tô theo nhóm | **Bắt buộc** |
| 11 | Kết quả ML-GCN | Cột ngang 6 cấu hình | Nên có |
| 12 | VME/ME | Heatmap cấu hình × nhóm thuốc | Nên có |
| 13 | Kế hoạch | Cây quyết định | Tùy chọn |
