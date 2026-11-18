# Chèn mã nguồn vào "Báo cáo tuần 7"

Mỗi mục dưới đây là một slide mới: vị trí chèn, tiêu đề, đoạn code (đã rút gọn, giữ đúng logic; tên file và số dòng gốc ghi ở dòng đầu) và chú thích đặt bên phải code.

Bố cục mỗi slide code: header đỏ "MÃ NGUỒN", tiêu đề phụ in đậm như "(2) Đồ thị G1"; khung code bên trái (~60% chiều ngang, font Consolas/JetBrains Mono 11–12pt, nền xám nhạt); 3–4 gạch đầu dòng giải thích bên phải. Dòng quan trọng tô vàng.
Mẹo: copy code từ VS Code rồi dán vào PowerPoint bằng "Keep Source Formatting" sẽ giữ màu cú pháp.

## Thứ tự slide sau khi chèn

| # | Slide | Ghi chú |
|---|---|---|
| 1–3 | Bìa | trang 3: thay chữ mẫu "PRESENTATION TITLE" |
| 4 | Kiến trúc tổng thể | giữ |
| 5a | (1) Encoder protein | tách từ trang 5, liệt kê đủ 5 loại vector |
| **A1** | Mã nguồn: biến thể so với tham chiếu | phần **trích chọn đặc trưng** |
| **A2** | Mã nguồn: CNN chuỗi và ghép 5 vector | |
| 7 | (2) Đồ thị G1 | sửa "vị trí trong cửa sổ" |
| **A3** | Mã nguồn: dựng G1 | phần **đồ thị** |
| 8 | (2) G1 v1/v2 | sửa hàng "Ghép bối cảnh" |
| **A4** | Mã nguồn: truyền tin trên G1 | |
| **A5** | Mã nguồn: ba cách ghép bối cảnh | |
| 5b | (3) Attention, (4) MLP thuốc, (6) MLP chung | phần còn lại của trang 5, chuyển xuống đây cho đúng luồng dữ liệu |
| **A6** | Mã nguồn: attention theo thuốc và head | phần **huấn luyện** |
| **A7** | Mã nguồn: loss NLL có xét cận | |
| **A8** | Mã nguồn: vòng lặp huấn luyện | |
| **A9** | Mã nguồn: VME / ME, MAE / EA | phần **đánh giá** |
| 9 | Kết quả | thêm chú thích nguồn số liệu |
| 10–12 | Phần tử di động | giữ |
| 16 | Thank you | xóa trang 6 (trùng trang 5) và trang trống 13–15; sửa số trang (đang đều là "4") |

---

## Trang 5a. (1) Encoder protein (sửa trang 5)

Trang 5 hiện bị chữ "(3) Attention" đè lên danh sách 5 vector. Tách khối (1) thành trang riêng:

- Dùng một encoder cho mọi protein và mọi isolate
- Mỗi protein gồm 5 loại vector, ghép lại 406 chiều → Linear + ReLU → 64 chiều:
  - Biến thể so với bản tham chiếu của họ protein (đột biến, chèn, mất): 242
  - Embedding chuỗi bằng CNN: 128
  - Cờ chất lượng (allele, mép contig, mã dừng giữa chuỗi, …): 12
  - Embedding họ protein (family): 16
  - Embedding allele: 8

---

## A1. Trích chọn đặc trưng: biến thể so với tham chiếu (sau trang 5a)

Hai khung code xếp trên/dưới.

```python
# baselines/build_variant_inputs.py:69-90 (rút gọn)
# a: protein tham chiếu của family, b: protein của isolate (đã gióng hàng toàn cục)
for ra, qa in zip(a, b):
    if ra != '-' and qa != '-':                    # hai bên đều có amino acid
        rp += 1; qp += 1
        if ra != qa:
            events.append(('AA_SUB', rp, 0, ra, qa))        # vd gyrA S83I
        # ... so 3 nucleotide của codon -> 'NT_SNV'
    elif ra == '-':                                 # isolate có thêm amino acid
        qp += 1; offset += 1
        events.append(('AA_INS', rp, offset, '-', qa))      # + 'NT_INS'
    else:                                           # isolate mất amino acid
        rp += 1
        events.append(('AA_DEL', rp, 0, ra, '-'))           # + 'NT_DEL'
if not unambiguous: events = []                     # gióng hàng không duy nhất -> bỏ
```

```python
# mic_gnn/shared_encoder/features.py:28-42 (rút gọn)
for event in events:                                       # event = (loại, vị trí, offset, cũ, mới)
    h = int.from_bytes(blake2b(f'{family}|{event}').digest(), 'little')
    vec[h % 128] += 1 if (h >> 32) & 1 else -1             # (1) băm: 128 chiều
    b = min(7, int(pos / length * 8))                      # (2) vị trí tương đối: 6 loại × 8 bin
    vec[128 + TYPES.index(kind)*8 + b] += 1
    vec[176:] += descriptor(event, length)[9:]             # (3) one-hot aa/nt cũ, mới: 48
return vec / math.sqrt(max(1, len(events)))
```

Chú thích bên phải:
- Mỗi khác biệt so với tham chiếu là một sự kiện: loại, vị trí, amino acid/nucleotide cũ → mới
- Băm có dấu: cùng một đột biến (vd S83I của gyrA) luôn rơi vào cùng một ô, không cần từ điển đột biến
- Bin vị trí cho biết đột biến ở đầu, giữa hay cuối protein
- Gióng hàng yếu (giống < 80% hoặc phủ < 80%) → không ghi sự kiện
- Kết quả: 18 số tổng quát + 224 = 242 chiều

---

## A2. Trích chọn đặc trưng: CNN chuỗi và ghép 5 vector (sau A1)

```python
# mic_gnn/shared_encoder/sequence.py:26-46
class SequenceCNN(nn.Module):
    def __init__(self):
        self.embedding = nn.Embedding(23, 16, padding_idx=0)       # 20 aa + đệm/chưa biết/che
        self.convs = nn.ModuleList([
            nn.Conv1d(16, 64, 5, padding=2),                       # dilation 1
            nn.Conv1d(64, 64, 5, padding=4, dilation=2),           # dilation 2
            nn.Conv1d(64, 64, 5, padding=8, dilation=4)])          # dilation 4 -> nhìn 29 aa
        self.decoder = nn.Conv1d(64, 23, 1)                        # chỉ dùng khi tiền huấn luyện
    def residues(self, tokens):
        h = self.embedding(tokens).transpose(1, 2)
        for layer in self.convs:
            h = F.gelu(layer(h)) * mask
        return h
# tiền huấn luyện (sequence.py:77-88): che 15% aa, đoán lại aa gốc, chỉ trên chuỗi train
# vector protein = mean(h) || max(h) = 128 chiều, CNN đóng băng
```

```python
# mic_gnn/multidrug/model.py:120 — ghép 5 vector của khối (1)
h = self.encoder(torch.cat((variant, seq, quality,                 # 242 + 128 + 12
        self.family_embedding(family), self.allele_embedding(allele)), 1))   # + 16 + 8 -> 64
```

Chú thích:
- CNN tự học bằng cách đoán amino acid bị che (kiểu BERT), không dùng trọng số ngoài, không dùng nhãn MIC
- Dilation 1-2-4: 3 lớp đã nhìn được 29 amino acid
- Một encoder dùng chung cho mọi protein → vector h 64 chiều

---

## Trang 7. Sửa một dòng

"Đặc trưng node: vị trí trong cửa sổ" → "**số gene còn lại về hai phía đầu contig (tối đa 5)**". Code ở A3, dòng `feats.append`.

---

## A3. Đồ thị: dựng G1 (sau trang 7)

```python
# mic_gnn/multidrug/build_amr_context.py:102-133 (rút gọn)
for genes in by_contig.values():                     # từng contig
    genes.sort()                                     # thứ hạng i = thứ tự gene trên contig
    is_seed = [is_amr(g) or is_mge(g) for g in genes]       # hạt giống: AMRFinder / regex MGE
    for i, s in enumerate(is_seed):
        if s:
            for j in range(max(0, i-radius), min(n, i+radius+1)):   # radius = 5
                near[j] = True
    for i in kept:                                   # NODE: 2 + 20 cờ = 22 đặc trưng
        feats.append([min(i, R)/R, min(n-1-i, R)/R] + flag_vector(gene_i))
    for i in kept:                                   # CẠNH: gene cách nhau <= 3 hạng
        for j in range(i+1, min(n, i+edge_k+1)):     # edge_k = 3
            if j in kept:
                f = [(j-i)/edge_k, log1p(gap_bp)/log(1e4), float(same_strand)]
                src += [i, j]; dst += [j, i]
                attr += [f + [1.], f + [0.]]         # cờ cuối: nguồn nằm phía trên
```

Chú thích:
- Chỉ dùng genome: AMRFinder + chú thích Bakta, không dùng nhãn
- Mỗi cạnh lưu cả hai chiều; đặc trưng thứ 4 phân biệt chiều
- Trung vị 566 node, 2.736 cạnh có hướng mỗi isolate

---

## Trang 8. Sửa bảng

Hàng "Ghép bối cảnh, v1 = thay vector gene" chưa khớp code. Đề xuất ba cột:

| | v1 | v2 bản đầu | v2 bản sửa |
|---|---|---|---|
| Đồ thị | toàn bộ ~5.157 protein, láng giềng ±3 | bán kính 5 quanh AMR/MGE, có cờ | như v2 bản đầu |
| Pooling | mean ‖ max | attention theo thuốc | attention theo thuốc |
| Ghép bối cảnh | nhánh riêng, pool rồi nối | thay vector gene | giữ vector gene + cổng, 2 lớp, residual 0,2 |

Các dòng "v1" ở trang 9 là cấu hình `v1_noedges` / `v1_real`; các dòng "v2" là `gate2ir_noedges` / `gate2ir_real` (bản sửa).

---

## A4. Đồ thị: truyền tin trên G1 (sau trang 8)

```python
# mic_gnn/multidrug/model.py:105-116
def _context(self, h, ctx):
    c0 = h[ctx['nodes']] + self.context_in(ctx['node_feat'])   # vector gene + 22 cờ
    if self.context == 'shuffled':
        c0 = c0[ctx['perm']]                                   # đối chứng: xáo gene, giữ cạnh
    e, s = (no_edges if self.context == 'no_edges'             # đối chứng: bỏ cạnh
            else (ctx['edge_index'], ctx['edge_attr']))
    c = c0
    for layer in self.layers:                                  # 2 lớp GatedLayer
        c = self.dropout(layer(c, e, s))
        if self.ctx_alpha:
            c = (1-self.ctx_alpha)*c + self.ctx_alpha*c0       # h(l+1) = (1-α)MP(h(l)) + α h(0)
    return c
```

```python
# baselines/run_m6.py:87-102 — GatedLayer (một lớp truyền tin)
gate = sigmoid(self.gate(cat(h[u]+h[v], |h[u]-h[v]|, edge_feat)))   # trọng số học cho từng cạnh
agg.index_add_(0, v, self.message(h[u]) * gate)                     # gom tin nhắn về node đích
agg = agg / degree
return self.norm(h + relu(self.update(cat(h, agg))))                # residual + LayerNorm
```

Chú thích:
- Dòng tô vàng chính là công thức trên trang 8 (α = 0,2, kiểu GCNII): kéo node về vector ban đầu, chống làm mịn quá mức
- `shuffled` và `no_edges` dùng cùng code, chỉ khác đầu vào → so sánh công bằng
- Mỗi cạnh có cổng riêng: mô hình tự học cạnh nào đáng tin

---

## A5. Đồ thị: ba cách ghép bối cảnh (sau A4)

```python
# mic_gnn/multidrug/model.py:125-135, 146-152, 183-184 (rút gọn)
c = self._context(h, ctx)

# v1 (fusion='dual'): nhánh riêng, không đụng vector protein
g = self.graph_pool_project(self._meanmax(c, ...))        # mean || max || log(#node)
z = torch.cat((z, g), 2)                                  # nối vào vector isolate

# v2 bản đầu (fusion='replace'): thay hẳn vector gene
u[nodes] = c

# v2 bản sửa (fusion='gated'): giữ h, cộng thêm có cổng
gate = torch.sigmoid(self.ctx_gate(torch.cat((hs, c), 1)))   # bias khởi tạo -2: gần đóng
u[nodes] = hs + gate * self.ctx_proj(c)
```

Chú thích:
- `replace` làm mất danh tính gene (vd KPC bị trộn với transposase bên cạnh) → hại nhóm carbapenem
- `gated` bắt đầu gần như không đồ thị, chỉ mở cổng khi bối cảnh giúp giảm loss

---

## Trang 5b. (3)(4)(6)

Giữ nội dung (3), (4), (6) của trang 5 hiện tại, đặt ở đây.

---

## A6. Huấn luyện: attention theo thuốc và head (sau trang 5b)

```python
# mic_gnn/multidrug/model.py:157-187 (rút gọn)
e = self.drug_embed(self.drug_feat)                  # (4) 20 thuốc -> 20 × 64
un = self.norm(u)                                    # u: ~5.000 protein × 64
k = self.key(un).view(n, 4, 16); v = self.value(un).view(n, 4, 16)
q = self.query(e).view(20, 4, 16)                    # mỗi thuốc 1 query, 4 head
a = torch.softmax(torch.einsum('nhd,Dhd->nDh', k, q) / 4, dim=0)   # chuẩn hóa trên protein
z = torch.einsum('nDh,nhd->Dhd', a, v).reshape(20, 64)            # (3) 20 vector z
out = self.head(torch.cat((z, e), -1))               # (6) MLP chung: 128 -> 64 -> 2
mu = self.drug_mean + out[..., 0]                    # μ = MIC trung bình train + Δ
sigma = F.softplus(out[..., 1]) + .1                 # σ > 0
```

```python
# mic_gnn/multidrug/build_drug_features.py:48-57 — đặc trưng thuốc (4)
gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)
for c in (r['primary_component'], r['secondary_component']):      # thuốc phối hợp: cộng
    fp[i] += np.log1p(gen.GetCountFingerprintAsNumPy(Chem.MolFromSmiles(smiles[c])))
```

Chú thích:
- softmax trên protein: với mỗi thuốc, trọng số trên toàn genome cộng lại bằng 1
- Một head cho cả 20 thuốc; thuốc phân biệt nhờ vector e
- μ học độ lệch so với trung bình của thuốc; σ là độ bất định

---

## A7. Huấn luyện: loss NLL có xét cận (sau A6)

```python
# mic_gnn/graph_model/mic_loss.py:27-36 (rút gọn; Φ = log_ndtr)
z = (lower - mu) / sigma
nll[exact]    = log(sigma) + 0.5*z**2 + 0.5*log(2*pi)     # MIC = y
nll[left]     = -log_ndtr((upper - mu) / sigma)           # MIC ≤ cận trên
nll[right]    = -log_ndtr((mu - lower) / sigma)           # MIC > cận dưới
nll[interval] = -log(Φ(b) - Φ(a))                         # cận dưới < MIC ≤ cận trên
```

```python
# mic_gnn/multidrug/train.py:85-88 — trung bình theo thuốc
s = torch.zeros(D).index_add_(0, drug, nll)               # tổng loss của từng thuốc
n = torch.bincount(drug, minlength=D)                     # số cặp của từng thuốc
loss = (s[n > 0] / n[n > 0]).mean()                       # TB trong thuốc, rồi TB giữa thuốc
```

Chú thích:
- Giả sử log2 MIC ~ N(μ, σ²)
- Nhãn `>16`, `≤0,25` không bị coi là giá trị chính xác: chỉ cần μ nằm đúng phía cận
- Thuốc ít nhãn có trọng số ngang thuốc nhiều nhãn

---

## A8. Huấn luyện: vòng lặp (sau A7)

```python
# mic_gnn/multidrug/train.py:208-233 (rút gọn)
opt = torch.optim.AdamW(model.parameters(), lr=1e-3, weight_decay=1e-4)
for epoch in range(1, 121):                               # tối đa 120 epoch
    random.shuffle(order)
    for ids in batches(order, 16):                        # 16 isolate / batch
        base, ctx, labels = make_batch(ids, data, device)
        mu, sigma = model(base, ctx)                      # 16 × 20 thuốc
        nll, drug, _ = flat_nll(mu, sigma, labels)        # chỉ cặp có nhãn
        loss = batch_loss(nll, drug, D)
        opt.zero_grad(); loss.backward()
        nn.utils.clip_grad_norm_(model.parameters(), 5); opt.step()
    s = summarize(evaluate(model, data, val_ids, a)[0], val_ids, drugs)
    if s['macro_nll'] < best:                             # chọn checkpoint theo validation
        best, best_epoch = s['macro_nll'], epoch
        torch.save(model.state_dict(), 'best.pt')
    if epoch - best_epoch >= 20: break                    # early stopping
```

Chú thích:
- Chạy 3 seed (42, 43, 44), số liệu báo cáo là trung bình 3 seed
- Train 1.142 isolate, validation 164; test chưa đọc

---

## A9. Đánh giá: VME / ME, MAE / EA (sau A8, trước trang 9)

```python
# mic_gnn/multidrug/sir.py:23-44 (rút gọn)
def predicted_class(mu, drug, bp):
    s, r = bp[drug]                                       # ngưỡng CLSI 2017 (log2)
    d = np.floor(mu + .5)                                 # làm tròn về bậc pha loãng
    return np.where(d <= s, 'S', np.where(d >= r, 'R', 'I'))

for sid, drug, mu in pairs:
    t = labels.get((sid, drug))
    if t is None or t == 'I': continue                    # bỏ cặp nhãn thật là I
    c = predicted_class(mu, drug, bp)
    R_as_S += t == 'R' and c == 'S'                       # VME = R đoán S / số R
    S_as_R += t == 'S' and c == 'R'                       # ME  = S đoán R / số S
```

```python
# baselines/run_m6.py:274-281 — MAE, EA trên nhãn exact
errors = mu[exact] - lower[exact]
mae = errors.abs().mean()                                 # sai số trung bình (log2)
EA  = (errors.abs() <= 1).float().mean()                  # lệch ≤ 1 bậc pha loãng
```

Chú thích:
- VME: bỏ sót kháng thuốc (nguy hiểm nhất); ME: báo kháng sai
- Đoán I không tính là lỗi
- Bảng trang 9 = VME/ME gộp mọi cặp của 20 thuốc (`All`), trung bình 3 seed

---

## Trang 9. Thêm chú thích dưới bảng

"Validation 164 isolate, split `exploratory_species_qc_seed42`, trung bình 3 seed. VME/ME gộp 20 thuốc, ngưỡng CLSI 2017. v1 = nhánh đồ thị riêng; v2 = giữ vector gene + cổng, 2 lớp, α = 0,2."
