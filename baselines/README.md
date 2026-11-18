# baselines: M6 (STRING + gate) và presence (lịch sử, chỉ meropenem)

Vị trí trong dòng thời gian: [tài liệu 03, mục 5.1](../docs/03_MO_HINH_KET_QUA.md#51-giai-đoạn-chỉ-meropenem-lịch-sử-trước-11112026). Đặc trưng biến thể v2: [tài liệu 02, mục 5](../docs/02_XU_LY_GENOME_DAC_TRUNG.md#5-đặc-trưng-của-từng-protein-đầu-vào-encoder).

## M6

Node là STRING ID của protein AMR/VF đã map (dữ liệu kế thừa HuyDD). Encoder 64 chiều, 2 lớp MPNN residual + LayerNorm. Gate đối xứng theo cạnh `sigmoid(MLP([h_u+h_v, |h_u−h_v|, 8 kênh STRING]))`, trọng số cạnh `combined_score/1000 × gate`. Mean pooling, ghép vector presence AMRFinder + VFDB, head `μ, softplus(σ_raw) + 0,1`. Đặc trưng node có ba bản:

| Bản | Đặc trưng node | Thư mục |
|---|---|---|
| ESM (kế thừa) | ESM-2 | `m6_inherited_seed42_44/` |
| composition | 20 tỷ lệ aa, log độ dài, tỷ lệ ký tự lạ + embedding ID 8 chiều | `m6_composition_seed42_44/` |
| **biến thể v2** | Event có vị trí so với reference train (embedding 32), 18 descriptor, node porin OmpK35/36 | `m6_variant_features_v2/` (cache), `m6_variants_v2_gpu_seed42_44/` (kết quả: NLL validation **0,402**, MAE 1,92, EA 28%) |

```bash
PY=/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python
$PY -u baselines/build_variant_inputs.py --output baselines/<cache_moi>            # chỉ khi cần dựng lại cache v2
$PY -u baselines/run_m6.py --inputs-cache baselines/m6_variant_features_v2/inputs.pt \
    --device cuda:0 --train-validation-only --seeds 42 43 44 --output baselines/<run_moi>
$PY baselines/report_m6.py baselines/<run_moi>
$PY baselines/predict_m6.py --checkpoint <run>/seed42/best.pt --inputs <inputs.pt> --samples 573.12858 --output <file.tsv>
$PY -m unittest discover -s baselines -p 'test*py' -v
```

Mặc định: AdamW lr 0,001, weight decay 0,0001, batch 32, tối đa 120 epoch, patience 20, clip 5. Không dùng lẫn cache/checkpoint schema cũ (`m6_variant_features`, `m6_variants_trainval_seed42_44`) với v2. Chẩn đoán: `m6_composition_diagnostics_trainval/BAO_CAO.md`.

## Presence

`run_presence.py`: `drug_only` (một Normal mỗi thuốc) và `amr_vf_mlp` (presence AMRFinder + VFDB → MLP 64, dropout 0,2), loss macro theo thuốc, Adam 150 epoch, một seed.

```bash
$PY baselines/run_presence.py --output baselines/<run_moi>
```
