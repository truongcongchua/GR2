# context_graph: đồ thị bối cảnh gene G1 v1 (lịch sử, chỉ meropenem)

Thiết kế G1: [tài liệu 02, mục 5.2](../../docs/02_XU_LY_GENOME_DAC_TRUNG.md#52-g1-gene-nằm-cạnh-nhau-trên-dna-đồ-thị-hiện-dùng); kết quả: [tài liệu 04, mục 1](../../docs/04_KET_QUA.md#1-giai-đoạn-chỉ-meropenem-trước-11112026). Bản đa thuốc G1 v2 ở [multidrug](../multidrug/README.md).

Node là mọi protein của isolate (cùng thứ tự với `shared_encoder/exploratory_seed42/samples/<id>.pt`); cạnh nối gene cùng contig cách nhau ≤ k = 3. Không dùng nhãn, STRING hay family; chỉ train và validation.

```bash
PY=/media/data3/users/luongdth/anaconda3/envs/gr2/bin/python
$PY mic_gnn/context_graph/build_context_graph.py --output mic_gnn/context_graph/<moi> -k 3     # ~2 phút, 10 worker
$PY mic_gnn/context_graph/describe_neighbourhoods.py --graphs mic_gnn/context_graph/<moi>
$PY -u mic_gnn/context_graph/train_context.py --context mic_gnn/context_graph/<moi> \
    --output mic_gnn/context_graph/runs/<run_moi> --modes set_only no_edges shuffled real
$PY mic_gnn/context_graph/analyze_runs.py --run mic_gnn/context_graph/runs/<run_moi>
```

Kết quả hiện có: `k3_seed42/neighbourhood_description.json` (bối cảnh quanh carbapenemase và OmpK35/36), `runs/g1_k3_seed42/analysis.md`.
