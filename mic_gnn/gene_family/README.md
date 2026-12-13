# gene_family: family dùng chung giữa isolate (chỉ dựng từ train)

Phương pháp: [tài liệu 02, mục 3](../../docs/02_XU_LY_GENOME_DAC_TRUNG.md#3-gene-family).

Kết quả hiện có (split `exploratory_locked_cohort_seed42`): Panaroo 1.8.1, `--clean-mode strict --remove-invalid-genes`, 1.142 isolate train → **16.106 family**, 5.858.301/5.892.753 protein train có membership. 19.009 ID Panaroo không khớp inventory (`membership/unmatched.tsv`), không cộng với số protein chưa gán.

```bash
# 1. Panaroo trên GFF train (kiểm tra hash GFF, ghi gff_manifest.tsv)
python mic_gnn/gene_family/run_train_panaroo.py ...
# 2. Chuyển gene_presence_absence_roary.csv thành membership
python mic_gnn/gene_family/import_panaroo.py --presence <panaroo>/gene_presence_absence_roary.csv \
    --splits mic_gnn/data/splits/exploratory_locked_cohort_seed42/genome_splits.tsv \
    --inventory mic_gnn/protein_inventory/inventory_v1 --output <thu_muc_moi>
# 3. Gán validation/test bằng BLASTp vào reference train (identity ≥ 90%, coverage ≥ 80% hai phía, E ≤ 1e-10; đồng điểm = ambiguous)
python mic_gnn/gene_family/build.py --splits <genome_splits.tsv> --inventory mic_gnn/protein_inventory/inventory_v1 \
    --train-membership <train_membership.tsv> --output <thu_muc_moi>
python -m unittest discover -s mic_gnn/gene_family -v
```

Cần BLAST+ (`blastp`, `makeblastdb`). Khi đổi split/fold, **dựng lại** cả Panaroo và reference từ train mới. `unknown`/`ambiguous` không có nghĩa gene vắng mặt. Thư mục `panaroo_*` không nằm trong git.
