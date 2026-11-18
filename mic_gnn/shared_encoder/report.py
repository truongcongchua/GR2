"""Audit identical target cohorts and report paired validation effects for E1--E4."""
import argparse
import collections
import csv
import json
import statistics
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--run', type=Path, required=True)
    p.add_argument('--inputs', type=Path, required=True)
    a = p.parse_args()
    manifest = json.loads((a.run / 'inputs_manifest.json').read_text())
    seeds = manifest['training']['seeds']
    results, prediction, rows = {}, {}, []
    expected = None
    for e in ('E1', 'E2', 'E3', 'E4'):
        results[e] = []
        for seed in seeds:
            path = a.run / e / f'seed{seed}'
            result = json.loads((path / 'results.json').read_text())
            pred = read(path / 'predictions.tsv')
            assert all(r['split'] in ('train', 'validation') for r in pred), 'test unexpectedly evaluated'
            cohort = {(r['sample_id'], r['split']): (r['observation_type'], r['log2_lower'], r['log2_upper']) for r in pred}
            assert len(cohort) == len(pred), 'duplicate predictions'
            if expected is None:
                expected = cohort
            assert cohort == expected, 'cohort/label mismatch'
            valid = {r['sample_id']: r for r in pred if r['split'] == 'validation'}
            assert all(np.isfinite(float(r['nll'])) and np.isfinite(float(r['mu'])) and float(r['sigma']) > 0 for r in pred)
            v = result['metrics']['validation']
            assert abs(statistics.mean(float(r['nll']) for r in valid.values())-v['nll']) < 1e-5
            prediction[e, seed] = valid; results[e].append(result)
            rows.append({'experiment': e, 'seed': seed, 'best_epoch': result['best_epoch'], 'epochs_run': result['epochs_run'],
                         'seconds': result['seconds'], 'parameters': result['parameters'],
                         **{k: v[k] for k in ('samples', 'exact_samples', 'nll', 'exact_mae_log2', 'exact_EA')}})
    with (a.run / 'comparison.tsv').open('w') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        w.writeheader(); w.writerows(rows)
    lineage = {r['sample_id']: r['lineage_group_id'] or 'UNRESOLVED' for r in read(ROOT / 'mic_gnn/genome_processing/lineage_mlst/lineage_grouping_policy.tsv')}
    ids = sorted(prediction['E1', seeds[0]])
    groups = collections.defaultdict(list)
    for i, s in enumerate(ids):
        groups[lineage[s]].append(i)
    group_indices = list(groups.values())
    rng = np.random.default_rng(42)
    contrasts = []
    for before, after in [('E1', 'E2'), ('E2', 'E3'), ('E3', 'E4')]:
        delta = np.array([statistics.mean(float(prediction[after, seed][s]['nll'])-float(prediction[before, seed][s]['nll']) for seed in seeds) for s in ids])
        bootstrap = []
        for _ in range(3000):
            chosen = rng.integers(0, len(group_indices), len(group_indices))
            sample = [i for k in chosen for i in group_indices[k]]
            bootstrap.append(float(delta[sample].mean()))
        lo, hi = np.quantile(bootstrap, [.025, .975])
        contrasts.append({'before': before, 'after': after, 'mean_delta_nll': float(delta.mean()),
                          'lineage_cluster_bootstrap_95_low': float(lo), 'lineage_cluster_bootstrap_95_high': float(hi),
                          'validation_lineage_groups': len(groups)})
    (a.run / 'paired_effects.json').write_text(json.dumps(contrasts, indent=2)+'\n')
    train_ids = {s for (s, p) in expected if p == 'train'}
    inventory_audit = json.loads((a.inputs / 'inventory_audit.json').read_text())
    train_st = {lineage[r['sample_id']] for r in inventory_audit['samples'] if r['split'] == 'train'}
    seen = [s for s in ids if lineage[s] in train_st]
    novel = [s for s in ids if lineage[s] != 'UNRESOLVED' and lineage[s] not in train_st]
    coverage = read(a.inputs / 'coverage.tsv')
    totals = {part: {k: sum(int(r[k]) for r in coverage if r['split'] == part)
                     for k in ('proteins', 'mapped', 'selected_unmapped', 'not_submitted', 'family_known', 'verified_allele')}
              for part in ('train', 'validation')}
    meta = json.loads((a.inputs / 'features_complete.json').read_text())
    lines = ['# Bốn phép thử encoder protein — train/validation thăm dò', '',
             'Đã chạy đầy đủ E1–E4 với ba seed 42/43/44, cùng cohort đích, cùng censored Normal NLL và quy tắc chọn checkpoint bằng validation NLL. Không đọc inventory test, không tạo dự đoán test. Đây là split thăm dò kế thừa, chưa phải đánh giá giữ riêng lineage.', '',
             '| Phép thử | Đầu vào và mô hình |', '|---|---|',
             '| E1 | Protein đã map STRING; family Panaroo/allele exact đã kiểm chứng bằng AMRFinder, biến thể theo reference family và quality mask; DeepSets |',
             '| E2 | E1 + embedding CNN từ chuỗi amino acid, dùng chung trọng số cho mọi protein |',
             '| E3 | E2 + tất cả protein còn lại trong inventory; cùng encoder và DeepSets |',
             '| E4 | Cùng toàn bộ đầu vào E3; bật truyền tin trên cạnh STRING chiếu xuống từng protein |', '',
             'E1/E2 chỉ gồm protein có mapping STRING được chấp nhận trong nguồn kế thừa. E3/E4 giữ cả protein đã tìm nhưng không có hit và protein chưa từng được gửi đi mapping; hai trạng thái có mask và nhóm pooling riêng. Không gộp protein chỉ vì chung family hoặc STRING ID.', '',
             '| Cấu hình | NLL validation ↓ (mean ± SD seed) | MAE log₂ exact ↓ | EA exact ↑ |', '|---|---:|---:|---:|']
    for e in results:
        vals = [r['metrics']['validation'] for r in results[e]]
        nll = [r['nll'] for r in vals]
        mae = statistics.mean(r['exact_mae_log2'] for r in vals)
        ea = statistics.mean(r['exact_EA'] for r in vals)
        lines.append(f'| {e} | {statistics.mean(nll):.4f} ± {statistics.stdev(nll):.4f} | {mae:.3f} | {100*ea:.1f}% |')
    n = results['E1'][0]['metrics']['validation']
    lines += ['', f"Validation: {n['samples']} isolate; {n['exact_samples']} MIC exact. MAE/EA chỉ tính trên exact; các nhãn còn lại được đánh giá bằng likelihood theo cận đo. SD giữa seed không phải khoảng tin cậy trên quần thể.", '',
              '| Thay đổi | ΔNLL sau − trước ↓ | Bootstrap theo nhóm lineage, khoảng 95% |', '|---|---:|---:|']
    for r in contrasts:
        lines.append(f"| {r['before']} → {r['after']} | {r['mean_delta_nll']:+.4f} | [{r['lineage_cluster_bootstrap_95_low']:+.4f}, {r['lineage_cluster_bootstrap_95_high']:+.4f}] |")
    lines += ['', f'Bootstrap mô tả dùng trung bình loss của ba seed theo isolate rồi lấy mẫu lại {len(groups)} nhóm lineage validation, 3.000 lần, seed 42. Khoảng chưa hiệu chỉnh cho ba so sánh, không phản ánh đầy đủ biến thiên khi huấn luyện lại hoặc ảnh hưởng của việc chọn checkpoint trên chính validation. Vì vậy, khoảng không chứa 0 cũng chưa xác nhận cải thiện trên dữ liệu độc lập.', '',
              f'Trong validation có {len(seen)} isolate thuộc nhóm lineage có trong train và {len(novel)} isolate thuộc nhóm chưa có trong train; preprocessing cũng dùng các genome train không có nhãn MIC. Không suy kết quả chung là hiệu năng trên dòng mới.', '',
              '## Dữ liệu và kiến trúc', '',
              f"Train inventory: {totals['train']['proteins']:,} protein, {totals['train']['mapped']:,} có mapping kế thừa; validation: {totals['validation']['proteins']:,} protein, {totals['validation']['mapped']:,} có mapping. Coverage theo mẫu nằm ở `../../exploratory_seed42/coverage.tsv` (đường dẫn thực theo thư mục inputs của lệnh chạy).", '',
              'Family được xây bằng Panaroo chỉ trên 1.142 genome train của split này. Protein held-out được gán bằng exact AA sequence với thành viên train hoặc BLASTp vào modal reference family train (identity ≥90%, coverage hai phía ≥80%); đồng điểm giữa family là ambiguous. Family là nhóm tương đồng, không tự chứng minh orthology. Allele chỉ nhận ALLELEX với identity và reference coverage 100%; allele mới dùng unknown embedding cùng trình tự và mask.', '',
              'Reference family là CDS hợp lệ phổ biến nhất trong train, một phiếu cho mỗi isolate/CDS; reference không mặc định là wild type. AA substitution/codon indel và nucleotide SNV được tính lại; SNP đồng nghĩa được giữ. Chỉ xuất vị trí khi alignment tối ưu duy nhất, identity/coverage đủ ngưỡng; reference thiếu, alignment yếu/mơ hồ hoặc protein quá 4.000 AA giữ trạng thái unknown. Không suy frameshift hay mất chức năng.', '',
              f"Variant encoder dùng {meta['event_hash_bins']} ô signed hashing của family/loại/vị trí chính xác/ref/alt, cùng histogram vị trí và descriptor; có thể va chạm hash. Bảng event đầy đủ vẫn lưu riêng để truy vết. Scaler fit trên protein train; không fit trên validation.", '',
              'CNN gồm ba lớp Conv1D, kernel 5, dilation 1/2/4, width 64; mean và max pooling tạo 128 chiều. Học masked-residue tự giám sát trên tối đa 60.000 trình tự train duy nhất, 3 epoch, crop 512 trong pretraining; không dùng MIC. Sau đó đóng băng cùng checkpoint cho E2–E4. Khi tính embedding, mọi residue đều được dùng; protein dài xử lý theo chunk có context chồng lấp 14 residue. CNN nhỏ được tự pretrain trên tập train, không dùng ESM hoặc trọng số pretrained từ ngoài.', '',
              'Node encoder ghép family/allele embedding, variant, quality mask và CNN embedding. DeepSets có hai lớp residual độc lập từng node; E4 dùng cùng các lớp đó và thêm thông điệp có gate đối xứng trên cạnh STRING. Mean pooling riêng bốn trạng thái mapping kèm log số protein mỗi nhóm, rồi head dự đoán mu/sigma. Số annotation không được gọi là plasmid copy number. Protein không có cạnh vẫn đi qua residual và pooling.', '',
              '## Giới hạn', '',
              '- Kết quả chỉ áp dụng split thăm dò này và CNN/cách mã hóa event đã thử; chưa chứng minh lợi ích của mọi protein encoder hoặc ESM.',
              '- Protein chưa được chọn mapping có thể tồn tại quan hệ STRING chưa được tìm; E4 chỉ dùng topology đã có, chủ yếu trong panel AMR/VF.',
              '- E3→E4 kiểm tra toàn bộ cơ chế truyền tin/gate trên STRING hiện có. Chưa so graph rewired hoặc gate cố định; cải thiện chưa chứng minh riêng topology sinh học hay loại trừ lợi ích tăng năng lực mô hình.',
              '- Trạng thái assembly và nhóm mapping có thể mang tín hiệu kỹ thuật; cần kiểm tra trên split lineage độc lập trước diễn giải sinh học.',
              '- Pretraining dùng một seed encoder cố định; ba seed chỉ thay huấn luyện MIC head/node encoder, không đo biến thiên của pretraining.',
              '- Muốn kết luận trên dòng chưa gặp phải khóa split lineage, xây lại family/reference/CNN/scaler trên train mới và chạy lại cả bốn cấu hình.', '',
              'Các tệp `comparison.tsv`, `paired_effects.json`, `inputs_manifest.json`, `cohort.json`, `sequence_scaler.json`, `E*/seed*/history.tsv`, `predictions.tsv`, `results.json` và `best.pt` lưu cấu hình, nguồn, loss, dự đoán và checkpoint. Mỗi checkpoint được nạp lại để kiểm tra dự đoán.']
    old = ROOT / 'baselines/m6_variants_v2_gpu_seed42_44'
    if (old / 'summary.json').exists() and (old / 'seed42/predictions.tsv').exists():
        old_valid = {r['sample_id']: (r['observation_type'], float(r['log2_lower']), float(r['log2_upper']))
                     for r in read(old / 'seed42/predictions.tsv') if r['split'] == 'validation'}
        new_valid = {s: (prediction['E1', seeds[0]][s]['observation_type'],
                         float(prediction['E1', seeds[0]][s]['log2_lower']),
                         float(prediction['E1', seeds[0]][s]['log2_upper'])) for s in ids}
        old_summary = json.loads((old / 'summary.json').read_text())['validation']
        comparison = {'same_validation_samples_and_targets': old_valid == new_valid,
                      'prior_run': str(old), 'prior_summary': old_summary,
                      'caveat': 'different inputs, pooling, auxiliary AMR/VF features and architecture; not an isolated ablation'}
        (a.run / 'historical_baseline_comparison.json').write_text(json.dumps(comparison, indent=2)+'\n')
        if old_valid == new_valid:
            comparison_sentence = ('Các cấu hình E1–E4 trong lượt mới đều có NLL trung bình cao hơn mốc này. '
                                   if all(statistics.mean(r['metrics']['validation']['nll'] for r in rs) > old_summary['nll']['mean'] for rs in results.values())
                                   else '')
            lines += ['', '## Mốc M6 cũ', '',
                      f"M6 biến thể v2 trước đó đạt NLL trung bình {old_summary['nll']['mean']:.3f}, MAE exact {old_summary['exact_mae_log2']['mean']:.3f} và EA exact {100*old_summary['exact_EA']['mean']:.1f}% trên cùng {len(ids)} mẫu và cùng cận nhãn validation. {comparison_sentence}M6 cũ dùng vector AMR/VF phụ và cách biểu diễn, pooling, kiến trúc khác; đây không phải ablation một thành phần và không xác định nguyên nhân chênh lệch."]
    (a.run / 'REPORT.md').write_text('\n'.join(lines)+'\n')
    (a.run / 'report_audit.json').write_text(json.dumps({'same_cohort_and_targets_all_12_runs': True, 'test_evaluated': False,
        'train_labeled_samples': len(train_ids), 'validation_samples': len(ids), 'validation_seen_lineage': len(seen),
        'validation_unseen_lineage': len(novel), 'coverage': totals}, indent=2)+'\n')
    print('\n'.join(lines[:25]))


if __name__ == '__main__':
    main()
