"""Check and summarize the fixed exploratory held-out evaluation."""
import argparse
import collections
import csv
import json
import math
import statistics
from pathlib import Path

from prepare import ROOT, sha


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--run', type=Path, default=ROOT/'mic_gnn/shared_encoder/runs/exploratory_seed42')
    a = p.parse_args()
    data = json.loads((a.output/'results.json').read_text())
    proto = json.loads((a.output/'evaluation_protocol.json').read_text())
    frozen = json.loads((a.output/'frozen_evaluation_manifest.json').read_text())
    raw = json.loads((a.output/'raw_predictions.json').read_text())
    if sha(a.output/'evaluation_protocol.json') != frozen['protocol_sha256']:
        raise ValueError('protocol changed')
    for name, digest in frozen['test_features_sha256'].items():
        if sha(a.output/name) != digest:
            raise ValueError('test feature changed: '+name)
    for key, digest in frozen['checkpoint_sha256'].items():
        exp, seed = key.split(':')
        if sha(a.run/exp/('seed'+seed)/'best.pt') != digest:
            raise ValueError('checkpoint changed: '+key)
    if len(raw['validation_parity']) != len(proto['experiments'])*len(proto['seeds'])*4:
        raise ValueError('missing validation parity comparisons')
    if max(p['max_abs_difference'] for p in raw['validation_parity']) > 1e-4:
        raise ValueError('validation prediction parity failure')
    with (a.output/'predictions.tsv').open() as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    cohorts, nll = {}, collections.defaultdict(list)
    for row in rows:
        key = row['experiment'], int(row['seed'])
        if row['sample_id'] in cohorts.setdefault(key, {}):
            raise ValueError('duplicate test sample')
        cohorts[key][row['sample_id']] = (row['observation_type'], row['log2_lower'], row['log2_upper'])
        nll[key].append(float(row['nll']))
        if not math.isfinite(float(row['nll'])):
            raise ValueError('nonfinite NLL')
    expected_keys = {(e, s) for e in proto['experiments'] for s in proto['seeds']}
    if set(cohorts) != expected_keys:
        raise ValueError('missing experiment/seed')
    first = next(iter(cohorts.values()))
    if any(v != first for v in cohorts.values()) or len(first) != data['cohort']['eligible_labeled']:
        raise ValueError('test cohorts or labels differ')
    for (e, s), values in nll.items():
        if abs(statistics.mean(values)-data['seeds'][e][str(s)]['nll']) > 1e-5:
            raise ValueError('NLL differs from predictions')
    actual_best = min(proto['experiments'], key=lambda e: data['summary'][e]['nll']['mean'])
    if actual_best != data['primary_best']:
        raise ValueError('incorrect primary ranking')
    val = json.loads((a.run/'summary.json').read_text())
    names = {'E1':'Family/allele + biến thể + mask; protein map',
             'E2':'E1 + CNN trình tự trên protein map',
             'E3':'E2 + toàn bộ protein còn lại',
             'E4':'E3 + GNN'}
    c = data['cohort']; obs = c['observation_counts']
    lines = ['# Test thăm dò: bốn phép thử encoder protein', '',
             f"Đã đánh giá đủ 12 checkpoint đã chọn theo validation. Tập test có {c['test_genomes']} genome, {c['eligible_labeled']} mẫu có nhãn meropenem hợp lệ; {obs.get('exact',0)} exact, {obs.get('left_censored',0)} cận trên, {obs.get('right_censored',0)} cận dưới, {obs.get('interval_censored',0)} khoảng. Mọi mô hình dùng cùng các mẫu và nhãn.", '',
             'Tiêu chí xếp hạng được ghi trước khi đọc nhãn test là NLL trung bình ba seed; NLL tính trên cả nhãn exact và censored, thấp hơn tốt hơn. MAE và EA chỉ tính trên nhãn exact.', '',
             '| Phép thử | Cấu hình | NLL test ↓, mean ± SD seed | MAE log₂ exact ↓ | EA exact ↑ | NLL validation ↓ |',
             '|---|---|---:|---:|---:|---:|']
    for e in proto['experiments']:
        m = data['summary'][e]
        mae = 'không có nhãn exact' if m['exact_mae_log2']['mean'] is None else f"{m['exact_mae_log2']['mean']:.3f}"
        ea = 'không có nhãn exact' if m['exact_EA']['mean'] is None else f"{100*m['exact_EA']['mean']:.1f}%"
        lines.append(f"| {e} | {names[e]} | {m['nll']['mean']:.4f} ± {m['nll']['sd']:.4f} | {mae} | {ea} | {val[e]['nll']['mean']:.4f} |")
    lines += ['', f"**Theo NLL trung bình trên test, cấu hình thấp nhất là {actual_best}.** SD chỉ thể hiện biến thiên giữa ba seed trên cùng test; không phải khoảng tin cậy cho quần thể."]
    exact_e2 = [r for r in rows if r['experiment'] == 'E2' and r['observation_type'] == 'exact']
    if exact_e2:
        sigma_median = statistics.median(float(r['sigma']) for r in exact_e2)
        best_exact = min(proto['experiments'], key=lambda e: data['summary'][e]['exact_mae_log2']['mean'])
        lines += ['', f"Trên {obs['exact']} mẫu exact, E2 có MAE trung bình {data['summary']['E2']['exact_mae_log2']['mean']:.3f} log₂ và EA {100*data['summary']['E2']['exact_EA']['mean']:.1f}%; trung vị sigma dự đoán qua các mẫu và seed là {sigma_median:.2f} log₂. {best_exact} có MAE exact thấp nhất, nhưng chỉ có {obs['exact']} mẫu exact nên chưa đủ để xếp hạng chắc chắn theo chỉ số này. NLL chủ yếu phản ánh các mẫu có nhãn giới hạn trong tập test; không nên dựa vào NLL để kết luận mô hình dự đoán MIC chính xác."]
    lines += ['', '| Thay đổi | ΔNLL sau − trước | Bootstrap 95% theo nhóm lineage |', '|---|---:|---:|']
    for item in data['paired_contrasts']:
        lines.append(f"| {item['before']} → {item['after']} | {item['mean_delta_nll']:+.4f} | [{item['cluster_bootstrap_95_low']:+.4f}, {item['cluster_bootstrap_95_high']:+.4f}] |")
    lines += ['', 'Bootstrap là mô tả các chênh lệch ghép cặp theo isolate, dùng trung bình loss ba seed, lấy mẫu lại nhóm lineage 3.000 lần; chưa hiệu chỉnh cho nhiều so sánh hay việc xếp hạng model trên test. Không coi khoảng này là kiểm chứng độc lập cho model được chọn.', '',
              f"Trong các mẫu test có nhãn, {c['lineage_overlaps_train_or_validation']} mẫu thuộc nhóm lineage xuất hiện trong train hoặc validation; {c['lineage_not_seen_train_or_validation']} mẫu thuộc nhóm chưa thấy trong hai tập đó; {c['eligible_labeled'] - c['lineage_overlaps_train_or_validation'] - c['lineage_not_seen_train_or_validation']} mẫu chưa xác định được lineage. Đây là split thăm dò, không phải đánh giá giữ riêng lineage.", '',
              f"Kiểm tra đầu vào đã tái lập nguyên bản 4 mẫu validation và 48 dự đoán từ checkpoint; sai khác mu/sigma lớn nhất {frozen['validation_prediction_max_abs_difference']:.2g}. CNN, family reference, allele vocabulary và scaler đều giữ cố định từ train; chưa fit lại bằng test.", '',
              f"Có {len(c['labeled_network_hash_not_in_older_baseline'])} mẫu test có nhãn không có hash mạng trong provenance của baseline cũ; hash mạng hiện tại được ghi trong `collection_audit.json`. Các mạng còn lại đã khớp provenance cũ.", '',
              'Việc dùng tập test này để xếp hạng bốn cấu hình đã dùng test cho lựa chọn mô hình. Cần một tập đánh giá độc lập, tốt nhất giữ riêng lineage, để kiểm tra cấu hình được chọn. Bộ CNN tự pretrain nhỏ và tập cạnh STRING hiện có chỉ là một cấu hình cụ thể; kết quả không khái quát cho mọi encoder hoặc graph.', '',
              '`results.tsv`, `results.json`, `predictions.tsv`, `raw_predictions.json`, `frozen_evaluation_manifest.json`, `features_audit.json`, `collection_audit.json` và `evaluation_protocol.json` lưu kết quả, kiểm toán và provenance.']
    (a.output/'REPORT.md').write_text('\n'.join(lines)+'\n')
    (a.output/'report_audit.json').write_text(json.dumps({'test_cohort_and_labels_equal': True,
        'same_checkpoints_and_inputs': True, 'validation_checkpoint_parity': True,
        'nll_recomputed_from_predictions': True, 'models': len(expected_keys),
        'test_samples': len(first), 'primary_best': actual_best}, indent=2)+'\n')
    print('\n'.join(lines[:20]))


if __name__ == '__main__':
    main()
